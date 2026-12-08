# one-step models of back / front suffix choice and of etymological label: replaces fit_krr.R + eval_krr.R
# each similarity space enters as a lemma random effect whose covariance is the Gaussian kernel of its distances (a Gaussian process over lemmas)
# sigma is fixed in advance at the median pairwise distance, so it does not look at the outcome. the variances are estimated in every fit.
# see gp.md for the reasoning.

# -- head -- #

setwd('~/Github/Racz2027vh') # project root

set.seed(1337) # nothing here is random, kept for consistency
library(tidyverse) # wrangling
library(glmmTMB) # model fitting
library(performance) # model comparison
library(broom.mixed) # tidy estimates

# -- fun -- #

# long distance table to square matrix, rows and columns in the order of words
buildDistMatrix = function(dist, words) {
  m = dist |> # long table: word1, word2, phon_dist
    filter(word1 %in% words, word2 %in% words) |> # modelled words only
    pivot_wider(names_from = word2, values_from = phon_dist) |> # one column per word2
    column_to_rownames('word1') |> # word1 to rownames
    as.matrix() # square matrix
  m = m[words, words] # fix order
  return(m) # distance matrix
}

# Euclidean version of a distance matrix: classical scaling, all dimensions with positive eigenvalues kept
embedDistances = function(dist_matrix) {
  n = nrow(dist_matrix) # number of words
  J = diag(n) - matrix(1 / n, n, n) # centring matrix
  e = eigen(-J %*% dist_matrix^2 %*% J / 2, symmetric = TRUE) # double-centred squared distances
  keep = e$values > 1e-8 # dimensions a Euclidean space can hold
  coords = e$vectors[, keep] %*% diag(sqrt(e$values[keep])) # word coordinates
  D = as.matrix(dist(coords)) # Euclidean distances between words
  dimnames(D) = dimnames(dist_matrix) # keep word names
  attr(D, 'neg_share') = sum(abs(e$values[e$values < 0])) / sum(abs(e$values)) # share of the distance structure discarded
  return(D) # distance matrix
}

# Gaussian kernel as a valid correlation matrix, dimnames in the form glmmTMB expects for a 0 + factor term
buildKernel = function(dist_matrix, sigma, prefix) {
  K = exp(-dist_matrix^2 / (2 * sigma^2)) # Gaussian kernel, as in krr
  e = eigen(K, symmetric = TRUE) # spectral decomposition
  values = pmax(e$values, 1e-6) # clip negative eigenvalues: rounding on Euclidean distances, real on the raw alignment distances
  K = e$vectors %*% diag(values) %*% t(e$vectors) # rebuild from the clipped spectrum
  K = cov2cor(K) # back to unit diagonal, so the estimated sd is on the log-odds scale
  dimnames(K) = list(paste0(prefix, rownames(dist_matrix)), paste0(prefix, rownames(dist_matrix))) # match model matrix column names
  attr(K, 'neg_share') = sum(abs(e$values[e$values < 0])) / sum(abs(e$values)) # share of the spectrum clipped: 0 means the kernel was already valid
  return(K) # kernel matrix
}

# -- read -- #

d = read_tsv('dat/be4_filt.tsv') # lemma x suffix tag counts
ph_dist = read_tsv('dat/word_distances.tsv.gz') # phonological distances, keyed on transcribed
s_dist = read_tsv('dat/semantic_distances_ignore_colname.tsv.gz') # cosine distances, keyed on lemma (value column is called phon_dist, ignore)

# -- check input -- #

lemma_key = d |> # one row per lemma if the lemma-level columns are constant within lemma
  distinct(lemma, transcribed, language, international, marked_slang, label)

stopifnot(
  nrow(distinct(d, lemma, xpostag)) == nrow(d), # one row per lemma x suffix tag
  all(d$back_count + d$front_count > 0), # no empty rows
  !any(duplicated(lemma_key$lemma)), # lemma-level columns constant within lemma
  !any(duplicated(lemma_key$transcribed)), # transcription unique across lemmas
  all(lemma_key$transcribed %in% ph_dist$word1), # in phonological distances
  all(lemma_key$lemma %in% s_dist$word1) # in semantic distances
)

# -- distances -- #

lemmas = lemma_key$lemma # modelled lemmas, fixes the order of everything below

D_phon_raw = buildDistMatrix(ph_dist, lemma_key$transcribed) # alignment distances
dimnames(D_phon_raw) = list(lemmas, lemmas) # rekey from transcription to lemma
D_sem_raw = buildDistMatrix(s_dist, lemmas) # cosine distances

stopifnot(
  !anyNA(D_phon_raw), !anyNA(D_sem_raw), # every pair present
  isSymmetric(D_phon_raw), isSymmetric(D_sem_raw), # same distance in both orders
  all(diag(D_phon_raw) == 0), all(diag(D_sem_raw) == 0) # zero diagonal
)

# the Gaussian kernel is a valid covariance matrix only on Euclidean distances, so both are made Euclidean first
D_phon = embedDistances(D_phon_raw) # phonological: classical scaling, drops the non-Euclidean part of the alignment distances
D_sem = sqrt(2 * D_sem_raw) # semantic: chord distance between normalised vectors, exact, no repair

attr(D_phon, 'neg_share') # share of the phonological distance structure dropped
cor(D_phon_raw[upper.tri(D_phon_raw)], D_phon[upper.tri(D_phon)]) # how close the Euclidean version is to the original

# -- kernels -- #

sigma_phon = median(D_phon[upper.tri(D_phon)]) # median pairwise distance
sigma_sem = median(D_sem[upper.tri(D_sem)]) # median pairwise distance
c(sigma_phon = sigma_phon, sigma_sem = sigma_sem) # print

K_phon = buildKernel(D_phon, sigma_phon, 'lemma_phon') # phonological kernel
K_sem = buildKernel(D_sem, sigma_sem, 'lemma_sem') # semantic kernel

c(phon = attr(K_phon, 'neg_share'), sem = attr(K_sem, 'neg_share')) # both 0 up to rounding

# -- model data -- #

rare_languages = lemma_key |> # counted over lemmas, not rows
  count(language) |> # lemmas per language
  filter(n < 5) |> # too few to estimate
  pull(language) # names

d = d |> # one row per lemma x suffix tag
  mutate(
    lemma = factor(lemma, levels = lemmas), # same order as the kernels
    lemma_phon = lemma, # copy for the phonological kernel term
    lemma_sem = lemma, # copy for the semantic kernel term
    g = factor(1), # single group: each kernel term is one multivariate normal draw over all lemmas
    language = if_else(language %in% rare_languages, 'Other', language) |> fct_relevel('English') # languages with under 5 lemmas go to Other, English (largest) is the baseline
  )

lemmas_l = lemmas[lemmas %in% lemma_key$lemma[!is.na(lemma_key$label)]] # lemmas with a label, in kernel order

l = lemma_key |> # one row per lemma
  filter(!is.na(label)) |> # colloquial (German, Yiddish) or educated (Latin, French, Italian, Spanish)
  mutate(
    colloquial = as.numeric(label == 'colloquial'), # outcome
    lemma = factor(lemma, levels = lemmas_l), # same order as the kernels
    lemma_phon = lemma, # copy for the phonological kernel term
    lemma_sem = lemma, # copy for the semantic kernel term
    g = factor(1) # single group
  )

K_phon_l = K_phon[paste0('lemma_phon', lemmas_l), paste0('lemma_phon', lemmas_l)] # labelled lemmas only: a submatrix of a valid kernel is valid
K_sem_l = K_sem[paste0('lemma_sem', lemmas_l), paste0('lemma_sem', lemmas_l)] # same

# -- predicting p(fotelban) -- #

# model 1: intercepts only
back1 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag), data = d, family = binomial)

# model 2: phon
back2 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon), data = d, family = binomial)

# model 3: sem
back3 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 4: international + language + slang
back4 = glmmTMB(cbind(back_count, front_count) ~ international + language + marked_slang + (1 | lemma) + (1 | xpostag), data = d, family = binomial)

# model 5: phon + sem
back5 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 6: phon + sem + international + language + slang
back6 = glmmTMB(cbind(back_count, front_count) ~ international + language + marked_slang + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 7: phon + international + language + slang
back7 = glmmTMB(cbind(back_count, front_count) ~ international + language + marked_slang + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon), data = d, family = binomial)

# model 8: sem + international + language + slang
back8 = glmmTMB(cbind(back_count, front_count) ~ international + language + marked_slang + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# likelihood ratio tests, reduced vs full. a kernel adds 1 df, a variance tested at its boundary, so p is conservative
lrt_back = bind_rows(
  'phon over intercepts' = test_likelihoodratio(back1, back2)[2, ],
  'sem over intercepts' = test_likelihoodratio(back1, back3)[2, ],
  'covariates over intercepts' = test_likelihoodratio(back1, back4)[2, ],
  'sem over phon' = test_likelihoodratio(back2, back5)[2, ],
  'phon over sem' = test_likelihoodratio(back3, back5)[2, ],
  'phon over covariates' = test_likelihoodratio(back4, back7)[2, ],
  'sem over covariates' = test_likelihoodratio(back4, back8)[2, ],
  'sem over phon + covariates' = test_likelihoodratio(back7, back6)[2, ],
  'phon over sem + covariates' = test_likelihoodratio(back8, back6)[2, ],
  .id = 'test'
) |>
  select(test, df_diff, Chi2, p) # tidy

lrt_back

# AIC for the comparisons that are not nested, phon (2) vs sem (3) above all
compare_performance(back1, back2, back3, back4, back5, back6, back7, back8, metrics = c('AIC', 'BIC'))

# random effect sds, log-odds scale: g is the phon kernel, g.1 the sem kernel. the split between kernel and idiosyncratic lemma variance is not a finding, see gp.md
map_dbl(VarCorr(back5)$cond, \(x) attr(x, 'stddev')[1]) # first sd of each term: a propto term has a single free sd
map_dbl(VarCorr(back6)$cond, \(x) attr(x, 'stddev')[1]) # same

# fixed effects of the full model with Wald 95% intervals: tidy(conf.int = TRUE) fails on propto terms
tidy(back6, effects = 'fixed') |>
  mutate(
    conf.low = estimate - qnorm(.975) * std.error, # lower
    conf.high = estimate + qnorm(.975) * std.error # upper
  ) |>
  select(term, estimate, std.error, conf.low, conf.high) # estimates and intervals

# -- predicting p(colloquial) -- #

# one observation per lemma, so there is no idiosyncratic lemma intercept: a binary outcome cannot separate it from the residual

# model 1: intercept only
coll1 = glmmTMB(colloquial ~ 1, data = l, family = binomial)

# model 2: phon
coll2 = glmmTMB(colloquial ~ 1 + propto(0 + lemma_phon | g, K_phon_l), data = l, family = binomial)

# model 3: sem
coll3 = glmmTMB(colloquial ~ 1 + propto(0 + lemma_sem | g, K_sem_l), data = l, family = binomial)

# model 4: both
coll4 = glmmTMB(colloquial ~ 1 + propto(0 + lemma_phon | g, K_phon_l) + propto(0 + lemma_sem | g, K_sem_l), data = l, family = binomial)

lrt_coll = bind_rows(
  'phon over intercept' = test_likelihoodratio(coll1, coll2)[2, ],
  'sem over intercept' = test_likelihoodratio(coll1, coll3)[2, ],
  'sem over phon' = test_likelihoodratio(coll2, coll4)[2, ],
  'phon over sem' = test_likelihoodratio(coll3, coll4)[2, ],
  .id = 'test'
) |>
  select(test, df_diff, Chi2, p) # tidy

lrt_coll

compare_performance(coll1, coll2, coll3, coll4, metrics = c('AIC', 'BIC')) # phon (2) vs sem (3)

map_dbl(VarCorr(coll4)$cond, \(x) attr(x, 'stddev')[1]) # kernel sds: g phon, g.1 sem

# -- sensitivity: sigma and distance implementation -- #

# p(fotelban) models 2, 3, 5 refitted at half and double sigma, and on the raw distances with the kernel clipped into a valid covariance matrix (the old implementation)
sens = tibble(
  setting = c('half sigma', 'double sigma', 'raw distances'), # what changes
  K_phon_s = list(
    buildKernel(D_phon, sigma_phon / 2, 'lemma_phon'), # half
    buildKernel(D_phon, sigma_phon * 2, 'lemma_phon'), # double
    buildKernel(D_phon_raw, median(D_phon_raw[upper.tri(D_phon_raw)]), 'lemma_phon') # raw alignment distances, median sigma
  ),
  K_sem_s = list(
    buildKernel(D_sem, sigma_sem / 2, 'lemma_sem'), # half
    buildKernel(D_sem, sigma_sem * 2, 'lemma_sem'), # double
    buildKernel(D_sem_raw, median(D_sem_raw[upper.tri(D_sem_raw)]), 'lemma_sem') # raw cosine distances, median sigma
  )
)

sens = sens |>
  mutate(
    clipped_phon = map_dbl(K_phon_s, \(K) attr(K, 'neg_share')), # share of the phonological kernel clipped
    clipped_sem = map_dbl(K_sem_s, \(K) attr(K, 'neg_share')), # share of the semantic kernel clipped
    lrt = map2(K_phon_s, K_sem_s, \(K_phon_s, K_sem_s) {
      s2 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon_s), data = d, family = binomial) # model 2
      s3 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_sem | g, K_sem_s), data = d, family = binomial) # model 3
      s5 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon_s) + propto(0 + lemma_sem | g, K_sem_s), data = d, family = binomial) # model 5
      tibble(
        phon_over_intercepts = test_likelihoodratio(back1, s2)$Chi2[2], # chi-squared
        sem_over_intercepts = test_likelihoodratio(back1, s3)$Chi2[2], # chi-squared
        sem_over_phon = test_likelihoodratio(s2, s5)$Chi2[2], # chi-squared
        phon_over_sem = test_likelihoodratio(s3, s5)$Chi2[2] # chi-squared
      )
    })
  ) |>
  select(-K_phon_s, -K_sem_s) |> # drop the matrices
  unnest(lrt) # one column per test

print(sens, width = Inf) # compare with lrt_back: the conclusions should not depend on sigma or on the implementation

# -- leave-one-out predictions -- #

# in-sample predictions are near-identical across models: each lemma's own counts pin its effect. so each lemma is predicted from its neighbours only:
# models 2 and 3 refitted without the lemma, its kernel effect filled in from the other lemmas' kernel effects (kriging), its idiosyncratic intercept 0.
# lemma-level log-odds of back for an average suffix tag, same scale as lo_back. 398 fits, about 15 minutes, saved to fit/

# loo = map_dfr(seq_along(lemmas), \(i) {
#   d_i = d |> # all rows except lemma i
#     filter(lemma != lemmas[i]) |>
#     mutate(lemma = droplevels(lemma), lemma_phon = lemma, lemma_sem = lemma) # 198 levels, in kernel order
#   K_phon_i = K_phon[-i, -i] # phonological kernel without lemma i
#   K_sem_i = K_sem[-i, -i] # semantic kernel without lemma i
#   fit_phon = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon_i), data = d_i, family = binomial) # model 2 without lemma i
#   fit_sem = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_sem | g, K_sem_i), data = d_i, family = binomial) # model 3 without lemma i
#   b_phon = unlist(ranef(fit_phon)$cond$g[1, ])[rownames(K_phon_i)] # kernel effects of the other lemmas, in kernel order
#   b_sem = unlist(ranef(fit_sem)$cond$g[1, ])[rownames(K_sem_i)] # same
#   tibble(
#     lemma = lemmas[i], # held-out lemma
#     pred_gp_loo_phon = fixef(fit_phon)$cond[[1]] + sum(K_phon[i, -i] * solve(K_phon_i, b_phon)), # intercept + kernel effect given the other lemmas
#     pred_gp_loo_sem = fixef(fit_sem)$cond[[1]] + sum(K_sem[i, -i] * solve(K_sem_i, b_sem)), # same
#     ok_phon = fit_phon$sdr$pdHess, # converged to a proper optimum
#     ok_sem = fit_sem$sdr$pdHess # same
#   )
# })
# saveRDS(loo, 'fit/gp_loo.rds')
loo = readRDS('fit/gp_loo.rds') # uncomment the block above to refit

count(loo, ok_phon, ok_sem) # all TRUE, or check the failed lemmas
stopifnot(!anyNA(loo)) # every lemma predicted

# -- write -- #

be5 = read_tsv('dat/be4_filt.tsv') |> # be4 as it is on disk, not the model data
  left_join(select(loo, lemma, pred_gp_loo_phon, pred_gp_loo_sem), by = 'lemma') # one prediction per lemma, repeated on its rows

ranint = ranef(back1)[[1]][[1]] |> 
  rownames_to_column() |> 
  rename(
    lemma = rowname,
    ranint = `(Intercept)`
  ) |>
  mutate(ranint = ranint + fixef(back1)$cond[[1]]) # lemma log-odds for an average suffix tag, same scale as the predictions

be5 = left_join(be5,ranint)

write_tsv(be5, 'dat/be5_preds.tsv')
