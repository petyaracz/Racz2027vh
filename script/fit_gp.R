# one-step models of back / front suffix choice and of etymological label: replaces fit_krr.R + eval_krr.R
# each similarity space enters as a lemma random effect whose covariance is the Gaussian kernel of its distances (a Gaussian process over lemmas)
# sigma is fixed in advance at the median pairwise distance, so it does not look at the outcome. the variances are estimated in every fit.
# see gp.md for the reasoning. tables are written to tab/.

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

# random effect sds of a fit, one row per term
sdTable = function(m) {
  tbl = tibble(
    term = names(m$modelInfo$reStruc$condReStruc), # term labels, e.g. '0 + lemma_phon | g', in the order of VarCorr
    sd = map_dbl(VarCorr(m)$cond, \(x) attr(x, 'stddev')[1]) # first sd of each term: a propto term has a single free sd
  )
  return(tbl) # sds
}

# fixed effects with Wald 95% intervals: tidy(conf.int = TRUE) fails on propto terms
fixefTable = function(m) {
  tbl = tidy(m, effects = 'fixed') |>
    mutate(
      conf.low = estimate - qnorm(.975) * std.error, # lower
      conf.high = estimate + qnorm(.975) * std.error # upper
    ) |>
    select(term, estimate, std.error, conf.low, conf.high) # estimates and intervals
  return(tbl) # estimates
}

# likelihood ratio test and Bayes factor for a pair of models, reduced first. the Bayes factor is the BIC approximation, full over reduced
compareModels = function(reduced, full, nested = TRUE) {
  bf = test_bf(reduced, full) # row 2 is full over reduced
  lrt = if (nested) test_likelihoodratio(reduced, full)[2, ] else tibble(df_diff = NA, Chi2 = NA, p = NA) # no likelihood ratio test for models that are not nested
  tbl = tibble(
    df_diff = lrt$df_diff, # parameters added
    Chi2 = lrt$Chi2, # likelihood ratio chi-squared
    p = lrt$p, # conservative for a kernel variance, tested at its boundary
    log_BF = bf$log_BF[2], # natural log of the Bayes factor, full over reduced
    BF = bf$BF[2] # Bayes factor, full over reduced
  )
  return(tbl) # one row
}

# -- read -- #

d = read_tsv('dat/be4_filt.tsv') # lemma x suffix tag counts
ph_dist = read_tsv('dat/word_distances.tsv.gz') # phonological distances, keyed on transcribed
s_dist = read_tsv('dat/semantic_distances_ignore_colname.tsv.gz') # cosine distances, keyed on lemma (value column is called phon_dist, ignore)

# -- check input -- #

lemma_key = d |> # one row per lemma if the lemma-level columns are constant within lemma
  distinct(lemma, transcribed, language, international, llfpm10, label)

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

# -- kernels -- #

sigma_phon = median(D_phon[upper.tri(D_phon)]) # median pairwise distance
sigma_sem = median(D_sem[upper.tri(D_sem)]) # median pairwise distance

K_phon = buildKernel(D_phon, sigma_phon, 'lemma_phon') # phonological kernel
K_sem = buildKernel(D_sem, sigma_sem, 'lemma_sem') # semantic kernel

K_int = K_phon * K_sem # elementwise product, valid by the Schur product theorem: two lemmas correlate only if close in both spaces, the kernel version of a phon x sem interaction
dimnames(K_int) = list(paste0('lemma_int', lemmas), paste0('lemma_int', lemmas)) # match model matrix column names

hyper = tibble(
  parameter = c(
    'n_lemmas', # modelled lemmas
    'phon_distance_share_dropped', # share of the phonological distance structure dropped by classical scaling
    'phon_euclidean_vs_alignment_r', # how close the Euclidean version is to the alignment distances
    'sigma_phon', # median pairwise distance
    'sigma_sem', # median pairwise distance
    'kernel_clipped_phon', # 0 up to rounding
    'kernel_clipped_sem' # 0 up to rounding
  ),
  value = c(
    length(lemmas),
    attr(D_phon, 'neg_share'),
    cor(D_phon_raw[upper.tri(D_phon_raw)], D_phon[upper.tri(D_phon)]),
    sigma_phon,
    sigma_sem,
    attr(K_phon, 'neg_share'),
    attr(K_sem, 'neg_share')
  )
)

hyper # print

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
    lemma_int = lemma, # copy for the product kernel term
    g = factor(1), # single group: each kernel term is one multivariate normal draw over all lemmas
    language = if_else(language %in% rare_languages, 'Other', language) |> fct_relevel('English'), # languages with under 5 lemmas go to Other, English (largest) is the baseline
    log_freq = llfpm10 - mean(lemma_key$llfpm10) # log10 frequency per million, centred over lemmas, not rows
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

# model 4: international + language + frequency
back4 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag), data = d, family = binomial)

# model 5: phon + sem
back5 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 6: phon + sem + international + language + frequency
back6 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 7: phon + international + language + frequency
back7 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon), data = d, family = binomial)

# model 8: sem + international + language + frequency
back8 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 9: phon + sem + phon x sem
back9 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem) + propto(0 + lemma_int | g, K_int), data = d, family = binomial)

# model 10: phon + sem + phon x sem + international + language + frequency
back10 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem) + propto(0 + lemma_int | g, K_int), data = d, family = binomial)

# model 6 without one covariate at a time: which covariate carries what the covariates add
back6_no_international = glmmTMB(cbind(back_count, front_count) ~ language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)
back6_no_language = glmmTMB(cbind(back_count, front_count) ~ international + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)
back6_no_freq = glmmTMB(cbind(back_count, front_count) ~ international + language + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 6 without the etymological labels (language, international): the contested comparison, recalibrated by bootstrap_gp.R
back6_no_labels = glmmTMB(cbind(back_count, front_count) ~ log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

back_models = list(back1 = back1, back2 = back2, back3 = back3, back4 = back4, back5 = back5, back6 = back6, back7 = back7, back8 = back8, back9 = back9, back10 = back10) # for the tables

map_lgl(back_models, \(m) m$sdr$pdHess) # all TRUE: each fit converged to a proper optimum

# likelihood ratio tests and Bayes factors, reduced vs full. a kernel adds 1 df, a variance tested at its boundary, so p is conservative
tests_back = bind_rows(
  'phon over intercepts' = compareModels(back1, back2),
  'sem over intercepts' = compareModels(back1, back3),
  'phon vs sem' = compareModels(back3, back2, nested = FALSE), # not nested: Bayes factor only, phon over sem
  'covariates over intercepts' = compareModels(back1, back4),
  'sem over phon' = compareModels(back2, back5),
  'phon over sem' = compareModels(back3, back5),
  'phon over covariates' = compareModels(back4, back7),
  'sem over covariates' = compareModels(back4, back8),
  'sem over phon + covariates' = compareModels(back7, back6),
  'phon over sem + covariates' = compareModels(back8, back6),
  'covariates over phon' = compareModels(back2, back7),
  'covariates over sem' = compareModels(back3, back8),
  'covariates over phon + sem' = compareModels(back5, back6),
  'phon x sem over phon + sem' = compareModels(back5, back9),
  'phon x sem over phon + sem + covariates' = compareModels(back6, back10),
  'international over the rest of model 6' = compareModels(back6_no_international, back6),
  'language over the rest of model 6' = compareModels(back6_no_language, back6),
  'frequency over the rest of model 6' = compareModels(back6_no_freq, back6),
  'language + international over the rest of model 6' = compareModels(back6_no_labels, back6),
  .id = 'test'
)

tests_back

# AIC for the comparisons that are not nested, phon (2) vs sem (3) above all
ic_back = compare_performance(back1, back2, back3, back4, back5, back6, back7, back8, back9, back10, metrics = c('AIC', 'BIC')) |>
  as_tibble() # drop the print class

ic_back

# random effect sds, log-odds scale. the split between kernel and idiosyncratic lemma variance is not a finding, see gp.md
sd_back = map_dfr(back_models, sdTable, .id = 'model')

sd_back |>
  filter(model %in% c('back1', 'back5', 'back6')) # intercepts only, both kernels, both kernels + covariates

# fixed effects of every model
fixef_back = map_dfr(back_models, fixefTable, .id = 'model')

fixef_back |>
  filter(model == 'back6') # the full model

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

tests_coll = bind_rows(
  'phon over intercept' = compareModels(coll1, coll2),
  'sem over intercept' = compareModels(coll1, coll3),
  'phon vs sem' = compareModels(coll3, coll2, nested = FALSE), # not nested: Bayes factor only, phon over sem
  'sem over phon' = compareModels(coll2, coll4),
  'phon over sem' = compareModels(coll3, coll4),
  .id = 'test'
)

tests_coll

ic_coll = compare_performance(coll1, coll2, coll3, coll4, metrics = c('AIC', 'BIC')) |> # phon (2) vs sem (3)
  as_tibble() # drop the print class

ic_coll

sd_coll = map_dfr(list(coll2 = coll2, coll3 = coll3, coll4 = coll4), sdTable, .id = 'model') # kernel sds, coll1 has none

sd_coll

fixef_coll = map_dfr(list(coll1 = coll1, coll2 = coll2, coll3 = coll3, coll4 = coll4), fixefTable, .id = 'model') # intercepts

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

print(sens, width = Inf) # compare with tests_back: the conclusions should not depend on sigma or on the implementation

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

dir.create('tab', showWarnings = FALSE) # model output, tracked

write_tsv(hyper, 'tab/hyperparameters.tsv') # sigma and distance diagnostics
write_tsv(tests_back, 'tab/back_tests.tsv') # p(back) likelihood ratio tests and Bayes factors
write_tsv(ic_back, 'tab/back_ic.tsv') # p(back) AIC and BIC
write_tsv(sd_back, 'tab/back_sd.tsv') # p(back) random effect sds
write_tsv(fixef_back, 'tab/back_fixef.tsv') # p(back) fixed effects
write_tsv(tests_coll, 'tab/colloquial_tests.tsv') # p(colloquial) likelihood ratio tests and Bayes factors
write_tsv(ic_coll, 'tab/colloquial_ic.tsv') # p(colloquial) AIC and BIC
write_tsv(sd_coll, 'tab/colloquial_sd.tsv') # p(colloquial) kernel sds
write_tsv(fixef_coll, 'tab/colloquial_fixef.tsv') # p(colloquial) intercepts
write_tsv(sens, 'tab/sensitivity.tsv') # p(back) kernel tests under other sigmas and the other repair
