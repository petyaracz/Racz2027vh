# prototype: one-step alternative to fit_krr.R + eval_krr.R
# binomial GLMM on the back / front counts in be3_wide.tsv, suffix tag and lemma random intercepts as in filter_corpus.R,
# plus one lemma random effect per distance matrix whose covariance is the Gaussian kernel of that distance.
# this is a Gaussian process on the lemma log-odds: same kernel as KRR, variances estimated by the likelihood, sigma profiled on a grid.
# propto() is marked experimental in glmmTMB: it was checked on simulated data before use (recovers known kernel sds).

# -- head -- #

setwd('~/Github/Racz2027vh') # project root

set.seed(1337) # for the permutations
library(tidyverse) # wrangling
library(glmmTMB) # model fitting
library(performance) # likelihood ratio tests
library(broom.mixed) # tidy fixed effects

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

# share of the kernel's spectrum that is negative: 0 means the kernel is a valid covariance matrix
getNegShare = function(dist_matrix, sigma) {
  K = exp(-dist_matrix^2 / (2 * sigma^2)) # Gaussian kernel, as in krr
  values = eigen(K, symmetric = TRUE, only.values = TRUE)$values # eigenvalues
  return(sum(abs(values[values < 0])) / sum(abs(values))) # negative mass over total mass
}

# Gaussian kernel as a valid correlation matrix, dimnames in the form glmmTMB expects for a 0 + factor term
buildKernel = function(dist_matrix, sigma, prefix) {
  K = exp(-dist_matrix^2 / (2 * sigma^2)) # Gaussian kernel, as in krr
  e = eigen(K, symmetric = TRUE) # spectral decomposition
  values = pmax(e$values, 1e-6) # clip negative eigenvalues: the alignment distances are not Euclidean, so K can be indefinite
  K = e$vectors %*% diag(values) %*% t(e$vectors) # rebuild from the clipped spectrum
  K = cov2cor(K) # back to unit diagonal, so the estimated sd is on the log-odds scale
  dimnames(K) = list(paste0(prefix, rownames(dist_matrix)), paste0(prefix, rownames(dist_matrix))) # match model matrix column names
  return(K) # kernel matrix
}

# standard deviations of the random effects, first element of each term
getSds = function(fit) {
  sds = map_dbl(VarCorr(fit)$cond, \(x) attr(x, 'stddev')[1]) # one sd per term: propto terms have a single free sd
  return(sds) # named vector
}

# refit the joint model with the lemma labels of one kernel shuffled, return its log likelihood
permuteKernel = function(which_kernel) {
  shuffled = sample(length(lemmas)) # random reordering of the lemmas
  K_phon_perm <<- K_phon # start from the real phonological kernel (global: the formula looks it up there)
  K_sem_perm <<- K_sem # start from the real semantic kernel
  if (which_kernel == 'phon') { # shuffle the phonological kernel only
    K_phon_perm <<- K_phon[shuffled, shuffled] # reorder rows and columns together: breaks the lemma-distance link
    dimnames(K_phon_perm) <<- dimnames(K_phon) # names stay in model order, propto() requires it
  } else { # shuffle the semantic kernel only
    K_sem_perm <<- K_sem[shuffled, shuffled] # reorder rows and columns together: breaks the lemma-distance link
    dimnames(K_sem_perm) <<- dimnames(K_sem) # names stay in model order, propto() requires it
  }
  fit = tryCatch( # a permuted fit can fail to converge
    glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | xpostag) + (1 | lemma) + propto(0 + lemma_phon | g, K_phon_perm) + propto(0 + lemma_sem | g, K_sem_perm), data = d, family = binomial), # joint model, one kernel shuffled
    error = \(e) NULL # return nothing on failure
  )
  if (is.null(fit)) { # failed fit
    return(NA_real_) # missing log likelihood
  }
  return(as.numeric(logLik(fit))) # log likelihood
}

# -- read -- #

preds = read_tsv('dat/real_words_krr_lo_preds.tsv') # the 199 lemmas in both distance matrices, from fit_krr.R
counts = read_tsv('dat/be3_wide.tsv') # lemma x suffix tag counts, from filter_corpus.R
ph_dist = read_tsv('dat/word_distances.tsv.gz') # phonological distances, keyed on transcribed
s_dist = read_tsv('dat/semantic_distances_ignore_colname.tsv.gz') # semantic distances, keyed on lemma

# -- wrangle -- #

lemmas = preds$lemma # modelled lemmas, fixes the order of everything below

D_phon = buildDistMatrix(ph_dist, preds$transcribed) # phonological distance matrix
dimnames(D_phon) = list(lemmas, lemmas) # rekey from transcription to lemma
D_sem = buildDistMatrix(s_dist, lemmas) # semantic distance matrix

d = counts |> # one row per lemma x suffix tag
  filter(lemma %in% lemmas) |> # lemmas in both distance matrices
  mutate(
    lemma = factor(lemma, levels = lemmas), # same order as the kernels
    lemma_phon = lemma, # copy for the phonological kernel term
    lemma_sem = lemma, # copy for the semantic kernel term
    g = factor(1), # single group: the kernel terms are one multivariate normal draw over all lemmas
    obs = factor(row_number()), # observation-level random effect for the overdispersion check
    stem_log10_freq = log10(lemma_freq) # as in eval_krr.R
  )

# -- 1. are the kernels valid covariance matrices? -- #

sigma_grid_phon = c(0.5, 1, 1.5, 2, 3, 4, 6, 8, 16) # around the krr optimum (2)
sigma_grid_sem = c(0.25, 0.35, 0.5, 0.7, 1, 1.5, 2, 4, 8) # around the krr optimum (0.5)

psd_check = bind_rows(
  tibble(kernel = 'phon', sigma = sigma_grid_phon, neg_share = map_dbl(sigma_grid_phon, \(s) getNegShare(D_phon, s))), # phonological
  tibble(kernel = 'sem', sigma = sigma_grid_sem, neg_share = map_dbl(sigma_grid_sem, \(s) getNegShare(D_sem, s))) # semantic
)

psd_check # phon is indefinite from sigma = 1 up (6.5% negative at sigma = 2); sem is fine up to 0.5

# -- 2. profile sigma -- #

# joint grid over both sigmas: variances are estimated inside each fit, sigma is picked by log likelihood
profile = crossing(sigma_phon = sigma_grid_phon[2:7], sigma_sem = sigma_grid_sem[2:7]) |> # 36 fits, about a minute
  mutate(
    ll = map2_dbl(sigma_phon, sigma_sem, \(sp, ss) {
      K_phon <<- buildKernel(D_phon, sp, 'lemma_phon') # phonological kernel at this sigma (global: the formula looks it up there)
      K_sem <<- buildKernel(D_sem, ss, 'lemma_sem') # semantic kernel at this sigma
      fit = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | xpostag) + (1 | lemma) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial) # joint model
      as.numeric(logLik(fit)) # log likelihood
    })
  )

profile |> arrange(-ll) # best: sigma_phon = 2, sigma_sem = 0.5, the same values krr picks

# -- 3. fit models at the profiled sigmas -- #

K_phon = buildKernel(D_phon, 2, 'lemma_phon') # phonological kernel
K_sem = buildKernel(D_sem, 0.5, 'lemma_sem') # semantic kernel

fit0 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | xpostag) + (1 | lemma), data = d, family = binomial) # the filter_corpus.R model on 199 lemmas
fit_phon = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | xpostag) + (1 | lemma) + propto(0 + lemma_phon | g, K_phon), data = d, family = binomial) # + phonological kernel
fit_sem = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | xpostag) + (1 | lemma) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial) # + semantic kernel
fit_both = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | xpostag) + (1 | lemma) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial) # + both

# -- 4. compare -- #

test_likelihoodratio(fit0, fit_phon) # phonology on its own
test_likelihoodratio(fit0, fit_sem) # semantics on its own
test_likelihoodratio(fit_sem, fit_both) # phonology over semantics
test_likelihoodratio(fit_phon, fit_both) # semantics over phonology

map(list(fit0 = fit0, fit_phon = fit_phon, fit_sem = fit_sem, fit_both = fit_both), getSds) # random effect sds, log-odds scale: xpostag, lemma (idiosyncratic), then the kernels

# -- 5. with the eval_krr.R covariates (m12) -- #

fit_cov0 = glmmTMB(cbind(back_count, front_count) ~ international + colloquial + language + stem_log10_freq + (1 | xpostag) + (1 | lemma), data = d, family = binomial) # covariates only
fit_cov_phon = update(fit_cov0, . ~ . + propto(0 + lemma_phon | g, K_phon)) # + phonological kernel
fit_cov_sem = update(fit_cov0, . ~ . + propto(0 + lemma_sem | g, K_sem)) # + semantic kernel
fit_cov_both = update(fit_cov_phon, . ~ . + propto(0 + lemma_sem | g, K_sem)) # + both

test_likelihoodratio(fit_cov_sem, fit_cov_both) # phonology over semantics and covariates
test_likelihoodratio(fit_cov_phon, fit_cov_both) # semantics over phonology and covariates

getSds(fit_cov_both) # random effect sds with covariates in
tidy(fit_cov_both, effects = 'fixed') |> # fixed effects; conf.int = TRUE fails here, confint.glmmTMB cannot index the propto parameters
  mutate(
    conf.low = estimate - qnorm(.975) * std.error, # Wald 95% interval by hand, lower
    conf.high = estimate + qnorm(.975) * std.error # upper
  ) |>
  select(term, estimate, std.error, conf.low, conf.high) # estimates and intervals

# -- 6. overdispersion check -- #

fit_olre_phon = update(fit_phon, . ~ . + (1 | obs)) # observation-level random effect soaks up lemma x suffix noise
fit_olre_sem = update(fit_sem, . ~ . + (1 | obs)) # same
fit_olre_both = update(fit_both, . ~ . + (1 | obs)) # same

test_likelihoodratio(fit_olre_sem, fit_olre_both) # phonology over semantics, overdispersion absorbed
test_likelihoodratio(fit_olre_phon, fit_olre_both) # semantics over phonology, overdispersion absorbed
getSds(fit_olre_both) # random effect sds

# -- 7. permutation test -- #

# shuffle which lemma goes with which row of one kernel, keep the other kernel and the counts as they are, refit.
# the reduced model does not change, so the null distribution of the likelihood ratio comes from the permuted log likelihoods.
# sigma is held at the profiled value, which favours the real kernel slightly.

n_perm = 100 # permutations per kernel, about 16 minutes in all; 12 of the 100 phon fits fail to converge and are dropped

# perms = tibble(kernel = rep(c('phon', 'sem'), each = n_perm)) |> # one row per permutation
#   mutate(ll = map_dbl(kernel, permuteKernel)) # refit
# dir.create('fit', showWarnings = FALSE) # saved objects folder
# saveRDS(perms, 'fit/gp_permutations.rds') # save
perms = readRDS('fit/gp_permutations.rds') # load

perms |>
  mutate(
    ll_reduced = ifelse(kernel == 'phon', as.numeric(logLik(fit_sem)), as.numeric(logLik(fit_phon))), # model without the shuffled kernel
    chisq_perm = 2 * (ll - ll_reduced), # likelihood ratio under the null
    chisq_obs = 2 * (as.numeric(logLik(fit_both)) - ll_reduced) # observed likelihood ratio
  ) |>
  summarise(
    chisq_obs = first(chisq_obs), # observed
    chisq_perm_median = median(chisq_perm, na.rm = TRUE), # typical null value
    chisq_perm_max = max(chisq_perm, na.rm = TRUE), # largest null value
    n_failed = sum(is.na(chisq_perm)), # failed fits
    p = (sum(chisq_perm >= chisq_obs, na.rm = TRUE) + 1) / (sum(!is.na(chisq_perm)) + 1), # permutation p value
    .by = kernel
  )
