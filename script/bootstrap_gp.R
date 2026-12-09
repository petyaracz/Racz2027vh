# parametric bootstrap of the one contested comparison in fit_gp.R: do the etymological labels (language, international) add anything over
# phonological and semantic similarity? reduced: phon + sem + frequency (back6_no_labels). full: phon + sem + frequency + language + international (back6).
# the likelihood ratio test says yes, the BIC Bayes factor says no, so the chi-squared is recalibrated against its own null distribution:
#   1. simulate counts from the fitted reduced model, with new draws of every random effect (word, suffix tag, both kernels)
#   2. refit the reduced and the full model to the simulated counts, record the chi-squared
#   3. repeat; p = (1 + bootstrap chi-squared >= observed) / (1 + replicates)
# the labels stay attached to their words, so their correlation with phonology is kept: the null is "labels add nothing beyond similarity".
# a permutation of the labels would test "labels unrelated to everything" instead, since it also breaks their link to phonology.
# weakness: the null is conditional on the reduced model being right. if the kernels miss phonology that the labels pick up, the labels get the credit here too.
# the word effects of each simulated data set are centred and set to the fitted level, since that level is not identified apart from the intercept.
# weakness: this conditions on the overall level, a small departure from a pure parametric bootstrap.
#
# runs for hours. resumable: each chunk of replicates is saved to fit/boot/ and skipped on the next run.
# the summary in tab/bootstrap_labels.tsv is rewritten after every chunk, so it can be read while the run goes on.
#
# run from the repo root, keeping the machine awake and surviving a closed terminal:
#   nohup caffeinate -i Rscript script/bootstrap_gp.R > fit/bootstrap_log.txt 2>&1 &
# summarise what is there without fitting anything:
#   Rscript script/bootstrap_gp.R summary
#
# sources fit_gp.R for the data, kernels and observed models (a few minutes). this rewrites dat/be5_preds.tsv and tab/ with the same contents.

# -- head -- #

setwd('~/Github/Racz2027vh') # project root

summary_only = 'summary' %in% commandArgs(trailingOnly = TRUE) # summarise saved replicates, fit nothing

library(tidyverse) # wrangling
library(parallel) # mclapply, forked workers

# -- settings -- #

n_boot = 1000 # bootstrap replicates
chunk_size = 50 # replicates per saved file
n_cores = max(1, detectCores() - 1, na.rm = TRUE) # one core left for the machine; detectCores() is NA where the core count cannot be read
boot_dir = 'fit/boot' # chunk files, not tracked
covariates_reduced = 'log_freq' # fixed effects of the reduced model
covariates_full = c('international', 'language', 'log_freq') # fixed effects of the full model: the covariate set of fit_gp.R
df_labels = 7 # parameters the labels add: 6 language contrasts and international

# -- fun -- #

# p(back) model with the given covariates and both kernels. the kernel matrices are looked up in this function's frame
fitBack = function(dat, covariates, K_phon, K_sem) {
  f = as.formula(paste0(
    'cbind(back_count, front_count) ~ ', paste(covariates, collapse = ' + '), # fixed part
    ' + (1 | lemma) + (1 | xpostag)', # word and suffix tag intercepts
    ' + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem)' # kernels
  )) # environment is this frame, so propto finds the K arguments
  m = glmmTMB(f, data = dat, family = binomial, control = glmmTMBControl(parallel = 1)) # one thread per worker
  return(m) # fit
}

# chi-squared of a full model over a reduced one: the statistic test_likelihoodratio reports
chiSquared = function(reduced, full) {
  return(2 * (as.numeric(logLik(full)) - as.numeric(logLik(reduced)))) # deviance difference
}

# one data set simulated from the fitted reduced model: new draws of every random effect, then binomial counts on each row's observed total
simulateBack = function(b) {
  set.seed(1337 + b) # one stream per replicate, the same on any number of cores
  z_lemma = rnorm(n_lemmas) # idiosyncratic word effects, standardised
  z_tag = rnorm(n_tags) # suffix tag effects, standardised
  z_phon = rnorm(n_lemmas) # phonological kernel effects, standardised
  z_sem = rnorm(n_lemmas) # semantic kernel effects, standardised
  word = sim$sd_lemma * z_lemma + sim$sd_phon * drop(L_phon %*% z_phon) + sim$sd_sem * drop(L_sem %*% z_sem) # word effects, in kernel order
  word = word - mean(word) + sim$word_level # centred, then set to the fitted level of the word effects (see the simulation parameters below)
  eta = sim$eta_fixed + word[lemma_index] + (sim$sd_tag * z_tag)[tag_index] # log-odds of back, row by row
  dat = d # model data
  dat$back_count = rbinom(nrow(d), size = n_tokens, prob = plogis(eta)) # simulated back tokens
  dat$front_count = n_tokens - dat$back_count # the rest are front
  return(dat) # simulated data
}

# one bootstrap replicate: simulate, refit both models, chi-squared
runReplicate = function(b) {
  dat = simulateBack(b) # data under the null
  m0 = tryCatch(fitBack(dat, covariates_reduced, K_phon, K_sem), error = \(e) NULL) # reduced
  m1 = tryCatch(fitBack(dat, covariates_full, K_phon, K_sem), error = \(e) NULL) # full
  if (is.null(m0) || is.null(m1)) {
    return(tibble(replicate = b, chi2 = NA_real_, pd_reduced = NA, pd_full = NA, back_share = sum(dat$back_count) / sum(n_tokens))) # failed fit
  }
  tbl = tibble(
    replicate = b, # replicate id
    chi2 = chiSquared(m0, m1), # bootstrap statistic
    pd_reduced = isTRUE(m0$sdr$pdHess), # reduced converged to a proper optimum
    pd_full = isTRUE(m1$sdr$pdHess), # full converged to a proper optimum
    back_share = sum(dat$back_count) / sum(n_tokens) # overall back rate of the simulated data, for a sanity check
  )
  return(tbl) # one row
}

# chunk file
chunkFile = function(k) {
  return(file.path(boot_dir, sprintf('labels__%03d.rds', k))) # e.g. fit/boot/labels__001.rds
}

# p value from whatever chunks are saved
summariseBootstrap = function() {
  observed = readRDS(file.path(boot_dir, 'observed.rds')) # observed statistic
  files = list.files(boot_dir, pattern = '__\\d+\\.rds$', full.names = TRUE) # saved chunks
  if (length(files) == 0) { # nothing run yet
    return(invisible(NULL)) # no summary
  }
  boot = map_dfr(files, readRDS) # one row per replicate
  ok = boot$chi2[!is.na(boot$chi2)] # replicates with both fits
  tbl = tibble(
    test = 'language + international over the rest of model 6', # as in tab/back_tests.tsv
    chi2_observed = observed$chi2_observed, # observed
    df = df_labels, # parameters added
    p_chisq = pchisq(observed$chi2_observed, df_labels, lower.tail = FALSE), # asymptotic p, for comparison
    n_boot = length(ok), # replicates with both fits
    n_error = sum(is.na(boot$chi2)), # replicates where a fit failed outright
    n_not_pd = sum(!is.na(boot$chi2) & !(boot$pd_reduced & boot$pd_full)), # replicates where a Hessian is not positive definite, usually a variance at 0: the likelihood is still usable, so they are kept
    n_negative = sum(ok < 0), # full fit worse than reduced: an optimiser miss, counted as below observed
    boot_mean = mean(ok), # mean of the null; near df if the chi-squared reference is right
    boot_q95 = quantile(ok, .95, names = FALSE), # 95th percentile of the null
    chisq_q95 = qchisq(.95, df_labels), # the same from the chi-squared reference
    boot_max = if (length(ok) > 0) max(ok) else NA_real_, # largest null value
    n_as_large = sum(ok >= observed$chi2_observed), # null values at least as large as observed
    p_boot = (1 + n_as_large) / (1 + n_boot) # bootstrap p, floor 1 / (1 + n_boot)
  )
  write_tsv(tbl, 'tab/bootstrap_labels.tsv') # tracked
  return(tbl) # summary
}

# -- summary only -- #

if (summary_only) {
  print(summariseBootstrap(), width = Inf) # p value so far
  quit(save = 'no') # nothing else
}

# -- observed models -- #

source('script/fit_gp.R') # d, kernels, back6, back6_no_labels, sdTable

chi2_observed = chiSquared(back6_no_labels, back6) # observed statistic
chi2_observed # should match the last row of tab/back_tests.tsv

# the formula builder reproduces fit_gp.R
stopifnot(
  abs(as.numeric(logLik(fitBack(d, covariates_reduced, K_phon, K_sem))) - as.numeric(logLik(back6_no_labels))) < 1e-3, # reduced
  abs(as.numeric(logLik(fitBack(d, covariates_full, K_phon, K_sem))) - as.numeric(logLik(back6))) < 1e-3 # full
)

# -- simulation parameters, from the fitted reduced model -- #

sds = sdTable(back6_no_labels) |> deframe() # sd per random effect term
X = model.matrix(reformulate(covariates_reduced), d) # fixed effects design
stopifnot(identical(colnames(X), names(fixef(back6_no_labels)$cond))) # same columns as the model

# the word effects' common level is not identified apart from the intercept: the kernels are flat, so their shared component absorbs it
# (intercept about -8, the fitted word effects about +4 on average). fresh draws have mean 0, which would leave the simulated data nearly all front
# and far less informative than the real data. so each draw is centred and set to the fitted level. the test is about differences between words,
# which this leaves alone.
eta_fixed = drop(X %*% fixef(back6_no_labels)$cond) # fixed part of the log-odds, row by row
tag_fitted = ranef(back6_no_labels)$cond$xpostag # fitted suffix tag effects
word_fitted = tibble(
  lemma = d$lemma, # row to word
  effect = predict(back6_no_labels, type = 'link') - eta_fixed - tag_fitted[d$xpostag, '(Intercept)'] # what is left of the fitted log-odds is the word effect
) |>
  summarise(spread = sd(effect), effect = mean(effect), .by = lemma) # one value per word. spread first: summarise evaluates in order, so after effect = mean(effect) the sd would see one value
stopifnot(max(word_fitted$spread) < 1e-6) # constant within word, so the decomposition is right

sim = list(
  eta_fixed = eta_fixed, # fixed part of the log-odds, row by row
  word_level = mean(word_fitted$effect), # fitted level of the word effects
  sd_lemma = sds[['1 | lemma']], # idiosyncratic word sd
  sd_tag = sds[['1 | xpostag']], # suffix tag sd
  sd_phon = sds[['0 + lemma_phon | g']], # phonological kernel sd
  sd_sem = sds[['0 + lemma_sem | g']] # semantic kernel sd
)
sim[-1] # print the level and the sds

L_phon = t(chol(K_phon)) # K = L L', so L z has covariance K
L_sem = t(chol(K_sem)) # same
stopifnot(identical(rownames(K_phon), paste0('lemma_phon', levels(d$lemma)))) # kernel order is word factor order

n_lemmas = nlevels(d$lemma) # words
lemma_index = as.integer(d$lemma) # row to word
tag = factor(d$xpostag) # suffix tags
n_tags = nlevels(tag) # tags
tag_index = as.integer(tag) # row to tag
n_tokens = d$back_count + d$front_count # tokens per row, kept as observed

c(observed = sum(d$back_count) / sum(n_tokens), map_dbl(1:5, \(b) sum(simulateBack(b)$back_count) / sum(n_tokens))) # overall back rate: observed, then five simulated data sets

# -- saved chunks belong to these models -- #

dir.create(boot_dir, recursive = TRUE, showWarnings = FALSE) # chunk folder
observed_file = file.path(boot_dir, 'observed.rds') # observed statistic of the run the chunks belong to
observed = tibble(chi2_observed = chi2_observed, sd_phon = sim$sd_phon, sd_sem = sim$sd_sem) # this run
if (file.exists(observed_file)) {
  old = readRDS(observed_file) # earlier run
  if (!isTRUE(all.equal(old, observed, tolerance = 1e-6))) { # data, distances or models have changed since
    stop('fit/boot holds replicates of different models. Delete fit/boot to start over.')
  }
}
saveRDS(observed, observed_file) # mark the chunks as belonging to these models

# -- bootstrap -- #

n_chunks = ceiling(n_boot / chunk_size) # chunks
start = Sys.time() # for the time estimate
fitted_chunks = 0 # chunks fitted in this run, for the time estimate

for (k in seq_len(n_chunks)) {
  if (file.exists(chunkFile(k))) { # done in an earlier run
    next
  }
  ids = ((k - 1) * chunk_size + 1):min(k * chunk_size, n_boot) # replicates in this chunk
  res = mclapply(ids, runReplicate, mc.cores = n_cores) # forked workers
  res = bind_rows(keep(res, is_tibble)) # drops a worker that crashed
  saveRDS(res, chunkFile(k)) # save the chunk
  fitted_chunks = fitted_chunks + 1 # count it
  per_chunk = difftime(Sys.time(), start, units = 'hours') / fitted_chunks # hours per chunk so far
  message(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), '  chunk ', k, '/', n_chunks, '  max bootstrap chi2 ', round(max(res$chi2, na.rm = TRUE), 1), ' vs observed ', round(chi2_observed, 1), '  about ', round(per_chunk * (n_chunks - k), 1), ' hours to go') # progress
  summariseBootstrap() # tab/bootstrap_labels.tsv, current
}

print(summariseBootstrap(), width = Inf) # final p value
