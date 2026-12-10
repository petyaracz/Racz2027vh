# bootstrap_gp.R
#
# parametric bootstrap of the one contested comparison in fit_gp.R: do the etymological labels (language, international) add anything over
# phonological and semantic similarity? reduced: phon + sem + frequency (back6_no_labels). full: phon + sem + frequency + language + international (back6).
# the likelihood ratio test says yes, the BIC Bayes factor says no, so the chi-squared is recalibrated against its own null distribution:
#   1. simulate counts from the fitted reduced model, with new draws of every random effect (word, suffix tag, both kernels)
#   2. refit the reduced and the full model to the simulated counts, record the chi-squared
#   3. repeat; p = (1 + bootstrap chi-squared >= observed) / (1 + replicates)
# why recalibrate: the likelihood ratio test reads its p off a chi-squared distribution with 7 df (6 language contrasts and
# international). that reference is only an approximation, and for a mixed model whose evidence comes from 199 words it may be off.
# the bootstrap builds the reference instead: how large does the chi-squared get when the labels truly add nothing, in data shaped
# exactly like these? the 1 in the p formula counts the observed data as one draw from the null, so p cannot be 0: its floor is
# 1 / (1 + replicates).
# the labels stay attached to their words, so their correlation with phonology is kept: the null is "labels add nothing beyond similarity".
# a permutation of the labels would test "labels unrelated to everything" instead, since it also breaks their link to phonology.
# weakness: the null is conditional on the reduced model being right. if the kernels miss phonology that the labels pick up, the labels get the credit here too.
# the word effects of each simulated data set are centred and set to the fitted level, since that level is not identified apart from the intercept.
# weakness: this conditions on the overall level, a small departure from a pure parametric bootstrap.
#
# in:
#   script/fit_gp.R, sourced: the model data d, the kernels K_phon and K_sem, the fitted back6 and back6_no_labels, and sdTable.
#     sourcing runs the whole of fit_gp.R, so it reads everything fit_gp.R reads (including fit/gp_loo.rds) and rewrites
#     dat/be5_preds.tsv and tab/ with the same contents.
#   fit/boot/: chunks saved by earlier runs, if any. they are skipped, so an interrupted run picks up where it stopped.
#
# out:
#   fit/boot/labels__001.rds, labels__002.rds, ...: one file per chunk of replicates, one row per replicate: the bootstrap
#     chi-squared, whether both fits reached a proper optimum, and the simulated overall back rate.
#   fit/boot/observed.rds: the observed chi-squared and kernel sds of this run. it marks which models the chunks belong to.
#   tab/bootstrap_labels.tsv: the summary and the bootstrap p, tracked. rewritten after every chunk.
#   messages (to fit/bootstrap_log.txt with the command below): one progress line per chunk, with an estimate of the hours left.
#
# tools, and why:
#   glmmTMB (loaded by fit_gp.R): the same fitting function and formulas as the observed models, so the bootstrap chi-squared is
#     computed exactly like the observed one.
#   a hand-written simulator rather than simulate(): it allows the centring step above, and it seeds each replicate by its number,
#     so a replicate gives the same data whichever worker runs it and however many cores there are.
#   parallel::mclapply: forked workers. each fork starts with the parent's objects (data, kernels, Cholesky factors), so nothing
#     has to be shipped to it, and the package comes with R. weakness: forking does not work on Windows, where mc.cores must be
#     1. the alternative, furrr with multisession workers, works everywhere but has to copy the objects and load glmmTMB in
#     every worker.
#   chunked saveRDS: a run takes hours, so replicates are saved in chunks as they finish. a crash, a reboot or a closed laptop
#     loses the chunk in progress at most.
#   tidyverse: wrangling and the summary table.
#
# runs for hours. resumable: each chunk of replicates is saved to fit/boot/ and skipped on the next run.
# the summary in tab/bootstrap_labels.tsv is rewritten after every chunk, so it can be read while the run goes on.
#
# run from the repo root, keeping the machine awake and surviving a closed terminal:
#   nohup caffeinate -i Rscript script/bootstrap_gp.R > fit/bootstrap_log.txt 2>&1 &
#   (nohup: keeps running after the terminal closes. caffeinate -i: macOS, stops the machine from sleeping while idle.
#   > ... 2>&1: printed output and messages both go to the log. &: runs in the background.)
# summarise what is there without fitting anything:
#   Rscript script/bootstrap_gp.R summary
#
# sources fit_gp.R for the data, kernels and observed models (a few minutes). this rewrites dat/be5_preds.tsv and tab/ with the same contents.

# -- head -- #

# project root, the summary switch and packages. glmmTMB is not loaded here: it comes in with fit_gp.R, which the summary does not need.

setwd('~/Github/Racz2027vh') # project root

summary_only = 'summary' %in% commandArgs(trailingOnly = TRUE) # summarise saved replicates, fit nothing

library(tidyverse) # wrangling
library(parallel) # mclapply, forked workers

# -- settings -- #

# the run's parameters, in one place.
# 1,000 replicates: the smallest p a bootstrap can give is 1 / (1 + replicates). with 1,000 that is 1 / 1,001, just under .001.
# chunks of 50: a chunk is what gets saved, so an interrupted run loses at most 50 replicates' work, and the log updates once per chunk.
# the two covariate sets are written out here, not read off the models in fit_gp.R. the observed models block checks that they
#   reproduce those models.

n_boot = 1000 # bootstrap replicates
chunk_size = 50 # replicates per saved file
n_cores = max(1, detectCores() - 1, na.rm = TRUE) # one core left for the machine; detectCores() is NA where the core count cannot be read
boot_dir = 'fit/boot' # chunk files, not tracked
covariates_reduced = 'log_freq' # fixed effects of the reduced model
covariates_full = c('international', 'language', 'log_freq') # fixed effects of the full model: the covariate set of fit_gp.R
df_labels = 7 # parameters the labels add: 6 language contrasts and international

# -- fun -- #

# six helpers. the first four do the work of one replicate, the last two handle the saved chunks.
#   fitBack: fits the p(back) model with a given covariate set and both kernels.
#   chiSquared: the likelihood ratio statistic between two fits.
#   simulateBack: one simulated data set under the null.
#   runReplicate: simulate, fit both models, return one row.
#   chunkFile: the file name of a chunk.
#   summariseBootstrap: reads the saved chunks, computes the bootstrap p, writes tab/bootstrap_labels.tsv.
# simulateBack and runReplicate use objects that are only made further down (d, the kernels, sim, L_phon, L_sem, the index
#   vectors, n_tokens). R looks these up when a function runs, not when it is defined, and the functions only run after the
#   objects exist.

# fitBack
# in: a data set shaped like d, a vector of covariate names, and the two kernels.
# out: the fitted glmmTMB model: word and suffix tag intercepts, both kernels, and the given covariates.
# the formula is pasted together from the covariate names, so one function covers both the reduced and the full model.
# propto() looks its matrix up by name in the formula's environment. as.formula() called here gives the formula this function's
#   frame as its environment, and there K_phon and K_sem are the arguments. so the argument names must match the names in the
#   formula text.
# each fit uses one thread: the parallelism is across replicates (mclapply below), and more threads per worker would compete for
#   the same cores.
fitBack = function(dat, covariates, K_phon, K_sem) {
  f = as.formula(paste0(
    'cbind(back_count, front_count) ~ ', paste(covariates, collapse = ' + '), # fixed part
    ' + (1 | lemma) + (1 | xpostag)', # word and suffix tag intercepts
    ' + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem)' # kernels
  )) # environment is this frame, so propto finds the K arguments
  m = glmmTMB(f, data = dat, family = binomial, control = glmmTMBControl(parallel = 1)) # one thread per worker
  return(m) # fit
}

# chiSquared
# in: the reduced and the full fit. out: 2 x (log-likelihood of the full model - log-likelihood of the reduced model).
# chi-squared of a full model over a reduced one: the statistic test_likelihoodratio reports.
# computed directly, without the rest of the test, to keep each replicate light. it can only be negative if the optimiser missed
# the full model's maximum, since the full model contains the reduced one.
chiSquared = function(reduced, full) {
  return(2 * (as.numeric(logLik(full)) - as.numeric(logLik(reduced)))) # deviance difference
}

# simulateBack
# in: the replicate number b. out: a copy of d with back_count and front_count replaced by simulated counts.
# one data set simulated from the fitted reduced model: new draws of every random effect, then binomial counts on each row's
# observed total. the reduced model is the null: the labels add nothing beyond frequency and the kernels.
#   1. the seed is set from b, so replicate b gives the same data on any worker and with any number of cores.
#   2. draw standard normal vectors for the idiosyncratic word effects, the suffix tag effects and the two kernel effects.
#   3. make the kernel draws correlated: with K = L L' (Cholesky), L z has covariance K. multiply each draw by its fitted sd.
#   4. add the three word effects, centre them, and set their mean to the fitted level of the word effects (see the simulation
#      parameters block for why).
#   5. log-odds of back for each row: fixed part (intercept and frequency) + its word's effect + its suffix tag's effect.
#   6. draw the back count from a binomial on each row's observed token total, the rest are front. the totals are kept as observed,
#      so each simulated row carries as much information as the real one.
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

# runReplicate
# one bootstrap replicate: simulate, refit both models, chi-squared.
# in: the replicate number b. out: one row: the bootstrap chi-squared, whether each fit reached a proper optimum (positive definite
#   Hessian), and the simulated overall back rate.
# a fit that throws an error does not stop the run: the error is caught, and the row gets NA for the chi-squared. these replicates
# are counted in the summary (n_error).
runReplicate = function(b) {
  dat = simulateBack(b) # data under the null
  m0 = tryCatch(fitBack(dat, covariates_reduced, K_phon, K_sem), error = \(e) NULL) # reduced
  m1 = tryCatch(fitBack(dat, covariates_full, K_phon, K_sem), error = \(e) NULL) # full
  if (is.null(m0) || is.null(m1)) { # either fit failed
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

# chunkFile
# in: a chunk number k. out: its file path. zero-padded, so the files sort in chunk order.
chunkFile = function(k) {
  return(file.path(boot_dir, sprintf('labels__%03d.rds', k))) # e.g. fit/boot/labels__001.rds
}

# summariseBootstrap
# p value from whatever chunks are saved.
# in: nothing, it reads fit/boot/. out: a one-row summary, also written to tab/bootstrap_labels.tsv. nothing if no chunk is saved.
# it needs only the saved files, not the models, so it can run while the bootstrap is still going (the summary option below).
# besides the bootstrap p, it reports how the null compares with the chi-squared(7) reference: if the reference were right, the
#   bootstrap mean would be near 7 and its 95th percentile near qchisq(.95, 7) = 14.07.
# replicates with a Hessian that is not positive definite are kept, and so are negative chi-squared values (counted as below the
#   observed value). replicates where a fit failed outright are left out of the p and counted separately.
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

# with the summary argument, the script summarises what is saved and stops. this comes before fit_gp.R is sourced, so it takes
# seconds, fits nothing, and leaves fit_gp.R's outputs alone.

if (summary_only) { # Rscript script/bootstrap_gp.R summary
  print(summariseBootstrap(), width = Inf) # p value so far
  quit(save = 'no') # nothing else
}

# -- observed models -- #

# fit_gp.R is sourced for the data, the kernels and the two observed models. it also loads glmmTMB, performance and broom.mixed.
# the observed statistic is the chi-squared of the label test: the same comparison as the last row of tab/back_tests.tsv.
# then a check that fitBack builds the same models as fit_gp.R: both models are refitted to the real data through fitBack, and their
# log-likelihoods must match those of the observed models. otherwise the bootstrap would recalibrate a different comparison.

source('script/fit_gp.R') # d, kernels, back6, back6_no_labels, sdTable

chi2_observed = chiSquared(back6_no_labels, back6) # observed statistic
chi2_observed # should match the last row of tab/back_tests.tsv

# the formula builder reproduces fit_gp.R
stopifnot(
  abs(as.numeric(logLik(fitBack(d, covariates_reduced, K_phon, K_sem))) - as.numeric(logLik(back6_no_labels))) < 1e-3, # reduced
  abs(as.numeric(logLik(fitBack(d, covariates_full, K_phon, K_sem))) - as.numeric(logLik(back6))) < 1e-3 # full
)

# -- simulation parameters, from the fitted reduced model -- #

# everything simulateBack needs, taken from back6_no_labels: the fixed part of the log-odds, the level of the word effects, the
# four random effect sds, the Cholesky factors of the kernels, and index vectors that map rows to words and suffix tags.
# sds: one per random effect term, named by term label, e.g. '1 | lemma'.
# X: the fixed effects design of the reduced model (intercept and log frequency), checked against the model's coefficient names.

sds = sdTable(back6_no_labels) |> deframe() # sd per random effect term
X = model.matrix(reformulate(covariates_reduced), d) # fixed effects design
stopifnot(identical(colnames(X), names(fixef(back6_no_labels)$cond))) # same columns as the model

# the word effects' common level is not identified apart from the intercept: the kernels are flat, so their shared component absorbs it
# (intercept about -8, the fitted word effects about +4 on average). fresh draws have mean 0, which would leave the simulated data nearly all front
# and far less informative than the real data. so each draw is centred and set to the fitted level. the test is about differences between words,
# which this leaves alone.
# the fitted word effects are found by subtraction: the model's fitted log-odds for a row, minus the fixed part, minus the row's
# suffix tag effect, leaves the sum of the word's three effects (idiosyncratic, phonological, semantic). that sum has to be the same
# on every row of a word, which is checked. their mean over words is the level the simulated word effects are set to.
eta_fixed = drop(X %*% fixef(back6_no_labels)$cond) # fixed part of the log-odds, row by row
tag_fitted = ranef(back6_no_labels)$cond$xpostag # fitted suffix tag effects
word_fitted = tibble(
  lemma = d$lemma, # row to word
  effect = predict(back6_no_labels, type = 'link') - eta_fixed - tag_fitted[d$xpostag, '(Intercept)'] # what is left of the fitted log-odds is the word effect
) |>
  summarise(spread = sd(effect), effect = mean(effect), .by = lemma) # one value per word. spread first: summarise evaluates in order, so after effect = mean(effect) the sd would see one value
stopifnot(max(word_fitted$spread) < 1e-6) # constant within word, so the decomposition is right

# the simulation parameters, in one list. printed without the row-by-row fixed part, so the level and the sds can be checked by eye.
sim = list(
  eta_fixed = eta_fixed, # fixed part of the log-odds, row by row
  word_level = mean(word_fitted$effect), # fitted level of the word effects
  sd_lemma = sds[['1 | lemma']], # idiosyncratic word sd
  sd_tag = sds[['1 | xpostag']], # suffix tag sd
  sd_phon = sds[['0 + lemma_phon | g']], # phonological kernel sd
  sd_sem = sds[['0 + lemma_sem | g']] # semantic kernel sd
)
sim[-1] # print the level and the sds

# the Cholesky factor L of each kernel turns independent standard normal draws into draws correlated like the kernel. chol() gives
# the upper triangular factor, so it is transposed. the kernels' rows must be in the order of the word factor, which is checked.
L_phon = t(chol(K_phon)) # K = L L', so L z has covariance K
L_sem = t(chol(K_sem)) # same
stopifnot(identical(rownames(K_phon), paste0('lemma_phon', levels(d$lemma)))) # kernel order is word factor order

# index vectors: which word and which suffix tag each row belongs to, so that per-word and per-tag draws can be spread onto rows.
# the token total of each row is kept as observed.
n_lemmas = nlevels(d$lemma) # words
lemma_index = as.integer(d$lemma) # row to word
tag = factor(d$xpostag) # suffix tags
n_tags = nlevels(tag) # tags
tag_index = as.integer(tag) # row to tag
n_tokens = d$back_count + d$front_count # tokens per row, kept as observed

# sanity check before hours of fitting: the overall back rate of five simulated data sets should be in the region of the observed one.
c(observed = sum(d$back_count) / sum(n_tokens), map_dbl(1:5, \(b) sum(simulateBack(b)$back_count) / sum(n_tokens))) # overall back rate: observed, then five simulated data sets

# -- saved chunks belong to these models -- #

# a resumed run adds to the chunks already in fit/boot. that is only right if they were simulated from the same models. the
# observed chi-squared and the two kernel sds act as a fingerprint of the models: if the data, the distances or the models change,
# so do they, and the script stops rather than mix replicates from two different nulls. on a first run the fingerprint is saved.

dir.create(boot_dir, recursive = TRUE, showWarnings = FALSE) # chunk folder
observed_file = file.path(boot_dir, 'observed.rds') # observed statistic of the run the chunks belong to
observed = tibble(chi2_observed = chi2_observed, sd_phon = sim$sd_phon, sd_sem = sim$sd_sem) # this run
if (file.exists(observed_file)) { # chunks from an earlier run may exist
  old = readRDS(observed_file) # earlier run
  if (!isTRUE(all.equal(old, observed, tolerance = 1e-6))) { # data, distances or models have changed since
    stop('fit/boot holds replicates of different models. Delete fit/boot to start over.')
  }
}
saveRDS(observed, observed_file) # mark the chunks as belonging to these models

# -- bootstrap -- #

# the replicates run in chunks. for each chunk that is not saved yet:
#   1. its replicate numbers, e.g. 51 to 100 for chunk 2. the last chunk stops at n_boot.
#   2. mclapply runs runReplicate on them across n_cores forked workers.
#   3. a worker that died returns an error object rather than a tibble. these are dropped, so the chunk saves what it has.
#   4. the chunk is saved, a progress line goes to the log (time, chunk, largest bootstrap chi-squared in the chunk against the
#      observed one, estimated hours left), and the summary table is rewritten.
# the time estimate counts only chunks fitted in this run, so chunks skipped from an earlier run do not make it look faster.
# the progress line puts each chunk's largest bootstrap chi-squared next to the observed one: a running check on whether any null
# replicate reaches the observed value.

n_chunks = ceiling(n_boot / chunk_size) # chunks
start = Sys.time() # for the time estimate
fitted_chunks = 0 # chunks fitted in this run, for the time estimate

for (k in seq_len(n_chunks)) { # every chunk, in order
  if (file.exists(chunkFile(k))) { # done in an earlier run
    next # skip it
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
