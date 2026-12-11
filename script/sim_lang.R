# sim_lang.R
#
# simulation check of the p(language) models in fit_gp.R. glmmTMB has no multinomial family, so fit_gp.R fits the multinomial as a
# Poisson model, one row per word x candidate language, with a per-word intercept that absorbs each word's total. the question here
# is whether that recovers a known kernel sd, and whether its kernel test is calibrated. two versions of the word intercept:
#   A: a fixed effect per word, the textbook form of the transformation (Baker 1994). exact without random effects. with them, the
#     word intercept is maximised instead of integrated, and the Laplace step treats each word's total as evidence about the
#     kernel effects.
#   B: a random effect with its sd fixed at 100 (equalto, V_w from fit_gp.R), the version fit_gp.R uses. integrating the word
#     intercept over a wide prior leaves the multinomial likelihood up to a constant.
# the languages are simulated on the real words and the real phonological kernel, from the model that fit_gp.R fits: a log-odds per
#   language at its observed value (the log of its share over English's share), plus one GP draw per language, all six with the
#   same sd. true sd 0 (the null) and 2 (about the estimate on the real data). each simulated data set is fitted with model 1
#   (intercepts only) and model 2 (phon) under both versions, and the phon test is model 1 against model 2.
# what a working version shows: with sd 0, chi-squared values near 0 and no rejections. with sd 2, sd estimates near 2 and a high
#   rejection rate.
# weakness: 12 data sets per setting, the phonological kernel only, and one true sd above 0. enough to tell A and B apart, not to
#   pin down B's power.
#
# in:
#   script/fit_gp.R, sourced: the p(language) data l, languages_l, lemmas_l, the kernel K_phon_l, the word intercept covariance
#     V_w, and sdTable. sourcing runs the whole of fit_gp.R, so it reads everything fit_gp.R reads and rewrites dat/be5_preds.tsv
#     and tab/ with the same contents.
#   fit/sim_lang.rds: saved simulation results. fit/ is not tracked: on a fresh clone, uncomment the simulation block first.
#
# out:
#   fit/sim_lang.rds: one row per simulated data set: the true sd, and for each version the estimated phon sd, the chi-squared of
#     the phon test, and whether both fits reached a proper optimum.
#   tab/language_sim.tsv: summary per true sd and version, tracked.
#
# tools, and why:
#   glmmTMB (loaded by fit_gp.R): the same fitting function and formulas as the p(language) models.
#   chol (base R): a GP draw with covariance K is L z, with L the lower Cholesky factor of K and z standard normal.
#   tidyverse: wrangling and the summary table.
#
# runs in about 10 minutes with the simulation, plus a few minutes for sourcing fit_gp.R. seconds with the results loaded from fit/.

# -- head -- #

# project root and fit_gp.R. glmmTMB and the tidyverse come in with fit_gp.R.

setwd('~/Github/Racz2027vh') # project root

source('script/fit_gp.R') # l, languages_l, lemmas_l, K_phon_l, V_w, sdTable

# -- set-up -- #

# the true log-odds of each language against English, and the Cholesky factor that turns standard normal draws into GP draws.
# both come from the real data and do not change between simulated data sets.

n_words = length(lemmas_l) # 174

shares = l |> # one row per word x candidate language
  distinct(lemma, language) |> # one row per word
  count(language) # words per language

b0 = log(shares$n[match(languages_l, shares$language)] / shares$n[shares$language == 'English']) # log-odds against English, in languages_l order

L = t(chol(K_phon_l)) # lower Cholesky factor: L z has covariance K_phon_l

# -- fun -- #

# simOne
# in: the true kernel sd.
# out: one row: the true sd, then for A and B the estimated phon sd, the phon chi-squared, and whether both fits converged.
# how:
#   1. one GP draw per language over the words: sd x L z, a words x languages matrix.
#   2. add each language's log-odds and take the softmax across languages: each word's probability of each language.
#   3. draw one language per word from those probabilities.
#   4. put it into l: y = 1 on the row of the drawn language, 0 on the other five.
#   5. fit models 1 and 2 under A and under B, as in fit_gp.R.
# the random draws happen in steps 1 and 3 only, in the same order for every data set, so set.seed reproduces every data set.
simOne = function(sd_true) {
  f = sapply(languages_l, \(k) sd_true * as.vector(L %*% rnorm(n_words))) # one GP draw per language, words x languages
  eta = sweep(f, 2, b0, '+') # plus each language's log-odds
  p = exp(eta) / rowSums(exp(eta)) # softmax across languages
  language_sim = languages_l[apply(p, 1, \(pr) sample(6, 1, prob = pr))] # one language per word
  ls = l |>
    mutate(
      language = language_sim[as.integer(lemma)], # simulated language, by kernel position
      y = as.numeric(language == candidate) # 1 for the word's simulated language
    )
  A1 = glmmTMB(y ~ 0 + lemma + candidate, data = ls, family = poisson) # A, intercepts only
  A2 = glmmTMB(y ~ 0 + lemma + candidate + propto(0 + lemma_phon | candidate, K_phon_l), data = ls, family = poisson) # A, phon
  B1 = glmmTMB(y ~ candidate + equalto(0 + lemma_w | g, V_w), data = ls, family = poisson) # B, intercepts only, as lang1
  B2 = glmmTMB(y ~ candidate + equalto(0 + lemma_w | g, V_w) + propto(0 + lemma_phon | candidate, K_phon_l), data = ls, family = poisson) # B, phon, as lang2
  tbl = tibble(
    sd_true = sd_true, # truth
    sd_A = sdTable(A2) |> filter(str_detect(term, 'lemma_phon')) |> pull(sd), # A, estimated phon sd
    sd_B = sdTable(B2) |> filter(str_detect(term, 'lemma_phon')) |> pull(sd), # B, estimated phon sd
    chi2_A = as.numeric(2 * (logLik(A2) - logLik(A1))), # A, phon test
    chi2_B = as.numeric(2 * (logLik(B2) - logLik(B1))), # B, phon test
    ok_A = A1$sdr$pdHess & A2$sdr$pdHess, # A, both fits converged
    ok_B = B1$sdr$pdHess & B2$sdr$pdHess # B, both fits converged
  )
  return(tbl) # one row
}

# -- simulate -- #

# 12 data sets with a true sd of 0, then 12 with a true sd of 2, about 10 minutes. saved to fit/. the simulation stays commented out
# above the readRDS call, which loads the saved result.

# set.seed(1337) # reproduces the data sets
# sim = map_dfr(rep(c(0, 2), each = 12), simOne) # 24 data sets, four fits each
# saveRDS(sim, 'fit/sim_lang.rds')
sim = readRDS('fit/sim_lang.rds') # uncomment the block above to rerun

print(sim, n = Inf) # every data set

# -- summarise -- #

# one row per true sd and version. the sds and chi-squared values are summarised over the data sets where both fits converged.
# the rejection rate uses chi-squared(1) at .05, as the tests in fit_gp.R do.
# a chi-squared below 0 means the phon model fitted worse than the model without it, which it cannot do at its true optimum: an
# optimiser failure. these are counted, not dropped.

sim_summary = sim |>
  pivot_longer(-sd_true, names_to = c('.value', 'version'), names_sep = '_') |> # one row per data set x version: sd, chi2, ok
  summarise(
    runs = n(), # data sets
    converged = sum(ok), # both fits reached a proper optimum
    sd_median = median(sd[ok]), # estimated phon sd
    chi2_median = median(chi2[ok]), # phon test
    significant = sum(chi2[ok] > qchisq(.95, 1)), # rejections at .05
    negative_chi2 = sum(chi2[ok] < -1e-3), # optimiser failures, beyond rounding
    .by = c(sd_true, version)
  ) |>
  arrange(sd_true, version) # A then B within each true sd

sim_summary # print

write_tsv(sim_summary, 'tab/language_sim.tsv') # tracked
