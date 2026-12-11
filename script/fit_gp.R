# fit_gp.R
#
# one-step models of two outcomes, each from the phonological and the semantic similarity between words:
#   p(back): a word's preference for back over front suffixes, from corpus counts (fotelban vs fotelben).
#   p(language): a word's source language, one of English, German, French, Latin, Yiddish and Italian.
# the distances enter the model of the counts directly, and nothing estimated is treated as known.
# the model, in words:
# this is a spatial GLMM (as in Diggle, Tawn & Moyeed 1998) with words in place of places. in a spatial GLMM every location gets a
# random effect, and two locations' effects are more strongly correlated the closer the locations are on the map. a random effect
# with that kind of covariance is a Gaussian process (GP). here the map is a similarity space: phonological (alignment distances
# between transcriptions) or semantic (distances between word2vec vectors). each word gets one random effect per space, and words
# that are close in a space get similar effects. if the variance of that effect is above 0, similar words behave alike.
# the covariance of a similarity effect is sd^2 x K. K is the Gaussian kernel of the distances, K_ij = exp(-d_ij^2 / (2 sigma^2)):
# a correlation matrix with 1 on the diagonal, near 1 for close words and near 0 for distant ones. sigma sets how fast the
# correlation falls with distance. sd sets how large the effect is, on the log-odds scale. sigma is fixed in advance at the median
# pairwise distance, so it never sees the outcome. the sds are estimated in every fit. each kernel test is then a test of one variance.
# the GP gives a likelihood, so the similarity spaces can be tested and compared inside one model of the counts.
#
# in:
#   dat/be4_filt.tsv: modelling data, one row per word (lemma) x suffix tag (xpostag): back_count and front_count, plus word-level
#     columns repeated on each of the word's rows: transcribed, language, international, llfpm10 (log10 frequency per million),
#     label (colloquial / educated / NA).
#   dat/word_distances.tsv.gz: phonological distances from janet (calculate_phon_distances.R). long format: word1, word2, phon_dist,
#     every ordered pair, zero diagonal included. keyed on the transcription, not the lemma.
#   dat/semantic_distances_ignore_colname.tsv.gz: cosine distances between word2vec vectors, same long format, keyed on lemma.
#     the value column is also called phon_dist, hence the file name.
#   fit/gp_loo.rds: saved leave-one-out predictions. fit/ is not tracked: on a fresh clone, uncomment the refit block first.
#
# out:
#   printed: kernel diagnostics, likelihood ratio tests and Bayes factors, AIC and BIC, random effect sds, fixed effects,
#     sensitivity check.
#   dat/be5_preds.tsv: be4_filt.tsv plus three word-level columns, repeated on each of the word's rows: pred_gp_loo_phon and
#     pred_gp_loo_sem (the word's log-odds of back, predicted from its neighbours only) and ranint (its fitted log-odds of back
#     from model 1). read by vis.R.
#   tab/: ten tables, listed in the write block at the end.
#   bootstrap_gp.R sources this script and uses d, K_phon, K_sem, back6, back6_no_labels and sdTable from it.
#
# tools, and why:
#   glmmTMB: fits binomial and Poisson GLMMs by maximum likelihood (Laplace approximation) and has propto(), a random effect term whose
#     covariance is a given matrix times one estimated variance. with the kernel as that matrix, this is a GP with sigma fixed.
#     lme4 cannot take a given covariance matrix. glmmTMB's own spatial terms (gau(), exp()) take coordinates and estimate the
#     range, i.e. sigma, from the outcome, which is what fixing sigma avoids.
#     weakness: propto() is marked experimental. on simulated data it recovered the kernel sds but not a small idiosyncratic sd
#     (a check made while developing fit_gp_prototype.R, not in the repo). alternatives: spaMM's corrMatrix() term does the same job. brms with gr(lemma, cov = K) is Bayesian, much slower,
#     and compares models by LOO or Bayes factors, not by likelihood ratio tests.
#   performance: likelihood ratio tests (test_likelihoodratio), BIC Bayes factors (test_bf), AIC and BIC (compare_performance).
#     in-house default, and it takes glmmTMB fits as they are.
#   broom.mixed: fixed effect tables. the confidence intervals are computed by hand, see fixefTable.
#   tidyverse: wrangling. the matrix algebra (eigen, solve, cov2cor) is base R, so nothing else is needed for it.
#
# runs in about two minutes with the leave-one-out refits loaded from fit/. refitting them adds about 15 minutes.

# -- head -- #

# project root, seed and packages. every path below is relative to the project root.

setwd('~/Github/Racz2027vh') # project root

set.seed(1337) # nothing here is random, kept for consistency
library(tidyverse) # wrangling
library(glmmTMB) # model fitting
library(performance) # model comparison
library(broom.mixed) # tidy estimates

# -- fun -- #

# six helpers, in two groups.
#
# the first three turn a long table of pairwise distances into a kernel that glmmTMB can use as a covariance matrix:
#   buildDistMatrix: long table to square distance matrix, rows and columns in a fixed word order.
#   embedDistances: distance matrix to Euclidean distance matrix. needed for phonology only.
#   buildKernel: Euclidean distance matrix plus sigma to Gaussian kernel, a correlation matrix named the way glmmTMB expects.
# they are functions because they run on both similarity spaces, and buildKernel runs again at other sigmas in the sensitivity check.
#
# the last three turn fitted models into rows of the output tables:
#   sdTable: random effect sds.
#   fixefTable: fixed effects with 95% intervals.
#   compareModels: likelihood ratio test and Bayes factor for a pair of models.
# they are functions because they run on every fitted model and every tested pair of models.
#
# the workflow below: read the data and the distances, check them, build the two kernels, fit the models, compare them, check how
# much the comparisons depend on sigma and on how the distances were made Euclidean, predict each word from its neighbours only,
# write the tables.

# buildDistMatrix
# in: a long distance table (word1, word2, phon_dist) with every ordered pair, and a vector of words.
# out: a square matrix of distances, one row and one column per word, both in the order of `words`.
# glmmTMB needs the kernel's rows and columns to line up with the levels of the word factor. pivot_wider orders the columns by first
# appearance in the table, not by `words`, so the last step reorders rows and columns explicitly.
buildDistMatrix = function(dist, words) {
  m = dist |> # long table: word1, word2, phon_dist
    filter(word1 %in% words, word2 %in% words) |> # modelled words only
    pivot_wider(names_from = word2, values_from = phon_dist) |> # one column per word2
    column_to_rownames('word1') |> # word1 to rownames
    as.matrix() # square matrix
  m = m[words, words] # fix order
  return(m) # distance matrix
}

# embedDistances
# in: a square distance matrix that may not be Euclidean. the janet alignment distances are not.
# out: a Euclidean distance matrix built from it by classical scaling, same dimnames. attribute neg_share: the share of the
#   distance structure that could not be kept.
# why: the Gaussian kernel is a valid covariance matrix at every sigma if and only if the distances are Euclidean, i.e. the words
#   can be placed as points in some space so that the distances are the straight-line distances between them (Schoenberg's
#   theorem). alignment distances cannot be placed like that. so the words are placed as well as classical scaling can, and the
#   distances are measured again between the placed points.
# how (classical scaling, also called Torgerson scaling or metric MDS):
#   1. square the distances and double-centre them: B = -1/2 J D^2 J, where J subtracts the row and column means. if D were
#      Euclidean, B would hold the inner products of the centred word coordinates, and none of its eigenvalues would be negative.
#   2. eigendecompose B. the negative eigenvalues are the part of D that no space can hold.
#   3. keep the dimensions with positive eigenvalues. a word's coordinate on a dimension is its eigenvector entry times the square
#      root of the eigenvalue.
#   4. take the straight-line distances between those coordinates.
# neg_share is the summed size of the negative eigenvalues over the summed size of all eigenvalues.
# weakness: every distance grows, since the dropped dimensions only ever subtract from a squared distance. the closest pairs grow
#   most in relative terms, so nearest neighbours are kept least faithfully. the alternative, repairing the kernel instead of the
#   distances, is run in the sensitivity check.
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

# buildKernel
# in: a distance matrix, sigma, and a prefix for the dimnames ('lemma_phon', 'lemma_sem').
# out: the Gaussian kernel as a correlation matrix. attribute neg_share: the share of the kernel's spectrum that was negative and
#   had to be clipped.
# how:
#   1. K_ij = exp(-d_ij^2 / (2 sigma^2)): 1 on the diagonal, falling towards 0 as distance grows. at a distance of sigma it has
#      fallen to exp(-1/2) = 0.61. the same kernel as KRR.
#   2. eigenvalues below 1e-6 are raised to 1e-6 and the matrix is rebuilt, so that it is strictly positive definite for fitting.
#      on Euclidean distances this only removes rounding error. on the raw distances (sensitivity check) it removes a real
#      negative part.
#   3. cov2cor rescales the matrix to unit diagonal again, which the clip can disturb slightly. with a unit diagonal, the sd that
#      glmmTMB estimates for the term is the sd of the similarity effect on the log-odds scale.
#   4. the dimnames become prefix + word, e.g. 'lemma_phonfotel'. a term 0 + lemma_phon | g has one model matrix column per word,
#      named like that, and glmmTMB expects the matrix's dimnames to match those column names.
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

# sdTable
# in: a fitted glmmTMB model.
# out: one row per random effect term: its label (e.g. '1 | lemma', '0 + lemma_phon | g') and its sd on the log-odds scale.
# for a propto term, VarCorr gives one sd per word. they are all the same number, because the kernel has a unit diagonal and the
# term has one free variance, so the first one is taken.
sdTable = function(m) {
  tbl = tibble(
    term = names(m$modelInfo$reStruc$condReStruc), # term labels, e.g. '0 + lemma_phon | g', in the order of VarCorr
    sd = map_dbl(VarCorr(m)$cond, \(x) attr(x, 'stddev')[1]) # first sd of each term: a propto term has a single free sd
  )
  return(tbl) # sds
}

# fixefTable
# in: a fitted glmmTMB model.
# out: one row per fixed effect: estimate, standard error and Wald 95% interval (estimate +/- 1.96 x se), on the log-odds scale.
# the intervals are computed by hand because tidy(conf.int = TRUE) fails on models with a propto term. Wald is also the default
# interval that tidy would give for glmmTMB fixed effects.
fixefTable = function(m) {
  tbl = tidy(m, effects = 'fixed') |> # term, estimate, std.error and test statistics
    mutate(
      conf.low = estimate - qnorm(.975) * std.error, # lower
      conf.high = estimate + qnorm(.975) * std.error # upper
    ) |>
    select(term, estimate, std.error, conf.low, conf.high) # estimates and intervals
  return(tbl) # estimates
}

# compareModels
# in: two fitted models, the reduced one first, and whether they are nested (the reduced model is the full one minus some terms).
# out: one row: parameters added (df_diff), likelihood ratio chi-squared and p, the natural log of the Bayes factor, and the
#   Bayes factor itself.
# likelihood ratio test: do the added terms improve the fit by more than chance would? it needs nested models. a kernel adds 1 df
#   and is tested at a variance of 0, the edge of the range a variance can take. there the chi-squared(1) reference is too strict
#   (the right null is a 50:50 mix of 0 and chi-squared(1)), so the p reported is about twice the correct one: conservative.
# Bayes factor: the BIC approximation, exp((BIC_reduced - BIC_full) / 2), full over reduced, so above 1 favours the full model.
#   it also works for models that are not nested. glmmTMB counts n as rows (11,855), not words (199), so BIC charges every added
#   parameter more than a word-level term arguably deserves, and the Bayes factors lean towards the reduced model.
# test_bf makes its first model the reference, so its row 2 is full over reduced.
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

# the modelling data and the two long distance tables. the distance tables may hold words that are not modelled: buildDistMatrix
# keeps only the modelled ones.

d = read_tsv('dat/be4_filt.tsv') # lemma x suffix tag counts
ph_dist = read_tsv('dat/word_distances.tsv.gz') # phonological distances, keyed on transcribed
s_dist = read_tsv('dat/semantic_distances_ignore_colname.tsv.gz') # cosine distances, keyed on lemma (value column is called phon_dist, ignore)

# -- check input -- #

# everything below assumes a few things about the input. they are checked first, and the script stops if one fails.
# lemma_key is the one-row-per-word table. it fixes the word order of every kernel and model factor, and it is where words are
# counted (rare languages), where frequency is centred, and where the p(language) data come from. it only has one row per word if
# the word-level columns are constant within each word, which is the third check.
# the checks, and what would go wrong without each:
#   1. one row per word x suffix tag: a duplicated row would count the same tokens twice.
#   2. no row with zero tokens: it carries no information, and it should not exist, since a suffix tag is only kept for a word if
#      it is attested.
#   3. word-level columns constant within word: otherwise a word would appear twice in lemma_key and twice in the kernels, which
#      would then be singular.
#   4. transcriptions unique: the phonological distances are keyed on transcription and relabelled by lemma below, by position.
#      two words with one transcription would share a row of distances.
#   5. and 6. every word has phonological and semantic distances: otherwise its row of the distance matrix would be missing.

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

# in this block the two long distance tables become two square, Euclidean distance matrices over the same words, in the same order.
# first, the raw matrices. phonological distances are looked up by transcription and then relabelled by lemma. semantic distances
#   are looked up by lemma directly. the word order is lemma_key's, and it is kept for every matrix, factor and kernel from here on.
# then, sanity checks: no missing pair, symmetric, zero diagonal. any distance has these properties, so a failure means a broken file.
# then, the repair. the Gaussian kernel is only a valid covariance matrix on Euclidean distances (see embedDistances).
#   phonological: alignment distances are not Euclidean. toy case: A, B and C are each 2 apart, and D is 1 from each. no set of
#     points does this, since the centre of a triangle with sides of 2 is 1.15 from each corner, not 1. classical scaling gives a
#     Euclidean version of the distances, once, before sigma is chosen, without looking at the outcome.
#   semantic: cosine distance c = 1 - cos(angle) is half the squared straight-line distance between the word vectors, once they are
#     normalised to length 1. squaring it again in the kernel breaks the kernel. sqrt(2c), the chord distance, is the straight-line
#     distance itself: Euclidean exactly, no repair. in the kernel it becomes exp(-c / sigma^2), so the cosine distance enters once.
# weakness: for phonology, classical scaling drops about a quarter of the distance structure (phon_distance_share_dropped in
#   tab/hyperparameters.tsv). the result still correlates at about 0.97 with the alignment distances (phon_euclidean_vs_alignment_r).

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

# in this block the distance matrices become kernels: the correlation matrices of the similarity effects.
# sigma is the median pairwise distance of each matrix (the median heuristic). with it, the median word pair correlates at
#   exp(-1/2) = 0.61. it comes from the distances alone, so it does not look at the outcome, and it is the same in every model.
#   why not tune it: choosing sigma by likelihood would select it on the counts, which the 1-df tests do not account for. and when
#   a kernel's sd is 0, sigma has no effect on the model at all, so it cannot be tested together with the sd.
#   weakness: if the median is far from the best sigma, the tests lose power. the sensitivity check refits at half and double sigma.
#   weakness: at the median the kernels are fairly flat (most pairs correlate at between about 0.5 and 0.75), so they share a
#   large common component that trades off with the model intercept. the intercept is poorly identified once a kernel is in the
#   model. do not interpret it.
# the phon x sem kernel is the elementwise product of the two. a product of two valid kernels is valid (Schur product theorem), and
#   its diagonal is 1 x 1 = 1. two words correlate under it only if they are close in both spaces: the kernel version of a
#   phon x sem interaction.
# hyper collects the diagnostics written to tab/hyperparameters.tsv: how much classical scaling dropped and how close its result is
#   to the alignment distances, the two sigmas, and how much the clip in buildKernel removed (0 up to rounding, since the
#   distances are now Euclidean).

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
    length(lemmas), # number of words
    attr(D_phon, 'neg_share'), # from embedDistances
    cor(D_phon_raw[upper.tri(D_phon_raw)], D_phon[upper.tri(D_phon)]), # Pearson r over word pairs, each pair once
    sigma_phon, # phonological sigma
    sigma_sem, # semantic sigma
    attr(K_phon, 'neg_share'), # from buildKernel
    attr(K_sem, 'neg_share') # from buildKernel
  )
)

hyper # print

# -- model data -- #

# two data sets: d for p(back), one row per word x suffix tag, and l for p(language), one row per word x candidate language.
# languages with fewer than 5 words are merged into Other. a language with one word would be a free dummy for that word and would
#   take its variance away from the kernels. words are counted in lemma_key, not in d, since a word has many rows in d.
#   weakness: Other is a mixed bag.
# English is the baseline language: it has the most words.
# frequency is centred over words, not rows, so that 0 is the average word, and words with many suffix tags do not count more.
# the word factor is copied three times (lemma_phon, lemma_sem, lemma_int), one copy per kernel term. each copy gives its term its
#   own model matrix column names (lemma_phon..., lemma_sem..., lemma_int...), which match the dimnames of its kernel. the
#   original, lemma, carries the idiosyncratic word intercept (1 | lemma).
# g is a factor with a single level. a term 0 + lemma_phon | g then has one group and one coefficient per word, so all the words'
#   kernel effects are one draw from a multivariate normal with covariance sd^2 x K_phon. this is how a GP over words is written
#   as a random effect. each row picks up its own word's effect through the model matrix.
# all factor levels are set in kernel order, so that level i of every word factor is row i of every kernel.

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

# p(language) data: the words from six source languages, English, German, French, Latin, Yiddish and Italian. the others (Other
#   and the languages with under 5 words) are left out. one categorical outcome per word.
# glmmTMB has no multinomial family, so the multinomial is fitted as a Poisson model, the multinomial-Poisson transformation
#   (Baker 1994): one row per word x candidate language, y = 1 for the word's own language and 0 for the other five, log link.
#   Poisson counts conditioned on their total are multinomial. a word intercept absorbs each word's total, which is always 1, so
#   what is left is the multinomial likelihood.
# the word intercept is a random effect with its sd fixed at 100, not a fixed effect per word. a fixed word intercept is maximised
#   instead of integrated, so the Laplace step treats the word total as evidence about the kernel effects and pulls the kernel sds
#   to 0: in a small simulation (sim_lang.R) with a true kernel sd of 2, it estimated about 0 in 11 of 12 runs. integrated over
#   a wide prior, the word intercept leaves the multinomial likelihood up to a constant, which cancels in every comparison below.
# equalto() gives the word intercept a fixed covariance, 100^2 x identity: sd 100, words independent. glmmTMB's map argument cannot
#   fix it, since glmmTMB rebuilds the map whenever a propto() term is in the model.
#   weakness: 100 is a convention. the prior has to be wide: it penalises words whose intercept is far from the others', and the
#   kernel models spread the word intercepts more, so a narrow prior costs them more. at sd 10 the kernel chi-squared values were up
#   to 2 lower and the kernel sds about 0.5 lower. from sd 30 up nothing changes (checked up to 1000).
# candidate is the language a row stands for. English is its baseline, as in d.
# the kernels are cut from the full kernels, as before: a submatrix of a valid covariance matrix is valid, and sigma stays the one
#   computed over all words. there is no product kernel: p(language) is not tested for a phon x sem interaction.

languages_l = c('English', 'German', 'French', 'Latin', 'Yiddish', 'Italian') # outcome levels, by number of words

lemmas_l = lemmas[lemmas %in% lemma_key$lemma[lemma_key$language %in% languages_l]] # lemmas from these languages, in kernel order

l = lemma_key |> # one row per lemma, languages not merged
  filter(language %in% languages_l) |> # six languages
  select(lemma, language) |> # word and its source language
  crossing(candidate = languages_l) |> # one row per word x candidate language
  mutate(
    y = as.numeric(language == candidate), # 1 for the word's own language, 0 for the other five
    candidate = fct_relevel(factor(candidate), 'English'), # English (largest) is the baseline
    lemma = factor(lemma, levels = lemmas_l), # same order as the kernels
    lemma_w = lemma, # copy for the word intercept term
    lemma_phon = lemma, # copy for the phonological kernel term
    lemma_sem = lemma, # copy for the semantic kernel term
    g = factor(1) # single group, for the word intercept term
  )

V_w = diag(100^2, length(lemmas_l)) # word intercept covariance: sd 100, words independent
dimnames(V_w) = list(paste0('lemma_w', lemmas_l), paste0('lemma_w', lemmas_l)) # match model matrix column names

K_phon_l = K_phon[paste0('lemma_phon', lemmas_l), paste0('lemma_phon', lemmas_l)] # modelled lemmas only: a submatrix of a valid kernel is valid
K_sem_l = K_sem[paste0('lemma_sem', lemmas_l), paste0('lemma_sem', lemmas_l)] # same

# -- predicting p(fotelban) -- #

# the outcome: for each word x suffix tag row, back tokens (fotelban) against front tokens (fotelben). binomial, logit link, so all
#   estimates are on the log-odds scale of back.
# every model has a word intercept, (1 | lemma), for each word's own preference, and a suffix tag intercept, (1 | xpostag), since
#   some suffixes take back forms more often than others. on top of these, three things go in or out: the phonological kernel,
#   the semantic kernel, and the covariates (international, source language, centred log frequency).
# the models are a factorial design, not a search for the best model. each comparison answers one question, e.g. "does semantics
#   add anything once phonology and the covariates are in?" (model 7 against model 6). a term is supported if it adds something
#   in every context it is tested in.
#
#   model | kernels                 | covariates
#   1     | none                    | no
#   2     | phon                    | no
#   3     | sem                     | no
#   4     | none                    | yes
#   5     | phon + sem              | no
#   6     | phon + sem              | yes
#   7     | phon                    | yes
#   8     | sem                     | yes
#   9     | phon + sem + phon x sem | no
#   10    | phon + sem + phon x sem | yes
#
# then four refits of model 6, each without part of the covariates, to test that part over everything else: without international,
#   without language, without frequency, and without both etymological labels (language and international). the last one is the
#   reduced model of the label test, which bootstrap_gp.R recalibrates.
# all fits use glmmTMB's defaults: Laplace approximation over the random effects, maximum likelihood.

# model 1: intercepts only. word and suffix tag intercepts, nothing else: the reduced model of the "over intercepts" tests
back1 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag), data = d, family = binomial)

# model 2: phon. model 1 plus the phonological kernel: do phonologically similar words prefer back suffixes alike?
back2 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon), data = d, family = binomial)

# model 3: sem. model 1 plus the semantic kernel: the same question for semantically similar words
back3 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 4: international + language + frequency. model 1 plus the covariates, no kernel: what etymology and frequency do on their own
back4 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag), data = d, family = binomial)

# model 5: phon + sem. both kernels compete for the same word variation
back5 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 6: phon + sem + international + language + frequency. every main term: the estimates are reported from this model
back6 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 7: phon + international + language + frequency. model 6 without the semantic kernel
back7 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon), data = d, family = binomial)

# model 8: sem + international + language + frequency. model 6 without the phonological kernel
back8 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# model 9: phon + sem + phon x sem. model 5 plus the product kernel: do words close in both spaces at once behave alike beyond what each space gives?
back9 = glmmTMB(cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem) + propto(0 + lemma_int | g, K_int), data = d, family = binomial)

# model 10: phon + sem + phon x sem + international + language + frequency. model 6 plus the product kernel
back10 = glmmTMB(cbind(back_count, front_count) ~ international + language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem) + propto(0 + lemma_int | g, K_int), data = d, family = binomial)

# model 6 without one covariate at a time: which covariate carries what the covariates add
back6_no_international = glmmTMB(cbind(back_count, front_count) ~ language + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial) # 1 df
back6_no_language = glmmTMB(cbind(back_count, front_count) ~ international + log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial) # 6 df: one contrast per language against English
back6_no_freq = glmmTMB(cbind(back_count, front_count) ~ international + language + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial) # 1 df

# model 6 without the etymological labels (language, international): the contested comparison, recalibrated by bootstrap_gp.R
back6_no_labels = glmmTMB(cbind(back_count, front_count) ~ log_freq + (1 | lemma) + (1 | xpostag) + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem), data = d, family = binomial)

# the ten models of the design, named, so that the tables below carry the model names
back_models = list(back1 = back1, back2 = back2, back3 = back3, back4 = back4, back5 = back5, back6 = back6, back7 = back7, back8 = back8, back9 = back9, back10 = back10) # for the tables

# convergence: a positive definite Hessian at the optimum means the optimiser reached a proper maximum and the standard errors can
# be computed. a FALSE here often means a parameter that is not identified
map_lgl(back_models, \(m) m$sdr$pdHess) # all TRUE: each fit converged to a proper optimum

# the comparisons. each row is named "X over Y": the reduced model has Y, the full model has Y and X, so the test asks whether X adds
# anything over Y. compareModels takes the reduced model first. "phon vs sem" compares two models that are not nested (neither is
# the other minus some terms), so it gets a Bayes factor only.
# how to read them: a kernel adds 1 df, a variance tested at its boundary, so p is conservative. the Bayes factors lean towards
# the reduced model (BIC counts rows, not words). if the likelihood ratio test, AIC and the Bayes factor agree, the conclusion is safe.
tests_back = bind_rows(
  'phon over intercepts' = compareModels(back1, back2), # 1 vs 2
  'sem over intercepts' = compareModels(back1, back3), # 1 vs 3
  'phon vs sem' = compareModels(back3, back2, nested = FALSE), # not nested: Bayes factor only, phon over sem
  'covariates over intercepts' = compareModels(back1, back4), # 1 vs 4
  'sem over phon' = compareModels(back2, back5), # 2 vs 5
  'phon over sem' = compareModels(back3, back5), # 3 vs 5
  'phon over covariates' = compareModels(back4, back7), # 4 vs 7
  'sem over covariates' = compareModels(back4, back8), # 4 vs 8
  'sem over phon + covariates' = compareModels(back7, back6), # 7 vs 6
  'phon over sem + covariates' = compareModels(back8, back6), # 8 vs 6
  'covariates over phon' = compareModels(back2, back7), # 2 vs 7
  'covariates over sem' = compareModels(back3, back8), # 3 vs 8
  'covariates over phon + sem' = compareModels(back5, back6), # 5 vs 6
  'phon x sem over phon + sem' = compareModels(back5, back9), # 5 vs 9
  'phon x sem over phon + sem + covariates' = compareModels(back6, back10), # 6 vs 10
  'international over the rest of model 6' = compareModels(back6_no_international, back6), # drop-one refit vs 6
  'language over the rest of model 6' = compareModels(back6_no_language, back6), # drop-one refit vs 6
  'frequency over the rest of model 6' = compareModels(back6_no_freq, back6), # drop-one refit vs 6
  'language + international over the rest of model 6' = compareModels(back6_no_labels, back6), # the label test, see bootstrap_gp.R
  .id = 'test' # row names to a column
)

tests_back # print

# AIC and BIC over the ten models. AIC charges 2 per parameter, BIC log(n) per parameter, with n counted as rows. both are
# marginal: the random effects are integrated out. AIC matters most for the comparisons that are not nested, where there is no
# likelihood ratio test: phon (2) vs sem (3) above all.
ic_back = compare_performance(back1, back2, back3, back4, back5, back6, back7, back8, back9, back10, metrics = c('AIC', 'BIC')) |>
  as_tibble() # drop the print class

ic_back # print

# effect sizes: the random effect sds, on the log-odds scale. a kernel sd says how much the shared similarity effect varies across
# words. the chi-squared values above are evidence, not size.
# the split between kernel and idiosyncratic lemma variance is not a finding: the lemma sd drops to 0 once a kernel is in, see the Readme
sd_back = map_dfr(back_models, sdTable, .id = 'model') # one row per model x term

sd_back |>
  filter(model %in% c('back1', 'back5', 'back6')) # intercepts only, both kernels, both kernels + covariates

# fixed effects of every model. language effects are contrasts against English. the intercept is poorly identified once a kernel
# is in the model (see the kernels block), so only the covariates are worth reading
fixef_back = map_dfr(back_models, fixefTable, .id = 'model') # one row per model x term

fixef_back |>
  filter(model == 'back6') # the full model

# -- predicting p(language) -- #

# the second question: does either similarity space predict a word's source language at all? one categorical outcome per word,
#   six languages, fitted through the Poisson rows set up in the model data block.
# every model has a log-odds per language against English (candidate) and the word intercept with its sd fixed at 100. the kernel
#   term propto(0 + lemma_phon | candidate, K_phon_l) has one group per candidate language: every language, English included, gets
#   its own kernel effect over the words, and all six share one sd. so a kernel test is still a test of one variance: do words that
#   are close in the space tend to share a source language? which language is predicted best is not tested. since English gets a
#   kernel effect too, the tests do not depend on which language is the baseline.
# four models: intercepts only, phon, sem, both. no covariates.
# weaknesses:
#   the Laplace approximation is least accurate on 0/1 outcomes. in the same simulation, phonological kernel, 12 runs per setting:
#     with a true sd of 0 it found nothing. with a true sd of 2 it estimated a median sd of 1.05 and found the kernel in 3 of the 11
#     runs that converged, and in one run the kernel model fitted worse than the model without it (an optimiser failure). so the
#     tests are conservative and low-powered: a significant kernel can be trusted, a non-significant one is weak evidence. the sds
#     are probably too small and should be read loosely.
#   one sd for all six languages: a language whose words cluster more tightly than the others' is averaged with them.
#   log-likelihoods, AIC and BIC include a constant from the fixed word sd, so only differences between these four models mean
#     anything.
#   BIC counts rows (1,044), not words (174), so the Bayes factors lean further towards the reduced model than for p(back).

# model 1: intercepts only. the share of each language
lang1 = glmmTMB(y ~ candidate + equalto(0 + lemma_w | g, V_w), data = l, family = poisson)

# model 2: phon. do phonologically similar words share a source language?
lang2 = glmmTMB(y ~ candidate + equalto(0 + lemma_w | g, V_w) + propto(0 + lemma_phon | candidate, K_phon_l), data = l, family = poisson)

# model 3: sem. do semantically similar words share a source language?
lang3 = glmmTMB(y ~ candidate + equalto(0 + lemma_w | g, V_w) + propto(0 + lemma_sem | candidate, K_sem_l), data = l, family = poisson)

# model 4: both. does either space add anything over the other?
lang4 = glmmTMB(y ~ candidate + equalto(0 + lemma_w | g, V_w) + propto(0 + lemma_phon | candidate, K_phon_l) + propto(0 + lemma_sem | candidate, K_sem_l), data = l, family = poisson)

# the four models, named, so that the tables below carry the model names
lang_models = list(lang1 = lang1, lang2 = lang2, lang3 = lang3, lang4 = lang4) # for the tables

map_lgl(lang_models, \(m) m$sdr$pdHess) # all TRUE: each fit converged to a proper optimum

# the same comparisons as for p(back), "X over Y" meaning X added to Y
tests_lang = bind_rows(
  'phon over intercepts' = compareModels(lang1, lang2), # 1 vs 2
  'sem over intercepts' = compareModels(lang1, lang3), # 1 vs 3
  'phon vs sem' = compareModels(lang3, lang2, nested = FALSE), # not nested: Bayes factor only, phon over sem
  'sem over phon' = compareModels(lang2, lang4), # 2 vs 4
  'phon over sem' = compareModels(lang3, lang4), # 3 vs 4
  .id = 'test' # row names to a column
)

tests_lang # print

ic_lang = compare_performance(lang1, lang2, lang3, lang4, metrics = c('AIC', 'BIC')) |> # phon (2) vs sem (3)
  as_tibble() # drop the print class

ic_lang # print

sd_lang = map_dfr(lang_models[-1], sdTable, .id = 'model') |> # lang1 has no kernel
  filter(term != '0 + lemma_w | g') # the word intercept sd is fixed at 100, not estimated

sd_lang # print

# fixed effects: log-odds of each language against English. only lang1's are worth reading, as the language shares. in the kernel
# models each language's kernel effect has a large component shared by all words (the kernels are fairly flat, see the kernels
# block), which trades off with that language's log-odds, so their standard errors are large. the intercept also trades off with
# the mean word intercept: its standard error is about 100 / sqrt(174) in every model
fixef_lang = map_dfr(lang_models, fixefTable, .id = 'model') # one row per model x term

# -- sensitivity: sigma and distance implementation -- #

# two choices above could drive the results: the value of sigma, and where the non-Euclidean part of the distances is removed.
# so the p(back) kernel models without covariates (2, 3, 5) are refitted under three other settings, and their four kernel tests
# are rerun:
#   half sigma: narrower kernels, only close neighbours correlate.
#   double sigma: wider kernels, correlations closer to uniform across all pairs.
#   raw distances: the repair moves from the distances to the kernel (the old implementation). the kernel is built on the alignment
#     and cosine distances as they are, at their own median sigma, and buildKernel clips its negative eigenvalues. unlike
#     classical scaling, the amount this removes depends on sigma.
# model 1 has no kernel, so it is not refitted.
# how: the three settings are the rows of one tibble, with their two kernels in list columns. map2 fits models 2, 3 and 5 for each
#   row and returns the four chi-squared values as a one-row tibble, and unnest spreads them into columns. the formulas are
#   written inside the anonymous function, so propto() finds K_phon_s and K_sem_s among its arguments.
# not covered: the models with covariates or the phon x sem kernel, and the p(language) models.
# weakness: half and double are a conventional bracket, not derived from the data.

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

# one prediction per word, for the figures in vis.R. the tests above carry the inference, not these.
# in-sample predictions are near-identical across models: each lemma's own counts pin its effect. every model gives each word its
#   own effect, and a word has many tokens (median about 1,500), so its effect is fixed by its own counts whatever the kernels say.
#   the models differ in how plausible they find the set of word effects, not in how well they fit the counts.
# so each lemma is predicted from its neighbours only: models 2 and 3 refitted without the lemma, its kernel effect filled in from
#   the other lemmas' kernel effects (kriging), its idiosyncratic intercept 0. the steps, for word i:
#   1. drop word i's rows from the data and its row and column from each kernel. sigma stays as it is.
#   2. refit model 2 (and model 3) to the other words.
#   3. take the other words' fitted kernel effects, b, in kernel order.
#   4. predict word i's kernel effect from them through the kernel (kriging): the mean of a multivariate normal given the other
#      words' values, K[i, -i] K[-i, -i]^-1 b. the kernel sd cancels out of this, so the unit-diagonal K is enough.
#   5. add the model intercept. word i's idiosyncratic intercept is 0, since nothing is known about it, and the suffix tag effect is
#      0, i.e. an average suffix tag.
# the result is the word's log-odds of back for an average suffix tag, on the same scale as lo_back.
# a shortcut that takes the neighbours' effects from the full fit is not used: those were estimated with word i's data in the fit,
#   so they would pull the prediction towards what was observed.
# 2 x 199 = 398 fits, about 15 minutes, saved to fit/. the fitting code stays commented out above the readRDS call, which loads the
#   saved result.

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

# the predictions go onto the modelling data as it is on disk (be4_filt.tsv), not onto d, which has merged languages and extra
#   columns. each word's value is repeated on all its rows.
# ranint goes on too: each word's fitted log-odds of back from model 1, i.e. the model intercept plus the word's random intercept,
#   for an average suffix tag. it is on the same scale as the predictions, and vis.R uses it as the word's preference.
# then the tables, to tab/, which is tracked.

be5 = read_tsv('dat/be4_filt.tsv') |> # be4 as it is on disk, not the model data
  left_join(select(loo, lemma, pred_gp_loo_phon, pred_gp_loo_sem), by = 'lemma') # one prediction per lemma, repeated on its rows

ranint = ranef(back1)[[1]][[1]] |> # model 1 word intercepts: conditional model, first term, (1 | lemma)
  rownames_to_column() |> # word names, from rownames to a column
  rename(
    lemma = rowname, # word
    ranint = `(Intercept)` # its random intercept
  ) |>
  mutate(ranint = ranint + fixef(back1)$cond[[1]]) # lemma log-odds for an average suffix tag, same scale as the predictions

be5 = left_join(be5,ranint) # joined on lemma, the one shared column

write_tsv(be5, 'dat/be5_preds.tsv') # input to vis.R

dir.create('tab', showWarnings = FALSE) # model output, tracked

write_tsv(hyper, 'tab/hyperparameters.tsv') # sigma and distance diagnostics
write_tsv(tests_back, 'tab/back_tests.tsv') # p(back) likelihood ratio tests and Bayes factors
write_tsv(ic_back, 'tab/back_ic.tsv') # p(back) AIC and BIC
write_tsv(sd_back, 'tab/back_sd.tsv') # p(back) random effect sds
write_tsv(fixef_back, 'tab/back_fixef.tsv') # p(back) fixed effects
write_tsv(tests_lang, 'tab/language_tests.tsv') # p(language) likelihood ratio tests and Bayes factors
write_tsv(ic_lang, 'tab/language_ic.tsv') # p(language) AIC and BIC
write_tsv(sd_lang, 'tab/language_sd.tsv') # p(language) kernel sds
write_tsv(fixef_lang, 'tab/language_fixef.tsv') # p(language) log-odds of each language against English
write_tsv(sens, 'tab/sensitivity.tsv') # p(back) kernel tests under other sigmas and the other repair
