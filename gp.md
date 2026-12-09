# Gaussian process notes

Notes from the revision session of 7 December 2026. Numbers come from `script/fit_gp.R`, run on 199 lemmas and 11,855 lemma-by-suffix rows. The exception is the permutation test, which comes from `script/fit_gp_prototype.R` and the earlier setup (see "Permutation test").

**Out of date since 9 December 2026.** Three changes since then: the transcription of *x* and *y* was fixed (6 words), marked slang was dropped from the covariates, and log frequency was added to them. Models 9 and 10 (phon x sem kernel) and the per-covariate tests are new. The reasoning below still holds, but the numbers do not. The current numbers are in `tab/` and the Readme.

## The reviewer problem

- Reviewer 2: the choice of KRR is not justified; KRR predictions are used as proxies in a second model, which cannot answer the question; a GP would fit and give uncertainty.
- Editor: (a) fit a one-step GLMM with a random effect whose covariance is a kernel of the distance, or (b) report a permutation test that respects the sign of the effect, or (c) state the limitations, such as uncalibrated chi-squared tests.

## The "proxies" objection, spelled out

This is a reading of Reviewer 2's short comment, combined with the editor's gloss.

The two-step design:

1. KRR turns each distance matrix into one number per word: the leave-one-out prediction of that word's preference from its neighbours.
2. A regression then tests whether those numbers predict the observed preference.

The research question is "does similarity structure predict variation?". The regression answers "does this particular model's output predict variation?". The prediction stands in for the similarity structure. That is the proxy.

Why that is a problem:

- The predictor is made from the outcome. Each word's prediction is computed from the other words' observed preferences, and sigma and alpha were tuned on all of them. The regression treats these predictions as fixed, independently measured covariates. They are neither, so its standard errors and chi-squared tests are not calibrated. This is editor point (c).
- The proxy carries the KRR fit with it. A weak coefficient could mean similarity does not matter, or that KRR was poorly tuned for that matrix. Comparing phonology with semantics then compares two fitted models with different regularisation, not two similarity spaces.
- The sign can mislead. Leave-one-out predictions can correlate negatively with the outcome when there is no real signal, because each prediction leans towards the mean of the other words. A two-sided test would count that as an effect, although it does not mean similar words behave alike. This is why the editor asks for a test that respects the sign.
- Uncertainty is dropped twice. In the current version the outcome (the lemma random intercept) is itself an estimate, and its precision varies with lemma frequency.

How the GP addresses it: there is no intermediate prediction. The distance matrix enters the counts model directly, as the covariance of the lemma effects, and the question becomes "is the variance attached to this kernel above zero?".

- One likelihood over the raw counts, so nothing estimated is treated as known.
- Both kernels are in the same fit and compete for the same lemma variation.
- A variance cannot be negative, so the effect can only mean "similar words behave alike".
- Low-frequency lemmas contribute less, automatically.

What survives: a variance is tested at its boundary, so the chi-squared tests are conservative. Sigma is fixed before the counts are looked at (see "Choosing sigma"), so the tuning problem of the KRR setup does not carry over.

## Why KRR in the first place

It takes a distance matrix as its predictor, like the GCM, and predicts a continuous outcome. Neural nets and boosted trees need fixed-length feature vectors, which alignment-based phonological distances do not provide, and around 200 items is small for either.

## What a GP is, relative to KRR

- A GP says the outcomes of two words are correlated as a function of their distance. That function is the kernel, here `exp(-d^2 / (2 sigma^2))`, the same one KRR uses.
- With a Gaussian outcome the GP's predicted mean is identical to the KRR prediction. KRR's alpha is the GP's noise variance over its signal variance. KRR is the point-estimate version of a GP.
- The same hyperparameters exist (sigma, signal variance, noise variance). The variances are estimated by the likelihood in every fit. Sigma is fixed in advance. No cross-validated grid search.
- A GP needs the kernel matrix to be a valid covariance matrix. KRR tolerates an invalid one silently.

## Distances and kernel validity

A valid covariance matrix has no negative eigenvalues. Otherwise some weighted combination of lemma effects has a negative variance and the likelihood is not defined. The Gaussian kernel is valid at every sigma if and only if the distances are Euclidean: the words can be placed as points in some space so that the distances are straight-line distances (Schoenberg's theorem).

- Phonological: alignment distances are not Euclidean. Toy case: A, B and C are each 2 apart, D is 1 from each. No arrangement of points does this, because the centre of a triangle with sides of 2 is 1.15 from each corner. The raw kernel is invalid from sigma = 1 upwards, and the larger sigma, the more of the problem shows.
- Semantic: cosine distance is half the squared chord distance between normalised vectors. Squaring it again in the kernel is what broke the earlier semantic kernel (invalid from sigma = 0.7). The chord distance `sqrt(2 * cosine distance)` is Euclidean exactly.

There are two places to make the repair:

```
A, repair the kernel:     raw distances -> kernel at sigma -> clip negative eigenvalues -> GP
                          (the amount clipped depends on sigma)

B, repair the distances:  raw distances -> classical scaling, keep positive dimensions -> Euclidean distances -> kernel at any sigma -> GP
                          (done once, before sigma exists)
```

`fit_gp.R` uses B for the main models and A only in the sensitivity check.

- Phonological: classical scaling of the alignment distances, all dimensions with positive eigenvalues kept, then Euclidean distances between the coordinates. This drops 26% of the eigenvalue mass. The result correlates at 0.97 with the alignment distances.
- Semantic: chord distance. No repair.
- The kernels still go through the eigenvalue clip (at 1e-6) and are rescaled to unit diagonal. Under B this only removes rounding error.

Why B: the repair happens once and does not depend on sigma, so the model input is one fixed object: a Euclidean approximation of the janet distances, r = 0.97. Under A the similarity structure the model uses changes with sigma. For semantics B is the correct distance, not a repair.

Weakness: B changes more of the phonological structure than A does at the median sigma (A clips 9.7% of the kernel's spectrum there). The two percentages are shares of different matrices, so they are not directly comparable. The results agree (see "Sensitivity").

Other options considered. The exponential kernel `exp(-d / l)` is better behaved (at most 0.5% negative spectrum) but still invalid from mid-grid upwards. A string kernel built as an inner product would be valid by construction but replaces janet with a different phonological measure.

The two distance spaces correlate at 0.10.

## Choosing sigma

Sigma is fixed in advance at the median pairwise distance of each matrix (the median heuristic): 4.84 phonological, 1.35 semantic. The same sigma is used in every model. Only the variances are estimated in each fit, and they have to be: the likelihood ratio test compares nested models, each at its own maximum.

Why not profile sigma, as the earlier setup did (6 x 6 grid, best pair taken from the joint model, reused in all models):

- Tuned on one model, used in all. In "phon added to sem" and "sem added to phon", the reduced model runs at a sigma that is not its own optimum, which inflates the chi-squared. The single-kernel tests are conservative for the opposite reason.
- Tuned on the outcome. The kernel models get the best of 36 pairs, and the 1-df test ignores this. When a kernel sd is 0, sigma is not identified at all (the Davies problem), so re-profiling sigma for each model gives no clean degrees of freedom either.

With sigma fixed before the counts are looked at, each kernel test is a test of one variance.

Weaknesses:

- Power is lost if the median is far from the likelihood optimum. The sensitivity check at half and double sigma covers this.
- At the median the kernels are fairly flat: lemmas correlate at about 0.5 to 0.8 throughout. The kernels then carry a large shared component that trades off with the intercept (model 6: -7.6, SE 2.6). Do not interpret the intercept. The tests are unaffected.

The KRR sigmas (2 and 0.5) were not used: they were tuned on the same outcome, so they would hide the tuning problem rather than remove it.

## The one-step models

### p(back), e.g. fotelban over fotelben

```
cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) +
  propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem)
```

- Binomial, fitted in glmmTMB. `g` is a single-level factor, so each kernel term is one multivariate normal draw over all lemmas.
- This is the `filter_corpus.R` counts model plus the two kernel terms. Suffix effects, lemma effects and the two similarity effects are estimated together, so the step of extracting lemma random intercepts and predicting them disappears.
- `(1 | lemma)` stays in as the idiosyncratic lemma effect.
- This meets editor option (a).

Eight models:

| model | kernels | covariates |
|---|---|---|
| 1 | none | no |
| 2 | phon | no |
| 3 | sem | no |
| 4 | none | yes |
| 5 | phon + sem | no |
| 6 | phon + sem | yes |
| 7 | phon | yes |
| 8 | sem | yes |

Covariates: international, language, marked slang. Languages with fewer than 5 lemmas (Arabic, Hebrew, Japanese, Russian, Serbo-Croatian, Slovak, Spanish, Swedish, Turkish) are merged into Other, and English is the baseline. A one-lemma level would be a free dummy for that lemma and take its variance away from the kernels. Weakness: Other is now a mixed bag of 25 lemmas.

Left out:

- Label (colloquial / educated): a function of language, so it would duplicate the language term.
- Frequency: in the earlier covariate set. Open question.
- Overdispersion term `(1 | obs)`: in the earlier setup it moved the chi-squared values by 1 to 2.

### p(colloquial)

```
colloquial ~ 1 + propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem)
```

- 118 lemmas have a label: 58 colloquial (German, Yiddish) and 60 educated (Latin, French, Italian, Spanish). The other 81, mostly English, have none.
- One binary observation per lemma, so there is no `(1 | lemma)`: it cannot be separated from the residual.
- The kernels are the labelled rows and columns of the full kernels. A submatrix of a valid kernel is valid.
- Four models: intercept only, phon, sem, both.

## Results

### p(back)

| comparison | models | chi-squared |
|---|---|---|
| phonology alone vs intercepts only | 1 vs 2 | 67.9 |
| semantics alone vs intercepts only | 1 vs 3 | 49.6 |
| covariates vs intercepts only (8 df) | 1 vs 4 | 106.4 |
| semantics added to phonology | 2 vs 5 | 50.7 |
| phonology added to semantics | 3 vs 5 | 69.0 |
| phonology added to covariates | 4 vs 7 | 29.2 |
| semantics added to covariates | 4 vs 8 | 10.3 |
| semantics added to phonology + covariates | 7 vs 6 | 28.0 |
| phonology added to semantics + covariates | 8 vs 6 | 46.9 |

1 df unless stated. All p <= .001.

AIC ranks model 6 first (42570.5), then 7 (42596.5) and 5 (42599.5). BIC prefers model 5 (42636.4), because it penalises the 8 covariate parameters. Phonology alone beats semantics alone by 18 AIC points (42648.2 vs 42666.5).

| model | lemma sd | suffix tag sd | phon kernel sd | sem kernel sd |
|---|---|---|---|---|
| 1, intercepts only | 2.86 | 0.84 | | |
| 5, phon + sem | 0.00 | 0.84 | 3.17 | 2.70 |
| 6, phon + sem + covariates | 0.00 | 0.84 | 2.55 | 2.51 |

Fixed effects in model 6, log-odds of back, Wald 95% intervals, against English:

- German 1.18 [0.40, 1.96], Yiddish 2.91 [1.46, 4.36], marked slang 1.75 [0.91, 2.60].
- International, French, Italian, Latin and Other: intervals include 0 (Other only just, [-0.01, 1.95]).

### p(colloquial)

| comparison | chi-squared | p |
|---|---|---|
| phonology vs intercept only | 26.1 | < .001 |
| semantics vs intercept only | 7.0 | .008 |
| semantics added to phonology | 0.9 | .35 |
| phonology added to semantics | 20.0 | < .001 |

AIC prefers phonology only (141.5) over both (142.6), semantics only (160.6) and intercept only (165.5). Kernel sds in the joint model: 3.11 phonological, 1.63 semantic.

### Sensitivity

p(back) models 2, 3 and 5 refitted at half and double sigma, and under A (raw distances, kernel clipped, sigma at the median raw distance: 3.88 phonological, 0.91 cosine).

| setting | clipped, phon | clipped, sem | phon alone | sem alone | sem added to phon | phon added to sem |
|---|---|---|---|---|---|---|
| main (B, median sigma) | 0 | 0 | 67.9 | 49.6 | 50.7 | 69.0 |
| half sigma | 0 | 0 | 71.9 | 50.7 | 32.1 | 53.3 |
| double sigma | 0 | 0 | 61.1 | 47.3 | 50.7 | 64.4 |
| A, raw distances | 9.7% | 1.8% | 68.1 | 50.0 | 48.5 | 66.6 |

The earlier setup (sigma profiled on a grid, A) gave the same picture: 73.4, 53.9, 51.1 and 70.6 on the same four tests.

### Reading

- Both similarity spaces predict lemma preference for back suffixes, phonology more strongly.
- Without covariates, each loses nothing when the other is in the model, so they carry separate information.
- Covariates absorb a large part of each kernel on its own: phonology falls from 67.9 to 29.2, semantics from 49.6 to 10.3.
- With covariates, each kernel is stronger when the other is also in the model (phonology 29.2 to 46.9, semantics 10.3 to 28.0). Not yet understood.
- Phonology recovers the etymological stratum. Semantics does so weakly and adds nothing once phonology is in the model.
- Chi-squared is evidence, not effect size. For size, use the standard deviations, with the caveat below on the split between kernel and lemma variance.

## Permutation test

From the prototype, under the earlier setup (A, sigma profiled at 2 and 0.5).

- Shuffle which lemma goes with which row of one kernel, keep the other kernel and the counts, refit. 100 permutations per kernel, sigma held at the profiled value.
- Largest null chi-squared: 5.8 (phonology), 5.2 (semantics), against observed 70.6 and 51.1. p is about 0.01 for each, the floor for 100 permutations.
- 12 of the 100 phonological permutations failed to converge and were dropped.
- Results are saved in `fit/gp_permutations.rds`.
- The sign concern does not arise: a kernel variance term can only make similar words behave alike.
- Plan: present the one-step model in the paper. Offer the permutation test if the editor insists. With sigma fixed in advance there is nothing to re-profile inside each permutation. A publishable version needs 1,000 permutations on the current setup.

## Caveats

- `propto()` is marked experimental in glmmTMB. On simulated data it recovered the kernel standard deviations but not a small idiosyncratic one.
- The idiosyncratic lemma sd falls to 0 once a kernel is in the model: the kernels absorb it. Do not report the split between kernel and idiosyncratic variance as a finding.
- The intercept is poorly identified when the kernels are in the model (see "Choosing sigma").
- The likelihood ratio tests treat a variance tested at its boundary as chi-squared with 1 df, which makes them conservative.
- p(colloquial) is a binary outcome fitted with the Laplace approximation, which is less accurate for binary data. Treat its kernel sds loosely.
- `tidy(..., conf.int = TRUE)` fails on models with a `propto` term. Wald intervals are computed by hand.
- `performance::test_likelihoodratio` prints "Some of the nested models seem to be identical" for every comparison. This is harmless: the models differ only in their random effects.
- 18 of 217 lemmas have no word2vec vector and are left out.

## Open questions

- Add log frequency (`llfpm10`) to models 4 and 6 to 8?

## Files

- `script/fit_gp.R`: the pipeline version, without the permutation test. Reads `dat/be4_filt.tsv` and the two distance files, writes `dat/be5_preds.tsv`. About a minute, with the leave-one-out refits loaded from `fit/gp_loo.rds`.
- `dat/be5_preds.tsv`: `be4_filt.tsv` plus `pred_gp_loo_phon` and `pred_gp_loo_sem`. Each is a lemma's log-odds of back for an average suffix tag, predicted from its neighbours only: models 2 and 3 refitted without the lemma, its kernel effect kriged from the other lemmas, its idiosyncratic intercept 0. One value per lemma, repeated on its rows. In-sample predictions would be useless here: they correlate at 0.999 across models, because each lemma's own counts pin its effect.
- `fit/gp_loo.rds`: the leave-one-out predictions, 398 refits, about 15 minutes. All converged. Refit by uncommenting the block in `fit_gp.R`.
- `script/fit_gp_prototype.R`: the prototype, with the permutation test, on the earlier setup. Reads `dat/be3_wide.tsv` and `dat/real_words_krr_lo_preds.tsv`, neither of which is in `dat/` any more, so it does not run as is.
- `fit/gp_permutations.rds`: saved permutations from the prototype.
