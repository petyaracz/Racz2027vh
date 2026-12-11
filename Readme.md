# VH

Code and data for a paper on vowel harmony in Hungarian loanwords, using GLMMs with Gaussian process random effects.

Hungarian loanwords with a back vowel followed by *e* show variable suffix harmony (*fotelban* vs *fotelben*). The project asks two questions:

1. What predicts a word's preference for back suffixes, p(back): its phonological similarity to other loanwords, its distributional-semantic similarity to them, or its etymology?
2. Does either similarity space predict a word's source language: English, German, French, Latin, Yiddish or Italian?

Both are answered in one step: each similarity space enters a mixed model of the outcome as a covariance structure over words.

## Running the code

Scripts set the working directory with `setwd('~/Github/Racz2027vh')`. Edit that line if the repo lives elsewhere.

The analysis runs from the tracked data:

```sh
Rscript script/fit_gp.R
Rscript script/vis.R
```

- `fit_gp.R` prints its model comparison tables, writes them to `tab/`, and writes `dat/be5_preds.tsv`. It takes about two minutes, because it loads the leave-one-out refits from `fit/gp_loo.rds`. `fit/` is not tracked: on a fresh clone, uncomment the refit block in `fit_gp.R` first, which takes about 15 minutes.
- `bootstrap_gp.R` is a parametric bootstrap of the one comparison where the criteria disagree (see *Parametric bootstrap of the label test*). It runs for hours. Its header explains how to run it unattended, and how to summarise a run while it is in progress. It writes `tab/bootstrap_labels.tsv`.
- `sim_lang.R` is a simulation check of the p(language) models (see *The p(language) models*). It loads its results from `fit/sim_lang.rds`. On a fresh clone, uncomment its simulation block first, which takes about 10 minutes. It writes `tab/language_sim.tsv`.
- `vis.R` writes four PDFs to `viz/`, and one PDF per panel to `~/Documents/latex/vh_krr_hun/viz` (`panel_dir` at the top of the script).

Building the dataset from scratch needs the external inputs below. Its outputs are all tracked in `dat/`.

### Environment

Built and checked under R 4.6.1.

| package | version |
|---|---|
| tidyverse | 2.0.0 |
| glmmTMB | 1.1.15.2 |
| performance | 0.18.1 |
| broom.mixed | 0.2.9.7 |
| glue | 1.8.1 |
| ggthemes | 6.0.0 |
| ggrepel | 0.9.8 |
| patchwork | 1.3.2 |
| knitr | 1.51 |
| arrow | 25.0.1 |
| janet | 0.1.0 |

`arrow` is needed only to read the corpus frequency list, and `janet` only to regenerate the phonological distances. `janet` is not on CRAN:

```r
remotes::install_github('petyaracz/JANET')
```

`get_semantic_distances.py` needs `numpy`. `uesz_scrape.py` needs `requests` and `pdfplumber`.

Seeds are set to 1337 in every script that needs one. Figures avoid non-ASCII glyphs in axis labels, since the default R `pdf` device cannot encode them and `cairo_pdf` needs XQuartz.

### External inputs not redistributed here

- Corpus frequency list: https://github.com/petyaracz/Webcorpus2FrequencyList (`frequencies.parquet`), read from `~/Github/Webcorpus2FrequencyList`
- Word embeddings: http://corpus.nytud.hu/efnilex-vect/ (`hunembed0.0.tgz`)
- Új magyar etimológiai szótár (UESz): `dat/uesz.txt`, the text of the single-letter PDFs from https://uesz.nytud.hu/downloads.html. The site permits downloading these for personal use. The header of `uesz_scrape.py` describes the download route
  - The dictionary text is therefore not in this repository, and that includes the entries matched to each word. The `be2_etym*.tsv` files keep where each word's entry is (`entry_type`, `entry_head`, `entry_lines`), but not the entry itself. With `dat/uesz.txt` in place, `etym_entry.R` writes the entries back into `dat/be2_etym.tsv` as an `entry` column. Do not commit that column.

## Building the dataset

1. `source_corpus.R`: candidate words from the corpus frequency list. Two-syllable nouns in the nominative whose vowels include a back vowel followed by *e*, ending in a consonant. Writes `dat/be1.tsv` (not tracked).
2. Hand check, iterated until stable: `dat/be1checked.tsv.zip`, then `dat/be1checked_hand_checked.tsv.zip`. Each candidate gets `drop` (yes / no) and a `comment` giving the reason. The main heuristic: a word missing from the hunspell dictionary with a frequency under 1,000 is dropped (96,489 words). Everything else is checked by hand. The commonest reasons for dropping are personal names, unadapted foreign words, other proper nouns, compounds, typos, abbreviations and words that are not nouns. 218 of 98,423 candidates are kept.
3. `etym_entry.R`: pairs each kept word with its own entry in the UESz text, by deterministic rules: as a headword, as a cross-reference to another headword, or as a run-in sub-entry of a word family. Writes `dat/be2_etym.tsv`. The tracked copy has no entry text (see *External inputs*).
4. Etymology coding:
   - A Claude instance extracted the source language and year of first mention from each paired entry (`dat/be2_etym_checked.tsv`, with notes where a value is an estimate).
   - A human checked every value (`dat/be2_etym_checked_hand_checked.tsv`).
   - Where UESz has no entry for a word, a human and Claude checked Wiktionary, and the human verified the result.
   - The hand-checked file also records the century where no year is available, international words and slang marking.
5. `combine_data.R`: adds the corpus counts (see *What counts as a data point*), the transcription and the stratum label. Writes `dat/be3_freq.tsv` (one row per word and suffix tag) and `dat/be3_wordlist.tsv` (217 words).
6. Distances:
   - `calculate_phon_distances.R`: alignment-based phonological distances, computed by [janet](https://github.com/petyaracz/JANET) with `gap_penalty = 1.0` over the binary feature matrix in `dat/siptar_torkenczy_toth_racz_hungarian.tsv`. Words are keyed on the IPA-like `transcribed` form. Writes `dat/word_distances.tsv.gz`.
   - `get_semantic_distances.py`: cosine distances between the words' word2vec vectors. Writes `dat/semantic_distances.csv`. See *How the word vectors are looked up*.
   - `complete_semantic_distances.R`: adds the diagonal and the lower triangle. Writes `dat/semantic_distances_ignore_colname.tsv.gz`.
7. `complete_data.R`: keeps the words that have a word vector (199 of 217). Writes `dat/be4_filt.tsv`, the modelling data.

### What counts as a data point

A row is a word with one suffix combination, identified by its morphological tag. For example, `[/N][Ine]` is the inessive: *fotelban* (4,069) vs *fotelben* (8,185).

- Only suffixes whose vowel harmonises are kept. Suffixes that never alternate are dropped, for example temporal *-kor* and causal *-ért*.
- A suffix counts for a word whenever it is attested in either variant, whether or not the word actually varies with it. *kódexek* is attested and *kódexok* is not, so the plural still counts for *kódex*, with 7,515 front and 0 back.
- The data therefore contain both variable and non-variable words. 2,439 of the 11,855 word-by-suffix rows show both variants. 189 of the 199 words show both somewhere; the other 10 are always front.
- Within each word, suffix tag and harmony, the most frequent form is kept, which drops tagging junk. The possessive allomorphs *-ja/-je* and *-a/-e* are summed.

### How the word vectors are looked up

The embeddings (word2vec, 600 dimensions, trained on MNSZ2 and Webkorpusz) are not lemmatised: each inflected form has its own vector, trained only on that form's contexts. `get_semantic_distances.py` matches each word exactly, so it uses the vector of the bare, unsuffixed form. Inflected forms are not pooled. Words whose bare form occurs fewer than 10 times in the training corpus have no vector and are dropped.

This keeps the outcome out of the predictor: suffixed forms such as *hotelnak* and *hotelnek* carry the harmony choice that is being predicted. The cost is that the bare form is a fraction of a word's tokens, so rare words have noisy vectors.

## Analysis (`fit_gp.R`)

### The model

A binomial mixed model of back vs front counts, one row per word and suffix tag, fitted in glmmTMB:

```
cbind(back_count, front_count) ~ 1 + (1 | lemma) + (1 | xpostag) +
  propto(0 + lemma_phon | g, K_phon) + propto(0 + lemma_sem | g, K_sem)
```

- `(1 | xpostag)`: some suffixes take back forms more often than others.
- `(1 | lemma)`: each word's own preference, independent of other words.
- Each `propto()` term is a second word effect whose covariance matrix is a kernel of the distances, `K = exp(-d^2 / (2 sigma^2))`. Words that are close in that space get correlated effects. This is a Gaussian process over words, fitted together with the counts. It has the same structure as a spatial GLMM (Diggle, Tawn & Moyeed 1998), with phonological or semantic distance in place of geographic distance. The question for each similarity space is whether its variance is above zero: do similar words behave alike?

p(back), ten models:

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
| 9 | phon + sem + phon x sem | no |
| 10 | phon + sem + phon x sem | yes |

- The covariates are international word, source language and log frequency (`llfpm10`, centred over words). Languages with fewer than 5 words are merged into Other, and English is the baseline.
- Marked slang is not a covariate. It is hand-coded, and deciding what counts as slang involves too many judgement calls.
- The phon x sem kernel is the elementwise product of the two kernels. By the Schur product theorem it is a valid covariance matrix. Two words are correlated under it only if they are close in both spaces, so it is the kernel version of an interaction.
- Model 6 is also refitted three times, each time without one covariate, to test each covariate over the rest of the model. It is refitted once more without both etymological labels (language and international), keeping frequency: this is the label test.

p(language), four models (intercepts only, phon, sem, both), on the 174 words from six source languages. These are multinomial models with one observation per word, so they are set up differently: see *The p(language) models*.

### Why the distances have to be Euclidean

The kernel is used as a covariance matrix. A covariance matrix must not imply a negative variance for any weighted combination of word effects: it must have no negative eigenvalues. Otherwise the likelihood is not defined. The Gaussian kernel meets this at every sigma if and only if the distances are Euclidean, meaning the words can be placed as points in some space so that the distances are straight-line distances.

- **Phonological:** alignment distances are not Euclidean. Example: words A, B and C are each 2 apart, and D is 1 from each. No arrangement of points does this, because the centre of a triangle with sides of 2 is 1.15 from each corner, not 1. The larger sigma is, the more this shows in the kernel.
- **Semantic:** cosine distance is half the squared straight-line distance between normalised vectors. Squaring it again in the kernel breaks it. The chord distance, `sqrt(2 * cosine distance)`, is Euclidean exactly.

What `fit_gp.R` does:

- **Phonological distances: classical scaling, then straight-line distances.** This is done once, before sigma is set, and does not use the outcome.
  1. Start from `D`, the 199 x 199 matrix of janet alignment distances (19,701 word pairs).
  2. Square every entry and double-centre: `B = -1/2 J D^2 J`, where `J = I - 11'/n` subtracts row and column means. If `D` were Euclidean, `B` would be the matrix of inner products between centred word coordinates, and none of its eigenvalues would be negative.
  3. Eigendecompose `B`. 67 eigenvalues are positive and 131 are negative (one is zero, from the centring). The negative ones are the part of `D` that no space can hold. They carry 26% of the eigenvalue mass: the sum of the absolute negative eigenvalues over the sum of all absolute eigenvalues.
  4. Keep the 67 positive dimensions. Each word's coordinates are its entries in those eigenvectors, each scaled by the square root of its eigenvalue.
  5. Take the straight-line distances between words in that 67-dimensional space. These are Euclidean by construction.
  - The result keeps the structure of the alignment distances: Pearson r = 0.97 and Spearman rho = 0.97 over the 19,701 pairs.
  - Every distance grows, because the negative dimensions only ever subtract from a squared distance. The range goes from 0.17 to 6.92 to 0.90 to 7.62, and the median from 3.87 to 4.83.
  - Weakness: the closest pairs grow most in relative terms, so nearest neighbours are the least faithfully kept.
- **Semantic distances: chord distance.** No repair is involved: the chord distance is the right distance to put into the kernel.
  1. Start from the cosine distances `c = 1 - cos(theta)` between the words' 600-dimensional word2vec vectors.
  2. For vectors normalised to length 1, the squared straight-line distance between two words is `2 - 2 cos(theta) = 2c`. So the chord distance, `d = sqrt(2c)`, is the straight-line distance between the normalised vectors, and is Euclidean exactly.
  3. The kernel on chord distances is `exp(-2c / (2 sigma^2)) = exp(-c / sigma^2)`: the cosine distance enters once, not squared.
  - The cosine distances are bunched: 80% of pairs lie between 0.78 and 1.02 (full range 0.41 to 1.20). The chord distances run from 0.90 to 1.55, with a median of 1.35. The bunching makes the semantic kernel flat (see the next bullet).
- **Sigma and the kernels.**
  1. Sigma is the median pairwise distance of each Euclidean matrix: 4.83 phonological, 1.35 semantic (the median heuristic). It is computed from the distances alone.
  2. The kernel is `K_ij = exp(-d_ij^2 / (2 sigma^2))`. With sigma at the median distance, the median word pair has a kernel correlation of exp(-1/2) = 0.61 in both spaces.
  3. The same two kernels are used in every model. For the p(language) models they are cut down to the rows and columns of the 174 words from the six languages. A submatrix of a valid covariance matrix is itself valid.
  4. Each kernel enters as a correlation matrix (unit diagonal), so its estimated standard deviation is the sd of that similarity effect on the log-odds scale. The variances are estimated in every fit; sigma is not.
  5. As a safeguard, eigenvalues below 1e-6 are raised to 1e-6 and the matrix is rescaled to unit diagonal, so that it is strictly positive definite for fitting. With these kernels this changes nothing: the smallest eigenvalues are 0.005 (phonological) and 0.11 (semantic), and no entry moves by more than 1e-13.
  - Why sigma is fixed rather than estimated: choosing it by likelihood would select it on the outcome, which the 1-df tests do not account for. And when a kernel's variance is 0, sigma has no effect on the model at all, so it cannot be tested together with the variance. With sigma fixed first, each kernel test is a test of one variance.
  - Weakness: the kernels are fairly flat. Between the 10th and 90th percentile, off-diagonal correlations run from 0.48 to 0.74 (phonological) and 0.57 to 0.65 (semantic), and the first eigenvalue carries 62% of each kernel's trace. This shared component overlaps with the model intercept, which is therefore poorly identified when the kernels are in (model 6: -8.0, SE 2.6). The kernel tests are unaffected.
  - Weakness: if the median is far from the best sigma, the tests lose power. The sensitivity check at half and double sigma covers this.

### Sensitivity check

Two choices above could drive the results: the value of sigma, and where the non-Euclidean part of the distances is removed. `fit_gp.R` refits the kernel models without covariates under three alternative settings and reruns their tests.

What is refitted: p(back) models 2 (phon), 3 (sem) and 5 (phon + sem). Model 1 has no kernel and stays as it is. Four tests per setting: phonology over intercepts only (1 vs 2), semantics over intercepts only (1 vs 3), semantics added to phonology (2 vs 5), phonology added to semantics (3 vs 5).

The settings:

1. **Half sigma:** 2.42 phonological, 0.67 semantic, on the same Euclidean distances. Narrower kernels: only close neighbours are correlated.
2. **Double sigma:** 9.67 phonological, 2.70 semantic. Wider kernels: correlations are closer to uniform across all pairs.
3. **Repair on the kernel instead of the distances:**
   - Start from the raw distances: the alignment distances, and the cosine distances, not the chord distances.
   - Sigma is the median raw distance: 3.87 phonological, 0.91 semantic.
   - Build the kernel `exp(-d^2 / (2 sigma^2))`. On these distances it is not a valid covariance matrix.
   - Eigendecompose it, raise the negative eigenvalues to 1e-6, rebuild the matrix and rescale it to unit diagonal.
   - The part removed is 9.7% of the phonological kernel's eigenvalue mass and 1.8% of the semantic kernel's (sum of the absolute negative eigenvalues over the sum of all absolute eigenvalues).
   - Unlike the repair on the distances, the amount removed depends on sigma: nothing at very small sigma, and generally more as sigma grows.

Chi-squared, 1 df:

| setting | phon over intercepts | sem over intercepts | sem added to phon | phon added to sem |
|---|---|---|---|---|
| main (Euclidean distances, median sigma) | 66.2 | 49.6 | 50.1 | 66.7 |
| half sigma | 71.4 | 50.7 | 32.1 | 52.9 |
| double sigma | 59.0 | 47.3 | 50.0 | 61.7 |
| repair on the kernel | 65.7 | 50.0 | 47.9 | 63.7 |

Reading:

- Every test stays large. The weakest, semantics added to phonology at half sigma (32.1), is still three times the chi-squared needed for p = .001 (10.8).
- Phonology is ahead of semantics in every setting, both on its own and added to the other.
- The place of the repair matters least: no test moves by more than 3.0.
- Sigma matters more, mainly for the tests with both kernels. At half sigma each kernel adds less over the other.
- Not covered: the models with covariates or the phon x sem kernel (4, 6 to 10) and the p(language) models are not refitted.
- Weakness: half and double are a conventional bracket, not derived from the data, and the check runs on the same data as the main analysis.

### Model comparison

- **Likelihood ratio tests** (`performance::test_likelihoodratio`) on nested pairs: each kernel over intercepts only, each kernel added to the other, each kernel over the covariates, and each kernel added to the other plus covariates; the covariates over each kernel and over both; the phon x sem kernel over the full model; and each covariate dropped from model 6. A kernel adds one variance parameter, so these are 1-df tests. Testing a variance at zero, its lowest possible value, makes them conservative.
- **Bayes factors** (`performance::test_bf`) on the same pairs, full model over reduced, from the BIC approximation. Also phonology vs semantics (model 2 over 3), which are not nested.
- **AIC and BIC** over all models.

All three are in `tab/back_tests.tsv`, `tab/back_ic.tsv` and the `language` equivalents.

#### How to read the comparisons, if you would normally pick a model

The usual routine: fit candidate models, compare them by likelihood ratio test, AIC and BIC, keep the best one, interpret its coefficients. Here, five things work differently.

1. **The aim is to test terms, not to pick a model.** The models are a factorial design: phonological kernel, semantic kernel and covariates, each either in or out. Each comparison answers one question, such as "does semantics add anything once phonology and the covariates are in?" (model 7 vs 6). A term is supported when it adds in every context it is tested in: on its own, over the other kernel, over the covariates, and over everything else. The strictest of these tests is the term over everything else. Estimates come from model 6 because it contains every term under test. The tests, not AIC, decide which of its terms are supported.
2. **The evidence comes from 199 words, not 3.7 million tokens.** Every model has a random intercept per word, and a word has a median of 1,534 tokens. Each word's effect is therefore fixed by its own counts, whatever else is in the model. The kernels and the covariates are word-level terms. They change how plausible the set of 199 word effects is, not how well the counts are fitted (see *Why the predictions come from leave-one-out refits*). So the tests have the power of a 199-word dataset, and the token count does not inflate them.
3. **A kernel is one parameter, tested at its boundary.** Sigma is fixed in advance, so a kernel term adds a single variance. Its null value, 0, is the lowest a variance can take. The null distribution of the test statistic is then a 50:50 mix of χ²(0) and χ²(1), not χ²(1), so the reported p is twice the correct one. AIC also counts the kernel as one parameter. Both would undercount if sigma had been tuned on the outcome, which is why it is not. AIC here is marginal: the word effects are integrated out. Marginal AIC tends to favour leaving variance terms out (Greven & Kneib 2010), which works against the kernels.
4. **BIC and the Bayes factors depend on what counts as n.** BIC charges log(n) per parameter. glmmTMB sets n to the number of rows, 11,855: that is 9.4 BIC points per parameter, or 4.7 on the log Bayes factor. The terms tested here are word-level, so n = 199 is arguably the right count: 5.3 per parameter, 2.6 on the log Bayes factor. Counting rows overcharges every term, the 8 covariate parameters most of all (37.5 log Bayes factor units against 21.2). Read BIC and the Bayes factors as conservative. On the Kass & Raftery (1995) scale, a log Bayes factor above 3 (BF > 20) is strong evidence and one above 5 (BF > 150) is very strong.
   - When the criteria disagree: AIC leans towards more terms, and BIC, with the rows penalty, towards fewer. If the likelihood ratio test, AIC and the Bayes factor agree, the conclusion is safe. If only BIC rejects a term, report the term as supported and say that the BIC penalty counts rows.
5. **The effect size is the sd, not the chi-squared.** The kernel sds (`tab/back_sd.tsv`) are on the log-odds scale: how much the shared similarity effect varies across words. Words that are close in that space get correlated values of it. The split between kernel variance and idiosyncratic word variance is poorly identified (the word sd drops to 0 once a kernel is in), so it is not a result.

- Weakness: the tests assume the model's covariance structure is right. Only the label test is recalibrated (next section).
- Weakness: there is no observation-level term for overdispersion. In the earlier setup, adding one moved the chi-squared values by 1 to 2.

### Parametric bootstrap of the label test

Every criterion agrees on the kernels, the phon x sem kernel and international. The one comparison where they disagree is whether the etymological labels add anything over similarity:

- **Reduced model:** phon + sem + frequency.
- **Full model:** model 6, which adds language and international.
- **How the criteria split:** the likelihood ratio test and AIC say the labels add something; the BIC Bayes factor says they don't.

`bootstrap_gp.R` recalibrates this chi-squared against its own null distribution:

1. Simulate counts from the fitted reduced model. Each time, new word, suffix tag and kernel effects are drawn from their fitted distributions, and the binomial counts use each row's observed total.
2. Refit both models to the simulated counts and record the chi-squared.
3. Repeat 1,000 times. p = (1 + replicates with a chi-squared at least as large as observed) / (1 + replicates).

Why a bootstrap and not a permutation:

- The labels stay attached to their words, so their correlation with phonology is kept. The null is "the labels add nothing beyond similarity".
- Shuffling the labels would also break their link to phonology, and phonology predicts source language (see *The p(language) models*). The null would then be "the labels are unrelated to everything", which is the wrong question.

The output also reports the mean and 95th percentile of the bootstrap chi-squared against the chi-squared(7) reference, which shows how far the asymptotic test is off.

- Weakness: the null assumes the reduced model is right. If the kernels miss phonology that the labels pick up, the labels get the credit here too. No test fixes this. It is the reading under which the labels matter only because the similarity measures are imperfect.
- The simulated word effects are centred and set to the fitted level of the word effects. The kernels are flat, so their shared component absorbs the overall level, and that level is not identified apart from the intercept (intercept about -8, fitted word effects about +4 on average). Uncentred draws have mean 0, which gave simulated data at 0.003% to 0.85% back against the observed 4.6%. Those data are nearly all front and carry far less information than the real data. The label test is about differences between words, and centring leaves those alone.
- Weakness: centring conditions on the overall level, a small departure from a pure parametric bootstrap.

Result, 1,000 replicates (`tab/bootstrap_labels.tsv`):

| | chi-squared(7) reference | bootstrap null |
|---|---|---|
| mean | 7 | 7.61 |
| 95th percentile | 14.07 | 15.74 |
| largest | | 24.30 |
| replicates at least as large as the observed 29.0 | | 0 |
| p | .00014 | < .001 |

Reading:

- No replicate reached the observed chi-squared, so the bootstrap p is at its floor, 1 / 1,001. Report it as p < .001, not p = .001.
- Every replicate fitted, with positive definite Hessians and no negative chi-squared, so none was dropped.
- The chi-squared(7) reference is somewhat liberal here, but not enough to change the result. From the saved replicates in `fit/boot` (not in the table): under the null, the asymptotic test rejects 7.9% of the time at .05 and 2.1% at .01. A chi-squared(7) scaled by 1.087 fits the null well (Kolmogorov-Smirnov p = .82), and on that scale the observed value has p ≈ .0004. That figure extrapolates past the largest replicate.
- Centring worked: the simulated back rate has a median of 5.8% and a 95% range of 2.1% to 21%, against 4.6% observed. The bootstrap chi-squared does not depend on it (Spearman 0.03).
- Almost all of the labels' contribution is source language: 27.7 of the 29.0 (`tab/back_tests.tsv`). International adds 0.1.
- The bootstrap settles the calibration, not the disagreement with BIC. BIC rejects the labels even with n counted as the 199 words instead of the rows: the log Bayes factor would be about -4.0 (29.0 / 2 - 7 / 2 × log 199) instead of -18.3, still strong evidence against on the Kass & Raftery scale. So the split is not an artefact of the rows penalty, and the rule above (report a term as supported if only BIC rejects it) does not settle this case.

### Why the predictions come from leave-one-out refits

The models fit differently, but their in-sample predictions are almost identical: r = 0.999 between models 2, 3 and 6. Even model 1, without kernels, gives the same predictions.

The reason is that every model gives each word its own effect, and the words have a lot of data (a median of 1,534 tokens). Each word's effect is pinned to its own counts, whatever the covariance structure says. The models only differ in how they split that effect between the idiosyncratic intercept and the kernels.

The fit differences come from elsewhere. The likelihood combines two parts:

1. **Data term:** how well the word effects reproduce the counts. This is the same across models to within 3 log-likelihood points.
2. **Prior term:** how plausible that set of word effects is under the model's covariance. This carries the whole difference: 78 points between models 1 and 6.

Under model 1, the pattern of preferences is 199 independent accidents. Under model 2, it is what you would expect if phonologically similar words behave alike. That is what the fit statistics measure, so they are informative, but in-sample predictions are not.

To see what each similarity space says about a word, its own data have to be taken away. For each word, `fit_gp.R` refits model 2 (and model 3) without that word. It then predicts the word's kernel effect from the other words' kernel effects, through the kernel (kriging). The word's idiosyncratic intercept is set to 0, since nothing is known about it. The prediction is the model intercept plus that kernel effect: the word's log-odds of back for an average suffix tag.

A shortcut that uses the neighbours' effects from the full fit is not used. Those effects were estimated with the word's own data in the fit, so they pull the prediction towards what was observed. The refits (398 fits) are saved in `fit/gp_loo.rds`.

The predictions are for description and figures. The tests above carry the inference.

### The p(language) models

The second question: do words that are close in a similarity space tend to share a source language? The question is whether they do at all, not which language is predicted best.

The outcome is the source language of 174 words: English (57), German (49), French (25), Latin (25), Yiddish (9) and Italian (9). The other 25 words (Other and the languages with fewer than 5 words) are left out. There are no covariates. International is left out because it adds nothing in p(back) (0.1 chi-squared over the rest of model 6).

glmmTMB has no multinomial family, so the multinomial is fitted as a Poisson model, the multinomial-Poisson transformation (Baker 1994):

```
y ~ candidate + equalto(0 + lemma_w | g, V_w) +
  propto(0 + lemma_phon | candidate, K_phon) + propto(0 + lemma_sem | candidate, K_sem)
```

- There is one row per word and candidate language, 1,044 rows in all. `y` is 1 for the word's own language and 0 for the other five. Poisson counts conditioned on their total are multinomial.
- `candidate`: a log-odds per language against English, i.e. the language shares.
- `equalto(0 + lemma_w | g, V_w)`: a word intercept, which absorbs each word's total (always 1). Its covariance is fixed at 100² × identity, i.e. sd 100.
- Each `propto()` term has one group per candidate language. Every language, English included, gets its own kernel effect over the words, and all six share one sd. So each kernel test is a test of one variance, as for p(back). Since English gets a kernel effect too, the test does not depend on which language is the baseline.

Why the word intercept is a random effect with a fixed sd, not a fixed effect per word:

- The textbook transformation uses a fixed effect per word. It is exact without random effects. With them, the word intercept is maximised instead of integrated, and the Laplace step treats each word's total as evidence about the kernel effects. In simulation this pulls the kernel sd to 0 (see the table below).
- Integrated over a wide normal prior, the word intercept leaves the multinomial likelihood up to a constant. The constant cancels in every comparison.
- The prior has to be wide. It penalises words whose intercept is far from the others', and the kernel models spread the word intercepts more, so a narrow prior costs them more. At sd 10 the chi-squared values were up to 2 lower and the kernel sds about 0.5 lower. From sd 30 up nothing changes (checked up to 1,000).
- `equalto()` fixes the sd. glmmTMB's `map` argument cannot, because glmmTMB rebuilds the map whenever a `propto()` term is in the model.

Simulation check (`sim_lang.R`, `tab/language_sim.tsv`). Languages are simulated on the real words and the real phonological kernel, from the model above, with a true kernel sd of 0 or 2. Each data set is fitted with models 1 and 2, with the word intercept fixed (A) or with sd 100 (B):

| true sd | version | converged | median sd | median chi-squared | significant at .05 | chi-squared below 0 |
|---|---|---|---|---|---|---|
| 0 | A, fixed | 12 of 12 | 0.00 | 0.00 | 0 | 0 |
| 0 | B, sd 100 | 12 of 12 | 0.00 | 0.00 | 0 | 0 |
| 2 | A, fixed | 12 of 12 | 0.00 | 0.00 | 1 | 0 |
| 2 | B, sd 100 | 11 of 12 | 1.05 | 1.14 | 3 | 1 |

Medians and counts are over the converged runs.

- Under the null, both versions behave: no rejections.
- With a true sd of 2, A estimates about 0. Its tests are useless for this question.
- B finds the effect, but shrinks the sd and has little power. So the p(language) tests are conservative: a significant kernel can be trusted, a non-significant one is weak evidence. The sds are probably too small.
- B had two failures with a true sd of 2. One run did not converge, and in one the phon model fitted worse than the model without it. On the real data all four fits converged, and every chi-squared is positive.
- The real data carry much more signal than the simulation: phonology gives 50.2 there. Speculation: the real structure comes in tight clusters (Italian *-ett*, English), not as the smooth surface the simulation draws.
- Weakness: 12 data sets per setting, the phonological kernel only, and one true sd above 0.

Results (`tab/language_tests.tsv`, `tab/language_sd.tsv`), chi-squared with 1 df:

| comparison | chi-squared | p | log Bayes factor |
|---|---|---|---|
| phon over intercepts | 50.2 | < .001 | 21.6 |
| sem over intercepts | 19.7 | < .001 | 6.4 |
| sem added to phon | 9.2 | .002 | 1.1 |
| phon added to sem | 39.6 | < .001 | 16.3 |

AIC prefers the model with both kernels (2459.3) over phon only (2466.5), sem only (2497.0) and intercepts only (2514.7). BIC agrees (2498.9 against 2501.2 for phon only). In the model with both kernels, the kernel sds are 2.95 (phonological) and 2.10 (semantic).

Reading:

- Both similarity spaces predict source language, and each adds to the other. Phonology is the stronger.
- Semantics added to phonology is the weakest result. The likelihood ratio test and AIC support it, but the Bayes factor is only 3.1. BIC counts the 1,044 rows, not the 174 words, so it leans towards the smaller model.
- The earlier binary outcome, colloquial (German, Yiddish) against educated (Latin, French, Italian, Spanish), gave the opposite answer for semantics: nothing added over phonology. Two things differ. That outcome had no English words. And in one-vs-rest binomial fits (each language against the other five; a check not kept in the repo), semantics added to phonology comes mostly from English (11.6), then German (3.9), and is absent for French and Latin. Speculation: English loans cluster in a few semantic fields.
- The language log-odds in `tab/language_fixef.tsv` are only interpretable in model 1, as the language shares. In the kernel models they trade off with each language's kernel effect, which has a large shared component (the kernels are flat), so their standard errors are large.
- Weakness: one sd for all six languages. A language whose words cluster more tightly than the others' is averaged with them.
- Weakness: 25 of the 174 words are marked international, including 7 of the 9 Italian words. For these the source language is less certain.

Alternatives considered:

- **mgcv `multinom`:** a true multinomial, but with a baseline category. The baseline-free version adds a term shared by all linear predictors, which stands in for the baseline's kernel effect. It crashes mgcv's initialiser, which assumes no more coefficients than observations per linear predictor. With a custom initialiser, one fit had not finished after 90 minutes. The version with a baseline is fast, but its kernel test depends on which language is the baseline.
- **One binomial model per language:** this works for the four large languages but not for Yiddish and Italian. With 9 words each, the phonological kernel separates them almost perfectly and its sd runs into the hundreds. The six tests are dependent, so they cannot be averaged. Holm across languages would be the test of "at all".

## Figures (`vis.R`)

```
viz/
  data_descriptive_stats.pdf     Distribution of p(back), words by source language and century, first mention by language
  mds_pref.pdf                   Both similarity spaces (classical scaling), coloured by p(back), and density by preference bin
  mds_lang.pdf                   Both similarity spaces, by source language, coloured by century
  predictions.pdf                Phonological vs semantic leave-one-out prediction, coloured by p(back) and by stratum
```

The maps use the same distances as the models: classical scaling of the alignment distances, and of the chord distances.

## Files

```
script/
  source_corpus.R                Candidate words from the corpus frequency list
  uesz_scrape.py                 Downloads the UESz single-letter PDFs
  etym_entry.R                   Pairs each word with its entry in the UESz text
  combine_data.R                 Corpus counts by word and suffix tag, transcription, stratum label
  calculate_phon_distances.R     Phonological distances via janet
  get_semantic_distances.py      Cosine distances from word embeddings
  complete_semantic_distances.R  Semantic distances in long, symmetric form
  complete_data.R                Keeps words with a word vector
  fit_gp.R                       Models, comparison, leave-one-out predictions
  bootstrap_gp.R                 Parametric bootstrap of the label test
  sim_lang.R                     Simulation check of the p(language) models
  vis.R                          Figures

dat/
  be1checked.tsv.zip             Candidate words, hand check in progress
  be1checked_hand_checked.tsv.zip  Candidate words, final hand check
  be2_etym.tsv                   Kept words with the location of their UESz entries (entry text not included)
  be2_etym_checked.tsv           Etymology coded from the entries (entry text not included)
  be2_etym_checked_hand_checked.tsv  Etymology, hand-checked (entry text not included)
  be3_freq.tsv                   Corpus counts by word and suffix tag, 217 words
  be3_wordlist.tsv               Word list with etymology, 217 words
  be4_filt.tsv                   Modelling data, 199 words
  be5_preds.tsv                  Modelling data with leave-one-out predictions
  word_distances.tsv.gz          Phonological distances
  semantic_distances.csv         Semantic distances, upper triangle
  semantic_distances_ignore_colname.tsv.gz  Semantic distances, long and symmetric
  siptar_torkenczy_toth_racz_hungarian.tsv  Binary phonological feature matrix, input to janet
  words.txt                      The modelled words as one regular expression, written by vis.R

tab/                             Model output, written by fit_gp.R (and bootstrap_gp.R, sim_lang.R)
  hyperparameters.tsv            Sigma and distance diagnostics
  back_tests.tsv                 p(back): likelihood ratio tests and Bayes factors
  back_ic.tsv                    p(back): AIC and BIC
  back_sd.tsv                    p(back): random effect sds
  back_fixef.tsv                 p(back): fixed effects with Wald 95% intervals
  language_*.tsv                 The same for p(language): tests, ic, sd, fixef
  language_sim.tsv               Simulation check of the p(language) models, written by sim_lang.R
  sensitivity.tsv                Kernel tests at half and double sigma, and with the repair on the kernel
  bootstrap_labels.tsv           Bootstrap p value of the label test

fit/                             Not tracked
  gp_loo.rds                     Leave-one-out predictions
  boot/                          Bootstrap chunks from bootstrap_gp.R
  sim_lang.rds                   Simulation results from sim_lang.R
```

## Data dictionary

### `dat/be4_filt.tsv` and `dat/be5_preds.tsv`

11,855 rows, one per word and suffix tag; 199 words, 391 suffix tags. Word-level columns repeat on each of the word's rows. `be5_preds.tsv` has all columns of `be4_filt.tsv` plus the last three below.

| column | description |
|--------|-------------|
| `lemma` | Hungarian orthographic form |
| `transcribed` | IPA-like transcription, the key into `word_distances.tsv.gz` |
| `lemma_freq` | corpus frequency of the word, all forms |
| `language` | source language, from UESz, hand-checked |
| `year` | year of first mention, where UESz gives one |
| `century` | century of first mention: hand-coded, or derived from `year` |
| `international` | UESz marks the word as international |
| `marked_slang` | the word is marked as slang (hand-coded, not used in the models) |
| `label` | stratum: `educated` (Latin, French, Italian, Spanish), `colloquial` (German, Yiddish), else `NA` |
| `llfpm10` | log10 word frequency per million |
| `xpostag` | morphological tag of the suffix combination |
| `form_back`, `freq_back` | most frequent back-suffixed form for this tag, and its frequency |
| `form_front`, `freq_front` | same for front |
| `back_count`, `front_count` | back and front counts, 0 where a variant is not attested |
| `varies` | both variants are attested for this word and tag |
| `lo_back` | log((back_count + 1) / (front_count + 1)) |
| `pred_gp_loo_phon` | leave-one-out prediction from model 2 (phonology): the word's log-odds of back for an average suffix tag |
| `pred_gp_loo_sem` | same from model 3 (semantics) |
| `ranint` | the word's log-odds of back for an average suffix tag, from model 1: intercept plus the word's random intercept. On the same scale as the predictions |

### Distance files

`dat/word_distances.tsv.gz` and `dat/semantic_distances_ignore_colname.tsv.gz` are long-format pairwise tables with columns `word1`, `word2`, `phon_dist`. Both are symmetric and include the zero diagonal. The phonological table is keyed on `transcribed`, the semantic table on `lemma`. In the semantic file, `phon_dist` holds cosine distances, hence the file name.

## Licence

MIT, see `LICENSE`.
