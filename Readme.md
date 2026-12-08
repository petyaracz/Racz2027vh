# VH

Code and data for a paper on vowel harmony in Hungarian loanwords, using Gaussian process models.

Hungarian loanwords with a back vowel followed by *e* show variable suffix harmony (*fotelban* vs *fotelben*). The project asks two questions:

1. What predicts a word's preference for back suffixes, p(back): its phonological similarity to other loanwords, its distributional-semantic similarity to them, or its etymology?
2. Does either similarity space recover the etymological stratum of a word: educated (Latin, French, Italian, Spanish) or colloquial (German, Yiddish)?

Both are answered in one step: each similarity space enters a mixed model of the corpus counts as a covariance structure over words.

## Running the code

Scripts set the working directory with `setwd('~/Github/Racz2027vh')`. Edit that line if the repo lives elsewhere.

The analysis runs from the tracked data:

```sh
Rscript script/fit_gp.R
Rscript script/vis.R
```

- `fit_gp.R` prints its model comparison tables and writes `dat/be5_preds.tsv`. It takes about a minute, because it loads the leave-one-out refits from `fit/gp_loo.rds`. `fit/` is not tracked: on a fresh clone, uncomment the refit block in `fit_gp.R` first, which takes about 15 minutes.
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

## Building the dataset

1. `source_corpus.R`: candidate words from the corpus frequency list. Two-syllable nouns in the nominative whose vowels include a back vowel followed by *e*, ending in a consonant. Writes `dat/be1.tsv` (not tracked).
2. Hand check, iterated until stable: `dat/be1checked.tsv.zip`, then `dat/be1checked_hand_checked.tsv.zip`. Each candidate gets `drop` (yes / no) and a `comment` giving the reason. The main heuristic: a word missing from the hunspell dictionary with a frequency under 1,000 is dropped (96,489 words). Everything else is checked by hand. The commonest reasons for dropping are personal names, unadapted foreign words, other proper nouns, compounds, typos, abbreviations and words that are not nouns. 218 of 98,423 candidates are kept.
3. `etym_entry.R`: pairs each kept word with its own entry in the UESz text, by deterministic rules: as a headword, as a cross-reference to another headword, or as a run-in sub-entry of a word family. Writes `dat/be2_etym.tsv`.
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
- Each `propto()` term is a second word effect whose covariance matrix is a kernel of the distances, `K = exp(-d^2 / (2 sigma^2))`. Words that are close in that space get correlated effects. This is a Gaussian process over words, fitted together with the counts. The question for each similarity space is whether its variance is above zero: do similar words behave alike?

p(back), eight models:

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

The covariates are international word, source language and marked slang. Languages with fewer than 5 words are merged into Other, and English is the baseline.

p(colloquial), four models (intercept only, phon, sem, both). These use the 118 words with a stratum label and one binary observation per word, so they have no `(1 | lemma)`.

### Why the distances have to be Euclidean

The kernel is used as a covariance matrix. A covariance matrix must not imply a negative variance for any weighted combination of word effects: it must have no negative eigenvalues. Otherwise the likelihood is not defined. The Gaussian kernel meets this at every sigma if and only if the distances are Euclidean, meaning the words can be placed as points in some space so that the distances are straight-line distances.

- **Phonological:** alignment distances are not Euclidean. Example: words A, B and C are each 2 apart, and D is 1 from each. No arrangement of points does this, because the centre of a triangle with sides of 2 is 1.15 from each corner, not 1. The larger sigma is, the more this shows in the kernel.
- **Semantic:** cosine distance is half the squared straight-line distance between normalised vectors. Squaring it again in the kernel breaks it. The chord distance, `sqrt(2 * cosine distance)`, is Euclidean exactly.

What `fit_gp.R` does:

- **Phonological distances: classical scaling, then straight-line distances.** This is done once, before sigma is set, and does not use the outcome.
  1. Start from `D`, the 199 x 199 matrix of janet alignment distances (19,701 word pairs).
  2. Square every entry and double-centre: `B = -1/2 J D^2 J`, where `J = I - 11'/n` subtracts row and column means. If `D` were Euclidean, `B` would be the matrix of inner products between centred word coordinates, and none of its eigenvalues would be negative.
  3. Eigendecompose `B`. 66 eigenvalues are positive and 132 are negative (one is zero, from the centring). The negative ones are the part of `D` that no space can hold. They carry 26% of the eigenvalue mass: the sum of the absolute negative eigenvalues over the sum of all absolute eigenvalues.
  4. Keep the 66 positive dimensions. Each word's coordinates are its entries in those eigenvectors, each scaled by the square root of its eigenvalue.
  5. Take the straight-line distances between words in that 66-dimensional space. These are Euclidean by construction.
  - The result keeps the structure of the alignment distances: Pearson r = 0.97 and Spearman rho = 0.97 over the 19,701 pairs.
  - Every distance grows, because the negative dimensions only ever subtract from a squared distance. The range goes from 0.17 to 6.92 to 0.90 to 7.62, and the median from 3.88 to 4.84.
  - Weakness: the closest pairs grow most in relative terms, so nearest neighbours are the least faithfully kept.
- **Semantic distances: chord distance.** No repair is involved: the chord distance is the right distance to put into the kernel.
  1. Start from the cosine distances `c = 1 - cos(theta)` between the words' 600-dimensional word2vec vectors.
  2. For vectors normalised to length 1, the squared straight-line distance between two words is `2 - 2 cos(theta) = 2c`. So the chord distance, `d = sqrt(2c)`, is the straight-line distance between the normalised vectors, and is Euclidean exactly.
  3. The kernel on chord distances is `exp(-2c / (2 sigma^2)) = exp(-c / sigma^2)`: the cosine distance enters once, not squared.
  - The cosine distances are bunched: 80% of pairs lie between 0.78 and 1.02 (full range 0.41 to 1.20). The chord distances run from 0.90 to 1.55, with a median of 1.35. The bunching makes the semantic kernel flat (see the next bullet).
- **Sigma and the kernels.**
  1. Sigma is the median pairwise distance of each Euclidean matrix: 4.84 phonological, 1.35 semantic (the median heuristic). It is computed from the distances alone.
  2. The kernel is `K_ij = exp(-d_ij^2 / (2 sigma^2))`. With sigma at the median distance, the median word pair has a kernel correlation of exp(-1/2) = 0.61 in both spaces.
  3. The same two kernels are used in every model. For the stratum models they are cut down to the rows and columns of the 118 labelled words. A submatrix of a valid covariance matrix is itself valid.
  4. Each kernel enters as a correlation matrix (unit diagonal), so its estimated standard deviation is the sd of that similarity effect on the log-odds scale. The variances are estimated in every fit; sigma is not.
  5. As a safeguard, eigenvalues below 1e-6 are raised to 1e-6 and the matrix is rescaled to unit diagonal, so that it is strictly positive definite for fitting. With these kernels this changes nothing: the smallest eigenvalues are 0.005 (phonological) and 0.11 (semantic), and no entry moves by more than 1e-13.
  - Why sigma is fixed rather than estimated: choosing it by likelihood would select it on the outcome, which the 1-df tests do not account for. And when a kernel's variance is 0, sigma has no effect on the model at all, so it cannot be tested together with the variance. With sigma fixed first, each kernel test is a test of one variance.
  - Weakness: the kernels are fairly flat. Between the 10th and 90th percentile, off-diagonal correlations run from 0.48 to 0.74 (phonological) and 0.57 to 0.65 (semantic), and the first eigenvalue carries 62% of each kernel's trace. This shared component overlaps with the model intercept, which is therefore poorly identified when the kernels are in (model 6: -7.6, SE 2.6). The kernel tests are unaffected.
  - Weakness: if the median is far from the best sigma, the tests lose power. The sensitivity check at half and double sigma covers this.

### Sensitivity check

Two choices above could drive the results: the value of sigma, and where the non-Euclidean part of the distances is removed. `fit_gp.R` refits the kernel models without covariates under three alternative settings and reruns their tests.

What is refitted: p(back) models 2 (phon), 3 (sem) and 5 (phon + sem). Model 1 has no kernel and stays as it is. Four tests per setting: phonology over intercepts only (1 vs 2), semantics over intercepts only (1 vs 3), semantics added to phonology (2 vs 5), phonology added to semantics (3 vs 5).

The settings:

1. **Half sigma:** 2.42 phonological, 0.67 semantic, on the same Euclidean distances. Narrower kernels: only close neighbours are correlated.
2. **Double sigma:** 9.68 phonological, 2.70 semantic. Wider kernels: correlations are closer to uniform across all pairs.
3. **Repair on the kernel instead of the distances:**
   - Start from the raw distances: the alignment distances, and the cosine distances, not the chord distances.
   - Sigma is the median raw distance: 3.88 phonological, 0.91 semantic.
   - Build the kernel `exp(-d^2 / (2 sigma^2))`. On these distances it is not a valid covariance matrix.
   - Eigendecompose it, raise the negative eigenvalues to 1e-6, rebuild the matrix and rescale it to unit diagonal.
   - The part removed is 9.7% of the phonological kernel's eigenvalue mass and 1.8% of the semantic kernel's (sum of the absolute negative eigenvalues over the sum of all absolute eigenvalues).
   - Unlike the repair on the distances, the amount removed depends on sigma: nothing at very small sigma, and generally more as sigma grows.

Chi-squared, 1 df:

| setting | phon over intercepts | sem over intercepts | sem added to phon | phon added to sem |
|---|---|---|---|---|
| main (Euclidean distances, median sigma) | 67.9 | 49.6 | 50.7 | 69.0 |
| half sigma | 71.9 | 50.7 | 32.1 | 53.3 |
| double sigma | 61.1 | 47.3 | 50.7 | 64.4 |
| repair on the kernel | 68.1 | 50.0 | 48.5 | 66.6 |

Reading:

- Every test stays large. The weakest, semantics added to phonology at half sigma (32.1), is still three times the chi-squared needed for p = .001 (10.8).
- Phonology is ahead of semantics in every setting, both on its own and added to the other.
- The place of the repair matters least: no test moves by more than 2.4.
- Sigma matters more, mainly for the tests with both kernels. At half sigma each kernel adds less over the other.
- Not covered: the models with covariates (4, 6, 7, 8) and the stratum models are not refitted.
- Weakness: half and double are a conventional bracket, not derived from the data, and the check runs on the same data as the main analysis.

### Model comparison

- **Likelihood ratio tests** on nested pairs: each kernel over intercepts only, each kernel added to the other, each kernel over the covariates, and each kernel added to the other plus covariates. A kernel adds one variance parameter, so these are 1-df tests. Testing a variance at zero, its lowest possible value, makes them conservative.
- **AIC and BIC** over all models, mainly for phonology vs semantics (model 2 vs 3), which are not nested.

### Why the predictions come from leave-one-out refits

The models fit differently, but their in-sample predictions are almost identical: r = 0.999 between models 2, 3 and 6. Even model 1, without kernels, gives the same predictions.

The reason is that every model gives each word its own effect, and the words have a lot of data (a median of 1,534 tokens). Each word's effect is pinned to its own counts, whatever the covariance structure says. The models only differ in how they split that effect between the idiosyncratic intercept and the kernels.

The fit differences come from elsewhere. The likelihood combines two parts:

1. **Data term:** how well the word effects reproduce the counts. This is the same across models to within 3 log-likelihood points.
2. **Prior term:** how plausible that set of word effects is under the model's covariance. This carries the whole difference: 82 points between models 1 and 6.

Under model 1, the pattern of preferences is 199 independent accidents. Under model 2, it is what you would expect if phonologically similar words behave alike. That is what the fit statistics measure, so they are informative, but in-sample predictions are not.

To see what each similarity space says about a word, its own data have to be taken away. For each word, `fit_gp.R` refits model 2 (and model 3) without that word. It then predicts the word's kernel effect from the other words' kernel effects, through the kernel (kriging). The word's idiosyncratic intercept is set to 0, since nothing is known about it. The prediction is the model intercept plus that kernel effect: the word's log-odds of back for an average suffix tag.

A shortcut that uses the neighbours' effects from the full fit is not used. Those effects were estimated with the word's own data in the fit, so they pull the prediction towards what was observed. The refits (398 fits) are saved in `fit/gp_loo.rds`.

The predictions are for description and figures. The tests above carry the inference.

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
  vis.R                          Figures

dat/
  be1checked.tsv.zip             Candidate words, hand check in progress
  be1checked_hand_checked.tsv.zip  Candidate words, final hand check
  be2_etym.tsv                   Kept words with their UESz entries
  be2_etym_checked.tsv           Etymology coded from the entries
  be2_etym_checked_hand_checked.tsv  Etymology, hand-checked
  be3_freq.tsv                   Corpus counts by word and suffix tag, 217 words
  be3_wordlist.tsv               Word list with etymology, 217 words
  be4_filt.tsv                   Modelling data, 199 words
  be5_preds.tsv                  Modelling data with leave-one-out predictions
  word_distances.tsv.gz          Phonological distances
  semantic_distances.csv         Semantic distances, upper triangle
  semantic_distances_ignore_colname.tsv.gz  Semantic distances, long and symmetric
  siptar_torkenczy_toth_racz_hungarian.tsv  Binary phonological feature matrix, input to janet
  words.txt                      The modelled words as one regular expression, written by vis.R

fit/                             Not tracked
  gp_loo.rds                     Leave-one-out predictions

gp.md                            Modelling notes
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
| `marked_slang` | the word is marked as slang |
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
