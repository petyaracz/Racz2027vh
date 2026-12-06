# Regenerates dat/word_distances.tsv.gz, the phonological distance matrix.
#
# Not part of the main pipeline: the distance matrix ships with the repo, so
# dat_setup.R and fit_krr.R run without this script. It is here to document how
# the distances were produced and to let them be rebuilt from scratch.
#
# Distances are alignment-based, computed by janet over a binary phonological
# feature matrix. janet is not on CRAN:
#   remotes::install_github('petyaracz/JANET')

# -- head -- #

setwd('~/Github/Racz2027vh')

set.seed(1337)
library(tidyverse)
library(janet)

# -- functions -- #

# Hungarian orthography to the IPA-like transcription janet is keyed on. This
# reproduces the `transcribed` column of dzsungel.tsv exactly for the current
# word list. The 'ly' rule is inert here (no stem contains 'ly') but is kept
# because it was present when the shipped matrix was built.
transcribeIPA = function(dat) {
  dat |> stringr::str_replace_all(c(
    'x' = 'ks', 'cs' = 'č', 'zs' = 'ž', 'ty' = 'ṯ', 'gy' = 'ḏ',
    'ny' = 'ṉ', 'sz' = 'ß', 's' = 'š', 'ß' = 's', 'ck' = 'kk',
    'codec' = 'kodek', 'ch' = 'h', 'ly' = 'j'
  ))
}

# -- read -- #

train = read_tsv('dat/be3_ranint.tsv')

# segment column plus binary feature columns; empty cells are genuine NAs
features = read.delim(
  'dat/siptar_torkenczy_toth_racz_hungarian.tsv',
  na.strings = ''
)

# -- transcribe -- #

words = transcribeIPA(train$lemma)

# -- run janet -- #

result = run_janet(features, words, gap_penalty = 1.0)

# -- write -- #

write_tsv(result$word_distances, 'dat/word_distances.tsv.gz')
