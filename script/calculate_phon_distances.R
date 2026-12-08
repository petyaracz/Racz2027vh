# Regenerates dat/word_distances.tsv.gz, the phonological distance matrix.
#
# Not part of the main pipeline: the distance matrix ships with the repo, so
# fit_gp.R and vis.R run without this script. It is here to document how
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

# -- read -- #

train = read_tsv('dat/be3_wordlist.tsv')

# segment column plus binary feature columns; empty cells are genuine NAs
features = read.delim(
  'dat/siptar_torkenczy_toth_racz_hungarian.tsv',
  na.strings = ''
)

# -- transcribe -- #

words = train$transcribed # transcribed in combine_data.R, the key fit_gp.R and vis.R look words up by

# -- run janet -- #

result = run_janet(features, words, gap_penalty = 1.0)

# -- write -- #

write_tsv(result$word_distances, 'dat/word_distances.tsv.gz')
