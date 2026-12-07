# tidy up be2 hand checked, add freqs from corpus, code contrasts

# -- setup, load -- #

setwd('~/Github/Racz2027vh')

library(tidyverse)

d = read_tsv('dat/be3_freq.tsv')
sem = read_tsv('dat/semantic_distances_ignore_colname.tsv.gz')
# phon = read_tsv('dat/word_distances.tsv.gz')

# -- keep only verbs that are in word vectors -- #

lemmas = unique(sem$word1)

d2 = filter(d, lemma %in% lemmas)

# -- write -- #

write_tsv(d2, 'dat/be4_filt.tsv')
