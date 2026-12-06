setwd('~/Github/Racz2027vh')

library(tidyverse)

s_dist = read_csv('dat/semantic_distances.csv')

s_dist = s_dist |> 
  mutate(phon_dist = semantic_distance)
s_dist$semantic_distance = NULL
s_dist2 = tibble(word1 = union(s_dist$word1, s_dist$word2), word2 = union(s_dist$word1, s_dist$word2)) |> # diagonal for every word: the last word of the upper triangle only appears in word2
  mutate(phon_dist = 0)
s_dist3 = tibble(word1 = s_dist$word2, word2 = s_dist$word1, phon_dist = s_dist$phon_dist)
s_dist_final = bind_rows(s_dist,s_dist2,s_dist3)

write_tsv(s_dist_final, 'dat/semantic_distances_ignore_colname.tsv.gz')
