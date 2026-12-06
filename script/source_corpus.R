# get back vowel + e words out of the corpus again, get ranint

# -- setup, load -- #

setwd('~/Github/Racz2027vh')

library(tidyverse)

# webcorpus. on github!
c = arrow::read_parquet('~/Github/Webcorpus2FrequencyList/frequencies.parquet')

# -- wrangle -- #

## get forms

n = c |> 
  filter(
    xpostag == '[/N][Nom]', 
    lemma_syl_count == 2, 
    lemma == form,
    # hunspell # this drops too many things
    )

# get back+e words that end in a C
be = n |>
  mutate(
    vowels = str_remove_all(lemma, '[^aáeéiíoóöőuúüű]')
  ) |>
  filter(
    str_detect(vowels, '[aáoóuú]e'),
    str_detect(lemma, '[^aáeéiíoóöőuúüű]$')
         )

# -- write -- #

be |>
  select(lemma,lemma_freq) |>
  write_tsv('dat/be1.tsv')

