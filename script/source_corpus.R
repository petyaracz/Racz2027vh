# get back vowel + e words out of the corpus again, get ranint

## setup, load

setwd('~/Github/Racz2027vh')

library(tidyverse)
library(glmmTMB)

c = arrow::read_parquet('~/Github/Webcorpus2FrequencyList/frequencies.parquet')
be1 = read_tsv('dat/be1checked.tsv') |> filter(drop == 'no') # hand-checked keeps only

## get forms

n = c |> 
  filter(
    xpostag == '[/N][Nom]', 
    lemma_syl_count == 2, 
    lemma == form,
    # hunspell
    )

# be = n |>
#   mutate(
#     vowels = str_remove_all(lemma, '[^aáeéiíoóöőuúüű]')
#   ) |>
#   filter(
#     str_detect(vowels, '[aáoóuú]e'),
#     str_detect(lemma, '[^aáeéiíoóöőuúüű]$')
#          )
# 
# be |>
#   select(lemma,vowels)
# 
# be |>
#   select(lemma,lemma_freq) |>
#   write_tsv('dat/be1.tsv')

# hand-check: drop if
# compound (hadtest)
# has more prevalent pronunciation (burleszk, latens, ádvent)
# has more spellings (sparhelt, sparherd, sparhert - kept the first one. also kukker gukker mater máter)

be_forms = c |>
  filter( # no hunspell filter: hunspell is a lemma-level flag and would drop hand-kept lemmas missing from the dictionary (kolesz, komment)
    lemma %in% be1$lemma,
    str_detect(xpostag, '^\\[\\/N\\]'),
    str_starts(form, fixed(lemma)) # drop spelling variants (boxer, boyler): otherwise str_remove leaves the whole form and its back stem vowel reads as a back suffix
         ) |>
  mutate(
    suffix = str_sub(form, str_length(lemma) + 1), # strip stem by position, not regex
    suffix_back = str_detect(suffix, '[aáoóuú]')
  )

# be_forms |>
#   count(xpostag, sort = T) |>
#   filter(
#     !xpostag %in% c('[/N][Nom]','[/N][Acc]','[/N][Ter]','[/N][Cau]','[/N][AnP][Nom]','[/N][Pl][AnP][Nom]')
#   ) |>
#   View()

# -- #

## drop non-harmonic 
# non-harmonic suffixes
nonharmonic = c(
  '[/N][_Adjz_Type:forma/Adj][Acc]','[/N][AnP.Pl][Acc]','[/N][AnP.Pl][Supe]','[/N][Fam.Pl][AnP][Acc]','[/N][AnP][Cau]','[/N][AnP][Ter]','[/N][AnP][EssFor:ként]','[/N][Fam.Pl][Cau]','[/N][EssFor:képp]','[/N][EssFor:képpen]','[/N][_Adjz_Type:forma/Adj][Nom]',"[/N][Poss.3Sg][Temp]","[/N][Poss.3Pl][Temp]","[/N][Pl][Temp]","[/N][Poss.1Pl][Temp]",'[/N][Temp]','[/N][Fam.Pl][AnP][Nom]','[/N][AnP][Supe]','[/N][AnP][Acc]','[/N][EssFor:ként]','[/N][AnP.Pl][Nom]','[/N][Fam.Pl][Nom]','[/N]','[/N][Nom]','[/N][Acc]','[/N][Ter]','[/N][Cau]','[/N][AnP][Nom]','[/N][Pl][AnP][Nom]','[/N][Fam.Pl][AnP][Supe]'
)

be_forms_filt = be_forms |> 
  filter(!xpostag %in% nonharmonic) |> # drop non-harmonising suffixes
  mutate(
    j_variant = str_detect(xpostag, 'Poss') & str_detect(suffix, '^j') # possessive -ja/-je allomorph (vs -a/-e)
  ) |> 
  arrange(-freq) |> # most frequent form first
  slice(1, .by = c(lemma, xpostag, suffix_back, j_variant)) |> # keep top form per exponent: drops junk, keeps back/front and j/no-j variants
  summarise(
    form = paste(form, collapse = '/'), # keep both possessive forms for inspection
    freq = sum(freq), # sum j/no-j possessive variants (other cases have one row here)
    .by = c(lemma, lemma_freq, llfpm10, xpostag, suffix_back) # one row per lemma x case x harmony
  )

# be_forms_filt |> 
#   select(form,freq,suffix_back) |> 
#   sample_n(10) |> 
#   arrange(suffix_back)

## wide

be_forms_filt_front = be_forms_filt |> 
  filter(!suffix_back) |> 
  select(lemma,lemma_freq,llfpm10,xpostag,form,freq) |> 
  rename(
    form_front = form,
    freq_front = freq
  )

be_forms_filt_back = be_forms_filt |> 
  filter(suffix_back) |> 
  select(lemma,lemma_freq,llfpm10,xpostag,form,freq) |> 
  rename(
    form_back = form,
    freq_back = freq
  )

be_forms_filt_wide = full_join(be_forms_filt_back,be_forms_filt_front) |> 
  mutate(
    front_count = ifelse(is.na(freq_front),0,freq_front),
    back_count = ifelse(is.na(freq_back),0,freq_back),
    varies = !is.na(freq_front) & !is.na(freq_back),
    lo_back = log((back_count + 1)/(front_count + 1))
  )

## health checks

be_forms_filt_wide |> 
  count(varies)

be_forms_filt_wide |> 
  sample_n(10) |> 
  select(lemma,llfpm10,xpostag,form_back,form_front,back_count,front_count)

be_forms |> filter(lemma %in% c('bokszer','bojler')) |> count(suffix_back)

## fit model

fit1 = glmmTMB(cbind(back_count,front_count) ~ (1|xpostag) + (1|lemma), data = be_forms_filt_wide, family = binomial)

tags = ranef(fit1)[[1]][[1]] |> 
  rownames_to_column() |> 
  as_tibble() |> 
  arrange(`(Intercept)`)

lemmas = ranef(fit1)[[1]][[2]] |> 
  rownames_to_column() |> 
  as_tibble() |> 
  arrange(`(Intercept)`) |> 
  rename(
    lemma = rowname,
    ranint = `(Intercept)`
  )

# -- write -- #

write_tsv(lemmas, 'dat/lemma_ranint.tsv')
write_tsv(be_forms_filt_wide, 'dat/lemma_wide.tsv')
