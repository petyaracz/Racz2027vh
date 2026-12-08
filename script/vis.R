# -- head -- #

setwd('~/Github/Racz2027vh')

set.seed(1337)
library(tidyverse)
library(glue)
library(ggthemes)
library(ggrepel)
library(patchwork)

# -- panel output -- #

# the composite figures also go out one panel per file, for the manuscript to
# place them separately; naming is <composite name>_p<i>.pdf, numbered in the
# same order as the patchwork tags
panel_dir = path.expand('~/Documents/latex/vh_krr_hun/viz')
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)

# each panel gets its own width/height rather than its share of the composite:
# a panel that sat in a 1/3-height row needs more room once it stands alone
save_panel = function(plot, name, i, width, height){
  ggsave(file.path(panel_dir, glue('{name}_p{i}.pdf')), plot = plot, width = width, height = height)
}

# -- read -- #

d = read_tsv('dat/be5_preds.tsv') # lemma x suffix tag rows, lemma-level columns repeated
ph_dist = read_tsv('dat/word_distances.tsv.gz') # phonological distances, keyed on transcribed
s_dist = read_tsv('dat/semantic_distances_ignore_colname.tsv.gz') # cosine distances, keyed on lemma (value column is called phon_dist, ignore)

# -- words -- #

words = d |>
  distinct(lemma) |>
  pull(lemma) |> # a vector: paste() on a tibble writes out c("...")
  paste(collapse = '|')

words = paste0('(',words,')')

write_lines(words, 'dat/words.txt')

# -- words only -- #

dsum = d |> # one row per lemma
  distinct(lemma,transcribed,ranint,llfpm10,language,year,century,international,label,pred_gp_loo_phon,pred_gp_loo_sem)

# -- labels -- #

# seven named languages, the rest lumped into Other; in plots with language on the y axis this order runs bottom to top
language_levels = c('Other', 'Yiddish', 'German', 'English', 'Spanish', 'Italian', 'French', 'Latin')

# centuries before the 17th have 1 to 7 words each, 12 in all, so they are lumped
century_levels = c('16th century or earlier', '17th century', '18th century', '19th century', '20th century', '21st century', 'unknown')

dsum = dsum |>
  mutate(
    language = if_else(language %in% language_levels, language, 'Other') |> # lump the small languages
      factor(levels = language_levels), # fixed order
    century = case_when(
      is.na(century) ~ 'unknown', # no date of first mention
      century <= 16 ~ '16th century or earlier', # lumped
      century == 21 ~ '21st century', # the one ordinal that does not end in -th
      .default = paste0(century, 'th century') # 17th to 20th
    ) |>
      factor(levels = century_levels), # chronological, unknown last
    stratum = replace_na(label, 'unassigned') |> # English and the small languages have no stratum
      factor(levels = c('educated', 'colloquial', 'unassigned')) # legend order
  ) |>
  mutate(n_language = n(), .by = language) |> # words per language
  mutate(n_century = n(), .by = century) |> # words per century
  mutate(
    language_n = glue('{language} (n = {n_language})') |> fct_reorder(as.integer(language)), # barplot label, same order as language
    century_n = glue('{century} (n = {n_century})') |> fct_reorder(as.integer(century)) # barplot label, same order as century
  )

# -- mds -- #

# classical scaling of the distances fit_gp.R uses, first two dimensions. phonological: the raw alignment distances, whose
# first two dimensions are the same as those of the Euclidean version in fit_gp.R. semantic: chord distances

D_phon = ph_dist |>
  filter(word1 %in% dsum$transcribed, word2 %in% dsum$transcribed) |> # modelled words only
  pivot_wider(names_from = word2, values_from = phon_dist) |> # one column per word2
  column_to_rownames('word1') |> # word1 to rownames
  as.matrix() # square matrix
D_phon = D_phon[dsum$transcribed, dsum$transcribed] # dsum order

D_sem = s_dist |>
  filter(word1 %in% dsum$lemma, word2 %in% dsum$lemma) |> # modelled words only
  pivot_wider(names_from = word2, values_from = phon_dist) |> # one column per word2
  column_to_rownames('word1') |> # word1 to rownames
  as.matrix() # square matrix
D_sem = sqrt(2 * D_sem[dsum$lemma, dsum$lemma]) # chord distance, dsum order

mds_phon = cmdscale(D_phon, k = 2) # phonological map
mds_sem = cmdscale(D_sem, k = 2) # semantic map

dsum = dsum |>
  mutate(
    phonological_x = mds_phon[, 1], # first dimension
    phonological_y = mds_phon[, 2], # second dimension
    semantic_x = mds_sem[, 1], # first dimension
    semantic_y = mds_sem[, 2] # second dimension
  )

# -- words -- #

label_stems = c('kódex', 'duett', 'szoftver',  'fotel', 'haver', 'fater', 'macesz', 'matek', 'kolesz')

# -- list -- #

# a little over 9 billion words

dsum |>
  mutate(
    international2 = case_when(
      is.na(international) ~ '',
      international ~ 'international word',
      !international ~ ''
    )
  ) |>
  arrange(-ranint) |>
  select(lemma,ranint,llfpm10,language,century,international2) |>
  knitr::kable('latex', digits = 2)

################################
# descriptive stats
################################

# lo x lang

dsum |>
  ggplot(aes(ranint,language)) +
  geom_vline(aes(xintercept = 0), lty = 3) +
  geom_boxplot(width = .25) +
  geom_jitter(width = 0, height = 0.25, alpha = .1) +
  theme_few() +
  scale_x_continuous(
    # ASCII arrow: the default pdf device cannot encode U+2192, and cairo_pdf
    # needs XQuartz, so a Unicode arrow does not survive a headless Rscript run
    sec.axis = sec_axis(trans = ~ plogis(.), breaks = c(0.001, 0.01, 0.1, 0.5, 0.9, 0.99),
                        name = 'front -> back  p(back)'),
    name = 'log (back / front)',
    breaks = c(-9:5)
  ) +
  ylab('source language')

ggsave(glue::glue('{panel_dir}/lo_lang.pdf'), width = 6, height = 4)

p0 = dsum |>
  ggplot(aes(y = ranint)) +
  geom_histogram(aes(fill = after_stat(y))) +
  geom_rug(aes(color = ranint)) +
  geom_hline(aes(yintercept = 0), lty = 3) +
  geom_label_repel(
    data = dsum |> filter(lemma %in% label_stems),
    aes(x = 0, label = lemma),
    size = 2.5,
    fill = 'lightgrey',
    min.segment.length = 0
  ) +
  scale_fill_viridis_c(na.value = "grey90", direction = -1) +
  coord_flip() +
  xlab('') +
  scale_y_continuous(
    # ASCII arrow: the default pdf device cannot encode U+2192, and cairo_pdf
    # needs XQuartz, so a Unicode arrow does not survive a headless Rscript run
    sec.axis = sec_axis(trans = ~ plogis(.), breaks = c(0.001, 0.01, 0.1, 0.5, 0.9, 0.99),
                        name = 'front -> back  p(back)'),
    name = 'log (back / front)',
    breaks = c(-9:5)
  ) +
  guides(fill="none",colour = 'none') +
  theme_few()

p1 = dsum |>
  ggplot(aes(y = language_n)) +
  geom_bar() +
  theme_few() +
  ylab('source language')

p2 = dsum |>
  ggplot(aes(y = fct_rev(century_n))) + # earliest at the top
  geom_bar() +
  theme_few() +
  ylab('first mention')

p3 = dsum |>
  ggplot(aes(x = year)) +
  geom_histogram() +
  theme_few() +
  facet_wrap( ~ language, ncol = 2) +
  xlab('first mention') +
  scale_y_continuous(breaks = c(1,3,5))

bigp = p0 / free(p1) / free(p2) / p3 + plot_layout(heights = c(1.5,1.6,1.4,3.5)) + plot_annotation(tag_levels = 'i') # p1 and p2 stacked: with the (n = n) labels they do not fit side by side in 4 inches. free(): their long labels do not squeeze p0 and p3
ggsave(plot = bigp, 'viz/data_descriptive_stats.pdf', width = 4, height = 11)

# p0 needs height for the flipped histogram and its repelled labels; p1/p2 are
# short bar charts but keep the full width now they are no longer side by side;
# p3 is 8 facets in 2 columns
# save_panel(p0, 'data_descriptive_stats', 1, width = 4, height = 3.5)
# save_panel(p1, 'data_descriptive_stats', 2, width = 4, height = 2.5)
# save_panel(p2, 'data_descriptive_stats', 3, width = 4, height = 2.5)
# save_panel(p3, 'data_descriptive_stats', 4, width = 4, height = 5)

################################
# MDS maps
################################

# top row, similarity space
# hmm
p4 = dsum |>
  ggplot(aes(phonological_x,phonological_y,fill = ranint)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = dsum |> filter(lemma %in% label_stems),
    aes(label = lemma),
    size = 3,
    fill = 'lightgrey'
  ) +
  scale_fill_viridis_c(na.value = "grey90", direction = -1) +
  theme_few() +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank()
  ) +
  labs(
    fill = 'log (back / front)'
    ) +
  ggtitle('phonological space')

p5 = dsum |>
  ggplot(aes(semantic_x,semantic_y,fill = ranint)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = dsum |> filter(lemma %in% label_stems),
    aes(label = lemma),
    size = 3,
    fill = 'lightgrey',
    min.segment.length = 0
  ) +
  scale_fill_viridis_c(na.value = "grey90", direction = -1) +
  theme_few() +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank()
  ) +
  labs(
    fill = 'log (back / front)'
  ) +
  ggtitle('distributional semantic space')

# mid row, behaviour bin densities (no GAM smoothing: raw KDE per bin, same
# technique as the language row below so the whole figure shares one visual
# grammar); bins are a 25%-50%-25% split on ranint, not equal thirds

d2 = dsum |>
  mutate(
    behaviour_bin = cut(
      ranint,
      breaks = quantile(ranint, probs = c(0, .25, .75, 1)),
      labels = c('front-preferring (0-25%)', 'mid (26-75%)', 'back-preferring (76-100%)'),
      include.lowest = TRUE
    )
  )

p6 = d2 |>
  ggplot(aes(phonological_x, phonological_y)) +
  geom_point(data = dsum, colour = 'grey85', alpha = .5, size = 1) +
  geom_density_2d(colour = 'black') +
  facet_wrap(~ behaviour_bin, nrow = 1) +
  theme_few() +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank()
  ) +
  ggtitle('phonological space')

p7 = d2 |>
  ggplot(aes(semantic_x, semantic_y)) +
  geom_point(data = dsum, colour = 'grey85', alpha = .5, size = 1) +
  geom_density_2d(colour = 'black') +
  facet_wrap(~ behaviour_bin, nrow = 1) +
  theme_few() +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank()
  ) +
  ggtitle('distributional semantic space')

((p4 + p5) + plot_layout(guides = 'collect') )/ p6 / p7  + plot_annotation(tag_levels = 'i')

ggsave('viz/mds_pref.pdf', width = 8.5, height = 9)

# p4/p5 are single square-ish maps and carry their own legend once the composite
# no longer collects it; p6/p7 are 3 facets in a row, so they keep the full width
save_panel(p4, 'mds_pref', 1, width = 5, height = 4)
save_panel(p5, 'mds_pref', 2, width = 5, height = 4)
save_panel(p6, 'mds_pref', 3, width = 8.5, height = 3.25)
save_panel(p7, 'mds_pref', 4, width = 8.5, height = 3.25)

# bottom rows, source language clustering, restricted to the four languages
# with enough words to say anything about; grey backdrop = full word set for
# context; one density contour per language (German/French/Latin only, n = 9
# for Yiddish is too few for a KDE to mean anything); points coloured by
# century of first mention

d_lang = dsum |>
  filter(language %in% c('Latin', 'French', 'German', 'Yiddish')) |>
  mutate(
    language = factor(language, levels = c('Latin', 'French', 'German', 'Yiddish')), # facet order
    century = fct_drop(century) # only the centuries these four languages have
  )

p8 = d_lang |>
  ggplot(aes(phonological_x, phonological_y)) +
  geom_point(data = dsum |> select(-language), colour = 'grey85', alpha = .5, size = 1) +
  geom_density_2d(data = d_lang |> filter(language != 'Yiddish'), colour = 'black') +
  geom_point(aes(colour = century), size = 1.5, alpha = .75) +
  facet_wrap(~ language, nrow = 1) +
  scale_colour_viridis_d(option = 'plasma', end = .9) + # end short of yellow, which is hard to see on white
  theme_few() +
  theme(axis.title = element_blank(), axis.ticks = element_blank(), axis.text = element_blank()) +
  labs(colour = 'first mention') +
  ggtitle('phonological space')

p9 = d_lang |>
  ggplot(aes(semantic_x, semantic_y)) +
  geom_point(data = dsum |> select(-language), colour = 'grey85', alpha = .5, size = 1) +
  geom_density_2d(data = d_lang |> filter(language != 'Yiddish'), colour = 'black') +
  geom_point(aes(colour = century), size = 1.5, alpha = .75) +
  facet_wrap(~ language, nrow = 1) +
  scale_colour_viridis_d(option = 'plasma', end = .9) + # end short of yellow, which is hard to see on white
  theme_few() +
  theme(axis.title = element_blank(), axis.ticks = element_blank(), axis.text = element_blank()) +
  labs(colour = 'first mention') +
  ggtitle('distributional semantic space')

p8 / p9 + plot_layout(guides = 'collect') + plot_annotation(tag_level = 'i')

ggsave('viz/mds_lang.pdf', width = 8, height = 4.5)

# 4 facets in a row each, plus the century legend they no longer share
save_panel(p8, 'mds_lang', 1, width = 9, height = 2.75)
save_panel(p9, 'mds_lang', 2, width = 9, height = 2.75)

# -- prediction plot -- #

# phonological prediction on x, distributional prediction on y, points coloured by observed log odds
p10 = dsum |>
  ggplot(aes(pred_gp_loo_phon,pred_gp_loo_sem, fill = ranint)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = dsum |> filter(lemma %in% label_stems),
    aes(label = lemma),
    size = 3,
    fill = 'lightgrey',
    min.segment.length = 0
  ) +
  scale_fill_viridis_c(na.value = "grey90", direction = -1) +
  theme_few() +
  labs(
    x = 'phonological similarity prediction',
    y = 'distributional semantics prediction',
    fill = 'log (back / front)'
  ) +
  theme(legend.position = 'top', legend.title.position = 'top') # title above the key, so both legends fit side by side

# ... stratum label
p11 = dsum |>
  ggplot(aes(pred_gp_loo_phon,pred_gp_loo_sem, fill = stratum)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = dsum |> filter(lemma %in% label_stems),
    aes(label = lemma),
    size = 3,
    fill = 'lightgrey',
    min.segment.length = 0
  ) +
  scale_fill_manual(values = c(educated = '#56B4E9', colloquial = '#E69F00', unassigned = 'grey90')) + # colour-blind safe pair, unassigned greyed out
  theme_few() +
  labs(
    x = 'phonological similarity prediction',
    y = 'distributional semantics prediction',
    fill = 'lexical stratum'
  ) +
  theme(legend.position = 'top', legend.title.position = 'top') # title above the key, so both legends fit side by side

# the y axis is dropped only in the composite, where p10 to the left already
# carries it; the standalone panel below keeps it
p10 + (p11 + theme(
  axis.title.y = element_blank(),
  axis.text.y = element_blank(),
  axis.ticks.y = element_blank()
)) + plot_layout(axes = 'collect')

ggsave('viz/predictions.pdf', width = 8, height = 4.5)

# square panels, each with its own legend on top
save_panel(p10, 'predictions', 1, width = 4.5, height = 4.5)
save_panel(p11, 'predictions', 2, width = 4.5, height = 4.5)
