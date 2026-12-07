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

d = read_tsv('dat/be5_preds.tsv')

# -- words -- #

words = d |> 
  distinct(lemma) |> 
  paste(collapse = '|')

words = paste0('(',words,')')

write_lines(words, 'dat/words.txt')

# -- words only -- #

dsum = d |> 
  distinct(lemma,ranint,llfpm10,language,year,century,international,pred_gp_loo_phon,pred_gp_loo_sem)

# -- etym -- #

dsum = dsum |> 
  mutate(
    century = ifelse(is.na(century), 'unknown', century) |> 
      fct_relevel('unknown', after = Inf),
  ) |>  
  mutate(
    n1 = n(),
    .by = language
  ) |> 
  mutate(
    n2 = n(),
    .by = century
  ) |> 
  mutate(
    language2 = ifelse(language %in% c('Yiddish','Latin','Italian','German','French','English'), language, 'Other'),
    borrowing_language = glue('{language2} (n = {n1})'),
    borrowing_period = glue('{century} (n = {n2})')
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
  select(lemma,ranint,llfpm10,borrowing_language,borrowing_period,international2) |> 
  knitr::kable('latex', digits = 2)

################################
# descriptive stats
################################

# lo x lang

dsum |> 
  filter(borrowing_language != 'other') |> 
  mutate(
    language2 = language2 |> 
      fct_relevel('Other','Yiddish','German','English','Italian','French','Latin')
  ) |> 
  ggplot(aes(ranint,language2)) +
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
  mutate(language2 = language2 |> 
           fct_relevel('Other','Yiddish','German','English','Italian','French','Latin')) |> 
  ggplot(aes(y = language2)) +
  geom_bar() +
  theme_few() +
  ylab('source language')

p2 = dsum |> 
  # mutate(borrowing_period = borrowing_period |> fct_relevel('before 16th c') |> fct_rev()) |>
  ggplot(aes(y = borrowing_period)) +
  geom_bar() +
  theme_few() +
  ylab('first mention')

p3 = dsum |>
  mutate(language2 = language2 |> 
           fct_relevel('Other','Yiddish','German','English','Italian','French','Latin')) |> 
  ggplot(aes(x = year)) +
  geom_histogram() +
  theme_few() +
  facet_wrap( ~ language2, ncol = 2) +
  xlab('first mention') +
  scale_y_continuous(breaks = c(1,3,5))

bigp = p0 / (p1 + p2) / p3 + plot_layout(heights = c(1,1,3)) + plot_annotation(tag_levels = 'i')
ggsave(plot = bigp, 'viz/data_descriptive_stats.pdf', width = 4, height = 8)

# p0 needs height for the flipped histogram and its repelled labels; p1/p2 are
# short bar charts but keep the full width now they are no longer side by side;
# p3 is 6 facets in 2 columns
# save_panel(p0, 'data_descriptive_stats', 1, width = 4, height = 3.5)
# save_panel(p1, 'data_descriptive_stats', 2, width = 4, height = 2.5)
# save_panel(p2, 'data_descriptive_stats', 3, width = 4, height = 2.5)
# save_panel(p3, 'data_descriptive_stats', 4, width = 4, height = 5)

################################
# MDS maps
################################

# top row, similarity space
# hmm
p4 = d |> 
  ggplot(aes(phonological_x,phonological_y,fill = log_odds_back)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = d |> filter(stem %in% label_stems),
    aes(label = stem),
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
    fill = 'log(back/front)'
    ) +
  ggtitle('phonological space')

p5 = d |> 
  ggplot(aes(semantic_x,semantic_y,fill = log_odds_back)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = d |> filter(stem %in% label_stems),
    aes(label = stem),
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
    fill = 'log(back/front)'
  ) +
  ggtitle('distributional semantic space')

# mid row, behaviour bin densities (no GAM smoothing: raw KDE per bin, same
# technique as the language row below so the whole figure shares one visual
# grammar); bins are a 25%-50%-25% split on log_odds_back, not equal thirds

d2 = d |>
  mutate(
    behaviour_bin = cut(
      log_odds_back,
      breaks = quantile(log_odds_back, probs = c(0, .25, .75, 1)),
      labels = c('front-preferring (0-25%)', 'mid (26-75%)', 'back-preferring (76-100%)'),
      include.lowest = TRUE
    )
  )

p6 = d2 |>
  ggplot(aes(phonological_x, phonological_y)) +
  geom_point(data = d, colour = 'grey85', alpha = .5, size = 1) +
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
  geom_point(data = d, colour = 'grey85', alpha = .5, size = 1) +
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

ggsave(here('viz', 'mds_pref.pdf'), width = 8.5, height = 9)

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

d_lang = d |>
  filter(borrowing_language %in% c('Latin', 'French', 'German', 'Yiddish')) |>
  mutate(
    borrowing_language = factor(borrowing_language, levels = c('Latin', 'French', 'German', 'Yiddish')),
    century = ((first_mention - 1) %/% 100) + 1
  )

p8 = d_lang |>
  ggplot(aes(phonological_x, phonological_y)) +
  geom_point(data = d |> select(-borrowing_language), colour = 'grey85', alpha = .5, size = 1) +
  geom_density_2d(data = d_lang |> filter(borrowing_language != 'Yiddish'), colour = 'black') +
  geom_point(aes(colour = century), size = 1.5, alpha = .75) +
  facet_wrap(~ borrowing_language, nrow = 1) +
  scale_colour_viridis_c(option = 'plasma', na.value = 'grey50') +
  theme_few() +
  theme(axis.title = element_blank(), axis.ticks = element_blank(), axis.text = element_blank()) +
  labs(colour = 'century') +
  ggtitle('phonological space')

p9 = d_lang |>
  ggplot(aes(semantic_x, semantic_y)) +
  geom_point(data = d |> select(-borrowing_language), colour = 'grey85', alpha = .5, size = 1) +
  geom_density_2d(data = d_lang |> filter(borrowing_language != 'Yiddish'), colour = 'black') +
  geom_point(aes(colour = century), size = 1.5, alpha = .75) +
  facet_wrap(~ borrowing_language, nrow = 1) +
  scale_colour_viridis_c(option = 'plasma', na.value = 'grey50') +
  theme_few() +
  theme(axis.title = element_blank(), axis.ticks = element_blank(), axis.text = element_blank()) +
  labs(colour = 'century') +
  ggtitle('distributional semantic space')

p8 / p9 + plot_layout(guides = 'collect') + plot_annotation(tag_level = 'i')

ggsave(here('viz', 'mds_lang.pdf'), width = 8, height = 4.5)

# 4 facets in a row each, plus the century legend they no longer share
save_panel(p8, 'mds_lang', 1, width = 9, height = 2.75)
save_panel(p9, 'mds_lang', 2, width = 9, height = 2.75)

# -- prediction plot -- #

# phonological prediction on x, distributional prediction on y, points coloured by observed log odds
p10 = d |> 
  ggplot(aes(predicted_loo_phon,predicted_loo_sem, fill = log_odds_back)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = d |> filter(stem %in% label_stems),
    aes(label = stem),
    size = 3,
    fill = 'lightgrey',
    min.segment.length = 0
  ) +
  scale_fill_viridis_c(na.value = "grey90", direction = -1) + 
  theme_few() +
  labs(
    x = 'phonological similarity prediction',
    y = 'distributional semantics prediction',
    fill = 'log(back/front)'
  ) +
  theme(legend.position = 'top')

# ... stratum label
p11 = d |> 
  ggplot(aes(predicted_loo_phon,predicted_loo_sem, fill = category_educated_other)) +
  geom_point(size = 3, pch = 21, alpha = .75) +
  geom_label_repel(
    data = d |> filter(stem %in% label_stems),
    aes(label = stem),
    size = 3,
    fill = 'lightgrey',
    min.segment.length = 0
  ) +
  scale_fill_viridis_d(na.value = "grey90", direction = -1, option = 'H') + 
  theme_few() +
  labs(
    x = 'phonological similarity prediction',
    y = 'distributional semantics prediction',
    fill = 'lexical stratum'
  ) +
  theme(legend.position = 'top')

# the y axis is dropped only in the composite, where p10 to the left already
# carries it; the standalone panel below keeps it
p10 + (p11 + theme(
  axis.title.y = element_blank(),
  axis.text.y = element_blank(),
  axis.ticks.y = element_blank()
)) + plot_layout(axes = 'collect')

ggsave(here('viz', 'predictions.pdf'), width = 8, height = 4.5)

# square panels, each with its own legend on top
save_panel(p10, 'predictions', 1, width = 4.5, height = 4.5)
save_panel(p11, 'predictions', 2, width = 4.5, height = 4.5)
