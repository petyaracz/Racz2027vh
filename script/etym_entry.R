# grab each lemma's own dictionary entry from the UESz text
# UESz groups word families: several headwords share one etymology section and one bibliography (🕮) paragraph
# an entry runs from its headword line to the end of the first bibliography paragraph after it,
# so a family member's entry includes the family's etymology but not the members listed before it
# rules, in order of preference:
# 1. headword: the lemma heads an entry ("lemma A:", optionally with homograph index and ×/∆/† marker)
# 2. crossref: the lemma is a cross-reference headword ("lemma → target"), we take the target's entry
# 3. runin: the lemma is a run-in sub-entry: glossed (followed by ’) after a ∼ or ▣ marker and before the family's bibliography,
#    and not preceded by a language label (ném., lat., ...), which marks a foreign form; we take the whole family block, from its first headword
# otherwise the entry is left empty

# -- head -- #

setwd('~/Github/Racz2027vh') # project root

library(tidyverse) # readr, stringr, purrr, dplyr

# -- fun -- #

# last line of the entry starting at line `start`: end of the first bibliography paragraph at or after it
getEntryEnd = function(start) {
  bib = bib_lines[bib_lines >= start][1] # first bibliography line of this entry's family
  if (is.na(bib)) { # no bibliography after this point (end of file)
    return(NA_integer_) # cannot delimit the entry
  }
  stop = stop_lines[stop_lines > bib][1] # first blank line or headword after the bibliography line
  if (is.na(stop)) { # bibliography paragraph runs to end of file
    return(length(lines)) # entry ends on last line
  }
  return(stop - 1L) # bibliography paragraph ends on the line before
}

# entry text between two lines, whitespace collapsed to single spaces
getEntryText = function(start, end) {
  if (is.na(end)) { # undelimited entry
    return(NA_character_) # leave empty
  }
  entry = lines[start:end] |> # entry lines
    paste(collapse = ' ') |> # one string
    str_squish() # collapse runs of whitespace, trim
  return(entry) # entry text
}

# whole-word regex for a lemma: no letter or combining diacritic directly before or after
wordPattern = function(lemma) {
  pattern = paste0('(?<![\\p{L}\\p{M}])', lemma, '(?![\\p{L}\\p{M}])') # e.g. docens but not docensé, docensség, xdocens
  return(pattern) # regex string
}

# first line of the family block that contains lemma as a run-in sub-entry, or NA
getRuninStart = function(lemma) {
  hits = str_locate_all(text, regex(paste0(wordPattern(lemma), '\\s*’')))[[1]][, 'start'] # glossed occurrences: lemma ’gloss’
  for (pos in hits) { # check occurrences in text order
    pre = str_sub(text, max(1L, pos - 40L), pos - 1L) # text just before the occurrence
    if (str_detect(pre, '\\p{Ll}+\\.\\s+(?:\\([^)]*\\)\\s+)*$')) { # preceded by a language label, e.g. "ném. (baj.-osztr.) amper": a foreign form, not a Hungarian run-in
      next # skip this occurrence
    }
    last_marker = max(c(0L, runin_pos[runin_pos < pos])) # nearest ∼/▣ run-in marker before the occurrence
    last_bib = max(c(0L, bib_pos[bib_pos < pos])) # nearest bibliography before the occurrence
    if (last_marker > last_bib) { # marker is in the current family block: occurrence is a run-in sub-entry
      line = findInterval(pos, line_offsets) # line holding the occurrence
      prev_bib = max(c(0L, bib_lines[bib_lines < line])) # bibliography closing the previous family
      start = entry_lines[entry_lines > prev_bib][1] # first headword of this family
      return(start) # enclosing family block
    }
  }
  return(NA_integer_) # no run-in occurrence
}

# -- data -- #

lines = read_lines('dat/uesz.txt') |>
  str_remove('^\\f+') # drop page-break form feeds that precede the first character of 3234 lines

etym = read_tsv('dat/lemma_ranint.tsv') # lemmas and random intercepts from source_corpus.R

# -- index -- #

hw_pattern = '^(\\S+?)[¹²³⁴⁵⁶⁷⁸⁹]* (?:([×∆†]) )?(A:|→ (\\S+))' # headword, homograph index, marker, then attestations (A:) or cross-reference (→ target)

heads = tibble(
  line = seq_along(lines), # line number
  m = str_match(lines, hw_pattern) # regex groups
) |>
  filter(!is.na(m[, 1])) |> # headword lines only
  transmute(
    line, # line number
    head = m[, 2], # headword without homograph index
    marker = m[, 3], # × ∆ † or NA
    type = if_else(m[, 4] == 'A:', 'entry', 'crossref'), # full entry or cross-reference
    target = str_remove_all(m[, 5], '[¹²³⁴⁵⁶⁷⁸⁹]') # cross-reference target without homograph index
  )

bib_lines = which(str_starts(lines, '🕮')) # bibliography lines close family blocks
stop_lines = sort(c(which(lines == ''), heads$line)) # a blank line or a headword ends a bibliography paragraph
entry_lines = heads |>
  filter(type == 'entry') |>
  pull(line) # lines that open an entry (not cross-references)

text = paste(lines, collapse = '\n') # whole dictionary as one string, for run-in search
line_offsets = cumsum(c(1L, nchar(lines[-length(lines)]) + 1L)) # character position where each line starts
runin_pos = str_locate_all(text, '[∼▣]')[[1]][, 'start'] # run-in markers (U+223C, not the ASCII ~ used for compounds)
bib_pos = str_locate_all(text, '🕮')[[1]][, 'start'] # bibliography markers

# -- run -- #

own = heads |>
  filter(type == 'entry', head %in% etym$lemma) |>
  select(lemma = head, start = line) |>
  mutate(entry_type = 'headword', entry_head = lemma) # rule 1

xref = heads |>
  filter(type == 'crossref', head %in% etym$lemma, !head %in% own$lemma) |> # rule 2 only where rule 1 fails
  select(lemma = head, entry_head = target) |>
  inner_join(
    heads |> filter(type == 'entry') |> select(head, start = line), # target's entry lines; inner join drops targets that are not entries
    by = c('entry_head' = 'head')
  ) |>
  mutate(entry_type = 'crossref') # rule 2

runin = tibble(lemma = setdiff(etym$lemma, c(own$lemma, xref$lemma))) |> # rule 3 only where rules 1 and 2 fail
  mutate(start = map_int(lemma, getRuninStart)) |> # enclosing family's first line
  filter(!is.na(start)) |> # run-ins only
  mutate(
    entry_head = heads$head[match(start, heads$line)], # headword of the enclosing family
    entry_type = 'runin' # rule 3
  )

entries = bind_rows(own, xref, runin) |>
  mutate(
    end = map_int(start, getEntryEnd), # last line of each entry
    text = map2_chr(start, end, getEntryText), # entry text
    range = paste0(start, '-', end) # line range in uesz.txt, for tracing
  ) |>
  summarise(
    entry = paste(text, collapse = ' ‖ '), # homographs joined with ‖
    entry_lines = paste(range, collapse = ', '), # their line ranges
    .by = c(lemma, entry_type, entry_head)
  )

etym = etym |>
  select(-any_of(c('entry_type', 'entry_head', 'entry_lines', 'entry'))) |> # drop columns from a previous run
  left_join(entries, by = 'lemma') # NA where no rule applies

# -- check -- #

etym |>
  count(entry_type) # lemmas per rule

etym |>
  filter(entry_type != 'headword') |>
  select(lemma, entry_type, entry_head, entry_lines) |>
  print(n = Inf) # non-headword matches, for hand-checking

etym |>
  filter(!is.na(entry)) |>
  mutate(n_chars = nchar(entry)) |> # entry length
  arrange(-n_chars) |>
  select(lemma, entry_type, entry_lines, n_chars) |>
  head(10) # longest entries: a missing bibliography would make an entry swallow the next family

# -- write -- #

write_tsv(etym, 'dat/lemma_ranint_etym.tsv', na = '') # empty cell where no entry
