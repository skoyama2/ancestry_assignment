library(data.table)
library(tidyverse)

d = fread("../data/gnomad_meta_updated.tsv", colClasses = c(s = "character"))

out = d %>%
  select(s, pop = population_inference.pop, release, high_quality) %>%
  filter(release, pop != "oth") %>%
  mutate(pop = ifelse(pop %in% c("nfe", "fin"), "eur", pop))

stopifnot(!anyDuplicated(out$s), !anyNA(out$pop))

fwrite(out, "../out/gnomad_meta_ancestry.tsv", sep = "\t", quote = FALSE)

writeLines(c("#IID", out$s), "../out/gnomad_meta_ancestry.keep")
