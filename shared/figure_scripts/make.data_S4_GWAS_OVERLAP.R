# make.data_S4_GWAS_OVERLAP.R
# Builds data S4: for each dog GWAS region of a blood trait (clinical analytes and plasma
# metabolites), whether it lifts over to hg38, whether it overlaps a human GWAS association, and
# how closely the overlapping human trait matches the dog trait (match scores from the OpenAI API).
# Last step of the human GWAS comparison.
#
# Builds on: the human GWAS comparison files in ../figure_input_data/human_gwas_overlap/, made
#   by scripts that are not released (GWAS Catalog associations
#   (EBI) intersected with bedtools with the dog GWAS regions lifted over to hg38 (liftOver); dog-human
#   trait match scores from the OpenAI API). S_GWAS_RAW_OVERLAP.tsv: dog GWAS regions and the
#   human associations they overlap; S_TRAIT_MATCH.tsv: dog-human trait match scores. Also data
#   S2 and S3, read from the published tables in ../figure_input_data/DAP_supp_data.rds. Every
#   column of data S4 is made here.
#
# Produces: data S4
# Reads:    ../figure_input_data/human_gwas_overlap/S_GWAS_RAW_OVERLAP.tsv, S_TRAIT_MATCH.tsv;
#           ../figure_input_data/DAP_supp_data.rds (data S2, S3; data S4 for the comparison)
# Writes:   ../supp_tables_reproduced/data_S4_GWAS_OVERLAP.tsv;
#           ../figures_stats/make.data_S4_GWAS_OVERLAP.stats.txt (counts for the Supplementary
#           Methods, and the comparison with the published data S4)
# Run after: nothing (the human GWAS comparison files are given)

library(tidyverse)
source("util.cleaning.R")        # supp_data_rds, stats_begin(), stat_message()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()

# Human GWAS comparison files (made by scripts that are not released)
gwas_overlap_tsv <- "../figure_input_data/human_gwas_overlap/S_GWAS_RAW_OVERLAP.tsv"     # dog GWAS peaks overlapping human GWAS hits
trait_match_tsv  <- "../figure_input_data/human_gwas_overlap/S_TRAIT_MATCH.tsv"          # dog-human trait match scores
stats_begin("make.data_S4_GWAS_OVERLAP")

# ---- Settings ----
sugP     <- 1e-6        # dog regions with region P <= sugP (suggestive threshold)
# Generic human traits, not matched to dog traits (also skipped when pairs are scored in
# scoring the dog-human trait pairs)
generic_traits <- c("metabolite", "cholesterol")

# ---- Load data ----
# Overlap table and trait match scores: always
# re-read (small files)
raw_gwas_overlap <- as_tibble(read.delim(gwas_overlap_tsv, na.strings = c("NA", ""), header = TRUE))
raw_matching     <- as_tibble(read.delim(trait_match_tsv, na.strings = c("NA", ""), header = TRUE))

dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment

# ---- Blood traits and their dog GWAS regions ----
bloodPhenos <- raw_S2_ALL_PHENOS %>%
  filter(paper_phenotype_category %in% c("Clinical analytes", "Plasma metabolites")) %>%
  select(phenotype, plot_label, standard_name) %>% mutate(plot_label = tolower(plot_label)) %>% distinct()

# Dog GWAS regions with p <= sugP for those traits
dog_regions <- raw_S3_GWAS_REGIONS %>% filter(region_P <= sugP) %>%
  inner_join(bloodPhenos %>% select(phenotype) %>% distinct()) %>%
  select(phenotype, region, CHR, region_start, region_end) %>% distinct()

# ---- Human GWAS hits overlapping the lifted-over dog regions ----
# Lifted-over records with a human p value
overlap <- raw_gwas_overlap %>% filter(lifted_over & !is.na(human_P)) %>% mutate(log_human_P = -log10(human_P)) %>%
  select(phenotype, region, gwas_catalog_trait_name = human_trait_name, log_human_P, human_chr, gwas_pos, PUBMEDID) %>%
  distinct()

# Lift-over status (and coordinates on hg38) per dog region, without the human association columns
lifted <- raw_gwas_overlap %>%
  select(-dog_SNP, -gwas_hit_name, -human_trait_name, -gwas_catalog_trait_name, -human_P, -PUBMEDID,
         -gwas_pos, -gwas_pos_end) %>%
  distinct()

# Rank human hits within each dog phenotype and region (carried through the joins below; not
# written to data S4)
overlap <- overlap %>% group_by(phenotype, region) %>% mutate(rank = rank(-log_human_P, ties.method = "min"))

# PubMed IDs combined per phenotype, region and human trait
pubmedids <- overlap %>% select(phenotype, region, gwas_catalog_trait_name, log_human_P, PUBMEDID) %>%
  distinct() %>% arrange(-log_human_P) %>% group_by(phenotype, region, gwas_catalog_trait_name, PUBMEDID) %>%
  summarize(log_human_P = max(log_human_P)) %>% ungroup()
pubmedids <- pubmedids %>% arrange(-log_human_P) %>% group_by(phenotype, region, gwas_catalog_trait_name) %>%
  summarize(PUBMEDID = paste(PUBMEDID, collapse = "|"), log_human_P = max(log_human_P)) %>% ungroup() %>% distinct()

# Reattach PubMed IDs; add a human chr_pos identifier
overlap <- overlap %>% select(-PUBMEDID) %>% distinct() %>% inner_join(pubmedids)
overlap <- overlap %>% mutate(gwas_chr_pos = paste0("human_", human_chr, "_", gwas_pos)) %>%
  select(-human_chr, -gwas_pos) %>% mutate(overlap_human_peak = TRUE)

# ---- Dog-human trait match scores ----
matching <- raw_matching %>%
  select(standard_name, gwas_catalog_trait_name = human_trait_name, match_score = score) %>% distinct()
matching <- matching %>% filter(!gwas_catalog_trait_name %in% generic_traits)

# ---- Per-region lift-over and overlap flags ----
# several human hits can map to one dog region
all <- dog_regions %>% left_join(lifted) %>% left_join(overlap, relationship = "many-to-many") %>%
  replace_na(list(lifted_over = FALSE, overlap_human_peak = FALSE)) %>%
  select(phenotype, region, CHR, region_start, region_end, region_P, lifted_over, overlap_human_peak) %>% distinct()

# Supplementary Methods: dog region-trait pairs compared with human GWAS, and how many lifted over
pairs <- all %>% group_by(phenotype, region) %>% summarise(lifted_over = any(lifted_over), .groups = "drop")
stat_message(sprintf("Supplementary Methods: dog GWAS region-trait pairs (blood traits, region p <= %g): %d; lifted over to hg38: %d (%.1f%%); overlap a human GWAS association: %d",
                     sugP, nrow(pairs), sum(pairs$lifted_over), 100 * mean(pairs$lifted_over),
                     n_distinct(paste(all$phenotype, all$region)[all$overlap_human_peak])))
stat_message(sprintf("Overlap file (S_GWAS_RAW_OVERLAP.tsv): %d region-trait pairs, %d lifted over",
                     nrow(distinct(raw_gwas_overlap, phenotype, region)),
                     nrow(distinct(filter(raw_gwas_overlap, lifted_over), phenotype, region))))

# ---- Phenotype names, match scores and match type ----
overlap <- bloodPhenos %>% select(phenotype, standard_name, plot_label) %>%
  distinct() %>% inner_join(overlap) %>% inner_join(matching)

# Best (lowest) match score per phenotype and region
overlap <- overlap %>% group_by(phenotype, region) %>% summarize(match_score = min(match_score)) %>%
  inner_join(overlap) %>% distinct() %>% ungroup()

# Match score (1 = same measure ... 5 = no clear relationship) -> match type
overlap <- overlap %>% mutate(match_type = if_else(match_score == 1, "same",
                                                   if_else(match_score <= 2, "direct",
                                                   if_else(match_score <= 3, "indirect",
                                                           if_else(match_score <= 4, "correlated",
                                                                   "unrelated/unknown")))))

# Strongest human association per phenotype, region and match type
overlap <- overlap %>% group_by(phenotype, region, match_score, match_type) %>%
  summarize(log_human_P = max(log_human_P)) %>% inner_join(overlap)

# ---- Region-level output table (data S4) ----
# Every dog region, with its best-matching overlapping human traits (if any); human P back on the
# P scale
overlap <- all %>% inner_join(overlap)
all <- all %>% left_join(overlap)
all <- all %>% distinct() %>% left_join(overlap)
all <- all %>%
  select(phenotype, region, CHR, region_start, region_end, region_P, lifted_over, overlap_human_peak,
         gwas_catalog_trait_name, match_score, match_type, log_human_P, PUBMEDID) %>%
  distinct() %>% arrange(region_P) %>% mutate(human_P = 10**-log_human_P) %>% select(-log_human_P)

# ---- Output ----
write_supp_table(all, "data_S4_GWAS_OVERLAP")
compare_to_published(all, "raw_S4_GWAS_OVERLAP", "data S4", supp = dat)
stat_message("Data S4 rows: ", nrow(all), " (one per region-trait pair and best-matching human trait)")
stats_end()
