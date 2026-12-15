# make.data_S10_COX_ANCESTRY_COLUMNS.R
# Adds the mortality hazard ratios from the Cox models of run.COX_ANCESTRY_ADJUSTED.R (the same
# dogs without and with adjustment for breed ancestry) as extra columns of data S10.
#
# ADDS COLUMNS TO AN EXISTING TABLE: this script makes only the eight ancestry-model columns of
# data S10 (n_dogs_ancestry_models to p_ancestry_adjusted), from the cache of
# run.COX_ANCESTRY_ADJUSTED.R. The other columns of data S10 were not made by the scripts in this
# folder and are read from the published data S10 in ../figure_input_data/DAP_supp_data.rds
# (raw_S10_COX_HAZ): the time-dependent Cox models of each trait in all dogs (coef, exp_coef,
# Pr_z, p_adj_fdr), and the human cohort columns (human_*), compiled from Harrison et al.
#
# Produces: data S10 (ancestry columns)
# Reads:    caches/COX_ANCESTRY_ADJUSTED/cox_ancestry_models.tsv (both models, every trait;
#             written by run.COX_ANCESTRY_ADJUSTED.R); ../figure_input_data/DAP_supp_data.rds (data S10)
# Writes:   ../supp_tables_reproduced/data_S10_COX_ANCESTRY_COLUMNS.tsv (data S10 with the
#             ancestry columns recomputed); ../figures_stats/make.data_S10_COX_ANCESTRY_COLUMNS.stats.txt
#             (comparison with the published data S10)
# Run after: run.COX_ANCESTRY_ADJUSTED.R

suppressPackageStartupMessages(library(tidyverse))
source("util.cleaning.R")        # supp_data_rds, cox_ancestry_dir, stats_begin()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.data_S10_COX_ANCESTRY_COLUMNS")

# ---- Settings ----
sig_digits <- 4   # significant digits of the added values

# ---- Models of run.COX_ANCESTRY_ADJUSTED.R (its res_long table) ----
res_long <- read_tsv(file.path(cox_ancestry_dir, "cox_ancestry_models.tsv"), show_col_types = FALSE)

# ---- The ancestry-model columns ----
# Model "none": no ancestry covariates; model "both": adjusted for ancestry-predicted trait level and
# ancestry-predicted lifespan (see run.COX_ANCESTRY_ADJUSTED.R). Dogs and deaths are those of the
# refitted models.
new_cols <- res_long %>%
  select(phenotype, model, hr, conf_low, conf_high, p, n_dogs, deaths) %>%
  pivot_wider(names_from = model, values_from = c(hr, conf_low, conf_high, p)) %>%
  transmute(phenotype,
            n_dogs_ancestry_models               = n_dogs,
            n_deaths_ancestry_models             = deaths,
            HR_same_dogs_no_ancestry_adjustment  = hr_none,
            p_same_dogs_no_ancestry_adjustment   = p_none,
            HR_ancestry_adjusted                 = hr_both,
            HR_ancestry_adjusted_ci95_lower      = conf_low_both,
            HR_ancestry_adjusted_ci95_upper      = conf_high_both,
            p_ancestry_adjusted                  = p_both) %>%
  mutate(across(where(is.double), ~ signif(.x, sig_digits)))

# ---- Data S10: the published columns, with the ancestry columns replaced ----
supp <- readRDS(supp_data_rds)
s10  <- as_tibble(supp$raw_S10_COX_HAZ)
added <- setdiff(names(new_cols), "phenotype")
base  <- s10 %>% select(-any_of(added))
stopifnot(all(new_cols$phenotype %in% base$phenotype))   # every refitted trait has a row in data S10
out <- base %>% left_join(new_cols, by = "phenotype")
# column order as published (ancestry columns where they are in data S10)
if (setequal(names(s10), names(out))) out <- out[, names(s10)]
message(sprintf("Data S10: %d rows, %d matched to the ancestry models", nrow(out), sum(out$phenotype %in% new_cols$phenotype)))

write_supp_table(out, "data_S10_COX_ANCESTRY_COLUMNS")
compare_to_published(out, "raw_S10_COX_HAZ", "data S10", supp = supp)

stats_end()
