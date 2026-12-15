# make.table_S7_ALB.R
# Build table S7: correlations, across dogs, among the blood traits with a genome-wide significant
# association at the ALB locus (albumin, globulins, their ratio and six albumin-bound metabolites).
#
# Builds on: the per-dog blood traits of ../figure_input_data/DAP_gwas_input_data.rds (Harvard
#   Dataverse) and the trait labels of data S2. Every value of table S7 is made here.
#
# Produces: table S7
# Reads:    ../figure_input_data/DAP_gwas_input_data.rds (per-dog blood traits, as used in the GWAS);
#           ../figure_input_data/DAP_supp_data.rds (data S2, for trait labels; table S7 for the comparison)
# Writes:   ../supp_tables_reproduced/table_S7_ALB.tsv (first column: row labels);
#           ../figures_stats/make.table_S7_ALB.stats.txt
# Run after: nothing
# Run before: plot_fig_S7_ALBUMIN.R reads the published table S7, not this script's output

suppressPackageStartupMessages(library(tidyverse))
source("util.cleaning.R")        # supp_data_rds, gwas_input_rds, stats_begin()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.table_S7_ALB")

# ---- Settings ----
digits          <- 3         # decimals in the table
# Traits in table (and figure) order, as data S2 phenotype ids
traits <- c("krt_cp_albumin_value_ln_transformed", "krt_cp_globulins_value_ln_transformed",
            "krt_cp_alb_glob_ratio_value_ln_transformed",
            "Tryptophan", "L-Kynurenine", "Indole-3-Lactate", "Indole-3-Acetic-Acid",
            "Indole-3-Propionate", "Margaric-Acid")

# ---- Per-dog values ----
# The transformed values used as GWAS input: clinical analytes from the chemistry panel and
# plasma metabolites, joined by dog. Each pair of traits uses every dog with both.
dat <- readRDS(supp_data_rds)
gin <- readRDS(gwas_input_rds)
vals <- full_join(gin$gwas_blood_chem  %>% mutate(dog_id = as.character(dog_id)),
                  gin$gwas_metabolites %>% mutate(dog_id = as.character(dog_id)), by = "dog_id")
missing_traits <- setdiff(traits, names(vals))
if (length(missing_traits)) stop("Not in the GWAS input data: ", paste(missing_traits, collapse = ", "))
vals <- vals %>% select(all_of(traits)) %>% mutate(across(everything(), as.numeric))

# ---- Pearson correlations, pairwise complete ----
cm <- cor(vals, use = "pairwise.complete.obs", method = "pearson")
n_pair <- crossprod(!is.na(as.matrix(vals)))   # dogs with both traits, for each pair
off <- row(n_pair) != col(n_pair)
stat_message(sprintf("Table S7: Pearson correlations of %d blood traits; %d to %d dogs per pair",
                     length(traits), min(n_pair[off]), max(n_pair[off])))

# Row and column labels: data S2 plot labels (plot_fig_S7_ALBUMIN.R matches them to data S2)
labels <- dat$raw_S2_ALL_PHENOS$plot_label[match(traits, dat$raw_S2_ALL_PHENOS$phenotype)]
stopifnot(!anyNA(labels))
dimnames(cm) <- list(labels, labels)
S7 <- as_tibble(round(cm, digits), rownames = "trait")   # row labels (blank header in the published table)
stat_note("Table S7: correlations", as.data.frame(S7))
stat_note("Table S7: dogs per pair", as.data.frame(`dimnames<-`(n_pair, list(labels, labels))))

# ---- Output ----
write_supp_table(S7, "table_S7_ALB")
# columns by position: the published column names are the trait labels in a slightly different form
compare_to_published(S7, "raw_S7_ALB", "table S7", by_position = TRUE, supp = dat)

stats_end()
