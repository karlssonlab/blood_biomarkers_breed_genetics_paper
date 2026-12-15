# make.data_S5_EFFECT_SIZES.R
# Adds two bias-adjusted effect sizes to data S5 (ANOVA of blood traits on breed, age, weight
# and sex status in single-breed dogs), beside the generalized eta squared (ges) already there.
#
# ADDS COLUMNS TO AN EXISTING TABLE: this script makes only the columns epsilon_sq and omega_sq of
# data S5. The other columns of data S5 (the ANOVA results: DFn, DFd, F, p, ges, num_dogs, ...)
# were not made by the scripts in this folder; they are read from the published data S5 in
# ../figure_input_data/DAP_supp_data.rds (raw_S5_ANOVA).
#
# Produces: data S5, columns epsilon_sq and omega_sq
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S5)
# Writes:   ../supp_tables_reproduced/data_S5_EFFECT_SIZES.tsv (data S5 with the two columns
#             recomputed); ../figures_stats/make.data_S5_EFFECT_SIZES.stats.txt (summary and the
#             comparison with the published data S5)
# Run after: nothing
# Run before: plot_fig_3_ANOVA_BREED.R reads epsilon_sq from the published data S5, not from this
#             script's output
#
# Effect sizes, from F and its degrees of freedom:
#   epsilon_sq = (F - 1) DFn / (F DFn + DFd)          partial epsilon squared
#   omega_sq   = (F - 1) DFn / ((F - 1) DFn + N)      partial omega squared, N = num_dogs
# Eta squared is inflated when a term has many levels and few dogs per level (its expected
# value with no effect is about DFn / (DFn + DFd): ~0.18 for breed, ~0.003 for age or weight).
# Epsilon and omega squared remove that expectation, so they can be slightly negative when the
# true effect is near zero; they are reported as computed (Fig. 3 shows negative values as 0).
# Values are rounded to sig_digits (3) significant figures, like ges.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})
source("util.cleaning.R")        # supp_data_rds, stats_begin(), stat_message()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.data_S5_EFFECT_SIZES")

# ---- Settings ----
new_cols      <- c("epsilon_sq", "omega_sq")   # columns added
sig_digits    <- 3      # significant figures of the added columns
ges_tolerance <- 0.002  # largest allowed difference between ges and eta squared recomputed from F

# ---- Data S5 without the two columns made here ----
supp <- readRDS(supp_data_rds)
s5 <- as_tibble(supp$raw_S5_ANOVA) %>% select(-any_of(new_cols))
need <- c("phenotype", "Effect", "DFn", "DFd", "F", "ges", "num_dogs")
if (!all(need %in% names(s5)))
  stop("Columns missing from data S5: ", paste(setdiff(need, names(s5)), collapse = ", "))
message(nrow(s5), " rows, ", ncol(s5), " columns in data S5")

num <- s5 %>% transmute(across(c(DFn, DFd, F, ges, num_dogs), as.numeric))
if (anyNA(num)) stop("Non-numeric values in DFn, DFd, F, ges or num_dogs.")

# ---- Check: eta squared from F must reproduce ges ----
# Confirms that the formulas above match how the table was made.
eta_from_F <- with(num, F * DFn / (F * DFn + DFd))
max_diff   <- max(abs(eta_from_F - num$ges))
if (max_diff > ges_tolerance)
  stop("ges differs from eta squared recomputed from F by up to ", signif(max_diff, 3),
       "; the formulas here may not match how the table was made.")
message("Check passed: ges matches eta squared recomputed from F (largest difference ", signif(max_diff, 2), ")")

# ---- Bias-adjusted effect sizes ----
added <- tibble(
  epsilon_sq = with(num, signif((F - 1) * DFn / (F * DFn + DFd), sig_digits)),
  omega_sq   = with(num, signif((F - 1) * DFn / ((F - 1) * DFn + num_dogs), sig_digits))
)

# Summary: mean (SD) per model term across traits, models with breed
cat("\nMean (SD) across traits, model with breed:\n")
print(bind_cols(s5 %>% select(Effect, model), ges = num$ges, added) %>%
        filter(grepl("^breed", model)) %>%
        group_by(Effect) %>%
        summarize(n_traits            = n(),
                  epsilon_sq_negative = sum(epsilon_sq < 0),
                  ges        = sprintf("%.3f (%.3f)", mean(ges), sd(ges)),
                  epsilon_sq = sprintf("%.3f (%.3f)", mean(epsilon_sq), sd(epsilon_sq)),
                  omega_sq   = sprintf("%.3f (%.3f)", mean(omega_sq), sd(omega_sq)),
                  .groups = "drop") %>%
        as.data.frame(), right = FALSE)

# ---- Output: data S5 with the two columns, in the published column order ----
out <- bind_cols(s5, added)
pub_order <- names(supp$raw_S5_ANOVA)
if (setequal(pub_order, names(out))) out <- out[, pub_order]
write_supp_table(out, "data_S5_EFFECT_SIZES")
compare_to_published(out, "raw_S5_ANOVA", "data S5", supp = supp)

stats_end()
