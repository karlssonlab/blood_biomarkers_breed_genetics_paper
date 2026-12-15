# make.data_S11_COMBINED.R
# Combines, for each blood trait, the breed-level evidence (standardized effect of breed lifespan or
# breed weight on the Breed Trait Score, linear model of data S9) with the individual-dog evidence
# (mortality hazard ratio, time-dependent Cox model of data S10). Each is turned into a signed z
# score; the table gives a support score, a combined z (Stouffer), its p value and BH-FDR within
# each Effect. Also logs the Spearman correlation of the two z scores within each Effect after
# removing differences between trait categories.
#
# Builds on: data S9 (made by make.data_S9_TRAIT_SCORE_LIFESPAN.R) and data S10 (mortality hazard
#   ratios; see make.data_S10_COX_ANCESTRY_COLUMNS.R), both read from the published tables in
#   ../figure_input_data/DAP_supp_data.rds, not from those scripts' outputs. Every column of data
#   S11 is made here.
#
# Produces: data S11
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S9, S10; data S11 for the comparison)
# Writes:   ../supp_tables_reproduced/data_S11_COMBINED.tsv;
#           ../figures_stats/make.data_S11_COMBINED.stats.txt, .tests.tsv
# Run after: nothing (data S9 and S10 are read from DAP_supp_data.rds)

library(tidyverse)
source("util.cleaning.R")        # supp_data_rds, stats_begin(), stat_message()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.data_S11_COMBINED")

# ---- Settings ----
model_to_use   <- "REML.t.val ~ breed.weight.kg + lifespan"   # data S9 model used for the breed-level effects
fdr_cut        <- 0.05                                         # combined-score FDR cutoff reported in the log
nominal_p      <- 0.05                                         # nominal significance of each component (main text)

# ---- Load data ----
dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment

# ---- Combined evidence table ----
# One row per trait and Effect (breed.weight.kg, lifespan) of the data S9 linear model
d <- raw_S9_TRAIT_SCORE_LIFESPAN %>% filter(model_used == model_to_use) %>%
  select(phenotype, model_used, Effect, beta_std.lm, p.value.lm) %>% drop_na()

# Add the data S10 mortality hazard ratios and p values (NA for traits not in the Cox analysis)
d <- d %>% left_join(raw_S10_COX_HAZ %>% select(phenotype, exp_coef.cox = exp_coef, p.cox = Pr_z))

# Signed z scores from two-sided p values and effect directions. z_lm > 0: higher Breed Trait Score
# in breeds with longer lifespan (or higher weight); z_cox > 0: higher trait level, higher mortality.
# For the lifespan Effect, -z_lm and z_cox agree in sign when the breed-level and the individual-dog
# evidence point the same way (e.g. high trait level with shorter breed lifespan and higher mortality);
# support_score is then positive. z_comb is the Stouffer combination of -z_lm and z_cox.
d <- d %>% group_by(Effect) %>% mutate(logHR = log(exp_coef.cox),
    z_lm  = sign(beta_std.lm) * qnorm(p.value.lm / 2, lower.tail = FALSE),
    z_cox = sign(logHR)       * qnorm(p.cox       / 2, lower.tail = FALSE),
    support_score = -z_lm * z_cox,
    z_comb = (-z_lm + z_cox) / sqrt(2),
    p_comb = 2 * pnorm(-abs(z_comb)),
    p_comb_fdr = p.adjust(p_comb, "BH"),
    # share of the combined score contributed by the breed-level effect: (-z_lm) / (-z_lm + z_cox).
    # Between 0 and 1 when the two components agree in direction (1 = all from the breed-level effect,
    # 0 = all from the mortality association); outside that range when they disagree.
    breed_share = -z_lm / (-z_lm + z_cox)
  )

d <- d %>% mutate(in_cox_analysis = if_else(is.na(exp_coef.cox), FALSE, TRUE))

# ---- Correlation of the two z scores within each Effect ----
# Spearman correlation after removing differences between trait categories (residuals of
# z ~ paper_phenotype_category, fitted within each Effect); the tests are in the .tests.tsv log
df <- d %>% left_join(raw_S2_ALL_PHENOS %>% select(phenotype, paper_phenotype_category))

# The residuals are put back into each Effect group, so every trait needs both z scores and a
# trait category (lm() drops incomplete rows, and the residuals would no longer line up)
incomplete <- df %>% filter(is.na(z_cox) | is.na(z_lm) | is.na(paper_phenotype_category))
if (nrow(incomplete))
  stop("Correlation of z_cox and z_lm needs a data S10 hazard ratio, a data S9 effect and a data S2 ",
       "category for every trait; missing for ", n_distinct(incomplete$phenotype), " trait(s): ",
       paste(head(unique(incomplete$phenotype), 10), collapse = ", "),
       if (n_distinct(incomplete$phenotype) > 10) ", ..." else "")

df <- df %>% mutate(r_cox = resid(lm(z_cox ~ paper_phenotype_category)),
                    r_lm  = resid(lm(z_lm  ~ paper_phenotype_category)))
cor_by_effect <- df %>%
  filter(!is.na(r_cox), !is.na(r_lm)) %>%
  group_by(Effect) %>%
  group_modify(~{
    ct <- cor.test(.x$r_cox, .x$r_lm, method = "spearman")
    tibble(n = nrow(.x), r = unname(ct$estimate), p = ct$p.value)
  }) %>%
  ungroup()
stat_note("Main text (lifespan: rho, p) and Supplementary Methods: Spearman correlation of category-residualized z_cox and z_lm, per Effect", as.data.frame(cor_by_effect))

# ---- Output table, sorted by the strength of the breed-level effect (|z_lm|) ----
d <- d %>% select(phenotype, model_used, Effect, in_cox_analysis, z_lm, z_cox, support_score, z_comb, p_comb,
                  p_comb_fdr, breed_share)
d <- d %>% arrange(-abs(z_lm))
d <- d %>% ungroup()

cat("Data S11: ", nrow(d), " rows; pFDR (combined) <= ", fdr_cut, " for lifespan: ",
    sum(d$Effect == "lifespan" & d$p_comb_fdr <= fdr_cut, na.rm = TRUE), " traits\n", sep = "")
# Traits with combined pFDR <= fdr_cut (breed lifespan): share from each component, and whether
# the larger component alone (z / sqrt(2)) would have reached the smallest significant combined score
sig <- d %>% filter(Effect == "lifespan", p_comb_fdr <= fdr_cut)
z_cut <- min(abs(sig$z_comb))
cat("Combined score pFDR <=", fdr_cut, "(breed lifespan), smallest |z_comb| =", round(z_cut, 2), "\n")
print(sig %>% transmute(phenotype, z_lm = round(z_lm, 2), z_cox = round(z_cox, 2), z_comb = round(z_comb, 2),
                        breed_share = round(breed_share, 2),
                        breed_alone = round(abs(z_lm) / sqrt(2), 2), mortality_alone = round(abs(z_cox) / sqrt(2), 2),
                        either_alone_enough = pmax(abs(z_lm), abs(z_cox)) / sqrt(2) >= z_cut) %>%
        arrange(breed_share), n = Inf, width = 200)
# Main text, "Candidate biomarkers of aging": direction of the mortality association of each candidate
# (sign of z_cox), and how many are nominally significant (two-sided p < nominal_p) in both analyses
stat_message(sprintf(paste0("Main text (candidate biomarkers): %d traits with combined pFDR <= %g (breed lifespan); ",
                            "%d associated with higher mortality (z_cox > 0), %d with lower; ",
                            "%d nominally significant (p < %g) in both the breed-level and the mortality analysis"),
                     nrow(sig), fdr_cut, sum(sig$z_cox > 0), sum(sig$z_cox < 0),
                     sum(2 * pnorm(-abs(sig$z_lm)) < nominal_p & 2 * pnorm(-abs(sig$z_cox)) < nominal_p), nominal_p))

# ---- Output ----
write_supp_table(d, "data_S11_COMBINED")
compare_to_published(d, "raw_S11_COMBINED", "data S11", keys = c("phenotype", "Effect"), supp = dat)

stats_end()
