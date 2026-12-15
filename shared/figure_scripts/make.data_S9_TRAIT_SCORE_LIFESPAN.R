# make.data_S9_TRAIT_SCORE_LIFESPAN.R
# Tests, for each blood trait, whether its Breed Trait Scores (REML t values, data S8) relate to
# breed weight (breed standard weight) and breed lifespan (median age at death), across breeds.
# For each trait it fits (1) an ANOVA of the Breed Trait Score on both, (2) a linear model on
# standardized variables, for effect sizes comparable across traits, and (3) a precision-weighted
# random-effects meta-regression of the breed effects (REML.effect); BH-FDR is applied across
# traits within each term.
#
# Builds on: data S8 (Breed Trait Scores) and data S12 (breed standard weight and median age at
#   death), read from the published tables in ../figure_input_data/DAP_supp_data.rds. Every column
#   of data S9 is made here.
#
# Produces: data S9 (TRAIT_SCORE_LIFESPAN)
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S8, S12; data S9 for the comparison)
# Writes:   ../supp_tables_reproduced/data_S9_TRAIT_SCORE_LIFESPAN.tsv;
#           ../figures_stats/make.data_S9_TRAIT_SCORE_LIFESPAN.stats.txt (comparison with the
#             published data S9)
# Run after: nothing

library(tidyverse)
library(rstatix)        # anova_test(), get_anova_table()
library(metafor)        # rma(): precision-weighted meta-regression
source("util.cleaning.R")        # supp_data_rds, standardize_breed_names(), convert_yesno_to_logical()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.data_S9_TRAIT_SCORE_LIFESPAN")

# ---- Settings ----
meta_maxiter     <- 1000   # meta-regression (metafor::rma): maximum iterations of the REML fit
meta_stepadj     <- 0.5    # meta-regression: step length factor, smaller steps to help convergence

# ---- Load data ----
dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# ---- Breed-level covariates: breed weight and breed lifespan (data S12) ----
breeds <- raw_S12_BREED_PHENOS %>% select(breed, breed.weight.kg, lifespan = median_age_death) %>% distinct()
breeds <- standardize_breed_names(breeds, breed)
breeds <- convert_yesno_to_logical(breeds)

# ---- Breed Trait Scores (REML t values, data S8) joined to breed covariates ----
d_anova <- standardize_breed_names(raw_S8_LMER, breed) %>% select(phenotype, breed, REML.t.val)
d_anova <- breeds %>% inner_join(d_anova)
d_anova <- d_anova %>% drop_na()

formula <- as.formula("REML.t.val ~ breed.weight.kg + lifespan")   # breeds with all three values (drop_na above)
formula_str <- deparse(formula)   # stored in the model_used column

# ---- Per-trait ANOVA (rstatix::anova_test, type II sums of squares); BH-FDR across traits within each term ----
anova_result <- d_anova %>%
  group_by(phenotype) %>%
  anova_test(formula) %>%
  get_anova_table() %>% ungroup() %>% group_by(Effect) %>%
  mutate(p_adj_fdr = p.adjust(p, method = "BH")) %>% ungroup()

# ---- Per-trait linear model on standardized variables: coefficients and 95% CIs ----
lm_result <- d_anova %>%
  group_by(phenotype) %>%
  nest() %>%
  mutate(
    fit = map(data, ~ lm(
      scale(REML.t.val) ~ scale(breed.weight.kg) + scale(lifespan),
      data = .x
    )),
    coefs = map(fit, ~ {
      cf <- as.data.frame(summary(.x)$coefficients) %>%
        tibble::rownames_to_column("term")
      ci <- as.data.frame(confint(.x)) %>%
        tibble::rownames_to_column("term") %>%
        rename(conf.low = `2.5 %`, conf.high = `97.5 %`)
      left_join(cf, ci, by = "term")
    })
  ) %>%
  unnest(coefs) %>%
  filter(term != "(Intercept)") %>%
  mutate(
    # "scale(breed.weight.kg)" -> "breed.weight.kg" (the TRUE suffix would come from a logical covariate)
    term = term %>%
      stringr::str_remove("^scale\\(") %>%
      stringr::str_remove("\\)$") %>%
      stringr::str_remove("TRUE$")
  ) %>%
  transmute(
    phenotype,
    term,
    beta_std   = Estimate,
    std.error  = `Std. Error`,
    statistic  = `t value`,
    p.value    = `Pr(>|t|)`,
    conf.low,
    conf.high
  ) %>%
  ungroup()
lm_result <- lm_result %>% mutate(Effect = str_remove(term, "TRUE$"))   # matches the ANOVA Effect column
by_cols <- c("phenotype", "Effect")

# ---- Combine ANOVA and LM results; suffixes .anova and .lm mark the source of each column ----
merged_results <- full_join(
  anova_result %>%
    mutate(model_used = formula_str) %>%
    rename_with(~ paste0(.x, ".anova"), -all_of(c(by_cols, "model_used"))),
  lm_result %>%
    mutate(model_used = formula_str) %>%
    rename_with(~ paste0(.x, ".lm"), -all_of(c(by_cols, "model_used"))),
  by = c(by_cols, "model_used")
) %>%
  select(-`p<.05.anova`) %>%
  select(-matches("\\.x$|\\.y$")) %>%
  relocate(model_used, .before = 1) %>%
  arrange(across(all_of(c("phenotype", "Effect"))))

# ---- Precision-weighted meta-regression ----
# A t value combines the size of a breed's effect with the number of dogs carrying that breed's
# ancestry. Here the breed effect (REML.effect) is the outcome, weighted by its precision
# (SE = REML.SD; random-effects meta-regression, REML, Knapp-Hartung test):
#   REML.effect ~ scale(breed.weight.kg) + scale(lifespan)
# Same breeds and covariates as above; columns end in ".meta".
d_meta <- standardize_breed_names(raw_S8_LMER, breed) %>%
  select(phenotype, breed, REML.effect, REML.SD) %>%
  inner_join(breeds, by = "breed") %>%
  mutate(across(c(REML.effect, REML.SD, breed.weight.kg, lifespan), as.numeric)) %>%
  drop_na(REML.effect, REML.SD, breed.weight.kg, lifespan) %>%
  filter(REML.SD > 0)

fit_meta <- function(df) {
  df <- df %>% mutate(weight_z = as.numeric(scale(breed.weight.kg)), lifespan_z = as.numeric(scale(lifespan)))
  mr <- tryCatch(rma(yi = REML.effect, sei = REML.SD, mods = ~ weight_z + lifespan_z, data = df,
                     method = "REML", test = "knha", control = list(maxiter = meta_maxiter, stepadj = meta_stepadj)),
                 error = function(e) NULL)
  # A fit that fails to converge gives NA for both terms (counted in a message below)
  if (is.null(mr)) return(tibble(Effect = c("breed.weight.kg", "lifespan"), slope = NA_real_, std.error = NA_real_,
                                 conf.low = NA_real_, conf.high = NA_real_, p.value = NA_real_, n_breeds = nrow(df)))
  tibble(Effect    = c("breed.weight.kg", "lifespan"),
         slope     = mr$beta[2:3, 1],   # change in breed effect per SD of breed weight or lifespan
         std.error = mr$se[2:3],
         conf.low  = mr$ci.lb[2:3], conf.high = mr$ci.ub[2:3],
         p.value   = mr$pval[2:3],
         n_breeds  = nrow(df))
}

meta_result <- d_meta %>%
  group_by(phenotype) %>% nest() %>%
  mutate(res = map(data, fit_meta)) %>%
  select(-data) %>% unnest(res) %>% ungroup() %>%
  group_by(Effect) %>% mutate(p_adj_fdr = p.adjust(p.value, method = "BH")) %>% ungroup() %>%   # FDR within each term
  rename_with(~ paste0(.x, ".meta"), -all_of(by_cols))

merged_results <- merged_results %>%
  left_join(meta_result, by = by_cols) %>%
  mutate(model_used.meta = "REML.effect ~ breed.weight.kg + lifespan (weights 1/REML.SD^2)", .after = conf.high.lm)

# ---- Output ----
message("Meta-regression did not converge for ", sum(is.na(merged_results$p.value.meta)), " rows")
write_supp_table(merged_results, "data_S9_TRAIT_SCORE_LIFESPAN")
compare_to_published(merged_results, "raw_S9_TRAIT_SCORE_LIFESPAN", "data S9",
                     keys = c("phenotype", "Effect"), supp = dat)

stats_end()
