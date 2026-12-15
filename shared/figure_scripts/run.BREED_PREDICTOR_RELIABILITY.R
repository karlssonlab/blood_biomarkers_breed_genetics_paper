# run.BREED_PREDICTOR_RELIABILITY.R
# Measurement error in breed weight and breed lifespan, and its effect on the joint model
# Breed Trait Score ~ breed weight + breed lifespan (Supplementary Text).
#
# Produces: stats log only (main text; Supplementary Text, "Accuracy of breed weight and breed lifespan")
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S8, S9, S12)
# Writes:   ../figures_stats/run.BREED_PREDICTOR_RELIABILITY.stats.txt, .tests.tsv
# Run after: none (reads only the supplementary tables)
#
# 1. Reliability of each predictor, from an independent measure of the same quantity
#    (data S12), for the breeds in the model:
#      breed standard weight vs mean measured weight of single-breed Dog Aging Project dogs;
#      breed median lifespan (UK) vs each of the three US estimates.
# 2. The joint model refitted with the measurement error of each predictor taken into
#    account (errors-in-variables, method of moments: on standardized variables the
#    predictor correlation matrix has each predictor's reliability on its diagonal in
#    place of 1). Coefficients are per SD of the predictor as measured, so they compare
#    directly with the standardized effects in data S9. Fitted for every blood trait at
#    the lowest and highest lifespan reliability; 95% CIs for creatinine by bootstrap
#    over breeds.
# 3. For all blood traits, how the lifespan and weight effects change at both reliabilities.

suppressPackageStartupMessages(library(tidyverse))
source("util.cleaning.R")
stats_begin("run.BREED_PREDICTOR_RELIABILITY")

# ---- Settings ----
creat_ph <- "krt_cp_creatinine_value_ln_transformed"   # trait with bootstrap CIs (creatinine)
n_boot   <- 5000                                       # bootstrap resamples of breeds
ci_q     <- c(0.025, 0.975)                            # bootstrap quantiles of the 95% CI
fdr_cut  <- 0.05                                       # data S9 pFDR (Breed Trait Score model, p_adj_fdr.anova): significant effects
s9_name  <- "data S9"                                  # name of the joint-model table in the log
seed     <- 1                                          # seed for the bootstrap
set.seed(seed)

if (!exists("raw_S8_LMER")) {
  dat <- readRDS(supp_data_rds); invisible(list2env(dat, .GlobalEnv))
}
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# ---- Data (as in data S9) ----
us_cols <- c(Yordy_2020 = "Yordy_2020_US_breed_lifespan", Kraus_2013 = "Kraus_2013_US_breed_lifespan",
             Urfer_2019 = "Urfer_2019_US_breed_median_lifespan")
breeds <- raw_S12_BREED_PHENOS %>%
  select(breed, breed.weight.kg, lifespan = median_age_death, dap_weight = mean_weight_DAP, all_of(us_cols)) %>%
  mutate(across(-breed, as.numeric)) %>% distinct()
breeds <- standardize_breed_names(breeds, breed) %>% distinct(breed, .keep_all = TRUE)
d <- standardize_breed_names(raw_S8_LMER, breed) %>% select(phenotype, breed, REML.t.val) %>%
  inner_join(breeds %>% select(breed, breed.weight.kg, lifespan), by = "breed") %>% drop_na()
model_breeds <- breeds %>% filter(breed %in% d$breed[d$phenotype == creat_ph])
cat("Breeds in the joint model (creatinine):", nrow(model_breeds), "\n")

# ---- 1. Reliability ----
rel_row <- function(x, y, label) {
  ok <- !is.na(model_breeds[[x]]) & !is.na(model_breeds[[y]])
  ct <- stats_quiet(cor.test(model_breeds[[x]][ok], model_breeds[[y]][ok]))
  tibble(comparison = label, n_breeds = sum(ok), r = ct$estimate, ci_low = ct$conf.int[1], ci_high = ct$conf.int[2])
}
# the US columns carry the names of us_cols after select() above
rel <- bind_rows(
  rel_row("breed.weight.kg", "dap_weight", "breed standard weight vs mean measured weight (Dog Aging Project)"),
  map_dfr(names(us_cols), ~ rel_row("lifespan", .x, paste0("breed median lifespan (UK) vs ", .x, " (US)"))))
cat("\n1. Main text and Supplementary Text: agreement between independent measures (Pearson r, breeds in the joint model)\n")
print(rel %>% mutate(across(where(is.double), ~ round(.x, 3))), width = Inf)
rel_w      <- rel$r[1]
rel_l_low  <- min(rel$r[-1]); rel_l_high <- max(rel$r[-1])
cat(sprintf("Reliabilities used: breed weight %.2f; breed lifespan %.2f to %.2f\n", rel_w, rel_l_low, rel_l_high))
cat(sprintf("Correlation of breed weight and breed lifespan: r = %.2f\n",
            cor(model_breeds$breed.weight.kg, model_breeds$lifespan, use = "complete.obs")))

# ---- 2. Joint model with measurement error taken into account ----
# Standardized effects (weight, lifespan) given the two reliabilities; rel = c(1, 1) is ordinary least squares
eiv <- function(x, rel = c(1, 1)) {
  z <- scale(as.matrix(x[, c("REML.t.val", "breed.weight.kg", "lifespan")]))
  R <- cor(z[, 2:3]); diag(R) <- rel
  setNames(as.numeric(solve(R, cor(z[, 2:3], z[, 1]))), c("weight", "lifespan"))
}
fit_all <- d %>% group_by(phenotype) %>% group_modify(~ {
  o <- eiv(.x); lo <- eiv(.x, c(rel_w, rel_l_low)); hi <- eiv(.x, c(rel_w, rel_l_high))
  tibble(n_breeds = nrow(.x), weight_ols = o[1], lifespan_ols = o[2],
         weight_lowrel = lo[1], lifespan_lowrel = lo[2], weight_highrel = hi[1], lifespan_highrel = hi[2])
}) %>% ungroup()

# Check: the ordinary least-squares fit reproduces data S9
s9 <- raw_S9_TRAIT_SCORE_LIFESPAN %>% filter(model_used == "REML.t.val ~ breed.weight.kg + lifespan") %>%
  select(phenotype, Effect, beta_std.lm, p_adj_fdr.anova) %>%
  pivot_wider(names_from = Effect, values_from = c(beta_std.lm, p_adj_fdr.anova))
chk <- fit_all %>% inner_join(s9, by = "phenotype")
cat(sprintf("\nCheck: largest difference between the effects refitted here and %s = %.4f (weight), %.4f (lifespan)\n",
            s9_name,
            max(abs(chk$weight_ols - chk$beta_std.lm_breed.weight.kg), na.rm = TRUE),
            max(abs(chk$lifespan_ols - chk$beta_std.lm_lifespan), na.rm = TRUE)))

# Creatinine, with 95% CIs from n_boot bootstrap resamples of breeds. weight_larger: share of
# resamples in which |weight effect| > |lifespan effect|.
model_names <- c(paste0("as fitted (", s9_name, ")"), "lifespan reliability low", "lifespan reliability high")
dc <- d %>% filter(phenotype == creat_ph)
boot <- map_dfr(seq_len(n_boot), function(i) {
  b <- dc[sample(nrow(dc), replace = TRUE), ]
  tibble(model = model_names,
         weight   = c(eiv(b)[1], eiv(b, c(rel_w, rel_l_low))[1], eiv(b, c(rel_w, rel_l_high))[1]),
         lifespan = c(eiv(b)[2], eiv(b, c(rel_w, rel_l_low))[2], eiv(b, c(rel_w, rel_l_high))[2]))
})
est <- tibble(model = model_names,
              weight   = c(eiv(dc)[1], eiv(dc, c(rel_w, rel_l_low))[1], eiv(dc, c(rel_w, rel_l_high))[1]),
              lifespan = c(eiv(dc)[2], eiv(dc, c(rel_w, rel_l_low))[2], eiv(dc, c(rel_w, rel_l_high))[2]))
ci <- boot %>% group_by(model) %>%
  summarize(weight_lo = quantile(weight, ci_q[1]), weight_hi = quantile(weight, ci_q[2]),
            lifespan_lo = quantile(lifespan, ci_q[1]), lifespan_hi = quantile(lifespan, ci_q[2]),
            weight_larger = mean(abs(weight) > abs(lifespan)), .groups = "drop")
cat("\n2. Supplementary Text: creatinine, standardized effects on Breed Trait Score (95% bootstrap CI over breeds)\n")
print(est %>% inner_join(ci, by = "model") %>%
        transmute(model, weight = sprintf("%.2f (%.2f to %.2f)", weight, weight_lo, weight_hi),
                  lifespan = sprintf("%.2f (%.2f to %.2f)", lifespan, lifespan_lo, lifespan_hi),
                  share_of_bootstraps_weight_larger = round(weight_larger, 3)), width = Inf)

# ---- 3. All blood traits: how the lifespan and weight effects change ----
# Among traits with a significant effect in data S9 (Breed Trait Score model pFDR <= fdr_cut)
# and among all traits: how many effects grow in size without changing sign at both
# reliabilities, and the median ratio of the corrected to the fitted effect.
sig_l <- chk %>% filter(p_adj_fdr.anova_lifespan <= fdr_cut)
sig_w <- chk %>% filter(p_adj_fdr.anova_breed.weight.kg <= fdr_cut)
summ <- function(x, ols, low, high) {
  sprintf(paste("%d of %d larger in size and in the same direction at both reliabilities;",
                "median ratio to the fitted effect %.2f (high reliability) to %.2f (low)"),
          sum(abs(x[[low]]) > abs(x[[ols]]) & abs(x[[high]]) > abs(x[[ols]]) &
                sign(x[[low]]) == sign(x[[ols]]) & sign(x[[high]]) == sign(x[[ols]])),
          nrow(x), median(x[[high]] / x[[ols]]), median(x[[low]] / x[[ols]]))
}
sig_txt <- sprintf("traits with pFDR <= %s (%s)", fdr_cut, s9_name)
cat("\n3. Main text and Supplementary Text: all blood traits\n")
cat(paste0("   breed lifespan effects, ", sig_txt, ": "), summ(sig_l, "lifespan_ols", "lifespan_lowrel", "lifespan_highrel"), "\n")
cat("   breed lifespan effects, all traits:                         ", summ(chk, "lifespan_ols", "lifespan_lowrel", "lifespan_highrel"), "\n")
cat(paste0("   breed weight effects, ", sig_txt, ":   "), summ(sig_w, "weight_ols", "weight_lowrel", "weight_highrel"), "\n")
cat("   significant breed weight effects that change direction at either reliability: ",
    sum(sign(sig_w$weight_lowrel) != sign(sig_w$weight_ols) | sign(sig_w$weight_highrel) != sign(sig_w$weight_ols)), "\n")

stats_end()
