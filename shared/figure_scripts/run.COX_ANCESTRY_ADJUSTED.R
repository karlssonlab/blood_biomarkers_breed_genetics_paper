# run.COX_ANCESTRY_ADJUSTED.R
# Do mortality hazard ratios change when the models are adjusted for breed ancestry? The
# time-dependent Cox model of every trait in data S10 is refitted with and without ancestry.
#
# Produces: caches for table S5, data S10 (ancestry columns), fig. S10 (panels B and C) and
#           table S2; stats log for the main and Supplementary Text
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S8, S10, S11, S12, S14, S15);
#           ../figure_input_data/longitudinal_ldat.rds via load_ldat_rds()
#           (longitudinalData2.addingCBC_chem_data5: clinical analytes; longitudinalData2: plasma metabolites)
# Writes:   caches/COX_ANCESTRY_ADJUSTED/cox_ancestry_models.tsv (both models, every trait;
#             read by make.table_S5_COX_HAZ_W_BREED_ANC.R and make.data_S10_COX_ANCESTRY_COLUMNS.R),
#           cox_ancestry_all_traits.tsv (one row per trait; fig. S10B and run.STATS_REPORTED_IN_TEXT.R),
#           cox_noweight.tsv (models without the dog's own weight; fig. S10C and run.STATS_REPORTED_IN_TEXT.R),
#           cox_weight_ancestry.tsv (body weight and ancestry-predicted lifespan; make.table_S2_SAMPLE_SIZES.R);
#           ../figures_stats/run.COX_ANCESTRY_ADJUSTED.stats.txt, .tests.tsv
# Run after: none in this folder (data S10 and S11 are read from DAP_supp_data.rds)
# Run before: plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R, run.STATS_REPORTED_IN_TEXT.R,
#           make.table_S5_COX_HAZ_W_BREED_ANC.R, make.data_S10_COX_ANCESTRY_COLUMNS.R,
#           make.table_S2_SAMPLE_SIZES.R
#
# Ancestry: every dog, single-breed or mixed-breed, by its genetic ancestry estimates (data S15),
# as in the Breed Trait Score models (data S8).
# Models none and both use the same dogs for a trait (dogs with ancestry from at least one breed
# with a known lifespan); nowt uses all dogs in the mortality analysis, as in data S10:
#   none : base model of data S10, no ancestry adjustment
#            clinical analytes: scaled trait (time-varying) + scaled age at enrollment + sex
#              + weight class at enrollment
#            plasma metabolites: scaled trait (time-varying) + age at enrollment (years) + sex
#              + best weight (kg)
#   both : base model + two ancestry covariates:
#            ancestry-predicted trait level = sum over breeds of ancestry x breed effect on the
#              trait (REML.effect, data S8; 0 for dogs with no ancestry from breeds in data S8)
#            ancestry-predicted lifespan = ancestry-weighted mean of breed median lifespan
#              (data S12), over the part of each dog's ancestry from breeds with a known lifespan
#            (trait and both ancestry covariates scaled to mean 0, SD 1 within each trait's dogs)
#   nowt : base model without the dog's own weight, all dogs (fig. S10C; section 1b)
# The question is whether the estimates change, so p values are reported without FDR correction.
# Across all traits:
#   1. correlation of the hazard ratios and z scores without vs with adjustment
#   2. the combined test of data S11 recomputed with the ancestry-adjusted Cox z score
#   3. the correlation of mortality z with breed lifespan z (as Fig. 5F) with the adjusted z
# Also: body weight and mortality in individual dogs with breed ancestry held fixed.
suppressPackageStartupMessages({library(tidyverse); library(survival)})
source("util.cleaning.R")
stats_begin("run.COX_ANCESTRY_ADJUSTED")

# ---- Settings ----
fdr_cut      <- 0.05                     # pFDR below this (data S10) or at most this (data S11): significant
p_cut        <- 0.05                     # p below this: nominally significant in the refitted models (no FDR correction)
lifespan_col <- "median_age_death"       # breed median lifespan column of data S12
lb_per_kg    <- 2.20462                  # bestWt in the longitudinal data is in pounds
# names of other tables and figures in the stats log
refs <- c(s10 = "data S10", s11 = "data S11", fig5f = "Fig. 5F", fig_s10c = "fig. S10C")
models <- c(none       = "no ancestry adjustment",
            both       = "predicted trait level + lifespan")

# ---- Print helpers ----
out_cat   <- function(...) cat(paste0(...))
out_print <- function(x)   print(x, n = Inf, width = 250)

# ---- Load data ----
if (!exists("raw_S10_COX_HAZ")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))
}
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# one ldat table from longitudinal_ldat.rds, as a tibble
load_ldat <- function(path) {
  e <- new.env(); assign("ldat", load_ldat_rds(path), envir = e)
  if ("bestWt" %in% names(e$ldat)) e$ldat$bestWt <- as.numeric(e$ldat$bestWt) / lb_per_kg   # pounds to kg
  as_tibble(e$ldat)
}
if (!exists("ldat_clinical"))   ldat_clinical   <- load_ldat("longitudinalData2.addingCBC_chem_data5")
if (!exists("ldat_metabolite")) ldat_metabolite <- load_ldat("longitudinalData2")

name_key <- function(x) str_remove_all(tolower(x), "[^a-z0-9]")   # matches names that differ only in case and punctuation
dog_chr  <- function(x) as.character(as.integer(as.numeric(x)))
z        <- function(x) { s <- sd(x); if (is.na(s) || s == 0) rep(0, length(x)) else as.numeric(scale(x)) }   # 0 if constant

# per-dog breed ancestry (data S15), as fractions
anc <- dog_ancestry() %>% select(dog_id, breed, pct)   # every dog by its ancestry estimates, as in the Breed Trait Score models (data S8)

# Breed Trait Scores (data S8)
s8 <- raw_S8_LMER %>%
  standardize_breed_names(breed) %>%
  filter(!str_detect(breed, "village"), !is.na(REML.t.val))

# ancestry-predicted lifespan: ancestry-weighted mean breed lifespan, over breeds with a known lifespan
lifespan <- raw_S12_BREED_PHENOS %>%
  standardize_breed_names(breed) %>%
  transmute(breed, lifespan = as.numeric(.data[[lifespan_col]])) %>%
  filter(!is.na(lifespan)) %>% distinct(breed, .keep_all = TRUE)
pred_life <- anc %>%
  inner_join(lifespan, by = "breed") %>%
  group_by(dog_id) %>%
  summarize(pred_life = sum(pct * lifespan) / sum(pct),
            life_coverage = sum(pct), .groups = "drop")   # fraction of ancestry from breeds with a known lifespan
stat_message(sprintf("Materials and Methods: share of each dog's ancestry from breeds with a known lifespan, median %.0f%% (%d dogs with any such ancestry)",
                     100 * median(pred_life$life_coverage), nrow(pred_life)))

# traits tested in data S10 (all are refitted); s10_sig: associated with mortality risk
# (data S10 pFDR < fdr_cut). trait = the trait's column in the longitudinal data.
traits <- raw_S10_COX_HAZ %>%
  mutate(p_adj_fdr = as.numeric(p_adj_fdr)) %>%
  transmute(trait = abbreviated_phenotype, phenotype, s10_hr = as.numeric(exp_coef), s10_fdr = p_adj_fdr,
            s10_sig = s10_fdr < fdr_cut, clinical = str_detect(trait, "^krt_"))
out_cat("Traits tested in ", refs[["s10"]], ": ", nrow(traits), "; with ", refs[["s10"]], " pFDR < ", fdr_cut, ": ",
        sum(traits$s10_sig), " (", sum(traits$s10_sig & traits$clinical), " clinical analytes, ",
        sum(traits$s10_sig & !traits$clinical), " plasma metabolites)\n")

# ---- Fit one trait: base and ancestry-adjusted models (same dogs) and no-weight model (all dogs) ----
fit_trait <- function(trait, phenotype, clinical) {
  ldat <- if (clinical) ldat_clinical else ldat_metabolite
  col  <- names(ldat)[match(name_key(trait), name_key(names(ldat)))]
  if (is.na(col)) { warning("no column for ", trait); return(NULL) }

  covars <- if (clinical) c("recruitmentAge", "sex", "Weight_Class_10KGBin_at_HLES") else c("recruitmentAge", "sex", "bestWt")
  d <- ldat %>%
    select(dog_id, tstart, tstop, death, all_of(covars), value = all_of(col)) %>%
    mutate(value = as.numeric(value), dog_id = dog_chr(dog_id)) %>%
    drop_na(value, all_of(covars)) %>%
    group_by(dog_id) %>%
    mutate(event = as.integer(death == "Dead" & tstop == max(tstop))) %>%   # event on last interval only
    ungroup()

  # ancestry covariates
  bt   <- s8 %>% filter(phenotype == !!phenotype)
  ptr  <- anc %>% inner_join(bt %>% select(breed, effect = REML.effect), by = "breed") %>%
    group_by(dog_id) %>% summarize(pred_trait = sum(pct * effect), .groups = "drop")

  # covariates on the scale used in the models
  prep <- function(x) {
    if (clinical) x %>% mutate(age = z(recruitmentAge), Weight_Class_10KGBin_at_HLES = factor(Weight_Class_10KGBin_at_HLES))
    else x %>% mutate(age = recruitmentAge, bestWt = as.numeric(bestWt))
  }
  # all dogs in the mortality analysis, as in data S10: used for the no-weight model (fig. S10C),
  # which has no ancestry terms and so should not depend on which dogs have ancestry covariates
  d_all <- d %>% mutate(value_z = z(value)) %>% prep()
  # dogs with ancestry covariates: the unadjusted and ancestry-adjusted models, on the same dogs
  d <- d %>%
    left_join(ptr, by = "dog_id") %>% left_join(pred_life, by = "dog_id") %>%
    replace_na(list(pred_trait = 0)) %>%
    filter(!is.na(pred_life)) %>%                     # same dogs in both models
    mutate(value_z = z(value), pred_trait_z = z(pred_trait), pred_life_z = z(pred_life)) %>%
    prep()

  f0 <- if (clinical) Surv(tstart, tstop, event) ~ value_z + age + sex + Weight_Class_10KGBin_at_HLES else
    Surv(tstart, tstop, event) ~ value_z + age + sex + bestWt
  forms <- list(none       = f0,
                both       = update(f0, . ~ . + pred_trait_z + pred_life_z),
                nowt       = update(f0, if (clinical) . ~ . - Weight_Class_10KGBin_at_HLES else . ~ . - bestWt))   # sensitivity only (section 1b)
  dat_for <- list(none = d, both = d, nowt = d_all)

  # a failed fit gives NA rows; the reason is reported, not hidden
  fits <- imap(forms, ~ tryCatch(stats_quiet(coxph(.x, data = dat_for[[.y]])), error = function(e) {
    dd <- dat_for[[.y]]
    message("coxph failed for ", trait, " (model ", .y, "; ", nrow(dd), " rows, ", n_distinct(dd$dog_id), " dogs, ",
            sum(dd$event), " deaths): ", conditionMessage(e))
    NULL
  }))
  imap_dfr(fits, function(fit, m) {
    dd  <- dat_for[[m]]
    cnt <- tibble(n_dogs = n_distinct(dd$dog_id),
                  deaths = dd %>% group_by(dog_id) %>% summarize(e = max(event)) %>% pull(e) %>% sum())
    if (is.null(fit)) return(bind_cols(tibble(model = m, hr = NA_real_, conf_low = NA_real_, conf_high = NA_real_,
                                              log_hr = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_,
                                              ancestry_terms = NA_character_), cnt))
    tt <- broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE)
    tr <- tt %>% filter(term == "value_z")
    an <- tt %>% filter(term %in% c("pred_trait_z", "pred_life_z"))
    bind_cols(tibble(model = m, hr = tr$estimate, conf_low = tr$conf.low, conf_high = tr$conf.high,
                     log_hr = log(tr$estimate), se = tr$std.error, z = tr$statistic, p = tr$p.value,
                     ancestry_terms = if (nrow(an) == 0) NA_character_ else
                       paste0(an$term, ": HR ", round(an$estimate, 2), ", p = ", signif(an$p.value, 2), collapse = "; ")),
              cnt)
  })
}

res_long <- traits %>%
  mutate(fit = pmap(list(trait, phenotype, clinical), fit_trait)) %>%
  unnest(fit)
res_long_nowt <- res_long %>% filter(model == "nowt")   # no-weight sensitivity model, used only in section 1b
res_long <- res_long %>% filter(model != "nowt") %>%
  mutate(model = factor(model, levels = names(models)))

# both models for every trait (read by make.table_S5_COX_HAZ_W_BREED_ANC.R for table S5 and by
# make.data_S10_COX_ANCESTRY_COLUMNS.R for the ancestry columns of data S10)
dir.create(cox_ancestry_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv(res_long %>% select(trait, phenotype, s10_fdr, s10_sig, model, hr, conf_low, conf_high, log_hr, se, z, p,
                             n_dogs, deaths),
          file.path(cox_ancestry_dir, "cox_ancestry_models.tsv"))

# ---- Ancestry-predicted lifespan and body weight, mortality in individual dogs ----
# Dogs: all dogs in the plasma-metabolite survival data (weight in kg) with ancestry from
# breeds with a known lifespan and a known weight (ancestry-predicted weight also defines
# this sample). Cox models of time from enrollment to death; hazard ratios are per SD;
# weight on the log scale. Own weight, without and with ancestry-predicted lifespan; the
# model with both gives the effect of ancestry-predicted lifespan independent of body
# weight (main text; Supplementary Text). All models: + age at enrollment + sex.
breed_wt <- raw_S12_BREED_PHENOS %>%
  standardize_breed_names(breed) %>%
  transmute(breed, wt = as.numeric(breed.weight.kg)) %>%
  filter(!is.na(wt), wt > 0) %>% distinct(breed, .keep_all = TRUE)
pred_wt <- anc %>%
  inner_join(breed_wt, by = "breed") %>%
  group_by(dog_id) %>%
  summarize(pred_log_wt = sum(pct * log(wt)) / sum(pct), wt_coverage = sum(pct), .groups = "drop")

wt_dogs <- ldat_metabolite %>%
  mutate(dog_id = dog_chr(dog_id), bestWt = as.numeric(bestWt)) %>%   # kg (converted in load_ldat)
  group_by(dog_id) %>%
  summarize(time = max(tstop) - min(tstart), event = as.integer(any(death == "Dead")),
            age = first(recruitmentAge), sex = first(sex), wt = first(bestWt), .groups = "drop") %>%
  inner_join(pred_life, by = "dog_id") %>% inner_join(pred_wt, by = "dog_id") %>%
  drop_na(time, event, age, sex, wt, pred_life, pred_log_wt) %>% filter(wt > 0, time > 0) %>%
  mutate(wt_z = z(log(wt)), pred_life_z = z(pred_life))

wt_forms <- list(
  "own weight"                     = Surv(time, event) ~ wt_z + age + sex,
  "own weight + predicted lifespan" = Surv(time, event) ~ wt_z + pred_life_z + age + sex)
wt_terms <- c(wt_z = "own weight", pred_life_z = "ancestry-predicted lifespan")
wt_res <- imap_dfr(wt_forms, function(f, m) {
  broom::tidy(stats_quiet(coxph(f, data = wt_dogs)), exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term %in% names(wt_terms)) %>%
    transmute(model = m, term = wt_terms[term], hr_per_sd = estimate, conf_low = conf.low, conf_high = conf.high, p = p.value)
}) %>% mutate(n_dogs = nrow(wt_dogs), deaths = sum(wt_dogs$event))

out_cat("\n== Ancestry-predicted lifespan and body weight, mortality in individual dogs (hazard ratio per SD; + age at enrollment + sex) ==\n")
out_cat("Dogs: ", nrow(wt_dogs), "; deaths: ", sum(wt_dogs$event),
        "; correlation of log weight with ancestry-predicted lifespan: r = ", round(cor(log(wt_dogs$wt), wt_dogs$pred_life), 2),
        "; with ancestry-predicted log weight (main text): r = ", round(cor(log(wt_dogs$wt), wt_dogs$pred_log_wt), 2), "\n")
out_print(wt_res %>% mutate(across(c(hr_per_sd, conf_low, conf_high), ~ round(.x, 2)), p = signif(p, 2)))
write_tsv(wt_res, file.path(cox_ancestry_dir, "cox_weight_ancestry.tsv"))

# ---- Traits associated with mortality risk (rows of table S5) ----
res_sig <- res_long %>% filter(s10_sig)

# comparison table: one row per trait, HR (95% CI) and p for each model
fmt <- function(hr, lo, hi) sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)
hr_none_tbl <- res_sig %>% filter(model == "none") %>% select(trait, hr_none = hr)   # base-model HR per trait
res_wide <- res_sig %>%
  transmute(trait, phenotype, clinical, n_dogs, deaths, model,
            hr_ci = fmt(hr, conf_low, conf_high), p = signif(p, 2)) %>%
  pivot_wider(names_from = model, values_from = c(hr_ci, p), names_vary = "slowest") %>%
  left_join(hr_none_tbl, by = "trait") %>%
  arrange(hr_none) %>% select(-hr_none)

summary_tab <- res_sig %>%
  left_join(hr_none_tbl, by = "trait") %>%
  group_by(model) %>%
  summarize(description = models[as.character(first(model))],
            p_below_cut = sum(p < p_cut, na.rm = TRUE), tested = sum(!is.na(p)),
            max_hr_change = round(max(abs(hr - hr_none), na.rm = TRUE), 3), .groups = "drop")

out_cat("\n== Check: base model HR vs ", refs[["s10"]],
        " (differences reflect the restriction to dogs with lifespan-covered ancestry) ==\n")
out_print(res_sig %>% filter(model == "none") %>%
            transmute(trait, n_dogs, s10_hr = round(s10_hr, 3), hr = round(hr, 3)) %>% arrange(desc(abs(hr - s10_hr))) %>% head(5))

stat_message(sprintf(paste("Main text: models without and with ancestry adjustment (same dogs), %d to %d dogs and %d to %d deaths per trait;",
                           "largest p with adjustment among the %d traits associated with mortality (%s): %s"),
                     min(res_long$n_dogs), max(res_long$n_dogs), min(res_long$deaths), max(res_long$deaths),
                     n_distinct(res_sig$trait), refs[["s10"]], signif(max(res_sig$p[res_sig$model == "both"], na.rm = TRUE), 2)))

out_cat("\n== Summary: traits associated with mortality risk, p < ", p_cut, " under each model ==\n")
out_print(summary_tab)

out_cat("\n== Traits with p >= ", p_cut, " under either model ==\n")
out_print(res_sig %>% group_by(trait) %>% filter(any(p >= p_cut)) %>% ungroup() %>%
            transmute(trait, model, hr = round(hr, 3), p = signif(p, 2)))

out_cat("\n== Ancestry covariates significant (p < ", p_cut, "), by model ==\n")
out_print(res_sig %>% filter(!is.na(ancestry_terms)) %>%
            separate_rows(ancestry_terms, sep = "; ") %>%
            mutate(term = str_extract(ancestry_terms, "^[^:]+"),
                   p_term = as.numeric(str_extract(ancestry_terms, "(?<=p = )[0-9.e-]+"))) %>%
            group_by(model, term) %>% summarize(n_p_below_0.05 = sum(p_term < p_cut), .groups = "drop"))

out_cat("\n== Comparison table (HR per SD, 95% CI; p with ancestry adjustment) ==\n")
out_print(res_wide %>% select(trait, starts_with("hr_ci_"), p_both))

# ---- All traits: does adjustment change the results? ----
res <- res_long %>%
  mutate(z = sign(log(hr)) * qnorm(p / 2, lower.tail = FALSE)) %>%   # signed z, as in make.data_S11_COMBINED.R
  select(phenotype, s10_sig, model, hr, z, p) %>%
  pivot_wider(names_from = model, values_from = c(hr, z, p)) %>%
  left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, plot_label, paper_phenotype_category), by = "phenotype") %>%
  left_join(raw_S11_COMBINED %>% filter(Effect == "lifespan") %>%
              select(phenotype, z_lm, z_cox_S11 = z_cox, p_comb_fdr_S11 = p_comb_fdr), by = "phenotype") %>%
  left_join(raw_S11_COMBINED %>% filter(Effect == "breed.weight.kg") %>%   # breed weight effect (same model as lifespan)
              select(phenotype, z_lm_wt = z_lm), by = "phenotype") %>%
  drop_na(hr_none, hr_both)
cat("\nTraits refitted with both models:", nrow(res), "\n")

# ---- 1. Without vs with adjustment ----
cor_hr <- cor.test(log(res$hr_none), log(res$hr_both), method = "spearman", exact = FALSE)
cor_z  <- cor.test(res$z_none, res$z_both, method = "spearman", exact = FALSE)
slope  <- coef(lm(log(hr_both) ~ log(hr_none), data = res))[2]
cat(sprintf("\n1. All traits: Spearman rho, log hazard ratio without vs with adjustment = %.3f; z scores = %.3f\n",
            cor_hr$estimate, cor_z$estimate))
cat(sprintf("   slope of adjusted on unadjusted log hazard ratio = %.2f (1 = no change); same direction %d/%d\n",
            slope, sum(sign(res$z_none) == sign(res$z_both)), nrow(res)))
cat(sprintf("   largest changes in z (adjusted - unadjusted):\n"))
print(res %>% mutate(dz = z_both - z_none) %>% arrange(desc(abs(dz))) %>%
        transmute(plot_label, hr_none = signif(hr_none, 3), hr_both = signif(hr_both, 3),
                  z_none = round(z_none, 2), z_both = round(z_both, 2), dz = round(dz, 2)) %>% head(10))
# Supplementary Text: every trait whose hazard ratio changes direction with adjustment, with its
# p before adjustment (same dogs) and whether it is associated with mortality in data S10
flip <- res %>% filter(sign(z_none) != sign(z_both))
stat_note(sprintf("Supplementary Text: traits whose hazard ratio changes direction with ancestry adjustment: %d of %d; smallest p before adjustment (same dogs) = %s; associated with mortality in %s (pFDR < %s): %d",
                  nrow(flip), nrow(res), if (nrow(flip)) signif(min(flip$p_none), 2) else "NA", refs[["s10"]], fdr_cut,
                  sum(flip$s10_sig %in% TRUE)),
          flip %>% arrange(p_none) %>%
            transmute(plot_label, hr_none = signif(hr_none, 3), hr_both = signif(hr_both, 3),
                      p_none = signif(p_none, 2), p_both = signif(p_both, 2), s10_sig) %>% as.data.frame())

# ---- 1b. Sensitivity: mortality models without the dog's own weight ----
# Does adjusting for each dog's weight explain why traits raised by heavier-breed ancestry do not
# predict death? All dogs in the mortality analysis (as in data S10), with the covariates of the
# unadjusted model ("none") minus the weight term.
nw <- res_long_nowt %>% mutate(z_nowt = sign(log(hr)) * qnorm(p / 2, lower.tail = FALSE)) %>%
  select(phenotype, hr_nowt = hr, p_nowt = p, z_nowt)
write_tsv(nw, file.path(cox_ancestry_dir, "cox_noweight.tsv"))   # fig. S10C
sens <- res %>% inner_join(nw, by = "phenotype") %>% drop_na(z_lm, z_lm_wt, paper_phenotype_category)
pcor <- function(a, b) {   # Spearman correlation after removing the difference between trait types (as Fig. 5F)
  ct <- stats_quiet(cor.test(resid(lm(sens[[a]] ~ sens$paper_phenotype_category)), resid(lm(sens[[b]] ~ sens$paper_phenotype_category)),
                 method = "spearman", exact = FALSE))
  tibble(mortality_z = a, breed_effect = b, rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 2))
}
stat_note(sprintf("Sensitivity (main text, %s): mortality z with vs without the dog's own weight in the Cox model, against the effects of breed lifespan (z_lm) and breed weight (z_lm_wt); %d traits, trait type removed",
                  refs[["fig_s10c"]], nrow(sens)),
          bind_rows(pcor("z_none", "z_lm"), pcor("z_nowt", "z_lm"), pcor("z_none", "z_lm_wt"), pcor("z_nowt", "z_lm_wt")) %>%
            mutate(model = if_else(mortality_z == "z_none", "with own weight", "without own weight"),
                   breed_effect = if_else(breed_effect == "z_lm", "breed lifespan", "breed weight")) %>%
            select(model, breed_effect, rho, p) %>% as.data.frame())
stat_note(sprintf("Sensitivity: traits associated with mortality (%s) and candidate biomarkers (%s), without the dog's own weight: same direction and p < %s",
                  refs[["s10"]], refs[["s11"]], p_cut),
          bind_rows(sens %>% filter(s10_sig %in% TRUE) %>% mutate(set = paste0(refs[["s10"]], " pFDR < ", fdr_cut)),
                    sens %>% filter(!is.na(p_comb_fdr_S11), p_comb_fdr_S11 <= fdr_cut) %>%
                      mutate(set = paste0("candidates (", refs[["s11"]], ")"))) %>%
            group_by(set) %>%
            summarise(n = n(), same_direction = sum(sign(z_nowt) == sign(z_none)), p_below_0.05 = sum(p_nowt < p_cut),
                      median_hr_ratio_log = round(median(log(hr_nowt) / log(hr_none)), 2), .groups = "drop") %>%
            as.data.frame())

# ---- 2. Combined test of data S11 with the ancestry-adjusted Cox z ----
# As in data S11: two-sided p of (z_cox - z_lm) / sqrt(2) (breed lifespan z sign-reversed, so that
# traits higher in short-lived breeds and with higher mortality agree), BH FDR across traits.
comb <- res %>% drop_na(z_lm) %>%
  mutate(p_comb_none = 2 * pnorm(-abs((-z_lm + z_none) / sqrt(2))),   # refitted here, no adjustment (same dogs as adjusted)
         p_comb_both = 2 * pnorm(-abs((-z_lm + z_both) / sqrt(2))),   # ancestry-adjusted
         fdr_none = p.adjust(p_comb_none, "BH"), fdr_both = p.adjust(p_comb_both, "BH"),
         sig_S11 = !is.na(p_comb_fdr_S11) & p_comb_fdr_S11 <= fdr_cut,
         sig_none = fdr_none <= fdr_cut, sig_both = fdr_both <= fdr_cut)
cat(sprintf("\n2. Combined test, pFDR <= %s: %s %d traits; refitted without adjustment %d; with ancestry adjustment %d\n",
            fdr_cut, refs[["s11"]], sum(comb$sig_S11), sum(comb$sig_none), sum(comb$sig_both)))
cat(sprintf("   of the %d traits in %s: %d still pass with adjustment, %d do not; %d other traits pass only with adjustment\n",
            sum(comb$sig_S11), refs[["s11"]], sum(comb$sig_S11 & comb$sig_both), sum(comb$sig_S11 & !comb$sig_both),
            sum(!comb$sig_S11 & comb$sig_both)))
cat(paste0("   ", refs[["s11"]], " traits that do not pass with adjustment: "),
    paste(comb$plot_label[comb$sig_S11 & !comb$sig_both], collapse = ", ") %>% na_if("") %>% replace_na("none"), "\n")
cat("   traits that pass only with adjustment: ",
    paste(comb$plot_label[!comb$sig_S11 & comb$sig_both], collapse = ", ") %>% na_if("") %>% replace_na("none"), "\n")

# results for fig. S10B (plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R)
write_tsv(comb %>% select(phenotype, plot_label, paper_phenotype_category, s10_sig, hr_none, hr_both, z_none, z_both,
                          p_none, p_both, sig_S11, sig_none, sig_both),
          file.path(cox_ancestry_dir, "cox_ancestry_all_traits.tsv"))

# ---- 3. Correlation of mortality z with breed lifespan z (as Fig. 5F), adjusted z ----
g_cor <- function(zc, zb = "z_lm") {   # zb: breed effect z (z_lm = breed lifespan; z_lm_wt = breed weight)
  d <- comb %>% mutate(zc = .data[[zc]], zb = .data[[zb]]) %>% drop_na(zc, zb, paper_phenotype_category)
  stats_quiet(cor.test(resid(lm(zc ~ paper_phenotype_category, data = d)), resid(lm(zb ~ paper_phenotype_category, data = d)),
           method = "spearman", exact = FALSE))
}
c_S11 <- g_cor("z_cox_S11"); c_none <- g_cor("z_none"); c_both <- g_cor("z_both")
cat(sprintf("\n3. %s Spearman rho (mortality z vs breed lifespan z, trait type removed):\n   %s z: %.2f (p = %.2g); refitted, no adjustment: %.2f (p = %.2g); ancestry-adjusted: %.2f (p = %.2g)\n",
            refs[["fig5f"]], refs[["s11"]], c_S11$estimate, c_S11$p.value, c_none$estimate, c_none$p.value,
            c_both$estimate, c_both$p.value))
w_S11 <- g_cor("z_cox_S11", "z_lm_wt"); w_none <- g_cor("z_none", "z_lm_wt"); w_both <- g_cor("z_both", "z_lm_wt")
cat(sprintf("   Same for the breed weight effect (mortality z vs breed weight z; positive = traits higher with ancestry from heavier breeds predict higher mortality):\n   %s z: %.2f (p = %.2g); refitted, no adjustment: %.2f (p = %.2g); ancestry-adjusted: %.2f (p = %.2g)\n",
            refs[["s11"]], w_S11$estimate, w_S11$p.value, w_none$estimate, w_none$p.value, w_both$estimate, w_both$p.value))

stats_end()
