# make.table_S5_COX_HAZ_W_BREED_ANC.R
# Builds table S5: mortality hazard ratios with and without adjustment for breed ancestry, plus
# sensitivity models for potassium and the other candidate biomarkers.
#
# Builds on: the cache of run.COX_ANCESTRY_ADJUSTED.R (the in_figS10 = TRUE rows are copied from
#   it); the candidate biomarkers of data S11 and the mortality-associated traits of data S10, read
#   from the published tables in ../figure_input_data/DAP_supp_data.rds. The sensitivity models
#   (in_figS10 = FALSE rows) are fitted here.
#
# Produces: table S5
#   in_figS10 = TRUE:  blood traits associated with mortality (data S10, pFDR < fdr_cut), without
#                      ancestry adjustment and adjusted for ancestry-predicted trait level and
#                      lifespan (fit by run.COX_ANCESTRY_ADJUSTED.R; p values are not
#                      FDR-corrected: the question is whether the hazard ratios change)
#   in_figS10 = FALSE: potassium sensitivity models (excluding dogs with high-risk brachycephalic
#                      ancestry; excluding dogs above the reference interval; adjusted for
#                      creatinine and BUN; excluding dogs that died with kidney disease), and, for
#                      every other candidate biomarker (data S11 combined score pFDR <= fdr_cut),
#                      the brachycephalic and kidney-disease exclusions and the creatinine/BUN
#                      adjustment (the last only if renal coverage >= min_renal_coverage)
# Reads:    caches/COX_ANCESTRY_ADJUSTED/cox_ancestry_models.tsv; ../figure_input_data/DAP_supp_data.rds
#           (data S6, S10-S12, S14, S15; data S2 trait labels; table S5 for the comparison);
#           ../figure_input_data/longitudinal_ldat.rds
# Writes:   ../supp_tables_reproduced/table_S5_COX_HAZ_W_BREED_ANC.tsv;
#           caches/table_S5_COX_HAZ_W_BREED_ANC/cox_candidate_sensitivity.tsv;
#           ../figures_stats/make.table_S5_COX_HAZ_W_BREED_ANC.stats.txt, .tests.tsv
# Run after: run.COX_ANCESTRY_ADJUSTED.R (its cache, cox_ancestry_models.tsv)

library(tidyverse)
library(survival)

source("util.cleaning.R")        # supp_data_rds, cox_ancestry_dir, load_ldat_rds(), breed_skull_shape()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.table_S5_COX_HAZ_W_BREED_ANC")

# ---- Settings ----
fdr_cut      <- 0.05    # pFDR cutoff: mortality-associated traits (data S10) and candidate biomarkers (data S11)
brachy_cut   <- 0.20    # exclude dogs with >= 20% high-risk brachycephalic ancestry
min_renal_coverage <- 0.9   # fit the creatinine/BUN-adjusted candidate model only if this share of draws has both
pheno       <- "krt_cp_potassium_value_ln_transformed"    # data S8 phenotype (table phenotype column)
cox_var     <- "krt_cp_potassium_value"                   # column in the clinical longitudinal data
renal_vars  <- c("krt_cp_creatinine_value", "krt_cp_bun_value")   # kidney-function covariates
s9_model    <- "REML.t.val ~ breed.weight.kg + lifespan"   # data S9/S11 model that defines the candidates
cand_tsv    <- file.path(cache_root, "table_S5_COX_HAZ_W_BREED_ANC", "cox_candidate_sensitivity.tsv")   # candidate sensitivity results

# Table labels for the two ancestry models
s5_models <- c(none = "no ancestry adjustment",
               both = "adjusted for ancestry-predicted trait level and lifespan")

# ---- Ancestry-adjusted models (run.COX_ANCESTRY_ADJUSTED.R) ----
anc_models_file <- file.path(cox_ancestry_dir, "cox_ancestry_models.tsv")
if (!file.exists(anc_models_file)) stop(anc_models_file, " not found: run run.COX_ANCESTRY_ADJUSTED.R first.")
anc_models <- read_tsv(anc_models_file, show_col_types = FALSE)
message("Ancestry-adjusted models: ", anc_models_file, " (written ",
        format(file.mtime(anc_models_file), "%Y-%m-%d %H:%M"), ")")

# ---- Potassium sensitivity models ----
dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# Dogs that died with non-congenital kidney disease (baseline or follow-up survey; data S14
# column deceased_had_kidney_disease, recorded only for dogs that died)
kidney_dog_ids <- raw_S14_SEQ_DOGS %>%
  filter(as.numeric(deceased_had_kidney_disease) == 1) %>%
  pull(dog_id) %>% as.numeric() %>% as.character()

# High-risk brachycephalic breeds: brachycephalic (McMillan et al. 2024) and at high risk of
# obstructive airway syndrome (Tomlinson et al. 2026, or earlier studies); data S12
brachy_breeds <- breed_skull_shape() %>% filter(high_risk_brachy) %>% pull(breed)
stat_message("Table S5: high-risk brachycephalic breeds: ", paste(sort(brachy_breeds), collapse = ", "))

# Clinical-analyte longitudinal data: one row per dog and interval between blood draws
raw_cbc_chem_ldat_all <- as_tibble(load_ldat_rds("longitudinalData2.addingCBC_chem_data5"))   # all intervals

# Per-dog high-risk brachycephalic ancestry (data S15; percentages converted to fractions)
anc <- raw_S15_BREED_ANC %>%
  transmute(dog_id = as.character(dog_id), breed = pop, pct) %>%
  standardize_breed_names(breed)
if (max(anc$pct, na.rm = TRUE) > 1) anc <- anc %>% mutate(pct = pct / 100)

brachy_anc <- anc %>%
  group_by(dog_id) %>%
  summarize(brachy_anc = sum(pct[breed %in% brachy_breeds]), .groups = "drop")

cox_dat <- raw_cbc_chem_ldat_all %>%
  select(dog_id, tstart, tstop, death, recruitmentAge, sex,
         Weight_Class_10KGBin_at_HLES, value = all_of(cox_var), all_of(renal_vars)) %>%
  filter(!is.na(value)) %>%
  mutate(dog_id = as.character(dog_id)) %>%
  group_by(dog_id) %>%
  mutate(event = as.integer(death == "Dead" & tstop == max(tstop))) %>%  # event on last interval only
  ungroup() %>%
  left_join(brachy_anc, by = "dog_id") %>%
  replace_na(list(brachy_anc = 0)) %>%
  mutate(age_z = as.numeric(scale(recruitmentAge)),
         pot_z = as.numeric(scale(value)),
         across(all_of(renal_vars), ~ as.numeric(scale(.x)), .names = "{.col}_z"),
         Weight_Class_10KGBin_at_HLES = factor(Weight_Class_10KGBin_at_HLES))

dogs <- cox_dat %>% group_by(dog_id) %>%
  summarize(event = max(event), brachy_anc = first(brachy_anc), .groups = "drop")

n_total      <- nrow(dogs)
deaths_total <- sum(dogs$event)

cat("\n== Dogs and deaths by brachycephalic ancestry ==\n")
print(dogs %>%
        mutate(group = if_else(brachy_anc >= brachy_cut,
                               paste0(">= ", brachy_cut * 100, "% brachycephalic"),
                               paste0("< ",  brachy_cut * 100, "% brachycephalic"))) %>%
        group_by(group) %>% summarize(n_dogs = n(), deaths = sum(event)) %>%
        bind_rows(tibble(group = "all", n_dogs = n_total, deaths = deaths_total)))

# Time-dependent Cox model as for the clinical analytes in data S10: scaled potassium
# (time-varying), scaled age at enrollment, sex, weight class at enrollment
cox_f <- Surv(tstart, tstop, event) ~ pot_z + age_z + sex + Weight_Class_10KGBin_at_HLES

fit_all  <- stats_quiet(coxph(cox_f, data = cox_dat))
fit_excl <- stats_quiet(coxph(cox_f, data = cox_dat %>% filter(brachy_anc < brachy_cut)))

cat("\n== Cox: potassium HR per SD ==\n")
print(bind_rows(
  broom::tidy(fit_all,  exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "all dogs"),
  broom::tidy(fit_excl, exponentiate = TRUE, conf.int = TRUE) %>%
    mutate(model = paste0("excluding >= ", brachy_cut * 100, "% brachycephalic ancestry"))
) %>%
  filter(term == "pot_z") %>%
  select(model, HR = estimate, conf.low, conf.high, p = p.value))

cat("\nCheck: base model should match the potassium row of data S10 (exp_coef, Pr_z):\n")
print(raw_S10_COX_HAZ %>% filter(str_detect(phenotype, "potassium")) %>%
        select(exp_coef, Pr_z))

# ---- Kidney function: excluding dogs above the reference interval, adjusting for creatinine and BUN ----
# Potassium reference interval (data S6); ldat values are on the transformed
# scale, so back-transform and round (avoids floating-point errors at the limits)
pot_ref <- raw_S6_REF_RANGES %>%
  filter(blood_trait == cox_var) %>%
  distinct(lower, upper, transformation)
stopifnot(nrow(pot_ref) == 1)

to_clinical <- function(v, tr) if (tr == "log") exp(v) else if (tr == "sqrt") v^2 else v   # tr: one transformation name
cox_dat <- cox_dat %>%
  mutate(pot_clinical = round(to_clinical(value, pot_ref$transformation), 4),
         pot_class    = case_when(pot_clinical < pot_ref$lower ~ "below",
                                  pot_clinical > pot_ref$upper ~ "above",
                                  TRUE                         ~ "within"))

# Check: last-draw counts should match the reference-interval table for potassium (all dogs)
cat("\n== Potassium vs reference interval at last draw (compare with data S6) ==\n")
print(cox_dat %>% group_by(dog_id) %>% filter(tstop == max(tstop)) %>% ungroup() %>%
        count(pot_class))

above_dogs <- cox_dat %>% filter(pot_class == "above") %>% distinct(dog_id) %>% pull(dog_id)
cat("\nDogs with potassium above the reference interval at any draw:", length(above_dogs),
    "; deaths among them:", sum(dogs$event[dogs$dog_id %in% above_dogs]), "\n")

renal_f <- reformulate(c("pot_z", "age_z", "sex", "Weight_Class_10KGBin_at_HLES",
                         paste0(renal_vars, "_z")),
                       response = "Surv(tstart, tstop, event)")

fits_kidney <- list(
  "excluding dogs with potassium above the reference interval" =
    list(fit = stats_quiet(coxph(cox_f, data = cox_dat %>% filter(!dog_id %in% above_dogs))),
         data = cox_dat %>% filter(!dog_id %in% above_dogs)),
  "adjusted for creatinine and BUN" =
    list(fit = stats_quiet(coxph(renal_f, data = cox_dat %>% drop_na(all_of(paste0(renal_vars, "_z"))))),
         data = cox_dat %>% drop_na(all_of(paste0(renal_vars, "_z"))))
)
kd <- cox_dat %>% filter(!dog_id %in% kidney_dog_ids)
cat("\nDogs that died with kidney disease: ", length(kidney_dog_ids),
    "; in the potassium data: ", sum(unique(cox_dat$dog_id) %in% kidney_dog_ids), "\n")
fits_kidney[["excluding dogs that died with kidney disease"]] <- list(fit = stats_quiet(coxph(cox_f, data = kd)), data = kd)

cat("\n== Cox: potassium HR per SD, kidney-function checks ==\n")
print(imap_dfr(fits_kidney, function(x, label) {
  broom::tidy(x$fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term %in% c("pot_z", paste0(renal_vars, "_z"))) %>%
    mutate(model = label, dogs = n_distinct(x$data$dog_id),
           deaths = sum(x$data$event), .before = 1) %>%
    select(model, dogs, deaths, term, HR = estimate, conf.low, conf.high, p = p.value)
}), n = Inf, width = Inf)

# ---- Potassium rows of the table (in_figS10 = FALSE) ----
s5_rows <- function(fit, label, data) {
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    transmute(term = recode(term, pot_z = "krt_cp_potassium_value", age_z = "recruitmentAge",
                            krt_cp_creatinine_value_z = "krt_cp_creatinine_value",
                            krt_cp_bun_value_z = "krt_cp_bun_value"),
              estimate, `std error` = std.error, statistic, `p value` = p.value,
              `conf low` = conf.low, `conf high` = conf.high,
              phenotype = pheno, model = label,
              dogs = n_distinct(data$dog_id), deaths = sum(data$event),   # dogs and deaths in the fitted data
              in_figS10 = FALSE) %>%
    # keep potassium (and creatinine/BUN in the kidney model); covariate terms are not reported
    filter(term %in% c(cox_var, renal_vars))
}

new_s5 <- bind_rows(
  s5_rows(fit_excl, paste0("excluding dogs with >= ", brachy_cut * 100, "% brachycephalic ancestry"),
          cox_dat %>% filter(brachy_anc < brachy_cut)),
  imap_dfr(fits_kidney, ~ s5_rows(.x$fit, .y, .x$data))
) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 4)))   # same rounding as the ancestry-model rows

print(new_s5, n = Inf, width = Inf)

# ---- The same checks for every candidate biomarker ----
# Candidates: combined score pFDR <= fdr_cut (data S11). For each, the time-dependent Cox model of
# data S10 (clinical analytes: scaled trait + scaled age + sex + weight class; plasma metabolites:
# scaled trait + age + sex + weight in kg) is fitted in (a) all dogs, (b) without dogs with
# >= brachy_cut high-risk brachycephalic ancestry, (c) without dogs that died with kidney disease,
# and (d) adjusted for creatinine and BUN at the same blood draw, only if at least
# min_renal_coverage of the draws have both. The trait is scaled in all dogs in every model.
# Logged and saved; models (b)-(d) for the candidates other than potassium are added to the table
# (potassium has its own rows above). A failure here does not stop the script.
cand_res <- tryCatch({
  load_ldat2 <- function(path) {
    ld <- load_ldat_rds(path)
    if ("bestWt" %in% names(ld)) ld$bestWt <- as.numeric(ld$bestWt) / 2.20462   # pounds -> kg, as in run.COX_ANCESTRY_ADJUSTED.R
    as_tibble(ld)
  }
  ldat_clin <- load_ldat2("longitudinalData2.addingCBC_chem_data5")
  ldat_met  <- load_ldat2("longitudinalData2")
  name_key2 <- function(x) str_remove_all(tolower(x), "[^a-z0-9]")
  dog_chr2  <- function(x) as.character(as.integer(suppressWarnings(as.numeric(x))))
  z2        <- function(x) {
    sdx <- sd(x, na.rm = TRUE)
    if (is.na(sdx) || sdx == 0) rep(0, length(x)) else as.numeric(scale(x))
  }

  brachy_ids2 <- dog_chr2(brachy_anc$dog_id[brachy_anc$brachy_anc >= brachy_cut])
  kidney_ids2 <- dog_chr2(kidney_dog_ids)
  # creatinine and BUN at each blood draw (clinical data), keyed by dog and start of the interval
  renal_tab <- ldat_clin %>%
    transmute(dog_id = dog_chr2(dog_id), tkey = round(as.numeric(tstart), 3),
              creat = as.numeric(.data[[renal_vars[1]]]), bun = as.numeric(.data[[renal_vars[2]]])) %>%
    distinct(dog_id, tkey, .keep_all = TRUE)

  cand <- raw_S11_COMBINED %>%
    filter(Effect == "lifespan", model_used == s9_model) %>%
    filter(as.numeric(p_comb_fdr) <= fdr_cut) %>% distinct(phenotype) %>%
    inner_join(raw_S10_COX_HAZ %>% transmute(phenotype, trait = abbreviated_phenotype, s10_hr = as.numeric(exp_coef)),
               by = "phenotype") %>%
    left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, .keep_all = TRUE) %>% select(phenotype, plot_label),
              by = "phenotype") %>%
    mutate(clinical = str_detect(trait, "^krt_"))
  cat(paste0("\n== Candidate biomarkers (combined score pFDR <= ", fdr_cut, "): ", nrow(cand), " ==\n"))

  fit_cand <- function(trait, phenotype, clinical, plot_label, s10_hr) {
    ld  <- if (clinical) ldat_clin else ldat_met
    col <- names(ld)[match(name_key2(trait), name_key2(names(ld)))]
    if (is.na(col)) { cat("no column for", trait, "\n"); return(NULL) }
    covars <- if (clinical) c("recruitmentAge", "sex", "Weight_Class_10KGBin_at_HLES") else c("recruitmentAge", "sex", "bestWt")
    d <- ld %>%
      select(dog_id, tstart, tstop, death, all_of(covars), value = all_of(col)) %>%
      mutate(value = as.numeric(value), dog_id = dog_chr2(dog_id), tkey = round(as.numeric(tstart), 3)) %>%
      drop_na(value, all_of(covars)) %>%
      group_by(dog_id) %>% mutate(event = as.integer(death == "Dead" & tstop == max(tstop))) %>% ungroup() %>%
      left_join(renal_tab, by = c("dog_id", "tkey")) %>%
      mutate(value_z = z2(value), creat_z = z2(creat), bun_z = z2(bun))
    if (clinical) {
      d  <- d %>% mutate(age = z2(recruitmentAge), Weight_Class_10KGBin_at_HLES = factor(Weight_Class_10KGBin_at_HLES))
      f0 <- Surv(tstart, tstop, event) ~ value_z + age + sex + Weight_Class_10KGBin_at_HLES
    } else {
      d  <- d %>% mutate(age = recruitmentAge, bestWt = as.numeric(bestWt))
      f0 <- Surv(tstart, tstop, event) ~ value_z + age + sex + bestWt
    }
    renal_cov <- mean(!is.na(d$creat) & !is.na(d$bun))   # share of blood draws with creatinine and BUN
    sets <- list(
      "all dogs"                                              = list(f = f0, d = d),
      "excluding dogs with high-risk brachycephalic ancestry" = list(f = f0, d = d %>% filter(!dog_id %in% brachy_ids2)),
      "excluding dogs that died with kidney disease"          = list(f = f0, d = d %>% filter(!dog_id %in% kidney_ids2)))
    if (renal_cov >= min_renal_coverage)
      sets[["adjusted for creatinine and BUN"]] <- list(f = update(f0, . ~ . + creat_z + bun_z), d = d %>% drop_na(creat_z, bun_z))
    imap_dfr(sets, function(x, label) {
      fit <- tryCatch(stats_quiet(coxph(x$f, data = x$d)), error = function(e) NULL)   # summary table logged below
      if (is.null(fit)) return(tibble(model = label, hr = NA_real_, conf_low = NA_real_, conf_high = NA_real_, p = NA_real_,
                                      dogs = n_distinct(x$d$dog_id), deaths = NA_integer_))
      tt <- broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>% filter(term == "value_z")
      tibble(model = label, hr = tt$estimate, conf_low = tt$conf.low, conf_high = tt$conf.high, p = tt$p.value,
             dogs = n_distinct(x$d$dog_id),
             deaths = x$d %>% group_by(dog_id) %>% summarize(e = max(event), .groups = "drop") %>% pull(e) %>% sum())
    }) %>% mutate(term = !!trait, trait = coalesce(plot_label, !!trait), phenotype = !!phenotype, clinical = clinical,
                  s10_hr = s10_hr, renal_coverage = round(renal_cov, 3), .before = 1)
  }
  res <- pmap_dfr(list(cand$trait, cand$phenotype, cand$clinical, cand$plot_label, cand$s10_hr), fit_cand)

  cat("\n== Candidate biomarkers: mortality HR per SD in each sensitivity model",
      "(s10_hr: HR in data S10; renal_coverage: share of blood draws with creatinine and BUN;",
      paste0("the adjusted model is fitted only if >= ", min_renal_coverage, ") ==\n"))
  print(res %>% mutate(across(c(hr, conf_low, conf_high, s10_hr), ~ round(.x, 2)), p = signif(p, 2)) %>%
          select(trait, model, hr, conf_low, conf_high, p, dogs, deaths, s10_hr, renal_coverage), n = Inf, width = Inf)

  base <- res %>% filter(model == "all dogs") %>% transmute(phenotype, log_base = log(hr), p_base = p)
  summ <- res %>% filter(model != "all dogs") %>% inner_join(base, by = "phenotype") %>%
    group_by(model) %>%
    summarize(candidates = n(),
              same_direction = sum(sign(log(hr)) == sign(log_base), na.rm = TRUE),
              median_share_of_effect_kept = round(median(log(hr) / log_base, na.rm = TRUE), 2),
              min_share_of_effect_kept = round(min(log(hr) / log_base, na.rm = TRUE), 2),
              p_below_0.05_all_dogs = sum(p_base < 0.05, na.rm = TRUE),
              p_below_0.05_this_model = sum(p < 0.05, na.rm = TRUE), .groups = "drop")
  cat("\n== Summary across candidates (share of effect kept = log HR in the model / log HR in all dogs) ==\n")
  print(summ, n = Inf, width = Inf)
  dir.create(dirname(cand_tsv), recursive = TRUE, showWarnings = FALSE)
  write_tsv(res, cand_tsv)
  res
}, error = function(e) { cat("\nCandidate sensitivity models FAILED:", conditionMessage(e), "\n"); NULL })

# ---- Assemble the table ----
# Rows of the fig. S10 traits (data S10 pFDR < fdr_cut), both ancestry models
s5_figS10 <- anc_models %>%
  filter(s10_fdr < fdr_cut, model %in% names(s5_models)) %>%
  mutate(model = as.character(model),
         se = (log(conf_high) - log(conf_low)) / (2 * qnorm(0.975))) %>%   # SE of log HR from the 95% CI
  transmute(term = trait, estimate = hr, `std error` = se, statistic = log(hr) / se,
            `p value` = p, `conf low` = conf_low, `conf high` = conf_high,
            phenotype, model = s5_models[model], dogs = n_dogs, deaths, in_figS10 = TRUE) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 4)))

# Sensitivity rows for the candidates other than potassium (same model labels as the potassium rows)
s5_cand <- if (is.null(cand_res)) tibble() else cand_res %>%
  filter(model != "all dogs", phenotype != pheno, !is.na(hr)) %>%
  mutate(model = recode(model, "excluding dogs with high-risk brachycephalic ancestry" =
                          paste0("excluding dogs with >= ", brachy_cut * 100, "% brachycephalic ancestry")),
         se = (log(conf_high) - log(conf_low)) / (2 * qnorm(0.975))) %>%   # SE of log HR from the 95% CI
  transmute(term, estimate = hr, `std error` = se, statistic = log(hr) / se,
            `p value` = p, `conf low` = conf_low, `conf high` = conf_high,
            phenotype, model, dogs, deaths, in_figS10 = FALSE) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 4)))

s5_full <- bind_rows(s5_figS10, new_s5, s5_cand) %>%
  # column order: model, result, technical columns
  select(phenotype, term, model, dogs, deaths, `hazard ratio` = estimate, `conf low`, `conf high`,
         `p value`, `std error`, statistic, in_figS10)

message("Table: ", nrow(s5_figS10), " in_figS10 rows (", n_distinct(s5_figS10$phenotype), " traits) + ",
        nrow(new_s5), " potassium rows + ", nrow(s5_cand), " rows for the other candidates (",
        n_distinct(s5_cand$phenotype), " traits)")
print(s5_full, n = Inf, width = Inf)
# Main text and Supplementary Text: the mortality-associated traits all keep a nominal association
# after ancestry adjustment (largest adjusted p)
p_adj_figS10 <- s5_figS10 %>% filter(model == s5_models[["both"]]) %>% pull(`p value`)
stat_message("Main text and table S5: ", n_distinct(s5_figS10$phenotype), " traits associated with mortality (data S10 pFDR < ",
             fdr_cut, "); largest p after adjustment for ancestry-predicted trait level and lifespan = ",
             signif(max(p_adj_figS10), 2))

# ---- Output ----
write_supp_table(s5_full, "table_S5_COX_HAZ_W_BREED_ANC")
compare_to_published(s5_full, "raw_S5_COX_HAZ_W_BREED_ANC", "table S5",
                     keys = c("phenotype", "term", "model"), supp = dat)

stats_end()
