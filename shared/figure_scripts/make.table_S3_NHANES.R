# make.table_S3_NHANES.R
# Human all-cause mortality hazard ratios for the clinical analytes measured in the dogs, from
# NHANES continuous cycles 1999-2018 with the NCHS 2019 public-use linked mortality files.
#
# DATA SOURCE: public human data, not part of this study: NHANES (CDC; demographics, complete
#   blood count, standard biochemistry profile, body measures, smoking) and the NCHS 2019
#   public-use linked mortality files, downloaded on the first run. The NHANES variable of each
#   clinical analyte, and its units, are typed in below. The list of clinical analytes and their
#   labels come from data S2 (published table in ../figure_input_data/DAP_supp_data.rds). Every
#   NHANES column of table S3 is computed here.
#
# Produces: table S3
# Reads:    NHANES tables and NCHS linked mortality files (public; downloaded once into
#             ../public_data_not_in_repo/nhanes/ with the nhanesA package, which needs internet
#             access to the CDC); ../figure_input_data/DAP_supp_data.rds (data S2: clinical analytes
#             and plot labels; table S3 for the comparison)
# Writes:   ../supp_tables_reproduced/table_S3_NHANES.tsv;
#           ../public_data_not_in_repo/nhanes/ (downloads, only of files not already there);
#           caches/table_S3_NHANES/fits_<analysis>.rds (model fits);
#           ../figures_stats/make.table_S3_NHANES.stats.txt (sample flow, primary results for
#             every trait, sensitivity analyses, diagnostics, data notes, comparison with the
#             published table S3)
# Switch:   force_refit (default FALSE): TRUE refits the models even if the cached fits are current.
# Run after: nothing
#
# For each trait it reports
#   (1) per-SD HR: Cox model on the inverse-normal transform of the trait's
#       within-cycle percentile (one SD of the transformed trait); also the risk
#       direction (higher or lower values associated with higher hazard).
#   (2) tail-vs-median HRs: restricted cubic spline of the within-cycle percentile
#       (4 knots at the 5th, 35th, 65th, 95th percentiles), HR at the 5th and 95th
#       percentile vs the median (the contrast of Lind et al. 2020, PLoS One
#       15:e0241558), which handles U-shaped traits; plus a Wald test for
#       non-linearity.
#
# Within-cycle percentiles: assays and calibration changed between NHANES cycles
# (e.g. NHANES recommends recalibrating 1999-2000 serum creatinine), so each trait
# is ranked within its survey cycle; any shift that is constant within a cycle then
# cannot enter the hazard ratios. Reported value_5th/median/95th are pooled raw
# values, for interpretation only.
#
# Primary analysis (table S3): survey-weighted Cox (survey::svycoxph; MEC weights, strata,
# PSU), model 2 = age + age^2 + sex + race/ethnicity + smoking (never/former/current) + BMI
# + income-to-poverty ratio.
# Sensitivity analyses (stats file only):
#   model1       minimal adjustment (age, age^2, sex, race/ethnicity)
#   excl_2y      model 2, excluding the first 2 years of follow-up (reverse causation)
#   strata_cycle model 2, baseline hazard stratified by survey cycle
#   pooled_raw   model 2, pooled raw values instead of within-cycle percentiles
# Diagnostic (primary analysis): proportional-hazards test (cox.zph) for the trait
# term in the equivalent unweighted Cox model.
#
# Population: adults >= min_age y at exam, eligible for mortality linkage, with
# exam-based follow-up, not pregnant, positive exam weight.
#
# Table S3 columns (headers "NHANES ..."): variable, units, participants and deaths, per-SD HR
# with CI and FDR, tail HRs and the riskier tail, non-linearity P; one row per clinical analyte
# in data S2. Trait percentiles, the unadjusted per-SD P and the risk direction are in the
# stats file only.

suppressPackageStartupMessages({   # NHANES downloads use nhanesA:: (get_nhanes(), util.cleaning.R)
  library(tidyverse)
  library(survey)
  library(survival)
})
source("util.cleaning.R")        # supp_data_rds, stats_dir, nhanes_cycle_info, get_nhanes(), get_mort()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()

# ---- Settings ----
cycles_use <- LETTERS[1:10]     # NHANES cycles: A = 1999-2000 ... J = 2017-2018
min_age    <- 20                # adults: age at examination, years
this_table <- "table S3"        # name of the table this script writes, in the stats file
s2_table   <- "data S2"         # name of the table that lists the clinical analytes, in the stats file
download_dir <- file.path(local_dir, "public_data_not_in_repo", "nhanes")   # NHANES and mortality downloads (public)
cache_dir  <- file.path(cache_root, "table_S3_NHANES")   # model fits
force_refit <- FALSE            # TRUE: refit the models even if the cached fits are current
n_cores     <- max(1, parallel::detectCores() - 1)   # traits are fitted in parallel (forked; macOS/Linux)
options(survey.lonely.psu = "adjust")   # strata with one PSU (e.g. after subsetting): centre at the grand mean
# output folders
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(download_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(stats_dir, showWarnings = FALSE, recursive = TRUE)

# Notes collected during the run, written to the stats file
run_notes <- character(0)
note <- function(...) { m <- paste0(...); message(m); run_notes <<- c(run_notes, m) }

# ---- NHANES table names per cycle (nhanes_cycle_info, util.cleaning.R) ----
cycle_info <- nhanes_cycle_info %>% filter(cycle %in% cycles_use)

# ---- Traits: data S2 phenotype -> NHANES variable (units as in NHANES) ----
# Clinical analytes measured in the dogs (CBC and chemistry panel). Magnesium,
# reticulocytes and amylase are not measured in NHANES.
traits <- tribble(
  ~phenotype,                                   ~var,       ~label,                         ~units,
  "krt_cp_globulins_value_ln_transformed",      "LBXSGB",   "globulins",                    "g/dL",
  "krt_cbc_rbc_sqrt_transformed",               "LBXRBCSI", "red blood cells",              "10^6 cells/uL",
  "krt_cbc_abs_monocytes_sqrt_transformed",     "LBDMONO",  "absolute monocytes",           "10^3 cells/uL",
  "krt_cbc_rel_monocytes_sqrt_transformed",     "LBXMOPCT", "relative monocytes",           "%",
  "krt_cbc_abs_neutrophils_sqrt_transformed",   "LBDNENO",  "absolute neutrophils",         "10^3 cells/uL",
  "krt_cbc_rel_neutrophils_sqrt_transformed",   "LBXNEPCT", "relative neutrophils",         "%",
  "krt_cp_bun_value_ln_transformed",            "LBXSBU",   "blood urea nitrogen",          "mg/dL",
  "krt_cp_alt_value_ln_transformed",            "LBXSATSI", "alanine aminotransferase",     "U/L",
  "krt_cp_potassium_value_ln_transformed",      "LBXSKSI",  "potassium",                    "mmol/L",
  "krt_cbc_hgb_sqrt_transformed",               "LBXHGB",   "hemoglobin",                   "g/dL",
  "krt_cp_bilirubin_total_value_ln_transformed","LBXSTB",   "total bilirubin",              "mg/dL",
  "krt_cbc_abs_lymphocytes_sqrt_transformed",   "LBDLYMNO", "absolute lymphocytes",         "10^3 cells/uL",
  "krt_cbc_abs_eosinophils_sqrt_transformed",   "LBDEONO",  "absolute eosinophils",         "10^3 cells/uL",
  "krt_cbc_rel_eosinophils_sqrt_transformed",   "LBXEOPCT", "relative eosinophils",         "%",
  "krt_cp_chloride_value_ln_transformed",       "LBXSCLSI", "chloride",                     "mmol/L",
  "krt_cp_cholesterol_value_ln_transformed",    "LBXSCH",   "cholesterol",                  "mg/dL",
  "krt_cbc_hct_sqrt_transformed",               "LBXHCT",   "hematocrit",                   "%",
  "krt_cbc_mchc_sqrt_transformed",              "LBXMC",    "mean corpuscular hemoglobin concentration", "g/dL",
  "krt_cbc_mch_sqrt_transformed",               "LBXMCHSI", "mean corpuscular hemoglobin",  "pg",
  "krt_cbc_plt_sqrt_transformed",               "LBXPLTSI", "platelets",                    "10^3 cells/uL",
  "krt_cp_sodium_value_ln_transformed",         "LBXSNASI", "sodium",                       "mmol/L",
  "krt_cp_total_protein_value_ln_transformed",  "LBXSTP",   "total protein",                "g/dL",
  "krt_cp_albumin_value_ln_transformed",        "LBXSAL",   "albumin",                      "g/dL",
  "krt_cp_alkp_value_ln_transformed",           "LBXSAPSI", "alkaline phosphatase",         "U/L",
  "krt_cbc_total_wbcs_sqrt_transformed",        "LBXWBCSI", "total white blood cells",      "10^3 cells/uL",
  "krt_cbc_rel_lymphocytes_sqrt_transformed",   "LBXLYPCT", "relative lymphocytes",         "%",
  "krt_cp_creatinine_value_ln_transformed",     "LBXSCR",   "creatinine",                   "mg/dL",
  "krt_cbc_mcv_sqrt_transformed",               "LBXMCVSI", "mean corpuscular volume",      "fL",
  "krt_cbc_rdw_sqrt_transformed",               "LBXRDW",   "red cell distribution width",  "%",
  "krt_cbc_mpv_sqrt_transformed",               "LBXMPSI",  "mean platelet volume",         "fL",
  "krt_cp_alb_glob_ratio_value_ln_transformed", "AGRATIO",  "albumin/globulin ratio",       "ratio",
  "krt_cp_sp_ratio_value_ln_transformed",       "NAKRATIO", "sodium/potassium ratio",       "ratio",
  "krt_cbc_pct_sqrt_transformed",               "PCT",      "plateletcrit",                 "%"
)
# derived traits (computed below; formulas in nhanes_derived_vars, util.cleaning.R)
derived_vars <- nhanes_derived_vars

# ---- Downloads (cached): get_nhanes() and get_mort() of util.cleaning.R, into download_dir ----
get_nhanes_tbl <- function(tbl) get_nhanes(tbl, download_dir)
get_mort_yrs   <- function(years) get_mort(years, download_dir)

# ---- Build the analysis data set ----
keep_cols <- function(d, cols) d[, intersect(cols, names(d)), drop = FALSE]

dat <- pmap_dfr(cycle_info, function(cycle, sddsrvyr, years, demo, cbc, biopro, bmx, smq) {
  dm <- keep_cols(get_nhanes_tbl(demo), c("SEQN","SDDSRVYR","RIDAGEYR","RIAGENDR","RIDRETH1",
                                     "RIDEXPRG","INDFMPIR","WTMEC2YR","WTMEC4YR",
                                     "SDMVPSU","SDMVSTRA"))
  bio <- get_nhanes_tbl(biopro)
  # 2001-2002 (L40_B) uses different names for three analytes: map them to the
  # names used in every other cycle (same units: U/L, mg/dL, mg/dL)
  renames <- c(LBXSAPSI = "LBDSAPSI", LBXSTB = "LBDSTB", LBXSCR = "LBDSCR")
  for (new in names(renames)) {
    old <- renames[[new]]
    if (!new %in% names(bio) && old %in% names(bio)) {
      bio[[new]] <- bio[[old]]
      note("cycle ", cycle, " (", biopro, "): used ", old, " for ", new)
    }
  }
  lab <- full_join(keep_cols(get_nhanes_tbl(cbc), c("SEQN", traits$var)),
                   keep_cols(bio,             c("SEQN", traits$var)),
                   by = "SEQN", suffix = c("", ".bio"))
  missing_vars <- setdiff(traits$var, c(names(lab), names(derived_vars)))
  if (length(missing_vars)) note("cycle ", cycle, ": not found: ", paste(missing_vars, collapse = ", "))
  bx <- keep_cols(get_nhanes_tbl(bmx), c("SEQN","BMXBMI"))
  sm <- keep_cols(get_nhanes_tbl(smq), c("SEQN","SMQ020","SMQ040"))
  mo <- get_mort_yrs(years)
  dm %>% left_join(lab, by = "SEQN") %>% left_join(bx, by = "SEQN") %>%
    left_join(sm, by = "SEQN") %>% left_join(mo, by = "SEQN") %>%
    mutate(cycle = cycle)
})

n_cyc <- nrow(cycle_info)
dat <- dat %>%
  mutate(AGRATIO  = LBXSAL / LBXSGB,                 # albumin/globulin ratio
         NAKRATIO = LBXSNASI / LBXSKSI,              # sodium/potassium ratio
         PCT      = LBXPLTSI * LBXMPSI / 10000) %>%  # plateletcrit (%); not reported by NHANES
  mutate(
    # combined MEC weight across cycles (NHANES analytic guidelines):
    # 1999-2002 use the 4-year weight x 2/n_cycles, later cycles the 2-year weight x 1/n_cycles
    # (requires cycles A and B to be included, as in the defaults)
    wt = if_else(SDDSRVYR %in% 1:2 & !is.na(WTMEC4YR), WTMEC4YR * 2 / n_cyc, WTMEC2YR / n_cyc),
    time  = PERMTH_EXM / 12,
    event = as.integer(MORTSTAT == 1),
    age = RIDAGEYR, age2 = RIDAGEYR^2,
    sex = factor(RIAGENDR, 1:2, c("male","female")),
    race = factor(RIDRETH1),
    smoke = factor(case_when(SMQ020 == 2 ~ "never",
                             SMQ020 == 1 & SMQ040 == 3 ~ "former",
                             SMQ020 == 1 & SMQ040 %in% 1:2 ~ "current"),
                   levels = c("never","former","current")),
    bmi = BMXBMI, pir = INDFMPIR
  )

# Sample flow (cumulative criteria)
f_age  <- coalesce(dat$RIDAGEYR >= min_age, FALSE)
f_elig <- f_age  & coalesce(dat$ELIGSTAT == 1, FALSE)
f_time <- f_elig & !is.na(dat$time) & !is.na(dat$event)
f_preg <- f_time & !(dat$RIDEXPRG %in% 1)
f_wt   <- f_preg & coalesce(dat$wt > 0, FALSE)
dat$analytic <- f_wt
sample_flow <- tibble(
  step = c("NHANES participants, all ages (cycles used)",
           paste0("aged >= ", min_age, " y at examination"),
           "and eligible for mortality linkage",
           "and with exam-based follow-up time",
           "and not pregnant",
           "and positive examination weight (analytic sample)",
           "deaths in analytic sample"),
  n = c(nrow(dat), sum(f_age), sum(f_elig), sum(f_time), sum(f_preg), sum(f_wt),
        sum(dat$event[f_wt])))
fu_rev <- survfit(Surv(time, 1 - event) ~ 1, data = dat[dat$analytic, ])   # reverse Kaplan-Meier
median_fu <- unname(summary(fu_rev)$table["median"])
note(sprintf("Table S3: analytic sample: %d adults, %d deaths; median follow-up %.1f y",
                sum(dat$analytic), sum(dat$event[dat$analytic]), median_fu))

# ---- Helpers ----
winsor <- function(x, p = c(0.005, 0.995)) {
  q <- quantile(x, p, na.rm = TRUE); pmin(pmax(x, q[1]), q[2])
}
int_transform <- function(x) {                     # rank-based inverse normal
  r <- rank(x, na.last = "keep", ties.method = "average")
  qnorm((r - 0.5) / sum(!is.na(x)))
}
# Harrell restricted cubic spline basis (linear term + nk-2 non-linear terms)
rcs_basis <- function(x, k) {
  nk <- length(k); nrm <- (k[nk] - k[1])^2
  out <- matrix(x, ncol = 1)
  for (j in 1:(nk - 2)) {
    tj <- pmax(x - k[j], 0)^3 -
          pmax(x - k[nk - 1], 0)^3 * (k[nk] - k[j]) / (k[nk] - k[nk - 1]) +
          pmax(x - k[nk], 0)^3 * (k[nk - 1] - k[j]) / (k[nk] - k[nk - 1])
    out <- cbind(out, tj / nrm)
  }
  colnames(out) <- paste0("s", seq_len(ncol(out)))
  out
}
fmt_ci <- function(est, se) {
  if (is.na(est) || is.na(se)) return(NA_character_)
  sprintf("%.2f (%.2f-%.2f)", exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se))
}

covars <- list(model1 = c("age", "age2", "sex", "race"),
               model2 = c("age", "age2", "sex", "race", "smoke", "bmi", "pir"))

analyses <- tribble(
  ~analysis,      ~description,                                                              ~model,   ~excl_years, ~within, ~strata_cycle,
  "primary",      "model 2 (age, age^2, sex, race/ethnicity, smoking, BMI, income-to-poverty ratio); within-cycle percentiles", "model2", 0, TRUE,  FALSE,
  "model1",       "minimal adjustment: age, age^2, sex, race/ethnicity",                    "model1", 0,           TRUE,    FALSE,
  "excl_2y",      "model 2, excluding the first 2 years of follow-up (reverse causation)", "model2", 2,           TRUE,    FALSE,
  "strata_cycle", "model 2, baseline hazard stratified by survey cycle",                   "model2", 0,           TRUE,    TRUE,
  "pooled_raw",   "model 2, pooled raw values (no within-cycle ranking; winsorized at 0.5/99.5%)", "model2", 0, FALSE, FALSE
)

des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt,
                     nest = TRUE, data = dat)

# ---- Fit one trait x analysis ----
# The cache key of the model fits includes deparse(fit_trait): any change to the code of this
# function (not its comments) refits every analysis.
fit_trait <- function(var, a) {
  if (!var %in% names(dat)) return(NULL)
  cv  <- covars[[a$model]]
  ok  <- dat$analytic & !is.na(dat[[var]]) & complete.cases(dat[, cv])
  if (a$excl_years > 0) ok <- ok & dat$time > a$excl_years
  if (sum(ok) < 500) return(NULL)
  raw    <- dat[[var]]
  pc_raw <- quantile(raw[ok], c(0.05, 0.50, 0.95))          # pooled raw values, reported only

  x <- rep(NA_real_, nrow(dat))
  if (a$within) {
    # within-cycle percentile (mid-rank / n, ties averaged), in (0, 1)
    for (cy in unique(dat$cycle[ok])) {
      i <- which(ok & dat$cycle == cy)
      x[i] <- (rank(raw[i], ties.method = "average") - 0.5) / length(i)
    }
    pc <- c("5%" = 0.05, "35%" = 0.35, "50%" = 0.50, "65%" = 0.65, "95%" = 0.95)
  } else {
    x[ok] <- winsor(raw[ok])
    pc <- quantile(x[ok], c(0.05, 0.35, 0.50, 0.65, 0.95))
  }
  # knots at the 5th/35th/65th/95th percentiles; for coarse raw values (e.g.
  # eosinophil counts recorded to 0.1) knots can coincide: fall back to 3 knots
  # (5th/50th/95th) or skip the spline
  knots <- unique(as.numeric(pc[c("5%", "35%", "65%", "95%")]))
  if (length(knots) < 4) knots <- unique(as.numeric(pc[c("5%", "50%", "95%")]))
  if (length(knots) < 3) knots <- NULL

  z <- rep(NA_real_, nrow(dat))
  z[ok] <- if (a$within) qnorm(x[ok]) else int_transform(x[ok])
  tt <- dat$time - a$excl_years

  des <- des_all
  des$variables$z  <- z
  des$variables$tt <- tt
  B <- if (!is.null(knots)) rcs_basis(x, knots) else NULL
  if (!is.null(B)) for (j in colnames(B)) des$variables[[j]] <- B[, j]
  des <- subset(des, ok)

  rhs <- paste(c(cv, if (a$strata_cycle) "strata(cycle)"), collapse = " + ")
  # (1) per SD of the inverse-normal transformed trait
  f_sd <- as.formula(paste("Surv(tt, event) ~ z +", rhs))
  f1  <- svycoxph(f_sd, design = des)
  b1  <- unname(coef(f1)["z"]); se1 <- sqrt(vcov(f1)["z", "z"])

  # (2) restricted cubic spline, tail vs median
  lo <- hi <- c(est = NA_real_, se = NA_real_); p_nonlin <- NA_real_
  if (!is.null(B)) {
    sn <- colnames(B)
    f2 <- svycoxph(as.formula(paste("Surv(tt, event) ~", paste(sn, collapse = " + "), "+", rhs)), design = des)
    bs <- coef(f2)[sn]; V <- vcov(f2)[sn, sn]
    if (anyNA(bs)) stop("spline coefficients not estimable (singular basis)")
    contrast <- function(v) {
      d <- as.numeric(rcs_basis(v, knots) - rcs_basis(pc[["50%"]], knots))
      c(est = sum(d * bs), se = sqrt(as.numeric(t(d) %*% V %*% d)))
    }
    lo <- contrast(pc[["5%"]]); hi <- contrast(pc[["95%"]])
    # regTermTest() returns p as a 1x1 matrix for svycoxph: coerce to a plain number
    p_nonlin <- tryCatch(as.numeric(regTermTest(f2, as.formula(paste("~", paste(sn[-1], collapse = " + "))),
                                                method = "Wald")$p)[1], error = function(e) NA_real_)
  }

  # proportional-hazards diagnostic (primary analysis only): cox.zph for the trait
  # term in the equivalent unweighted Cox model
  p_ph <- NA_real_
  if (a$analysis == "primary") {
    d_unw <- dat[ok, c("event", cv, "cycle")]; d_unw$tt <- tt[ok]; d_unw$z <- z[ok]
    p_ph <- tryCatch(cox.zph(coxph(f_sd, data = d_unw))$table["z", "p"], error = function(e) NA_real_)
  }

  tibble(
    var = var, analysis = a$analysis,
    n = sum(ok), deaths = sum(dat$event[ok]),
    logHR_perSD = b1, se_perSD = se1,
    HR_perSD = exp(b1), HR_perSD_CI = fmt_ci(b1, se1), p_perSD = 2 * pnorm(-abs(b1 / se1)),
    risk_direction = if_else(b1 >= 0, "higher values", "lower values"),
    logHR_p05 = lo[["est"]], logHR_p95 = hi[["est"]],
    HR_p05_vs_p50 = exp(lo[["est"]]), HR_p05_vs_p50_CI = fmt_ci(lo[["est"]], lo[["se"]]),
    HR_p95_vs_p50 = exp(hi[["est"]]), HR_p95_vs_p50_CI = fmt_ci(hi[["est"]], hi[["se"]]),
    riskier_tail = if (anyNA(c(lo[["est"]], hi[["est"]]))) NA_character_ else
                     if (lo[["est"]] > hi[["est"]]) "low (5th pct)" else "high (95th pct)",
    p_nonlinear = p_nonlin, p_PH = p_ph, n_knots = length(knots),
    value_p05 = pc_raw[["5%"]], value_p50 = pc_raw[["50%"]], value_p95 = pc_raw[["95%"]]
  )
}

# ---- Run ----
# Model fits are cached in cache_dir, one file per analysis: an analysis is reused when the
# data, traits, its settings, the covariates and the fitting code are unchanged. Notes from
# failed fits are cached with the fits, so they still reach the stats file.
res_fits <- map_dfr(seq_len(nrow(analyses)), function(k) {
  a   <- as.list(analyses[k, ])
  key <- rlang::hash(list(dat, traits, a[setdiff(names(a), "description")], covars, deparse(fit_trait)))
  f   <- file.path(cache_dir, paste0("fits_", a$analysis, ".rds"))
  hit <- if (!force_refit && file.exists(f)) readRDS(f) else NULL
  if (!is.null(hit) && identical(hit$key, key)) {
    message("model fits, ", a$analysis, ": from cache (", f, ")")
    run_notes <<- c(run_notes, hit$notes)
    return(hit$res)
  }
  message("model fits, ", a$analysis, ": fitting ", n_distinct(traits$var), " traits on ", n_cores, " cores")
  out <- parallel::mclapply(unique(traits$var), function(v) {
    tryCatch(list(res = fit_trait(v, a), note = NULL),
             error = function(e) list(res = NULL, note = paste0("fit failed: ", v, " / ", a$analysis, ": ", conditionMessage(e))))
  }, mc.cores = n_cores)
  notes <- unlist(map(out, "note"))
  for (m in notes) note(m)
  res <- bind_rows(map(out, "res"))
  saveRDS(list(key = key, res = res, notes = notes), f)
  res
})
res_all <- res_fits %>%
  group_by(analysis) %>%
  mutate(p_perSD_FDR = p.adjust(p_perSD, method = "BH")) %>%   # BH across traits (one test per NHANES variable)
  ungroup()

res_all <- traits %>% inner_join(res_all, by = "var")
primary <- res_all %>% filter(analysis == "primary")

# ---- Table S3: the primary analysis, one row per clinical analyte in data S2 ----
# Clinical analytes: paper_phenotype_category "Clinical analytes" in data S2
analytes <- readRDS(supp_data_rds)$raw_S2_ALL_PHENOS %>%
  filter(paper_phenotype_category == "Clinical analytes") %>%
  select(phenotype, plot_label) %>% distinct()
if (nrow(analytes) == 0) stop("no clinical analytes found in data S2 (raw_S2_ALL_PHENOS)")
nh <- primary %>%
  transmute(phenotype,
            NHANES_variable      = if_else(var %in% names(derived_vars), unname(derived_vars[var]), var),
            NHANES_units         = units,
            NHANES_n             = n,
            NHANES_deaths        = deaths,
            NHANES_HR_per_SD     = HR_perSD_CI,
            NHANES_P_per_SD_FDR  = signif(p_perSD_FDR, 2),
            NHANES_HR_5th_vs_median  = HR_p05_vs_p50_CI,
            NHANES_HR_95th_vs_median = HR_p95_vs_p50_CI,
            NHANES_riskier_tail  = riskier_tail,
            NHANES_P_nonlinear   = signif(p_nonlinear, 2))

out <- analytes %>%
  left_join(nh, by = "phenotype") %>%
  rename_with(~ gsub("_", " ", .x), starts_with("NHANES_"))   # headers as published: "NHANES HR per SD" etc.
write_supp_table(out, "table_S3_NHANES")
not_in_s2 <- setdiff(nh$phenotype, analytes$phenotype)
no_nhanes <- analytes$phenotype[!analytes$phenotype %in% nh$phenotype]
nhanes_note <- c(sprintf("%s written to %s: %d rows, %d with NHANES results", this_table, supp_out_dir,
                         nrow(out), sum(!is.na(out[["NHANES HR per SD"]]))),
                 paste0("NHANES traits not among the ", s2_table, " clinical analytes (results only in this file): ",
                        if (length(not_in_s2)) paste(not_in_s2, collapse = ", ") else "none"),
                 paste0("clinical analytes without NHANES results (left blank): ",
                        if (length(no_nhanes)) paste(no_nhanes, collapse = ", ") else "none"))
message(paste(nhanes_note, collapse = "\n"))

# Comparison with the published table S3 (this script writes its stats file itself, so the
# result line is caught here and added to it)
cmp_msgs <- character(0)
cmp <- withCallingHandlers(
  compare_to_published(out, "raw_S3_NHANES", "table S3", keys = "phenotype"),
  message = function(m) { cmp_msgs <<- c(cmp_msgs, trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
message(paste(cmp_msgs, collapse = "\n"))
nhanes_note <- c(nhanes_note, cmp_msgs,
                 if (!is.null(cmp) && any(cmp$differences > 0)) capture.output(print(cmp[cmp$differences > 0, ], row.names = FALSE)))

# ---- Stats file ----
tbl_lines <- function(df) capture.output(print(as.data.frame(df), row.names = FALSE, right = FALSE))
fmt_p <- function(p) ifelse(is.na(p), "NA", formatC(p, format = "g", digits = 2))

primary_tbl <- primary %>%
  transmute(trait = label, n, deaths,
            `HR per SD (95% CI)` = HR_perSD_CI, P = fmt_p(p_perSD), `P (FDR)` = fmt_p(p_perSD_FDR),
            `risk direction` = risk_direction,
            `HR 5th vs median` = HR_p05_vs_p50_CI, `HR 95th vs median` = HR_p95_vs_p50_CI,
            `riskier tail` = riskier_tail, `P non-linear` = fmt_p(p_nonlinear),
            `P PH test` = fmt_p(p_PH), knots = n_knots)
values_tbl <- primary %>%
  transmute(trait = label, units, `5th pct` = signif(value_p05, 3),
            median = signif(value_p50, 3), `95th pct` = signif(value_p95, 3),
            `NHANES variable` = if_else(var %in% names(derived_vars), unname(derived_vars[var]), var))

sens_sections <- map(setdiff(analyses$analysis, "primary"), function(an) {
  s <- res_all %>% filter(analysis == an)
  cmp <- primary %>% select(phenotype, b0 = logHR_perSD, lo0 = logHR_p05, hi0 = logHR_p95, tail0 = riskier_tail) %>%
    inner_join(s %>% select(phenotype, label, logHR_perSD, logHR_p05, logHR_p95, riskier_tail), by = "phenotype") %>%
    distinct(label, .keep_all = TRUE)
  dir_chg  <- sign(cmp$b0) != sign(cmp$logHR_perSD)
  tail_chg <- which(cmp$tail0 != cmp$riskier_tail)
  summ <- c(
    sprintf("traits compared with the primary analysis: %d", nrow(cmp)),
    sprintf("per-SD HR changes direction: %d%s", sum(dir_chg),
            if (any(dir_chg)) paste0(" (", paste(cmp$label[dir_chg], collapse = ", "), ")") else ""),
    sprintf("riskier tail changes: %d%s", length(tail_chg),
            if (length(tail_chg)) paste0(" (", paste(cmp$label[tail_chg], collapse = ", "), ")") else ""),
    sprintf("median |change| in per-SD log HR: %.3f (max %.3f)",
            median(abs(cmp$logHR_perSD - cmp$b0)), max(abs(cmp$logHR_perSD - cmp$b0))),
    sprintf("median |change| in riskier-tail log HR: %.3f",
            median(abs(pmax(cmp$logHR_p05, cmp$logHR_p95) - pmax(cmp$lo0, cmp$hi0)), na.rm = TRUE)))
  tb <- s %>% transmute(trait = label, n, deaths, `HR per SD (95% CI)` = HR_perSD_CI, P = fmt_p(p_perSD),
                        `HR 5th vs median` = HR_p05_vs_p50_CI, `HR 95th vs median` = HR_p95_vs_p50_CI,
                        `riskier tail` = riskier_tail)
  c("", strrep("-", 78),
    paste0("SENSITIVITY ANALYSIS: ", an),
    paste0("  ", analyses$description[analyses$analysis == an]),
    strrep("-", 78), paste0("  ", summ), "", tbl_lines(tb))
})

stats_lines <- c(
  strrep("=", 78),
  "Human all-cause mortality hazard ratios for blood traits (NHANES)",
  "Supplementary statistics, written by make.table_S3_NHANES.R",
  paste0("Run: ", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  strrep("=", 78), "",
  "DATA",
  paste0("  NHANES cycles: ", paste(gsub("_", "-", cycle_info$years), collapse = ", ")),
  "  Mortality: NCHS 2019 public-use linked mortality files (follow-up through 31 Dec 2019)",
  sprintf("  Median follow-up (reverse Kaplan-Meier): %.1f years", median_fu),
  "",
  "SAMPLE FLOW",
  paste0("  ", tbl_lines(sample_flow)),
  "  Trait-level n is smaller: participants also need the trait value and all model covariates.",
  "",
  "METHODS SUMMARY",
  "  Traits ranked within survey cycle (mid-rank / n); per-SD HR per SD of the inverse-normal",
  "  transformed within-cycle percentile; tail HRs from a restricted cubic spline of the",
  "  within-cycle percentile (knots 5/35/65/95th), 5th and 95th percentile vs median.",
  "  Survey-weighted Cox models (combined MEC weights, strata, PSU). P (FDR): Benjamini-Hochberg",
  "  across traits within each analysis. P PH test: cox.zph for the trait term in the equivalent",
  "  unweighted Cox model (primary analysis).",
  "",
  strrep("-", 78),
  paste0("PRIMARY ANALYSIS (as in ", this_table, ")"),
  paste0("  ", analyses$description[analyses$analysis == "primary"]),
  strrep("-", 78),
  tbl_lines(primary_tbl),
  "",
  "Trait values at the percentiles used (pooled raw values, primary-analysis sample)",
  tbl_lines(values_tbl),
  unlist(sens_sections),
  "",
  strrep("-", 78),
  toupper(this_table),
  paste0("  ", nhanes_note),
  "",
  strrep("-", 78),
  "DATA NOTES AND RUN MESSAGES",
  "  Magnesium is not measured in the routine NHANES panels and was not analyzed.",
  "  Percentiles and ranks are unweighted; NHANES top-codes age (85 y in 1999-2006, 80 y from 2007).",
  if (length(run_notes)) paste0("  ", run_notes) else "  (none)"
)
f_stats <- file.path(stats_dir, "make.table_S3_NHANES.stats.txt")
writeLines(stats_lines, f_stats)
message("stats written to ", f_stats)
