# run.STATS_REPORTED_IN_TEXT.R
# Statistics reported in the main text or supplementary text that are not in any supplementary
# table or data file:
#   1. Spearman correlation, across blood traits, of the breed-level effect (breed lifespan or
#      breed weight; data S11) with the mortality hazard ratio from Cox models with and without
#      the dog's own weight, and with adjustment for ancestry-predicted trait level and lifespan,
#      after removing differences between trait categories
#   2. NHANES sensitivity analyses of the human mortality hazard ratios (table S3 holds the
#      primary analysis only)
#   3. Timing of blood draws in the clinical analyte mortality data: time from the last draw to
#      death, and follow-up after the first draw
#
# Produces: no figure or table; the statistics above, in the stats log
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S11; table S3 for the NHANES variable of each
#             clinical analyte);
#           caches/COX_ANCESTRY_ADJUSTED/cox_noweight.tsv, cox_ancestry_all_traits.tsv
#             (made by run.COX_ANCESTRY_ADJUSTED.R);
#           ../figure_input_data/longitudinal_ldat.rds (longitudinalData2.addingCBC_chem_data5);
#           ../public_data_not_in_repo/nhanes/ (NHANES tables <table>.rds and NCHS linked
#             mortality files NHANES_<years>_MORT_2019_PUBLIC.dat). This script downloads them there
#             on its first run (get_nhanes(), get_mort() in util.cleaning.R): NHANES 1999-2018 from
#             the CDC (https://wwwn.cdc.gov/nchs/nhanes/, nhanesA package) and the NCHS 2019 linked
#             mortality files (https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/)
# Writes:   ../public_data_not_in_repo/nhanes/ (the public downloads above, only of files not already there);
#           ../figures_stats/run.STATS_REPORTED_IN_TEXT.stats.txt (one line per reported result),
#           ../figures_stats/run.STATS_REPORTED_IN_TEXT.tests.tsv (full statistics of every test
#             and model)
# Run after: run.COX_ANCESTRY_ADJUSTED.R (its caches).
#
# The NHANES models (5 analyses x 33 analytes, two survey-weighted Cox models each) are fitted in
# parallel.

suppressPackageStartupMessages({
  library(tidyverse)
  library(survey)
  library(survival)
})
source("util.cleaning.R")
stats_begin("run.STATS_REPORTED_IN_TEXT")

# ---- Settings ----
nhanes_dir <- file.path(local_dir, "public_data_not_in_repo", "nhanes")   # NHANES downloads (public; see util.cleaning.R)
cycles_use <- LETTERS[1:10]     # NHANES cycles: A = 1999-2000 ... J = 2017-2018
min_age    <- 20                # adults: age at examination, years
min_n_fit  <- 500               # an analyte is fitted in an analysis only with at least this many participants
n_nhanes_traits <- 33           # clinical analytes with an NHANES variable in table S3
winsor_p   <- c(0.005, 0.995)   # pooled_raw analysis: raw values winsorized at these quantiles
n_cores    <- max(1, parallel::detectCores() - 1)   # traits are fitted in parallel (forked; macOS/Linux)
options(survey.lonely.psu = "adjust")   # strata with a single PSU (survey package)

# ---- Load data ----
dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment

# P values in the log as plain numbers, 2 significant digits (replaces util.cleaning.R's fmt_p here)
fmt_p <- function(p) format(signif(p, 2), scientific = FALSE, drop0trailing = TRUE)


# ---- 1. Breed-level effects vs mortality hazard ratios ----
# With and without the dog's own weight, and with ancestry adjustment.
# Per-trait Cox models refitted by run.COX_ANCESTRY_ADJUSTED.R in the same dogs: without the
# dog's own weight (z_nowt); with it (z_none); and with it plus ancestry-predicted trait level and
# lifespan (z_both). Breed effects are the z scores of data S11 (breed lifespan and breed weight).
# Each correlation is the Spearman correlation of residuals from z ~ trait category, so that
# differences between categories (clinical analytes, plasma metabolites) do not drive it.
stat_message("== Main text and supplementary text: mortality hazard ratios without the dog's own weight, ",
             "and with ancestry adjustment, vs breed effects ==")

cox_all  <- read_tsv(file.path(cox_ancestry_dir, "cox_ancestry_all_traits.tsv"), show_col_types = FALSE)
cox_nowt <- read_tsv(file.path(cox_ancestry_dir, "cox_noweight.tsv"), show_col_types = FALSE)
breed_z  <- raw_S11_COMBINED %>% filter(Effect %in% c("lifespan", "breed.weight.kg")) %>%
  select(phenotype, Effect, z_lm) %>%
  pivot_wider(names_from = Effect, values_from = z_lm) %>%
  rename(z_breed_lifespan = lifespan, z_breed_weight = breed.weight.kg)
cz <- cox_all %>% select(phenotype, paper_phenotype_category, z_none, z_both) %>%
  inner_join(breed_z %>% filter(!is.na(z_breed_lifespan)), by = "phenotype")

# Spearman correlation of zc and zb after removing trait category; the column names are written
# into the call, so they label the row of the .tests.tsv table
cor_by_category <- function(d, zc, zb, label) {
  d <- d %>% drop_na(all_of(c(zc, zb)), paper_phenotype_category)
  rc <- paste0(zc, "_resid"); rb <- paste0(zb, "_resid")
  d[[rc]] <- stats_quiet(resid(lm(d[[zc]] ~ d$paper_phenotype_category)))
  d[[rb]] <- stats_quiet(resid(lm(d[[zb]] ~ d$paper_phenotype_category)))
  ct <- eval(bquote(cor.test(.(as.name(rc)), .(as.name(rb)), method = "spearman", exact = FALSE)), d)
  stat_message(sprintf("%s: Spearman rho = %.2f, p = %s (n = %d traits)",
                       label, unname(ct$estimate), fmt_p(ct$p.value), nrow(d)))
}

# Without the dog's own weight: traits with both breed effects and a no-weight model
cz_nowt <- cz %>% inner_join(cox_nowt %>% select(phenotype, z_nowt), by = "phenotype") %>%
  drop_na(z_breed_weight)
cor_by_category(cz_nowt, "z_nowt", "z_breed_lifespan",
                "Main text: breed lifespan effect vs mortality hazard ratio without the dog's own weight, accounting for trait type")
cor_by_category(cz_nowt, "z_nowt", "z_breed_weight",
                "Supplementary text: breed weight effect vs mortality hazard ratio without the dog's own weight, accounting for trait type")

# With the dog's own weight: the data S10 models (all dogs in the mortality analysis), as signed z
# scores (z_cox in data S11), not the refits on the dogs with ancestry covariates
cz_s10 <- cz %>% inner_join(raw_S11_COMBINED %>% distinct(phenotype, z_s10 = as.numeric(z_cox)), by = "phenotype")
# (the breed lifespan correlation with these models is calculated for Fig. 5F, in
# plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R)
cor_by_category(cz_s10, "z_s10", "z_breed_weight",
                "Supplementary text: breed weight effect vs mortality hazard ratio with the dog's own weight (data S10), accounting for trait type")
# Ancestry-adjusted (fig. S10B): the refits on the dogs with ancestry covariates
cor_by_category(cz, "z_none", "z_breed_lifespan",
                "Fig. S10B comparison: breed lifespan effect vs mortality hazard ratio without ancestry adjustment, same dogs as the adjusted model")
cor_by_category(cz, "z_both", "z_breed_lifespan",
                "Main text: breed lifespan effect vs mortality hazard ratio adjusted for ancestry-predicted trait level and lifespan (fig. S10B)")


# ---- 2. NHANES: sensitivity analyses of the human mortality hazard ratios ----
# Same data, traits and models as table S3: survey-weighted Cox models of all-cause mortality,
# NHANES 1999-2018 with the NCHS 2019 linked mortality files. Each sensitivity analysis is
# compared with the primary analysis (table S3).
stat_message("== Supplementary Methods: NHANES sensitivity analyses of human mortality hazard ratios ==")

cycle_info <- nhanes_cycle_info %>% filter(cycle %in% cycles_use)   # table names: util.cleaning.R

# Clinical analytes measured in the dogs (data S2 phenotype) and the NHANES variable for each,
# from table S3 (raw_S3_NHANES). Analytes not measured in NHANES (no NHANES variable) are left
# out. Derived traits are given in table S3 as their formula; they are computed below under the
# names of nhanes_derived_vars (util.cleaning.R).
traits <- raw_S3_NHANES %>%
  filter(!is.na(NHANES_variable)) %>%
  transmute(phenotype, label = plot_label,
            var = if_else(NHANES_variable %in% nhanes_derived_vars,
                          names(nhanes_derived_vars)[match(NHANES_variable, nhanes_derived_vars)],
                          NHANES_variable))
stopifnot("table S3 must give an NHANES variable for each of the 33 clinical analytes" =
            nrow(traits) == n_nhanes_traits && !anyDuplicated(traits$phenotype) && !anyDuplicated(traits$var),
          "table S3 NHANES variables must be NHANES variable names or a formula in nhanes_derived_vars" =
            all(grepl("^[A-Z0-9]+$", traits$var)))

# NHANES tables and linked mortality files: downloaded on the first run (util.cleaning.R)
read_mort   <- function(years) get_mort(years, nhanes_dir)
read_nhanes <- function(tbl) get_nhanes(tbl, nhanes_dir)
keep_cols   <- function(d, cols) d[, intersect(cols, names(d)), drop = FALSE]

# One row per participant: demographics, laboratory values, BMI, smoking, mortality
nh <- pmap_dfr(cycle_info, function(cycle, sddsrvyr, years, demo, cbc, biopro, bmx, smq) {
  dm <- keep_cols(read_nhanes(demo), c("SEQN","SDDSRVYR","RIDAGEYR","RIAGENDR","RIDRETH1",
                                      "RIDEXPRG","INDFMPIR","WTMEC2YR","WTMEC4YR",
                                      "SDMVPSU","SDMVSTRA"))
  bio <- read_nhanes(biopro)
  # 2001-2002 (L40_B) names three analytes differently: use the names of every other cycle
  # (same units: U/L, mg/dL, mg/dL)
  renames <- c(LBXSAPSI = "LBDSAPSI", LBXSTB = "LBDSTB", LBXSCR = "LBDSCR")
  for (new in names(renames)) {
    old <- renames[[new]]
    if (!new %in% names(bio) && old %in% names(bio)) bio[[new]] <- bio[[old]]
  }
  lab <- full_join(keep_cols(read_nhanes(cbc), c("SEQN", traits$var)),
                   keep_cols(bio,              c("SEQN", traits$var)),
                   by = "SEQN", suffix = c("", ".bio"))
  bx <- keep_cols(read_nhanes(bmx), c("SEQN","BMXBMI"))
  sm <- keep_cols(read_nhanes(smq), c("SEQN","SMQ020","SMQ040"))
  mo <- read_mort(years)
  dm %>% left_join(lab, by = "SEQN") %>% left_join(bx, by = "SEQN") %>%
    left_join(sm, by = "SEQN") %>% left_join(mo, by = "SEQN") %>%
    mutate(cycle = cycle)
})

n_cyc <- nrow(cycle_info)
nh <- nh %>%
  mutate(AGRATIO  = LBXSAL / LBXSGB,                 # albumin/globulin ratio
         NAKRATIO = LBXSNASI / LBXSKSI,              # sodium/potassium ratio
         PCT      = LBXPLTSI * LBXMPSI / 10000) %>%  # plateletcrit (%) = platelets (10^3/uL) x MPV (fL) / 10^4
  mutate(
    # combined MEC weight across cycles (NHANES analytic guidelines): 1999-2002 use the 4-year
    # weight x 2/n_cycles, later cycles the 2-year weight x 1/n_cycles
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

# Analytic sample: adults, eligible for mortality linkage, with exam-based follow-up, not
# pregnant, positive examination weight
nh$analytic <- coalesce(nh$RIDAGEYR >= min_age, FALSE) & coalesce(nh$ELIGSTAT == 1, FALSE) &
  !is.na(nh$time) & !is.na(nh$event) & !(nh$RIDEXPRG %in% 1) & coalesce(nh$wt > 0, FALSE)
stat_message(sprintf("Supplementary Methods: NHANES analytic sample (adults aged >= %d, eligible for mortality linkage, with exam-based follow-up, not pregnant, positive examination weight): %d participants, %d deaths",
                     min_age, sum(nh$analytic), sum(nh$event[nh$analytic])))

winsor <- function(x, p = winsor_p) {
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

des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt, nest = TRUE, data = nh)

# One trait x analysis: (1) HR per SD of the inverse-normal transformed within-cycle percentile;
# (2) restricted cubic spline of the within-cycle percentile (knots at the 5th, 35th, 65th and
# 95th percentiles), HR at the 5th and 95th percentile vs the median, and a Wald test of
# non-linearity. In the pooled_raw analysis the winsorized raw value takes the place of the
# within-cycle percentile (rank-based inverse normal transform for (1); knots and contrasts at
# its 5th to 95th percentiles for (2)).
fit_trait <- function(var, a) {
  if (!var %in% names(nh)) return(NULL)
  cv  <- covars[[a$model]]
  ok  <- nh$analytic & !is.na(nh[[var]]) & complete.cases(nh[, cv])
  if (a$excl_years > 0) ok <- ok & nh$time > a$excl_years
  if (sum(ok) < min_n_fit) return(NULL)
  raw <- nh[[var]]

  x <- rep(NA_real_, nrow(nh))
  if (a$within) {
    # within-cycle percentile (mid-rank / n, ties averaged), in (0, 1)
    for (cy in unique(nh$cycle[ok])) {
      i <- which(ok & nh$cycle == cy)
      x[i] <- (rank(raw[i], ties.method = "average") - 0.5) / length(i)
    }
    pc <- c("5%" = 0.05, "35%" = 0.35, "50%" = 0.50, "65%" = 0.65, "95%" = 0.95)
  } else {
    x[ok] <- winsor(raw[ok])
    pc <- quantile(x[ok], c(0.05, 0.35, 0.50, 0.65, 0.95))
  }
  # coarse raw values (e.g. eosinophil counts recorded to 0.1) can give coinciding knots:
  # then 3 knots (5th/50th/95th), or no spline
  knots <- unique(as.numeric(pc[c("5%", "35%", "65%", "95%")]))
  if (length(knots) < 4) knots <- unique(as.numeric(pc[c("5%", "50%", "95%")]))
  if (length(knots) < 3) knots <- NULL

  z <- rep(NA_real_, nrow(nh))
  z[ok] <- if (a$within) qnorm(x[ok]) else int_transform(x[ok])
  tt <- nh$time - a$excl_years

  des <- des_all
  des$variables$z  <- z
  des$variables$tt <- tt
  B <- if (!is.null(knots)) rcs_basis(x, knots) else NULL
  if (!is.null(B)) for (j in colnames(B)) des$variables[[j]] <- B[, j]
  des <- subset(des, ok)

  rhs <- paste(c(cv, if (a$strata_cycle) "strata(cycle)"), collapse = " + ")
  f_sd <- as.formula(paste("Surv(tt, event) ~ z +", rhs))
  f1  <- svycoxph(f_sd, design = des)
  b1  <- unname(coef(f1)["z"]); se1 <- sqrt(vcov(f1)["z", "z"])

  lo <- hi <- c(est = NA_real_, se = NA_real_)
  nonlin <- list(chisq = NA_real_, df = NA_real_, p = NA_real_)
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
    # regTermTest() returns its statistics as 1x1 matrices for svycoxph: coerce to numbers
    nonlin <- tryCatch({
      rt <- regTermTest(f2, as.formula(paste("~", paste(sn[-1], collapse = " + "))), method = "Wald")
      list(chisq = as.numeric(rt$chisq)[1], df = as.numeric(rt$df)[1], p = as.numeric(rt$p)[1])
    }, error = function(e) nonlin)
  }

  ci <- function(est, se, side) exp(est + side * qnorm(0.975) * se)
  tibble(
    var = var, analysis = a$analysis, method = "survey::svycoxph (MEC weights, strata, PSU); Wald z",
    n = sum(ok), deaths = sum(nh$event[ok]),
    logHR_perSD = b1, se_perSD = se1, z_perSD = b1 / se1,
    HR_perSD = exp(b1), HR_perSD_conf.low = ci(b1, se1, -1), HR_perSD_conf.high = ci(b1, se1, 1),
    p_perSD = 2 * pnorm(-abs(b1 / se1)),
    logHR_p05 = lo[["est"]], se_p05 = lo[["se"]], HR_p05_vs_p50 = exp(lo[["est"]]),
    HR_p05_conf.low = ci(lo[["est"]], lo[["se"]], -1), HR_p05_conf.high = ci(lo[["est"]], lo[["se"]], 1),
    p_p05 = 2 * pnorm(-abs(lo[["est"]] / lo[["se"]])),
    logHR_p95 = hi[["est"]], se_p95 = hi[["se"]], HR_p95_vs_p50 = exp(hi[["est"]]),
    HR_p95_conf.low = ci(hi[["est"]], hi[["se"]], -1), HR_p95_conf.high = ci(hi[["est"]], hi[["se"]], 1),
    p_p95 = 2 * pnorm(-abs(hi[["est"]] / hi[["se"]])),
    riskier_tail = if (anyNA(c(lo[["est"]], hi[["est"]]))) NA_character_ else
                     if (lo[["est"]] > hi[["est"]]) "low (5th pct)" else "high (95th pct)",
    nonlinear_chisq = nonlin$chisq, nonlinear_df = nonlin$df, p_nonlinear = nonlin$p,
    n_knots = length(knots)
  )
}

res_all <- map_dfr(seq_len(nrow(analyses)), function(k) {
  a <- as.list(analyses[k, ])
  message("NHANES ", a$analysis, ": fitting ", n_distinct(traits$var), " analytes on ", n_cores, " cores")
  out <- parallel::mclapply(unique(traits$var), function(v) {
    tryCatch(list(res = fit_trait(v, a), err = NULL),
             error = function(e) list(res = NULL, err = paste0(v, " / ", a$analysis, ": ", conditionMessage(e))))
  }, mc.cores = n_cores)
  errs <- unlist(map(out, "err"))
  if (length(errs)) stat_message("NHANES fit failed: ", paste(errs, collapse = "; "))
  bind_rows(map(out, "res"))
}) %>%
  group_by(analysis) %>%
  mutate(p_perSD_FDR = p.adjust(p_perSD, method = "BH")) %>%   # BH across analytes within each analysis
  ungroup()
res_all <- traits %>% inner_join(res_all, by = "var") %>%
  left_join(analyses %>% select(analysis, description), by = "analysis")

# Full statistics of every analyte in every analysis -> .tests.tsv
for (an in analyses$analysis)
  stat_note(paste0("NHANES ", an, ": ", analyses$description[analyses$analysis == an]),
            res_all %>% filter(analysis == an) %>% select(analysis, description, phenotype, label, var, everything()),
            to = "tests")

primary <- res_all %>% filter(analysis == "primary")
fmt_hr <- function(hr, lo, hi) sprintf("%.2f (95%% CI %.2f to %.2f)", hr, lo, hi)
bun_line <- function(s) sprintf("blood urea nitrogen HR 5th vs median %s, 95th vs median %s, riskier tail %s (n = %d, %d deaths)",
                                fmt_hr(s$HR_p05_vs_p50, s$HR_p05_conf.low, s$HR_p05_conf.high),
                                fmt_hr(s$HR_p95_vs_p50, s$HR_p95_conf.low, s$HR_p95_conf.high),
                                s$riskier_tail, s$n, s$deaths)
if (nrow(primary) > 0)
  stat_message(sprintf("Supplementary Methods: NHANES primary analysis (table S3), participants with the analyte and all covariates: %d to %d (%d to %d deaths; %d analytes)",
                       min(primary$n), max(primary$n), min(primary$deaths), max(primary$deaths), nrow(primary)))
stat_message("Supplementary Methods: NHANES primary analysis (table S3): ",
             bun_line(primary %>% filter(var == "LBXSBU")))

# Each sensitivity analysis against the primary analysis: per-SD log HR and the riskier tail
for (an in setdiff(analyses$analysis, "primary")) {
  s <- res_all %>% filter(analysis == an)
  cmp <- primary %>% select(phenotype, b0 = logHR_perSD, lo0 = logHR_p05, hi0 = logHR_p95, tail0 = riskier_tail) %>%
    inner_join(s %>% select(phenotype, label, logHR_perSD, logHR_p05, logHR_p95, riskier_tail), by = "phenotype") %>%
    distinct(label, .keep_all = TRUE)
  dir_chg  <- sign(cmp$b0) != sign(cmp$logHR_perSD)
  tail_chg <- which(cmp$tail0 != cmp$riskier_tail)
  chg      <- abs(cmp$logHR_perSD - cmp$b0)
  tail_d   <- abs(pmax(cmp$logHR_p05, cmp$logHR_p95) - pmax(cmp$lo0, cmp$hi0))
  stat_message(sprintf(paste0("Supplementary Methods: NHANES %s (%s): per-SD log HR vs primary, median |change| %.3f ",
                              "(max %.3f); direction changes %d%s; riskier tail changes %d%s; median |change| in ",
                              "riskier-tail log HR %.3f (n = %d analytes; %d to %d participants, %d to %d deaths)"),
                       an, analyses$description[analyses$analysis == an], median(chg), max(chg),
                       sum(dir_chg), if (any(dir_chg)) paste0(" (", paste(cmp$label[dir_chg], collapse = ", "), ")") else "",
                       length(tail_chg), if (length(tail_chg)) paste0(" (", paste(cmp$label[tail_chg], collapse = ", "), ")") else "",
                       median(tail_d, na.rm = TRUE), nrow(cmp), min(s$n), max(s$n), min(s$deaths), max(s$deaths)))
  stat_message("  ", an, ": ", bun_line(s %>% filter(var == "LBXSBU")))
  stat_note(paste0("NHANES ", an, " vs primary: change in per-SD log HR and riskier tail, per analyte"),
            cmp %>% transmute(analysis = an, label, logHR_perSD_primary = b0, logHR_perSD = logHR_perSD,
                              abs_change_logHR_perSD = chg, riskier_tail_primary = tail0, riskier_tail,
                              abs_change_riskier_tail_logHR = tail_d),
            to = "tests")
}


# ---- 3. Timing of blood draws (clinical analyte mortality data) ----
stat_message("== Main text: timing of blood draws in the clinical analyte mortality data ==")

# ldat: one row per dog and blood-draw interval, time in years since the first draw. A dog's
# final row starts at its last draw and, for dogs that died, ends at death; `death` is "Dead"
# only on that row.
ldat <- as_tibble(load_ldat_rds("longitudinalData2.addingCBC_chem_data5"))
stopifnot(all(c("dog_id", "tstart", "tstop", "death") %in% names(ldat)))
dead_ids  <- ldat %>% filter(death == "Dead") %>% distinct(dog_id) %>% pull(dog_id)
last_draw <- ldat %>% group_by(dog_id) %>% filter(tstop == max(tstop)) %>% ungroup()

gap <- last_draw %>% filter(dog_id %in% dead_ids) %>% mutate(gap = tstop - tstart) %>% pull(gap)  # last draw to death
fu  <- ldat %>% group_by(dog_id) %>% summarise(fu = max(tstop), .groups = "drop") %>% pull(fu)      # follow-up after first draw

describe <- function(v, what) tibble(measure = what, units = "years", n_dogs = length(v),
                                     median = median(v), q25 = unname(quantile(v, 0.25)),
                                     q75 = unname(quantile(v, 0.75)), min = min(v), max = max(v))
timing <- bind_rows(describe(gap, "time from last blood draw to death (dogs that died)"),
                    describe(fu,  "follow-up after the first blood draw (all dogs)"))
stat_note("Blood-draw timing, clinical analyte mortality data", timing, to = "tests")

stat_message(sprintf("Main text: last blood draw a median of %.1f years before death (IQR %.1f to %.1f, range %.1f to %.1f; n = %d dogs that died)",
                     timing$median[1], timing$q25[1], timing$q75[1], timing$min[1], timing$max[1], timing$n_dogs[1]))
stat_message(sprintf("Main text: follow-up after the first blood draw up to %.1f years (median %.1f, IQR %.1f to %.1f, range %.1f to %.1f; n = %d dogs, %d died)",
                     timing$max[2], timing$median[2], timing$q25[2], timing$q75[2], timing$min[2], timing$max[2],
                     timing$n_dogs[2], length(dead_ids)))

stats_end()
