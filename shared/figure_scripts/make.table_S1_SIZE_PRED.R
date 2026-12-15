# make.table_S1_SIZE_PRED.R
# Body weight predicted from breed ancestry vs measured body weight, in adult single-breed,
# mixed-breed and complex mixed-breed dogs.
#
# Builds on: data S12 (breed standard weights), data S14 (sequenced dogs) and data S15 (breed
#   ancestry), read from the published tables in ../figure_input_data/DAP_supp_data.rds. Every
#   column of table S1 is made here.
#
# Produces: table S1
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S12, S14, S15; table S1 for the comparison)
# Writes:   ../supp_tables_reproduced/table_S1_SIZE_PRED.tsv;
#           ../figures_stats/make.table_S1_SIZE_PRED.stats.txt (the table, the R² differences,
#           body weight relative to the breed standard, and the comparison with the published table S1)
# Run after: nothing
#
# Predicted weight: for mixed-breed dogs, the sum over breeds of ancestry fraction x breed standard
# weight (data S12, breed.weight.kg), with ancestry fractions rescaled to sum to 1 over breeds that
# have a standard weight; for single-breed dogs, the standard weight of their standardized breed
# (single-breed dogs whose breed has no standard weight are left out).
# Model (per set): measured weight ~ predicted weight + sex status (sex and sterilization status
# combined: female intact/spayed, male intact/neutered) + age. All dogs are adults, so age changes
# R² by < 0.01 in every set; it is included for consistency with the other analyses.
#   - R² is the fit of the whole model
#   - P for predicted weight: Freedman–Lane permutation test
#   - Differences in R² between sets: bootstrap 95% CI (percentile) and two-sided bootstrap P
# Sets: single-breed, mixed-breed, complex mixes (<= complex_max ancestry from any one breed).
# Dogs older than min_adult_age with weight, sex and sterilization status are used; mixed-breed
# dogs without ancestry estimates and dogs without an enrollment age are left out.

suppressPackageStartupMessages(library(dplyr))
source("util.cleaning.R")        # standardize_breed_names(), drop_excluded_dogs(), dog_ancestry()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()

# ---- Settings ----
min_adult_age <- 2        # adults only (older than 2 years)
complex_max   <- 0.4      # complex mix: no more than 40% from any one breed
n_perm        <- 100000   # Freedman–Lane permutations (seed: the set's position in `sets`)
n_boot        <- 10000    # bootstrap replicates for R² differences
boot_seed     <- 42       # seed for the bootstrap
min_breed_n   <- 25       # weight relative to breed standard: breeds with at least this many dogs
dev_band      <- 0.15     # "within the standard": within 15% of the breed standard weight
out_txt <- file.path(stats_dir, "make.table_S1_SIZE_PRED.stats.txt")   # stats log (written with sink())

# ---- Data ----
dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))
drop_excluded_dogs()   # removes exclude_dog_ids (no enrollment age) from data S14 and S15
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

breed_wt <- standardize_breed_names(raw_S12_BREED_PHENOS, breed) %>%
  transmute(breed, breed_wt = as.numeric(breed.weight.kg)) %>%
  filter(!is.na(breed_wt)) %>%
  distinct(breed, .keep_all = TRUE)

# Ancestry estimates (integer ids, as in data S14), used for mixed-breed dogs; single-breed dogs use
# their breed's standard weight below
anc <- dog_ancestry() %>%
  transmute(dog_id = as.integer(dog_id), breed, pct)

# Ancestry-predicted weight, rescaled over breeds with a standard weight
pred_anc <- anc %>%
  inner_join(breed_wt, by = "breed") %>%
  group_by(dog_id) %>%
  summarize(pred_anc = sum(pct * breed_wt) / sum(pct), .groups = "drop")

dogs <- standardize_breed_names(raw_S14_SEQ_DOGS, standardized_breed) %>%
  transmute(
    dog_id,
    single_breed = as.logical(single_breed),
    age          = as.numeric(Estimated_Age_Years_at_HLES),
    weight       = as.numeric(weight_kg),
    sex,
    sterilization_status,
    max_anc      = as.numeric(max_percent_ancestry),
    breed        = standardized_breed
  ) %>%
  # mixed-breed dogs without ancestry estimates are left out of breed analyses
  filter(single_breed | !is.na(max_anc)) %>%
  filter(age > min_adult_age, !is.na(weight), !is.na(sex), !is.na(sterilization_status)) %>%
  left_join(breed_wt, by = "breed") %>%
  left_join(pred_anc, by = "dog_id") %>%
  mutate(
    # single-breed dogs: the standard weight of their breed (NA, and left out below, if the
    # breed has no standard weight); mixed-breed dogs: predicted from genetic ancestry
    pred_weight = if_else(single_breed, breed_wt, pred_anc),
    sex_status  = factor(paste(sex, sterilization_status),
                         levels = c("female sterilized", "female intact", "male intact", "male sterilized"))
  ) %>%
  { message("Single-breed dogs left out because their breed has no standard weight: ",
            sum(.$single_breed & is.na(.$breed_wt)), " (", n_distinct(.$breed[.$single_breed & is.na(.$breed_wt)]),
            " breeds)"); . } %>%
  filter(!is.na(pred_weight))

age_txt <- sprintf("(age > %g years)", min_adult_age)
sets <- list(dogs %>% filter(single_breed),
             dogs %>% filter(!single_breed),
             dogs %>% filter(!single_breed, max_anc <= complex_max))
names(sets) <- paste(c("Single-breed dogs", "Mixed-breed dogs", "Complex mixed-breed dogs"), age_txt)

# ---- Model fits ----
# Design matrix of the model (intercept, predicted weight, sex status, age) and its R²
design <- function(d) model.matrix(~ pred_weight + sex_status + age, data = transform(d, sex_status = droplevels(sex_status)))
r2_of  <- function(X, y) {
  f <- lm.fit(X, y)
  1 - sum(f$residuals^2) / sum((y - mean(y))^2)
}

# Freedman–Lane permutation P for the predicted-weight coefficient: fit the model without predicted
# weight (column 2 of the design), permute its residuals, add them back to its fitted values, refit
# the full model and compare |t| of predicted weight with the observed |t|. Seed set per call.
freedman_lane <- function(d, n_perm, seed) {
  X  <- design(d); y <- d$weight
  t_obs <- summary(lm(weight ~ pred_weight + sex_status + age, data = d))$coefficients["pred_weight", "t value"]
  Xr <- X[, -2, drop = FALSE]
  fr <- lm.fit(Xr, y)
  fitted_r <- y - fr$residuals
  res_r    <- fr$residuals
  XtXi <- solve(crossprod(X))
  df   <- nrow(X) - ncol(X)
  set.seed(seed)
  t_perm <- vapply(seq_len(n_perm), function(i) {
    ys <- fitted_r + sample(res_r)
    b  <- XtXi %*% crossprod(X, ys)
    e  <- ys - X %*% b
    b[2] / sqrt(sum(e^2) / df * XtXi[2, 2])
  }, numeric(1))
  (sum(abs(t_perm) >= abs(t_obs)) + 1) / (n_perm + 1)
}

tab <- bind_rows(lapply(seq_along(sets), function(k) {
  d   <- sets[[k]]
  fit <- lm(weight ~ pred_weight + sex_status + age, data = d)
  co  <- summary(fit)$coefficients
  nt  <- nrow(co)
  tibble(
    set       = names(sets)[k],
    n         = nrow(d),
    term      = rownames(co),
    beta      = round(co[, 1], 2),
    se        = round(co[, 2], 2),
    statistic = co[, 3],
    # log10 of the two-sided t-test P
    log10_p   = round(pt(abs(co[, 3]), df = fit$df.residual, lower.tail = FALSE, log.p = TRUE) / log(10) + log10(2), 2),
    p_perm    = c(NA, freedman_lane(d, n_perm, seed = k), rep(NA, nt - 2)),
    n_perm    = c(NA, n_perm, rep(NA, nt - 2)),
    r2        = c(NA, round(summary(fit)$r.squared, 2), rep(NA, nt - 2))
  )
}))

# ---- Bootstrap differences in R² ----
# Single-breed vs mixed-breed sets are independent dogs: resample each set separately. Complex
# mixes are a subset of mixed-breed dogs: resample mixed-breed dogs and compute both R² on the
# same resample.
boot_r2 <- function(d, idx) r2_of(design(d[idx, ]), d$weight[idx])

s <- sets[[1]]   # single-breed
m <- sets[[2]]   # mixed-breed
is_cx <- m$max_anc <= complex_max

set.seed(boot_seed)
boot <- t(vapply(seq_len(n_boot), function(i) {
  is <- sample.int(nrow(s), replace = TRUE)
  im <- sample.int(nrow(m), replace = TRUE)
  mb <- m[im, ]
  c(single  = boot_r2(s, is),
    mixed   = r2_of(design(mb), mb$weight),
    complex = r2_of(design(mb[is_cx[im], ]), mb$weight[is_cx[im]]))
}, numeric(3)))

r2_obs <- c(single  = r2_of(design(s), s$weight),
            mixed   = r2_of(design(m), m$weight),
            complex = r2_of(design(m[is_cx, ]), m$weight[is_cx]))

diff_row <- function(a, b) {
  obs <- r2_obs[a] - r2_obs[b]
  bd  <- boot[, a] - boot[, b]
  ci  <- quantile(bd, c(0.025, 0.975))
  # two-sided bootstrap P: how often the bootstrap difference crosses zero
  p   <- min(1, 2 * (min(sum(bd <= 0), sum(bd >= 0)) + 1) / (n_boot + 1))
  tibble(comparison = paste(a, "-", b), delta_r2 = round(obs, 3),
         ci_low = round(ci[1], 3), ci_high = round(ci[2], 3), p_boot = signif(p, 2))
}
diffs <- bind_rows(diff_row("single", "mixed"),
                   diff_row("single", "complex"),
                   diff_row("mixed", "complex"))

# ---- Output ----
write_supp_table(tab, "table_S1_SIZE_PRED")

# ---- Weight relative to breed standard (stats log only) ----
# Adult single-breed dogs whose breed has a standard weight (data S12), in breeds with at least
# min_breed_n such dogs. Sex and sterilization status are not required here.
# Deviation = measured weight / breed standard weight - 1.
ow <- standardize_breed_names(raw_S14_SEQ_DOGS, standardized_breed) %>%
  transmute(single_breed = as.logical(single_breed),
            age          = as.numeric(Estimated_Age_Years_at_HLES),
            weight       = as.numeric(weight_kg),
            breed        = standardized_breed) %>%
  filter(single_breed, age > min_adult_age, !is.na(weight)) %>%
  inner_join(breed_wt, by = "breed") %>%
  mutate(dev = weight / breed_wt - 1) %>%
  group_by(breed) %>% filter(n() >= min_breed_n) %>% ungroup()
ow_breeds <- ow %>%
  group_by(breed) %>%
  summarize(n              = n(),
            pct_within     = 100 * mean(abs(dev) <= dev_band),
            pct_above      = 100 * mean(dev > dev_band),
            median_dev_pct = 100 * median(dev), .groups = "drop") %>%
  arrange(desc(median_dev_pct))
ow_lab <- ow_breeds %>% filter(breed == "labrador retriever")

# ---- Stats log ----
sink(out_txt)
cat("Body weight predicted from breed ancestry vs measured body weight (table S1)\n")
cat(sprintf("Model: weight ~ predicted weight + sex status (sex x sterilization) + age; dogs > %g years old\n\n",
            min_adult_age))
print(as.data.frame(tab), row.names = FALSE)
cat(sprintf("\nDifferences in R² (bootstrap, %d replicates; percentile 95%% CI)\n", n_boot))
print(as.data.frame(diffs), row.names = FALSE)
cat(sprintf(paste0("\nWeight relative to breed standard: adult single-breed dogs (age > %g years) whose breed has a standard weight, ",
                   "in breeds with >= %d such dogs: %d dogs in %d breeds; %.1f%% weigh more than %g%% above ",
                   "their breed standard\n"),
            min_adult_age, min_breed_n, nrow(ow), nrow(ow_breeds), 100 * mean(ow$dev > dev_band), 100 * dev_band))
cat(sprintf("Labrador retriever: %.1f%% of %d within %g%% of the standard; median across breeds %.1f%%\n",
            ow_lab$pct_within, ow_lab$n, 100 * dev_band, median(ow_breeds$pct_within)))
cat("Per breed (sorted by median % above standard):\n")
print(as.data.frame(ow_breeds %>% mutate(across(c(pct_within, pct_above, median_dev_pct), ~ round(.x, 1)))),
      row.names = FALSE)
# comparison with the published table S1 (rows by set and term)
cmp <- compare_to_published(tab, "raw_S1_SIZE_PRED", "table S1", keys = c("set", "term"), supp = dat)
if (!is.null(cmp)) {
  cat("\n", attr(cmp, "summary"), "\n", sep = "")
  if (any(cmp$differences > 0)) print(cmp[cmp$differences > 0, ], row.names = FALSE)
}
sink()
cat(readLines(out_txt), sep = "\n")
