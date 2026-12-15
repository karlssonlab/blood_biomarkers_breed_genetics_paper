# make.data_S6_REF_RANGES.R
# Builds data S6: our dogs' clinical analyte values against the testing laboratory's reference
# intervals and against the Mars Petcare Biobank cohort of healthy dogs.
#
# TAKES SOME COLUMNS FROM OTHER SOURCES:
#   - From the published data S6 (raw_S6_REF_RANGES in ../figure_input_data/DAP_supp_data.rds),
#     not made by the scripts in this folder: each analyte's labels and units (blood_trait to
#     unit), the testing laboratory's reference interval (lower, upper; Texas A&M), and the
#     transformation used in the analyses. The counts are recomputed here and checked against it.
#   - Typed in below from a published paper: the Mars Petcare Biobank values (measure_MARS and
#     the MARS_* columns), from Alexander et al. 2026, BMC Vet Res 22:252 (PMC13123173), Table 3.
#   Every count of our dogs (low, normal, high, NA and the DAP_* columns) is computed here from
#   the per-dog longitudinal data.
#
# Produces: data S6 (whole table); statistics on follow-up and on values against both intervals
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S6: labels, units and intervals carried
#             over, counts used as a check);
#           ../figure_input_data/longitudinal_ldat.rds (longitudinalData2.addingCBC_chem_data5);
#           healthy-cohort values typed in below (Mars Petcare Biobank, Table 3)
# Writes:   ../supp_tables_reproduced/data_S6_REF_RANGES.tsv;
#           ../figures_stats/make.data_S6_REF_RANGES.stats.txt
# Run after: nothing
#
# The table has two parts:
#   1. for each clinical analyte, the number of dogs below / within / above the testing
#      laboratory's reference interval (Texas A&M);
#   2. for the analytes with a reference interval or a mean and SD in the Mars Petcare
#      Biobank cohort, an independent cohort of healthy pet dogs (Alexander et al. 2026,
#      BMC Vet Res 22:252, PMC13123173, Table 3): our dogs scored against that cohort's
#      interval and its healthy range, with the values reported for
#      that cohort alongside. These columns are prefixed MARS_ (their dogs and intervals)
#      or DAP_ (our dogs).
# Rows (group, blood_draw):
#   All dogs        first   each dog's first blood draw (the value used as its phenotype)
#   Deceased dogs   last    dogs that died during follow-up, at their last draw
#   Surviving dogs  last    dogs that did not die during follow-up, at their last draw
#
# Columns, in order
#   analyte:   blood_trait, phenotype, phenotype_description,
#              pheweb_phenotype_category, test, unit
#   interval:  lower, upper (clinical units), transformation (scale used in the analyses)
#   dogs:      group, blood_draw (above)
#   counts:    low / normal / high = dogs below / within / above the interval;
#              NA = dogs with no value for that analyte
#   healthy cohort (filled in the three group / draw rows of each analyte the cohort covers):
#     measure_MARS          analyte name as printed in that paper's Table 3
#     MARS_ri_lower, _upper reference interval used for that cohort
#     DAP_n, DAP_median     our dogs with a value, and their median
#     DAP_low, DAP_normal, DAP_high
#                           our dogs below / within / above that interval
#     MARS_n, MARS_median, MARS_pct_low, MARS_pct_normal, MARS_pct_high
#                           their dogs, as reported in the paper (which gives
#                           percentages, not counts)
#     MARS_mean, MARS_sd    mean and standard deviation in that cohort (Table 3)
#     MARS_healthy_source   whether the analyte has a healthy range: "mean +/- 2 SD", or
#                           why not ("none: not equivalent", "none: skewed"; below)
#     MARS_healthy_lower, MARS_healthy_upper
#                           healthy range: mean - 2 SD to mean + 2 SD, which contains about
#                           95% of healthy dogs if values are approximately normal. It is
#                           given only if two conditions hold, checked in this order:
#                           1. equivalence: our dogs' mean at the first draw is within
#                              +/- tost_margin MARS SD of the MARS mean (two one-sided tests,
#                              5%, Welch standard error). Otherwise the cohorts' values are not
#                              comparable (laboratory or population differences) and no MARS-
#                              derived range applies ("none: not equivalent").
#                           2. shape: MARS mean - 2 SD is not negative. A negative value is
#                              impossible for a normally distributed quantity that cannot be
#                              below zero, so the distribution is strongly skewed and mean
#                              +/- 2 SD is not a central 95% range ("none: skewed").
#                           Analytes without a healthy range are compared with the testing
#                           laboratory's interval only; their healthy-range columns are blank.
#     DAP_below_MARS_healthy, DAP_within_MARS_healthy, DAP_above_MARS_healthy
#                           our dogs below / within / above the healthy range
#                           (limits included)
#     DAP_pct_within_MARS_healthy     DAP_within_MARS_healthy as % of DAP_n
#   From the paper's Table 3: units were matched to ours by value (the table labels
#   electrolytes mEq/dl and cell counts per ml); absolute white-cell counts were
#   divided by 1,000 (per microliter -> K/uL). For total white-cell count the interval
#   printed there (8.8-15.5) is inconsistent with the 97.6% of dogs reported within it,
#   so its interval columns are blank; its mean, SD and median are used. For MCH
#   the three percentages printed there sum to 101.9; they are kept as printed.
#
# Checks: every count in the current table is recomputed and must be unchanged; the
# transformed and clinical scales classify every value identically; counts against our
# own interval in the healthy-cohort part match the first part.

suppressPackageStartupMessages(library(tidyverse))
source("util.cleaning.R")        # supp_data_rds, stats_begin(), load_ldat_rds()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.data_S6_REF_RANGES")   # printed output -> ../figures_stats/make.data_S6_REF_RANGES.stats.txt

# ---- Settings ----
ldat_path <- "longitudinalData2.addingCBC_chem_data5"   # table in ../figure_input_data/longitudinal_ldat.rds

# Tolerance for values on an interval limit: back-transforming (sqrt -> square, log -> exp)
# leaves tiny floating-point errors, so a value equal to a limit can land a hair outside it
# (for example albumin, where many dogs sit exactly on 3.7 g/dL).
eps <- 1e-9

tost_margin  <- 0.5    # equivalence margin for the healthy range, in MARS SD units (set in advance)
tost_alpha   <- 0.05   # significance level of the two one-sided tests (equivalent if p < tost_alpha)
healthy_n_sd <- 2      # healthy range = MARS mean +/- healthy_n_sd SD

# Analytes reported individually in the stats log (those the text discusses)
lifespan_traits <- c("krt_cp_potassium_value", "krt_cp_sp_ratio_value", "krt_cp_chloride_value")  # associated with breed lifespan
kidney_traits   <- c("krt_cp_creatinine_value", "krt_cp_bun_value")   # markers of kidney function

# ---- Load data ----
ref_published <- as_tibble(readRDS(supp_data_rds)$raw_S6_REF_RANGES)

count_cols <- c("low", "normal", "high", "NA")
stopifnot(all(c("blood_trait", "group", "blood_draw", "transformation", "lower", "upper",
                count_cols) %in% names(ref_published)))

# Healthy-cohort columns (second part of the table): dropped from the current table and
# rebuilt below
key_cols  <- c("blood_trait", "group", "blood_draw")
mars_cols <- c("measure_MARS",
               "MARS_ri_lower", "MARS_ri_upper",
               "DAP_n", "DAP_median",
               "DAP_low", "DAP_normal", "DAP_high",
               "MARS_n", "MARS_median",
               "MARS_pct_low", "MARS_pct_normal", "MARS_pct_high",
               "MARS_mean", "MARS_sd", "MARS_healthy_source", "MARS_healthy_lower", "MARS_healthy_upper",
               "DAP_below_MARS_healthy", "DAP_within_MARS_healthy", "DAP_above_MARS_healthy",
               "DAP_pct_within_MARS_healthy")
ref_published <- ref_published %>% select(-any_of(mars_cols))

# Output column order: analyte, reference interval, group of dogs, counts
out_cols <- c("blood_trait", "phenotype", "phenotype_description",
              "pheweb_phenotype_category", "test", "unit",
              "lower", "upper", "transformation",
              "group", "blood_draw",
              count_cols)
if (!setequal(out_cols, names(ref_published)))
  stop("Columns of the current table are not the expected ones. Missing: ",
       paste(setdiff(out_cols, names(ref_published)), collapse = ", "),
       "; unexpected: ", paste(setdiff(names(ref_published), out_cols), collapse = ", "))

ldat <- as_tibble(load_ldat_rds(ldat_path))
stopifnot(all(c("dog_id", "tstart", "tstop", "death") %in% names(ldat)))

# One row per analyte: labels, units, transformation and reference interval
# (everything except the counts and the group / blood_draw keys). Analytes with
# no reference interval (relative white-cell counts) have NA limits.
meta <- ref_published %>%
  select(-all_of(c(count_cols, "group", "blood_draw"))) %>%
  distinct()
if (anyDuplicated(meta$blood_trait))
  stop("Labels or reference intervals differ between rows of the current table for: ",
       paste(unique(meta$blood_trait[duplicated(meta$blood_trait)]), collapse = ", "))
traits <- meta %>% select(blood_trait, transformation, lower, upper)

missing_traits <- setdiff(traits$blood_trait, names(ldat))
if (length(missing_traits) > 0)
  stop("Analytes not found in ldat: ", paste(missing_traits, collapse = ", "))

# Dogs that died during follow-up. `death` is "Dead" only on a dog's final row,
# so this must be defined per dog, not read from the first-draw row.
dead_ids <- ldat %>% filter(death == "Dead") %>% distinct(dog_id) %>% pull(dog_id)

# ---- Count dogs below / within / above each interval at one blood draw ----
count_draw <- function(which_draw = c("first", "last")) {
  which_draw <- match.arg(which_draw)

  # One row per dog: first draw (earliest tstart) or last draw (latest tstop)
  draw <- ldat %>% group_by(dog_id)
  draw <- if (which_draw == "first") filter(draw, tstart == min(tstart))
          else                       filter(draw, tstop  == max(tstop))
  draw <- ungroup(draw)
  if (anyDuplicated(draw$dog_id))
    stop("More than one ", which_draw, "-draw row for some dogs.")

  # Long format in clinical units
  long <- draw %>%
    select(dog_id, all_of(traits$blood_trait)) %>%
    mutate(across(-dog_id, ~ suppressWarnings(as.numeric(as.character(.x))))) %>%
    pivot_longer(-dog_id, names_to = "blood_trait", values_to = "value") %>%
    left_join(traits, by = "blood_trait") %>%
    mutate(value = case_when(transformation == "sqrt" ~ value^2,
                             transformation == "log"  ~ exp(value),
                             TRUE                     ~ value))

  # Every dog in "All dogs"; each dog again in "Deceased dogs" or "Surviving dogs"
  long <- bind_rows(
    long %>% mutate(group = "All dogs"),
    long %>% filter(dog_id %in% dead_ids)    %>% mutate(group = "Deceased dogs"),
    long %>% filter(!dog_id %in% dead_ids)   %>% mutate(group = "Surviving dogs")
  )

  long %>%
    group_by(group, blood_trait) %>%
    summarize(
      has_ri = !is.na(first(lower)) & !is.na(first(upper)),
      n_dogs = n(),
      n_val  = sum(!is.na(value)),
      low    = sum(value < lower - eps, na.rm = TRUE),
      high   = sum(value > upper + eps, na.rm = TRUE),
      # No reference interval: no dog can be classified, so all count as NA
      normal = if (has_ri) n_val - low - high else 0L,
      n_na   = if (has_ri) n_dogs - n_val     else n_dogs,
      .groups = "drop"
    ) %>%
    mutate(blood_draw = which_draw) %>%
    select(group, blood_draw, blood_trait, low, normal, high, `NA` = n_na)
}

# Both draws, all groups; the rows reported are selected below
all_counts <- bind_rows(count_draw("first"), count_draw("last"))

# ---- Check: transformed and clinical scales agree ----
# Scoring on the transformed scale (values as stored in ldat, against the transformed
# clinical limits) must classify every dog as scoring on the clinical scale does
# (back-transformed values against lower / upper), at both draws.
fwd <- function(x, tr) case_when(tr == "sqrt" ~ sqrt(x), tr == "log" ~ log(x), TRUE ~ x)
lim <- meta %>%
  filter(!is.na(lower), !is.na(upper)) %>%
  select(blood_trait, transformation, lower, upper) %>%
  mutate(across(c(lower, upper), as.numeric),
         transformedLower = fwd(lower, transformation), transformedUpper = fwd(upper, transformation))

classify_both <- function(which_draw) {
  draw <- ldat %>% group_by(dog_id)
  draw <- if (which_draw == "first") filter(draw, tstart == min(tstart))
          else                       filter(draw, tstop  == max(tstop))
  ungroup(draw) %>%
    select(dog_id, all_of(lim$blood_trait)) %>%
    mutate(across(-dog_id, ~ suppressWarnings(as.numeric(as.character(.x))))) %>%
    pivot_longer(-dog_id, names_to = "blood_trait", values_to = "tvalue") %>%
    filter(!is.na(tvalue)) %>%
    left_join(lim, by = "blood_trait") %>%
    mutate(value   = case_when(transformation == "sqrt" ~ tvalue^2,
                               transformation == "log"  ~ exp(tvalue),
                               TRUE                     ~ tvalue),
           class_clinical    = case_when(value < lower - eps ~ "low",
                                         value > upper + eps ~ "high", TRUE ~ "normal"),
           class_transformed = case_when(tvalue < transformedLower - eps ~ "low",
                                         tvalue > transformedUpper + eps ~ "high", TRUE ~ "normal"),
           blood_draw = which_draw)
}
scale_cmp <- bind_rows(classify_both("first"), classify_both("last"))
scale_bad <- scale_cmp %>% filter(class_clinical != class_transformed)
if (nrow(scale_bad) > 0) {
  print(scale_bad %>% select(blood_draw, dog_id, blood_trait, tvalue, value, class_clinical, class_transformed),
        n = 50)
  stop(nrow(scale_bad),
       " dog-analyte values are classified differently on the transformed and clinical scales (above).")
}
message("Check passed: transformed and clinical scales classify all ", nrow(scale_cmp),
        " dog-analyte values identically (first and last draws, ", nrow(lim), " analytes)")

# ---- Statistics for the text: follow-up, dogs that died vs surviving dogs ----
last_draw <- ldat %>% group_by(dog_id) %>% filter(tstop == max(tstop)) %>% ungroup()
# Time from the last blood draw to death. In ldat (one row per blood draw, time in
# years since the first draw), a dog's final row starts at its last draw and, for
# dogs that died, ends at death
gap <- last_draw %>% filter(dog_id %in% dead_ids) %>% mutate(gap = tstop - tstart) %>% pull(gap)
stat_message(sprintf(paste0("Main text: dogs that died (n = %d): last blood draw a median of %.1f years ",
                            "before death (IQR %.1f to %.1f)"),
                     length(gap), median(gap), quantile(gap, 0.25), quantile(gap, 0.75)))
# Main text: length of follow-up after the first blood draw (years; tstop of each dog's last row)
fu <- ldat %>% group_by(dog_id) %>% summarise(fu = max(tstop), .groups = "drop")
stat_message(sprintf(paste0("Main text: follow-up after the first blood draw, %d dogs (%d died): ",
                            "median %.1f years, maximum %.1f years"),
                     nrow(fu), length(dead_ids), median(fu$fu), max(fu$fu)))

# Values at the last draw, in clinical units, for analytes with an interval;
# "far outside" = more than one interval width beyond a limit, in clinical units
last_long <- last_draw %>%
  select(dog_id, all_of(traits$blood_trait)) %>%
  mutate(across(-dog_id, ~ suppressWarnings(as.numeric(as.character(.x))))) %>%
  pivot_longer(-dog_id, names_to = "blood_trait", values_to = "value") %>%
  left_join(traits, by = "blood_trait") %>%
  filter(!is.na(lower), !is.na(upper), !is.na(value)) %>%
  mutate(value   = case_when(transformation == "sqrt" ~ value^2,
                             transformation == "log"  ~ exp(value),
                             TRUE                     ~ value),
         outside = value < lower - eps | value > upper + eps,
         width   = upper - lower,
         far_hi  = value > upper + width,
         far_lo  = value < lower - width,
         died    = dog_id %in% dead_ids)
per_dog <- last_long %>% group_by(died, dog_id) %>% summarize(n_out = sum(outside), .groups = "drop")
for (d in c(TRUE, FALSE)) {
  x  <- last_long %>% filter(died == d)
  nd <- per_dog %>% filter(died == d) %>% pull(n_out)
  stat_message(sprintf(paste0("Data S6, last blood draw, %s (n = %d): %.1f%% of values within the laboratory interval; analytes outside per dog median %g ",
                         "(IQR %g to %g); %.1f%% of values far outside"),
                  if (d) "Died" else "Survived", n_distinct(x$dog_id), 100 * mean(!x$outside),
                  median(nd), quantile(nd, 0.25), quantile(nd, 0.75), 100 * mean(x$far_hi | x$far_lo)))
}

# ---- Check: counts in the current data S6 are unchanged ----
stored <- ref_published %>% select(group, blood_draw, blood_trait, all_of(count_cols))
cmp <- stored %>%
  inner_join(all_counts, by = c("group", "blood_draw", "blood_trait"), suffix = c("_stored", "_new"))
if (nrow(cmp) != nrow(stored))
  stop("Some rows of the current table have no recomputed counts; ",
       "check group, blood_draw and analyte names.")
diffs <- cmp %>%
  filter(low_stored != low_new | normal_stored != normal_new |
         high_stored != high_new | NA_stored != NA_new)
if (nrow(diffs) > 0) {
  print(diffs, n = Inf, width = Inf)
  stop("Recomputed counts differ from the current Data S6 (rows above).")
}
message("Check passed: recomputed counts match all ", nrow(stored), " rows of the current data S6.")

# ---- data S6, part 1: counts against the testing laboratory's interval ----
# Rows to report, in order. "All dogs" rows include the analytes with no
# reference interval; the other groups include only analytes with one.
row_sets <- tribble(
  ~group,           ~blood_draw,
  "All dogs",       "first",
  "Deceased dogs",  "last",
  "Surviving dogs", "last"
) %>% mutate(set_order = row_number())

data_S_REF_RANGES <- row_sets %>%
  inner_join(all_counts, by = c("group", "blood_draw")) %>%
  inner_join(meta, by = "blood_trait") %>%
  filter(group == "All dogs" | (!is.na(lower) & !is.na(upper))) %>%
  mutate(trait_order = match(blood_trait, meta$blood_trait)) %>%
  arrange(set_order, trait_order) %>%
  select(all_of(out_cols))

# Summary for the text: share of dogs within the interval, per analyte, by group
summary_tab <- data_S_REF_RANGES %>%
  filter(!is.na(lower), !is.na(upper)) %>%
  mutate(pct_within = 100 * normal / (low + normal + high)) %>%
  group_by(group, blood_draw) %>%
  summarize(n_analytes = n(),
            median_pct_within = median(pct_within),
            min_pct_within    = min(pct_within),
            max_pct_within    = max(pct_within),
            .groups = "drop")
stat_message("Data S6: % of dogs within the laboratory interval, across analytes with an interval, by group and draw")
print(summary_tab)

# ---- data S6, part 2: Mars Petcare Biobank (healthy cohort), Table 3 ----
# The analytes shared with our data, in our units
pmc <- tribble(
  ~blood_trait, ~phenotype, ~measure_MARS, ~unit, ~MARS_n, ~MARS_median, ~MARS_ri_lower, ~MARS_ri_upper, ~MARS_pct_within_ri, ~MARS_pct_below_ri, ~MARS_pct_above_ri,
  "krt_cp_albumin_value", "krt_cp_albumin_value_ln_transformed", "Albumin", "g/dL", 1766, 3.6, 2.7, 4.4, 98.6, 0.3, 1.1,
  "krt_cp_alkp_value", "krt_cp_alkp_value_ln_transformed", "ALP", "U/L", 1763, 34.0, 5.0, 131.0, 95.6, 0.0, 4.4,
  "krt_cp_alt_value", "krt_cp_alt_value_ln_transformed", "ALT", "U/L", 1764, 35.0, 12.0, 118.0, 97.6, 0.2, 2.2,
  "krt_cp_amylase_value", "krt_cp_amylase_value_ln_transformed", "Amylase", "U/L", 1764, 458.5, 290.0, 1125.0, 93.8, 5.5, 0.7,
  "krt_cp_bun_value", "krt_cp_bun_value_ln_transformed", "BUN", "mg/dL", 1765, 17.0, 6.0, 31.0, 98.5, 0.0, 1.5,
  "krt_cp_chloride_value", "krt_cp_chloride_value_ln_transformed", "Chloride", "mEq/L", 1765, 113.0, 102.0, 120.0, 99.3, 0.1, 0.6,
  "krt_cp_cholesterol_value", "krt_cp_cholesterol_value_ln_transformed", "Cholesterol", "mg/dL", 1765, 237.0, 92.0, 324.0, 90.1, 0.0, 9.9,
  "krt_cp_creatinine_value", "krt_cp_creatinine_value_ln_transformed", "Creatinine", "mg/dL", 1766, 1.0, 0.5, 1.6, 98.2, 0.7, 1.1,
  "krt_cp_globulins_value", "krt_cp_globulins_value_ln_transformed", "Globulin", "g/dL", 1766, 2.6, 1.6, 3.6, 96.9, 0.2, 2.9,
  "krt_cp_magnesium_value", "krt_cp_magnesium_value_ln_transformed", "Magnesium", "mEq/L", 1766, 1.9, 1.5, 2.5, 98.1, 0.8, 1.1,
  "krt_cp_sp_ratio_value", "krt_cp_sp_ratio_value_ln_transformed", "NA/K", "", 1765, 33.0, 27.0, 38.0, 96.5, 1.5, 2.0,
  "krt_cp_potassium_value", "krt_cp_potassium_value_ln_transformed", "Potassium", "mEq/L", 1765, 4.5, 3.6, 5.5, 98.3, 0.2, 1.5,
  "krt_cp_sodium_value", "krt_cp_sodium_value_ln_transformed", "Sodium", "mEq/L", 1766, 149.0, 139.0, 154.0, 98.4, 0.5, 1.2,
  "krt_cp_bilirubin_total_value", "krt_cp_bilirubin_total_value_ln_transformed", "T. Bilirubin", "mg/dL", 1766, 0.1, 0.1, 0.3, 97.2, 0.0, 2.8,
  "krt_cp_total_protein_value", "krt_cp_total_protein_value_ln_transformed", "T. Protein", "g/dL", 1766, 6.3, 5.0, 7.4, 97.4, 0.4, 2.2,
  "krt_cbc_abs_eosinophils", "krt_cbc_abs_eosinophils_sqrt_transformed", "Abs. Eosinophils", "K/uL", 1864, 0.36, 0.0, 1.2, 96.1, 0.0, 3.9,
  "krt_cbc_abs_lymphocytes", "krt_cbc_abs_lymphocytes_sqrt_transformed", "Abs. Lymphocytes", "K/uL", 1864, 2.184, 0.69, 4.5, 94.9, 0.5, 4.7,
  "krt_cbc_abs_monocytes", "krt_cbc_abs_monocytes_sqrt_transformed", "Abs. Monocytes", "K/uL", 1864, 0.36, 0.0, 0.84, 95.9, 0.0, 4.1,
  "krt_cbc_abs_neutrophils", "krt_cbc_abs_neutrophils_sqrt_transformed", "Abs. Neutrophils", "K/uL", 1864, 5.22, 2.06, 10.6, 97.8, 0.4, 1.8,
  "krt_cbc_hct", "krt_cbc_hct_sqrt_transformed", "HCT", "%", 1864, 54.0, 36.0, 60.0, 91.4, 0.3, 8.3,
  "krt_cbc_hgb", "krt_cbc_hgb_sqrt_transformed", "HGB", "g/dL", 1864, 17.8, 12.1, 20.3, 92.3, 0.6, 7.1,
  "krt_cbc_mch", "krt_cbc_mch_sqrt_transformed", "MCH", "pg", 1864, 24.6, 19.0, 28.0, 99.7, 0.1, 2.1,
  "krt_cbc_mchc", "krt_cbc_mchc_sqrt_transformed", "MCHC", "g/dL", 1864, 33.0, 30.0, 38.0, 99.5, 0.5, 0.0,
  "krt_cbc_mcv", "krt_cbc_mcv_sqrt_transformed", "MCV", "fL", 1864, 74.0, 58.0, 79.0, 94.6, 0.0, 5.4,
  "krt_cbc_plt", "krt_cbc_plt_sqrt_transformed", "Platelet Count", "K/uL", 1864, 249.0, 170.0, 400.0, 84.0, 11.1, 5.0,
  "krt_cbc_rbc", "krt_cbc_rbc_sqrt_transformed", "RBC", "M/uL", 1864, 7.2, 4.8, 9.3, 99.5, 0.2, 0.3,
  # total white-cell count: mean, SD, median and range only (its printed interval is not used; see header)
  "krt_cbc_total_wbcs", "krt_cbc_total_wbcs_sqrt_transformed", "WBC", "K/uL", 1864, 8.5, NA, NA, NA, NA, NA
)
n_mars    <- 27   # analytes typed above (all have a mean and SD in that cohort)
n_mars_ri <- 26   # of these, analytes with a usable reference interval
stopifnot(nrow(pmc) == n_mars, sum(!is.na(pmc$MARS_ri_lower)) == n_mars_ri, !anyDuplicated(pmc$blood_trait))

# Same table, Min and Max columns: the range of values observed in that cohort,
# in our units (absolute white-cell counts divided by 1,000). Used only to check the
# typed means (below); not written to data S6.
pmc_range <- tribble(
  ~blood_trait, ~MARS_min, ~MARS_max,
  "krt_cp_albumin_value",         2.5,   7.9,
  "krt_cp_alkp_value",            5.0,   1212.0,
  "krt_cp_alt_value",             4.0,   777.0,
  "krt_cp_amylase_value",         153.0, 1637.0,
  "krt_cp_bun_value",             6.0,   51.0,
  "krt_cp_chloride_value",        82.0,  129.0,
  "krt_cp_cholesterol_value",     98.0,  1100.0,
  "krt_cp_creatinine_value",      0.3,   2.3,
  "krt_cp_globulins_value",       1.5,   7.4,
  "krt_cp_magnesium_value",       1.3,   8.5,
  "krt_cp_sp_ratio_value",        14.0,  44.0,
  "krt_cp_potassium_value",       3.5,   9.5,
  "krt_cp_sodium_value",          126.0, 165.0,
  "krt_cp_bilirubin_total_value", 0.1,   24.7,
  "krt_cp_total_protein_value",   4.4,   15.3,
  "krt_cbc_abs_eosinophils",      0.0,   5.952,
  "krt_cbc_abs_lymphocytes",      0.32,  7.912,
  "krt_cbc_abs_monocytes",        0.0,   2.706,
  "krt_cbc_abs_neutrophils",      1.581, 20.418,
  "krt_cbc_hct",                  29.0,  73.0,
  "krt_cbc_hgb",                  10.0,  24.3,
  "krt_cbc_mch",                  14.5,  30.6,
  "krt_cbc_mchc",                 28.0,  38.0,
  "krt_cbc_mcv",                  44.0,  90.0,
  "krt_cbc_plt",                  26.0,  835.0,
  "krt_cbc_rbc",                  4.0,   9.8,
  "krt_cbc_total_wbcs",           3.2,   24.6
)
stopifnot(setequal(pmc_range$blood_trait, pmc$blood_trait), !anyDuplicated(pmc_range$blood_trait),
          all(pmc_range$MARS_min <  pmc_range$MARS_max))
pmc <- pmc %>% inner_join(pmc_range, by = "blood_trait")
stopifnot(nrow(pmc) == n_mars)

# Same table, Mean and SD columns, in our units (absolute white-cell counts divided by
# 1,000). Healthy range = mean - 2 SD (not below 0) to mean + 2 SD; kept below only for
# the analytes that pass the equivalence and shape checks.
pmc_meansd <- tribble(
  ~blood_trait, ~MARS_mean, ~MARS_sd,
  "krt_cp_albumin_value",         3.6,    0.3,
  "krt_cp_alkp_value",            49.3,   65.4,
  "krt_cp_alt_value",             42.5,   36.2,
  "krt_cp_amylase_value",         490.4,  166.4,
  "krt_cp_bun_value",             17.6,   5.0,
  "krt_cp_chloride_value",        113.0,  3.0,
  "krt_cp_cholesterol_value",     242.2,  64.1,
  "krt_cp_creatinine_value",      1.0,    0.3,
  "krt_cp_globulins_value",       2.7,    0.5,
  "krt_cp_magnesium_value",       1.9,    0.3,
  "krt_cp_sp_ratio_value",        32.7,   2.8,
  "krt_cp_potassium_value",       4.6,    0.4,
  "krt_cp_sodium_value",          148.5,  2.8,
  "krt_cp_bilirubin_total_value", 0.2,    0.6,
  "krt_cp_total_protein_value",   6.3,    0.6,
  "krt_cbc_abs_eosinophils",      0.4488, 0.4138,
  "krt_cbc_abs_lymphocytes",      2.4028, 1.0522,
  "krt_cbc_abs_monocytes",        0.4079, 0.2148,
  "krt_cbc_abs_neutrophils",      5.5867, 1.9844,
  "krt_cbc_hct",                  53.2,   5.6,
  "krt_cbc_hgb",                  17.7,   1.9,
  "krt_cbc_mch",                  24.6,   1.2,
  "krt_cbc_mchc",                 33.3,   1.2,
  "krt_cbc_mcv",                  74.0,   3.6,
  "krt_cbc_plt",                  256.5,  86.1,
  "krt_cbc_rbc",                  7.2,    0.8,
  "krt_cbc_total_wbcs",           8.8,    2.6
) %>%
  mutate(MARS_healthy_lower = round(pmax(0, MARS_mean - healthy_n_sd * MARS_sd), 4),
         MARS_healthy_upper = round(MARS_mean + healthy_n_sd * MARS_sd, 4))
stopifnot(setequal(pmc_meansd$blood_trait, pmc$blood_trait), !anyDuplicated(pmc_meansd$blood_trait))
pmc <- pmc %>% inner_join(pmc_meansd, by = "blood_trait")
# the means typed above must lie within the observed range
stopifnot(nrow(pmc) == n_mars, all(pmc$MARS_mean > pmc$MARS_min & pmc$MARS_mean < pmc$MARS_max))
# Which analytes get a healthy range is decided below, once our values are loaded

# One row per analyte: labels, transformation and our testing laboratory's
# interval, in the analyte order of data S6
ref <- data_S_REF_RANGES %>%
  filter(!is.na(lower), !is.na(upper)) %>%
  distinct(blood_trait, phenotype, phenotype_description, pheweb_phenotype_category,
           test, unit, transformation, lower, upper)
stopifnot(!anyDuplicated(ref$blood_trait))

unknown <- setdiff(pmc$blood_trait, ref$blood_trait)
if (length(unknown) > 0) stop("Not in our reference table: ", paste(unknown, collapse = ", "))
missing_traits <- setdiff(pmc$blood_trait, names(ldat))
if (length(missing_traits) > 0) stop("Not found in ldat: ", paste(missing_traits, collapse = ", "))

# Phenotype names typed above must match ours
ph <- pmc %>% inner_join(ref %>% select(blood_trait, our_phenotype = phenotype), by = "blood_trait") %>%
  filter(phenotype != our_phenotype)
if (nrow(ph) > 0) { print(ph); stop("Phenotype names above do not match the reference table.") }

# ---- Our values against the healthy-cohort limits ----
# All dogs at the first blood draw, and dogs that died and surviving dogs at their last
# blood draw (the same groups and draws as the first part of the table)
first_draw <- ldat %>% group_by(dog_id) %>% filter(tstart == min(tstart)) %>% ungroup()
stopifnot(!anyDuplicated(first_draw$dog_id))

# Long format in clinical units (ldat values are sqrt- or log-transformed), with
# both intervals: lower / upper = MARS, own_lower / own_upper = ours
to_long <- function(d) {
  d %>%
    select(dog_id, all_of(pmc$blood_trait)) %>%
    mutate(across(-dog_id, ~ suppressWarnings(as.numeric(as.character(.x))))) %>%
    pivot_longer(-dog_id, names_to = "blood_trait", values_to = "value") %>%
    inner_join(ref %>% select(blood_trait, transformation, own_lower = lower, own_upper = upper),
               by = "blood_trait") %>%
    inner_join(pmc %>% select(blood_trait, lower = MARS_ri_lower, upper = MARS_ri_upper,
                              sd_lower = MARS_healthy_lower, sd_upper = MARS_healthy_upper),
               by = "blood_trait") %>%
    mutate(value = case_when(transformation == "sqrt" ~ value^2,
                             transformation == "log"  ~ exp(value),
                             TRUE                     ~ value))
}

stopifnot(!anyDuplicated(last_draw$dog_id))
vals <- bind_rows(
  to_long(first_draw) %>% mutate(group = "All dogs", blood_draw = "first"),
  to_long(last_draw) %>% filter(dog_id %in% dead_ids) %>%
    mutate(group = "Deceased dogs", blood_draw = "last"),
  to_long(last_draw) %>% filter(!dog_id %in% dead_ids) %>%
    mutate(group = "Surviving dogs", blood_draw = "last"))
n_grp <- n_distinct(paste(vals$group, vals$blood_draw))   # number of group / draw combinations

# ---- Healthy range: which analytes get one (see header) ----
#   1. Equivalence: our dogs (all dogs, first draw) vs the MARS cohort, two one-sided tests
#      of whether the difference in means lies within +/- tost_margin MARS SD (Welch standard
#      error; normal approximation, as both samples are large). MARS means and SDs are
#      published rounded.
#   2. Shape (equivalent analytes only): MARS mean - 2 SD not negative.
tost <- vals %>%
  filter(group == "All dogs", blood_draw == "first", !is.na(value)) %>%
  group_by(blood_trait) %>%
  summarize(our_n = n(), our_mean = mean(value), our_sd = sd(value), our_median = median(value), .groups = "drop") %>%
  inner_join(pmc %>% select(blood_trait, measure_MARS, MARS_n, MARS_mean, MARS_sd, MARS_median), by = "blood_trait") %>%
  mutate(diff_sd  = (our_mean - MARS_mean) / MARS_sd,
         se       = sqrt(our_sd^2 / our_n + MARS_sd^2 / MARS_n),
         margin   = tost_margin * MARS_sd,
         p_tost   = pmax(pnorm((our_mean - MARS_mean + margin) / se, lower.tail = FALSE),
                         pnorm((our_mean - MARS_mean - margin) / se)),
         # 90% CI of the difference, in MARS SD units: the interval that matches TOST at 5%
         ci90_low_sd  = (our_mean - MARS_mean - qnorm(0.95) * se) / MARS_sd,
         ci90_high_sd = (our_mean - MARS_mean + qnorm(0.95) * se) / MARS_sd,
         equivalent   = p_tost < tost_alpha,
         mean_minus_2SD = MARS_mean - healthy_n_sd * MARS_sd,
         MARS_healthy_source = case_when(!equivalent          ~ "none: not equivalent",
                                         mean_minus_2SD < 0   ~ "none: skewed",
                                         TRUE                 ~ "mean +/- 2 SD"))
stopifnot(nrow(tost) == nrow(pmc))
pmc <- pmc %>%
  left_join(tost %>% select(blood_trait, MARS_healthy_source), by = "blood_trait") %>%
  mutate(MARS_healthy_lower = if_else(MARS_healthy_source == "mean +/- 2 SD", MARS_healthy_lower, NA_real_),
         MARS_healthy_upper = if_else(MARS_healthy_source == "mean +/- 2 SD", MARS_healthy_upper, NA_real_))
# the healthy-range limits in vals come from pmc: refresh them
vals <- vals %>% select(-sd_lower, -sd_upper) %>%
  left_join(pmc %>% select(blood_trait, sd_lower = MARS_healthy_lower, sd_upper = MARS_healthy_upper), by = "blood_trait")
old_width <- options(width = 250)
stat_note(paste0("Data S6 healthy range, step 1 (equivalence, +/- ", tost_margin, " MARS SD, TOST at 5%) and step 2 (MARS mean - 2 SD not negative); all dogs, first draw"),
          as.data.frame(tost %>% arrange(MARS_healthy_source, desc(abs(diff_sd))) %>%
                          transmute(analyte = measure_MARS, our_n, our_mean = signif(our_mean, 4), our_sd = signif(our_sd, 3),
                                    our_median, MARS_n, MARS_mean, MARS_sd, MARS_median, diff_sd = round(diff_sd, 2),
                                    ci90_sd = paste0(round(ci90_low_sd, 2), " to ", round(ci90_high_sd, 2)),
                                    p_tost = signif(p_tost, 2), mean_minus_2SD, MARS_healthy_source)))
stat_note("Data S6 healthy range: analytes by outcome",
          tost %>% group_by(MARS_healthy_source) %>%
            summarize(n = n(), analytes = paste(measure_MARS, collapse = ", "), .groups = "drop") %>% as.data.frame())
options(old_width)

ours <- vals %>%
  group_by(group, blood_draw, blood_trait) %>%
  summarize(
    n        = sum(!is.na(value)),                       # dogs with a value
    n_na     = sum(is.na(value)),                        # dogs with no value
    median   = round(median(value, na.rm = TRUE), 3),
    low      = sum(value < lower - eps, na.rm = TRUE),   # against the MARS interval
    high     = sum(value > upper + eps, na.rm = TRUE),
    sd_below = sum(value < sd_lower - eps, na.rm = TRUE),       # against the healthy range (mean +/- 2 SD in the MARS cohort)
    sd_above = sum(value > sd_upper + eps, na.rm = TRUE),
    own_low  = sum(value < own_lower - eps, na.rm = TRUE),   # against our interval (check)
    own_high = sum(value > own_upper + eps, na.rm = TRUE),
    has_ri   = !all(is.na(lower)),                       # FALSE: no usable MARS interval (total white-cell count)
    has_hr   = !all(is.na(sd_lower)),                    # FALSE: no healthy range (not equivalent, or skewed)
    .groups = "drop"
  ) %>%
  mutate(low        = ifelse(has_ri, low,  NA),          # no interval: interval-based counts are blank
         high       = ifelse(has_ri, high, NA),
         normal     = n - low - high,
         own_normal = n - own_low - own_high,
         sd_below         = ifelse(has_hr, sd_below, NA),   # no healthy range: counts are blank
         sd_above         = ifelse(has_hr, sd_above, NA),
         sd_within        = n - sd_below - sd_above,
         pct_sd_within    = round(100 * sd_within / n, 1))

# ---- Check: counts against our own interval match the first part ----
expected <- data_S_REF_RANGES %>%
  select(group, blood_draw, blood_trait,
         exp_low = low, exp_normal = normal, exp_high = high, exp_na = `NA`)
chk <- ours %>%
  left_join(expected, by = c("group", "blood_draw", "blood_trait")) %>%
  filter(is.na(exp_normal) | own_low != exp_low | own_normal != exp_normal |
         own_high != exp_high | n_na != exp_na)
if (nrow(chk) > 0) {
  print(chk %>% select(group, blood_draw, blood_trait, own_low, own_normal, own_high, n_na,
                       exp_low, exp_normal, exp_high, exp_na), n = Inf, width = Inf)
  stop("Counts against our own interval do not match the first part of the table (rows above).")
}
message("Check passed: counts against our own interval match the first part of the table.")

# ---- Healthy-cohort columns ----
# Units typed above (used to convert the paper's values) should be the units of
# data S6, which is where the table's units are given
unit_diff <- pmc %>% select(blood_trait, unit_typed = unit) %>%
  inner_join(ref %>% select(blood_trait, unit), by = "blood_trait") %>%
  filter(coalesce(unit_typed, "") != coalesce(unit, ""))
if (nrow(unit_diff) > 0) {
  message("Unit labels differ from data S6 for these analytes (check they are the same unit):")
  print(unit_diff, n = Inf)
}

# Key columns identify the matching row of the first part; no healthy-cohort column
# may repeat one of its columns
stopifnot(length(intersect(mars_cols, names(data_S_REF_RANGES))) == 0)

data_S_REF_RANGES_MARS <- ours %>%
  transmute(blood_trait, group, blood_draw,
            DAP_n = n, DAP_median = median,
            DAP_low = low, DAP_normal = normal, DAP_high = high,
            DAP_below_MARS_healthy = sd_below, DAP_within_MARS_healthy = sd_within,
            DAP_above_MARS_healthy = sd_above, DAP_pct_within_MARS_healthy = pct_sd_within) %>%
  inner_join(pmc %>%
               transmute(blood_trait, measure_MARS,
                         MARS_ri_lower, MARS_ri_upper,
                         MARS_n          = as.integer(MARS_n),
                         MARS_median,
                         MARS_pct_low    = MARS_pct_below_ri,
                         MARS_pct_normal = MARS_pct_within_ri,
                         MARS_pct_high   = MARS_pct_above_ri,
                         MARS_mean, MARS_sd, MARS_healthy_source, MARS_healthy_lower, MARS_healthy_upper),
             by = "blood_trait") %>%
  arrange(match(blood_trait, ref$blood_trait)) %>%     # analyte order of data S6
  select(all_of(c(key_cols, mars_cols)))
stopifnot(nrow(data_S_REF_RANGES_MARS) == n_grp * nrow(pmc))

# Every row must match exactly one row of the first part
n_match <- data_S_REF_RANGES_MARS %>%
  left_join(data_S_REF_RANGES %>% count(across(all_of(key_cols)), name = "n_rows"), by = key_cols)
stopifnot(all(!is.na(n_match$n_rows) & n_match$n_rows == 1))

# For the text: the blood traits associated with breed lifespan, and the two markers of
# kidney function, against the healthy range (mean +/- 2 SD in the MARS cohort)
stat_message("Main text (creatinine and BUN; fig. S4) and data S6: our dogs within the healthy range (mean +/- 2 SD in the MARS cohort), first draw, blood traits associated with breed lifespan and kidney markers")
mars_first <- data_S_REF_RANGES_MARS %>% filter(group == "All dogs", blood_draw == "first")   # the text's main comparison
print(mars_first %>%
        filter(blood_trait %in% c(lifespan_traits, kidney_traits)) %>%
        select(measure_MARS, MARS_mean, MARS_sd, MARS_healthy_lower, MARS_healthy_upper, DAP_n,
               DAP_below_MARS_healthy, DAP_within_MARS_healthy, DAP_above_MARS_healthy,
               DAP_pct_within_MARS_healthy, DAP_median, MARS_median),
      width = Inf)
stat_message("Data S6: % of our dogs within the healthy range (all dogs, first draw), across ", nrow(mars_first), " analytes: median ",
        median(mars_first$DAP_pct_within_MARS_healthy, na.rm = TRUE), ", range ",
        min(mars_first$DAP_pct_within_MARS_healthy, na.rm = TRUE), " to ",
        max(mars_first$DAP_pct_within_MARS_healthy, na.rm = TRUE),
        " (", sum(!is.na(mars_first$DAP_pct_within_MARS_healthy)), " with a healthy range)")

# For the text: dogs that died vs surviving dogs at the last blood draw, against the healthy
# range: values within it, pooled over analytes, and the median across analytes
hr_last <- data_S_REF_RANGES_MARS %>%
  filter(blood_draw == "last", !is.na(DAP_within_MARS_healthy)) %>%
  group_by(group) %>%
  summarize(analytes = n(), values = sum(DAP_n), within = sum(DAP_within_MARS_healthy),
            pct_within_pooled = round(100 * within / values, 1),
            pct_within_median = median(DAP_pct_within_MARS_healthy), .groups = "drop")
stat_message("Data S6: healthy range, last blood draw, dogs that died vs surviving dogs")
print(hr_last, width = Inf)
# Total white-cell count: healthy range only (the interval printed in the paper is not used; see header)
print(mars_first %>% filter(blood_trait == "krt_cbc_total_wbcs") %>%
        select(measure_MARS, MARS_mean, MARS_sd, MARS_healthy_lower, MARS_healthy_upper, DAP_n,
               DAP_pct_within_MARS_healthy, DAP_median, MARS_median),
      width = Inf)

# ---- One table: the healthy-cohort columns are added to the matching rows ----
data_S_REF_RANGES <- data_S_REF_RANGES %>% left_join(data_S_REF_RANGES_MARS, by = key_cols)
stopifnot(sum(!is.na(data_S_REF_RANGES$MARS_mean)) == n_grp * n_mars,
          sum(!is.na(data_S_REF_RANGES$MARS_ri_lower)) == n_grp * n_mars_ri)
message(nrow(data_S_REF_RANGES), " rows, ", ncol(data_S_REF_RANGES), " columns; healthy-cohort columns filled in ",
        sum(!is.na(data_S_REF_RANGES$MARS_mean)), " rows, healthy-cohort interval in ",
        sum(!is.na(data_S_REF_RANGES$MARS_ri_lower)))

# Further statistics for the text are computed from this table by ../figure_scripts/plot_fig_S4_REF_RANGES.R

# ---- Output (reached only if every check passed) ----
write_supp_table(data_S_REF_RANGES, "data_S6_REF_RANGES")
compare_to_published(data_S_REF_RANGES, "raw_S6_REF_RANGES", "data S6",
                     keys = c("blood_trait", "group", "blood_draw"))

stats_end()   # close ../figures_stats log
