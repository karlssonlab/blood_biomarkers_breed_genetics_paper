# make.table_S2_SAMPLE_SIZES.R
# Build the table of the sets of dogs behind every analysis: the number of dogs, the set each is
# drawn from, which dogs it includes, which figure panels and supplementary tables use it, and
# which dogs are dropped in the analysis.
#
# Builds on: counts taken from other supplementary tables and caches, not recomputed here:
#   table S1 (weight prediction set), table S4 (photographed set), data S5 (single-breed ANOVA set), data S6 (reference
#   intervals, a check), data S8 and S9 (Breed Trait Score sets), data S10 (ancestry-adjusted
#   mortality set), all read from the published tables in ../figure_input_data/DAP_supp_data.rds;
#   and the caches of run.BLOOD_COAT_SHARE.R, run.COX_ANCESTRY_ADJUSTED.R and
#   run.BREED_EFFECTS_TRAIN_SINGLE.R. The other counts come from the per-dog data.
# DATA SOURCE: the Darwin's Ark GWAS sample sizes (darwins_ark_n) are typed in below: they are
#   from the published Darwin's Ark data used in the colocalization, which are not in the
#   supplementary data. The descriptions ("Included", "Used in", "Dropped in analysis") are
#   written in this script.
#
# Produces: table S2
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S5, S6, S8-S10, S13-S15; tables S1, S4;
#             table S2 for the comparison);
#           ../figure_input_data/DAP_gwas_input_data.rds;
#           ../figure_input_data/longitudinal_ldat.rds (longitudinalData2.addingCBC_chem_data5,
#             longitudinalData2);
#           caches/BLOOD_COAT_SHARE/coat_share_results.tsv;
#           caches/COX_ANCESTRY_ADJUSTED/cox_weight_ancestry.tsv;
#           caches/BREED_EFFECTS_TRAIN_SINGLE/breed_effects_train_single.tsv
# Writes:   ../supp_tables_reproduced/table_S2_SAMPLE_SIZES.tsv;
#           ../figures_stats/make.table_S2_SAMPLE_SIZES.stats.txt
# Run after: run.BLOOD_COAT_SHARE.R, run.COX_ANCESTRY_ADJUSTED.R, run.BREED_EFFECTS_TRAIN_SINGLE.R

suppressPackageStartupMessages(library(tidyverse))
source("util.cleaning.R")        # supp_data_rds, caches, load_ldat_rds(), dog_ancestry()
source("util.reproduce_supp.R")  # write_supp_table(), compare_to_published()
stats_begin("make.table_S2_SAMPLE_SIZES")

# ---- Settings ----
# Darwin's Ark GWAS sample sizes (external cohort used in the colocalization). The Darwin's Ark
# summary statistics are not in the supplementary data, so these are entered by hand from the
# GWAS inputs to the colocalization (Materials and Methods, "Colocalization of cystathionine and fur traits")
darwins_ark_n <- c(fur_length = 2819, fur_texture = 2753, height = 3074)
# fig. S9 individual-dog models: blood traits associated with breed lifespan at this FDR (data S9)
s9_fdr <- 0.05

# ---- Load data and helpers ----
dat <- readRDS(supp_data_rds); invisible(list2env(dat, .GlobalEnv))
seq_all <- raw_S14_SEQ_DOGS                      # before drop_excluded_dogs()
drop_excluded_dogs()                             # genetic analysis set
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

yes <- function(x) x %in% c("yes", "TRUE", TRUE, 1)
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
rng <- function(x) {
  x <- x[!is.na(x)]
  if (min(x) == max(x)) fmt(min(x)) else paste0(fmt(min(x)), "–", fmt(max(x)))
}

# ---- Base sets ----
n_enrolled <- nrow(raw_S13_DAP_ALL)
n_seq      <- nrow(seq_all)
gen        <- raw_S14_SEQ_DOGS
n_gen      <- nrow(gen)
# the breed ancestry table (after drop_excluded_dogs()) also holds dogs that are not in the
# sequenced set (e.g. reference-panel dogs); the breed ancestry set counts only dogs in the genetic
# analysis set
anc_ids    <- unique(as.character(raw_S15_BREED_ANC$dog_id))
anc_gen    <- intersect(anc_ids, as.character(gen$dog_id))
n_anc_seq  <- length(anc_gen)
stat_message(sprintf("Table S2 (breed ancestry set): %d dogs in the breed ancestry table, %d of them sequenced, %d in the genetic analysis set",
                     length(anc_ids), length(intersect(anc_ids, as.character(seq_all$dog_id))), n_anc_seq))
blood      <- gen %>% filter(yes(complete_blood_counts) | yes(serum_chemistry_panel) | yes(plasma_metabolites))
n_blood    <- nrow(blood)
# breed ANOVA set: dogs with the single_breed flag (includes owner-reported single-breed
# dogs kept with their reported breed), in breeds with at least 2 such dogs
sb_breeds  <- blood %>% filter(single_breed %in% c(1, TRUE)) %>% count(standardized_breed)
n_blood_sbflag <- sum(sb_breeds$n); n_br_ge2 <- sum(sb_breeds$n >= 2); n_sb_ge2 <- sum(sb_breeds$n[sb_breeds$n >= 2])
stat_message(sprintf(paste0("Table S2 (single-breed ANOVA set): %d single-breed dogs (single_breed flag) in %d breeds; ",
                            "%d breeds with at least 2 dogs (%d dogs), %d breeds with 1 dog"),
                     n_blood_sbflag, nrow(sb_breeds), n_br_ge2, n_sb_ge2, nrow(sb_breeds) - n_br_ge2))
n_scp      <- sum(yes(blood$serum_chemistry_panel))
n_met      <- sum(yes(blood$plasma_metabolites))
n_mort     <- sum(blood$in_mortality_hazard_analysis %in% c(1, TRUE))
stat_message(sprintf("Table S2 (check): sequenced dogs flagged in_mortality_hazard_analysis: %d in either mortality analysis", n_mort))

# mortality analyses use the longitudinal blood-draw data (not the genotypes), so they
# can include dogs that were not sequenced
ldat_cli <- load_ldat_rds("longitudinalData2.addingCBC_chem_data5")
ldat_met <- load_ldat_rds("longitudinalData2")
cli_ids <- unique(as.character(ldat_cli$dog_id)); met_ids <- unique(as.character(ldat_met$dog_id))
blood_ids <- as.character(blood$dog_id); gen_ids <- as.character(gen$dog_id)
n_mort_cli <- length(cli_ids); n_mort_met <- length(met_ids)
dead_cli <- unique(as.character(ldat_cli$dog_id[ldat_cli$death == "Dead"]))
dead_met <- unique(as.character(ldat_met$dog_id[ldat_met$death == "Dead"]))
stat_message(sprintf("Supplementary Methods and table S2 (blood trait deaths): %d dogs in the clinical analyte mortality analysis, %d in the metabolite analysis",
                     length(dead_cli), length(dead_met)))
long_ids <- union(cli_ids, met_ids); n_long <- length(long_ids)          # longitudinal set
n_long_notseq <- length(setdiff(long_ids, as.character(seq_all$dog_id)))
n_cli_notseq <- length(setdiff(cli_ids, gen_ids)); n_met_notseq <- length(setdiff(met_ids, gen_ids))
n_blood_not_cli <- length(setdiff(blood_ids, cli_ids))
n_cli_only_met  <- length(intersect(setdiff(blood_ids, cli_ids), met_ids))
stat_message(sprintf(paste0("Supplementary Methods and table S2 (blood trait mortality set): clinical %d dogs (%d not sequenced), metabolites %d dogs (%d not sequenced); ",
                            "%d blood-trait dogs not in the clinical data, %d of them in the metabolite data"),
                     n_mort_cli, n_cli_notseq, n_mort_met, n_met_notseq, n_blood_not_cli, n_cli_only_met))

# ---- Per-trait sample sizes ----
ph <- raw_S2_ALL_PHENOS
n_by_cat <- ph %>% group_by(paper_phenotype_category) %>%
  summarise(n_traits = n(), n_min = min(sample_size), n_max = max(sample_size), .groups = "drop")
stat_note("Table S2: per-trait sample sizes by category", n_by_cat)
cat_rng <- function(cat) rng(ph$sample_size[ph$paper_phenotype_category == cat])
surv <- ph %>% filter(!paper_phenotype_category %in% c("Clinical analytes", "Plasma metabolites"))

# ---- Analysis sets ----
anova_b <- raw_S5_ANOVA %>% filter(str_detect(model, "^breed"), str_detect(Effect, "breed"))
cs <- read_tsv(coat_share_tsv, show_col_types = FALSE)
bts <- raw_S8_LMER %>% group_by(phenotype) %>%
  summarise(dogs = first(num_dogs), breeds = n_distinct(breed), .groups = "drop")
fifty <- raw_S4_FIFTY_FUR
# last-draw reference-interval comparison: dogs that died and surviving dogs, at their last blood draw
ri_last <- raw_S6_REF_RANGES %>% filter(blood_draw == "last")
ri_dead_max <- max(ri_last$DAP_n[ri_last$group == "Deceased dogs"], na.rm = TRUE)
ri_surv_max <- max(ri_last$DAP_n[ri_last$group == "Surviving dogs"], na.rm = TRUE)
stat_message(sprintf("Table S2 (check against data S6): reference intervals, last draw: up to %d dogs that died and %d surviving dogs",
                     ri_dead_max, ri_surv_max))
# the last-draw comparison uses the clinical analyte mortality dogs, so it has no row of its own
if (ri_dead_max + ri_surv_max != n_mort_cli)
  warning("Last-draw reference intervals (", ri_dead_max + ri_surv_max,
          " dogs) do not match the clinical analyte mortality dogs (", n_mort_cli,
          "): they may need their own row in this table", call. = FALSE)
max_cli <- max(ph$sample_size[ph$paper_phenotype_category == "Clinical analytes"])
max_met <- max(ph$sample_size[ph$paper_phenotype_category == "Plasma metabolites"])
# GWAS samples: dogs with the trait and complete GWAS covariates (age, weight, hours fasted, sex),
# from the GWAS input file; dogs missing hours fasted (or absent from the covariate table) are
# dropped, which explains why the largest GWAS samples are below the number of dogs measured
gwas_in <- readRDS(gwas_input_rds)
gwas_drop <- imap_dfr(list(`plasma metabolites` = c("gwas_metabolites", "gwas_metabolite_covar", "gwas_metabolite_sex"),
                           `chemistry panel`    = c("gwas_blood_chem", "gwas_blood_covar_chem", "gwas_blood_sex"),
                           `blood counts`       = c("gwas_blood_cbc", "gwas_blood_covar_cbc", "gwas_blood_sex")),
  function(k, nm) {
    tr <- gwas_in[[k[1]]]; cv <- gwas_in[[k[2]]]; sx <- gwas_in[[k[3]]]
    ok <- tr$dog_id %in% cv$dog_id[complete.cases(cv)] & tr$dog_id %in% sx$dog_id[complete.cases(sx)]
    tibble(panel = nm, dogs_measured = n_distinct(tr$dog_id), not_in_covariate_table = sum(!tr$dog_id %in% cv$dog_id),
           missing_hours_fasted = sum(tr$dog_id %in% cv$dog_id[is.na(cv$hours_fasted)]),
           complete = sum(ok), sequenced_complete = sum(ok & as.character(tr$dog_id) %in% as.character(seq_all$dog_id)))
  })
stat_note(paste0("Table S2 (GWAS sets): dogs measured, dropped for missing covariates, and remaining ",
                 "(largest per-trait GWAS samples should match sequenced_complete)"),
          gwas_drop %>% as.data.frame())
gwas_drop_txt <- "Any dog missing a covariate (age, weight, sex or hours fasted)"

# split blood-trait analyses by trait type (clinical analytes vs plasma metabolites)
CA <- "Clinical analytes"; PM <- "Plasma metabolites"
cat_of <- function(x) {
  v <- ph$paper_phenotype_category[match(x, ph$phenotype)]
  stopifnot(!anyNA(v))
  v
}
anova_b <- anova_b %>% mutate(cat = cat_of(phenotype))
bts     <- bts %>% mutate(cat = cat_of(phenotype))
cox     <- raw_S10_COX_HAZ %>% mutate(cat = cat_of(phenotype))
by_cat  <- function(df, cat_name, col) df[[col]][df$cat == cat_name]
cs$cat  <- cs$paper_phenotype_category
# "Dropped" text for per-trait sizes: only when the number of dogs actually varies by trait
# (all profiled dogs have every metabolite, so metabolite sets usually drop no one this way).
# No blood-trait dog is missing age, sex, sterilization status or weight, so covariates drop no one.
trait_drop <- function(n, what = "trait") {
  if (n_distinct(n[!is.na(n)]) > 1) paste0("Dogs without a value for that ", what, " (the number varies by ", what, ")") else ""
}
join_drop <- function(...) { x <- c(...); paste(x[x != ""], collapse = "; ") }
# ancestry-predicted weight: adult dogs per group, from the size-prediction table
# (raw_S1_SIZE_PRED; the predicted-weight row carries the set's n)
sp <- raw_S1_SIZE_PRED %>% filter(term == "pred_weight")
sp_n <- setNames(as.integer(sp$n), as.character(sp$set))
n_pw_single <- sp_n[["Single-breed dogs (age > 2 years)"]]; n_pw_mixed <- sp_n[["Mixed-breed dogs (age > 2 years)"]]
stat_message(sprintf("Table S2 (weight prediction set; table S1): ancestry-predicted weight, %d single-breed and %d mixed-breed adult dogs", n_pw_single, n_pw_mixed))
# mortality by own weight and ancestry-predicted lifespan (run.COX_ANCESTRY_ADJUSTED.R, wt_dogs;
# numbers from its cache)
cwa <- read_tsv(file.path(cox_ancestry_dir, "cox_weight_ancestry.tsv"), show_col_types = FALSE)
stopifnot(n_distinct(cwa$n_dogs) == 1, n_distinct(cwa$deaths) == 1)
n_cwa <- cwa$n_dogs[1]; d_cwa <- cwa$deaths[1]
stat_message(sprintf("Main text and Supplementary Text (body weight and mortality): weight and ancestry-predicted lifespan model, %d dogs, %d deaths", n_cwa, d_cwa))
# the own-weight and ancestry-predicted lifespan model uses the same dogs as the ancestry-adjusted
# metabolite mortality models (dogs with plasma metabolites and ancestry from breeds with a known
# lifespan, all of which also have a known weight), so it is reported in that row
n_pm_adj <- unique(raw_S10_COX_HAZ$n_dogs_ancestry_models[
  ph$paper_phenotype_category[match(raw_S10_COX_HAZ$phenotype, ph$phenotype)] == "Plasma metabolites"])
if (!identical(as.numeric(n_pm_adj), as.numeric(n_cwa)))
  stop("Weight and ancestry-predicted lifespan model (", n_cwa, " dogs) does not match the ancestry-adjusted ",
       "metabolite mortality set (", paste(n_pm_adj, collapse = ", "), " dogs); it needs its own row in table S2")

# Fig. 5C: breed effects learned from single-breed dogs (training) and applied to mixed-breed dogs
# (test), per blood trait. Dogs as in run.BREED_EFFECTS_TRAIN_SINGLE.R (grp; trait_dogs());
# numbers from its cache.
ts <- read_tsv(file.path(train_single_dir, "breed_effects_train_single.tsv"), show_col_types = FALSE)
stat_message(sprintf("Fig. 5C, per trait (%d traits): %s single-breed training dogs in %s breeds; %s mixed-breed test dogs",
                     nrow(ts), rng(ts$n_single.breed), rng(ts$n_breeds_trained), rng(ts$n_mixed.breed)))

# fig. S9, individual dogs: dogs with a blood trait, breed ancestry (dog_ancestry()) and a dog group
# as in Fig. 1, as in plot_fig_S9_BRACHY.R (dog_group; trait_dogs and anc_dist). The per-trait
# models also need age, sex and weight (dd0), for the traits associated with breed lifespan
# (life_traits: lifespan effect at FDR <= s9_fdr in data S9).
dog_chr <- function(x) as.character(as.integer(as.numeric(x)))
s9_panels <- list(
  list(traits = gwas_in$gwas_metabolites, covar = gwas_in$gwas_metabolite_covar, sex = gwas_in$gwas_metabolite_sex),
  list(traits = gwas_in$gwas_blood_chem,  covar = gwas_in$gwas_blood_covar_chem,  sex = gwas_in$gwas_blood_sex),
  list(traits = gwas_in$gwas_blood_cbc,   covar = gwas_in$gwas_blood_covar_cbc,   sex = gwas_in$gwas_blood_sex))
s9_group <- convert_yesno_to_logical(raw_S14_SEQ_DOGS) %>%
  transmute(dog_id = dog_chr(dog_id), mixed = !(single_breed %in% TRUE), max_pct = as.numeric(max_percent_ancestry)) %>%
  distinct(dog_id, .keep_all = TRUE) %>%
  filter(!(mixed & is.na(max_pct)))
s9_anc_ids <- unique(dog_ancestry()$dog_id)   # as in plot_fig_S9_BRACHY.R
s9_trait_ids <- unique(unlist(map(s9_panels, ~ dog_chr(.x$traits$dog_id))))
s9_dogs <- s9_group %>% filter(dog_id %in% s9_anc_ids, dog_id %in% s9_trait_ids)
s9_life <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  filter(Effect == "lifespan", as.numeric(p_adj_fdr.meta) <= s9_fdr,
         phenotype %in% ph$phenotype[ph$paper_phenotype_category %in% c(CA, PM)]) %>%
  pull(phenotype) %>% unique()
s9_trait_n <- map_int(s9_life, function(t) {
  pan <- purrr::detect(s9_panels, ~ t %in% names(.x$traits))
  pan$traits %>% transmute(dog_id = dog_chr(dog_id), v = as.numeric(.data[[t]])) %>% filter(!is.na(v)) %>%
    inner_join(pan$covar %>% transmute(dog_id = dog_chr(dog_id), age = as.numeric(age_years),
                                       weight = as.numeric(weight_kg)), by = "dog_id") %>%
    inner_join(pan$sex %>% transmute(dog_id = dog_chr(dog_id), sex = sex_class), by = "dog_id") %>%
    filter(dog_id %in% s9_anc_ids, dog_id %in% s9_group$dog_id, !is.na(age), !is.na(weight), !is.na(sex)) %>%
    nrow()
})
stat_message(sprintf("Fig. S9 and table S2 (individual-dog brachycephalic ancestry set): %d dogs (%d mixed-breed); per-trait models (%d traits): %s dogs",
                     nrow(s9_dogs), sum(s9_dogs$mixed), length(s9_life), rng(s9_trait_n)))
stat_message(sprintf(paste0("Main text and table S2 (blood trait GWAS): clinical analytes up to %d dogs (%d with a chemistry panel); ",
                            "plasma metabolites up to %d dogs (%d profiled)"),
                     max_cli, n_scp, max_met, n_met))

# ---- Table rows ----
# Each row is one of five sets of dogs ("pool": Enrolled cohort, Sequenced set, Survey trait GWAS
# set, Blood traits set, Blood trait mortality set), a subset of one used in an analysis, or an external
# cohort (pool "External cohorts"). "set" is the row's key: the pool's name on the pool's own row,
# otherwise the subset's name.
# exceptions ("Dropped in analysis"): only what the "included" description does not already imply.
S2 <- tribble(
  ~pool, ~set, ~dogs, ~breeds, ~exceptions,
  "Enrolled cohort", "Enrolled cohort", fmt(n_enrolled), "", "",
  "Sequenced set", "Sequenced set", fmt(n_gen), "",
    paste0(n_seq - n_gen, " sequenced dog", if (n_seq - n_gen != 1) "s",
           " without a recorded age at enrollment (kept in the genetic relationship matrix, ", fmt(n_seq), " dogs)"),
  "Sequenced set", "Weight prediction set", fmt(n_pw_single + n_pw_mixed), "",
    "Single-breed dogs whose breed has no standard weight",
  "Sequenced set", "Breed ancestry set", fmt(n_anc_seq), "", "",
  "Survey trait GWAS set", "Survey trait GWAS set", rng(surv$sample_size), "",
    "Any dog without a response to the question",
  "Blood traits set", "Blood traits set", fmt(n_blood), "", "",
  "Blood traits set", "Clinical analyte GWAS set", cat_rng(CA), "", gwas_drop_txt,
  "Blood traits set", "Plasma metabolite GWAS set", cat_rng(PM), "", gwas_drop_txt,
  "Blood traits set", "Blood trait single-breed ANOVA set",
    rng(anova_b$num_dogs), rng(anova_b$num_breeds),
    join_drop("Breeds with only 1 dog", trait_drop(anova_b$num_dogs)),
  "Blood traits set", "Blood trait Breed Trait Score set",
    rng(bts$dogs), rng(bts$breeds), trait_drop(bts$dogs),
  "Blood traits set", "Breed effect training set", rng(ts$n_single.breed), rng(ts$n_breeds_trained),
    trait_drop(ts$n_single.breed),
  "Blood traits set", "Breed effect test set", rng(ts$n_mixed.breed), "", trait_drop(ts$n_mixed.breed),
  "Blood traits set", "Blood trait fur type set", rng(cs$n_dogs), rng(cs$n_breeds),
    "Breeds without a fur type in the breed standard, or classified as variable for furnishings or fur length",
  "Blood traits set", "Individual-dog brachycephalic ancestry set", fmt(nrow(s9_dogs)), "",
    "For each trait, dogs without that trait, age, sex or weight",
  "Blood traits set", "Photographed set", fmt(nrow(fifty)), "", "",
  # mortality uses the longitudinal blood-draw data, not the genotypes, so the blood trait mortality set
  # is drawn from the enrolled cohort and includes dogs that were not sequenced
  "Blood trait mortality set", "Blood trait mortality set", fmt(n_long), "", "",
  "Blood trait mortality set", "Blood trait deaths", fmt(length(union(dead_cli, dead_met))), "", "",
  "Blood trait mortality set", "Blood trait ancestry-adjusted mortality set",
    rng(cox$n_dogs_ancestry_models), "", "Dogs with no ancestry from a breed with a known lifespan",
  "External cohorts", "Darwin's Ark GWAS cohort", rng(darwins_ark_n), "", ""
)
stopifnot(!anyDuplicated(S2$set))

# ---- How each row's dogs are selected from its set ----
included <- c(
  "Enrolled cohort"                                   = "All dogs enrolled by the end of 2023",
  "Blood trait mortality set"                         = paste0("Dogs with at least one blood draw and follow-up records, sequenced or not (",
                                                               fmt(n_long_notseq), " not sequenced)"),
  "Blood trait deaths"                                = paste0("Dogs in the blood trait mortality set that died during follow-up (", fmt(length(dead_cli)),
                                                               " with clinical analytes, ", fmt(length(dead_met)), " with plasma metabolites)"),
  "Blood trait ancestry-adjusted mortality set"       = paste0("Dogs with blood traits and breed ancestry results (",
                                                               rng(by_cat(cox, CA, "n_dogs_ancestry_models")), " with clinical analytes; ",
                                                               rng(by_cat(cox, PM, "n_dogs_ancestry_models")), " with plasma metabolites, ",
                                                               fmt(d_cwa), " deaths)"),
  "Breed effect training set"                         = "Single-breed dogs with the blood trait, age, sex, weight and breed ancestry results",
  "Breed effect test set"                             = "Mixed-breed dogs (simple and complex mixes) with the blood trait, age, sex, weight and breed ancestry results",
  "Individual-dog brachycephalic ancestry set"        = "Dogs with blood traits and breed ancestry results",
  "Sequenced set"                                     = "Dogs that were sequenced and passed genotype quality control",
  "Weight prediction set"                             = "Adult dogs (older than 2 years) with weight, sex, sterilization status and, for mixed-breed dogs, breed ancestry results",
  "Breed ancestry set"                                = "Dogs with breed ancestry results",
  "Survey trait GWAS set"                             = "Dogs with survey data",
  "Blood traits set"                                  = paste0("Dogs with blood traits (",
                                                               fmt(sum(yes(blood$complete_blood_counts) | yes(blood$serum_chemistry_panel))),
                                                               " with clinical analytes, ", fmt(n_met), " with plasma metabolites)"),
  "Clinical analyte GWAS set"                         = "Dogs with clinical analytes",
  "Plasma metabolite GWAS set"                        = "Dogs with plasma metabolites",
  "Blood trait single-breed ANOVA set"                = paste0("Single-breed dogs with blood traits (",
                                                               rng(by_cat(anova_b, CA, "num_dogs")), " for clinical analytes, ",
                                                               rng(by_cat(anova_b, PM, "num_dogs")), " for plasma metabolites)"),
  "Blood trait fur type set"                          = "Single-breed dogs with blood traits",
  "Blood trait Breed Trait Score set"                 = paste0("Dogs (single- and mixed-breed) with blood traits and breed ancestry results (",
                                                               rng(by_cat(bts, CA, "dogs")), " for clinical analytes, ",
                                                               rng(by_cat(bts, PM, "dogs")), " for plasma metabolites)"),
  "Photographed set"                                  = "Dogs with blood traits and an owner-submitted photograph",
  "Darwin's Ark GWAS cohort"                          = "Genotyped dogs in the published Darwin's Ark data with owner-reported fur length, fur texture or height (the number varies by trait)"
)
missing_incl <- setdiff(S2$set, names(included))
if (length(missing_incl)) stop("No 'included' entry for: ", paste(missing_incl, collapse = ", "))
S2 <- S2 %>% mutate(included = unname(included[set]), .after = set)

# ---- Figure panels and supplementary tables that use each set ----
# Taken from the figure scripts (what each panel reads).
used_in <- c(
  "Enrolled cohort"                                   = "Fig. S1A, C (comparison with the sequenced dogs); data S13",
  "Sequenced set"                                     = "Fig. 1C–E; fig. S1A, C, D; fig. S2A–C; fig. S13; genetic relationship matrix for heritability and GWAS; data S14",
  "Weight prediction set"                             = "Fig. 1D, E (R² labels); fig. S2D; table S1",
  "Breed ancestry set"                                = "Fig. 1B; fig. S2A, C; fig. S13; data S15",
  "Survey trait GWAS set"                             = "Fig. 1A (surveys); Fig. 2 (survey traits); fig. S1C; fig. S3A; fig. S5; data S1–S3",
  "Blood traits set"                                  = "Fig. 1A (blood traits); fig. S1C; fig. S13 (dogs with blood traits)",
  "Clinical analyte GWAS set"                         = "Fig. 2 (blood traits); fig. S5; fig. S7; data S2–S4",
  "Plasma metabolite GWAS set"                        = "Fig. 2 (blood traits); Fig. 4A–C (cystathionine); fig. S5; fig. S6 (tryptophan); fig. S7; data S2–S4",
  "Blood trait single-breed ANOVA set"                = "Fig. 3A–F (Fig. 3F clinical analytes only); data S5",
  "Blood trait Breed Trait Score set"                 = "Fig. 4G (cystathionine); Fig. 5A, B, F; Fig. 6A, B; fig. S8; fig. S9; fig. S10C; fig. S12 (plasma metabolites); fig. S13 (modeled breeds); data S8, S9, S11",
  "Blood trait fur type set"                          = "Fig. 4E",
  "Photographed set"                                  = "Fig. 4D; table S4",
  "Blood trait mortality set"                         = "Fig. 5D–F; Fig. 6C, D; fig. S3B–D and fig. S4 (reference intervals); fig. S8C; fig. S10A, C; fig. S11; fig. S12A; data S6, S10, S11 (mortality analyses)",
  "Blood trait deaths"                                = "Fig. 1A (dogs that died); fig. S1B (cause of death); fig. S4 (deceased dogs, last draw)",
  "Blood trait ancestry-adjusted mortality set"       = "Fig. S10B; table S5; data S10 (ancestry-adjusted columns); own weight and ancestry-predicted lifespan vs mortality (main text; Supplementary Text, Body weight and mortality)",
  "Breed effect training set"                         = "Fig. 5C (breed effects estimated)",
  "Breed effect test set"                             = "Fig. 5C (breed effects applied)",
  "Individual-dog brachycephalic ancestry set"        = "Supplementary Text (Brachycephalic breeds and the blood traits associated with breed lifespan)",
  "Darwin's Ark GWAS cohort"                          = "Fig. 4C (colocalization)"
)
missing_used <- setdiff(S2$set, names(used_in))
if (length(missing_used)) stop("No 'used_in' entry for: ", paste(missing_used, collapse = ", "))
S2 <- S2 %>% mutate(used_in = unname(used_in[set]), .after = included)
# the set each row's dogs are drawn from: a top-level set's parent, or, for an analysis set, its top-level set
parent_of <- c("Sequenced set" = "Enrolled cohort", "Survey trait GWAS set" = "Sequenced set",
               "Blood traits set" = "Sequenced set", "Blood trait mortality set" = "Enrolled cohort")
S2 <- S2 %>% mutate(drawn_from = case_when(set == pool & pool %in% names(parent_of) ~ unname(parent_of[pool]),
                                            set == pool | pool == "External cohorts" ~ "",
                                            TRUE ~ pool), .before = included)

# ---- Single-breed and mixed-breed counts (owner-reported breed status) ----
# Logged, not written to the table. Sequenced dogs from data S14; dogs that were not sequenced (in
# the mortality analyses) from data S13, which codes single-breed dogs as "purebred". The counts
# are maxima for the per-trait sets without dog-level lists (Breed Trait Scores, ancestry-adjusted
# mortality); blank for the blood trait GWAS; "–" (not applicable) for external cohorts.
status_of <- seq_all %>% transmute(dog_id = as.character(dog_id), Breed_Status)
status_of <- bind_rows(status_of,
  raw_S13_DAP_ALL %>% transmute(dog_id = as.character(dog_id),
                                Breed_Status = recode(Breed_Status, purebred = "single breed")) %>%
    filter(!dog_id %in% status_of$dog_id))
sb_mb <- function(ids) {
  st <- status_of$Breed_Status[match(as.character(ids), status_of$dog_id)]
  c(single = sum(st == "single breed", na.rm = TRUE), mixed = sum(st == "mixed breed", na.rm = TRUE))
}
ids_with <- function(col) as.character(blood$dog_id[yes(blood[[col]])])
enr <- table(raw_S13_DAP_ALL$Breed_Status)
counts <- list(
  "Enrolled cohort"                                   = c(single = enr[["purebred"]], mixed = enr[["mixed breed"]]),
  "Sequenced set"                                     = sb_mb(gen$dog_id),
  "Weight prediction set"                             = c(single = n_pw_single, mixed = n_pw_mixed),
  "Breed ancestry set"                                = sb_mb(anc_gen),
  "Survey trait GWAS set"                             = sb_mb(gen$dog_id[yes(gen$survey_data)]),
  "Blood traits set"                                  = sb_mb(blood$dog_id),
  "Blood trait single-breed ANOVA set"                = c(single = max(anova_b$num_dogs), mixed = 0),
  "Blood trait fur type set"                          = c(single = max(cs$n_dogs), mixed = 0),
  # maxima possible for per-trait sets without dog-level lists:
  "Blood trait Breed Trait Score set"                 = sb_mb(intersect(blood_ids, anc_gen)),   # blood traits set dogs with breed ancestry results
  "Blood trait ancestry-adjusted mortality set"       = sb_mb(intersect(long_ids, anc_ids)),   # mortality dogs with breed ancestry results
  "Breed effect training set"                         = c(single = max(ts$n_single.breed), mixed = 0),
  "Breed effect test set"                             = c(single = 0, mixed = max(ts$n_mixed.breed)),
  "Individual-dog brachycephalic ancestry set"        = c(single = sum(!s9_dogs$mixed), mixed = sum(s9_dogs$mixed)),
  "Blood trait mortality set"                         = sb_mb(long_ids),
  "Blood trait deaths"                                = sb_mb(union(dead_cli, dead_met)),
  "Photographed set"                                  = c(single = sum(fifty$single_breed %in% c(TRUE, "TRUE", "yes", 1)),
                                                          mixed  = sum(!fifty$single_breed %in% c(TRUE, "TRUE", "yes", 1)))
)
cnt <- tibble(set = names(counts),
              single_breed = map_chr(counts, ~ fmt(.x[["single"]])),
              mixed_breed  = map_chr(counts, ~ fmt(.x[["mixed"]])))
# "up to" for the single-breed ANOVA, fur type and ancestry-adjusted mortality sets, where the
# counts are maxima (num_part() removes it again below)
cnt <- cnt %>% mutate(across(c(single_breed, mixed_breed),
  ~ if_else(str_detect(set, "single-breed ANOVA set|fur type set|ancestry-adjusted mortality set") & .x != "0",
            paste("up to", .x), .x)))
S2 <- S2 %>% left_join(cnt, by = "set") %>%
  mutate(across(c(single_breed, mixed_breed), ~ replace_na(.x, ""))) %>%
  relocate(mixed_breed, single_breed, .before = breeds)

# ---- Numbers as numbers ----
# dogs, single_breed, mixed_breed: the maximum for each set (integer). dogs_range: the range when
# the number varies between analyses (e.g. traits), blank otherwise. breeds: a number, or a range
# as text when it varies (a list column: a number or a string per cell).
num_part <- function(x, which) {
  x <- str_remove_all(str_remove(x, "^up to "), ",")
  parts <- str_split_fixed(x, "–", 2)
  v <- if (which == "min") parts[, 1] else if_else(parts[, 2] == "", parts[, 1], parts[, 2])
  suppressWarnings(as.integer(v))
}
range_txt <- function(x) {
  lo <- num_part(x, "min"); hi <- num_part(x, "max")
  if_else(!is.na(lo) & lo != hi, paste0(fmt(lo), "–", fmt(hi)), "")
}
num_or_range <- function(x) {
  lo <- num_part(x, "min"); hi <- num_part(x, "max")
  map2(lo, hi, function(l, h) if (is.na(l)) NA else if (l == h) l else paste0(l, "–", h))
}
S2 <- S2 %>%
  mutate(dogs_range = range_txt(dogs), dogs = num_part(dogs, "max"),
         single_breed = num_part(single_breed, "max"), mixed_breed = num_part(mixed_breed, "max"),
         breeds = num_or_range(breeds)) %>%
  select(pool, set, drawn_from, included, used_in, exceptions, dogs, dogs_range, single_breed, mixed_breed, breeds)
# Individual-dog brachycephalic ancestry set: Dogs (max) is the whole set; Dogs (range) is the
# per-trait models (fig. S9 log), which can stop short of the whole set
S2 <- S2 %>% mutate(dogs_range = if_else(set == "Individual-dog brachycephalic ancestry set" & min(s9_trait_n) != max(s9_trait_n),
                                         paste0(fmt(min(s9_trait_n)), "–", fmt(max(s9_trait_n))), dogs_range))
# "–" where single- and mixed-breed counts do not apply (list columns: a number or text per cell)
na_sets <- S2$set[S2$pool == "External cohorts"]
S2 <- S2 %>% mutate(across(c(single_breed, mixed_breed), ~ map2(.x, set, function(v, s) if (s %in% na_sets) "–" else v)))

# ---- Output table ----
# Column headers without underscores. "pool" is not written; single- and mixed-breed counts and
# breeds are logged but not written, to keep the table simple.
out_cols <- setdiff(names(S2), c("pool", "single_breed", "mixed_breed", "breeds"))
headers <- c(set = "Dog set", drawn_from = "Drawn from", included = "Included", used_in = "Used in", dogs = "Dogs (max)",
             dogs_range = "Dogs (range)", exceptions = "Dropped in analysis")
stopifnot(identical(sort(names(headers)), sort(out_cols)))
S2_out <- S2 %>% select(all_of(out_cols)) %>% rename_with(~ unname(headers[.x]))
stat_note("Table S2 (logged only, not written to the table): single-breed and mixed-breed dogs (max) and breeds per dog set",
          S2 %>% transmute(set, single_breed = map_chr(single_breed, as.character),
                           mixed_breed = map_chr(mixed_breed, as.character), breeds = map_chr(breeds, as.character)))
cat("---- Table S2: dog sets ----\n"); print(S2_out, n = Inf, width = Inf); cat("\n")   # all rows and columns

# ---- Output ----
write_supp_table(S2_out, "table_S2_SAMPLE_SIZES")
compare_to_published(S2_out, "raw_S2_SAMPLE_SIZES", "table S2", keys = "Dog set", supp = dat)

stats_end()
