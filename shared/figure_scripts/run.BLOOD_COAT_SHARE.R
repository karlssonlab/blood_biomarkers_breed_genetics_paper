# run.BLOOD_COAT_SHARE.R
# For each blood trait, how much of the breed effect is accounted for by the breed's coat type
# (breed standard, data S12: furnishings yes/no + fur length short/medium/long).
#
# Coat type is a property of the breed, so it is nested in breed and cannot enter the breed ANOVA
# alongside breed. Instead, separately for each blood trait (plasma metabolites and clinical
# analytes, data S2):
#   - single-breed dogs (data S14) with the trait: trait in SD units (in all of them); then, in
#     those with age, sex class and weight, residuals after age, sex class and weight (both steps
#     before the coat-type filter below)
#   - dogs of breeds with a coat type (furnishings yes/no and fur length short/medium/long; breeds
#     classed "variable" or unclassed are left out)
#   - adjusted R2 of breed (one level per breed) and of coat type (furnishings + length)
#   - coat-type share of the breed effect = adjusted R2 coat / adjusted R2 breed, bounded to 0-1
#     (NA when the breed adjusted R2 is <= 0)
#   - breed after coat type: F test of the breed model vs the coat-type model (nested), i.e.
#     whether breed explains more than coat type does
# Significance (Benjamini-Hochberg FDR across all blood traits, for each test):
#   - breed: F test, breed model vs intercept only
#   - coat type, dog level: F test, coat-type model vs intercept only. Anticonservative, because
#     dogs of the same breed share a coat type and are not independent.
#   - coat type, breed level (used for Fig. 4E): permutation test. Coat types are shuffled among
#     breeds (each breed keeps its dogs and gets another breed's coat type) and the coat-type model
#     is refitted; p = (number of permutations that explain at least as much variance as the
#     observed coat types + 1) / (n_perm + 1), i.e. whether coat type explains more than a random
#     grouping of the same breeds.
# Takes about 1 minute, mostly the n_perm permutations per trait.
#
# Produces: the coat-share table behind Fig. 4E, the cystathionine variance partition in the
#           main text and the numbers of dogs and breeds in the supplementary methods (all logged
#           by plot_fig_4_FUR.R via plot_fig_4_panel_COAT_SHARE.R); no stats log of its own. The
#           counts of significant traits printed to the console are also logged there (breed
#           effect and breed-level permutation); the dog-level coat-type count is not used in the paper.
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S12, S14);
#           ../figure_input_data/DAP_gwas_input_data.rds (trait, covariate and sex tables)
# Writes:   caches/BLOOD_COAT_SHARE/coat_share_results.tsv (one row per blood trait)
# Run after: nothing. Also run by plot_fig_4_panel_COAT_SHARE.R when the cache is missing.

suppressPackageStartupMessages(library(tidyverse))
if (!exists("txt_mm")) source("util.cleaning.R")

# ---- Settings ----
max_breed_fdr <- 0.05   # breed effect significant at this FDR
max_coat_fdr  <- 0.05   # coat type significant at this FDR (breed-level permutation)
n_perm <- 10000         # permutations per trait (smallest possible p = 1 / (n_perm + 1)); written to
                        # the cache (column n_perm) and checked by plot_fig_4_FUR.R against coat_n_perm
set.seed(1)             # seed for the permutations

# ---- Data ----
if (!exists("raw_S14_SEQ_DOGS") || !exists("raw_S12_BREED_PHENOS")) {
  dat <- readRDS(supp_data_rds); invisible(list2env(dat, .GlobalEnv))
}
drop_excluded_dogs()
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)
gwas <- readRDS(gwas_input_rds)
norm_breed <- function(x) str_squish(tolower(str_replace_all(x, "_", " ")))   # breed names as keys for the join

# Breed coat type (data S12), single-breed dogs (data S14) and the blood traits (data S2)
fur <- raw_S12_BREED_PHENOS %>%
  transmute(breed = norm_breed(breed), furnishings, length) %>% distinct(breed, .keep_all = TRUE)
single <- raw_S14_SEQ_DOGS %>%
  filter(Breed_Status == "single breed", !is.na(standardized_breed)) %>%
  transmute(dog_id = as.character(dog_id), breed = norm_breed(standardized_breed))
blood_traits <- raw_S2_ALL_PHENOS %>%
  filter(paper_phenotype_category %in% c("Plasma metabolites", "Clinical analytes")) %>%
  select(phenotype, plot_label, paper_phenotype_category)

# Trait table, covariates and sex for each blood panel: plasma metabolites, and the clinical
# analytes of the chemistry panel and of the complete blood count
panels <- list(
  list(traits = gwas$gwas_metabolites, covar = gwas$gwas_metabolite_covar, sex = gwas$gwas_metabolite_sex),
  list(traits = gwas$gwas_blood_chem,  covar = gwas$gwas_blood_covar_chem,  sex = gwas$gwas_blood_sex),
  list(traits = gwas$gwas_blood_cbc,   covar = gwas$gwas_blood_covar_cbc,   sex = gwas$gwas_blood_sex)
)

# ---- Coat-type share of the breed effect, per trait ----
# One row of results for one trait; pan = one element of panels
coat_share <- function(trait, pan) {
  cov <- pan$covar %>% transmute(dog_id = as.character(dog_id), age_years, weight_kg) %>%
    left_join(pan$sex %>% transmute(dog_id = as.character(dog_id), sex_class), by = "dog_id")
  d <- single %>%
    inner_join(pan$traits %>% transmute(dog_id = as.character(dog_id), v = as.numeric(.data[[trait]])), by = "dog_id") %>%
    filter(!is.na(v)) %>% mutate(z = (v - mean(v)) / sd(v)) %>%
    inner_join(cov, by = "dog_id") %>%
    filter(!is.na(age_years), !is.na(weight_kg), !is.na(sex_class))
  d$y <- resid(lm(z ~ age_years + sex_class + weight_kg, data = d))   # before the coat-type filter below
  d <- d %>% inner_join(fur, by = "breed") %>%
    filter(furnishings %in% c("yes", "no"), length %in% c("short", "medium", "long")) %>%
    mutate(breed = factor(breed), furnishings = factor(furnishings), length = factor(length))
  n <- nrow(d); tss <- sum((d$y - mean(d$y))^2)
  adj <- function(m) 1 - (sum(resid(m)^2) / (n - m$rank)) / (tss / (n - 1))   # adjusted R2
  m_b <- lm(y ~ breed, data = d)
  m_c <- lm(y ~ furnishings + length, data = d)
  a_b <- adj(m_b); a_c <- adj(m_c)
  fs <- summary(m_b)$fstatistic   # breed vs intercept only
  fc <- summary(m_c)$fstatistic   # coat type vs intercept only (dog level)
  # breed after coat type (nested models)
  rss_b <- sum(resid(m_b)^2); rss_c <- sum(resid(m_c)^2)
  df1 <- m_b$rank - m_c$rank; df2 <- n - m_b$rank
  f_bc <- ((rss_c - rss_b) / df1) / (rss_b / df2)
  # breed-level permutation: shuffle coat types among breeds, refit coat model
  bt <- d %>% distinct(breed, furnishings, length)
  ss_obs <- tss - sum(resid(m_c)^2)
  idx <- match(d$breed, bt$breed)
  Xb  <- model.matrix(~ furnishings + length, data = bt)   # coat-type design, one row per breed
  ss_perm <- vapply(seq_len(n_perm), function(i) {
    X <- Xb[sample(nrow(bt)), , drop = FALSE][idx, , drop = FALSE]
    tss - sum(.lm.fit(X, d$y)$residuals^2)
  }, numeric(1))
  tibble(phenotype = trait, n_dogs = n, n_breeds = nlevels(d$breed),
         adjR2_breed = a_b, adjR2_coat = a_c,
         F_breed = unname(fs[1]), p_breed = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)),
         p_coat_dog = unname(pf(fc[1], fc[2], fc[3], lower.tail = FALSE)),
         p_coat_perm = (sum(ss_perm >= ss_obs) + 1) / (n_perm + 1),
         F_breed_after_coat = f_bc, df1_breed_after_coat = df1, df2_breed_after_coat = df2,
         p_breed_after_coat = pf(f_bc, df1, df2, lower.tail = FALSE),
         share = if (a_b > 0) min(max(a_c / a_b, 0), 1) else NA_real_)
}

# ---- All blood traits, with FDR across traits ----
n_traits <- sum(sapply(panels, function(pan) length(intersect(names(pan$traits), blood_traits$phenotype))))
done <- 0; t0 <- Sys.time()
res <- bind_rows(lapply(panels, function(pan) {
  tr <- intersect(setdiff(names(pan$traits), "dog_id"), blood_traits$phenotype)
  bind_rows(lapply(tr, function(trait) {
    out <- coat_share(trait, pan)
    done <<- done + 1
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    message(sprintf("[%d/%d] %s  (%.1f min elapsed, ~%.1f min left)",
                    done, n_traits, trait, el, el / done * (n_traits - done)))
    out
  }))
})) %>% left_join(blood_traits, by = "phenotype") %>%
  mutate(q_breed = p.adjust(p_breed, method = "BH"),
         q_coat_dog = p.adjust(p_coat_dog, method = "BH"),
         q_coat_perm = p.adjust(p_coat_perm, method = "BH"),
         n_perm = n_perm)   # recorded so plot_fig_4_FUR.R can check its permutation floor
message(nrow(res), " blood traits")

# ---- Save ----
dir.create(dirname(coat_share_tsv), recursive = TRUE, showWarnings = FALSE)
write_tsv(res, coat_share_tsv)
message(sum(res$q_breed < max_breed_fdr), " traits with significant breed effect (FDR < ", max_breed_fdr, ")")
message(sum(res$q_coat_dog < max_coat_fdr), " traits with significant coat type, dog-level F test (FDR < ", max_coat_fdr, ")")
message(sum(res$q_coat_perm < max_coat_fdr), " traits with significant coat type, breed-level permutation (FDR < ", max_coat_fdr, ")")
