# run.BREED_EFFECTS_TRAIN_SINGLE.R
# Do breed effects learned from single-breed dogs predict blood traits in mixed-breed dogs?
# Breed effects are estimated from single-breed dogs only and applied to mixed-breed dogs,
# which never contribute to them.
#
# Produces: caches for Fig. 5C (drawn by plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R); stats log
#           (main text and Materials and Methods, "Breed effects in mixed-breed dogs")
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S5, S8, S9, S14, S15);
#           ../figure_input_data/DAP_gwas_input_data.rds
# Writes:   caches/BREED_EFFECTS_TRAIN_SINGLE/ (breed_effects_train_single.tsv, one row per trait;
#           breed_effects_train_single_binned.tsv, deciles of expected level in single- and mixed-breed dogs,
#           averaged over the traits with a significant breed effect;
#           breed_effects_train_single_slopes.tsv, pooled slopes for Fig. 5C;
#           fits.rds and bootstrap.rds, the slow steps; bootstrap_assigned_sens.rds, the
#           bootstrap for the stricter threshold of assigned ancestry; fits_min_train_<k>.rds and
#           bootstrap_min_train_<k>.rds, the refits with at least k single-breed dogs per breed;
#           fits_no_weight.rds and bootstrap_no_weight.rds, the refit without weight as a covariate);
#           ../figures_stats/run.BREED_EFFECTS_TRAIN_SINGLE.stats.txt
# Run after: none in this folder (data S5, S8, S9 are read from DAP_supp_data.rds)
#
# For every blood trait with breed effects in data S8, in dogs with the trait, age, sex,
# weight and ancestry (single-breed dogs, and mixed-breed dogs with ancestry estimates):
#   - all dogs, single-breed and mixed-breed, with less than min_assigned of their ancestry from
#     breeds with estimated effects (see below) are left out;
#   - in addition, single-breed dogs with less than min_own of their ancestry from their own breed
#     are left out (in the code this comes first, because the breeds with estimated effects are
#     chosen from the single-breed dogs);
#   - trait (SD units) adjusted for age, sex and weight in the single-breed training dogs;
#   - ridge regression of the adjusted trait on ancestry fractions (breeds with at least
#     min_train single-breed dogs of > 5% ancestry; penalty by generalized cross-validation);
#   - expected level = sum over breeds of ancestry fraction x breed effect:
#       single-breed dogs: out of fold (n_folds folds within single-breed dogs);
#       mixed-breed dogs: from all single-breed dogs;
#   - slope of trait on expected level (+ age, sex, weight) in single-breed and in mixed-breed
#     dogs (each at least 30 dogs). The slope is 1 if breed effects learned from single-breed
#     dogs carry over in full.
# Pooled over traits (inverse-variance weighted mean slope) for the traits with a significant
# effect of breed (data S5) and for all traits; 95% CIs by bootstrap over dogs (same
# resampled dogs for every trait; expected levels not re-estimated). Per-trait z for the difference
# in slope from single-breed dogs, against N(0, 1).
#
# Assigned ancestry: breed effects can be estimated only for breeds with enough single-breed
# dogs (min_train). Ancestry from other breeds has no estimated effect and is treated as having
# none, but it still affects the dog's measured level, so dogs with much of it can show slopes
# above 1 (mixed-breed) or below 1 (single-breed dogs whose own breed has no estimated effect).
# All dogs, single-breed and mixed-breed, are therefore included only if at least min_assigned
# of their ancestry is from breeds with estimated effects; as a sensitivity check, the mixed-breed
# slope is also given for dogs with at least sens_assigned (the same breed effects and
# resampled dogs).
#
# Dogs per breed: a breed's effect is estimated more precisely the more single-breed dogs it
# has, and ridge regression shrinks the effects of breeds with few dogs more strongly. As a
# sensitivity check, the whole analysis is refitted with breed effects only for breeds with at
# least k single-breed dogs (k in sens_min_train), again keeping mixed-breed dogs with at least
# min_assigned of their ancestry from those breeds.
#
# Weight: breed effects are estimated, and slopes computed, with the dog's own weight as a
# covariate, so they describe breed differences beyond body size. As a sensitivity check, the
# whole analysis is refitted without weight (age and sex only).

suppressPackageStartupMessages(library(tidyverse))
source("util.cleaning.R")
stats_begin("run.BREED_EFFECTS_TRAIN_SINGLE")

# ---- Settings ----
n_folds       <- 5       # cross-validation folds within single-breed dogs
min_train     <- 3       # breeds with at least this many single-breed training dogs of > 5% ancestry
n_boot        <- 1000    # bootstrap resamples of dogs
seed_fits     <- 1       # cross-validation fold assignment (set once before all traits)
seed_boot     <- 2       # bootstrap resamples
fdr_cut       <- 0.05    # pFDR for a significant breed effect (data S5) and breed lifespan effect (data S9)
s5_name       <- "data S5"   # name of the table of breed effects in the log
min_assigned  <- 0.70    # mixed-breed dogs: at least this share of ancestry from breeds with estimated effects
min_own       <- 0.70    # single-breed dogs: at least this share of ancestry from their own breed (the same share as min_assigned)
sens_assigned <- 0.85    # sensitivity check: stricter threshold (as for the 85% used to define single-breed dogs elsewhere)
sens_min_train <- c(5, 8)       # sensitivity check: breeds with at least this many single-breed dogs (refit for each; 10 leaves too few breeds)
force_rebuild <- FALSE   # TRUE recomputes the cached fits and bootstrap
grp_levels <- c("single-breed", "mixed-breed")   # groups of dogs, in this order in every table
all_levels <- grp_levels                         # groups with a slope
in_grp <- function(group, g) group == g          # dogs of group g
# Set in the code rather than here, because the cache keys include the code of fit_trait()
# and slope_in() (moving them would force a recompute): a slope needs at least 30 dogs in a
# group (slope_in(), prep, prep_s, refit()); a breed counts for min_train if a single-breed
# dog has > 5% (0.05) of its ancestry from it; ridge penalties tried: 40 values from 1e-4 to
# 100 (ridge_gcv()).

if (!exists("dat")) { dat <- readRDS(supp_data_rds); invisible(list2env(dat, .GlobalEnv)) }
drop_excluded_dogs()
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# Traits associated with breed lifespan: pFDR <= fdr_cut for breed lifespan in the Breed Trait
# Score model or the meta-regression (data S9), as in Fig. 5B
life_ph <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  filter(model_used == "REML.t.val ~ breed.weight.kg + lifespan", Effect == "lifespan",
         as.numeric(p_adj_fdr.anova) <= fdr_cut | as.numeric(p_adj_fdr.meta) <= fdr_cut) %>%
  pull(phenotype) %>% unique()

dog_chr <- function(x) as.character(as.integer(as.numeric(x)))
anc <- dog_ancestry() %>% select(dog_id, breed, pct)   # every dog by its ancestry estimates, as in the Breed Trait Score models (data S8)

# ---- Dogs per blood trait ----
# Single-breed and mixed-breed dogs (data S14). Single-breed dogs with less than min_own of their
# ancestry from their own breed (data S14 standardized_breed, matched to the ancestry estimates
# with standardize_breed_names) are left out, so that breed effects are learned from, and tested
# in, single-breed dogs whose breed the ancestry estimates resolve. A dog whose breed is not
# among the ancestry populations (data S15) has none of its own breed's ancestry, so it is left
# out too. Mixed-breed dogs are those with single_breed FALSE; dogs without ancestry estimates
# or without a single-breed status are left out.
panel_breeds <- raw_S15_BREED_ANC %>% transmute(breed = pop) %>% standardize_breed_names(breed) %>%
  filter(!is_non_breed(breed)) %>% distinct(breed) %>% pull(breed)
grp <- convert_yesno_to_logical(raw_S14_SEQ_DOGS) %>%
  transmute(dog_id = dog_chr(dog_id), single_breed, breed = standardized_breed,
            max_pct = as.numeric(max_percent_ancestry)) %>%
  distinct(dog_id, .keep_all = TRUE) %>%
  standardize_breed_names(breed) %>%
  left_join(anc %>% rename(own_pct = pct), by = c("dog_id", "breed")) %>%
  mutate(own_pct  = coalesce(own_pct, 0),
         in_panel = breed %in% panel_breeds,
         group = case_when(is.na(max_pct)                            ~ NA_character_,   # no ancestry estimates
                           single_breed %in% TRUE & own_pct >= min_own ~ "single-breed",
                           single_breed %in% TRUE                     ~ NA_character_,   # single-breed, < min_own from own breed
                           single_breed %in% FALSE                    ~ "mixed-breed",
                           TRUE                                      ~ NA_character_))   # single-breed status missing
sb_left_out <- grp %>% filter(single_breed %in% TRUE, !is.na(max_pct), own_pct < min_own)   # logged below, for dogs with blood traits
grp <- grp %>% filter(!is.na(group)) %>% select(dog_id, group)

# blood traits with breed effects in data S8
s8_ph <- raw_S8_LMER %>% standardize_breed_names(breed) %>%
  filter(!str_detect(breed, "village"), !is.na(REML.effect)) %>% pull(phenotype) %>% unique()
blood <- raw_S2_ALL_PHENOS %>% distinct(phenotype, .keep_all = TRUE) %>%
  filter(paper_phenotype_category %in% c("Plasma metabolites", "Clinical analytes"), phenotype %in% s8_ph) %>%
  select(phenotype, plot_label)

# trait values, covariates (age, weight) and sex for each blood panel
gwas   <- readRDS(gwas_input_rds)
panels <- list(
  list(traits = gwas$gwas_metabolites, covar = gwas$gwas_metabolite_covar, sex = gwas$gwas_metabolite_sex),
  list(traits = gwas$gwas_blood_chem,  covar = gwas$gwas_blood_covar_chem,  sex = gwas$gwas_blood_sex),
  list(traits = gwas$gwas_blood_cbc,   covar = gwas$gwas_blood_covar_cbc,   sex = gwas$gwas_blood_sex))

# for each trait: dogs with the trait, age, sex, weight, a group and ancestry estimates;
# z = trait scaled to mean 0 and SD 1 in these dogs
trait_dogs <- function(ph) {
  pan <- purrr::detect(panels, ~ ph %in% names(.x$traits))
  if (is.null(pan)) return(NULL)
  pan$traits %>% transmute(dog_id = dog_chr(dog_id), v = as.numeric(.data[[ph]])) %>% filter(!is.na(v)) %>%
    inner_join(pan$covar %>% transmute(dog_id = dog_chr(dog_id), age = as.numeric(age_years), weight = as.numeric(weight_kg)),
               by = "dog_id") %>%
    inner_join(pan$sex %>% transmute(dog_id = dog_chr(dog_id), sex = sex_class), by = "dog_id") %>%
    inner_join(grp, by = "dog_id") %>%
    filter(!is.na(age), !is.na(weight), !is.na(sex), dog_id %in% anc$dog_id) %>%
    mutate(z = (v - mean(v)) / sd(v)) %>%
    select(dog_id, group, z, age, sex, weight)
}
dogs_by_trait <- set_names(map(blood$phenotype, trait_dogs), blood$phenotype) %>% compact()

# Single-breed dogs left out (less than min_own of their ancestry from their own breed), among
# dogs with any of these blood traits; breeds not among the ancestry populations, with more than 1 dog
blood_ids <- unique(unlist(map(panels, ~ dog_chr(.x$traits$dog_id))))
lo <- sb_left_out %>% filter(dog_id %in% blood_ids)
stat_message(sprintf(paste0("Fig. 5C dogs: %d single-breed dogs with blood traits and ancestry estimates left out ",
                            "(< %.0f%% ancestry from their own breed): %d whose breed is not among the ancestry populations ",
                            "(no match), %d whose breed is"),
                     nrow(lo), 100 * min_own, sum(!lo$in_panel), sum(lo$in_panel)))
nm <- lo %>% filter(!in_panel) %>% count(breed, name = "dogs", sort = TRUE) %>% filter(dogs > 1)
stat_message("Breeds left out because they match no ancestry population (more than 1 dog): ",
             if (nrow(nm) == 0) "none" else paste(sprintf("%s (%d)", nm$breed, nm$dogs), collapse = "; "))
trait_lab     <- set_names(blood$plot_label, blood$phenotype)

breed_sig <- raw_S5_ANOVA %>% filter(Effect == "breed") %>% mutate(pFDR = as.numeric(pFDR)) %>%
  filter(pFDR <= fdr_cut) %>% pull(phenotype) %>% unique()

# ---- Fits per trait (cached) ----
# The cache keys include deparse() of fit_trait, ridge_gcv, slope_in, wslope and pooled_once:
# changing their code (or the names of the objects they use; in an interactive session that
# keeps source references, also their comments) forces a recompute.

# ridge fit of y on the columns of A (both centered), penalty by generalized cross-validation
ridge_gcv <- function(A, y, lambdas = 10^seq(-4, 2, length.out = 40)) {
  am <- colMeans(A); ym <- mean(y); Ac <- sweep(A, 2, am); yc <- y - ym
  sv <- svd(Ac); uy <- crossprod(sv$u, yc); n <- length(y)
  gcv <- sapply(lambdas, function(l) {
    f   <- sv$d^2 / (sv$d^2 + l)
    rss <- sum((yc - sv$u %*% (f * uy))^2)
    n * rss / (n - sum(f))^2
  })
  l <- lambdas[which.min(gcv)]
  list(b = drop(sv$v %*% ((sv$d / (sv$d^2 + l)) * uy)), am = am, lambda = l)
}
ridge_pred <- function(fit, A) drop(sweep(A, 2, fit$am) %*% fit$b)
# covariates: age, sex (if both are present) and, unless wt = FALSE, weight
cov_terms <- function(d, wt = TRUE) c("age", if (n_distinct(d$sex) > 1) "sex", if (wt) "weight")
cov_mat   <- function(d, wt = TRUE) model.matrix(reformulate(cov_terms(d, wt)), d)
slope_X   <- function(x, wt = TRUE) model.matrix(reformulate(c(cov_terms(x, wt), "pred")), x)   # pred: last column

# slope of expected level (+ covariates) in one group: estimate, SE
slope_in <- function(x, wt = TRUE) {
  if (nrow(x) < 30 || sd(x$pred) == 0) return(c(NA_real_, NA_real_))
  cf <- coef(summary(lm(reformulate(c(cov_terms(x, wt), "pred"), "z"), data = x)))
  if (!"pred" %in% rownames(cf)) return(c(NA_real_, NA_real_))
  cf["pred", 1:2]
}

fit_trait <- function(ph, k = min_train, wt = TRUE) {   # k: minimum single-breed dogs per breed; wt: weight as a covariate
  dd <- dogs_by_trait[[ph]] %>% filter(dog_id %in% anc$dog_id)
  X  <- anc %>% filter(dog_id %in% dd$dog_id) %>% pivot_wider(names_from = breed, values_from = pct, values_fill = 0)
  X  <- X[match(dd$dog_id, X$dog_id), ]
  A  <- as.matrix(select(X, -dog_id)); A[is.na(A)] <- 0
  is_single <- dd$group == "single-breed"
  keep <- colSums(A[is_single, , drop = FALSE] > 0.05) >= k              # breeds with estimable effects
  A  <- A[, keep, drop = FALSE]
  dd$coverage <- rowSums(A)                                              # share of ancestry from these breeds
  low <- dd$coverage < min_assigned                                      # dogs left out (single- and mixed-breed)
  n_low <- sum(low & !is_single); n_low_single <- sum(low & is_single)
  dd <- dd[!low, ]; A <- A[!low, , drop = FALSE]; is_single <- is_single[!low]
  C  <- cov_mat(dd, wt)
  dd$pred <- NA_real_
  # single-breed dogs: out of fold
  idx_s <- which(is_single)
  fold  <- sample(rep(seq_len(n_folds), length.out = length(idx_s)))
  for (k in seq_len(n_folds)) {
    tr <- idx_s[fold != k]; te <- idx_s[fold == k]
    r  <- lm.fit(C[tr, , drop = FALSE], dd$z[tr])$residuals
    dd$pred[te] <- ridge_pred(ridge_gcv(A[tr, , drop = FALSE], r), A[te, , drop = FALSE])
  }
  # mixed-breed dogs: from all single-breed dogs
  r   <- lm.fit(C[idx_s, , drop = FALSE], dd$z[idx_s])$residuals
  fit <- ridge_gcv(A[idx_s, , drop = FALSE], r)
  dd$pred[!is_single] <- ridge_pred(fit, A[!is_single, , drop = FALSE])

  out <- tibble(phenotype = ph, trait = trait_lab[[ph]], n_breeds_trained = ncol(A), lambda = fit$lambda,
                n_mixed_left_out = n_low, n_single_left_out = n_low_single)
  for (g in all_levels) {
    x <- dd %>% filter(in_grp(group, g)); s <- slope_in(x, wt)
    out[[paste0("n_", make.names(g))]]        <- nrow(x)
    out[[paste0("slope_", make.names(g))]]    <- s[1]
    out[[paste0("se_", make.names(g))]]       <- s[2]
    out[[paste0("coverage_", make.names(g))]] <- median(x$coverage)
  }
  list(row = out, dogs = dd %>% select(dog_id, group, z, age, sex, weight, pred, coverage))
}

dir.create(train_single_dir, recursive = TRUE, showWarnings = FALSE)
cached <- function(name, key, compute) {
  f <- file.path(train_single_dir, paste0(name, ".rds")); h <- rlang::hash(key)
  if (!force_rebuild && file.exists(f)) {
    hit <- readRDS(f)
    if (identical(hit$hash, h)) { message("cache: ", name); return(hit$value) }
  }
  message("computing: ", name); value <- compute(); saveRDS(list(hash = h, value = value), f); value
}
fits_key <- list(dogs_by_trait, anc, n_folds, min_train, min_assigned, deparse(fit_trait), deparse(ridge_gcv), deparse(slope_in), deparse(cov_terms))
fits <- cached("fits", fits_key, function() {
  set.seed(seed_fits); t0 <- Sys.time(); phs <- names(dogs_by_trait)
  stats_quiet(map(seq_along(phs), function(i) {
    if (i %% 20 == 0) message(sprintf("trait %d/%d (%.1f min)", i, length(phs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    fit_trait(phs[i])
  }))
}) %>% compact()
res  <- bind_rows(map(fits, "row")) %>%
  mutate(ratio_mixed = slope_mixed.breed / slope_single.breed)
dogs <- set_names(map(fits, "dogs"), res$phenotype)
write_tsv(res, file.path(train_single_dir, "breed_effects_train_single.tsv"))
sig <- intersect(res$phenotype, breed_sig)

stat_message(sprintf("Main text, Materials and Methods and Fig. 5C: traits: %d (%d with a significant breed effect, %s). Breeds with estimated effects (at least %d single-breed dogs) per trait: median %g (range %g to %g)",
                     nrow(res), length(sig), s5_name, as.integer(min_train), median(res$n_breeds_trained), min(res$n_breeds_trained), max(res$n_breeds_trained)))
stat_message(sprintf("Materials and Methods: dogs per trait (median): single-breed %g, mixed-breed %g (left out, with less than %.0f%% of their ancestry from breeds with estimated effects: %g single-breed and %g mixed-breed dogs)",
                     median(res$n_single.breed), median(res$n_mixed.breed), 100 * min_assigned, median(res$n_single_left_out), median(res$n_mixed_left_out)))
stat_message(sprintf("Check: share of ancestry from breeds with estimated effects (median dog, median trait; dogs included): single-breed %.2f, mixed-breed %.2f",
                     median(res$coverage_single.breed), median(res$coverage_mixed.breed)))

# ---- Check: ridge breed effects (single-breed dogs) vs data S8 breed effects (all dogs) ----
# For each mixed-breed dog and trait, the level expected from data S8 (sum over breeds of
# ancestry fraction x data S8 breed effect) is correlated with the ridge prediction above.
# Uses the cached fits; nothing is refitted. Correlation is unaffected by the different scales.
s8_eff <- raw_S8_LMER %>% standardize_breed_names(breed) %>%
  filter(!str_detect(breed, "village"), !is.na(REML.effect)) %>%
  transmute(phenotype, breed, eff = as.numeric(REML.effect))
s8_cor <- map_dfr(names(dogs), function(ph) {
  x <- dogs[[ph]] %>% filter(group == "mixed-breed")
  e <- s8_eff %>% filter(phenotype == ph)
  if (nrow(x) < 30 || nrow(e) == 0) return(NULL)
  s8_pred <- anc %>% filter(dog_id %in% x$dog_id) %>% inner_join(e, by = "breed") %>%
    group_by(dog_id) %>% summarize(s8 = sum(pct * eff), .groups = "drop")
  y <- inner_join(x, s8_pred, by = "dog_id")
  if (nrow(y) < 30 || sd(y$s8) == 0 || sd(y$pred) == 0) return(NULL)
  tibble(phenotype = ph, n = nrow(y), r = cor(y$pred, y$s8))
})
s8_match <- mean(unique(anc$breed) %in% unique(s8_eff$breed))
stat_message(sprintf("Check (Supplementary Methods, ridge vs mixed model): correlation across mixed-breed dogs of levels expected from ridge breed effects (single-breed dogs) and from data S8 breed effects (all dogs): median r = %.2f (IQR %.2f to %.2f; range %.2f to %.2f; %d traits); traits with a significant breed effect (%s): median r = %.2f (%d traits). Share of ancestry breeds found in data S8: %.2f",
                     median(s8_cor$r), quantile(s8_cor$r, 0.25), quantile(s8_cor$r, 0.75), min(s8_cor$r), max(s8_cor$r), nrow(s8_cor),
                     s5_name, median(s8_cor$r[s8_cor$phenotype %in% sig]), sum(s8_cor$phenotype %in% sig), s8_match))


# ---- Pooled slopes, bootstrap over dogs (cached) ----
pool_num <- function(b, se) { w <- 1 / se^2; ok <- is.finite(b) & is.finite(w); sum(w[ok] * b[ok]) / sum(w[ok]) }
grp_dogs <- map(set_names(grp_levels), function(g) unique(unlist(map(dogs, ~ .x$dog_id[.x$group == g]))))   # resampled within each group
prep <- map(dogs, function(dd) map(set_names(all_levels), function(g) {
  x <- dd %>% filter(in_grp(group, g))
  if (nrow(x) < 30 || sd(x$pred) == 0) return(NULL)
  list(X = slope_X(x), y = x$z, idx = match(x$dog_id, grp_dogs[[g]]))
}))
wslope <- function(pp, w) {   # least squares with each dog counted as often as it was drawn
  ww <- w[pp$idx]; keep <- ww > 0
  X <- pp$X[keep, , drop = FALSE]; y <- pp$y[keep]; ww <- ww[keep]
  XtW <- t(X * ww)
  Ainv <- tryCatch(solve(XtW %*% X), error = function(e) NULL)
  dfr <- sum(ww) - ncol(X)
  if (is.null(Ainv) || dfr <= 0) return(c(NA_real_, NA_real_))
  b <- Ainv %*% (XtW %*% y); j <- ncol(X)
  c(b[j], sqrt(sum(ww * (y - X %*% b)^2) / dfr * Ainv[j, j]))
}
sig_set <- paste0("significant breed effect (", s5_name, ")")   # trait set names are part of the cache key
boot_sets <- list(sig, names(prep))
names(boot_sets) <- c(sig_set, "all blood traits")
pooled_once <- function(wl) {
  st <- map(set_names(all_levels), function(g)
    map(prep, function(pt) if (is.null(pt[[g]])) c(NA_real_, NA_real_) else wslope(pt[[g]], wl[[g]])))
  unlist(map(boot_sets, function(tr) map_dbl(set_names(all_levels), function(g) {
    m <- do.call(rbind, st[[g]][tr]); pool_num(m[, 1], m[, 2]) })))
}
obs  <- pooled_once(map(grp_dogs, ~ rep(1, length(.x))))
boot <- cached("bootstrap", list(fits_key, n_boot, deparse(wslope), deparse(pooled_once), boot_sets), function() {
  set.seed(seed_boot); t0 <- Sys.time()
  t(sapply(seq_len(n_boot), function(b) {
    if (b %% 100 == 0) message(sprintf("bootstrap %d/%d (%.1f min)", b, n_boot, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    wl <- map(grp_dogs[grp_levels], ~ tabulate(sample.int(length(.x), replace = TRUE), length(.x)))
    pooled_once(wl)
  }))
})
ci <- function(v) sprintf("%.2f to %.2f", quantile(v, 0.025, na.rm = TRUE), quantile(v, 0.975, na.rm = TRUE))
boot_tab <- map_dfr(names(boot_sets), function(nm) {
  k  <- function(g) paste0(nm, ".", g)
  rm <- boot[, k("mixed-breed")] / boot[, k("single-breed")]
  tibble(traits = nm, n_traits = length(boot_sets[[nm]]),
         single_breed = sprintf("%.2f (%s)", obs[[k("single-breed")]], ci(boot[, k("single-breed")])),
         mixed_breed  = sprintf("%.2f (%s)", obs[[k("mixed-breed")]], ci(boot[, k("mixed-breed")])),
         ratio_mixed_to_single = sprintf("%.2f (%s)", obs[[k("mixed-breed")]] / obs[[k("single-breed")]], ci(rm)))
})
stat_note(sprintf("Main text, Materials and Methods and Fig. 5C: breed effects learned from single-breed dogs only: pooled slope of measured on expected level by group (1 = carries over in full), and ratio to single-breed dogs (estimate, bootstrap percentile 95%% CI; %d resamples of dogs)", n_boot),
          as.data.frame(boot_tab))
# slopes file for Fig. 5C: traits with a significant breed effect, pooled slope in each group
# (estimate and bootstrap percentile 95% CI)
k_sig <- function(g) paste0(sig_set, ".", g)
q     <- function(g, p) unname(quantile(boot[, k_sig(g)], p, na.rm = TRUE))
write_tsv(tibble(n_traits = length(sig), n_boot = n_boot,
                 single_breed = obs[[k_sig("single-breed")]], single_lo = q("single-breed", 0.025), single_hi = q("single-breed", 0.975),
                 mixed_breed  = obs[[k_sig("mixed-breed")]],  mixed_lo  = q("mixed-breed", 0.025),  mixed_hi  = q("mixed-breed", 0.975)),
          file.path(train_single_dir, "breed_effects_train_single_slopes.tsv"))

# ---- Per trait ----
zz <- res %>% transmute(phenotype, trait, sig = phenotype %in% sig,
  mixed_vs_single = (slope_mixed.breed - slope_single.breed) / sqrt(se_mixed.breed^2 + se_single.breed^2))
zsum <- zz %>% pivot_longer(mixed_vs_single, names_to = "comparison", values_to = "z") %>%
  filter(is.finite(z)) %>%
  { bind_rows(mutate(., traits = "all"), filter(., sig) %>% mutate(traits = "significant breed effect")) } %>%
  group_by(comparison, traits) %>%
  summarise(n_traits = n(), mean_z = round(mean(z), 2), sd_z = round(sd(z), 2),
            share_abs_z_above_1.96 = round(mean(abs(z) > 1.96), 3), .groups = "drop")
stat_note("Check: per-trait z for the difference in slope from single-breed dogs (if no trait differs: mean 0, SD 1, 5% beyond 1.96; traits are correlated, so descriptive)",
          as.data.frame(zsum))
stat_note("Check: traits associated with breed lifespan (data S9, as in Fig. 5B): slope (SE) by group",
          res %>% filter(phenotype %in% life_ph) %>%
            transmute(trait, single = sprintf("%.2f (%.2f)", slope_single.breed, se_single.breed),
                      mixed = sprintf("%.2f (%.2f)", slope_mixed.breed, se_mixed.breed)) %>% as.data.frame())

# ---- Sensitivity: stricter threshold of assigned ancestry ----
# Mixed-breed dogs with at least sens_assigned of their ancestry from breeds with estimated
# effects; the same breed effects and expected levels, and the same bootstrap draws (same seed
# and order as above). Ratio to the main single-breed slope.
prep_s <- map(dogs, function(dd) {
  x <- dd %>% filter(group == "mixed-breed", coverage >= sens_assigned)
  if (nrow(x) < 30 || sd(x$pred) == 0) return(NULL)
  list(X = slope_X(x), y = x$z, idx = match(x$dog_id, grp_dogs[["mixed-breed"]]))
})
n_sens <- map_int(dogs, ~ sum(.x$group == "mixed-breed" & .x$coverage >= sens_assigned))
pooled_s <- function(wl) map_dbl(boot_sets, function(tr) {
  m <- do.call(rbind, map(prep_s[tr], function(pp) if (is.null(pp)) c(NA_real_, NA_real_) else wslope(pp, wl[["mixed-breed"]])))
  pool_num(m[, 1], m[, 2])
})
obs_s  <- pooled_s(map(grp_dogs, ~ rep(1, length(.x))))
boot_s <- cached("bootstrap_assigned_sens", list(fits_key, n_boot, sens_assigned, deparse(wslope), deparse(pooled_s), boot_sets), function() {
  set.seed(seed_boot)
  t(sapply(seq_len(n_boot), function(b) {
    wl <- map(grp_dogs[grp_levels], ~ tabulate(sample.int(length(.x), replace = TRUE), length(.x)))   # the same draws as the main bootstrap
    pooled_s(wl)
  }))
})
sens_tab <- map_dfr(names(boot_sets), function(nm) {
  ks <- paste0(nm, ".single-breed")
  tibble(traits = nm, mixed_breed_dogs_per_trait = median(n_sens[boot_sets[[nm]]]),
         mixed_breed = sprintf("%.2f (%s)", obs_s[[nm]], ci(boot_s[, nm])),
         ratio_mixed_to_single = sprintf("%.2f (%s)", obs_s[[nm]] / obs[[ks]], ci(boot_s[, nm] / boot[, ks])))
})
stat_note(sprintf("Materials and Methods, sensitivity: mixed-breed dogs with at least %.0f%% of their ancestry from breeds with estimated effects: pooled slope and ratio to the main single-breed slope (estimate, bootstrap percentile 95%% CI; %d resamples, the same draws as the main analysis; dogs: median per trait)",
                  100 * sens_assigned, n_boot),
          as.data.frame(sens_tab))

# ---- Refits: minimum single-breed dogs per breed; no weight covariate ----
# Full refit (same fold seed); CIs by bootstrap over dogs (seed_boot; the dogs can differ from
# the main analysis, so the draws are not the same as above).
sum_row <- function(analysis, rk, ob, bt, sets) map_dfr(names(sets), function(nm) {
  kk <- function(g) paste0(nm, ".", g)
  tibble(analysis = analysis, traits = nm, breeds_per_trait = median(rk$n_breeds_trained),
         single_breed_dogs = median(rk$n_single.breed), mixed_breed_dogs = median(rk$n_mixed.breed),
         mixed_breed_left_out = median(rk$n_mixed_left_out),
         single_breed = sprintf("%.2f (%s)", ob[[kk("single-breed")]], ci(bt[, kk("single-breed")])),
         mixed_breed  = sprintf("%.2f (%s)", ob[[kk("mixed-breed")]], ci(bt[, kk("mixed-breed")])),
         ratio_mixed_to_single = sprintf("%.2f (%s)", ob[[kk("mixed-breed")]] / ob[[kk("single-breed")]],
                                         ci(bt[, kk("mixed-breed")] / bt[, kk("single-breed")])))
})
refit <- function(tag, analysis, k = min_train, wt = TRUE) {
  key_k <- list(dogs_by_trait, anc, n_folds, k, wt, min_assigned, deparse(fit_trait), deparse(ridge_gcv),
                deparse(slope_in), deparse(cov_terms))
  fk <- cached(paste0("fits_", tag), key_k, function() {
    set.seed(seed_fits); stats_quiet(map(names(dogs_by_trait), ~ fit_trait(.x, k, wt)))
  }) %>% compact()
  rk <- bind_rows(map(fk, "row"))
  dk <- set_names(map(fk, "dogs"), rk$phenotype)
  gd <- map(set_names(grp_levels), function(g) unique(unlist(map(dk, ~ .x$dog_id[.x$group == g]))))
  pk <- map(dk, function(dd) map(set_names(all_levels), function(g) {
    x <- dd %>% filter(group == g)
    if (nrow(x) < 30 || sd(x$pred) == 0) return(NULL)
    list(X = slope_X(x, wt), y = x$z, idx = match(x$dog_id, gd[[g]]))
  }))
  sets <- set_names(list(intersect(sig, names(pk)), names(pk)), names(boot_sets))
  pool_k <- function(wl) unlist(map(sets, function(tr) map_dbl(set_names(all_levels), function(g) {
    m <- do.call(rbind, map(pk[tr], function(pt) if (is.null(pt[[g]])) c(NA_real_, NA_real_) else wslope(pt[[g]], wl[[g]])))
    pool_num(m[, 1], m[, 2])
  })))
  ob <- pool_k(map(gd, ~ rep(1, length(.x))))
  bt <- cached(paste0("bootstrap_", tag), list(key_k, n_boot, deparse(wslope), deparse(pool_k), sets), function() {
    set.seed(seed_boot); t0 <- Sys.time()
    t(sapply(seq_len(n_boot), function(b) {
      if (b %% 200 == 0) message(sprintf("bootstrap (%s) %d/%d (%.1f min)", analysis, b, n_boot,
                                         as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      pool_k(map(gd, ~ tabulate(sample.int(length(.x), replace = TRUE), length(.x))))
    }))
  })
  sum_row(analysis, rk, ob, bt, sets)
}
main_lab <- sprintf("main (at least %d single-breed dogs per breed; age, sex, weight)", as.integer(min_train))
k_tab <- bind_rows(sum_row(main_lab, res, obs, boot, boot_sets),
                   map_dfr(sens_min_train, ~ refit(paste0("min_train_", .x), sprintf("at least %d single-breed dogs per breed", .x), k = .x)))
stat_note(sprintf("Materials and Methods, sensitivity: breed effects only for breeds with at least k single-breed dogs; mixed-breed dogs with at least %.0f%% of their ancestry from those breeds. Pooled slope by group and ratio (estimate, bootstrap percentile 95%% CI; %d resamples); dogs and breeds: median per trait",
                  100 * min_assigned, n_boot),
          as.data.frame(k_tab))
wt_tab <- bind_rows(sum_row(main_lab, res, obs, boot, boot_sets),
                    refit("no_weight", "no weight covariate (age and sex only)", wt = FALSE))
stat_note(sprintf("Materials and Methods, sensitivity: weight left out as a covariate, both when estimating breed effects and in the slopes. Pooled slope by group and ratio (estimate, bootstrap percentile 95%% CI; %d resamples); dogs and breeds: median per trait",
                  n_boot),
          as.data.frame(wt_tab))

# ---- Binned: deciles of expected level within each group, averaged over the significant traits ----
adj_cov <- function(v, d) lm.fit(cov_mat(d), v)$residuals
binned <- map_dfr(sig, function(ph) {
  d <- dogs[[ph]] %>% filter(!is.na(pred))
  d <- d %>% mutate(meas = adj_cov(z, d), expd = adj_cov(pred, d))
  d %>% group_by(group) %>% mutate(bin = ntile(expd, 10)) %>%
    group_by(group, bin) %>% summarise(meas = mean(meas), expd = mean(expd), .groups = "drop")
}) %>% group_by(group, bin) %>%
  summarise(measured = mean(meas), expected = mean(expd), n_traits = n(), .groups = "drop") %>%
  mutate(group = factor(group, levels = all_levels)) %>% arrange(group, bin)
write_tsv(binned, file.path(train_single_dir, "breed_effects_train_single_binned.tsv"))
stat_note(sprintf("Fig. 5C, binned (deciles of expected level within each group; measured and expected adjusted for age, sex and weight; mean over the %d traits)", length(sig)),
          binned %>% mutate(across(c(measured, expected), ~ round(.x, 3))) %>% as.data.frame())

stats_end()
