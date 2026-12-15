# run.BREED_EXCLUSION_SENSITIVITY.R
# Do particular groups of breeds account for the associations of blood traits with breed
# lifespan and breed weight? For every blood trait, the joint model
#   Breed Trait Score ~ breed weight + breed lifespan   (the data S9 model)
# is refitted with a set of breeds excluded, and the change is compared with excluding the
# same number of other breeds, at random or matched to the excluded breeds.
#
# Produces: caches for fig. S9, panels E and F (drawn by plot_fig_S9_BRACHY.R)
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S8, S9, S12);
#           ../figure_input_data/published_tables/fleming2011_table2_PP.tsv
# Writes:   caches/BREED_EXCLUSION_SENSITIVITY/ (breed_sets.tsv, refits.tsv, per_trait_null.tsv,
#           across_traits_null.tsv, null_draws.rds);
#           ../figures_stats/run.BREED_EXCLUSION_SENSITIVITY.stats.txt, .tests.tsv
# Run after: none (reads only released inputs). Run before plot_fig_S9_BRACHY.R.
#
# Breed sets:
#   excl_high_risk    high-risk brachycephalic breeds (breed_skull_shape(): bulldog, French
#                     bulldog, pug)
#   excl_all_brachy   all brachycephalic breeds
#   Neoplasia, Metabolic, Vascular, Inflammatory
#                     breeds at high risk of death from that cause (Fleming et al. 2011,
#                     J Vet Intern Med 25:187, Table 2): fraction of deaths from the cause
#                     significantly higher than in mixed-breed dogs (one-sided binomial test,
#                     BH FDR within the cause, across the breeds of the table) and at least
#                     min_fold times the mixed-breed fraction. Fleming rows that are one breed
#                     of ours (toy + miniature poodle; standard + miniature dachshund) are
#                     pooled. Defined from the mortality data alone.
#
# Model: as in data S9, with the Breed Trait Score
# (REML.t.val), breed weight and breed lifespan standardized with their means and SDs in ALL
# breeds of each trait, in every breed set, so effects are on the same scale with and without
# the excluded breeds (standardizing within a set would shrink effects, because excluding
# breeds narrows the range). With no breeds excluded this is the data S9 model (checked).
# The meta-regression of data S9 is not refitted here.
#
# Null sets, for each breed set (n_draws each, or every matched set when there are fewer):
#   random    the same number of breeds, drawn from the eligible pool
#   matched   each excluded breed replaced by one of its n_near nearest eligible breeds in
#             breed median lifespan and log breed weight (each standardized across the breeds
#             with Breed Trait Scores; Euclidean distance). Every breed is matched the same way.
#             A breed is used once per set; if a breed's candidates are all used, it takes the
#             nearest unused eligible breed (counted).
#   Eligible pool: breeds with Breed Trait Scores that are not in the set; for the two
#   brachycephalic sets, also not classified brachycephalic (breeds without a skull-shape
#   class stay in the pool).
# The random seed is set to null_seed before the null sets of each breed set and null type are
# drawn, so each is reproducible on its own.
# Each null set is refitted for every trait (fast least squares, checked against lm()).
#
# Output files:
#   breed_sets.tsv           breeds in each set, with lifespan, weight and skull shape
#   refits.tsv               every trait x set x effect (lifespan, weight): standardized
#                            estimate, SE, t, p, breeds, and share of the all-breeds effect
#   per_trait_null.tsv       every trait x set x null x effect: the share of the all-breeds
#                            effect kept after excluding the set (obs_share) and its null
#                            distribution (median, 2.5% and 97.5% quantiles,
#                            share_null_at_or_below), and p_abs_change, the share of null
#                            sets that change the effect at least as much (two-sided), with
#                            p_abs_change_fdr (BH within set, null and effect)
#   across_traits_null.tsv   per null set, across all blood traits: slope of the effect
#                            with the set excluded on the effect in all breeds, and the
#                            median |change|; plus the observed values (null = "observed")
#   null_draws.rds           the null-set refits; recomputed only when the breed data, breed sets,
#                            n_draws, n_near, max_enumerate, the candidates or the code of the null-set
#                            functions change (not null_seed: set force_rebuild <- TRUE after changing it)
# Statistics for the paper are logged by plot_fig_S9_BRACHY.R; this script logs the Fleming
# high-risk breeds and the breed sets.
suppressPackageStartupMessages(library(tidyverse))
source("util.cleaning.R")
stats_begin("run.BREED_EXCLUSION_SENSITIVITY")

# ---- Settings ----
n_draws       <- 3000    # null sets per breed set and null type
n_near        <- 8       # matched: candidates per excluded breed (nearest in lifespan and log weight)
max_enumerate <- 20000   # matched sets are listed in full when there are at most this many combinations
fdr_cut       <- 0.05    # Fleming breeds: BH FDR below this for a higher fraction of deaths from a cause
min_fold      <- 1.5     # Fleming breeds: and at least this many times the mixed-breed fraction
force_rebuild <- FALSE   # TRUE recomputes the null sets even if the cache is current
null_seed     <- 1       # seed set before drawing the null sets of each breed set and null type (not in the cache key)
fleming_file  <- "../figure_input_data/published_tables/fleming2011_table2_PP.tsv"   # Fleming et al. 2011, Table 2: fraction of deaths by cause per breed
dir.create(breed_excl_dir, recursive = TRUE, showWarnings = FALSE)

if (!exists("raw_S8_LMER")) {
  dat <- readRDS(supp_data_rds); invisible(list2env(dat, .GlobalEnv))
}
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# ---- Data (breed covariates and blood traits as in data S9 and plot_fig_S9_BRACHY.R) ----
breeds <- raw_S12_BREED_PHENOS %>% select(breed, breed.weight.kg, lifespan = median_age_death) %>% distinct() %>%
  standardize_breed_names(breed) %>%
  mutate(across(c(breed.weight.kg, lifespan), as.numeric)) %>%
  distinct(breed, .keep_all = TRUE) %>%
  left_join(breed_skull_shape() %>% select(breed, skull_shape, brachycephalic, high_risk_brachy), by = "breed")

trait_info <- raw_S2_ALL_PHENOS %>% distinct(phenotype, .keep_all = TRUE) %>%
  select(phenotype, plot_label, paper_phenotype_category) %>%
  mutate(blood = paper_phenotype_category %in% c("Plasma metabolites", "Clinical analytes"))

s8 <- standardize_breed_names(raw_S8_LMER, breed) %>%
  transmute(phenotype, breed, REML.t.val = as.numeric(REML.t.val))
d <- s8 %>%
  inner_join(breeds, by = "breed") %>%
  drop_na(REML.t.val, breed.weight.kg, lifespan) %>%
  group_by(phenotype) %>%
  mutate(y = (REML.t.val - mean(REML.t.val)) / sd(REML.t.val),
         w = (breed.weight.kg - mean(breed.weight.kg)) / sd(breed.weight.kg),
         l = (lifespan - mean(lifespan)) / sd(lifespan)) %>% ungroup() %>%
  semi_join(trait_info %>% filter(blood), by = "phenotype")
traits <- sort(unique(d$phenotype))
model_breeds <- d %>% distinct(breed, .keep_all = TRUE) %>%
  select(breed, breed.weight.kg, lifespan, skull_shape, brachycephalic, high_risk_brachy)
stat_message(sprintf("%d blood traits; %d breeds with Breed Trait Scores and breed weight and lifespan (median %d per trait)",
                     length(traits), nrow(model_breeds), as.integer(median(table(d$phenotype)))))

# The Breed Trait Score model of data S9 (unweighted). A named list of one model: the cache
# key and the cached null sets are indexed by the name "score".
models <- list(score = d %>% mutate(wt = 1))

# ---- Breed sets ----
fl <- read_tsv(fleming_file, show_col_types = FALSE)
mixed <- fl %>% filter(breed == "MIXED")
fl <- fl %>% filter(breed != "MIXED", !is.na(breed), breed != "") %>% standardize_breed_names(breed)
pp_cols <- setdiff(names(fl), c("breed_fleming", "breed", "n"))
fl <- fl %>% group_by(breed) %>%
  summarise(breed_fleming = paste(breed_fleming, collapse = " + "),
            across(all_of(pp_cols), ~ sum(.x * n) / sum(n)), n = sum(n), .groups = "drop")
causes <- c(Neopl = "Neoplasia", Metab = "Metabolic", Vasc = "Vascular", Inflam = "Inflammatory")
fl_long <- fl %>% select(breed_fleming, breed, n, all_of(names(causes))) %>%
  pivot_longer(all_of(names(causes)), names_to = "cause", values_to = "frac") %>%
  mutate(mixed_frac = unlist(mixed[1, cause]), fold = frac / mixed_frac, deaths = round(frac * n),
         p = pmap_dbl(list(deaths, n, mixed_frac),
                      function(k, nn, p0) binom.test(k, nn, p0, alternative = "greater")$p.value)) %>%
  group_by(cause) %>% mutate(p_fdr = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(in_model = breed %in% model_breeds$breed, high_risk = p_fdr < fdr_cut & fold >= min_fold)
stat_note(sprintf(paste("Fleming et al. 2011 Table 2: breeds at high risk of death from each cause",
                        "(p_fdr < %s and >= %s x the mixed-breed fraction)"), fdr_cut, min_fold),
          fl_long %>% filter(high_risk) %>% arrange(cause, desc(frac)) %>%
            transmute(cause = causes[cause], breed, deaths_n = n, frac = round(frac, 3), mixed_frac,
                      fold = round(fold, 2), p_fdr = signif(p_fdr, 2), in_model) %>% as.data.frame())
stat_message(sprintf("Fleming breeds not in our model (no Breed Trait Scores): %s",
                     paste(sort(setdiff(fl$breed, model_breeds$breed)), collapse = ", ")))

sets <- list(excl_high_risk  = model_breeds$breed[model_breeds$high_risk_brachy %in% TRUE],
             excl_all_brachy = model_breeds$breed[model_breeds$brachycephalic %in% TRUE])
for (cs in names(causes))
  sets[[causes[[cs]]]] <- fl_long %>% filter(cause == cs, high_risk, in_model) %>% arrange(desc(frac)) %>% pull(breed)
set_tab <- imap_dfr(sets, ~ model_breeds %>% filter(breed %in% .x) %>% mutate(set = .y, .before = 1))
write_tsv(set_tab, file.path(breed_excl_dir, "breed_sets.tsv"))
stat_note("Breed sets (breeds with Breed Trait Scores)",
          set_tab %>% group_by(set) %>%
            summarise(n = n(), mean_lifespan = round(mean(lifespan), 1), mean_weight = round(mean(breed.weight.kg), 1),
                      breeds = paste(sort(breed), collapse = ", "), .groups = "drop") %>%
            arrange(match(set, names(sets))) %>% as.data.frame())

# Eligible pool of replacement breeds for a set. The code of pool_for, matched_all, matched_draw
# and est_all is part of the cache key of null_draws.rds: editing them rebuilds the cache.
pool_for <- function(set_name) {
  p <- model_breeds %>% filter(!breed %in% sets[[set_name]])
  if (set_name %in% c("excl_high_risk", "excl_all_brachy")) p <- p %>% filter(!(brachycephalic %in% TRUE))
  p
}

# ---- Refits with each set excluded ----
fit_one <- function(df) {
  cf <- summary(stats_quiet(lm(y ~ w + l, data = df, weights = wt)))$coefficients
  tibble(effect = c("weight", "lifespan"), estimate = cf[c("w", "l"), 1], se = cf[c("w", "l"), 2],
         t = cf[c("w", "l"), 3], p = cf[c("w", "l"), 4], n_breeds = nrow(df))
}
refit_model <- function(dd) {
  map_dfr(c(list(all = character(0)), sets) %>% imap(~ list(name = .y, excl = .x)), function(s)
    dd %>% filter(!breed %in% s$excl) %>% group_by(phenotype) %>% group_modify(~ fit_one(.x)) %>% ungroup() %>%
      mutate(set = s$name)) %>%
    group_by(phenotype, effect) %>% mutate(full = estimate[set == "all"], share = estimate / full) %>% ungroup() %>%
    left_join(trait_info %>% select(phenotype, plot_label), by = "phenotype")
}
refits_m <- map(models, refit_model)
refits <- refits_m$score
chk <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  transmute(phenotype, effect = if_else(Effect == "lifespan", "lifespan", "weight"), b_s9 = as.numeric(beta_std.lm)) %>%
  inner_join(refits %>% filter(set == "all") %>% select(phenotype, effect, estimate), by = c("phenotype", "effect"))
message(sprintf("Check against data S9 (all breeds): %d rows, max |difference in standardized effect| = %.2g",
                nrow(chk), max(abs(chk$b_s9 - chk$estimate))))
stopifnot(nrow(chk) == 2 * length(traits), max(abs(chk$b_s9 - chk$estimate)) < 1e-6)
write_tsv(refits, file.path(breed_excl_dir, "refits.tsv"))

# ---- Matched candidates ----
# standardized breed lifespan and log weight, across the breeds with Breed Trait Scores
bz <- model_breeds %>% transmute(breed, zl = as.numeric(scale(lifespan)), zw = as.numeric(scale(log(breed.weight.kg))))
dist_to <- function(b, pool_breeds) {
  x <- bz[bz$breed == b, ]; p <- bz[bz$breed %in% pool_breeds, ]
  setNames(sqrt((p$zl - x$zl)^2 + (p$zw - x$zw)^2), p$breed)
}
cand_for <- function(set_name) {
  pool <- pool_for(set_name)
  ex <- model_breeds %>% filter(breed %in% sets[[set_name]])
  map_dfr(seq_len(nrow(ex)), function(i) {
    e <- ex[i, ]
    dd <- sort(dist_to(e$breed, pool$breed))[seq_len(min(n_near, nrow(pool)))]
    tibble(set = set_name, breed = e$breed, lifespan = e$lifespan, weight = e$breed.weight.kg,
           n_cand = length(dd), max_dist = max(dd), candidates = list(names(dd)),
           cand_lifespan = list(pool$lifespan[match(names(dd), pool$breed)]),
           cand_weight = list(pool$breed.weight.kg[match(names(dd), pool$breed)]))
  })
}
cands <- map_dfr(names(sets), cand_for)
# All distinct matched sets (NULL if more than max_enumerate combinations); part of the cache key
matched_all <- function(cs) {
  if (any(cs$n_cand == 0) || prod(cs$n_cand) > max_enumerate) return(NULL)
  g <- as.matrix(expand.grid(cs$candidates, stringsAsFactors = FALSE))
  g <- g[apply(g, 1, function(r) anyDuplicated(r) == 0), , drop = FALSE]
  if (nrow(g) == 0) return(NULL)
  unique(lapply(seq_len(nrow(g)), function(i) sort(unname(g[i, ]))))
}
# One drawn matched set: excluded breeds with the fewest candidates pick first; part of the cache key
matched_draw <- function(cs, pool) {
  pick <- character(0); n_fb <- 0
  for (i in order(cs$n_cand)) {
    cand <- setdiff(cs$candidates[[i]], pick)
    if (length(cand) == 0) {                                   # all candidates used: nearest unused breed
      dd <- dist_to(cs$breed[i], setdiff(pool$breed, pick))
      cand <- names(dd)[which.min(dd)]; n_fb <- n_fb + 1
    }
    pick <- c(pick, cand[sample.int(length(cand), 1)])
  }
  attr(pick, "n_fallback") <- n_fb
  pick
}

# ---- Fast refits (checked against lm()) ----
prep <- function(dd) {
  sp <- split(dd, dd$phenotype)[traits]
  list(X = lapply(sp, function(x) cbind(1, x$w, x$l) * sqrt(x$wt)),
       y = lapply(sp, function(x) x$y * sqrt(x$wt)), b = lapply(sp, `[[`, "breed"))
}
P <- map(models, prep)
# Effects (lifespan, weight) of every trait with the breeds in excl left out: 2 x traits.
# Part of the cache key.
est_all <- function(excl, M) vapply(seq_along(traits), function(j) {
  k <- !M$b[[j]] %in% excl
  .lm.fit(M$X[[j]][k, , drop = FALSE], M$y[[j]][k])$coefficients[3:2]       # lifespan, weight
}, numeric(2))                                                               # 2 x traits
full_m <- map(P, function(M) { m <- est_all(character(0), M); dimnames(m) <- list(c("lifespan", "weight"), traits); m })
chk_fast <- refits %>% filter(set == "all") %>% mutate(fast = full_m$score[cbind(effect, phenotype)])
stopifnot(max(abs(chk_fast$fast - chk_fast$estimate)) < 1e-8)

# ---- Null sets: drawn once and refitted (cached) ----
# For each breed set and null type: the null sets (all matched sets when there are at most
# n_draws, otherwise n_draws draws), each refitted for every trait. Per trait: the share of the
# all-breeds effect kept, its null median and central 95%, and p_abs_change = (1 + number of null
# sets changing the effect at least as much) / (number of null sets + 1). Across traits, per
# null set: slope of the effect with the set excluded on the all-breeds effect, and median |change|.
obs_m <- map(refits_m, ~ .x %>% filter(set != "all") %>%
               select(set, phenotype, effect, full, estimate, obs_share = share, p_excl = p))
cache_file <- file.path(breed_excl_dir, "null_draws.rds")
cache_key  <- rlang::hash(list(map(models, ~ .x %>% select(phenotype, breed, y, w, l, wt)), sets, n_draws, n_near, max_enumerate,
                               cands %>% select(set, breed, candidates), deparse(est_all), deparse(matched_draw),
                               deparse(matched_all), deparse(pool_for), obs_m, "v3"))
hit <- if (file.exists(cache_file)) readRDS(cache_file) else NULL
if (!force_rebuild && !is.null(hit) && identical(hit$key, cache_key)) {
  null_out <- hit$value; message("cache: null sets (", cache_file, ")")
} else {
  t0 <- Sys.time()
  null_out <- imap(sets, function(excl, set_name) {
    pool <- pool_for(set_name); cs <- cands %>% filter(set == set_name)
    map(c(random = "random", matched = "matched"), function(type) {
      message(sprintf("null sets: %s, %s (%.1f min elapsed)", set_name, type,
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      set.seed(null_seed)
      all_sets <- if (type == "matched") matched_all(cs) else NULL
      if (!is.null(all_sets) && length(all_sets) <= n_draws) {
        draws <- all_sets; enumerated <- TRUE; fb <- 0
      } else {
        draws <- replicate(n_draws, if (type == "random") sample(pool$breed, length(excl)) else matched_draw(cs, pool),
                           simplify = FALSE)
        enumerated <- FALSE; fb <- mean(map_dbl(draws, ~ attr(.x, "n_fallback") %||% 0) > 0)
      }
      res <- imap(P, function(M, mn) {
        arr <- vapply(draws, est_all, matrix(0, 2, length(traits)), M = M)       # 2 x traits x draws
        fm <- full_m[[mn]]
        per_draw <- map_dfr(1:2, function(e) {
          m <- arr[e, , , drop = TRUE]; f <- fm[e, ]
          tibble(effect = rownames(fm)[e], draw = seq_len(ncol(m)),
                 slope = apply(m, 2, function(v) .lm.fit(cbind(1, f), v)$coefficients[2]),
                 median_abs_change = apply(m, 2, function(v) median(abs(v - f))))
        })
        per_trait <- map_dfr(1:2, function(e) {
          eff <- rownames(fm)[e]
          m <- arr[e, , , drop = TRUE]; f <- fm[e, ]
          o <- obs_m[[mn]] %>% filter(set == set_name, effect == eff)
          o <- o$estimate[match(traits, o$phenotype)]
          r <- m / f; dev <- abs(m - f); dev_o <- abs(o - f)
          tibble(effect = eff, phenotype = traits,
                 null_median = apply(r, 1, median), null_p2.5 = apply(r, 1, quantile, 0.025),
                 null_p97.5 = apply(r, 1, quantile, 0.975),
                 share_null_at_or_below = rowMeans(r <= o / f),
                 p_abs_change = (1 + rowSums(dev >= dev_o)) / (ncol(dev) + 1))
        })
        list(per_draw = per_draw, per_trait = per_trait)
      })
      list(res = res, n_sets = length(draws), enumerated = enumerated, share_draws_nearest_breed = fb)
    })
  })
  saveRDS(list(key = cache_key, value = null_out), cache_file)
  message(sprintf("null sets done in %.1f min; cached to %s",
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), cache_file))
}

# ---- Per-trait and across-trait comparisons ----
# p_abs_change_fdr: BH across traits, within each breed set, null type and effect
per_trait_null <- imap_dfr(null_out, function(nl, set_name) imap_dfr(nl, function(z, type) {
  z$res$score$per_trait %>% mutate(set = set_name, null = type, n_sets = z$n_sets, all_sets = z$enumerated,
                                   share_draws_nearest_breed = z$share_draws_nearest_breed)
})) %>%
  left_join(obs_m$score, by = c("set", "phenotype", "effect")) %>%
  group_by(set, null, effect) %>% mutate(p_abs_change_fdr = p.adjust(p_abs_change, "BH")) %>% ungroup() %>%
  left_join(trait_info %>% select(phenotype, plot_label), by = "phenotype")
write_tsv(per_trait_null, file.path(breed_excl_dir, "per_trait_null.tsv"))
obs_across <- refits %>% filter(set != "all") %>% group_by(set, effect) %>%
  summarise(slope = coef(stats_quiet(lm(estimate ~ full)))[2], median_abs_change = median(abs(estimate - full)),
            .groups = "drop") %>%
  mutate(null = "observed", draw = 0L)
across <- bind_rows(imap_dfr(null_out, function(nl, set_name)
                      imap_dfr(nl, ~ .x$res$score$per_draw %>% mutate(set = set_name, null = .y))),
                    obs_across)
write_tsv(across, file.path(breed_excl_dir, "across_traits_null.tsv"))

stats_end()
