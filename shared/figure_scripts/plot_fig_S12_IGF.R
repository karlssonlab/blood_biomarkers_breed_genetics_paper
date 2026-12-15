# plot_fig_S12_IGF.R
# Growth hormone (GH/IGF-1)-related plasma metabolites vs other metabolites: strength of association
# with breed weight, breed lifespan, mortality and the combined score, and the direction of the
# breed-weight and breed-lifespan effects compared with the mouse models.
# GH-related = changed in at least one mouse model with altered GH/IGF-1 signaling (table S6).
#
# Produces: fig. S12, panels A (|z| of GH-related vs other metabolites for four scores, violin +
#           boxplot; p allows for correlation among metabolites: breed-label permutation for the
#           breed-level scores, correlation-adjusted rank-sum for mortality and the combined score)
#           and B (breed-weight vs breed-lifespan z of every metabolite, GH-related metabolites
#           against the quadrant expected if GH/IGF-1 links large size to short life)
# Reads:    ../figure_input_data/DAP_supp_data.rds (raw_S2_ALL_PHENOS, raw_S8_LMER, raw_S10_COX_HAZ,
#           raw_S11_COMBINED, raw_S12_BREED_PHENOS: data S2, S8, S10-S12; raw_S6_IGF1: table S6);
#           ../figure_input_data/longitudinal_ldat.rds (longitudinalData2);
#           caches/fig_S12_IGF/perm_z.rds (its own permutation cache, if present and up to date)
# Writes:   ../figures_pdf|png|svg/fig_S12_IGF.*; caches/fig_S12_IGF/perm_z.rds (permuted z scores);
#           ../figures_stats/plot_fig_S12_IGF.stats.txt, .tests.tsv
# Run after: none (reads only released inputs; its permutation cache is its own)

source("util.cleaning.R")   # loads tidyverse, cowplot; stats log, load_ldat_rds(), save_sci_svg()
stats_begin("plot_fig_S12_IGF")

# ---- Settings ----
model_to_use <- "REML.t.val ~ breed.weight.kg + lifespan"   # Breed Trait Score model of data S11
n_perm    <- 2000   # breed-label permutations
perm_seed <- 1      # seed for the permutations (part of the cache key)
fdr_cut   <- 0.05   # combined-score pFDR cutoff for the enrichment count
repel_seed <- 1     # ggrepel label placement in panel B
fig_w     <- 5      # inches: figure width
fig_h     <- 1.9 * 2.6   # inches: panel A 1.9 in, panel B 1.6 times that

perm_cache_rds <- file.path(cache_root, "fig_S12_IGF", "perm_z.rds")   # cache of the permuted z scores
outpdf <- file.path(local_dir, "figures_pdf", "fig_S12_IGF.pdf")
outpng <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))

# ---- Load data ----
dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
sentence_case_raw_labels()   # trait labels in sentence case
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# ---- Analysis table: one model, with GH/IGF-1 metabolites marked ----
# Combined results (data S11) for the chosen model, complete cases
pdAll <- raw_S11_COMBINED %>% filter(model_used == model_to_use) %>%
  select(-model_used, -in_cox_analysis) %>%
  drop_na()

# Plasma metabolite labels
pdAll <- raw_S2_ALL_PHENOS %>% filter(paper_phenotype_category == "Plasma metabolites") %>%
  select(phenotype, plot_label) %>% distinct() %>%
  inner_join(pdAll)

# GH/IGF-1 annotation (table S6): one row per DAP metabolite measured in at least one mouse
# model with altered GH/IGF-1 signaling. GH = changed in at least one model (direction higher,
# lower or conflicting); gh_dir = direction with more GH/IGF-1 signaling (higher / lower);
# tested = in table S6 (measured in at least one model). Metabolites not in table S6 were not
# measured in these studies.
s6_dir_col <- grep("^Direction", names(raw_S6_IGF1), value = TRUE)
if (length(s6_dir_col) != 1 || !"Metabolite" %in% names(raw_S6_IGF1))
  stop("Table S6 should have columns 'Metabolite' and one 'Direction ...' column; found: ",
       paste(names(raw_S6_IGF1), collapse = ", "))
s6 <- raw_S6_IGF1 %>% transmute(phenotype = Metabolite, gh_dir = .data[[s6_dir_col]], tested = TRUE) %>%
  filter(!is.na(phenotype)) %>%
  mutate(GH = gh_dir %in% c("higher", "lower", "conflicting"))
missing_s6 <- setdiff(s6$phenotype, pdAll$phenotype)
if (length(missing_s6) > 0)
  warning("Table S6 metabolites not in the analysis table (no complete data S11 row): ", paste(missing_s6, collapse = ", "))
pdAll <- pdAll %>% left_join(s6, by = "phenotype") %>%
  replace_na(list(GH = FALSE, tested = FALSE)) %>% ungroup()
stat_note("Main text and Supplementary Methods: plasma metabolites by status in mouse models of altered GH/IGF-1 signaling (table S6)",
          pdAll %>% distinct(phenotype, GH, tested, gh_dir) %>% count(tested, GH, gh_dir) %>% as.data.frame())

# ---- Plot data: |z| for the four scores ----
# Cox absolute z score (mortality association)
pdBox <- pdAll %>% mutate(abs_z_cox = abs(z_cox)) %>% select(phenotype, plot_label, GH, value = abs_z_cox) %>%
  mutate(set = "Mortality hazard ratio (individual dogs)") %>% distinct()

# Breed-level absolute z score for weight and lifespan
pdBox <- pdAll %>% select(phenotype, plot_label, GH, set = Effect, value = z_lm) %>% mutate(value = abs(value)) %>%
  mutate(set = if_else(set == "lifespan", "Effect of breed lifespan on Breed Trait Score",
                       "Effect of breed weight on Breed Trait Score")) %>%
  bind_rows(pdBox)

# Combined score (lifespan effect only)
pdBox <- pdAll %>% filter(Effect == "lifespan") %>% mutate(abs_z_comb = abs(z_comb)) %>%
  select(phenotype, plot_label, GH, value = abs_z_comb) %>%
  mutate(set = "Combined score (breed lifespan and mortality)") %>% bind_rows(pdBox)

# Per score: n, mean and median |z| for GH-related and other metabolites, and the two-sided
# Wilcoxon rank-sum test (treats metabolites as independent; the tests that allow for their
# correlation follow)
gh_summary <- pdBox %>% group_by(set) %>%
  summarize(n_GH = sum(GH), n_other = sum(!GH),
            mean_GH = mean(value[GH]), mean_other = mean(value[!GH]),
            median_GH = median(value[GH]), median_other = median(value[!GH]),
            p_wilcox = stats_quiet(wilcox.test(value[GH], value[!GH]))$p.value, .groups = "drop") %>%
  mutate(set_label = str_replace_all(set, "\n", " "))
cat("\nfig. S12A: |z| of GH/IGF-1-linked vs other plasma metabolites, by score (two-sided Wilcoxon rank-sum)\n")
print(gh_summary %>% select(-set) %>%
        mutate(across(c(mean_GH, mean_other, median_GH, median_other), ~ round(.x, 2)), p_wilcox = signif(p_wilcox, 2)),
      width = 200)

# ---- Breed-label permutation and direction test ----
# The Wilcoxon tests treat metabolites as independent, but many are correlated. Here breed
# weight and breed lifespan are shuffled together across breeds (one shuffle applied to every
# metabolite, so the correlation between metabolites is kept), the Breed Trait Score model is
# refitted for each metabolite (scaled Breed Trait Score ~ scaled breed weight + scaled breed
# lifespan), and the statistic is recomputed.
#   - magnitude: median |z| of GH-related minus other metabolites, for each breed-level effect;
#     two-sided p = (1 + permutations at least as extreme) / (n_perm + 1). Also against only the metabolites
#     measured in the mouse models with no change (tested, not GH-related).
#   - direction: share of GH-related metabolites with a consistent direction in table S6 whose
#     breed-weight effect has the sign expected if larger breeds have more GH/IGF-1 signaling
#     (higher -> positive); one-sided p.
breeds_s12 <- raw_S12_BREED_PHENOS %>% select(breed, breed.weight.kg, lifespan = median_age_death) %>% distinct() %>%
  standardize_breed_names(breed) %>% distinct(breed, .keep_all = TRUE)
s8_met <- standardize_breed_names(raw_S8_LMER, breed) %>%
  filter(phenotype %in% unique(pdAll$phenotype)) %>%
  select(phenotype, breed, t = REML.t.val) %>% mutate(t = as.numeric(t)) %>%
  inner_join(breeds_s12, by = "breed") %>% drop_na(t, breed.weight.kg, lifespan)
fit_z <- function(t, w, l) {   # z (from the two-sided p, as data S11) for weight and lifespan
  X <- cbind(1, as.numeric(scale(w)), as.numeric(scale(l))); y <- as.numeric(scale(t))
  f <- .lm.fit(X, y); df <- length(y) - 3
  se <- sqrt(diag(chol2inv(qr.R(qr(X)))) * sum(f$residuals^2) / df)[2:3]
  tt <- f$coefficients[2:3] / se
  sign(tt) * qnorm(pt(abs(tt), df, lower.tail = FALSE), lower.tail = FALSE)   # = sign * qnorm(p/2, lower = FALSE), as data S11
}
by_ph <- split(s8_met, s8_met$phenotype)
all_breeds <- unique(s8_met$breed)
bw <- deframe(breeds_s12 %>% select(breed, breed.weight.kg)); bl <- deframe(breeds_s12 %>% select(breed, lifespan))
z_for <- function(perm) {   # perm: named vector, breed -> breed whose weight and lifespan it takes
  t(vapply(by_ph, function(d) fit_z(d$t, bw[perm[d$breed]], bl[perm[d$breed]]), numeric(2)))
}
ident <- setNames(all_breeds, all_breeds)
z_obs <- z_for(ident)   # rows: metabolites; columns: weight, lifespan (refitted, as the null draws)
# The same z scores as stored in data S11 (z_lm); the panel and the printed values use the stored
# ones, the permutation test the refitted ones (observed and null from the same function)
z_s11 <- raw_S11_COMBINED %>% filter(Effect %in% c("breed.weight.kg", "lifespan")) %>%
  transmute(phenotype, Effect, z_lm = as.numeric(z_lm)) %>%
  pivot_wider(names_from = Effect, values_from = z_lm)
z_s11 <- as.matrix(z_s11[match(rownames(z_obs), z_s11$phenotype), c("breed.weight.kg", "lifespan")])
rownames(z_s11) <- rownames(z_obs)
stopifnot("refitted z differs from data S11 z_lm" = isTRUE(all.equal(unname(z_obs), unname(z_s11), tolerance = 1e-6)))
ann <- pdAll %>% distinct(phenotype, GH, tested, gh_dir) %>% filter(phenotype %in% rownames(z_obs))
ann <- ann[match(rownames(z_obs), ann$phenotype), ]
stat_fun <- function(z) {
  a <- abs(z); gh <- ann$GH; other <- !ann$GH; tested_other <- ann$tested & !ann$GH
  dir_ok <- ann$gh_dir %in% c("higher", "lower")
  c(w_all    = median(a[gh, 1]) - median(a[other, 1]),
    l_all    = median(a[gh, 2]) - median(a[other, 2]),
    w_tested = median(a[gh, 1]) - median(a[tested_other, 1]),
    l_tested = median(a[gh, 2]) - median(a[tested_other, 2]),
    dir_w    = mean(sign(z[dir_ok, 1]) == ifelse(ann$gh_dir[dir_ok] == "higher", 1, -1)))
}
obs  <- stat_fun(z_obs)
# Permuted z scores are cached: they depend only on data S8, breed weight and lifespan, the seed
# and n_perm, so changing the GH set or the statistics does not rerun the refits. The cache is
# rebuilt when its inputs change; delete the file to force a rebuild.
perm_cache <- perm_cache_rds
perm_key <- list(n_perm = n_perm, seed = perm_seed, phenotypes = rownames(z_obs),
                 data = round(c(sum(s8_met$t), sum(s8_met$t^2), nrow(s8_met), sum(breeds_s12$breed.weight.kg, na.rm = TRUE),
                                sum(breeds_s12$lifespan, na.rm = TRUE)), 6), z_obs = round(sum(z_obs), 6))
perm_z <- NULL
if (file.exists(perm_cache)) {
  cached <- readRDS(perm_cache)
  if (identical(cached$key, perm_key)) {
    perm_z <- cached$perm_z
    message("Permuted z scores read from ", perm_cache)
  } else message("Inputs changed since ", perm_cache, " was written; rebuilding")
}
if (is.null(perm_z)) {
  set.seed(perm_seed)
  perm_z <- replicate(n_perm, { p <- setNames(sample(all_breeds), all_breeds); z_for(p) }, simplify = FALSE)
  dir.create(dirname(perm_cache), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(key = perm_key, perm_z = perm_z), perm_cache)
  message(n_perm, " permutations computed and cached in ", perm_cache)
}
perm <- t(vapply(perm_z, stat_fun, numeric(length(obs))))
p_two <- function(k) (sum(abs(perm[, k]) >= abs(obs[k])) + 1) / (n_perm + 1)
p_one <- function(k) (sum(perm[, k] >= obs[k]) + 1) / (n_perm + 1)
perm_tab <- tibble(
  test = c("breed weight: median |z|, GH-related minus all others",
           "breed lifespan: median |z|, GH-related minus all others",
           "breed weight: median |z|, GH-related minus tested with no change",
           "breed lifespan: median |z|, GH-related minus tested with no change",
           "breed weight: share of GH-related metabolites in the expected direction"),
  n = c(sprintf("%d vs %d", sum(ann$GH), sum(!ann$GH)), sprintf("%d vs %d", sum(ann$GH), sum(!ann$GH)),
        sprintf("%d vs %d", sum(ann$GH), sum(ann$tested & !ann$GH)), sprintf("%d vs %d", sum(ann$GH), sum(ann$tested & !ann$GH)),
        sprintf("%d of %d", round(obs[["dir_w"]] * sum(ann$gh_dir %in% c("higher", "lower"))),
                sum(ann$gh_dir %in% c("higher", "lower")))),
  observed = round(obs, 3),
  perm_mean = round(colMeans(perm), 3),
  p = signif(c(p_two("w_all"), p_two("l_all"), p_two("w_tested"), p_two("l_tested"), p_one("dir_w")), 2),
  sided = c("two", "two", "two", "two", "one"),
  # null distribution from the permutations: central 95% range, and the observed value needed
  # for p < 0.05 (|difference| for the two-sided tests; share for the one-sided direction test)
  null_2.5  = round(apply(perm, 2, quantile, 0.025), 3),
  null_97.5 = round(apply(perm, 2, quantile, 0.975), 3),
  needed_for_p05 = round(c(apply(abs(perm[, 1:4]), 2, quantile, 0.95), quantile(perm[, 5], 0.95)), 3))
stat_note(sprintf(paste0("Main text and fig. S12A: breed-label permutation (%d shuffles of breed weight and lifespan across breeds; ",
                         "refitted Breed Trait Score model)"), n_perm),
          as.data.frame(perm_tab))
stat_note("fig. S12: GH-related metabolites with a consistent direction, breed-weight z and the expected sign",
          tibble(phenotype = rownames(z_s11), z_weight = round(z_s11[, 1], 2)) %>%
            inner_join(ann %>% filter(gh_dir %in% c("higher", "lower")) %>% select(phenotype, gh_dir), by = "phenotype") %>%
            mutate(expected_sign = if_else(gh_dir == "higher", "+", "-"),
                   agrees = sign(z_weight) == if_else(gh_dir == "higher", 1, -1)) %>%
            arrange(gh_dir, desc(z_weight)) %>% as.data.frame())
# check: the count in the expected direction matches the permutation statistic
dir_check <- tibble(phenotype = rownames(z_obs), z_weight = z_obs[, 1]) %>%
  inner_join(ann %>% filter(gh_dir %in% c("higher", "lower")) %>% select(phenotype, gh_dir), by = "phenotype") %>%
  mutate(agrees = sign(z_weight) == if_else(gh_dir == "higher", 1, -1))
stopifnot(sum(dir_check$agrees) == round(obs[["dir_w"]] * nrow(dir_check)))

# ---- Correlation-adjusted tests ----
# The mortality and combined scores have no breed labels to shuffle (mortality is from individual
# dogs), so they use the rank-sum test of Wu & Smyth 2012 (CAMERA;
# limma::rankSumTestWithCorrelation), which inflates the variance of the Wilcoxon statistic by the
# mean correlation among the GH-related metabolites' statistics. The statistic tested is |z|; for
# z scores with correlation r, the correlation of |z| is
# g(r) = (2/pi)(r asin r + sqrt(1 - r^2) - 1) / (1 - 2/pi), about r^2.
#   - mortality (Cox z in individual dogs): r = correlation between metabolites across dogs (first
#     sample per dog, rank-transformed, adjusted for the Cox covariates age, sex and weight).
#   - combined score (z = (-z_lm + z_cox)/sqrt(2)): r from the element-wise mean of the breed-level
#     correlation matrix (Breed Trait Scores across breeds) and the dog-level one, over the
#     GH-related metabolites in both.
#   - breed weight and lifespan: the same test with the breed-level r, as a check on the
#     permutation p.
rank_sum_corr <- function(stat, index, correlation) {   # reimplements limma::rankSumTestWithCorrelation; two-sided
  n <- length(stat); r <- rank(stat); n1 <- sum(index); n2 <- n - n1
  U  <- n1 * n2 + n1 * (n1 + 1) / 2 - sum(r[index]); mu <- n1 * n2 / 2
  s2 <- if (correlation == 0) n1 * n2 * (n + 1) / 12 else
    (asin(1) * n1 * n2 + asin(0.5) * n1 * n2 * (n2 - 1) + asin(correlation / 2) * n1 * (n1 - 1) * n2 * (n2 - 1) +
       asin((correlation + 1) / 2) * n1 * (n1 - 1) * n2) / 2 / pi
  nt <- table(r); if (any(nt > 1)) s2 <- s2 * (1 - sum(nt * (nt + 1) * (nt - 1)) / (n * (n + 1) * (n - 1)))
  p_less <- pnorm((U - 0.5 - mu) / sqrt(s2), lower.tail = FALSE); p_greater <- pnorm((U + 0.5 - mu) / sqrt(s2))
  min(1, 2 * min(p_less, p_greater))
}
g_abs <- function(r) (2 / pi * (r * asin(r) + sqrt(1 - r^2)) - 2 / pi) / (1 - 2 / pi)   # correlation of |z|
mean_pair <- function(m) mean(m[upper.tri(m)], na.rm = TRUE)
gh_set <- pdAll %>% distinct(phenotype, GH) %>% filter(GH) %>% pull(phenotype)

# breed level: Breed Trait Scores, metabolites x breeds
wide_b <- s8_met %>% select(phenotype, breed, t) %>% pivot_wider(names_from = phenotype, values_from = t)
R_b <- cor(as.matrix(wide_b[, intersect(gh_set, names(wide_b))]), use = "pairwise.complete.obs")

# dog level: first sample per dog from the longitudinal data of the mortality models
ld <- as_tibble(load_ldat_rds("longitudinalData2"))
name_key <- function(x) str_remove_all(tolower(x), "[^a-z0-9]")
key_gh   <- raw_S10_COX_HAZ %>% filter(phenotype %in% gh_set) %>% distinct(phenotype, trait = abbreviated_phenotype) %>%
  mutate(col = names(ld)[match(name_key(trait), name_key(names(ld)))]) %>% filter(!is.na(col))
ld1 <- ld %>% mutate(tstart = as.numeric(tstart)) %>% group_by(dog_id) %>%
  slice_min(tstart, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(age = as.numeric(recruitmentAge), bestWt = as.numeric(bestWt))
resid_rank <- function(v) {   # rank-transformed value, adjusted for age, sex and weight
  d <- tibble(v = as.numeric(v), age = ld1$age, sex = ld1$sex, wt = ld1$bestWt)
  out <- rep(NA_real_, nrow(d)); ok <- complete.cases(d)
  out[ok] <- .lm.fit(model.matrix(~ age + sex + wt, d[ok, ]), rank(d$v[ok]))$residuals; out   # .lm.fit: not echoed to the stats log
}
M_d <- sapply(key_gh$col, function(cl) resid_rank(ld1[[cl]])); colnames(M_d) <- key_gh$phenotype
R_d <- cor(M_d, use = "pairwise.complete.obs")

r_breed <- mean_pair(g_abs(R_b)); r_dog <- mean_pair(g_abs(R_d))
r_comb  <- mean_pair(g_abs((R_b[key_gh$phenotype, key_gh$phenotype] + R_d) / 2))
stat_note("fig. S12A: mean correlation among GH-related metabolites (z, and |z| used in the tests)",
          tibble(level = c("breed (Breed Trait Scores across breeds)", "dog (first sample, adjusted for age, sex, weight)",
                           "combined score"),
                 n_metabolites = c(ncol(R_b), ncol(R_d), ncol(R_d)),
                 mean_r_z = round(c(mean_pair(R_b), mean_pair(R_d),
                                    mean_pair((R_b[key_gh$phenotype, key_gh$phenotype] + R_d) / 2)), 3),
                 mean_r_absz = round(c(r_breed, r_dog, r_comb), 3)) %>% as.data.frame())

r_by_set <- c("Effect of breed weight on Breed Trait Score" = r_breed, "Effect of breed lifespan on Breed Trait Score" = r_breed,
              "Mortality hazard ratio (individual dogs)" = r_dog, "Combined score (breed lifespan and mortality)" = r_comb)
p_perm_by_set <- c("Effect of breed weight on Breed Trait Score" = p_two("w_all"),
                   "Effect of breed lifespan on Breed Trait Score" = p_two("l_all"))
gh_summary <- gh_summary %>%
  mutate(r_absz = r_by_set[as.character(set)],
         p_camera = map2_dbl(as.character(set), r_absz, ~ { d <- pdBox %>% filter(set == .x); rank_sum_corr(d$value, d$GH, .y) }),
         p_perm = p_perm_by_set[as.character(set)],
         p_panel = coalesce(p_perm, p_camera),
         test_panel = if_else(!is.na(p_perm), "Permutation", "Corr.-adjusted"))
stat_note(paste0("Main text (p >= 0.16) and fig. S12A tests: Wilcoxon (independent metabolites), correlation-adjusted rank-sum, ",
                 "breed-label permutation; p_panel is printed on the figure"),
          gh_summary %>% transmute(set_label, n_GH, n_other, median_GH = round(median_GH, 2), median_other = round(median_other, 2),
                                   p_wilcox = signif(p_wilcox, 2), r_absz = round(r_absz, 3), p_camera = signif(p_camera, 2),
                                   p_perm = signif(p_perm, 2), p_panel = signif(p_panel, 2), test_panel) %>% as.data.frame())

# ---- Panel A: |z| of GH-related vs other metabolites, four scores as facets ----
# Facet order: breed-level effects, then mortality, then combined score
pdBox <- pdBox %>% mutate(set = factor(set, levels = c("Effect of breed weight on Breed Trait Score",
                                                      "Effect of breed lifespan on Breed Trait Score",
                                                      "Mortality hazard ratio (individual dogs)",
                                                      "Combined score (breed lifespan and mortality)")))
gh_summary <- gh_summary %>% mutate(set = factor(set, levels = levels(pdBox$set)))
n_GH <- sum(pdBox$GH[pdBox$set == pdBox$set[1]]); n_other <- sum(!pdBox$GH[pdBox$set == pdBox$set[1]])
x_max <- max(pdBox$value, na.rm = TRUE)

# Shared y axis (group labels once) and x axis; facet text = medians and the p that allows for
# correlation among metabolites
facet_titles <- c("Effect of breed weight on Breed Trait Score" = "Breed weight\n(Breed Trait Score)",
                  "Effect of breed lifespan on Breed Trait Score" = "Breed lifespan\n(Breed Trait Score)",
                  "Mortality hazard ratio (individual dogs)" = "Mortality\n(individual dogs)",
                  "Combined score (breed lifespan and mortality)" = "Combined score\n(lifespan and mortality)")
gh_text_f <- gh_summary %>%
  mutate(label = paste0("Medians ", sprintf("%.2f", median_GH), " vs ", sprintf("%.2f", median_other),
                        "\np = ", map_chr(p_panel, fmt_sci)))   # "7.3 × 10⁻⁶" below 0.001
p_facet <- ggplot(pdBox, aes(x = value, y = GH)) +
  geom_violin(aes(color = GH, fill = GH), alpha = 0.25, linewidth = 0.25) +
  geom_boxplot(fill = NA, outlier.size = 0.5, outlier.alpha = 0.25, outlier.shape = 16, linewidth = 0.25, width = 0.25) +
  geom_text(data = gh_text_f, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.1, size = txt_mm * 0.9, lineheight = 0.9) +
  facet_wrap(~ set, nrow = 1, labeller = as_labeller(facet_titles)) +
  scale_color_manual(values = c("TRUE" = "#8da0cb", "FALSE" = "#BDBDBD")) +
  scale_fill_manual(values = c("TRUE" = "#8da0cb", "FALSE" = "#BDBDBD")) +
  scale_y_discrete(NULL, breaks = c("TRUE", "FALSE"),
                   labels = c(paste0("Growth hormone\nrelated (n = ", n_GH, ")"), paste0("Others\n(n = ", n_other, ")")),
                   expand = expansion(add = c(0.6, 1.0))) +   # room above for the panel text
  scale_x_continuous("Strength of association (|z|)", breaks = seq(0, 10, by = 2), limits = c(0, x_max * 1.02)) +
  theme_cowplot(6) + theme_axis_text() +
  theme(legend.position = "none",
        strip.background = element_blank(), strip.text = element_text(size = 6, face = "bold", hjust = 0),
        axis.line.x = element_line(linewidth = 0.25), axis.line.y = element_blank(),
        axis.ticks.y = element_blank(), axis.ticks.x = element_line(linewidth = 0.25),
        axis.text.y = element_text(size = 6), panel.spacing.x = unit(8, "pt"),
        plot.margin = margin(t = 4, r = 8, b = 4, l = 2))

# ---- Panel B: breed-weight vs breed-lifespan effects ----
# All metabolites, effect of breed weight (x) vs effect of breed lifespan (y) on Breed Trait Score
# (signed z, joint model, as data S11). If GH/IGF-1 signaling links large size to short life,
# metabolites higher with more GH signaling should be higher in heavy, short-lived breeds (lower
# right, shaded orange) and those lower with GH signaling the reverse (upper left, shaded blue).
# Statistic: share of the GH-related metabolites with a consistent direction that fall in their
# expected quadrant; one-sided p = (1 + permutations with as large a share) / (n_perm + 1), from
# the cached breed-label permutations. Chance is below 25%
# because, with weight and lifespan in one model, the two effects are positively correlated
# across metabolites (points lie along the diagonal).
quad_stat <- function(z) {
  dir_ok <- ann$gh_dir %in% c("higher", "lower"); e <- ifelse(ann$gh_dir[dir_ok] == "higher", 1, -1)
  mean(sign(z[dir_ok, 1]) == e & sign(z[dir_ok, 2]) == -e)
}
quad_obs  <- quad_stat(z_obs)
quad_null <- vapply(perm_z, quad_stat, numeric(1))
quad_p    <- (sum(quad_null >= quad_obs) + 1) / (length(quad_null) + 1)
n_dir     <- sum(ann$gh_dir %in% c("higher", "lower"))
stat_note(paste("Main text and fig. S12B: GH-related metabolites (consistent direction) in the quadrant expected from the mouse",
                "models (expected by chance: null_mean x number of metabolites)"),
          tibble(in_expected_quadrant = sprintf("%d of %d", round(quad_obs * n_dir), n_dir),
                 share = round(quad_obs, 3), null_mean = round(mean(quad_null), 3),
                 null_95 = round(quantile(quad_null, 0.95), 3), p_one_sided = signif(quad_p, 2)) %>% as.data.frame())

short_lab <- function(x) recode(x, "iso-Leucine--allo-isoLeucine" = "Isoleucine", "Leucine--D-Norleucine" = "Leucine",
                                "2-Hydroxyisobutyrate-2-Hydroxybutyrate" = "2-Hydroxy(iso)butyrate", "3HBA" = "3-Hydroxybutyrate",
                                "Aspartic-Acid" = "Aspartate", "Glutamic-acid" = "Glutamate")
sc_lev <- c("Higher with more GH/IGF-1 signaling", "Lower with more GH/IGF-1 signaling", "Conflicting in mouse models",
            "Other metabolites")
sc_d <- tibble(phenotype = rownames(z_s11), z_weight = z_s11[, 1], z_lifespan = z_s11[, 2]) %>%
  left_join(ann %>% select(phenotype, GH, gh_dir), by = "phenotype") %>%
  left_join(pdAll %>% distinct(phenotype, .keep_all = TRUE) %>% select(phenotype, plot_label), by = "phenotype") %>%
  mutate(label = short_lab(coalesce(plot_label, phenotype)),
         grp = factor(case_when(gh_dir == "higher" ~ sc_lev[1], gh_dir == "lower" ~ sc_lev[2],
                                gh_dir == "conflicting" ~ sc_lev[3], TRUE ~ sc_lev[4]), levels = sc_lev),
         in_quad = (gh_dir == "higher" & z_weight > 0 & z_lifespan < 0) | (gh_dir == "lower" & z_weight < 0 & z_lifespan > 0)) %>%
  arrange(desc(grp))   # GH-related points drawn last (on top)
sc_cols   <- setNames(c("#D55E00", "#0072B2", "#555555", "#8C8C8C"), sc_lev)
sc_shapes <- setNames(c(24, 25, 23, 16), sc_lev)   # up triangle = higher with GH, down = lower, diamond = conflicting
sc_leg <- c("Raised by GH/IGF-1 in mice", "Lowered by GH/IGF-1 in mice", "Conflicting in mouse models")
x_rng <- range(sc_d$z_weight) + c(-0.3, 0.3); y_rng <- range(sc_d$z_lifespan) + c(-0.7, 0.9)   # headroom for the corner labels
# Label placement: the labels repel from every point and also from invisible points along the
# axis lines and over the four corner labels, so no label sits on a line or a corner label
grid_box <- function(x0, x1, y0, y1) expand_grid(z_weight = seq(x0, x1, length.out = 10), z_lifespan = seq(y0, y1, length.out = 4))
cw <- 2.3; ch <- 0.75   # corner label size, in z units
avoid <- bind_rows(
  tibble(z_weight = 0, z_lifespan = seq(y_rng[1], y_rng[2], length.out = 80)),
  tibble(z_weight = seq(x_rng[1], x_rng[2], length.out = 100), z_lifespan = 0),
  grid_box(x_rng[1], x_rng[1] + cw, y_rng[2] - ch, y_rng[2]), grid_box(x_rng[2] - cw, x_rng[2], y_rng[2] - ch, y_rng[2]),
  grid_box(x_rng[1], x_rng[1] + cw, y_rng[1], y_rng[1] + ch), grid_box(x_rng[2] - cw, x_rng[2], y_rng[1], y_rng[1] + ch)) %>%
  mutate(label = "", grp = factor(sc_lev[4], levels = sc_lev))
rep_d <- bind_rows(sc_d %>% mutate(label = if_else(GH, label, "")) %>% select(z_weight, z_lifespan, label, grp), avoid)
p_sc <- ggplot(sc_d, aes(x = z_weight, y = z_lifespan)) +
  # quadrants expected if GH/IGF-1 links large size to short life
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0, fill = sc_cols[1], alpha = 0.06) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf, fill = sc_cols[2], alpha = 0.06) +
  # quadrant labels, same format in all four corners (inset from the axes); coloured where the
  # mouse models give an expectation
  annotate("text", x = x_rng[1] + 0.1, y = y_rng[2] - 0.1, hjust = 0, vjust = 1, size = txt_mm, color = sc_cols[2], lineheight = 0.9,
           label = "Higher in light,\nlong-lived breeds") +
  annotate("text", x = x_rng[2] - 0.1, y = y_rng[1] + 0.1, hjust = 1, vjust = 0, size = txt_mm, color = sc_cols[1], lineheight = 0.9,
           label = "Higher in heavy,\nshort-lived breeds") +
  annotate("text", x = x_rng[2] - 0.1, y = y_rng[2] - 0.1, hjust = 1, vjust = 1, size = txt_mm, color = "grey40", lineheight = 0.9,
           label = "Higher in heavy,\nlong-lived breeds") +
  annotate("text", x = x_rng[1] + 0.1, y = y_rng[1] + 0.1, hjust = 0, vjust = 0, size = txt_mm, color = "grey40", lineheight = 0.9,
           label = "Higher in light,\nshort-lived breeds") +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey55") + geom_vline(xintercept = 0, linewidth = 0.25, color = "grey55") +
  geom_point(data = sc_d %>% filter(!GH), color = sc_cols[4], shape = 16, size = 0.7) +
  geom_point(data = sc_d %>% filter(GH), aes(fill = grp, shape = grp), color = "white", stroke = 0.2, size = 1.8) +
  ggrepel::geom_text_repel(data = rep_d, aes(label = label, color = grp), size = txt_mm * 0.85,
                           segment.size = 0.15, segment.color = "grey50", min.segment.length = 0.15, max.overlaps = Inf,
                           box.padding = 0.2, point.padding = 0.15, force = 3, max.iter = 20000, seed = repel_seed, show.legend = FALSE) +
  scale_fill_manual(NULL, values = sc_cols[1:3], breaks = sc_lev[1:3], labels = sc_leg) +
  scale_shape_manual(NULL, values = sc_shapes[1:3], breaks = sc_lev[1:3], labels = sc_leg) +
  scale_color_manual(values = sc_cols, guide = "none") +
  scale_x_continuous("Effect of breed weight on Breed Trait Score (z)", expand = c(0, 0)) +
  scale_y_continuous("Effect of breed lifespan\non Breed Trait Score (z)", expand = c(0, 0)) +
  coord_cartesian(xlim = x_rng, ylim = y_rng) +
  ggtitle(sprintf("GH-related metabolites in the expected quadrant: %d of %d (%.0f%% expected by chance; one-sided permutation p = %s)",
                  round(quad_obs * n_dir), n_dir, 100 * mean(quad_null), fmt_sci(quad_p))) +
  theme_cowplot(6) + theme_axis_text() +
  theme(plot.title = element_text(size = 6, face = "bold", hjust = 0, margin = margin(b = 3)),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),   # below: the top right holds hydroxyproline
        legend.text = element_text(size = 6), legend.key.size = unit(7, "pt"),
        legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
        plot.margin = margin(t = 4, r = 8, b = 2, l = 2)) +
  guides(fill = guide_legend(override.aes = list(size = 2)), shape = guide_legend())   # one legend (fill and shape merge); size set once

# ---- Assemble and save ----
p_box <- plot_grid(p_facet, p_sc, ncol = 1, labels = c("A", "B"), label_size = 8, rel_heights = c(1, 1.6))
ggsave(plot = p_box, filename = outpdf, width = fig_w, height = fig_h, device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot = p_box, filename = outpng, width = fig_w, height = fig_h, dpi = 300, bg = "white")
save_sci_svg(p_box, outpdf, width = fig_w, height = fig_h)   # SVG copy in ../figures_svg

# ---- Enrichment among significant metabolites (stats log only) ----
# GH/IGF-1-related metabolites among the plasma metabolites with a significant combined score
# (pFDR <= fdr_cut), observed vs expected by chance (n_sig x n_GH / n_metabolites), with a
# one-sided hypergeometric test for enrichment
gh_comb <- pdAll %>% filter(Effect == "lifespan", !is.na(p_comb_fdr)) %>% distinct(phenotype, .keep_all = TRUE)
n_met   <- nrow(gh_comb); n_gh <- sum(gh_comb$GH)
sig_gh  <- gh_comb %>% filter(p_comb_fdr <= fdr_cut)
k_gh    <- sum(sig_gh$GH)
cat(sprintf(paste0("\nMain text: GH/IGF-1-related among metabolites with combined pFDR <= %g: %d of %d (%s); ",
                   "expected by chance %.1f (%d x %d / %d); hypergeometric p (enrichment) = %.2g ",
                   "(assumes metabolites are independent; correlation between them makes this p too small, ",
                   "so observed vs expected is the main comparison)\n"),
            fdr_cut, k_gh, nrow(sig_gh), paste(sig_gh$phenotype[sig_gh$GH], collapse = ", "),
            nrow(sig_gh) * n_gh / n_met, nrow(sig_gh), n_gh, n_met,
            phyper(k_gh - 1, n_gh, n_met - n_gh, nrow(sig_gh), lower.tail = FALSE)))

stats_end()
