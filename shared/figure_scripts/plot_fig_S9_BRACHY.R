# plot_fig_S9_BRACHY.R
# Do brachycephalic (flat-faced) breeds account for the associations of blood traits with breed
# lifespan (data S9)? Refits of the data S9 Breed Trait Score model without these breeds, against
# reference exclusions of the same number of other breeds.
#
# Produces: Fig. S9. A-D: partial residual plots (Breed Trait Score adjusted for breed weight vs
#           breed median lifespan) for the blood traits associated with breed lifespan
#           (meta-regression pFDR <= 0.05, data S9); E: effect of breed lifespan without the
#           brachycephalic breeds, as a share of the effect in all breeds, against excluding the
#           same number of other breeds at random or matched on lifespan and weight; F: slope across
#           all blood traits of the effect of breed lifespan or weight with a breed set excluded on
#           the effect in all breeds, for breeds at high risk of airway obstruction or of death from
#           cancer, metabolic, vascular or inflammatory disease, against the same random and matched
#           exclusions.
#           Stats log only: how the brachycephalic breeds differ from other breeds (lifespan,
#           Breed Trait Scores, ranks), and brachycephalic ancestry and these traits in individual
#           dogs (all dogs and mixed-breed dogs).
# Reads:    ../figure_input_data/DAP_supp_data.rds (raw_S2_ALL_PHENOS, raw_S8_LMER,
#           raw_S9_TRAIT_SCORE_LIFESPAN, raw_S12_BREED_PHENOS, raw_S14_SEQ_DOGS, raw_S15_BREED_ANC);
#           caches/BREED_EXCLUSION_SENSITIVITY/ (breed_sets.tsv, refits.tsv, per_trait_null.tsv,
#           across_traits_null.tsv); ../figure_input_data/DAP_gwas_input_data.rds (individual dogs)
# Writes:   ../figures_pdf|png|svg/fig_S9_BRACHY.*; ../figures_stats/plot_fig_S9_BRACHY.stats.txt, .tests.tsv
# Run after: run.BREED_EXCLUSION_SENSITIVITY.R (its caches)
#
# The refits come from run.BREED_EXCLUSION_SENSITIVITY.R: the data S9 joint model (Breed Trait
# Score ~ breed weight + breed lifespan; score, weight and lifespan standardized with their means
# and SDs in ALL breeds, so effects are on the same scale with and without the excluded breeds),
# refitted without the high-risk brachycephalic breeds (bulldog, French bulldog, pug) and without
# all brachycephalic breeds (breed_skull_shape()), and after excluding the same number of other,
# non-brachycephalic breeds, at random or matched to the excluded breeds on breed lifespan and
# weight. The meta-regression of data S9 is not refitted.

suppressPackageStartupMessages(library(ggrepel))   # geom_text_repel (tidyverse and cowplot: util.cleaning.R)
source("util.cleaning.R")   # breed names, skull shape, ancestry, stats log
stats_begin("plot_fig_S9_BRACHY")

# ---- Settings ----
max_fdr <- 0.05   # pFDR threshold: traits associated with breed lifespan, significant Breed Trait Scores
red_sig <- "#D7301F"   # significant Breed Trait Scores and the brachycephalic exclusions
creat_ph <- "krt_cp_creatinine_value_ln_transformed"   # creatinine: added to the breed comparisons (stats log)
# Individual-dog analysis (stats log only)
carrier_frac    <- 0.05   # a dog "carries" the ancestry with at least this fraction of it
high_anc_frac   <- 0.25   # second, higher ancestry fraction for the counts
min_carriers    <- 5      # ancestry models are fitted only with at least this many carriers
repel_seed <- 1           # ggrepel label placement (panels A-D)
# Figure size (inches)
w_S9  <- 6.5                                  # figure width
h_ref <- 2.05; h_key <- 0.3; h_gap <- 0.1     # lower row panels, the key below them (two rows), and the gap above
key_rows <- 2                                  # rows of the key under E
w_mix <- 2.63                                 # width of panel F (E takes the rest)
h_pr  <- 4.0                                  # panels A-D
outpdf  <- file.path(local_dir, "figures_pdf", "fig_S9_BRACHY.pdf")
outpng  <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))

# ---- Data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# Breed covariates as in data S9, plus skull shape
breeds <- raw_S12_BREED_PHENOS %>% select(breed, breed.weight.kg, lifespan = median_age_death) %>% distinct()
breeds <- standardize_breed_names(breeds, breed)
breeds <- convert_yesno_to_logical(breeds)
breeds <- breeds %>%
  left_join(breed_skull_shape() %>% select(breed, brachycephalic, high_risk_brachy), by = "breed")

d <- standardize_breed_names(raw_S8_LMER, breed) %>%
  select(phenotype, breed, REML.t.val, REML.effect, REML.SD, score_fdr = ML.anova.p.adj_benjhoch_FDR) %>%
  inner_join(breeds, by = "breed") %>%
  mutate(across(c(REML.t.val, REML.effect, REML.SD, breed.weight.kg, lifespan), as.numeric))
# All-breeds mean and SD of score, weight and lifespan for each trait (breeds with all three)
scl_lm <- d %>% drop_na(REML.t.val, breed.weight.kg, lifespan) %>%
  group_by(phenotype) %>%
  summarise(lm_t_mean = mean(REML.t.val),     lm_t_sd = sd(REML.t.val),
            lm_w_mean = mean(breed.weight.kg), lm_w_sd = sd(breed.weight.kg),
            lm_l_mean = mean(lifespan),        lm_l_sd = sd(lifespan), .groups = "drop")
d <- d %>% left_join(scl_lm, by = "phenotype") %>% mutate(score_fdr = as.numeric(score_fdr))

trait_info <- raw_S2_ALL_PHENOS %>% distinct(phenotype, .keep_all = TRUE) %>%
  select(phenotype, plot_label, paper_phenotype_category) %>%
  mutate(blood = paper_phenotype_category %in% c("Plasma metabolites", "Clinical analytes"))

sets <- list(
  all             = function(x) x,
  excl_high_risk  = function(x) filter(x, !(high_risk_brachy %in% TRUE)),
  excl_all_brachy = function(x) filter(x, !(brachycephalic %in% TRUE)))

removed <- function(fn) setdiff(unique(d$breed), unique(fn(d)$breed))

# ---- Exclusion refits and reference exclusions (run.BREED_EXCLUSION_SENSITIVITY.R caches) ----
ex_files <- file.path(breed_excl_dir, c("breed_sets.tsv", "refits.tsv", "per_trait_null.tsv", "across_traits_null.tsv"))
if (!all(file.exists(ex_files)))
  stop("Run run.BREED_EXCLUSION_SENSITIVITY.R first: it writes ", paste(ex_files, collapse = ", "))
ex_sets   <- read_tsv(ex_files[1], show_col_types = FALSE)
ex_refits <- read_tsv(ex_files[2], show_col_types = FALSE)
ex_null   <- read_tsv(ex_files[3], show_col_types = FALSE)
ex_across <- read_tsv(ex_files[4], show_col_types = FALSE)
brachy_sets <- c("excl_high_risk", "excl_all_brachy")
# Breeds removed among those in the model (Breed Trait Score, breed weight and lifespan present)
removed_model <- function(fn) {
  dm <- d %>% drop_na(REML.t.val, breed.weight.kg, lifespan)
  setdiff(unique(dm$breed), unique(fn(dm)$breed))
}
for (s in brachy_sets)   # the cached breed sets must be the ones defined here
  if (!setequal(ex_sets$breed[ex_sets$set == s], removed_model(sets[[s]])))
    stop("Breed set ", s, " in ", ex_files[1], " differs from this script: rerun run.BREED_EXCLUSION_SENSITIVITY.R")
chk_ex <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  transmute(phenotype, effect = if_else(Effect == "lifespan", "lifespan", "weight"),
            b_s9 = as.numeric(beta_std.lm)) %>%
  inner_join(ex_refits %>% filter(set == "all"), by = c("phenotype", "effect"))
stopifnot(max(abs(chk_ex$b_s9 - chk_ex$estimate)) < 1e-6)

# Traits associated with breed lifespan (panels A-E): blood traits with pFDR <= max_fdr in the
# meta-regression of data S9
life_traits <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  filter(Effect == "lifespan", as.numeric(p_adj_fdr.meta) <= max_fdr) %>%
  semi_join(trait_info %>% filter(blood), by = "phenotype") %>% pull(phenotype)
stat_message(sprintf("fig. S9A-E: traits associated with breed lifespan (meta-regression pFDR <= %.2f): %s", max_fdr,
                     paste(trait_info$plot_label[match(life_traits, trait_info$phenotype)], collapse = ", ")))

stat_note("fig. S9: brachycephalic breeds removed",
          imap_dfr(sets[-1], ~ tibble(set = .y, n = length(removed(.x)),
                                      breeds = paste(sort(removed(.x)), collapse = ", "))) %>%
            as.data.frame())

# ---- How the brachycephalic breeds differ from other breeds (stats log only) ----
# Breeds in the joint model (with Breed Trait Scores); breeds without a skull-shape category are
# left out of these comparisons. Traits: associated with breed lifespan in either data S9 model
# (lm or meta-regression pFDR <= max_fdr), plus creatinine (creat_ph). Differences are from
# lm(value ~ breed weight + group).
p1_traits  <- unique(c(raw_S9_TRAIT_SCORE_LIFESPAN %>% filter(Effect == "lifespan") %>%
                         filter(as.numeric(p_adj_fdr.anova) <= max_fdr | as.numeric(p_adj_fdr.meta) <= max_fdr) %>%
                         arrange(as.numeric(p_adj_fdr.anova)) %>% pull(phenotype), creat_ph))
p1_lab     <- function(ph) coalesce(trait_info$plot_label[match(ph, trait_info$phenotype)], ph)
p1_d       <- d %>% drop_na(REML.t.val, breed.weight.kg, lifespan) %>%
  left_join(breed_skull_shape() %>% select(breed, skull_shape, boas_risk), by = "breed")
p1_breeds  <- p1_d %>% filter(phenotype == p1_traits[1]) %>% distinct(breed, .keep_all = TRUE)
p1_groups  <- list("high-risk brachycephalic" = p1_breeds$breed[p1_breeds$high_risk_brachy %in% TRUE],
                   "all brachycephalic"       = p1_breeds$breed[p1_breeds$brachycephalic %in% TRUE])
stat_message(sprintf("Breeds in the joint model (%s): %d", p1_lab(p1_traits[1]), nrow(p1_breeds)))
stat_note("Skull shape of the breeds in the joint model",
          as.data.frame(table(skull_shape = p1_breeds$skull_shape, useNA = "ifany")))
stat_note("Brachycephalic breeds in the joint model, with risk of obstructive airway syndrome",
          p1_breeds %>% filter(brachycephalic %in% TRUE) %>% arrange(breed) %>%
            select(breed, boas_risk, breed.weight.kg, lifespan) %>% as.data.frame())

p1_coef <- function(fit, term) {
  cf <- summary(fit)$coefficients; ci <- confint(fit)
  tibble(estimate = cf[term, "Estimate"], ci_low = ci[term, 1], ci_high = ci[term, 2], p = cf[term, "Pr(>|t|)"])
}
group_diff <- function(df, y, group_breeds) {
  df  <- df %>% filter(!is.na(brachycephalic)) %>% mutate(in_group = breed %in% group_breeds)
  fit <- lm(reformulate(c("breed.weight.kg", "in_group"), response = y), data = df)
  p1_coef(fit, "in_groupTRUE") %>% mutate(n_breeds = nrow(df), n_in_group = sum(df$in_group), .before = 1)
}
p1_show <- function(x) as.data.frame(x %>% mutate(across(where(is.double), ~ signif(.x, 3))))

life_diff <- stats_quiet(imap_dfr(p1_groups, ~ group_diff(p1_breeds, "lifespan", .x) %>%
                                    mutate(group = .y, .before = 1)))
stat_note(paste("Main text and Supplementary Text: breed median lifespan (years), brachycephalic breeds minus other breeds, adjusted for breed",
                "weight (breeds in the joint model)"),
          p1_show(life_diff))
score_diff <- stats_quiet(map_dfr(p1_traits, function(ph)
  imap_dfr(p1_groups, ~ group_diff(p1_d %>% filter(phenotype == ph), "REML.t.val", .x) %>%
             mutate(trait = p1_lab(ph), group = .y, .before = 1))))
stat_note("Main text and Supplementary Text: Breed Trait Score, brachycephalic breeds minus other breeds, adjusted for breed weight",
          p1_show(score_diff))
p1_other <- setdiff(p1_groups[["all brachycephalic"]], p1_groups[["high-risk brachycephalic"]])
other_diff <- stats_quiet(map_dfr(p1_traits, function(ph)
  group_diff(p1_d %>% filter(phenotype == ph, !(high_risk_brachy %in% TRUE)), "REML.t.val", p1_other) %>%
    mutate(trait = p1_lab(ph), .before = 1)))
stat_note(paste0("Supplementary Text: Breed Trait Score, brachycephalic breeds that are not high risk (", paste(sort(p1_other), collapse = ", "),
                 ") minus breeds that are not brachycephalic, adjusted for breed weight"), p1_show(other_diff))
rank_tbl <- map_dfr(p1_traits, function(ph) {
  x <- p1_d %>% filter(phenotype == ph) %>% mutate(rank_from_top = rank(-REML.t.val), n_breeds = n())
  x %>% filter(brachycephalic %in% TRUE) %>%
    transmute(trait = p1_lab(ph), breed, boas_risk, score = REML.t.val, rank_from_top, n_breeds) %>%
    arrange(rank_from_top)
})
stat_note("Supplementary Text: Breed Trait Scores of the brachycephalic breeds (rank 1 = highest score)", p1_show(rank_tbl))
stat_note("Supplementary Text: where the brachycephalic breeds rank (sign test: more often in one half than expected by chance?)",
          p1_show(rank_tbl %>% group_by(trait) %>%
                    summarise(n_brachycephalic = n(), n_breeds = first(n_breeds),
                              in_lower_half      = sum(rank_from_top > n_breeds / 2),
                              in_lowest_quarter  = sum(rank_from_top > 0.75 * n_breeds),
                              in_upper_half      = sum(rank_from_top <= n_breeds / 2),
                              in_highest_quarter = sum(rank_from_top <= 0.25 * n_breeds),
                              p_sign_test = binom.test(max(in_lower_half, in_upper_half), n_brachycephalic)$p.value,
                              .groups = "drop")))

# ---- Effect of breed lifespan without the brachycephalic breeds vs the reference exclusions ----
# Reference exclusions for the traits of panel E (reference: random or matched)
ref_tab <- ex_null %>% filter(set %in% brachy_sets, effect == "lifespan", phenotype %in% life_traits) %>%
  transmute(phenotype, set, reference = if_else(null == "random", "random", "matched"),
            n_excluded = map_int(set, ~ length(removed_model(sets[[.x]]))), ratio_brachy = obs_share,
            n_sets, all_sets, share_draws_nearest_breed,
            ref_median = null_median, ref_p2.5 = null_p2.5, ref_p97.5 = null_p97.5,
            share_ref_at_or_below = share_null_at_or_below, p_abs_change) %>%
  left_join(trait_info %>% select(phenotype, plot_label), by = "phenotype")
stat_note(paste("fig. S9E and Supplementary Text: effect of breed lifespan without brachycephalic breeds, as a share of the all-breeds",
                "effect, against excluding the same number of other breeds (random: drawn sets; matched: each",
                "excluded breed replaced by one of its 8 nearest breeds in lifespan and log weight, every matched",
                "set when all_sets = TRUE; share_draws_nearest_breed: draws in which a breed's candidates were all",
                "used and it took the nearest unused breed; share_ref_at_or_below: share of reference sets with a",
                "share as low; p_abs_change: share changing the effect at least as much)"),
          ref_tab %>% transmute(trait = plot_label, set, reference, n_excluded,
                                ratio_brachy = round(ratio_brachy, 2), ref_median = round(ref_median, 2),
                                ref_p2.5 = round(ref_p2.5, 2), ref_p97.5 = round(ref_p97.5, 2),
                                n_sets, all_sets, share_draws_nearest_breed = round(share_draws_nearest_breed, 3),
                                share_ref_at_or_below = round(share_ref_at_or_below, 4),
                                p_abs_change = signif(p_abs_change, 2)) %>%
            arrange(trait, set, reference) %>% as.data.frame())

# ---- Breed sets of panel F ----
# The high-risk brachycephalic breeds and every disease set in the cache
rb_sets <- c("excl_high_risk", setdiff(unique(ex_sets$set), brachy_sets))

stat_note("fig. S9F and Supplementary Text: breed sets", ex_sets %>% filter(set %in% rb_sets) %>% group_by(set) %>%
            summarise(n = n(), mean_lifespan = round(mean(lifespan), 1), mean_weight = round(mean(breed.weight.kg), 1),
                      breeds = paste(sort(breed), collapse = ", "), .groups = "drop") %>%
            arrange(match(set, rb_sets)) %>% as.data.frame())

# How far each set's breeds sit from the lifespan expected for their weight (years)
dev_rows <- function(s) {
  sb <- ex_sets$breed[ex_sets$set == s]
  map_dfr(life_traits, function(ph) {
    dd <- d %>% filter(phenotype == ph) %>% drop_na(REML.t.val, breed.weight.kg, lifespan)
    ly <- resid(stats::lm(lifespan ~ breed.weight.kg, data = dd))   # lifespan adjusted for weight
    ins <- dd$breed %in% sb
    tibble(set = s, n_breeds = sum(ins), life_resid_years = round(mean(ly[ins]), 2))
  })
}
stat_note(paste("Main text: fig. S9F sets, breed lifespan adjusted for breed weight (years; mean over the set's breeds;",
                "negative = shorter-lived than their weight predicts)"),
          map_dfr(rb_sets, dev_rows) %>% distinct(set, n_breeds, life_resid_years) %>% as.data.frame())

theme_S9 <- function() {
  theme_cowplot(6) + theme_axis_text() +
    theme(axis.line        = element_line(linewidth = 0.25),
          axis.ticks       = element_line(linewidth = 0.5),
          panel.border     = element_rect(color = "grey60", fill = NA, linewidth = 0.25),
          panel.grid.major = element_blank(),
          plot.title       = element_text(size = 6.5, face = "bold", hjust = 0.5, lineheight = 0.95,
                                          margin = margin(b = 3)),
          plot.margin      = margin(t = 5, r = 6, b = 5, l = 5),
          legend.position  = "none")
}

# ---- Panels A-D: partial residual plots, formatted like Fig. 5A ----
# Breed Trait Score adjusted for breed weight against breed median lifespan. Red points: Breed
# Trait Score pFDR <= max_fdr (data S8); open circles: not brachycephalic; filled circles:
# brachycephalic; diamonds: high-risk brachycephalic (labeled). All four panels share x and y axes.
s9_life <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  filter(Effect == "lifespan", phenotype %in% life_traits) %>%
  transmute(phenotype, beta = as.numeric(beta_std.lm), lo = as.numeric(conf.low.lm), hi = as.numeric(conf.high.lm))
life_label <- trait_info %>% filter(phenotype %in% life_traits) %>% select(phenotype, plot_label) %>% deframe()
# Panel order, set here (no data S9 column gives it): potassium, sodium-potassium ratio,
# chloride, then any other trait in life_traits (succinate)
life_first <- c("krt_cp_potassium_value_ln_transformed", "krt_cp_sp_ratio_value_ln_transformed",
                "krt_cp_chloride_value_ln_transformed")
life_order <- c(intersect(life_first, life_traits), setdiff(life_traits, life_first))

pr_data <- map(set_names(life_order), function(ph) {
  dd <- d %>% filter(phenotype == ph) %>% drop_na(REML.t.val, breed.weight.kg, lifespan) %>%
    mutate(y = (REML.t.val - lm_t_mean) / lm_t_sd, w = (breed.weight.kg - lm_w_mean) / lm_w_sd,
           l = (lifespan - lm_l_mean) / lm_l_sd,
           sig   = !is.na(score_fdr) & score_fdr <= max_fdr,
           skull = case_when(high_risk_brachy %in% TRUE ~ "high_risk", brachycephalic %in% TRUE ~ "brachy",
                             TRUE ~ "other"))
  fit <- stats::lm(y ~ w + l, data = dd)
  b_l <- coef(fit)[["l"]]
  dd  <- dd %>% mutate(pr = resid(fit) + b_l * l)                      # score adjusted for breed weight
  line <- tibble(x = range(dd$lifespan)) %>% mutate(yhat = b_l * (x - dd$lm_l_mean[1]) / dd$lm_l_sd[1])
  list(d = dd, line = line)
})

pr_x   <- range(unlist(map(pr_data, ~ .x$d$lifespan)))
pr_y   <- range(unlist(map(pr_data, ~ c(.x$d$pr, .x$line$yhat))))
pr_ylim <- c(floor(pr_y[1]), ceiling(pr_y[2]) + 1.6)   # room at the top for the trait name and the effect
pr_xbrk <- seq(ceiling(pr_x[1]), floor(pr_x[2]), by = 1)
pr_ybrk <- seq(-20, 20, by = 2)   # every 2; those outside pr_ylim are not drawn
skull_lab <- c(other = "Not brachycephalic", brachy = "Brachycephalic", high_risk = "Brachycephalic, high risk")
num <- function(x) sub("-", "−", sprintf("%.2f", x))   # true minus sign

theme_pr <- function() {   # as the point panels of Fig. 5
  theme_cowplot(6) + theme_axis_text() +
    theme(axis.line        = element_line(linewidth = 0.25),
          axis.ticks       = element_line(linewidth = 0.5),
          plot.margin      = margin(t = 5, r = 5, b = 5, l = 5),
          panel.border     = element_rect(color = "grey60", fill = NA, linewidth = 0.25),
          panel.grid.major = element_blank(),
          legend.position  = "none")
}

panel_pr <- function(ph, key = FALSE) {
  o   <- pr_data[[ph]]
  e   <- s9_life %>% filter(phenotype == ph)
  stopifnot(nrow(e) == 1)
  lab <- sprintf("Standardized effect = %s\n(95%% CI %s to %s)", num(e$beta), num(e$lo), num(e$hi))
  p <- ggplot(o$d, aes(lifespan, pr)) +
    geom_hline(yintercept = 0, color = "gray40", linewidth = 0.25, linetype = 2) +
    geom_line(data = o$line, aes(x, yhat), color = red_sig, linewidth = 0.5, alpha = 0.6) +
    geom_point(aes(color = sig, shape = skull, size = skull), alpha = 0.7) +
    geom_text_repel(aes(label = breed_case(breed)), data = o$d %>% filter(skull == "high_risk"),
                    size = repel_mm, color = "grey20", segment.color = "grey40",
                    segment.size = 0.25, min.segment.length = 0, box.padding = 0.5, point.padding = 0.2,
                    max.overlaps = Inf, seed = repel_seed) +
    annotate("text", x = -Inf, y = Inf, label = life_label[[ph]], hjust = -0.05, vjust = 1.4,
             size = txt_mm * 7 / 6, fontface = "bold", color = "black") +    # trait name
    annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.04, vjust = 2.0,
             size = txt_mm, lineheight = 0.9, color = "grey30") +          # effect, below the name
    scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = red_sig), guide = "none") +
    scale_shape_manual(values = c(other = 21, brachy = 16, high_risk = 18), breaks = names(skull_lab),
                       labels = skull_lab, name = NULL) +
    scale_size_manual(values = c(other = 1.5, brachy = 1.5, high_risk = 2.3), guide = "none") +   # diamonds a little larger
    scale_x_continuous("Breed median lifespan (years)", breaks = pr_xbrk) +
    scale_y_continuous("Breed Trait Score,\nadjusted for breed weight", breaks = pr_ybrk) +
    coord_cartesian(xlim = pr_x + c(-0.3, 0.3), ylim = pr_ylim, expand = FALSE) +
    theme_pr()
  if (key) {   # key inset in the upper right corner (panel A only)
    p <- p +
      guides(shape = guide_legend(override.aes = list(size = c(1.5, 1.5, 2.3), color = "gray40", alpha = 0.8))) +
      theme(legend.position        = "inside",
            legend.position.inside = c(0.98, 0.98),
            legend.justification   = c("right", "top"),
            legend.text            = element_text(size = 5.5),
            legend.key.size        = unit(0.25, "cm"),
            legend.margin          = margin(1, 2, 1, 2),
            legend.background      = element_rect(fill = NA, color = NA),
            legend.box.background  = element_rect(fill = scales::alpha("white", 0.85), color = "grey50",
                                                  linewidth = 0.2))
  } else {
    p <- p + guides(shape = "none")
  }
  p
}
pr_panels <- imap(life_order, ~ panel_pr(.x, key = .y == 1))

# ---- Panel E: effect of breed lifespan without the brachycephalic breeds ----
# For each trait (one facet each), the effect of breed lifespan in the Breed Trait Score model
# without the brachycephalic breeds, as a share of the effect in all breeds (thin line: 95% CI of
# the effect divided by the all-breeds effect, treated as fixed; thick line: 50% CI). Grey bars:
# central 95% of the same share when the same number of other breeds is excluded, at random or
# matched (black line: median).

# Lifespan effect, its p value and number of breeds from the refits of
# run.BREED_EXCLUSION_SENSITIVITY.R (ex_refits; set "all" = all breeds); 95% and 50% CIs from the
# estimate and its SE with residual df = breeds - 3 coefficients. Shares are of the all-breeds
# effect, treated as fixed.
ex_all <- ex_refits %>% filter(effect == "lifespan", set == "all") %>%
  transmute(phenotype, beta_all = estimate, p_all = p)
ex_ci <- ex_refits %>%
  filter(effect == "lifespan", set %in% c("excl_high_risk", "excl_all_brachy"), phenotype %in% life_order) %>%
  inner_join(ex_all, by = "phenotype") %>%
  mutate(df_t = n_breeds - 3,
         lo_b = estimate - qt(0.975, df_t) * se, hi_b = estimate + qt(0.975, df_t) * se,
         h50  = qt(0.75, df_t) * se,                                  # half-width of the 50% CI
         share = estimate / beta_all,
         lo = pmin(lo_b / beta_all, hi_b / beta_all), hi = pmax(lo_b / beta_all, hi_b / beta_all),
         lo50 = share - abs(h50 / beta_all), hi50 = share + abs(h50 / beta_all)) %>%
  transmute(phenotype, set, n_breeds, beta_all, p_all, beta = estimate, p, share, lo, hi, lo50, hi50) %>%
  arrange(match(phenotype, life_order), match(set, c("excl_high_risk", "excl_all_brachy")))
stopifnot(nrow(ex_ci) == 2 * length(life_order))
chk_ref <- ex_ci %>% inner_join(ref_tab %>% distinct(phenotype, set, ratio_brachy), by = c("phenotype", "set"))
stopifnot(nrow(chk_ref) == nrow(ex_ci), max(abs(chk_ref$share - chk_ref$ratio_brachy)) < 1e-6)

stat_note(paste("Main text, Supplementary Text and fig. S9E: effect of breed lifespan without brachycephalic breeds, share of the all-breeds effect",
                "(model: lm; 95% CI of the effect / all-breeds effect)"),
          ex_ci %>% transmute(trait = life_label[phenotype], set, n_breeds, beta_all = round(beta_all, 2),
                              p_all = signif(p_all, 2), beta = round(beta, 2),
                              share = round(share, 2), lo = round(lo, 2),
                              hi = round(hi, 2), p = signif(p, 2)) %>% as.data.frame())

set_x   <- c(excl_high_risk = 1, excl_all_brachy = 2)
set_tick <- c(sprintf("%d high-risk", length(removed(sets$excl_high_risk))),
              sprintf("All %d", length(removed(sets$excl_all_brachy))))
# Key: the two brachycephalic sets get their own entries, with the shapes of panel D (diamond:
# high-risk brachycephalic breeds; circle: all brachycephalic breeds)
ref_key <- c(brachy     = "High-risk brachycephalic breeds excluded",
             brachy_all = "All brachycephalic breeds excluded",
             random     = "Other breeds excluded at random",
             matched    = "Other breeds excluded matched on lifespan and weight")
ref_col <- setNames(c(red_sig, red_sig, "grey72", "grey45"), ref_key)
ex_shape <- c(excl_high_risk = 23, excl_all_brachy = 21)   # filled diamond / circle with a white rim

ref_pd <- ref_tab %>%
  mutate(key = factor(if_else(reference == "random", ref_key[["random"]], ref_key[["matched"]]), levels = ref_key),
         x   = set_x[set] + if_else(reference == "random", 0.02, 0.24))
ex_pd  <- ex_ci %>% mutate(key = factor(if_else(set == "excl_high_risk", ref_key[["brachy"]], ref_key[["brachy_all"]]),
                                         levels = ref_key),
                           pt_shape = unname(ex_shape[set]), x = set_x[set] - 0.24)
ref_ylim <- range(c(0, 100 * ex_pd$lo, 100 * ex_pd$hi, 100 * ref_pd$ref_p2.5, 100 * ref_pd$ref_p97.5))
ref_ylim <- c(min(0, 100 * ex_pd$lo) - 3, ceiling(ref_ylim[2] / 25) * 25)   # bottom: 3 below the lowest CI limit
p_space  <- 0.24 * diff(ref_ylim)   # room below the data for the p-values
ref_ylim[1] <- ref_ylim[1] - p_space
# p-values of the lifespan effect in all breeds and without each brachycephalic set (bottom of each facet)
fmt_p_lab <- function(p) {
  if (p < 0.001) "p < 0.001" else sprintf("p = %s", formatC(signif(p, 2), format = "fg", digits = 2))
}
p_lab   <- ex_ci %>% select(phenotype, set, p_all, p) %>% pivot_wider(names_from = set, values_from = p) %>%
  rowwise() %>%
  mutate(label = sprintf("All breeds: %s\nWithout %d: %s\nWithout %d: %s", fmt_p_lab(p_all),
                         length(removed(sets$excl_high_risk)), fmt_p_lab(excl_high_risk),
                         length(removed(sets$excl_all_brachy)), fmt_p_lab(excl_all_brachy))) %>%
  ungroup() %>% select(phenotype, label)

bar_hw  <- 0.08   # half-width of the grey bars (x units); the median tick spans the bar
key_pts <- tibble(key = factor(ref_key, levels = ref_key), x = NA_real_, y = NA_real_)   # draws the key only

# One facet per trait: shared y axis, trait names as facet titles (the long one on two lines)
facet_lab <- setNames(str_replace(life_label[life_order], "^Sodium potassium ratio$", "Sodium\npotassium ratio"),
                      life_order)
with_facet <- function(x) {
  x %>% filter(phenotype %in% life_order) %>% mutate(facet = factor(facet_lab[phenotype], levels = facet_lab))
}
ref_facet <- function(legend = FALSE) {
  rp <- with_facet(ref_pd) %>% mutate(bar_col = unname(ref_col[as.character(key)]))
  ep <- with_facet(ex_pd)
  ggplot(mapping = aes(x = x, color = key)) +
    geom_rect(aes(xmin = x - bar_hw, xmax = x + bar_hw, ymin = 100 * ref_p2.5, ymax = 100 * ref_p97.5,
                  fill = bar_col),
              data = rp, inherit.aes = FALSE) +                                        # central 95% of the draws
    geom_segment(aes(x = x - bar_hw, xend = x + bar_hw, y = 100 * ref_median, yend = 100 * ref_median),
                 data = rp, inherit.aes = FALSE, linewidth = 0.3, color = "black") +   # median of the draws
    geom_linerange(aes(ymin = 100 * lo, ymax = 100 * hi), data = ep,
                   linewidth = 0.3, show.legend = FALSE) +                             # 95% CI, thin
    geom_linerange(aes(ymin = 100 * lo50, ymax = 100 * hi50), data = ep,
                   linewidth = 1, show.legend = FALSE) +                               # 50% CI, thick
    geom_point(aes(y = 100 * share, fill = red_sig, shape = pt_shape), data = ep,
               size = 1.5, stroke = 0.3, color = "white", show.legend = FALSE) +   # estimate, white rim
    geom_point(aes(y = y), data = key_pts, size = 1.8, na.rm = TRUE) +                 # key symbols
    geom_text(aes(x = 0.55, y = ref_ylim[1] + 0.02 * diff(ref_ylim), label = label),
              data = with_facet(p_lab),
              inherit.aes = FALSE, hjust = 0, vjust = 0, size = 5 / .pt, lineheight = 0.9) +   # p-values, bottom left
    scale_fill_identity() + scale_shape_identity() +
    scale_color_manual(values = ref_col, limits = unname(ref_key), name = NULL, drop = FALSE) +
    scale_x_continuous("Brachycephalic breeds excluded", breaks = unname(set_x), labels = set_tick) +
    # no negative breaks: the space below 0 holds the p-values
    scale_y_continuous("Effect of breed lifespan\n(% of the effect in all breeds)", breaks = seq(0, 400, by = 50)) +
    coord_cartesian(xlim = c(0.5, 2.5), ylim = ref_ylim, expand = FALSE) +
    facet_wrap(~ facet, nrow = 1) +
    theme_S9() +
    guides(color = guide_legend(nrow = key_rows, override.aes = list(shape = c(18, 16, 15, 15)))) +   # key: brachycephalic sets in the first column
    theme(legend.position = if (legend) "bottom" else "none", axis.ticks.x = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(size = 6.5, face = "bold", lineheight = 0.95, margin = margin(b = 3)),
          panel.spacing.x = unit(0.12, "cm"),
          plot.margin = margin(t = 5, r = 6, b = 0, l = 5),
          panel.grid.major.y = element_line(color = "grey72", linewidth = 0.25),   # grid lines at the labeled values
          legend.justification = "center",
          legend.text = element_text(size = 5.5, margin = margin(l = 1, r = 8)),
          legend.key.size = unit(0.25, "cm"), legend.margin = margin(1, 0, 1, 3),
          legend.background = element_rect(fill = NA, color = NA), legend.box.margin = margin(0, 0, 0, 0),
          legend.box.background = element_rect(fill = "white", color = "grey50", linewidth = 0.2))
}
p_ref      <- ref_facet()
ref_legend <- ggpubr::get_legend(ref_facet(legend = TRUE))

# ---- Panel F: breed sets excluded ----
# Breeds at high risk of airway obstruction or of death from cancer, metabolic, vascular or
# inflammatory disease: slope across all blood traits of the effect of breed lifespan or weight
# with the set excluded on the effect in all breeds (1 = unchanged; dot), against the central 95%
# of the same slope when the same number of other breeds is excluded at random (light bar) or
# matched on lifespan and weight (dark bar). Sets ordered by the slope for breed lifespan, lowest
# at the left; breed lifespan above breed weight.
d_sets  <- ex_across %>% filter(set %in% rb_sets, null == "observed", effect == "lifespan") %>%
  arrange(slope) %>% pull(set)
d_names <- c(excl_high_risk = "Airway\n(%d breeds)", Neoplasia = "Cancer\n(%d breeds)",
             Metabolic = "Metabolic\n(%d breeds)", Vascular = "Vascular\n(%d breeds)",
             Inflammatory = "Inflammatory\n(%d breeds)")   # x labels, filled with the number of breeds
stopifnot(all(d_sets %in% names(d_names)))
d_n     <- ex_sets %>% count(set) %>% deframe()
d_lab   <- setNames(sprintf(d_names[d_sets], d_n[d_sets]), d_sets)
d_q <- ex_across %>% filter(set %in% d_sets, null != "observed") %>%
  group_by(set, effect, null) %>%
  summarise(lo = quantile(slope, 0.025), hi = quantile(slope, 0.975), med = median(slope), .groups = "drop") %>%
  mutate(y = match(set, d_sets) + if_else(null == "random", 0.02, 0.24))   # positions as in E: observed, random, matched
d_o <- ex_across %>% filter(set %in% d_sets, null == "observed") %>% mutate(y = match(set, d_sets) - 0.24)
stat_note(paste("Main text and fig. S9F: slope across blood traits of the effect of breed lifespan or weight with each set of",
                "breeds excluded on the effect in all breeds, and the central 95% of random and matched reference sets"),
          d_o %>% transmute(set, effect, observed = round(slope, 3)) %>%
            left_join(d_q %>% transmute(set, effect, null, range = sprintf("%.3f to %.3f", lo, hi)) %>%
                        pivot_wider(names_from = null, values_from = range), by = c("set", "effect")) %>%
            arrange(effect, match(set, d_sets)) %>% as.data.frame())
# Main text: share of each lifespan association kept without each disease set
life_kept <- ex_refits %>%
  filter(effect == "lifespan", set %in% setdiff(d_sets, "excl_high_risk"), phenotype %in% life_traits) %>%
  transmute(trait = trait_info$plot_label[match(phenotype, trait_info$phenotype)], set, share = round(share, 3))
stat_note(sprintf(paste("Main text, Supplementary Text and fig. S9F: share of the all-breeds effect of breed lifespan kept, traits associated with breed",
                        "lifespan, each disease set excluded (smallest: %.3f)"), min(life_kept$share)),
          life_kept %>% pivot_wider(names_from = set, values_from = share) %>% as.data.frame())
d_key <- c(random = "Random breeds", matched = "Matched breeds")
p_mix <- ggplot() +   # sets along x (lowest lifespan slope at the left), relative effect up; lifespan above weight
  geom_hline(yintercept = 1, colour = "grey55", linetype = 2, linewidth = 0.25) +
  geom_rect(data = d_q, aes(ymin = lo, ymax = hi, xmin = y - bar_hw, xmax = y + bar_hw,
                            fill = unname(d_key[null]))) +                                   # central 95%, as in E
  geom_segment(data = d_q, aes(x = y - bar_hw, xend = y + bar_hw, y = med, yend = med),
               linewidth = 0.3, colour = "black") +                                          # median
  geom_point(data = d_o, aes(x = y, y = slope), shape = 21, size = 1.5, stroke = 0.3,
             colour = "white", fill = red_sig) +                                             # observed, as in E
  scale_fill_manual("Excluded:", values = setNames(c("grey72", "grey45"), unname(d_key)),
                    breaks = unname(d_key)) +                                                # shades as in E
  scale_y_continuous("Effect without the breeds\n(slope on effect in all breeds)", limits = c(0.5, NA),
                     breaks = c(0.5, 0.75, 1), expand = expansion(mult = c(0, 0.06))) +     # from 0.5
  scale_x_continuous(NULL, breaks = seq_along(d_sets), labels = d_lab[d_sets], limits = c(0.5, length(d_sets) + 0.5),
                     expand = c(0, 0)) +
  facet_wrap(~ effect, ncol = 1, labeller = as_labeller(c(lifespan = "Breed lifespan", weight = "Breed weight"))) +
  theme_S9() +
  theme(legend.position = "none",   # the key under E covers F too
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(color = "grey72", linewidth = 0.25),   # as E
        axis.ticks.x = element_blank(),
        axis.text.x = element_text(size = 5.5, lineheight = 0.85),               # smaller than E: five two-line labels
        strip.background = element_blank(),
        strip.text = element_text(size = 6.5, face = "bold", lineheight = 0.95, margin = margin(b = 3)),   # as E
        panel.spacing.y = unit(0.12, "cm"),
        plot.margin = margin(t = 5, r = 6, b = 0, l = 5))                        # bottom as E

# ---- Assemble and save ----
# Upper 2 x 2: A-D (partial residuals); lower row: E (four traits as facets; key underneath) and F.
# Sizes in Settings.
n_pr  <- length(pr_panels)
grid_pr <- plot_grid(plotlist = pr_panels, nrow = 2, labels = LETTERS[seq_len(n_pr)],
                     label_size = 8, align = "hv", axis = "tblr")
row_EF  <- plot_grid(p_ref, p_mix, nrow = 1, align = "h", axis = "b",   # bottoms aligned
                     labels = LETTERS[n_pr + 1:2], label_size = 8, rel_widths = c(w_S9 - w_mix, w_mix))
# Key under E: centered under it if it fits, otherwise starting at the left edge (it may then
# extend under F); placed by its own width so it is never cropped
leg_w   <- grid::convertWidth(sum(ref_legend$widths), "in", valueOnly = TRUE)
leg_x   <- max(0.03, (w_S9 - w_mix - leg_w) / 2)
row_key <- ggdraw() + draw_grob(ref_legend, x = leg_x / w_S9, y = 0, width = leg_w / w_S9, height = 1)
row_top <- plot_grid(NULL, row_EF, row_key, ncol = 1, rel_heights = c(h_gap, h_ref, h_key))
h_top   <- h_gap + h_ref + h_key
p_S9 <- plot_grid(grid_pr, row_top, ncol = 1, rel_heights = c(h_pr, h_top))
ggsave(plot = p_S9, filename = outpdf, width = w_S9, height = h_top + h_pr, device = cairo_pdf)   # cairo: minus signs
ggsave(plot = p_S9, filename = outpng, width = w_S9, height = h_top + h_pr, dpi = 300, bg = "white")
save_sci_svg(p_S9, outpdf, width = w_S9, height = h_top + h_pr)

# ---- Individual dogs: brachycephalic ancestry and the traits associated with breed lifespan ----
# Stats log only. In all dogs and in mixed-breed dogs with the trait, age, sex, weight
# and breed ancestry (data S15): trait (SD units) ~ age + sex + weight + ancestry, where ancestry
# is the fraction of the dog's ancestry from the high-risk brachycephalic breeds; its coefficient
# is the difference (SD) between a dog with all and a dog with none of that ancestry. Ordinary
# linear models: relatedness is not modeled. Skipped if the individual-level data are absent.
if (!file.exists(gwas_input_rds)) {
  stat_message("Individual-dog analysis skipped: ", gwas_input_rds, " not found")
} else {
  drop_excluded_dogs()
  gwas    <- readRDS(gwas_input_rds)
  dog_chr <- function(x) as.character(as.integer(as.numeric(x)))
  panels_ind <- list(
    list(traits = gwas$gwas_metabolites, covar = gwas$gwas_metabolite_covar, sex = gwas$gwas_metabolite_sex),
    list(traits = gwas$gwas_blood_chem,  covar = gwas$gwas_blood_covar_chem,  sex = gwas$gwas_blood_sex),
    list(traits = gwas$gwas_blood_cbc,   covar = gwas$gwas_blood_covar_cbc,   sex = gwas$gwas_blood_sex))

  skull   <- breed_skull_shape()
  # Every dog by its ancestry estimates, as in the Breed Trait Score models (data S8)
  anc_ind <- dog_ancestry() %>% select(dog_id, breed, pct)
  # Ancestry sets: the breeds of the breed-level analyses above (those with Breed Trait Scores;
  # p1_groups), so that the individual-dog results refer to the same breeds as panels A-E.
  # Breeds flagged in data S12 but without a Breed Trait Score are not counted.
  hr_breeds     <- p1_groups[["high-risk brachycephalic"]]
  brachy_breeds <- p1_groups[["all brachycephalic"]]
  hr_unscored   <- setdiff(skull$breed[skull$high_risk_brachy %in% TRUE], hr_breeds)
  stat_message(sprintf(paste("Individual dogs, ancestry sets (breeds with Breed Trait Scores): high_risk = %d breeds",
                             "(%s); all_brachy = %d breeds (%s). High-risk breeds in data S12 without a Breed Trait",
                             "Score, not counted: %s"),
                       length(hr_breeds), paste(sort(hr_breeds), collapse = ", "),
                       length(brachy_breeds), paste(sort(brachy_breeds), collapse = ", "),
                       if (length(hr_unscored)) paste(sort(hr_unscored), collapse = ", ") else "none"))
  dog_anc <- anc_ind %>% group_by(dog_id) %>%
    summarise(high_risk = sum(pct[breed %in% hr_breeds]),
              all_brachy = sum(pct[breed %in% brachy_breeds]), .groups = "drop")

  term_row <- function(fit, term) {   # coefficient, 95% CI and p of one term
    if (is.null(fit) || !term %in% rownames(coef(summary(fit))))
      return(c(NA_real_, NA_real_, NA_real_, NA_real_))
    c(coef(summary(fit))[term, 1], confint(fit)[term, ], coef(summary(fit))[term, 4])
  }
  fmt_est <- function(v) {
    if (is.na(v[1])) NA_character_ else sprintf("%.2f (%.2f to %.2f), p = %.2g", v[1], v[2], v[3], v[4])
  }

  # The same associations without single-breed dogs: is it the breed, or the ancestry?
  # Dog groups: all dogs; mixed-breed dogs (data S14 single_breed). In mixed-breed dogs most ancestry fractions are
  # small, so the estimate (difference between all and none of the ancestry) extrapolates beyond
  # the data; n_5pct, n_25pct and max_anc show the range.
  dog_group <- convert_yesno_to_logical(raw_S14_SEQ_DOGS) %>%   # groups as in Fig. 1
    transmute(dog_id = dog_chr(dog_id), mixed = !(single_breed %in% TRUE),
              max_pct = as.numeric(max_percent_ancestry)) %>%
    distinct(dog_id, .keep_all = TRUE) %>%
    filter(!(mixed & is.na(max_pct)))                           # mixed-breed dogs without ancestry estimates: left out
  groups <- list("all dogs"       = function(x) x,
                 "mixed-breed"    = function(x) filter(x, mixed %in% TRUE))

  mix_tab <- stats_quiet(map_dfr(life_order, function(ph) {
    pan <- purrr::detect(panels_ind, ~ ph %in% names(.x$traits))
    if (is.null(pan)) return(NULL)
    dd0 <- pan$traits %>% transmute(dog_id = dog_chr(dog_id), v = as.numeric(.data[[ph]])) %>% filter(!is.na(v)) %>%
      inner_join(pan$covar %>% transmute(dog_id = dog_chr(dog_id), age = as.numeric(age_years),
                                         weight = as.numeric(weight_kg)),
                 by = "dog_id") %>%
      inner_join(pan$sex %>% transmute(dog_id = dog_chr(dog_id), sex = sex_class), by = "dog_id") %>%
      inner_join(dog_anc, by = "dog_id") %>% inner_join(dog_group, by = "dog_id") %>%
      filter(!is.na(age), !is.na(weight), !is.na(sex)) %>%
      mutate(z = (v - mean(v)) / sd(v))                                  # SD units of all dogs, in every group
    imap_dfr(groups, function(gfn, g) {
      dg <- gfn(dd0)
      map_dfr(c(high_risk = "high_risk", all_brachy = "all_brachy"), function(a) {
        dg$anc <- dg[[a]]
        ok <- sum(dg$anc >= carrier_frac) >= min_carriers   # too few carriers: not fitted
        tibble(trait = life_label[[ph]], dogs = g, ancestry = a, n_dogs = nrow(dg),
               n_5pct = sum(dg$anc >= carrier_frac), n_25pct = sum(dg$anc >= high_anc_frac), max_anc = round(max(dg$anc), 2),
               all_ages = if (ok) fmt_est(term_row(lm(z ~ age + sex + weight + anc, data = dg), "anc"))
                          else NA_character_)
      })
    })
  }))
  stat_note(paste("Main text (mixed-breed dogs) and Supplementary Text (all dogs): individual dogs, brachycephalic",
                  "ancestry and each trait in all dogs and in mixed-breed dogs.",
                  "Estimates as above (difference in SD of all dogs between all and none of the ancestry;",
                  "95% CI). n_5pct, n_25pct: dogs with >= 5% and >= 25% of the ancestry; max_anc: largest",
                  "fraction. Not fitted with fewer than 5 dogs of >= 5%."),
            as.data.frame(mix_tab %>% filter(ancestry == "high_risk") %>%
                            arrange(trait, factor(dogs, levels = names(groups)))))

  # Distribution of the ancestry itself in each group of dogs: the combined fraction of each
  # dog's ancestry from the high-risk brachycephalic breeds (summed over those breeds), and
  # from all brachycephalic breeds. Shows the range the estimates above are fitted over.
  # Dogs: those in the trait data of the panels above. carriers: >= 5% of the ancestry.
  trait_dogs <- unique(unlist(map(panels_ind, ~ dog_chr(.x$traits$dog_id))))
  anc_dist   <- dog_anc %>% inner_join(dog_group, by = "dog_id") %>% filter(dog_id %in% trait_dogs)
  anc_dist_tab <- imap_dfr(groups, function(gfn, g) {
    dg <- gfn(anc_dist)
    map_dfr(c(high_risk = "high_risk", all_brachy = "all_brachy"), function(a) {
      x <- dg[[a]]; x <- x[!is.na(x)]; cx <- x[x >= carrier_frac]
      tibble(dogs = g, ancestry = a, n_dogs = length(x), n_any = sum(x > 0), n_5pct = sum(x >= carrier_frac),
             n_25pct = sum(x >= high_anc_frac),
             max = max(x), mean = mean(x), sd = sd(x), median = median(x),
             mean_carriers   = if (length(cx)) mean(cx) else NA_real_,
             sd_carriers     = if (length(cx) > 1) sd(cx) else NA_real_,
             median_carriers = if (length(cx)) median(cx) else NA_real_)
    })
  })
  stat_note(sprintf(paste("Individual dogs: combined fraction of each dog's ancestry from the high-risk",
                          "brachycephalic breeds (high_risk: %s) and from all brachycephalic breeds (all_brachy), by",
                          "group of dogs. carriers: dogs with >= 5%% of the ancestry"),
                    paste(sort(hr_breeds), collapse = ", ")),
            as.data.frame(anc_dist_tab %>% arrange(ancestry, factor(dogs, levels = names(groups))) %>%
                            mutate(across(where(is.double), ~ signif(.x, 3)))))

  # Comparison that does not depend on the size of the subgroup: one model in all dogs, with
  # a separate ancestry slope for single-breed and mixed-breed dogs. The difference in slope and its 95% CI show whether
  # the effect of the ancestry is the same in mixed-breed dogs as in single-breed dogs, and
  # how large a difference the data can rule out; the ratio is the mixed-breed slope as a
  # share of the single-breed slope.
  cmp_tab <- stats_quiet(map_dfr(life_order, function(ph) {
    pan <- purrr::detect(panels_ind, ~ ph %in% names(.x$traits))
    if (is.null(pan)) return(NULL)
    dd0 <- pan$traits %>% transmute(dog_id = dog_chr(dog_id), v = as.numeric(.data[[ph]])) %>% filter(!is.na(v)) %>%
      inner_join(pan$covar %>% transmute(dog_id = dog_chr(dog_id), age = as.numeric(age_years),
                                         weight = as.numeric(weight_kg)),
                 by = "dog_id") %>%
      inner_join(pan$sex %>% transmute(dog_id = dog_chr(dog_id), sex = sex_class), by = "dog_id") %>%
      inner_join(dog_anc, by = "dog_id") %>% inner_join(dog_group, by = "dog_id") %>%
      filter(!is.na(age), !is.na(weight), !is.na(sex), !is.na(mixed)) %>%
      mutate(z = (v - mean(v)) / sd(v))
    map_dfr(c(high_risk = "high_risk", all_brachy = "all_brachy"), function(a) {
      dd0$anc <- dd0[[a]]
      map_dfr(c(mixed = "mixed"), function(gv) {
        dg  <- dd0 %>% mutate(grp = .data[[gv]] %in% TRUE, anc_ref = anc * !grp, anc_grp = anc * grp)
        fit <- lm(z ~ age + sex + weight + grp + anc_ref + anc_grp, data = dg)
        b   <- coef(fit); V <- vcov(fit); dfr <- fit$df.residual
        d   <- b[["anc_grp"]] - b[["anc_ref"]]
        se  <- sqrt(V["anc_grp", "anc_grp"] + V["anc_ref", "anc_ref"] - 2 * V["anc_grp", "anc_ref"])
        tq  <- qt(0.975, dfr)
        tibble(trait = life_label[[ph]], ancestry = a,
               comparison = "mixed-breed vs single-breed",
               n_group = sum(dg$grp), n_group_5pct = sum(dg$grp & dg$anc >= carrier_frac),
               slope_other = fmt_est(term_row(fit, "anc_ref")),
               slope_group = fmt_est(term_row(fit, "anc_grp")),
               difference  = sprintf("%.2f (%.2f to %.2f), p = %.2g", d, d - tq * se, d + tq * se,
                                     2 * pt(-abs(d / se), dfr)),
               ratio_group_to_other = round(b[["anc_grp"]] / b[["anc_ref"]], 2))
      })
    })
  }))
  stat_note(paste("Individual dogs: is the effect of the ancestry the same in mixed-breed dogs? One model in all",
                  "dogs (+ age + sex + weight + group), with separate ancestry slopes (difference in SD between all",
                  "and none of the ancestry; 95% CI) for the group and the other dogs; difference = group - other;",
                  "ratio = group / other."),
            as.data.frame(cmp_tab %>% arrange(comparison, ancestry, trait)))
}

stats_end()
