# plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R
# Fig. 5 (breed lifespan, breed weight and mortality) and fig. S10 (mortality hazard ratios:
# all traits labeled, adjustment for breed ancestry, breed lifespan and breed weight).
#
# Produces: Fig. 5, panels A-F; fig. S10, panels A-C
#   Fig. 5  A  creatinine: partial residual plots (weight, lifespan) of the joint model
#              Breed Trait Score ~ breed weight + breed lifespan (data S8, S9, S12)
#           B  effect of breed lifespan on Breed Trait Score (data S9)
#           C  breed effects learned from single-breed dogs predict blood traits in mixed-breed dogs
#           D  mortality hazard ratio in individual dogs vs FDR (data S10)
#           E  dog vs human mortality hazard ratios, clinical analytes (data S10, table S3)
#              (the stats log also counts the dog mortality traits that predict death in humans:
#              table S3 for clinical analytes, data S10 human_* columns for plasma metabolites)
#           F  z scores: mortality in individual dogs vs effect of breed lifespan (data S11)
#   Fig. S10 A  panel D with every trait associated with mortality labeled
#            B  mortality hazard ratio without vs with adjustment for breed ancestry, all traits
#            C  panel F for both breed lifespan and breed weight
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S8-S12, table S3);
#           caches/BREED_EFFECTS_TRAIN_SINGLE/breed_effects_train_single_binned.tsv, _slopes.tsv;
#           caches/COX_ANCESTRY_ADJUSTED/cox_ancestry_all_traits.tsv, cox_noweight.tsv;
#           breeds_resized/*.png in the image folder (breed photos scaled by util.make_breed_image.R, which
#           plot_fig_4_FUR.R and plot_fig_6_GLOB_POT.R run; the photos are not shared: without them,
#           Fig. 5A has no photo insets)
# Writes:   ../figures_pdf|png|svg/fig_5_BREED_SCORE_MORTALITY.*, fig_S10_COX_HUMAN_AND_ANCESTRY.*;
#           ../figures_stats/plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.stats.txt, .tests.tsv
# Run after: run.BREED_EFFECTS_TRAIN_SINGLE.R and run.COX_ANCESTRY_ADJUSTED.R (their caches);
#           plot_fig_4_FUR.R or plot_fig_6_GLOB_POT.R (breeds_resized/ in the image folder, if the photos are present)
library(tidyverse)
library(ggrepel)   # non-overlapping labels

source("util.cleaning.R")
stats_begin("plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX")

# ---- Settings ----
outpdf      <- file.path(local_dir, "figures_pdf", "fig_5_BREED_SCORE_MORTALITY.pdf")
outpdf_S10  <- file.path(local_dir, "figures_pdf", "fig_S10_COX_HUMAN_AND_ANCESTRY.pdf")
outpng_S10  <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf_S10))
fdr_cut     <- 0.05    # pFDR at or below this: significant (data S8-S11)
p_nom       <- 0.05    # nominal significance: rows of panel B have P <= this (Breed Trait Score model, data S9);
                       # the both_nominal column of the panel F stats note uses P < this in both analyses
# names of the supplementary tables in the stats log
refs <- c(s9 = "data S9", s10 = "data S10", s11 = "data S11")
creat_ph    <- "krt_cp_creatinine_value_ln_transformed"   # creatinine (clinical), panel A
trait_cols  <- c("Plasma metabolites" = "#66c2a5", "Clinical analytes" = "#f26c2a")   # panels D-E
trait_shape <- c("Plasma metabolites" = 17, "Clinical analytes" = 16)
effect_cols <- c("breed lifespan" = "#882255", "breed weight" = "#B07800")   # panel B, fig. S10C (as fig. S8B)
red_sig     <- "#D7301F"                 # significant breeds and the fitted line, panel A
hr_ticks    <- c(0.5, 0.7, 1, 1.4, 2)    # hazard ratio ticks, panels D-E (0.5 and 2 only if in range)
star_gap    <- 0.055                     # panel B: x distance between the two stars
e_grid      <- seq(-0.5, 0.995, by = 0.005)   # panel E: values of the noise-corrected correlation searched for the profile CI
repel_seed   <- 1                        # ggrepel label placement (panels D, F; fig. S10A)
repel_seed_E <- 42                       # ggrepel label placement (panel E)
inset_h_max <- 0.5                       # inches: height of the taller of the two breed photos, panel A
# Figure sizes (inches). Fig. S10: A on top, B and C in a row below; width sci_w_supp.
h_S10_top <- 4.05; h_S10_row <- 2.45
# Fig. 5 (width sci_w2): layout under "Fig. 5: combine and save"
w_fig5_left   <- 2.6    # inches, left column (A, D, E); B-C and F get the rest
h_fig5_shrink <- 0.9    # left column scaled to this share of the reference height
h_fig5_AB     <- 0.8    # height of each of the two plots of A relative to D (1)
h_fig5_E      <- 0.85   # height of E relative to D (1)
h_fig5_move   <- 0.5    # inches moved from the B-C row to F

# Scatter panels (A, C, D, E; fig. S10)
theme_point <- function() {
  theme_cowplot(7) + theme_axis_text() +
    theme(
      axis.line        = element_line(linewidth = 0.25),
      axis.ticks       = element_line(linewidth = 0.5),
      plot.margin      = margin(t = 5, r = 5, b = 5, l = 5),
      panel.border     = element_rect(color = "grey60", fill = NA, linewidth = 0.25),
      panel.grid.major = element_blank(),
      legend.position  = "top",
      legend.box       = "vertical",
      legend.text      = element_text(size = 6),
      legend.title     = element_text(size = 6, face = "bold"),
      legend.key.size  = unit(0.15, "cm"),
      legend.key.spacing.y  = unit(0.05, "cm"),
      legend.box.background = element_rect(fill = "white", color = "grey50", linewidth = 0.2),
      legend.margin    = margin(1, 1, 1, 1)
    )
}

# Effect-estimate panel (B)
theme_bar_estimate <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(
      axis.ticks.y       = element_blank(),
      axis.ticks.x       = element_line(linewidth = 0.25),
      axis.line.y        = element_blank(),
      axis.line.x        = element_line(linewidth = 0.25),
      axis.text          = element_text(size = 6),
      axis.title.y       = element_blank(),
      axis.title.x       = element_text(size = 7),
      legend.position    = "none",
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.2),
      strip.text         = element_text(size = 6, hjust = 0.5, vjust = 0, face = "bold", margin = margin(t = 0, b = 3)),
      strip.background   = element_rect(fill = "white", color = NA),
      panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4)
    )
}

# ---- Data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (runs even if dat is already loaded)
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)
if (!exists("raw_S3_NHANES"))
  stop("table S3 (raw_S3_NHANES) is not in DAP_supp_data.rds")

# Breed standard weight and median lifespan (data S12)
breeds <- raw_S12_BREED_PHENOS %>% select(breed, breed.weight.kg, lifespan = median_age_death) %>% distinct()
breeds <- standardize_breed_names(breeds, breed)

# Effects of breed weight and breed lifespan on Breed Trait Score (data S9, joint model),
# one row per trait and effect, with trait labels, the combined statistics (data S11) and
# the mortality hazard ratios in individual dogs (data S10)
effect_names <- tibble(Effect      = c("lifespan", "breed.weight.kg"),
                       Effect_name = factor(c("breed lifespan", "breed weight"), levels = c("breed lifespan", "breed weight")))
pdAll <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  filter(model_used == "REML.t.val ~ breed.weight.kg + lifespan") %>%
  select(phenotype, Effect, p.anova, p_adj_fdr.anova, beta_std.lm, conf.low.lm, conf.high.lm,
         p_adj_fdr.meta) %>%   # p_adj_fdr.meta: the precision-weighted meta-regression (same table)
  drop_na()
pdAll <- raw_S2_ALL_PHENOS %>% select(phenotype, paper_phenotype_category, plot_label) %>% distinct() %>%
  right_join(pdAll, by = "phenotype") %>%
  inner_join(effect_names, by = "Effect") %>%   # keeps the two effects of this model
  left_join(raw_S11_COMBINED %>% select(-model_used), by = c("phenotype", "Effect")) %>%
  left_join(raw_S10_COX_HAZ %>% select(phenotype, exp_coef.cox = exp_coef, p.cox = Pr_z, p_adj_fdr.cox = p_adj_fdr), by = "phenotype") %>%
  distinct()

# Traits in a human aging clock (data S2: aging_clock_AgingAI or aging_clock_PhenoAge; non-empty = input)
if (!all(c("aging_clock_AgingAI", "aging_clock_PhenoAge") %in% names(raw_S2_ALL_PHENOS)))
  stop("data S2 has no aging-clock columns (aging_clock_AgingAI, aging_clock_PhenoAge)")
clock_ph <- raw_S2_ALL_PHENOS %>%
  filter(!coalesce(aging_clock_AgingAI, "") %in% c("", "FALSE") | !coalesce(aging_clock_PhenoAge, "") %in% c("", "FALSE")) %>%
  pull(phenotype) %>% unique()

# ---- Panel A: partial residual plots of the joint model for creatinine ----
# Breed Trait Score ~ breed weight + breed lifespan, all in SD units, fitted as in
# make.data_S9_TRAIT_SCORE_LIFESPAN.R. Upper plot: score adjusted for breed lifespan vs breed
# weight; lower plot: score adjusted for breed weight vs breed lifespan. Partial residual =
# model residual + that variable's fitted contribution, so the line's slope is the joint-model
# effect printed on the plot. Red = breeds with a significant Breed Trait Score (data S8).
d_creat <- standardize_breed_names(raw_S8_LMER, breed) %>% filter(phenotype == creat_ph) %>%
  select(breed, REML.t.val, sig_fdr = ML.anova.p.adj_benjhoch_FDR) %>%
  inner_join(breeds, by = "breed") %>%
  drop_na(REML.t.val, breed.weight.kg, lifespan) %>%
  mutate(sig = !is.na(sig_fdr) & sig_fdr <= fdr_cut)
fit_creat <- lm(scale(REML.t.val) ~ scale(breed.weight.kg) + scale(lifespan), data = d_creat)
b_creat <- coef(fit_creat)
d_creat <- d_creat %>%
  mutate(pr_weight   = resid(fit_creat) + b_creat[2] * as.numeric(scale(breed.weight.kg)),
         pr_lifespan = resid(fit_creat) + b_creat[3] * as.numeric(scale(lifespan)))

# One plot: x = breed trait, y = partial residual; b = effect refitted here, checked against
# data S9 (the printed estimate and CI are from data S9)
partial_panel <- function(xvar, prvar, effect, b, x_title, adj_for, x_expand = expansion(mult = 0.05)) {
  e <- pdAll %>% filter(phenotype == creat_ph, Effect == effect) %>% distinct(beta_std.lm, conf.low.lm, conf.high.lm)
  stopifnot(nrow(e) == 1)
  if (abs(e$beta_std.lm - b) > 0.01)
    warning("Fig. 5 ", effect, ": effect refitted here (", round(b, 3), ") differs from ", refs[["s9"]],
            " (", round(e$beta_std.lm, 3), ")")
  num <- function(x) sub("-", "−", sprintf("%.2f", x))   # true minus sign
  lab <- sprintf("Standardized effect = %s\n(95%% CI %s to %s)",
                 num(e$beta_std.lm), num(e$conf.low.lm), num(e$conf.high.lm))
  stat_message("Fig. 5A ", effect, " (creatinine, n = ", nrow(d_creat), " breeds): ", gsub("\n", " ", lab))
  x <- d_creat[[xvar]]
  ggplot(d_creat, aes(.data[[xvar]], .data[[prvar]])) +
    geom_hline(yintercept = 0, color = "gray40", linewidth = 0.25, linetype = 2) +
    geom_abline(slope = b / sd(x), intercept = -b * mean(x) / sd(x), color = red_sig, linewidth = 0.5, alpha = 0.6) +   # joint-model effect; slightly transparent
    geom_point(aes(color = sig, shape = sig), alpha = 0.7) +
    scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = red_sig)) +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 16)) +
    annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.03, vjust = 1.3,
             size = txt_mm, lineheight = 0.9, color = "grey30") +
    scale_x_continuous(x_title, expand = x_expand) +
    scale_y_continuous(paste0("Creatinine Breed\nScore, adj. for ", adj_for),
                       expand = expansion(mult = c(0.05, 0.32))) +   # room at the top for the text, clear of the points
    theme_point() + theme(legend.position = "none")
}
p_A_weight <- partial_panel("breed.weight.kg", "pr_weight",   "breed.weight.kg", b_creat[2],
                            "Breed standard weight (kg)", "lifespan",
                            x_expand = expansion(mult = c(0.05, 0.3)))   # empty space on the right for the breed images, so they do not cover points
p_A_lifespan <- partial_panel("lifespan",        "pr_lifespan", "lifespan",        b_creat[3],
                              "Breed median lifespan (years)", "weight")

# Insets of the upper plot: image of the breed highest on the y axis (upper right) and of the
# breed lowest on the y axis (lower right). The images (heights already scaled to breed
# height) are drawn at the same scale, so their relative sizes are kept. If the most extreme
# breed has no image, the most extreme breed that has one is used (reported in the log).
# The photos are not shared; without them, the breeds are labelled but not pictured.
breed_img_dir <- breed_resized_dir   # breeds_resized/ in the image folder, written by util.make_breed_image.R
img_files <- list.files(breed_img_dir, pattern = "\\.png$", full.names = TRUE)
img_tbl <- standardize_breed_names(
  tibble(file = img_files, breed = basename(img_files) %>% str_remove("\\.istock\\.png$") %>% str_replace_all("_", " ")),
  breed)
has_photos <- nrow(img_tbl) > 0
if (!has_photos) message("No breed photos in ", breed_img_dir, ": Fig. 5A is drawn without the photo insets.")
a_rank <- d_creat %>% arrange(desc(pr_weight)) %>%
  mutate(rank_top = row_number(), has_img = breed %in% breed_photo_names(breed_img_dir))
a_top  <- a_rank %>% filter(has_img) %>% slice_head(n = 1)
a_bot  <- a_rank %>% filter(has_img) %>% slice_tail(n = 1)
stat_message("Fig. 5A inset, upper right: ", a_top$breed, " (rank ", a_top$rank_top, " of ", nrow(a_rank), " from the top); ",
             "lower right: ", a_bot$breed, " (rank ", nrow(a_rank) - a_bot$rank_top + 1, " from the bottom)")

# The images have a white background: make it transparent so the insets do not hide the
# line or points. Only white connected to the four corners is cleared (flood fill), so
# white fur inside the dog stays. fuzz = how far from pure white still counts as background.
clear_white_bg <- function(img, fuzz = 8) {
  w <- magick::image_info(img)$width; h <- magick::image_info(img)$height
  for (pt in c("+0+0", sprintf("+%d+0", w - 1), sprintf("+0+%d", h - 1), sprintf("+%d+%d", w - 1, h - 1)))
    img <- magick::image_fill(img, "none", point = pt, fuzz = fuzz)
  img
}
inset_grob <- function(img, px, y, vjust)   # px = image height in pixels
  grid::rasterGrob(img, x = grid::unit(0.98, "npc"), y = grid::unit(y, "npc"), just = c("right", vjust),
                   height = grid::unit(px * in_per_px, "in"))
if (has_photos) {
  img_top <- clear_white_bg(magick::image_read(img_tbl$file[match(a_top$breed, img_tbl$breed)]))
  img_bot <- clear_white_bg(magick::image_read(img_tbl$file[match(a_bot$breed, img_tbl$breed)]))
  px_top  <- magick::image_info(img_top)$height
  px_bot  <- magick::image_info(img_bot)$height
  in_per_px   <- inset_h_max / max(px_top, px_bot)
  p_A_weight <- p_A_weight +
    annotation_custom(inset_grob(img_top, px_top, 0.98, "top")) +
    annotation_custom(inset_grob(img_bot, px_bot, 0.02, "bottom"))
}

# Breed names (red, as the points) at a fixed spot to the right of their two points, each
# joined to its point by a short red line
a_xr <- diff(range(d_creat$breed.weight.kg))
a_lab <- bind_rows(a_top, a_bot) %>%
  mutate(lab = breed_case(breed),
         x0 = breed.weight.kg + 0.02 * a_xr,    # line starts just right of the point
         x1 = breed.weight.kg + 0.085 * a_xr,   # line ends just before the name
         xt = breed.weight.kg + 0.095 * a_xr)   # name starts here
p_A_weight <- p_A_weight +
  geom_segment(data = a_lab, aes(x = x0, xend = x1, y = pr_weight, yend = pr_weight), inherit.aes = FALSE,
               color = red_sig, linewidth = 0.2) +
  geom_text(data = a_lab, aes(xt, pr_weight, label = lab), inherit.aes = FALSE,
            hjust = 0, size = repel_mm, color = red_sig)

# ---- Panel B: standardized effect of breed lifespan on Breed Trait Score ----
# Data S9, with 95% CIs. Rows: the traits nominally associated with breed lifespan in the
# Breed Trait Score model (P <= p_nom), sorted by the effect (most positive at the top).
# Two stars = pFDR <= fdr_cut in both the Breed Trait Score model and the meta-regression;
# one star = in the meta-regression only. Faded = not nominally significant (none here, as every
# row has P <= p_nom).
pdAll <- pdAll %>%
  mutate(sig_score = p_adj_fdr.anova <= fdr_cut,
         sig_meta  = p_adj_fdr.meta  <= fdr_cut,
         n_star    = case_when(sig_score & sig_meta ~ 2L, sig_meta ~ 1L, TRUE ~ 0L))
if (any(pdAll$sig_score & !pdAll$sig_meta))
  warning("Fig. 5B: ", sum(pdAll$sig_score & !pdAll$sig_meta),
          " association(s) significant in the Breed Trait Score model but not in the meta-regression are shown without a star")
life_ph <- pdAll %>% filter(Effect == "lifespan",        sig_score | sig_meta) %>% pull(phenotype) %>% unique()
wt_ph   <- pdAll %>% filter(Effect == "breed.weight.kg", sig_score | sig_meta) %>% pull(phenotype) %>% unique()
comb_ph <- pdAll %>% filter(Effect == "lifespan", p_comb_fdr <= fdr_cut) %>% pull(phenotype) %>% unique()   # combined score, data S11 (panel F)
mort_ph <- pdAll %>% filter(p_adj_fdr.cox <= fdr_cut) %>% pull(phenotype) %>% unique()   # associated with mortality, data S10 (panel D)
row_ph  <- pdAll %>% filter(Effect == "lifespan", p.anova <= p_nom) %>% pull(phenotype) %>% unique()   # rows of panel B
stat_message(sprintf(paste("Fig. 5B rows (nominal): %d traits; nominally associated with breed lifespan (P <= %s, Breed Trait Score model): %d,",
                           "of which pFDR <= %s in either model (Breed Trait Score model or meta-regression): %d"),
                     length(row_ph), p_nom, length(row_ph), fdr_cut, length(intersect(row_ph, life_ph))))
# Traits with pFDR <= fdr_cut for breed lifespan and for breed weight, in each model separately (data S9)
n_sig <- function(eff, col) pdAll %>% filter(Effect == eff, .data[[col]] %in% TRUE) %>% pull(phenotype) %>% n_distinct()
stat_message(sprintf(paste("Main text and fig. S8B: traits with pFDR <= %s (data S9): breed weight %d in the Breed Trait Score model,",
                           "%d in the meta-regression, %d in either; breed lifespan %d, %d and %d (meta-regression only: %s)"),
                     fdr_cut, n_sig("breed.weight.kg", "sig_score"), n_sig("breed.weight.kg", "sig_meta"), length(wt_ph),
                     n_sig("lifespan", "sig_score"), n_sig("lifespan", "sig_meta"), length(life_ph),
                     paste(pdAll$plot_label[match(setdiff(pdAll$phenotype[pdAll$Effect == "lifespan" & pdAll$sig_meta %in% TRUE],
                                                          pdAll$phenotype[pdAll$Effect == "lifespan" & pdAll$sig_score %in% TRUE]),
                                                  pdAll$phenotype)], collapse = ", ")))
stat_message("Fig. 5B: ", length(row_ph), " traits: combined score pFDR <= ", fdr_cut, " (", refs[["s11"]], "): ", length(comb_ph),
             "; pFDR <= ", fdr_cut, " for breed lifespan in either model (", refs[["s9"]], "): ", length(life_ph), " (", length(intersect(comb_ph, life_ph)),
             " in both; breed lifespan only: ", paste(pdAll$plot_label[match(setdiff(life_ph, comb_ph), pdAll$phenotype)], collapse = ", "),
             "); associated with mortality (", refs[["s10"]], "): ", length(mort_ph),
             " (not in the other two: ", length(setdiff(mort_ph, c(comb_ph, life_ph))), ")")

# Traits labeled in panel F: significant in the Breed Trait Score model for either effect, or
# on the combined score (data S11)
f_lab_ph <- pdAll %>% filter(sig_score | (Effect == "lifespan" & p_comb_fdr <= fdr_cut)) %>% pull(phenotype) %>% unique()

rows <- pdAll %>% filter(Effect == "lifespan", phenotype %in% row_ph) %>%
  distinct(phenotype, .keep_all = TRUE) %>%
  arrange(beta_std.lm) %>%   # y axis runs bottom to top: most positive lifespan effect at the top
  mutate(plot_label = str_replace(plot_label, regex("^(r)ed blood cell width distribution$", ignore_case = TRUE), "\\1ed blood cell width dist.")) %>%   # shorter, to fit panel B
  transmute(phenotype, plot_label = factor(plot_label, levels = unique(plot_label)))
stopifnot(nrow(rows) == length(row_ph))

ci <- rows %>% inner_join(pdAll %>% select(-plot_label), by = "phenotype") %>%
  mutate(sig.anova = p.anova <= p_nom)
ci_xlims <- c(min(c(-1.05, ci$conf.low.lm), na.rm = TRUE),
              max(c(0.95, ci$conf.high.lm), na.rm = TRUE) + 0.05 + star_gap + 0.03)   # room for two stars

plot_ci <- function(effect) {
  pe <- ci %>% filter(Effect_name == effect)
  ggplot(pe, aes(y = plot_label, x = beta_std.lm)) +
    geom_vline(xintercept = 0) +
    geom_errorbar(aes(xmin = conf.low.lm, xmax = conf.high.lm, color = Effect_name, alpha = sig.anova), width = 0.5, linewidth = 0.4) +
    geom_point(aes(color = Effect_name, alpha = sig.anova), shape = 16, size = 1.25) +
    geom_point(aes(x = conf.high.lm + 0.05), shape = 8, size = 0.6, color = "grey30",
               data = pe %>% filter(n_star >= 1)) +   # first star, beyond the upper CI
    geom_point(aes(x = conf.high.lm + 0.05 + star_gap), shape = 8, size = 0.6, color = "grey30",
               data = pe %>% filter(n_star == 2)) +   # second star: significant in both analyses
    scale_color_manual(values = effect_cols) +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.5)) +
    scale_x_continuous(paste0("Effect of ", effect, "\non Breed Trait Score"), breaks = c(-1, 0, 1), limits = ci_xlims) +
    scale_y_discrete() +
    theme_bar_estimate()
}
p_B <- plot_ci("breed lifespan") +
  theme(plot.margin = margin(t = 5, r = 5, b = 5, l = 14))   # room at the left for the panel label B, clear of the trait names

# ---- Panel C: breed effects learned from single-breed dogs predict mixed-breed dogs ----
# From run.BREED_EFFECTS_TRAIN_SINGLE.R: measured against expected level (deciles of expected
# level within each group, averaged over the traits with a significant breed effect; adjusted
# for age, sex and weight); dashed line, measured = expected.
tf_f <- c(file.path(train_single_dir, "breed_effects_train_single_binned.tsv"),
          file.path(train_single_dir, "breed_effects_train_single_slopes.tsv"))
if (!all(file.exists(tf_f))) stop("Run run.BREED_EFFECTS_TRAIN_SINGLE.R first (writes ", paste(tf_f, collapse = ", "), ")")
tf_lab <- c("single-breed" = "Single-breed", "mixed-breed" = "Mixed-breed")
tf_bin <- read_tsv(tf_f[1], show_col_types = FALSE) %>% filter(group %in% names(tf_lab)) %>%
  mutate(group = factor(tf_lab[group], levels = tf_lab))
tf_sl <- read_tsv(tf_f[2], show_col_types = FALSE)
stat_message(sprintf(paste0("Fig. 5C: breed effects learned from single-breed dogs only; pooled slope of measured on expected level ",
                            "(1 = carries over in full): mixed-breed dogs %.2f (95%% CI %.2f to %.2f), single-breed dogs (held-out folds) ",
                            "%.2f (%.2f to %.2f); %d traits; bootstrap"),
                     tf_sl$mixed_breed, tf_sl$mixed_lo, tf_sl$mixed_hi, tf_sl$single_breed, tf_sl$single_lo, tf_sl$single_hi, tf_sl$n_traits))
tf_lim <- range(c(tf_bin$expected, tf_bin$measured)) * 1.08
p_C <- ggplot(tf_bin, aes(x = expected, y = measured, group = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.25, color = "grey50") +   # measured = expected
  geom_line(aes(color = group, linetype = group), linewidth = 0.4) +
  geom_point(aes(fill = group, shape = group), size = 1.4, stroke = 0.3, color = "#252525") +   # shapes as well as shades: the lines overlap
  annotate("text", x = tf_lim[1], y = tf_lim[2], hjust = 0, vjust = 1, size = txt_mm, lineheight = 0.9,   # top left: empty corner
           label = sprintf("Slope, mixed-breed: %.2f (%.2f–%.2f)\nsingle-breed: %.2f (%.2f–%.2f)",   # en dash (not "to"), so the label fits inside the panel
                           tf_sl$mixed_breed, tf_sl$mixed_lo, tf_sl$mixed_hi, tf_sl$single_breed, tf_sl$single_lo, tf_sl$single_hi)) +
  scale_color_manual(values = c("Single-breed" = "#bdbdbd", "Mixed-breed" = "#969696"), name = NULL) +
  scale_fill_manual(values = c("Single-breed" = "#fafafa", "Mixed-breed" = scales::alpha("#969696", 0.6)), name = NULL) +   # mixed-breed fill slightly transparent
  scale_shape_manual(values = c("Single-breed" = 21, "Mixed-breed" = 24), name = NULL) +   # circle, triangle
  scale_linetype_manual(values = c("Single-breed" = "solid", "Mixed-breed" = "solid"), name = NULL) +
  guides(color = guide_legend(nrow = 1), fill = guide_legend(nrow = 1), shape = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1)) +
  scale_x_continuous("Blood trait level expected\nfrom breed ancestry (SD)") +
  scale_y_continuous("Measured level (SD)") +
  coord_cartesian(xlim = tf_lim, ylim = tf_lim) +
  theme_point() +
  theme(legend.position = "top", legend.justification = "left", legend.direction = "horizontal",
        legend.key.size = unit(0.15, "cm"), legend.key.width = unit(0.4, "cm"),   # wide enough to show the line type
        legend.key.spacing.x = unit(0.15, "cm"), legend.key.spacing.y = unit(0.02, "cm"),
        legend.margin = margin(1, 2, 1, 2), legend.box.spacing = unit(0.1, "cm"),
        legend.background = element_blank(), legend.box.background = element_blank(),
        plot.margin = margin(t = 5, r = 6, b = 5, l = 5))

# ---- Panel D: mortality hazard ratio in individual dogs vs -log10 FDR (data S10) ----
# Blood traits with a joint breed weight + breed lifespan model (data S9) and a mortality hazard
# ratio (data S10). Color and shape = trait type; labeled, aging-clock analytes associated
# with mortality. Fig. S10A: the same plot with every trait associated with mortality labeled.
pd_D <- pdAll %>% filter(Effect == "lifespan", !is.na(exp_coef.cox)) %>%
  select(phenotype, plot_label, paper_phenotype_category, exp_coef.cox, p_adj_fdr.cox, p_comb_fdr) %>%
  distinct() %>%
  mutate(print_label = plot_label,
         paper_phenotype_category = factor(paper_phenotype_category, levels = names(trait_cols)))
pd_D <- break_middle_label(pd_D, print_label)

p_D_base <- ggplot(pd_D, aes(x = exp_coef.cox, y = -log10(p_adj_fdr.cox))) +
  geom_vline(xintercept = 1, color = "gray40", linewidth = 0.25) +
  geom_hline(yintercept = -log10(fdr_cut), color = "grey40", linetype = 2, linewidth = 0.25) +
  geom_point(aes(color = paper_phenotype_category, shape = paper_phenotype_category), size = 1, alpha = 0.75) +
  scale_color_manual(name = NULL, values = trait_cols) +
  scale_shape_manual(name = NULL, values = trait_shape) +
  scale_y_continuous(expression(-log[10](p[FDR]))) +
  scale_x_log10("Dog mortality hazard ratio", breaks = hr_ticks) +   # as panel E
  guides(color = guide_legend(title = NULL, direction = "horizontal", nrow = 1, order = 1),
         shape = guide_legend(title = NULL, direction = "horizontal", nrow = 1, order = 1)) +
  theme_point() +
  theme(
    legend.box           = "vertical",
    legend.box.just      = "left",   # rows left-aligned
    legend.justification = "left",   # legend at the left of the panel
    legend.spacing.y     = unit(0.05, "cm"),   # space between legend rows
    legend.box.spacing   = unit(0.12, "cm"),   # space between legend and plot
    legend.margin        = margin(1, 2, 1, 2),
    legend.box.margin    = margin(1, 1, 1, 1),
    legend.key.spacing.x = unit(0.15, "cm"),   # space between items in a row
    legend.key.size      = unit(0.15, "cm"),
    legend.box.background = element_blank()   # no line around the legend
  )

# Labeled: the clinical analytes used in a human aging clock (data S2) that are associated
# with mortality in dogs (data S10). Labels are set by hand in the empty space inside the
# curve (lx = hazard ratio, ly = -log10 pFDR of the label's middle), each joined to its point
# by a line; labels of points left of a hazard ratio of 1 start at lx, those right of it end
# at lx. A labeled trait without a set position is placed by ggrepel, with a message.
pd_D_clock <- pd_D %>% filter(phenotype %in% clock_ph, p_adj_fdr.cox <= fdr_cut)
stat_message("Fig. 5D: ", nrow(pd_D_clock), " labeled (aging-clock analytes associated with mortality): ",
             paste(gsub("\n", " ", pd_D_clock$print_label), collapse = ", "))
D_label_pos <- tribble(
  ~phenotype,                               ~lx,   ~ly,   ~lab,
  "krt_cbc_hgb_sqrt_transformed",           0.77,  3.02,  "Hemoglobin",
  "krt_cbc_hct_sqrt_transformed",           0.77,  2.80,  "Hematocrit",
  "krt_cbc_rbc_sqrt_transformed",           0.785, 2.11,  "Red blood cells",
  "krt_cp_albumin_value_ln_transformed",    0.795, 1.75,  "Albumin",
  "krt_cbc_rdw_sqrt_transformed",           1.245, 2.42,  "Red blood cell\nwidth distribution",
  "krt_cp_potassium_value_ln_transformed",  1.225, 1.62,  "Potassium"
)
pd_D_lab <- pd_D_clock %>% left_join(D_label_pos, by = "phenotype") %>%
  mutate(y_pt  = -log10(p_adj_fdr.cox),
         left  = exp_coef.cox < 1,
         x_end = lx * if_else(left, 0.99, 1.01))   # line stops just short of the text
if (any(is.na(pd_D_lab$lx)))
  message("Fig. 5D labels without a set position (placed by ggrepel): ", paste(pd_D_lab$print_label[is.na(pd_D_lab$lx)], collapse = ", "))
lab_txt_col <- "grey40"   # point labels in panels D and E (and their leader lines)
lab_seg_col <- "grey55"
p_D <- p_D_base +
  geom_segment(aes(x = exp_coef.cox, y = y_pt, xend = x_end, yend = ly),
               data = pd_D_lab %>% filter(!is.na(lx)), color = lab_seg_col, linewidth = 0.25) +
  geom_text(aes(x = lx, y = ly, label = lab, hjust = if_else(left, 0, 1)),
            data = pd_D_lab %>% filter(!is.na(lx)), size = repel_mm, color = lab_txt_col, vjust = 0.5, lineheight = 0.85) +
  geom_text_repel(aes(label = print_label), data = pd_D_lab %>% filter(is.na(lx)),
                  color = lab_txt_col, segment.color = lab_seg_col, force = 2, force_pull = 0, box.padding = 0.35,
                  segment.size = 0.25, point.padding = 0.15, size = repel_mm, lineheight = 0.8,
                  min.segment.length = 0, max.overlaps = Inf, seed = repel_seed)

# Fig. S10A: panel D with every trait associated with mortality labeled
p_S10_A <- p_D_base +
  geom_text_repel(aes(label = print_label), data = pd_D %>% filter(p_adj_fdr.cox <= fdr_cut),
                  segment.color = "black", force = 1.5, force_pull = 0, box.padding = 0.25,
                  segment.size = 0.25, point.padding = 0.15, size = repel_mm, lineheight = 0.8,
                  min.segment.length = 0, max.overlaps = 20, seed = repel_seed) +
  theme(   # text sizes of the supplementary figures
    axis.text       = element_text(size = 6),
    axis.title      = element_text(size = 7),
    legend.text     = element_text(size = 6),
    legend.key.size = unit(0.2, "cm")
  )

# ---- Panel E: dog vs human all-cause mortality hazard ratios, clinical analytes ----
# Dog:   data S10 (time-dependent Cox, per SD of the transformed trait); SE from the
#        coefficient and its two-sided P value.
# Human: table S3 (make.table_S3_NHANES.R, per SD); SE from the 95% CI.
# Grey line: relationship between the true (noise-free) effects, from a bivariate
# random-effects model with known standard errors (each trait's dog and human estimates =
# true effects + sampling error; true effects bivariate normal), fitted by maximum
# likelihood; 95% CI of the noise-corrected correlation by profile likelihood (over e_grid).
# Filled = in a human aging clock, open = not.
ci_part <- function(s, k) as.numeric(str_match(s, "^([0-9.]+) \\(([0-9.]+)-([0-9.]+)\\)")[, k + 1])   # k: 1 estimate, 2 lower, 3 upper
pd_E <- raw_S3_NHANES %>%
  filter(!is.na(NHANES_HR_per_SD)) %>%
  transmute(phenotype,
            hum_b  = log(ci_part(NHANES_HR_per_SD, 1)),
            hum_se = (log(ci_part(NHANES_HR_per_SD, 3)) - log(ci_part(NHANES_HR_per_SD, 2))) / (2 * 1.96)) %>%
  inner_join(raw_S10_COX_HAZ %>%
               transmute(phenotype, dog_b = coef, dog_p = Pr_z, dog_se = abs(coef) / qnorm(1 - dog_p / 2)),
             by = "phenotype") %>%
  left_join(raw_S2_ALL_PHENOS %>% select(phenotype, paper_phenotype_category) %>% distinct(), by = "phenotype") %>%
  filter(paper_phenotype_category == "Clinical analytes") %>%
  mutate(clock = factor(if_else(phenotype %in% clock_ph, "In a human aging clock", "Not in an aging clock"),
                        levels = c("In a human aging clock", "Not in an aging clock")))
stopifnot(nrow(pd_E) >= 10, !anyNA(c(pd_E$dog_se, pd_E$hum_se)))

# Observed Pearson correlation, and the noise-corrected correlation of the true effects
e_obs <- cor.test(pd_E$dog_b, pd_E$hum_b, method = "pearson")
# negative log likelihood; theta = (mu_dog, mu_human, log tau_dog, log tau_human, atanh rho)
e_nll <- function(th, bd = pd_E$dog_b, sd = pd_E$dog_se, bh = pd_E$hum_b, sh = pd_E$hum_se) {
  td <- exp(th[3]); thh <- exp(th[4]); r <- tanh(th[5])
  a <- td^2 + sd^2; c <- thh^2 + sh^2; b <- r * td * thh
  det <- a * c - b^2; ed <- bd - th[1]; eh <- bh - th[2]
  0.5 * sum(log(det) + (c * ed^2 - 2 * b * ed * eh + a * eh^2) / det)
}
e_fit <- optim(c(mean(pd_E$dog_b), mean(pd_E$hum_b), log(sd(pd_E$dog_b)), log(sd(pd_E$hum_b)), 0.5),
               e_nll, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-12))
e_fit <- optim(e_fit$par, e_nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
e_rho   <- tanh(e_fit$par[5])
e_slope <- e_rho * exp(e_fit$par[4]) / exp(e_fit$par[3])   # true-effect regression, human on dog
e_prof  <- function(r) optim(e_fit$par[1:4], function(p) e_nll(c(p, atanh(r))), method = "Nelder-Mead",
                             control = list(maxit = 20000, reltol = 1e-12))$value
e_rho_ci <- range(e_grid[2 * (sapply(e_grid, e_prof) - e_fit$value) <= qchisq(0.95, 1)])
stat_message(sprintf("Main text and Fig. 5E: %d clinical analytes; observed Pearson r = %.2f; noise-corrected rho = %.2f (95%% profile CI %.2f-%.2f)",
                     nrow(pd_E), e_obs$estimate, e_rho, e_rho_ci[1], e_rho_ci[2]))

# Same, for the clinical analytes in a human aging clock and for the others (stats log only;
# same model, fitted to each subset)
noise_rho <- function(d) {
  nll <- function(th) e_nll(th, bd = d$dog_b, sd = d$dog_se, bh = d$hum_b, sh = d$hum_se)
  fit <- optim(c(mean(d$dog_b), mean(d$hum_b), log(sd(d$dog_b)), log(sd(d$hum_b)), 0.5), nll,
               method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-12))
  fit <- optim(fit$par, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
  prof <- function(r) optim(fit$par[1:4], function(p) nll(c(p, atanh(r))), method = "Nelder-Mead",
                            control = list(maxit = 20000, reltol = 1e-12))$value
  ok <- e_grid[2 * (sapply(e_grid, prof) - fit$value) <= qchisq(0.95, 1)]
  tibble(n = nrow(d), pearson_r = unname(cor(d$dog_b, d$hum_b)), spearman_rho = unname(cor(d$dog_b, d$hum_b, method = "spearman")),
         noise_corrected_rho = tanh(fit$par[5]), ci_low = min(ok), ci_high = max(ok),
         same_direction = sum(sign(d$dog_b) == sign(d$hum_b)))
}
e_sub <- bind_rows(lapply(split(pd_E, pd_E$clock), noise_rho), .id = "analytes") %>%
  mutate(across(where(is.double), ~ round(.x, 2)))
stat_note("Main text and Fig. 5E, by aging-clock membership: observed and noise-corrected correlation of dog and human log hazard ratios (95% profile CI); same_direction = analytes whose dog and human hazard ratios are on the same side of 1",
          as.data.frame(e_sub))

# Clinical analytes in a human aging clock that are associated with mortality in dogs (data
# S10): dog and human hazard ratios per SD, human pFDR (table S3), and whether the direction
# is the same (stats log only; for the text)
e_clock_sig <- pd_E %>%
  filter(clock == "In a human aging clock") %>%
  left_join(raw_S10_COX_HAZ %>% transmute(phenotype, dog_pFDR = as.numeric(p_adj_fdr)), by = "phenotype") %>%
  left_join(raw_S3_NHANES %>% transmute(phenotype, human_pFDR = as.numeric(NHANES_P_per_SD_FDR)), by = "phenotype") %>%
  filter(dog_pFDR <= fdr_cut) %>%
  left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, plot_label), by = "phenotype") %>%
  transmute(analyte = plot_label, dog_HR = round(exp(dog_b), 2), dog_pFDR = signif(dog_pFDR, 2),
            human_HR = round(exp(hum_b), 2), human_pFDR = signif(human_pFDR, 2),
            same_direction = sign(dog_b) == sign(hum_b))
stat_note(sprintf("Main text and Fig. 5E, aging-clock analytes associated with mortality in dogs (data S10 pFDR <= %s): %d; same direction in humans: %d; significant in humans (table S3 pFDR <= %s): %d",
                  fdr_cut, nrow(e_clock_sig), sum(e_clock_sig$same_direction), fdr_cut, sum(e_clock_sig$human_pFDR <= fdr_cut)),
          as.data.frame(e_clock_sig))

# Blood traits associated with mortality in dogs (data S10 pFDR <= fdr_cut), and the candidates that
# pass the combined test (data S11), that were measured in humans and also predict death there
# (stats log only; for the Discussion). Clinical analytes:
# measured if table S3 has an NHANES hazard ratio; predict death if table S3 per-SD pFDR <= fdr_cut.
# Plasma metabolites: measured if data S10 human_n_cohorts > 0 (cohorts compiled by Harrison et al.);
# predict death if human_n_FDR05 >= 1. Same direction: dog hazard ratio and the NHANES per-SD hazard
# ratio (clinical) or human_HR_geomean (metabolites) on the same side of 1.
dog_hum <- raw_S10_COX_HAZ %>%
  transmute(phenotype, dog_b = as.numeric(coef), dog_pFDR = as.numeric(p_adj_fdr),
            human_n_cohorts = as.numeric(human_n_cohorts), human_n_FDR05 = as.numeric(human_n_FDR05),
            human_HR_geomean = as.numeric(human_HR_geomean)) %>%
  left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, paper_phenotype_category), by = "phenotype") %>%
  left_join(raw_S3_NHANES %>% transmute(phenotype,
                                        nhanes_HR   = ci_part(NHANES_HR_per_SD, 1),
                                        nhanes_pFDR = as.numeric(NHANES_P_per_SD_FDR)), by = "phenotype") %>%
  mutate(clinical = paper_phenotype_category == "Clinical analytes",
         measured = if_else(clinical, !is.na(nhanes_HR), coalesce(human_n_cohorts, 0) > 0),
         predicts = measured & if_else(clinical, coalesce(nhanes_pFDR <= fdr_cut, FALSE),
                                       coalesce(human_n_FDR05, 0) >= 1),
         human_HR = if_else(clinical, nhanes_HR, human_HR_geomean),
         same_direction = measured & sign(dog_b) == sign(log(human_HR)))
stopifnot(!anyNA(dog_hum$paper_phenotype_category[dog_hum$dog_pFDR <= fdr_cut | dog_hum$phenotype %in% comb_ph]))
# two sets: traits associated with mortality in dogs (data S10), and the candidate biomarkers that
# pass the combined test (data S11 combined score pFDR <= fdr_cut, panel F)
hum_sets <- list(
  list(name = "mortality in dogs (data S10 pFDR <= 0.05)", key = "dog mortality",
       d = dog_hum %>% filter(dog_pFDR <= fdr_cut)),
  list(name = "combined test (data S11 combined score pFDR <= 0.05)", key = "combined test",
       d = dog_hum %>% filter(phenotype %in% comb_ph)))
stopifnot(nrow(hum_sets[[2]]$d) == length(comb_ph))
for (hs in hum_sets) {
  stat_note(sprintf("Discussion: traits associated with %s, measured and predicting death in humans (clinical analytes: table S3 NHANES pFDR <= %s; plasma metabolites: data S10 human_n_FDR05 >= 1)",
                    hs$name, fdr_cut),
            as.data.frame(hs$d %>% transmute(phenotype, clinical, dog_HR = round(exp(dog_b), 2), dog_pFDR = signif(dog_pFDR, 2),
                                             measured, predicts, human_HR = round(human_HR, 2), same_direction)))
  for (grp in list(list("all traits", rep(TRUE, nrow(hs$d))), list("clinical analytes", hs$d$clinical),
                   list("plasma metabolites", !hs$d$clinical))) {
    d <- hs$d[grp[[2]], ]
    stat_message(sprintf("Discussion, %s (%s): %d traits; %d measured in humans; %d of these predict death in humans; %d of those in the same direction",
                         hs$key, grp[[1]], nrow(d), sum(d$measured), sum(d$predicts), sum(d$predicts & d$same_direction)))
  }
}

e_xr   <- range(c(pd_E$dog_b - 1.96 * pd_E$dog_se, pd_E$dog_b + 1.96 * pd_E$dog_se))   # x range: the dog 95% CIs
e_line <- tibble(x = e_xr, y = e_fit$par[2] + e_slope * (e_xr - e_fit$par[1]))
stopifnot(sum(str_detect(pd_E$phenotype, regex("chloride", ignore_case = TRUE))) == 1)   # one chloride point to label
lab_E  <- sprintf("r = %.2f\nnoise-corrected ρ = %.2f\n(95%% CI %.2f–%.2f)", e_obs$estimate, e_rho, e_rho_ci[1], e_rho_ci[2])

p_E <- ggplot(pd_E, aes(dog_b, hum_b)) +
  geom_hline(yintercept = 0, color = "grey75", linewidth = 0.25) +
  geom_vline(xintercept = 0, color = "grey75", linewidth = 0.25) +
  geom_line(data = e_line, aes(x, y), color = "grey30", linewidth = 0.25) +                   # true-effect relationship
  geom_point(aes(shape = clock), color = trait_cols[["Clinical analytes"]], size = 1, alpha = 0.75, stroke = 0.4) +   # orange, as clinical analytes in panel D
  geom_text_repel(aes(label = "Chloride"), data = pd_E %>% filter(str_detect(phenotype, regex("chloride", ignore_case = TRUE))),
                  size = txt_mm, color = lab_txt_col, nudge_x = 0.12, nudge_y = -0.08, segment.size = 0.25, segment.color = lab_seg_col,
                  min.segment.length = 0, seed = repel_seed_E) +   # discrepant: predicts death in humans, not in dogs (Results)
  scale_shape_manual(name = NULL, values = c("In a human aging clock" = 16, "Not in an aging clock" = 1)) +
  guides(shape = guide_legend(title = NULL, ncol = 1, override.aes = list(alpha = 1))) +
  annotate("text", x = Inf, y = -Inf, label = lab_E, hjust = 1.05, vjust = -0.3,   # lower right, no points there
           size = txt_mm, lineheight = 0.9, color = "grey20") +
  # hazard ratio ticks as in panel D, on both axes (values are log hazard ratios)
  scale_x_continuous("Dog mortality hazard ratio", breaks = log(hr_ticks), labels = hr_ticks) +
  scale_y_continuous("Human mortality hazard ratio", breaks = log(hr_ticks), labels = hr_ticks) +
  coord_cartesian(xlim = e_xr) +
  theme_point() +
  theme(legend.position       = c(0.02, 0.98),           # key inset, upper left
        legend.justification  = c("left", "top"),
        legend.direction      = "vertical",
        legend.key.spacing.y  = unit(0, "cm"),
        legend.margin         = margin(1, 2, 1, 2),
        legend.box.background = element_rect(fill = scales::alpha("white", 0.5), color = "grey40", linewidth = 0.25),
        legend.background     = element_rect(fill = NA, color = NA))

# ---- Panel F: z scores, mortality in individual dogs vs effect of breed lifespan (data S11) ----
# x: z score of the mortality hazard ratio (panel D); y: z score of the effect of breed
# lifespan on Breed Trait Score (panel B). Circled = pFDR (combined) <= fdr_cut; coloured =
# circled and the same direction in both analyses (risk or protective). Labeled: f_lab_ph.
f_sizes  <- c("other" = 0.75,     "protective" = 1,            "risk" = 1)
f_colors <- c("other" = "gray40", "protective" = "#2166AC",    "risk" = "#B2182B")
f_labels <- c("other" = "Other traits", "protective" = "Protective candidate", "risk" = "Risk-associated candidate")

pd_F <- pdAll %>% filter(Effect == "lifespan", !is.na(exp_coef.cox)) %>%
  mutate(print_label = plot_label,
         group = factor(case_when(p_comb_fdr <= fdr_cut & z_lm < 0 & -z_cox < 0 ~ "risk",
                                  p_comb_fdr <= fdr_cut & z_lm > 0 & -z_cox > 0 ~ "protective",
                                  TRUE ~ "other"),
                        levels = c("risk", "protective", "other")),
         paper_phenotype_category = factor(paper_phenotype_category, levels = names(trait_shape)))
pd_F <- break_middle_label(pd_F, print_label)
stat_note("Fig. 5F, traits significant on the combined score (data S11): hazard ratio, breed lifespan effect, support score",
          pd_F %>% filter(p_comb_fdr <= fdr_cut) %>% select(plot_label, exp_coef.cox, beta_std.lm, support_score, p_comb_fdr))
# Main text: for each trait significant on the combined score, its direction, the
# breed-lifespan p (Breed Trait Score model) and mortality p/pFDR on their own, and the share
# of the combined score from the breed-lifespan effect, -z_lm / (-z_lm + z_cox) (breed_share, data S11)
stat_note(sprintf("Main text and Fig. 5F, combined score pFDR <= %s (data S11): direction, each analysis on its own, and the breed-lifespan share", fdr_cut),
  pd_F %>% filter(p_comb_fdr <= fdr_cut) %>%
    transmute(trait = plot_label, group, HR = signif(exp_coef.cox, 3), breed_lifespan_effect = signif(beta_std.lm, 3),
              p_breed_lifespan = signif(p.anova, 2), p_mortality = signif(p.cox, 2),
              pFDR_mortality = signif(p_adj_fdr.cox, 2),
              both_nominal = p.anova < p_nom & p.cox < p_nom,
              breed_share = round(breed_share, 2), p_comb_fdr = signif(p_comb_fdr, 2)) %>%
    arrange(group, desc(both_nominal), breed_share) %>% as.data.frame())

# Spearman correlation after removing the difference between trait types (shown on the plot,
# and the value reported in the text; large-sample p value, as for the text's other correlations)
f_cor <- cor.test(resid(lm(z_cox ~ paper_phenotype_category, data = pd_F)),
                  resid(lm(z_lm  ~ paper_phenotype_category, data = pd_F)), method = "spearman", exact = FALSE)
f_cor_str <- paste0("Spearman rho = ", round(f_cor$estimate, 2), ", ", fmt_p(f_cor$p.value))
stat_message(sprintf(paste0("Main text, supplementary text and Fig. 5F: breed lifespan effect vs mortality hazard ratio ",
                            "(data S11 z scores; models with the dog's own weight, as data S10), accounting for trait type: ",
                            "Spearman rho = %.2f, p = %s (n = %d traits)"),
                     f_cor$estimate, signif(f_cor$p.value, 2), nrow(pd_F)))

p_F <- ggplot(pd_F, aes(x = z_cox, y = z_lm)) +
  geom_smooth(method = "lm", se = TRUE, color = "#08306b", fill = "#c6dbef", linewidth = 0.25) +
  geom_point(aes(color = group, shape = paper_phenotype_category, size = group), alpha = 0.75) +
  geom_point(aes(color = group), shape = 21, size = 3, data = pd_F %>% filter(p_comb_fdr <= fdr_cut)) +   # circle: pFDR (combined) <= fdr_cut
  annotate("text", y = min(pd_F$z_lm), x = min(pd_F$z_cox), color = "black", hjust = 0, vjust = 0,
           label = f_cor_str, size = txt_mm) +   # lower left
  geom_text_repel(aes(label = print_label, color = group), data = pd_F %>% filter(phenotype %in% f_lab_ph),
                  segment.color = "black", force = 1.5, force_pull = 0, box.padding = 0.25,
                  segment.size = 0.25, point.padding = 0.15, size = repel_mm, lineheight = 0.8,
                  min.segment.length = 0, max.overlaps = 20,
                  show.legend = FALSE, seed = repel_seed) +   # labels out of the legend (no "a" in the keys)
  scale_color_manual(values = f_colors, labels = f_labels) +
  scale_shape_manual(values = trait_shape) +
  scale_size_manual(values = f_sizes, labels = f_labels) +
  scale_y_continuous("Effect of breed lifespan on Breed Trait Score (Z score)") +
  scale_x_continuous("Mortality hazard ratio in individual dogs (Z score; panel D)") +
  guides(color = guide_legend(title = NULL), shape = guide_legend(title = NULL), size = guide_legend(title = NULL)) +
  theme_cowplot(7) + theme_axis_text() +
  theme(
    axis.line            = element_line(linewidth = 0.25),
    axis.ticks           = element_line(linewidth = 0.5),
    plot.margin          = margin(t = 5, r = 5, l = 5, b = 5),
    panel.grid.major     = element_line(color = "grey80", linewidth = 0.2),
    legend.position      = c(0.98, 0.98),
    legend.justification = c("right", "top"),
    legend.text          = element_text(size = min_txt_pt),
    legend.key.size      = unit(0.15, "cm"),
    legend.key.spacing.y = unit(0.02, "cm"),
    legend.margin        = margin(1, 1, 1, 1),
    legend.box.background = element_rect(fill = "white", color = "grey50", linewidth = 0.2)
  )

# ---- Fig. S10C: as panel F, for both breed lifespan and breed weight ----
# z score of the effect of breed lifespan or breed weight on Breed Trait Score (x; data S11)
# vs z score of the mortality hazard ratio (y).
# Mortality z: Cox model without the dog's own weight, otherwise as data S10 and in all dogs of the
# mortality analysis (run.COX_ANCESTRY_ADJUSTED.R, section 1b), because adjusting for each dog's weight can absorb
# the association of weight-linked traits with death; the weight-adjusted version is in the
# Supplementary Text. One regression line per effect; Spearman rho after removing the
# difference between trait types, as panel F.
pd_S10C <- pdAll %>%
  group_by(phenotype) %>% mutate(z_cox = first(na.omit(z_cox))) %>% ungroup() %>%   # mortality z: one value per trait
  mutate(paper_phenotype_category = factor(paper_phenotype_category, levels = names(trait_shape))) %>%
  filter(!is.na(exp_coef.cox), !is.na(z_cox), !is.na(z_lm))
nowt_file <- file.path(cox_ancestry_dir, "cox_noweight.tsv")
if (!file.exists(nowt_file)) stop(nowt_file, " not found: run run.COX_ANCESTRY_ADJUSTED.R first.")
pd_S10C <- pd_S10C %>%
  left_join(read_tsv(nowt_file, show_col_types = FALSE) %>% select(phenotype, z_nowt), by = "phenotype") %>%
  mutate(z_cox = z_nowt) %>%
  filter(!is.na(z_cox))
s10c_cor <- pd_S10C %>% group_by(Effect_name) %>% group_modify(function(d, k) {
  ct <- stats_quiet(cor.test(resid(lm(z_cox ~ paper_phenotype_category, data = d)),
                 resid(lm(z_lm  ~ paper_phenotype_category, data = d)), method = "spearman", exact = FALSE))
  tibble(n = nrow(d), rho = unname(ct$estimate), p = ct$p.value)
}) %>% ungroup() %>%
  mutate(label = sprintf("Spearman ρ = %.2f, %s", rho, fmt_p(p)))
stat_note("Main text, Supplementary Text and fig. S10C: z score of mortality hazard ratio (Cox model without the dog's own weight, both panels) vs z score of the effect of breed lifespan / breed weight on Breed Trait Score (Spearman, trait type removed)",
          s10c_cor %>% select(Effect_name, n, rho, p) %>% mutate(rho = round(rho, 3), p = signif(p, 2)) %>% as.data.frame())
s10c_lab <- s10c_cor %>%   # lower left of each facet (x range differs between facets)
  left_join(pd_S10C %>% group_by(Effect_name) %>% summarise(x = min(z_lm)), by = "Effect_name") %>%
  mutate(y = min(pd_S10C$z_cox) - 0.9)   # below the lowest point, so the label does not cover data
# direction tags, inside the upper corners of each facet: low end of the breed characteristic (left), high end (right)
s10c_tag <- tibble(Effect_name = factor(c("breed lifespan", "breed lifespan", "breed weight", "breed weight"),
                                        levels = levels(pd_S10C$Effect_name)),
                   x     = c(-Inf, Inf, -Inf, Inf),
                   hjust = c(-0.08, 1.08, -0.08, 1.08),
                   label = c("shorter", "longer", "lighter", "heavier"))

p_S10_C <- ggplot(pd_S10C, aes(x = z_lm, y = z_cox, color = Effect_name, fill = Effect_name)) +
  geom_hline(yintercept = 0, color = "grey75", linewidth = 0.25) +
  geom_vline(xintercept = 0, color = "grey75", linewidth = 0.25) +
  geom_point(aes(shape = paper_phenotype_category), size = 0.8, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.4, alpha = 0.15) +
  geom_text(data = s10c_lab, aes(x = x, y = y, label = label), hjust = 0, vjust = 0,
            size = txt_mm, inherit.aes = FALSE, color = "grey20") +
  geom_text(data = s10c_tag, aes(x = x, y = Inf, label = label, hjust = hjust, color = Effect_name), vjust = 1.6,
            size = txt_mm, fontface = "italic", inherit.aes = FALSE) +
  facet_grid(. ~ Effect_name, scales = "free_x", space = "free_x",
             labeller = as_labeller(sentence_case)) +   # one panel per effect; x scaled to each range, panel width proportional to it
  scale_color_manual(name = NULL, values = effect_cols, guide = "none") +       # color = facet: no key needed
  scale_fill_manual(name = NULL, values = effect_cols, guide = "none") +
  scale_shape_manual(name = NULL, values = trait_shape, labels = function(x) gsub(" ", "\n", x)) +   # one word per line
  scale_x_continuous("Effect of breed characteristic on Breed Trait Score (Z score)") +
  scale_y_continuous("Mortality hazard ratio in individual dogs\n(Z score; not adjusted for weight)") +
  theme_point() +
  theme(legend.position       = c(0.995, 0.015),        # key inset, lower right of the breed weight facet
        legend.justification  = c("right", "bottom"),
        legend.direction      = "vertical",
        legend.key.spacing.y  = unit(0.05, "cm"),
        legend.text           = element_text(size = 6, lineheight = 0.85),
        legend.margin         = margin(1, 2, 1, 2),
        legend.background     = element_rect(fill = NA, color = NA),
        legend.box.background = element_blank(),        # transparent, no border: points behind the key stay visible
        legend.key            = element_rect(fill = NA, color = NA),
        strip.background      = element_blank(),
        strip.text            = element_text(size = 7, face = "bold", hjust = 0))

# ---- Dog vs human hazard ratios: statistics for the text ----
# Per analyte, z = (dog - human) / sqrt(SE_dog^2 + SE_human^2) tests whether the dog and human
# log hazard ratios differ (Benjamini-Hochberg FDR across analytes).
pd_S10 <- pd_E %>%
  left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, plot_label), by = "phenotype") %>%
  mutate(plot_label = coalesce(plot_label, phenotype),
         z      = (dog_b - hum_b) / sqrt(dog_se^2 + hum_se^2),
         p      = 2 * pnorm(-abs(z)),
         pFDR   = p.adjust(p, method = "BH"))
e_rho_p <- pchisq(2 * (e_prof(0) - e_fit$value), 1, lower.tail = FALSE)
cat(sprintf("\nDog vs human (Fig. 5E): %d clinical analytes; same direction %d/%d\n", nrow(pd_S10), sum(sign(pd_S10$dog_b) == sign(pd_S10$hum_b)), nrow(pd_S10)))
cat(sprintf("observed Pearson r = %.2f (95%% CI %.2f-%.2f, P = %.1e)\n", e_obs$estimate, e_obs$conf.int[1], e_obs$conf.int[2], e_obs$p.value))
cat(sprintf("noise-corrected rho = %.2f (95%% profile CI %.2f-%.2f, P = %.1e); true-effect slope human~dog = %.2f\n",
            e_rho, e_rho_ci[1], e_rho_ci[2], e_rho_p, e_slope))
cat(sprintf("share of between-trait variance that is noise: dog %.2f, human %.3f\n",
            mean(pd_S10$dog_se^2) / var(pd_S10$dog_b), mean(pd_S10$hum_se^2) / var(pd_S10$hum_b)))
cat(sprintf("traits differing at FDR < %s: %s\n", fdr_cut,
            paste(pd_S10$plot_label[pd_S10$pFDR < fdr_cut], collapse = ", ") %>% na_if("") %>% replace_na("none")))
print(pd_S10 %>% arrange(p) %>% transmute(plot_label, dog_HR = exp(dog_b), human_HR = exp(hum_b), z, p, pFDR) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 2))), n = Inf)

# ---- Fig. S10B: hazard ratio without vs with adjustment for breed ancestry, all blood traits ----
# Both models refitted for every trait on the same dogs by run.COX_ANCESTRY_ADJUSTED.R.
# Circles = traits associated with mortality (data S10); dashed diagonal = no change.
anc_cache <- file.path(cox_ancestry_dir, "cox_ancestry_all_traits.tsv")
if (!file.exists(anc_cache)) stop(anc_cache, " not found: run run.COX_ANCESTRY_ADJUSTED.R first.")
cox_anc <- read_tsv(anc_cache, show_col_types = FALSE) %>%
  mutate(paper_phenotype_category = factor(paper_phenotype_category, levels = names(trait_cols)))
anc_cor <- cor.test(cox_anc$hr_none, cox_anc$hr_both, method = "spearman", exact = FALSE)
cat(sprintf("\nFig. S10B: %d traits (%d associated with mortality, %s pFDR < %s); hazard ratio without vs with adjustment for breed ancestry\n",
            nrow(cox_anc), sum(cox_anc$s10_sig), refs[["s10"]], fdr_cut))
anc_string <- sprintf("Spearman ρ = %.2f (n = %d traits)", anc_cor$estimate, nrow(cox_anc))
anc_lims <- range(c(cox_anc$hr_none, cox_anc$hr_both)) * c(0.95, 1.05)   # same range on both axes

p_S10_B <- ggplot(cox_anc, aes(x = hr_none, y = hr_both)) +
  geom_vline(xintercept = 1, color = "grey60", linewidth = 0.2) +
  geom_hline(yintercept = 1, color = "grey60", linewidth = 0.2) +
  geom_abline(slope = 1, intercept = 0, color = "grey40", linetype = 2, linewidth = 0.25) +   # no change with adjustment
  geom_point(aes(color = paper_phenotype_category, shape = paper_phenotype_category), size = 1, alpha = 0.75) +
  geom_point(data = cox_anc %>% filter(s10_sig), shape = 21, size = 2.25, color = "grey20") +   # circle: associated with mortality
  annotate("text", label = anc_string, x = anc_lims[1], y = anc_lims[2], color = "grey20", size = txt_mm, hjust = -0.05, vjust = 1.5) +   # top left
  scale_color_manual(name = NULL, values = trait_cols) +
  scale_shape_manual(name = NULL, values = trait_shape) +
  scale_x_log10("Mortality hazard ratio (per SD)", breaks = hr_ticks, limits = anc_lims) +
  scale_y_log10("Mortality hazard ratio (per SD),\nadjusted for breed ancestry", breaks = hr_ticks, limits = anc_lims) +
  theme_point() +
  theme(legend.position       = c(0.98, 0.02),          # key inset, lower right
        legend.justification  = c("right", "bottom"),
        legend.direction      = "vertical",
        legend.key.spacing.y  = unit(0, "cm"),
        legend.margin         = margin(1, 2, 1, 2),
        legend.box.background = element_rect(fill = scales::alpha("white", 0.5), color = "grey40", linewidth = 0.25),
        legend.background     = element_rect(fill = NA, color = NA))

# ---- Fig. S10: combine and save ----
# A on top, full width; B (1/3 width) and C (two facets, 2/3 width) in a row below
row_S10 <- plot_grid(p_S10_B, p_S10_C, nrow = 1, label_size = sci_panel_pt, labels = c("B", "C"),
                     rel_widths = c(1, 2), align = "h", axis = "tb")
p_S10   <- plot_grid(p_S10_A, row_S10, ncol = 1, label_size = sci_panel_pt, labels = c("A", ""),
                     rel_heights = c(h_S10_top, h_S10_row))
ggsave(plot = p_S10, filename = outpdf_S10, width = sci_w_supp, height = h_S10_top + h_S10_row, device = cairo_pdf)   # cairo renders the Greek letter rho
ggsave(plot = p_S10, filename = outpng_S10, width = sci_w_supp, height = h_S10_top + h_S10_row, dpi = 300, bg = "white")
save_sci_svg(p_S10, outpdf_S10, width = sci_w_supp, height = h_S10_top + h_S10_row)

# ---- Fig. 5: combine and save ----
# Left column: A (two plots), D, E stacked with the same left and right panel edges.
# Right column: B and C above F.
# Heights: a reference row count (traits with pFDR <= fdr_cut for breed lifespan or breed
# weight, 0.1 in each) sets the reference height of D, (0.1 in x rows + 4.75) / 4, and of the
# whole figure (A and E relative to D). The left column is scaled by h_fig5_shrink; F keeps the
# height left under a B-C row of 0.1 in x rows, plus h_fig5_move taken from the B-C row.
n_rows_layout <- length(unique(c(life_ph, wt_ph)))
h_fig5_D0     <- (0.1 * n_rows_layout + 4.75) / 4
h_fig5_total0 <- h_fig5_D0 * (2 * h_fig5_AB + 1 + h_fig5_E)
h_fig5_F      <- h_fig5_total0 - 0.1 * n_rows_layout
h_fig5_D      <- h_fig5_D0 * h_fig5_shrink
h_fig5_total  <- h_fig5_D * (2 * h_fig5_AB + 1 + h_fig5_E)
h_fig5_BC     <- h_fig5_total - h_fig5_F
h_fig5_BC     <- h_fig5_BC - h_fig5_move
h_fig5_F      <- h_fig5_F + h_fig5_move
message(sprintf("Fig. 5 height %.2f in (reference %.2f); B-C row %.2f in (reference %.2f); F %.2f in",
                h_fig5_total, h_fig5_total0, h_fig5_BC, 0.1 * n_rows_layout, h_fig5_F))

col_left  <- plot_grid(p_A_weight, p_A_lifespan, p_D, p_E, ncol = 1, label_size = sci_panel_pt, labels = c("A", "", "D", "E"),
                       rel_heights = c(h_fig5_AB, h_fig5_AB, 1, h_fig5_E), align = "v", axis = "lr")
row_bc    <- plot_grid(p_B, p_C, nrow = 1, label_size = sci_panel_pt, labels = c("B", "C"), rel_widths = c(0.99, 0.73),   # B = trait names and panel
                       align = "none", axis = "tb")   # not aligned: aligning C's legend with B leaves white space above B
col_right <- plot_grid(row_bc, p_F, ncol = 1, label_size = sci_panel_pt, labels = c("", "F"), rel_heights = c(h_fig5_BC, h_fig5_F))
grid      <- plot_grid(col_left, col_right, nrow = 1, rel_widths = c(w_fig5_left, sci_w2 - w_fig5_left))

save_sci_figure(grid, outpdf, width = sci_w2, height = h_fig5_total)   # cairo_pdf (default) renders the Greek letter rho in panel E

stats_end()
