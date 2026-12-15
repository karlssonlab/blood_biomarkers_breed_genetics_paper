# plot_fig_S8_BREED_SCORE_EFFECTS.R
# Breed Trait Scores against breed characteristics: amylase vs AMY2B copy number, succinate vs
# breed lifespan, and the effects of breed lifespan, breed weight and mortality for each trait.
#
# Produces: Fig. S8. A left: amylase Breed Trait Score vs breed AMY2B copy number;
#           A right: succinate breed effect vs breed lifespan (precision-weighted meta-regression);
#           B: effect of breed lifespan and breed weight on the Breed Trait Score (data S9);
#           C: mortality hazard ratio in individual dogs (data S10).
#           Rows of B-C: every trait with pFDR <= 0.05 in at least one of the Breed Trait Score
#           model or the meta-regression (breed lifespan or breed weight; data S9), the mortality
#           association (data S10), or the test combining mortality with breed lifespan (data S11).
#           Main-text numbers on AMY2B, succinate and the counts of significant traits (stats log).
# Reads:    ../figure_input_data/DAP_supp_data.rds (raw_S8_LMER, raw_S9_TRAIT_SCORE_LIFESPAN,
#           raw_S10_COX_HAZ, raw_S11_COMBINED, raw_S12_BREED_PHENOS, raw_S2_ALL_PHENOS)
# Writes:   ../figures_pdf|png|svg/fig_S8_BREED_SCORE_EFFECTS.*;
#           ../figures_stats/plot_fig_S8_BREED_SCORE_EFFECTS.stats.txt, .tests.tsv
# Run after: none in this folder (data S9 and S11 are read from DAP_supp_data.rds)

library(tidyverse)
library(cowplot)
library(ggrepel)   # breed labels, panel A
source("util.cleaning.R")
stats_begin("plot_fig_S8_BREED_SCORE_EFFECTS")

# ---- Settings ----
fdr_cut   <- 0.05   # pFDR threshold for significance (stars, row selection, red breeds)
p_nominal <- 0.05   # nominal p threshold (full vs faded color)
amy_ph    <- "krt_cp_amylase_value_ln_transformed"   # trait of panel A, left
succ_ph   <- "Succinate"                              # trait of panel A, right
repel_seed <- 1     # ggrepel label placement (panel A)
a_h       <- 1.9    # inches, panel A row
fig_w     <- 6      # inches, figure width
bc_h_base <- 0.6    # inches, panels B-C row: constant part (axis, strips)
bc_h_row  <- 0.08   # inches, panels B-C row: per trait row
outpdf <- file.path(local_dir, "figures_pdf", "fig_S8_BREED_SCORE_EFFECTS.pdf")
outpng <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (runs even if dat is already loaded)
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# ---- Colors and theme ----
effect_names <- tibble(Effect      = c("lifespan", "breed.weight.kg"),
                       Effect_name = c("breed lifespan", "breed weight"))
pal_effect <- c("breed lifespan" = "#882255", "breed weight" = "#B07800")
star_gap   <- 0.07   # x distance between the two stars in panel B
pal_hr     <- c("TRUE" = "black", "FALSE" = "grey60")   # black = nominally significant, as full color in B
red_sig    <- "#D7301F"   # breeds with a significant Breed Trait Score (panel A)

theme_rows <- function() {
  theme_cowplot(6) %+replace%
    theme(
      axis.ticks.y       = element_blank(),
      axis.ticks.x       = element_line(linewidth = 0.25),
      axis.line          = element_blank(),
      axis.text.y        = element_text(size = 5.5, hjust = 1),   # trait names (panel B)
      axis.text.x        = element_text(size = 6),
      axis.title.y       = element_blank(),
      axis.title.x       = element_text(size = 6),
      legend.position    = "none",
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.2),
      panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.4),
      panel.spacing.y    = unit(0.3, "lines"),
      strip.background   = element_rect(fill = "white", color = NA),
      strip.text.x       = element_text(size = 6, face = "bold", margin = margin(t = 0, b = 3)),
      strip.text.y       = element_blank()
    )
}

# ---- Data: breed effects (data S9) and mortality hazard ratios (data S10) per trait ----
pd <- raw_S9_TRAIT_SCORE_LIFESPAN %>%
  filter(model_used == "REML.t.val ~ breed.weight.kg + lifespan") %>%
  select(phenotype, Effect, p.anova, p_adj_fdr.anova, beta_std.lm, conf.low.lm, conf.high.lm,
         p_adj_fdr.meta) %>%
  drop_na() %>%
  inner_join(effect_names, by = "Effect") %>%
  mutate(sig_score = p_adj_fdr.anova <= fdr_cut,   # Breed Trait Score model
         sig_meta  = p_adj_fdr.meta  <= fdr_cut,   # precision-weighted meta-regression
         n_star    = case_when(sig_score & sig_meta ~ 2L, sig_score | sig_meta ~ 1L, TRUE ~ 0L))

cox <- raw_S10_COX_HAZ %>%
  transmute(phenotype,
            hr    = as.numeric(exp_coef),
            p.cox = as.numeric(Pr_z),
            p_fdr = as.numeric(p_adj_fdr))

# Rows: traits significant for breed lifespan (data S9), for mortality (data S10), in the
# combined test (data S11), or for breed weight (data S9)
sig_breed <- pd %>% filter(Effect == "lifespan", sig_score | sig_meta) %>% pull(phenotype) %>% unique()
sig_weight_only <- setdiff(pd %>% filter(Effect == "breed.weight.kg", sig_score | sig_meta) %>%
                             pull(phenotype) %>% unique(),
                           sig_breed)
sig_comb <- raw_S11_COMBINED %>% filter(Effect == "lifespan", as.numeric(p_comb_fdr) <= fdr_cut) %>%
  pull(phenotype) %>% unique()
rows <- pd %>% distinct(phenotype) %>%
  left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, .keep_all = TRUE) %>%
              select(phenotype, plot_label, paper_phenotype_category), by = "phenotype") %>%
  inner_join(cox, by = "phenotype") %>%
  filter(phenotype %in% sig_breed | p_fdr <= fdr_cut | phenotype %in% sig_comb |
           phenotype %in% sig_weight_only) %>%
  mutate(comb = phenotype %in% sig_comb) %>%
  mutate(category = factor(paper_phenotype_category, levels = c("Clinical analytes", "Plasma metabolites"))) %>%
  arrange(category, desc(str_to_lower(plot_label))) %>%   # rows run bottom to top: A at the top
  mutate(plot_label = factor(plot_label, levels = unique(plot_label)))

# Darker grid line above every 5th row within each category, counting up from the bottom.
# Numeric positions (rows of each free-y facet sit at 1, 2, ...): mapping the row labels
# here instead would reorder the rows.
grid5 <- rows %>% group_by(category) %>% mutate(k = row_number()) %>% ungroup() %>%
  filter(k %% 5 == 0) %>% select(category, k)
grid5_line <- function() geom_hline(data = grid5, aes(yintercept = k + 0.5),   # between rows k and k+1
                                    color = "grey70", linewidth = 0.25)

n_rows_sig <- function(effect, sig) {   # rows significant for one effect in one analysis
  sum(rows$phenotype %in% (pd %>% filter(Effect == effect, {{ sig }}) %>% pull(phenotype)))
}
cat("Main text and Fig. S8B-C rows:", nrow(rows), "traits (", sum(rows$category == "Clinical analytes"), "clinical analytes,",
    sum(rows$category == "Plasma metabolites"), "plasma metabolites)\n")
cat("  significant for breed lifespan in: Breed Trait Score model", n_rows_sig("lifespan", sig_score),
    "; meta-regression", n_rows_sig("lifespan", sig_meta),
    "; mortality", sum(rows$p_fdr <= fdr_cut), "; combined", sum(rows$comb), "\n")
cat("  significant for breed weight in: Breed Trait Score model", n_rows_sig("breed.weight.kg", sig_score),
    "; meta-regression", n_rows_sig("breed.weight.kg", sig_meta),
    "; either", n_rows_sig("breed.weight.kg", sig_score | sig_meta),
    "; for breed weight only (not for breed lifespan, mortality or the combined score):",
    length(setdiff(sig_weight_only, c(sig_comb, rows$phenotype[rows$p_fdr <= fdr_cut]))), "\n")
if (any(pd$sig_score & !pd$sig_meta))
  cat("  ", sum(pd$sig_score & !pd$sig_meta),
      "association(s) significant in the Breed Trait Score model but not in the meta-regression (one star)\n")

# ---- Panel B: standardized effect of breed lifespan and breed weight on the Breed Trait Score ----
# Two stars = pFDR <= 0.05 in the Breed Trait Score model and the meta-regression, one star = in
# one of them; full color = nominally significant in the Breed Trait Score model, faded = not.
d_B <- rows %>% select(phenotype, plot_label, category) %>%
  inner_join(pd, by = "phenotype") %>%
  mutate(Effect_name = factor(Effect_name, levels = c("breed lifespan", "breed weight")),
         sig.anova   = p.anova <= p_nominal)

p <- ggplot(d_B, aes(y = plot_label, x = beta_std.lm))
p <- p + geom_vline(xintercept = 0)
p <- p + grid5_line()
p <- p + geom_errorbar(aes(xmin = conf.low.lm, xmax = conf.high.lm, color = Effect_name, alpha = sig.anova),
                       width = 0.5, linewidth = 0.3)
p <- p + geom_point(aes(color = Effect_name, alpha = sig.anova), shape = 16, size = 0.8)
p <- p + geom_point(aes(x = conf.high.lm + 0.06), shape = 8, size = 0.5, color = "grey30",
                    data = d_B %>% filter(n_star >= 1))
p <- p + geom_point(aes(x = conf.high.lm + 0.06 + star_gap), shape = 8, size = 0.5, color = "grey30",
                    data = d_B %>% filter(n_star == 2))
p <- p + scale_color_manual(values = pal_effect)
p <- p + scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.4))
p <- p + scale_x_continuous("Effect of breed characteristic on Breed Trait Score", breaks = c(-1, 0, 1),
                            limits = c(min(c(-1.05, d_B$conf.low.lm), na.rm = TRUE),
                                       max(c(0.95, d_B$conf.high.lm), na.rm = TRUE) + 0.08 + star_gap))   # room for two stars
p <- p + facet_grid(category ~ Effect_name, scales = "free_y", space = "free_y",
                    labeller = as_labeller(sentence_case))
p <- p + theme_rows()
p_B <- p

# ---- Panel C: mortality hazard ratio (data S10) for the same rows ----
# 95% CI from the Cox coefficient and its p value; black = p <= 0.05, grey = not;
# star = data S10 pFDR <= 0.05.
d_C <- rows %>%
  mutate(se    = abs(log(hr)) / qnorm(p.cox / 2, lower.tail = FALSE),
         lo    = exp(log(hr) - qnorm(0.975) * se),
         hi    = exp(log(hr) + qnorm(0.975) * se),
         sig   = p_fdr <= fdr_cut,     # star
         nom   = p.cox <= p_nominal,   # black
         panel = "mortality")          # short title for the narrow panel

p <- ggplot(d_C, aes(y = plot_label, x = hr))
p <- p + geom_vline(xintercept = 1)
p <- p + grid5_line()
p <- p + geom_errorbar(aes(xmin = lo, xmax = hi, color = nom), width = 0.5, linewidth = 0.3)
p <- p + geom_point(aes(color = nom), shape = 16, size = 0.8)
p <- p + geom_point(aes(x = hi * 1.05), shape = 8, size = 0.5, color = "grey30", data = d_C %>% filter(sig))
p <- p + scale_color_manual(values = pal_hr)
p <- p + scale_x_log10("Mortality hazard ratio", breaks = c(0.7, 1, 1.4))
p <- p + facet_grid(category ~ panel, scales = "free_y", space = "free_y", labeller = as_labeller(sentence_case))
p <- p + theme_rows() + theme(
  axis.text.y  = element_blank(),
  strip.text.y = element_text(size = 6, face = "bold", angle = -90, margin = margin(l = 3))
)
p_C <- p

# ---- Panel A, left: amylase Breed Trait Score vs breed median AMY2B copy number ----
# Copy numbers from Arendt et al. 2016 (data S12), breeds with both values (village dogs
# excluded); the main-text statistics come from here. Red = breeds with a significant amylase
# Breed Trait Score (data S8); line = least-squares fit, for display; Spearman correlation printed.
# Breed names are standardized so that e.g. "chinese shar pei" and "shar-pei" match.
cnv <- raw_S12_BREED_PHENOS %>% standardize_breed_names(breed) %>%
  transmute(breed, copies = as.numeric(AMY2B_copies_Arendt_2016)) %>%
  filter(!is.na(copies)) %>% distinct(breed, .keep_all = TRUE)
d_amy <- raw_S8_LMER %>% filter(phenotype == amy_ph) %>%
  standardize_breed_names(breed) %>%
  filter(!str_detect(breed, "village"), !is.na(REML.t.val)) %>%
  transmute(breed, t = as.numeric(REML.t.val), fdr = as.numeric(ML.anova.p.adj_benjhoch_FDR)) %>%
  inner_join(cnv, by = "breed") %>%
  mutate(sig = !is.na(fdr) & fdr <= fdr_cut)
sp_amy <- cor.test(d_amy$copies, d_amy$t, method = "spearman", exact = FALSE)
amy_lab <- sprintf("Spearman ρ = %.2f, p = %s\n(%d breeds)", sp_amy$estimate, signif(sp_amy$p.value, 2),
                   nrow(d_amy))
stat_message("Main text and Fig. S8A (left): amylase Breed Trait Score vs AMY2B copy number: ", gsub("\n", " ", amy_lab),
             "; breeds with a significant amylase score: ", paste(d_amy$breed[d_amy$sig], collapse = ", "))
amy_label_breeds <- union(d_amy$breed[d_amy$sig], "siberian husky")   # significant breeds, and huskies (main text)
stat_note(paste("Main text: amylase Breed Trait Score of the breeds with a significant score, and Siberian",
                "huskies (AMY2B copies, Arendt et al. 2016)"),
          d_amy %>% filter(sig | breed == "siberian husky") %>%
            transmute(breed, copies, t = round(t, 2), pFDR = signif(fdr, 2)) %>% as.data.frame())
p <- ggplot(d_amy, aes(copies, t))
p <- p + geom_hline(yintercept = 0, color = "gray40", linewidth = 0.25, linetype = 2)
p <- p + geom_smooth(method = "lm", se = FALSE, color = red_sig, linewidth = 0.5, alpha = 0.6, formula = y ~ x)
p <- p + geom_point(aes(color = sig, shape = sig), alpha = 0.7, size = 1.3)
p <- p + geom_text_repel(aes(label = if_else(breed %in% amy_label_breeds, breed, "")), size = 5 / .pt,
                         color = "grey20", min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf,
                         seed = repel_seed)
p <- p + annotate("text", x = -Inf, y = Inf, label = amy_lab, hjust = -0.03, vjust = 1.3,
                  size = 6 / .pt, lineheight = 0.9, color = "grey30")
p <- p + scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = red_sig))
p <- p + scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 16))
p <- p + scale_x_continuous("AMY2B copy number (breed median)")
p <- p + scale_y_continuous("Amylase Breed Trait Score", expand = expansion(mult = c(0.05, 0.12)))   # room for the text
p <- p + theme_cowplot(7) + theme(
  axis.title       = element_text(size = 7),
  axis.text        = element_text(size = 6),
  axis.line        = element_line(linewidth = 0.25),
  axis.ticks       = element_line(linewidth = 0.5),
  panel.border     = element_rect(color = "grey60", fill = NA, linewidth = 0.25),
  legend.position  = "none",
  plot.margin      = margin(t = 5, r = 5, b = 5, l = 5)
)
p_A_amy <- p

# ---- Panel A, right: succinate breed effect vs breed lifespan ----
# The association with breed lifespan that only the precision-weighted meta-regression finds
# (data S9). y = breed effect (data S8 REML.effect) adjusted for breed weight (partial residual:
# effect - weight slope x weight_z); point area = precision (1/SE^2), the weight each breed gets;
# line = meta-regression lifespan slope. The meta-regression is refitted here for the partial
# residuals; the printed slope, CI and pFDR are from data S9.
bcov <- raw_S12_BREED_PHENOS %>% select(breed, breed.weight.kg, lifespan = median_age_death) %>% distinct() %>%
  standardize_breed_names(breed) %>% convert_yesno_to_logical()
d_succ <- standardize_breed_names(raw_S8_LMER, breed) %>% filter(phenotype == succ_ph) %>%
  select(breed, effect = REML.effect, se = REML.SD, fdr = ML.anova.p.adj_benjhoch_FDR) %>%
  inner_join(bcov, by = "breed") %>%
  mutate(across(c(effect, se, breed.weight.kg, lifespan, fdr), as.numeric)) %>%
  drop_na(effect, se, breed.weight.kg, lifespan) %>% filter(se > 0) %>%
  mutate(weight_z = as.numeric(scale(breed.weight.kg)), lifespan_z = as.numeric(scale(lifespan)),
         sig = !is.na(fdr) & fdr <= fdr_cut, prec = 1 / se^2)
mr_succ <- metafor::rma(yi = effect, sei = se, mods = ~ weight_z + lifespan_z, data = d_succ,
                        method = "REML", test = "knha", control = list(maxiter = 1000, stepadj = 0.5))
s9_succ <- raw_S9_TRAIT_SCORE_LIFESPAN %>% filter(phenotype == succ_ph, Effect == "lifespan") %>%
  distinct(slope.meta, conf.low.meta, conf.high.meta, p_adj_fdr.meta) %>% mutate(across(everything(), as.numeric))
stopifnot(nrow(s9_succ) == 1)
if (abs(mr_succ$beta[3, 1] - s9_succ$slope.meta) > 1e-3)
  warning("Succinate lifespan slope refitted here (", signif(mr_succ$beta[3, 1], 3),
          ") differs from data S9 (", signif(s9_succ$slope.meta, 3), ")")
d_succ <- d_succ %>% mutate(pr_life = effect - mr_succ$beta[2, 1] * weight_z)   # adjusted for breed weight
num <- function(x) sub("-", "−", sprintf("%.3f", x))   # true minus sign
succ_lab <- sprintf("Precision-weighted slope = %s per SD\n(95%% CI %s to %s; pFDR = %s)",
                    num(s9_succ$slope.meta), num(s9_succ$conf.low.meta), num(s9_succ$conf.high.meta),
                    signif(s9_succ$p_adj_fdr.meta, 2))
stat_message("Main text and Fig. S8A (right): succinate breed effect vs breed lifespan, ", nrow(d_succ), " breeds: ",
             gsub("\n", " ", succ_lab),
             "; breeds with a significant succinate score (labeled): ", paste(d_succ$breed[d_succ$sig], collapse = ", "))
b_life <- mr_succ$beta[3, 1]; sd_life <- sd(d_succ$lifespan); mean_life <- mean(d_succ$lifespan)
p <- ggplot(d_succ, aes(lifespan, pr_life))
p <- p + geom_hline(yintercept = mr_succ$beta[1, 1], color = "gray40", linewidth = 0.25, linetype = 2)
p <- p + geom_abline(slope = b_life / sd_life, intercept = mr_succ$beta[1, 1] - b_life * mean_life / sd_life,
                     color = red_sig, linewidth = 0.5, alpha = 0.6)
p <- p + geom_point(aes(size = prec, color = sig, shape = sig), alpha = 0.6)
p <- p + geom_text_repel(aes(label = if_else(sig, breed, "")), size = 5 / .pt, color = "grey20",
                         min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf, seed = repel_seed)
p <- p + annotate("text", x = -Inf, y = Inf, label = succ_lab, hjust = -0.03, vjust = 1.3,
                  size = 6 / .pt, lineheight = 0.9, color = "grey30")
p <- p + scale_size_area(max_size = 3, guide = "none")
p <- p + scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = red_sig))
p <- p + scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 16))
p <- p + scale_x_continuous("Breed median lifespan (years)")
p <- p + scale_y_continuous("Succinate breed effect,\nadjusted for breed weight",
                            expand = expansion(mult = c(0.05, 0.12)))
p <- p + theme_cowplot(7) + theme(
  axis.title       = element_text(size = 7),
  axis.text        = element_text(size = 6),
  axis.line        = element_line(linewidth = 0.25),
  axis.ticks       = element_line(linewidth = 0.5),
  panel.border     = element_rect(color = "grey60", fill = NA, linewidth = 0.25),
  legend.position  = "none",
  plot.margin      = margin(t = 5, r = 5, b = 5, l = 5)
)
p_A_succ <- p

# ---- Assemble and save ----
grid_bc <- plot_grid(p_B, p_C, nrow = 1, labels = c("B", "C"), label_size = 8,
                     rel_widths = c(1.6, 0.55), align = "h", axis = "tb")   # rows in B and C line up
top_a   <- plot_grid(p_A_amy, p_A_succ, nrow = 1, labels = c("A", ""), label_size = 8,
                     rel_widths = c(1, 1))   # the two plots of A, half the page width each
bc_h  <- bc_h_base + bc_h_row * nrow(rows)   # inches, panels B-C row
fig_h <- bc_h + a_h                   # inches
grid <- plot_grid(top_a, grid_bc, ncol = 1, rel_heights = c(a_h, bc_h))
ggsave(plot = grid, filename = outpdf, width = fig_w, height = fig_h, device = cairo_pdf)   # cairo_pdf draws the Greek rho
ggsave(plot = grid, filename = outpng, width = fig_w, height = fig_h, dpi = 300, bg = "white")
save_sci_svg(grid, outpdf, width = fig_w, height = fig_h)

stats_end()
