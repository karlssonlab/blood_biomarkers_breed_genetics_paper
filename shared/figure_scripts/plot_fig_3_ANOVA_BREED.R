# plot_fig_3_ANOVA_BREED.R
# Variance in blood traits explained by breed, age, sex and weight (ANOVA, data S5), and the
# dog-human comparisons; logs every number of the main-text section on these results.
#
# Produces: Fig. 3. A: variance explained by model term; B: stacked variance explained by every
#           significant term, one bar per blood trait; C: the ten plasma metabolites and ten clinical
#           analytes with the largest single-term variance explained; D: variance explained by breed
#           vs heritability; E: variance explained by weight with vs without breed in the model;
#           F: variance explained by age vs human mortality hazard ratio (NHANES).
#           Numbers in the main-text section on breed, age, sex and weight (stats log).
# Reads:    ../figure_input_data/DAP_supp_data.rds: data S2 (raw_S2_ALL_PHENOS incl. aging-clock
#           columns; raw_S2_HERITABILITY), data S5 (raw_S5_ANOVA incl. epsilon_sq), table S3
#           (raw_S3_NHANES, human mortality hazard ratios), table S6 (raw_S6_IGF1, GH/IGF-1 mouse models)
# Writes:   ../figures_pdf/fig_3_ANOVA_BREED.pdf, ../figures_png/fig_3_ANOVA_BREED.png,
#           ../figures_svg/fig_3_ANOVA_BREED.svg; ../figures_stats/plot_fig_3_ANOVA_BREED.stats.txt, .tests.tsv
# Run after: nothing (the epsilon_sq column of data S5 and table S3 are read from DAP_supp_data.rds;
#           make.data_S5_EFFECT_SIZES.R and make.table_S3_NHANES.R rebuild them).

library(tidyverse)
library(cowplot)   # multi-panel layout
library(ggrepel)   # non-overlapping labels
library(ggpubr)    # significance brackets (panel A)
library(emmeans)   # estimated marginal means and contrasts
source("util.cleaning.R")
stats_begin("plot_fig_3_ANOVA_BREED")

# ---- Settings ----
max_fdr     <- 0.05   # pFDR threshold for a significant model term
top_n       <- 10     # traits per group in panel C
igf_table   <- "table S6"   # name of the GH/IGF-1 mouse-model table in the stats log
outpdf      <- file.path(local_dir, "figures_pdf", "fig_3_ANOVA_BREED.pdf")
fig_w       <- 7.25   # figure width (in; Science two-column width)
fig_h       <- 4.5    # figure height (in)
fs_txt      <- 6      # pt: axis text, legends, labels
fs_axt      <- 7      # pt: axis titles
rbc_regex   <- "^krt_cbc_(rbc|hgb|hct|mcv|mch|mchc|rdw)(_|$)"   # red blood cell measures (clinical analytes)
x_max_bars  <- 0.42   # panel B x-axis end: room right of the longest bar (cystathionine) for its label
n_lab_F     <- 3      # panel F: analytes not in aging clocks with the most variance explained by age, logged
repel_seed  <- 1      # ggrepel label placement (panels D and E)

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (runs even if dat is already loaded)

# Clinical-analyte labels start with a capital letter, like the metabolite labels
raw_S2_ALL_PHENOS <- raw_S2_ALL_PHENOS %>%
  mutate(plot_label = if_else(paper_phenotype_category == "Clinical analytes",
                              paste0(toupper(substr(plot_label, 1, 1)), substring(plot_label, 2)), plot_label))

# ANOVA results for two models: with and without breed
anova_all_xbreed <- raw_S5_ANOVA %>% mutate(Effect = str_remove(Effect, " status")) %>%
  filter(model == "age + weight + sex status")
anova_all <- raw_S5_ANOVA %>% mutate(Effect = str_remove(Effect, " status")) %>%
  filter(model == "breed + age + weight + sex status")

# ---- Effect size ----
# Bias-adjusted variance explained (partial epsilon squared), (F - 1) DFn / (F DFn + DFd), from
# data S5 (epsilon_sq). Negative values are set to 0. Unadjusted eta squared is inflated when a
# term has many levels and few dogs per level: with no effect its expected value is about
# DFn / (DFn + DFd), ~0.18 for breed in blood traits but ~0.003 for age or weight. Epsilon
# squared removes that expectation. The column keeps the name ges.
ve_stat <- "ε²"   # epsilon squared, in axis titles
add_effect_size <- function(d) {
  d <- d %>% mutate(across(c(DFn, DFd, F), as.numeric))
  if (!"epsilon_sq" %in% names(d))
    stop("data S5 in DAP_supp_data.rds has no epsilon_sq column")
  eps <- as.numeric(d$epsilon_sq)
  eps_F <- with(d, (F - 1) * DFn / (F * DFn + DFd))
  if (max(abs(eps - eps_F), na.rm = TRUE) > 0.002)
    stop("epsilon_sq in data S5 does not match (F - 1) DFn / (F DFn + DFd)")
  d %>% mutate(ges = pmax(0, eps))
}
anova_all        <- add_effect_size(anova_all)
anova_all_xbreed <- add_effect_size(anova_all_xbreed)

# ---- Plot themes ----
# Text: 6 pt, 7 pt axis titles.
theme_box <- function() {
  theme_cowplot(7) + theme_axis_text() +
    theme(
      axis.line              = element_blank(),
      axis.ticks             = element_blank(),
      axis.text              = element_text(size = 6),
      axis.title.y           = element_text(size = 7),
      axis.title.x           = element_blank(),
      strip.text             = element_text(size = fs_txt, hjust = 0.5, vjust = 0, face = "bold",
                                            margin = margin(t = 2, b = 5), color = "black"),
      strip.background       = element_rect(fill = "white", color = NA),
      panel.grid.major.y     = element_line(color = "grey70", linewidth = 0.25),
      legend.position        = c(0.98, 0.98),
      legend.justification   = c("right", "top"),
      legend.text            = element_text(size = min_txt_pt),
      legend.title           = element_blank(),
      legend.key.size        = unit(0.2, "cm"),
      legend.margin          = margin(1, 1, 1, 1),
      legend.box.background  = element_rect(fill = "white", color = "grey50", linewidth = 0.2)
    )
}

theme_stacked <- function() {
  theme_box() %+replace%
    theme(
      plot.title           = element_text(size = fs_txt, face = "bold", hjust = 0),
      axis.ticks.x         = element_line(linewidth = 0.25),
      axis.line.x          = element_line(linewidth = 0.25),
      axis.title.y         = element_blank(),
      axis.title.x         = element_text(size = 7),
      axis.text.y          = element_text(size = 6, hjust = 1, vjust = 0.5, margin = margin(l = 2, r = 3)),
      strip.text           = element_text(size = fs_txt, face = "bold", hjust = 0.5, vjust = 0.5,
                                          margin = margin(l = 2, r = 3)),
      legend.position      = c(0.98, 0.02),
      legend.justification = c("right", "bottom"),
      legend.text          = element_text(size = min_txt_pt),
      legend.key.spacing.y = unit(0.05, "cm"),
      panel.grid.major.y   = element_blank(),
      panel.grid.major.x   = element_line(color = "grey80", linewidth = 0.2),
      plot.margin          = margin(t = 5, r = 5, l = 5, b = 0),
      legend.title         = element_text(size = min_txt_pt))
}

theme_scatter <- function() {
  theme_box() %+replace%
    theme(
      legend.position      = c(0.02, 0.98),
      legend.justification = c("left", "top"),
      axis.line.x          = element_line(color = "black", linewidth = 0.25),
      axis.ticks.x         = element_line(color = "black", linewidth = 0.25),
      axis.title.x         = element_text(size = 7),
      panel.grid.major.x   = element_line(color = "grey70", linewidth = 0.25),
      axis.line.y          = element_line(color = "black", linewidth = 0.25),
      axis.ticks.y         = element_line(color = "black", linewidth = 0.25),
      panel.grid.major.y   = element_line(color = "grey70", linewidth = 0.25),
      legend.text          = element_text(size = min_txt_pt),
      legend.title         = element_text(size = min_txt_pt))
}

# Axis limits: the set limit unless the data go beyond it (values outside the limits would
# otherwise be dropped from the plot)
lim_hi <- function(set, x, what) {
  m <- max(x, na.rm = TRUE)
  if (m > set) { message(what, ": data reach ", signif(m, 3), "; upper limit raised from ", set); m } else set
}
lim_lo <- function(set, x, what) {
  m <- min(x, na.rm = TRUE)
  if (m < set) { message(what, ": data reach ", signif(m, 3), "; lower limit lowered from ", set); m } else set
}

# ---- Analysis table: effect sizes with heritability ----
# Single-component GREML (constrained) heritability, as in Fig. 2: an estimate for every trait
her <- raw_S2_HERITABILITY %>% select(phenotype, GREML_constrained_heritability, GREML_constrained_stderr)
her <- her %>% filter(!is.na(GREML_constrained_heritability)) %>%
  rename(her = GREML_constrained_heritability, her_err = GREML_constrained_stderr)

aov <- raw_S2_ALL_PHENOS %>% select(phenotype, paper_phenotype_category, plot_label) %>%
  right_join(anova_all)
aov <- aov %>% select(phenotype, paper_phenotype_category, plot_label, Effect, ges, pFDR)
aov <- aov %>% left_join(her)

pd <- aov
pd$paper_phenotype_category <- factor(pd$paper_phenotype_category, levels = c("Plasma metabolites", "Clinical analytes"))
pd$Effect <- factor(pd$Effect, levels = c("breed", "age", "sex", "weight"))

# ---- Mixed model: variance explained by term, random intercept per trait (panel A brackets) ----
fit_ges <- lmer(ges ~ Effect + (1 | phenotype), data = pd)
emm_ges <- emmeans(fit_ges, ~ Effect)
contr_breed <- contrast(emm_ges, method = list(
  "breed vs age"    = c( 1, -1,  0,  0),
  "breed vs sex"    = c( 1,  0, -1,  0),
  "breed vs weight" = c( 1,  0,  0, -1)
))
cb_df <- as.data.frame(contr_breed)
stat_note("Fig. 3A: variance explained, breed vs each other term (contrasts of the mixed model; brackets)", cb_df)

# Long table of both models (with and without breed), used by panel E
df <- anova_all %>% select(-`p<.05`, -model) %>%
  drop_na() %>% mutate(model = "with_breed")
df_w_2models <- anova_all_xbreed %>% select(all_of(intersect(names(anova_all_xbreed), names(df)))) %>%
  mutate(model = "without_breed") %>% bind_rows(df)

# Brackets for breed vs each other term
y_max <- max(pd$ges, na.rm = TRUE)
stat_df <- cb_df %>%
  mutate(
    group1 = "breed",
    group2 = case_when(
      grepl("age", contrast)    ~ "age",
      grepl("sex", contrast)    ~ "sex",
      grepl("weight", contrast) ~ "weight"
    ),
    p          = p.value,
    label      = fmt_p(p),
    y.position = y_max + c(0.1, 0.06, 0.02)
  ) %>%
  select(group1, group2, p, label, y.position)

# ---- Panel A: variance explained by model term ----
p <- ggplot(pd, aes(x = Effect, y = ges))
p <- p + geom_boxplot(aes(fill = paper_phenotype_category, color = paper_phenotype_category),
                      outlier.size = 0.25, linewidth = 0.25, alpha = 0.25, outlier.alpha = 0.75,
                      width = 0.6, position = position_dodge(width = 0.7))
p <- p + stat_pvalue_manual(data = stat_df, label = "label",
                            bracket.size = 0.2, tip.length = 0.01, size = txt_mm)
p <- p + scale_x_discrete(expand = expansion(mult = c(0.04, 0.02)), labels = str_to_sentence)   # Breed, Age, ...
p <- p + scale_y_continuous(paste0("Variance explained (", ve_stat, ")"),
                            limits = c(0, lim_hi(0.45, c(pd$ges, stat_df$y.position), "Panel A")),
                            expand = expansion(mult = c(0.01, 0.05)))   # little space below 0: x labels sit close
p <- p + scale_color_manual(name = "Category", values = c(
  "Plasma metabolites" = "#2D8070", "Clinical analytes" = "#E66100"))   # dark colours for outlines
p <- p + scale_fill_manual(name = "Category", values = c(
  "Plasma metabolites" = "#66c2a5", "Clinical analytes" = "#f26c2a"))   # light colours for fills
p <- p + xlab("Model term")
p <- p + theme_box() + theme(
  axis.title.x = element_text(size = 7),                         # theme_box leaves it blank
  axis.text.x  = element_text(size = 6, margin = margin(t = 1)), # labels close to the axis
  axis.ticks.length.x = unit(0, "pt"))
p_A <- p
print(p_A)   # drawing it here sets the random-number state that fixes the ggrepel layout of the saved figure

# ---- Traits used in human aging clocks (data S2 columns aging_clock_AgingAI, aging_clock_PhenoAge) ----
if (!all(c("aging_clock_AgingAI", "aging_clock_PhenoAge") %in% names(raw_S2_ALL_PHENOS)))
  stop("table S2 has no aging-clock columns (aging_clock_AgingAI, aging_clock_PhenoAge)")
in_aging_models <- raw_S2_ALL_PHENOS %>% distinct(phenotype, .keep_all = TRUE) %>%
  transmute(phenotype, AgingAI = aging_clock_AgingAI, PhenoAge = aging_clock_PhenoAge) %>%   # non-empty = input to that clock
  pivot_longer(-phenotype)
in_aging_models <- in_aging_models %>% filter(!is.na(value), value != "", value != "FALSE") %>% select(-value)
in_aging_models <- in_aging_models %>% arrange(phenotype, name)
in_aging_models <- in_aging_models %>% group_by(phenotype) %>% summarize(models = paste(name, collapse = "; ")) %>%
  mutate(models = str_remove(models, "; others$"))

# ---- Mixed model: does the slope of variance explained on heritability differ by term? ----
fit_ges_her <- lmer(ges ~ her * Effect + (1 | phenotype), data = pd)
trends <- emtrends(fit_ges_her, ~ Effect, var = "her")
trends <- as.data.frame(summary(trends, infer = TRUE))
stat_note("Fig. 3D: slope of variance explained on heritability, per term (mixed model)", trends)
stat_tr   <- trends %>% filter(Effect == "breed")
stat_text <- paste0("slope = ", round(stat_tr$her.trend, 2))
stat_p_pm <- fmt_p_pm(stat_tr$p.value)   # plotmath: real superscripts (Unicode superscript digits 4-9 render badly)

# ---- Panel D: variance explained by breed vs heritability ----
pd <- aov %>% filter(Effect == "breed") %>% drop_na() %>% mutate(sig = if_else(pFDR <= max_fdr, TRUE, FALSE))

# Points: red = red blood cell measures (cited in the text), black = other traits with breed
# pFDR <= 0.05, grey = not significant; shape = trait type (triangle = plasma metabolite,
# circle = clinical analyte, as in Fig. 5)
rbc_col   <- "#B2182B"
sig_levels <- c("Red blood\ncell measure", "Breed pFDR ≤ 0.05", "Not significant")   # newline: narrow inset key
trait_shape <- c("Plasma metabolites" = 17, "Clinical analytes" = 16)
pd <- pd %>% mutate(rbc = str_detect(phenotype, rbc_regex),
                    sig_lab = factor(case_when(rbc ~ sig_levels[1], sig ~ sig_levels[2], TRUE ~ sig_levels[3]),
                                     levels = sig_levels),
                    trait_type = factor(paper_phenotype_category, levels = names(trait_shape)),
                    a_v = if_else(sig, 0.9, 0.4)) %>%   # transparency = significance, red points too
  arrange(desc(sig_lab))   # grey first, then black, red on top
stat_message("Fig. 3D red blood cell measures (breed pFDR <= 0.05?): ",
             paste0(pd$plot_label[pd$rbc], " (", pd$sig[pd$rbc], ")", collapse = ", "))
p <- ggplot(pd, aes(y = her, x = ges))
p <- p + geom_point(aes(color = sig_lab, size = sig_lab, alpha = a_v, shape = trait_type)) + scale_alpha_identity()
p <- p + scale_shape_manual(NULL, values = trait_shape, labels = function(x) str_replace(x, " ", "\n"))   # narrow key
p <- p + guides(color = guide_legend(order = 1, override.aes = list(alpha = 0.9)), size = guide_legend(order = 1),
                shape = guide_legend(order = 2, override.aes = list(size = 1, alpha = 0.75, color = "black")))
# The key shows only the red blood cell marker; black and pale grey are explained in the figure legend
key_levels <- sig_levels[1]
p <- p + scale_color_manual(NULL, values = setNames(c(rbc_col, "black", "grey30"), sig_levels), breaks = key_levels) +
  scale_size_manual(NULL, values = setNames(c(1.2, 1, 0.75), sig_levels), breaks = key_levels)
p <- p + annotate("text", label = stat_text, x = min(pd$ges), y = max(pd$her) * 1.1, size = txt_mm, vjust = 1, hjust = 0)
p <- p + annotate("text", label = stat_p_pm, x = min(pd$ges), y = max(pd$her) * 1.1 - 0.06, size = txt_mm,
                  vjust = 1, hjust = 0, parse = TRUE)   # second line, just under the slope
# orientation = "y": regress variance explained (x) on heritability (y), so the line shows the
# same dependence as the printed mixed-model slope. geom_smooth alpha only fades the ribbon, so
# the line colour carries the transparency.
p <- p + geom_smooth(method = "lm", orientation = "y", se = FALSE, linewidth = 0.4, color = scales::alpha("grey30", 0.6))
# Labels for the two most heritable traits, chosen by name for their hand-set positions: up and
# to the left of their points, clear of the slope text
lab_her <- pd %>% filter(phenotype %in% c("Cystathionine", "krt_cp_creatinine_value_ln_transformed")) %>%
  mutate(nx = if_else(phenotype == "Cystathionine", -0.035, -0.025),
         ny = if_else(phenotype == "Cystathionine",  0.02,  0.04))
stopifnot(nrow(lab_her) == 2)
p <- p + geom_text_repel(aes(label = plot_label), color = "black", lineheight = 0.9, segment.color = "grey40",
                         data = lab_her, hjust = 1, nudge_x = lab_her$nx, nudge_y = lab_her$ny, seed = repel_seed,
                         segment.size = 0.2, min.segment.length = 0, size = repel_mm)
p <- p + scale_y_continuous("Heritability", limits = c(min(pd$her), max(pd$her) * 1.1),
                            breaks = seq(0, 1, by = 0.25),
                            expand = expansion(mult = c(0.05, 0.02)))   # room for the slope and P value text
p <- p + scale_x_continuous(paste0("Variance explained by breed (", ve_stat, ")"),
                            breaks = seq(0, 0.4, by = 0.05),
                            expand = expansion(mult = c(0.05, 0.10)))   # room on the right for the inset key
p <- p + theme_scatter() + theme(plot.margin = margin(l = 10, r = 10, t = 5, b = 5))
p <- p + theme(panel.grid = element_blank(), panel.grid.major = element_blank(),     # no grid lines
               panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank())
p <- p + theme(legend.position = c(0.99, 0.035), legend.justification = c(1, 0),   # inset key, bottom right
               legend.key.size = unit(0.22, "cm"),
               legend.margin = margin(0, 0, 0, 0), legend.background = element_blank(),
               legend.spacing.y = unit(0.05, "cm"),   # red blood cell and trait-type keys, stacked
               legend.text = element_text(size = min_txt_pt, lineheight = 0.75),
               legend.box.background = element_rect(color = "grey30", fill = "white", linewidth = 0.25),
               legend.box.margin = margin(1, 2, 1, 1), legend.key = element_blank())
p_D <- p
print(p_D)   # drawing it here sets the random-number state that fixes the ggrepel layout of the saved figure

# ---- Panel E: variance explained by weight with and without breed in the model ----
df <- df_w_2models %>% filter(Effect == "weight") %>%
  select(phenotype, model, ges, pFDR) %>%
  pivot_wider(names_from = model, values_from = c(ges, pFDR), names_sep = "__")
df <- df %>% mutate(flagged = if_else(pFDR__without_breed <= max_fdr, "Sig. (-breed)", "Not sig. (-breed)"))
df <- df %>% left_join(raw_S2_ALL_PHENOS %>% select(phenotype, paper_phenotype_category, plot_label))
df <- df %>% mutate(sig = if_else(pFDR__with_breed <= max_fdr, "Sig. (+breed)", "Not sig. (+breed)"))
xlabel <- paste0("Variance explained by weight (−breed; ", ve_stat, ")")
ylabel <- paste0("Var. exp. by weight (", ve_stat, ")")
# Approximate pFDR = 0.05 thresholds on the variance-explained scale: midpoint between the
# largest non-significant and smallest significant weight effect in each model (trait sample
# sizes differ slightly; any overlap is reported).
sig_cut <- function(ges, p) {
  lo <- max(ges[p > max_fdr], na.rm = TRUE); hi <- min(ges[p <= max_fdr], na.rm = TRUE)
  message(sprintf("  largest non-sig ges = %.4f, smallest sig ges = %.4f%s", lo, hi,
                  if (lo > hi) " (overlap: threshold approximate)" else ""))
  mean(c(lo, hi))
}
message("Panel E thresholds, weight without breed:"); thr_x <- sig_cut(df$ges__without_breed, df$pFDR__without_breed)
message("Panel E thresholds, weight with breed:");    thr_y <- sig_cut(df$ges__with_breed,    df$pFDR__with_breed)
stat_message(sprintf("Fig. 3E dashed lines (approximate pFDR = %g on the variance-explained scale): %.4f without breed, %.4f with breed",
                     max_fdr, thr_x, thr_y))

p <- ggplot(df, aes(x = ges__without_breed, y = ges__with_breed))
p <- p + geom_vline(xintercept = thr_x, linetype = 2, color = "grey50", linewidth = 0.25)   # pFDR = 0.05 without breed
p <- p + geom_hline(yintercept = thr_y, linetype = 2, color = "grey50", linewidth = 0.25)   # pFDR = 0.05 with breed
# Styled like panel D. Colour: red = metabolites that differ in at least one mouse model with altered
# GH/IGF-1 signaling (direction higher, lower or conflicting); otherwise black = significant with
# breed in the model, dark grey = significant only without breed, light grey = not significant.
# Shape = trait type (triangle = plasma metabolite, circle = clinical analyte).
s6_dir_col <- grep("^Direction", names(raw_S6_IGF1), value = TRUE)
stopifnot(length(s6_dir_col) == 1, "Metabolite" %in% names(raw_S6_IGF1))
gh_ph <- raw_S6_IGF1 %>%
  filter(.data[[s6_dir_col]] %in% c("higher", "lower", "conflicting")) %>% pull(Metabolite) %>% unique()
stat_message(sprintf("Fig. 3E: %d GH/IGF-1-related metabolites (%s)", length(gh_ph), igf_table))
c_groups <- c("Growth hormone responsive", "sig. with breed", "sig. only without breed", "not sig.")
df <- df %>% mutate(gh = phenotype %in% gh_ph,
                    group = factor(case_when(gh                         ~ c_groups[1],
                                             sig == "Sig. (+breed)"     ~ c_groups[2],
                                             flagged == "Sig. (-breed)" ~ c_groups[3],
                                             TRUE                       ~ c_groups[4]), levels = c_groups),
                    trait_type = factor(paper_phenotype_category, levels = names(trait_shape)),
                    # transparency = significance of weight, red points too
                    a_v = case_when(sig == "Sig. (+breed)" ~ 0.9, flagged == "Sig. (-breed)" ~ 0.7, TRUE ~ 0.4))
stat_message(sprintf(paste("Fig. 3E growth hormone metabolites (%s): %d in table, %d plotted; weight pFDR <= 0.05",
                           "without breed: %d; with breed: %d"),
                     igf_table, length(gh_ph), sum(df$gh),
                     sum(df$gh & df$pFDR__without_breed <= max_fdr, na.rm = TRUE),
                     sum(df$gh & df$pFDR__with_breed <= max_fdr, na.rm = TRUE)))
stat_message("Fig. 3E growth hormone metabolites with weight pFDR <= 0.05 with breed: ",
             paste(df$plot_label[df$gh & df$pFDR__with_breed <= max_fdr], collapse = ", "))
creat_w <- df %>% filter(phenotype == "krt_cp_creatinine_value_ln_transformed")
stat_message(sprintf("Fig. 3E creatinine (clinical analyte), weight variance explained: %.4f without breed, %.4f with breed",
                     creat_w$ges__without_breed, creat_w$ges__with_breed))
p <- p + geom_point(data = df %>% arrange(desc(group)), aes(color = group, size = group, alpha = a_v, shape = trait_type)) +
  scale_alpha_identity()
p <- p + geom_text_repel(aes(label = plot_label), color = "black", lineheight = 0.9, segment.color = "grey40",
                         data = df %>% filter(sig == "Sig. (+breed)"), hjust = 0, vjust = 1, nudge_x = 0.005,
                         direction = "y", force = 4, segment.size = 0.2, min.segment.length = 0, max.overlaps = 50,
                         size = repel_mm, seed = repel_seed)
# Label clinical creatinine (largest weight effect without breed), left of the point and below
# the dashed line
creat <- df %>% filter(phenotype == "krt_cp_creatinine_value_ln_transformed") %>%
  mutate(ny = 0.018)
p <- p + geom_text_repel(aes(label = plot_label), color = "black", lineheight = 0.9, segment.color = "grey40",
                         data = creat, hjust = 1, nudge_x = -0.015, nudge_y = creat$ny, seed = repel_seed,
                         ylim = c(NA, thr_y - 0.004),
                         segment.size = 0.2, min.segment.length = 0, size = repel_mm)
# The key shows only the red marker and the shapes (greys explained in the figure legend), as in D
p <- p + scale_color_manual(values = setNames(c(rbc_col, "black", "grey40", "grey70"), c_groups), breaks = c_groups[1],
                            name = NULL)
p <- p + scale_size_manual(values = setNames(c(1.2, 1.1, 0.9, 0.6), c_groups), breaks = c_groups[1], name = NULL)
p <- p + scale_shape_manual(NULL, values = trait_shape)   # one-line labels
p <- p + guides(color = guide_legend(order = 1, override.aes = list(alpha = 0.9)), size = guide_legend(order = 1),
                shape = guide_legend(order = 2, override.aes = list(size = 1, alpha = 0.75, color = "black")))
p <- p + scale_x_continuous(xlabel, limits = c(0, lim_hi(0.15, df$ges__without_breed, "Panel E x")),
                            breaks = c(0, 0.05, 0.10, 0.15), expand = expansion(mult = c(0, 0)))
p <- p + scale_y_continuous(ylabel, limits = c(lim_lo(-0.005, df$ges__with_breed, "Panel E y"),
                                               lim_hi(0.08, df$ges__with_breed, "Panel E y")),
                            breaks = c(0, 0.05, 0.10, 0.15), expand = expansion(mult = c(0, 0.02)))
p <- p + theme_scatter() + theme(legend.title = element_blank(),
                                 panel.grid.major.x = element_blank(),   # no grid lines (theme_scatter sets
                                 panel.grid.major.y = element_blank(),   #  the x and y grid lines separately)
                                 # inset key, top left (theme_scatter position)
                                 legend.margin = margin(1, 2, 1, 1), legend.key.spacing.y = unit(1.5, "pt"),
                                 legend.spacing.y = unit(0, "pt"),
                                 plot.margin = margin(l = 10, r = 10, t = 5, b = 5))
p_E <- p
print(p_E)   # drawing it here sets the random-number state that fixes the ggrepel layout of the saved figure

# ---- Colours and axis ends of the stacked bars (panels B and C) ----
breed_col      <- "#3F3B82"   # deep indigo: breed is the largest share and the point of these panels
age_col_bar    <- "#CF4A3F"   # warm red: lighter than the breed blue and distinct from the sex pink
sex_col_bar    <- "#DDA9C6"
weight_col_bar <- "#F5B800"   # saturated yellow: weight has few, short bars, so it needs to stand out
# Panel B needs room at the right for its labels and key; panel C ends just past the longest bar
# of any blood trait
x_max_top10 <- aov %>% filter(pFDR <= max_fdr) %>% distinct(phenotype, Effect, ges) %>%
  group_by(phenotype) %>% summarise(t = sum(ges), .groups = "drop") %>% pull(t) %>% max() * 1.01
# Axis title of the stacked bars: they draw significant terms only, as the figure legend states
ve_sig_title <- paste0("Variance explained (", ve_stat, ")")

# ---- Panel C: top traits, stacked contributions of each term ----
# Traits ranked by the largest variance explained by any one significant term (only significant
# terms, pFDR <= 0.05, are drawn); top_n plasma metabolites over top_n clinical analytes.
rank_value <- function(d) {   # d: phenotype, Effect, ges (significant terms only)
  d %>% group_by(phenotype) %>% summarise(rank_val = max(ges), .groups = "drop")
}

# Significant trait-term pairs; shorter labels
df <- aov %>% select(-her, -her_err) %>% filter(pFDR <= max_fdr)
df <- df %>% mutate(
  plot_label = str_replace(plot_label, "corpuscular", "corp.") %>% str_replace("^Corpuscular", "Corp."),
  plot_label = str_replace(plot_label, "distribution", "dist.") %>% str_replace("^Distribution", "Dist."),
  plot_label = str_replace(plot_label, "relative", "rel.") %>% str_replace("^Relative", "Rel."),
  plot_label = str_replace(plot_label, "absolute", "abs.") %>% str_replace("^Absolute", "Abs."),
  plot_label = str_replace(plot_label, "transferase", "trans.") %>% str_replace("^Transferase", "Trans."))
df <- df %>% mutate(Effect = factor(Effect, levels = rev(c("breed", "weight", "age", "sex"))))

# Plasma metabolites: top_n by rank_value, with all significant terms of those traits
plot_in <- df %>% filter(paper_phenotype_category == "Plasma metabolites")
plot_in <- rank_value(plot_in %>% ungroup() %>% select(phenotype, Effect, ges) %>% distinct()) %>%
  mutate(top_rank = rank(-rank_val, ties.method = "first")) %>%
  filter(top_rank <= top_n) %>% select(phenotype, top_rank) %>%
  inner_join(plot_in)
stat_message("Fig. 3C plasma metabolites, ranked: ",
        paste(plot_in %>% distinct(plot_label, top_rank) %>% arrange(top_rank) %>% pull(plot_label),
              collapse = ", "))

# Clinical analytes: top_n by rank_value, with all significant terms of those traits
clin <- raw_S2_ALL_PHENOS %>% filter(paper_phenotype_category == "Clinical analytes") %>% distinct(phenotype)
top_clin <- rank_value(anova_all %>% filter(pFDR <= max_fdr, phenotype %in% clin$phenotype) %>%
                         select(phenotype, Effect, ges) %>% distinct()) %>%
  slice_max(rank_val, n = top_n, with_ties = FALSE)
inc <- top_clin %>% select(phenotype, rank_val)
stat_message("Fig. 3C clinical analytes, ranked: ", paste(inc$phenotype, collapse = ", "))
pd <- inc %>%
  inner_join(anova_all %>% filter(pFDR <= max_fdr) %>% select(phenotype, Effect, ges) %>% distinct(),
             by = "phenotype") %>%
  left_join(raw_S2_ALL_PHENOS %>% select(phenotype, plot_label) %>% distinct(), by = "phenotype") %>%
  mutate(Effect = factor(Effect, levels = rev(c("breed", "weight", "age", "sex"))))
ordered <- pd %>% distinct(plot_label, rank_val) %>% arrange(rank_val) %>% pull(plot_label)   # last = top
stopifnot(length(ordered) == n_distinct(pd$plot_label))

# One plot with the two groups as facets, so the bars have the same height in both and the x
# axis is drawn once; rank 1 at the top of each facet
pd_C <- bind_rows(
  plot_in %>% ungroup() %>%
    transmute(group = "Plasma metabolites", plot_label = as.character(plot_label),
              Effect = as.character(Effect), ges, rank = top_rank),
  pd %>% transmute(group = "Clinical analytes", plot_label = as.character(plot_label),
                   Effect = as.character(Effect), ges,
                   rank = match(as.character(plot_label), rev(as.character(ordered))))) %>%   # 1 = top
  mutate(group  = factor(group, levels = c("Plasma metabolites", "Clinical analytes")),
         Effect = factor(Effect, levels = rev(c("breed", "weight", "age", "sex"))))
lab_levels <- pd_C %>% distinct(group, plot_label, rank) %>% arrange(group, desc(rank)) %>% pull(plot_label)
stopifnot(!anyDuplicated(lab_levels))   # a label in both groups would merge rows
pd_C <- pd_C %>% mutate(plot_label = factor(plot_label, levels = lab_levels))
tot_C <- pd_C %>% group_by(group, plot_label) %>% summarise(t = sum(ges), .groups = "drop")

p <- ggplot(pd_C, aes(x = ges, y = plot_label, fill = Effect))
p <- p + geom_col(color = "grey30", linewidth = 0.2, width = 0.5, orientation = "y")
p <- p + facet_wrap(~ group, ncol = 1, scales = "free_y")   # free y: each group shows only its own traits
p <- p + scale_x_continuous(ve_sig_title, breaks = c(0, 0.1, 0.2, 0.3),
                            limits = c(0, lim_hi(x_max_top10, tot_C$t, "Panel C")),
                            expand = expansion(mult = c(0, 0)))
p <- p + scale_fill_manual("Model term",
                           values = c("age" = age_col_bar, "breed" = breed_col, "weight" = weight_col_bar,
                                      "sex" = sex_col_bar),
                           breaks = intersect(c("breed", "age", "sex", "weight"), as.character(unique(pd_C$Effect))),
                           labels = function(x) str_to_sentence(x))   # a function: named labels must match breaks
p <- p + theme_stacked() + theme(legend.position = "none",   # no key: colours as in panel B
                                 legend.title = element_text(size = 6, face = "bold"),
                                 legend.text = element_text(size = 6, lineheight = 0.9),
                                 legend.key.size = unit(0.22, "cm"), legend.spacing.y = unit(0.05, "cm"),
                                 legend.margin = margin(0, 0, 0, 0), legend.background = element_blank(),
                                 strip.background = element_blank(),
                                 strip.text = element_text(size = fs_axt, face = "bold", hjust = 0,
                                                           margin = margin(b = 2, t = 4)),
                                 axis.text.y = element_text(size = 6, hjust = 1, margin = margin(l = 2, r = 3)),
                                 plot.margin = margin(t = 5, r = 5, l = 5, b = 5))
p_C <- p

# ---- Panel B: variance explained by every significant term, one bar per blood trait ----
# Blood traits with at least one significant term (pFDR <= 0.05), grouped by trait type and
# ordered by total variance explained, largest at the top; no gaps and no trait labels. The
# number of traits in each group is in its label. Colours as in panel C.
pd_terms <- aov %>% select(phenotype, paper_phenotype_category, plot_label, Effect, ges, pFDR) %>% distinct() %>%
  filter(pFDR <= max_fdr) %>%
  group_by(phenotype) %>% mutate(total_ges = sum(ges)) %>%
  group_by(paper_phenotype_category) %>% mutate(n_traits = n_distinct(phenotype)) %>% ungroup() %>%
  mutate(group  = paste0(if_else(paper_phenotype_category == "Clinical analytes",   # two lines: this group is short
                                 str_replace(paper_phenotype_category, " ", "\n"), paper_phenotype_category),
                         " (", n_traits, ")"),
         Effect = factor(Effect, levels = rev(c("breed", "weight", "age", "sex"))))
pd_terms$group <- factor(pd_terms$group, levels = pd_terms %>% distinct(paper_phenotype_category, group) %>%
                           arrange(paper_phenotype_category != "Clinical analytes") %>% pull(group))   # clinical on top
stat_message("Fig. 3B: ", n_distinct(pd_terms$phenotype), " of ", n_distinct(aov$phenotype),
        " blood traits have at least one significant term (",
        paste(levels(pd_terms$group) %>% str_replace("\n", " "), collapse = "; "), ")")

pd_terms <- pd_terms %>% mutate(trait_ord = reorder(phenotype, total_ges))   # y order: largest total at the top
# Labels: the trait most influenced by each term across all blood traits (one per term), as
# "trait name" over "(term: X%)", joined to the end of its bar by a line. A name of several
# words has one word per line, which keeps the label narrow. A trait that is top for two terms
# gets one label naming both.
top_terms <- pd_terms %>% group_by(Effect) %>% slice_max(ges, n = 1, with_ties = FALSE) %>%
  group_by(group, trait_ord, plot_label, total_ges) %>%
  arrange(desc(Effect)) %>%                                   # breed, weight, age, sex
  summarise(terms = paste0("(", paste0(Effect, ": ", round(100 * ges), "%", collapse = "; "), ")"), .groups = "drop") %>%
  mutate(label = paste0(str_replace_all(plot_label, " ", "\n"), "\n", terms))   # one word per line, then the term
# Label positions. The x axis ends at x_max_bars, so a label cannot always sit level with a long
# bar. Each label goes on the first row, at or below its own bar, where it fits between the bars
# and the right edge, and a line joins it to the end of its bar.
label_gap     <- 0.02   # space between the bars and the start of a label (x units)
char_w_terms  <- 0.0047 * 6 / 5 * x_max_bars / 0.35   # approximate width of one 6 pt character (x units)
row_pt_terms  <- 1.4    # approximate height of one bar (pt); a line of 6 pt text is about 5.4 pt
rows_terms <- pd_terms %>% distinct(group, trait_ord, total_ges) %>%
  group_by(group) %>% arrange(desc(total_ges), .by_group = TRUE) %>% mutate(r = row_number()) %>% ungroup()   # r = 1: top
place_label_terms <- function(group, trait_ord, label, ...) {
  d  <- rows_terms[rows_terms$group == group, ]
  r0 <- d$r[d$trait_ord == trait_ord]
  lines <- str_split(label, "\n")[[1]]
  w  <- max(nchar(lines)) * char_w_terms
  # The label's first line is centred on its row, so the connecting line meets the middle of the
  # first letter, and the other lines hang below it
  n    <- length(lines)
  vj   <- 1 - 0.5 / n                                 # vjust that centres the first line on the row
  up   <- ceiling(0.5 * 5.4 / row_pt_terms)           # rows covered above the row
  down <- ceiling((n - 0.5) * 5.4 / row_pt_terms)     # rows covered below the row
  for (r in seq(max(r0, up + 1), max(r0, up + 1, nrow(d) - down))) {   # far enough from the top and bottom not to be cut off
    x <- max(d$total_ges[d$r >= r - up & d$r <= r + down]) + label_gap   # clear of every bar the label is level with
    if (x + w <= x_max_bars + 1e-9) return(tibble(y_text = d$trait_ord[d$r == r], x_text = x, vj = vj))
  }
  tibble(y_text = d$trait_ord[d$r == r0], x_text = x_max_bars - w, vj = vj)   # nowhere fits: right-aligned on its own row
}
top_terms <- bind_cols(top_terms, pmap_dfr(top_terms, place_label_terms))
stat_message("Fig. 3B labels: ", paste(str_replace_all(top_terms$label, "\n", " "), collapse = "; "))

p <- ggplot(pd_terms, aes(x = ges, y = trait_ord))
p <- p + geom_col(aes(fill = Effect), width = 1, orientation = "y", show.legend = TRUE)   # width 1: no gaps between bars
p <- p + geom_segment(data = top_terms, aes(x = total_ges + 0.003, xend = x_text - 0.004, y = trait_ord, yend = y_text),
                      inherit.aes = FALSE, linewidth = 0.2, color = "grey40")
p <- p + geom_text(data = top_terms, aes(x = x_text, y = y_text, label = label, vjust = vj), inherit.aes = FALSE,
                   hjust = 0, size = txt_mm, lineheight = 0.9)   # first line level with the end of the connecting line
p <- p + facet_grid(rows = vars(group), scales = "free_y", space = "free_y", switch = "y")
p <- p + scale_x_continuous(ve_sig_title, breaks = c(0, 0.1, 0.2, 0.3),   # same title and breaks as panel C
                            limits = c(0, lim_hi(x_max_bars, pd_terms$total_ges, "Panel B")),
                            expand = expansion(mult = c(0, 0)))   # no padding at either end
p <- p + scale_y_discrete(expand = expansion(add = 0))
p <- p + scale_fill_manual(values = c("age" = age_col_bar, "breed" = breed_col, "weight" = weight_col_bar,
                                      "sex" = sex_col_bar),
                           breaks = rev(c("breed", "weight", "age", "sex")), drop = FALSE,
                           labels = c(age = "Age", breed = "Breed", weight = "Weight", sex = "Sex"),
                           name = "Model\nterm")
p <- p + theme_stacked() + theme(
  axis.text.y        = element_blank(),                    # no trait labels
  axis.ticks.y       = element_blank(),
  axis.line.y        = element_line(linewidth = 0.25),
  strip.placement    = "outside",
  # axis-title size (7 pt): these labels act as the y axis title
  strip.text.y.left  = element_text(size = fs_axt, angle = 90, face = "plain", lineheight = 0.9,
                                    margin = margin(l = 2, r = 2)),
  panel.spacing.y    = unit(4, "pt"),
  legend.title       = element_text(size = min_txt_pt, face = "bold"),
  plot.margin        = margin(t = 5, r = 5, l = 10, b = 0))
p_B <- p

# ---- Panel F: variance explained by age in dogs vs the human mortality hazard ratio ----
# Human mortality hazard ratios: table S3 (make.table_S3_NHANES.R; survey-weighted Cox, model 2).
# For each trait the riskier tail is used: HR at the 5th or 95th percentile vs the median,
# whichever is larger. Traits without NHANES values are left out. All age effects are used,
# significant or not (negative values are 0).
if (!exists("raw_S3_NHANES"))
  stop("table S3 (raw_S3_NHANES) is not in DAP_supp_data.rds")
ci_part <- function(s, k) as.numeric(str_match(s, "^([0-9.]+) \\(([0-9.]+)-([0-9.]+)\\)")[, k + 1])   # k = 1: estimate
pd_human <- raw_S3_NHANES %>%
  select(phenotype, NHANES_riskier_tail, NHANES_HR_5th_vs_median, NHANES_HR_95th_vs_median) %>%
  distinct() %>% filter(!is.na(NHANES_riskier_tail)) %>%
  mutate(tail_str = if_else(str_detect(NHANES_riskier_tail, "^low"), NHANES_HR_5th_vs_median, NHANES_HR_95th_vs_median),
         HR = ci_part(tail_str, 1)) %>%
  select(phenotype, HR)
stopifnot(!anyNA(pd_human$HR))

pd_F <- anova_all %>% filter(Effect == "age") %>% select(phenotype, ges) %>% distinct() %>%
  inner_join(pd_human %>% select(phenotype, HR) %>% distinct(), by = "phenotype") %>%
  mutate(clock = if_else(phenotype %in% in_aging_models$phenotype, "In aging clock", "Not in clock"))   # short: narrow key
ct_F <- cor.test(pd_F$ges, pd_F$HR, method = "spearman", exact = FALSE)
stat_message(sprintf("Fig. 3F: %d clinical analytes; variance explained by age vs human hazard ratio, Spearman rho = %.2f, p = %.2g",
                nrow(pd_F), ct_F$estimate, ct_F$p.value))

p <- ggplot(pd_F, aes(x = ges, y = HR))
p <- p + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, color = "grey30")   # linear fit of log HR, under the points
p <- p + geom_point(aes(shape = clock), color = age_col_bar, size = 1, alpha = 0.75, stroke = 0.4)   # the age colour of panels B and C
p <- p + scale_shape_manual(name = NULL, values = c("In aging clock" = 16, "Not in clock" = 1))   # filled / open, as Fig. 5E
# Log (not labeled in the figure) the n_lab_F analytes not used in aging clocks with the most variance explained by age
lab_F <- pd_F %>% filter(clock == "Not in clock") %>% slice_max(ges, n = n_lab_F, with_ties = FALSE) %>%
  left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, plot_label), by = "phenotype")
stopifnot(nrow(lab_F) == n_lab_F, !anyNA(lab_F$plot_label))
stat_message("Fig. 3F, not in aging clocks, most variance explained by age: ",
             paste(sprintf("%s (%s = %.3f, human HR %.2f)", lab_F$plot_label, ve_stat, lab_F$ges, lab_F$HR), collapse = "; "))
p <- p + annotate("text", x = Inf, y = 1, hjust = 1.05, vjust = -0.4, size = txt_mm, lineheight = 0.9,
                  label = sprintf("ρ = %.2f\n%s", ct_F$estimate, fmt_p(ct_F$p.value)))
p <- p + scale_x_continuous(paste0("Var. explained by age (", ve_stat, ")"), breaks = c(0, 0.1),
                            expand = expansion(mult = c(0.05, 0.08)))
p <- p + scale_y_log10("Human hazard ratio", breaks = c(1, 1.5, 2),
                       limits = c(min(1, pd_F$HR), max(pd_F$HR) * 1.18),   # just enough room above the points for the key
                       expand = expansion(mult = c(0.02, 0)))
p <- p + theme_scatter() + theme(panel.grid = element_blank(), panel.grid.major = element_blank(),   # no grid lines, as D
                                 panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank(),
                                 # boxed key inside the panel, top left (theme_scatter), as in panel A
                                 legend.margin = margin(1, 2, 1, 1), legend.key.spacing.y = unit(1.5, "pt"),
                                 plot.margin = margin(t = 5, r = 5, l = 8, b = 0))
p_F <- p

# ---- Assemble and save ----
# Row 1: A, B and C. Their axis text and titles differ in height, so they are aligned to have
# the same space below the x axis line.
al_row1 <- align_plots(p_A, p_B, p_C, align = "h", axis = "b")
col_C <- plot_grid(al_row1[[3]], labels = "C", label_size = sci_panel_pt)   # one plot, two facets
row1 <- plot_grid(al_row1[[1]], al_row1[[2]], col_C, nrow = 1, ncol = 3, label_size = sci_panel_pt,
                  labels = c("A", "B", ""), rel_widths = c(0.616, 1.1, 0.936))
# Row 2: D, heritability; E, weight with and without breed; F, age and human mortality
row2 <- plot_grid(p_D, p_E, p_F, nrow = 1, labels = c("D", "E", "F"), rel_widths = c(1, 1, 0.8),
                  align = "h", axis = "tb", label_size = sci_panel_pt)
grid <- plot_grid(row1, row2, nrow = 2, label_size = sci_panel_pt, rel_heights = c(1, 0.7))
save_sci_figure(grid, outpdf, width = fig_w, height = fig_h)

# ---- Main-text statistics ----
# Every number in the main-text section on breed, age, sex and weight (the weight with and
# without breed numbers for creatinine and the growth hormone metabolites are logged at panel E)
ts_cat <- raw_S2_ALL_PHENOS %>% distinct(phenotype, paper_phenotype_category)
ts_w  <- anova_all %>% select(phenotype, Effect, ges, pFDR, num_dogs, num_breeds) %>% left_join(ts_cat, by = "phenotype")
ts_wo <- anova_all_xbreed %>% select(phenotype, Effect, ges, pFDR)
stat_message(sprintf("Main text: %d blood traits; up to %d dogs; %d to %d breeds",
                     n_distinct(ts_w$phenotype), max(ts_w$num_dogs, na.rm = TRUE),
                     min(ts_w$num_breeds, na.rm = TRUE), max(ts_w$num_breeds, na.rm = TRUE)))
stat_note("Main text: variance explained (%) by term, breed in the model; n_sig = pFDR <= 0.05",
          ts_w %>% group_by(Effect) %>%
            summarise(mean_pct = round(100 * mean(ges), 2), sd_pct = round(100 * sd(ges), 2),
                      n_sig = sum(pFDR <= max_fdr), pct_sig = round(100 * mean(pFDR <= max_fdr), 1),
                      max_pct = round(100 * max(ges), 1), max_trait = phenotype[which.max(ges)], .groups = "drop"))
stat_note("Main text: traits with a significant term (pFDR <= 0.05), breed NOT in the model",
          ts_wo %>% group_by(Effect) %>% summarise(n_sig = sum(pFDR <= max_fdr), .groups = "drop"))
# Age, sex and weight with vs without breed in the model: variance explained (%) across all traits,
# and the per-trait change (with minus without breed)
ts_ww <- bind_rows(ts_w %>% select(phenotype, Effect, ges, pFDR) %>% mutate(model = "with breed"),
                   ts_wo %>% mutate(model = "without breed")) %>%
  filter(Effect %in% c("age", "sex", "weight"))
stat_note("Main text: variance explained (%) by age, sex and weight, with and without breed in the model",
          ts_ww %>% group_by(Effect, model) %>%
            summarise(n_traits = n(), median_pct = round(100 * median(ges), 2), mean_pct = round(100 * mean(ges), 2),
                      max_pct = round(100 * max(ges), 1), max_trait = phenotype[which.max(ges)],
                      n_sig = sum(pFDR <= max_fdr), .groups = "drop") %>% as.data.frame())
stat_note("Main text: per-trait change in variance explained (% points, with minus without breed)",
          ts_ww %>% select(phenotype, Effect, model, ges) %>%
            pivot_wider(names_from = model, values_from = ges) %>%
            filter(!is.na(`with breed`), !is.na(`without breed`)) %>%
            mutate(diff = 100 * (`with breed` - `without breed`)) %>%
            group_by(Effect) %>%
            summarise(n_traits = n(), median_diff = round(median(diff), 2),
                      q25_diff = round(quantile(diff, 0.25), 2), q75_diff = round(quantile(diff, 0.75), 2),
                      .groups = "drop") %>% as.data.frame())
ts_wide <- ts_w %>% select(phenotype, paper_phenotype_category, Effect, ges, pFDR) %>%
  pivot_wider(names_from = Effect, values_from = c(ges, pFDR))
ts_bs <- ts_wide %>% filter(pFDR_breed <= max_fdr) %>%
  mutate(other_max = pmax(ges_age, ges_sex, ges_weight), ratio = ges_breed / other_max)
stat_message(sprintf(paste("Main text: %d breed-significant traits; breed explains more than every other term in %d;",
                           "median breed / largest other term = %.1f (%d traits with all other terms 0)"),
                     nrow(ts_bs), sum(ts_bs$ges_breed > ts_bs$other_max), median(ts_bs$ratio),
                     sum(ts_bs$other_max == 0)))
ts_wide <- ts_wide %>% mutate(breed_rank = rank(-ges_breed, ties.method = "min"))
stat_note("Main text: the two most heritable blood traits and their rank by variance explained by breed",
          her %>% inner_join(ts_wide %>% select(phenotype, ges_breed, breed_rank), by = "phenotype") %>%
            arrange(desc(her)) %>% head(2))
ts_clin <- her %>% inner_join(ts_wide, by = "phenotype") %>%
  filter(paper_phenotype_category == "Clinical analytes") %>% mutate(rbc = str_detect(phenotype, rbc_regex))
stat_message(sprintf("Main text: median heritability, red blood cell measures %.2f (n = %d) vs other clinical analytes %.2f (n = %d)",
                     median(ts_clin$her[ts_clin$rbc]), sum(ts_clin$rbc), median(ts_clin$her[!ts_clin$rbc]),
                     sum(!ts_clin$rbc)))
ts_clin10 <- ts_wide %>% filter(paper_phenotype_category == "Clinical analytes") %>%
  slice_max(ges_breed, n = top_n, with_ties = FALSE)
stat_message(sprintf("Main text: red blood cell measures among the %d clinical analytes with most variance explained by breed: %d (%s)",
                     top_n, sum(str_detect(ts_clin10$phenotype, rbc_regex)),
                     paste(ts_clin10$phenotype[str_detect(ts_clin10$phenotype, rbc_regex)], collapse = ", ")))
stat_message(sprintf("Main text: variance explained by breed (epsilon squared) in the %d clinical analytes with the most: %.3f to %.3f",
                     top_n, min(ts_clin10$ges_breed), max(ts_clin10$ges_breed)))
ts_clock <- ts_wide %>% filter(phenotype %in% in_aging_models$phenotype)
stat_message(sprintf("Main text: %d aging-clock analytes in the ANOVA; age pFDR <= 0.05 in %d",
                     nrow(ts_clock), sum(ts_clock$pFDR_age <= max_fdr)))
stat_message(sprintf(paste("Main text: %d clinical analytes with NHANES hazard ratios, %d of them aging-clock analytes;",
                           "age variance explained vs human HR, Spearman rho = %.2f, p = %.2g"),
                     nrow(pd_F), sum(pd_F$clock == "In aging clock"), ct_F$estimate, ct_F$p.value))

stats_end()
