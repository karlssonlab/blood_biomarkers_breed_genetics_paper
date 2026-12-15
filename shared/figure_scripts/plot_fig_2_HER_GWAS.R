# plot_fig_2_HER_GWAS.R
# Heritability and GWAS of Dog Aging Project traits, plus the heritability and GWAS numbers
# quoted in the main text (stats log only).
#
# Produces: Fig. 2, panels A (heritability by trait category, permutation tests), B (region
#           -log10 p by trait category), C (share of dog GWAS regions overlapping a human GWAS
#           association, by p cutoff), D and E (Manhattan plots of threonine and cystathionine)
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S3, S4);
#           ../figure_input_data/gwas_results/{Threonine,Cystathionine}_N-936.manhattan_points.rds
# Writes:   ../figures_pdf|png|svg/fig_2_HER_GWAS.*;
#           ../figures_stats/plot_fig_2_HER_GWAS.stats.txt, .tests.tsv
# Sources:  plot_fig_2_panel_MANHATTAN.R (panels D and E)
# Run after: nothing in figure_scripts/ (data S4 is read from DAP_supp_data.rds)

library(tidyverse)
library(scales)
library(ggrepel)
library(cowplot)
library(lme4)
library(emmeans)

source("util.cleaning.R")
stats_begin("plot_fig_2_HER_GWAS")

# ---- Settings ----
# Heritability estimate used throughout: single-component constrained GREML; traits without
# it are dropped. The LD-stratified estimates (GREML_LDS_*) are missing for some traits (the
# count is in the stats log).
her_col     <- "GREML_constrained_heritability"
her_err_col <- "GREML_constrained_stderr"
n_perm      <- 100000                    # permutations per two-group test
perm_seed   <- 1                         # seed set before each permutation test
survey_ref  <- "Survey\nquestion\n(dog)" # panel A reference category: questions about the dog
gws_p       <- 5e-8                      # genome-wide significance
sug_p       <- 1e-6                      # suggestive threshold (y-axis floor of panel B)
cut_vals    <- c(1e-6, 5e-8, 1e-10, 1e-15, 1e-20)   # panel C: dog GWAS p cutoffs (x axis)
match_same    <- 2   # panel C: human trait match score <= this: same entity or directly related
match_related <- 3   # panel C: match score <= this: functionally related (scores 1 = same ... 5 = unrelated)
n_lab_survey  <- 2   # panel A: most heritable survey traits labelled
n_lab_blood   <- 10  # panel A: most heritable blood traits labelled
n_lab_gwas    <- 10  # panel B: strongest regions labelled (outside body weight)
repel_seed    <- 1   # ggrepel label layout
jitter_seed   <- 1   # panel B: horizontal jitter of the unlabelled points
h2_high     <- 0.5                       # main text: traits with heritability above this are counted
tab_h2      <- "data S2"                 # data tab names used in stats-log text
tab_regions <- "data S3"

outpdf <- file.path(local_dir, "figures_pdf", "fig_2_HER_GWAS.pdf")
# Panels D and E: SNP points of the threonine and cystathionine GWAS (extracted from the GCTA
# mlma output by manhattan_points() in plot_fig_2_panel_MANHATTAN.R)
manhattan_rds <- c(Threonine     = "../figure_input_data/gwas_results/Threonine_N-936.manhattan_points.rds",
                   Cystathionine = "../figure_input_data/gwas_results/Cystathionine_N-936.manhattan_points.rds")

# Panel A layout. The blood and survey boxplots are separate plots; to give their boxes the
# same printed width, both use the same box width in x units and the same number of inches
# per x unit (the panel widths are fixed when the figure is assembled).
her_box_width    <- 0.4            # box width, in x units (1 = distance between categories)
her_x_add_blood  <- c(1.3, 1.05)   # x units added left / right of the categories (left: room for trait labels)
her_x_add_survey <- c(0.45, 0.45)
her_in_per_unit  <- 0.45           # inches per x unit; lower if panel A is cut off, raise if labels collide

# Figure size: Science 2-column width (sci_w2), two rows: A B / C D E. Widths in inches.
fig2_w_row1  <- c(A_blood = 2.05, A_survey = 1.6, B = 3.6)   # sums to sci_w2
fig2_w_row2  <- c(C = 2.25, D = 2.5, E = 2.5)                # sums to sci_w2
fig2_h_row   <- c(2.5, 2.0)                                  # inches, row heights
fig2_row_gap <- 0.25                                         # inches between the rows

# Panels D-E: genes labelled on the Manhattan plots, at the midpoint of the gene. Coordinates:
# dog genome canFam4 (UU_Cfam_GSD_1.0, GCF_011100685.1; the build of the GWAS), from the UCSC
# Genome Browser canFam4 gene track named in source (Kent et al. 2002, Genome Res 12:996):
# refGene, RefSeq dog genes; xenoRefGene, RefSeq genes of other species aligned to the dog genome.
manhattan_genes <- tribble(
  ~panel,          ~gene,   ~chr, ~start_bp,  ~end_bp,   ~source,
  "Threonine",     "TDH",   25,   26697249,   26704926,  "xenoRefGene NM_001200429",
  "Cystathionine", "RSPO2", 13,   8824734,    8970302,   "xenoRefGene NM_001293141",
  "Cystathionine", "FGF5",  32,   35474935,   35494799,  "refGene NM_001048129"
) %>% mutate(bp = (start_bp + end_bp) / 2)

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (runs even if dat is already loaded)

# ---- Phenotype labels ----
# Label text and category names for the heritability and GWAS panels, and the sample-size
# range per category for the GWAS x-axis labels.
all_pheno <- raw_S2_ALL_PHENOS %>% mutate(phenotype = tolower(phenotype)) %>%
  select(phenotype, paper_phenotype_category, plot_label, sample_size) %>% distinct()

# Shorter phenotype labels
all_pheno <- all_pheno %>%
  mutate(plot_label = str_replace(plot_label, regex("^mean corpuscular", ignore_case = TRUE), "Corpuscular"))
all_pheno <- all_pheno %>% mutate(plot_label = str_replace(plot_label, " aminotransferase", " aminotransf."))

# Category names; survey vs blood trait ("Intermediate phenotype") grouping
all_pheno <- all_pheno %>%
  mutate(paper_phenotype_category = str_replace_all(paper_phenotype_category, " \\([A-Z][A-Z][A-Z]\\)", ""))
all_pheno <- all_pheno %>%
  mutate(survey_vs_blood = if_else(paper_phenotype_category == "Survey question",
                                   paper_phenotype_category, "Intermediate phenotype"))

# Line breaks in category labels
all_pheno <- all_pheno %>% mutate(pheno_cat_xlabel_her = str_replace_all(paper_phenotype_category, "\ ", "\n"))

# Survey questions about the owner, the environment or the dog
all_pheno <- all_pheno %>%
  mutate(pheno_cat_xlabel_her = if_else(str_detect(phenotype, "mdors"),
                                        paste0(pheno_cat_xlabel_her, "\n(owner)"), pheno_cat_xlabel_her))
all_pheno <- all_pheno %>%
  mutate(pheno_cat_xlabel_her = if_else(str_detect(phenotype, "^de\\_"),
                                        paste0(pheno_cat_xlabel_her, "\n(environment)"), pheno_cat_xlabel_her))
all_pheno <- all_pheno %>%
  mutate(pheno_cat_xlabel_her = if_else(pheno_cat_xlabel_her == "Survey\nquestion",
                                        paste0(pheno_cat_xlabel_her, "\n(dog)"), pheno_cat_xlabel_her))

all_pheno <- all_pheno %>%
  select(phenotype, plot_label, paper_phenotype_category, pheno_cat_xlabel_her, sample_size, survey_vs_blood) %>%
  distinct()

# GWAS x-axis labels (survey categories combined; body weight question separate)
all_pheno <- all_pheno %>% mutate(pheno_cat_xlabel_gwas = pheno_cat_xlabel_her)
all_pheno <- all_pheno %>%
  mutate(pheno_cat_xlabel_gwas = if_else(phenotype == "dd_weight_lbs", "Body\nweight",
                                         str_remove(pheno_cat_xlabel_gwas, "\\([a-z]+\\)")))
all_pheno <- all_pheno %>% mutate(pheno_cat_xlabel_gwas = str_remove(pheno_cat_xlabel_gwas, "\n\\(owner\\)"))
all_pheno <- all_pheno %>% mutate(pheno_cat_xlabel_gwas = str_remove(pheno_cat_xlabel_gwas, " \n\\(environment\\)"))
all_pheno <- all_pheno %>% mutate(pheno_cat_xlabel_gwas = str_trim(pheno_cat_xlabel_gwas))

# Sample-size range per GWAS label, added to the x-axis text
all_pheno <- all_pheno %>% group_by(pheno_cat_xlabel_gwas) %>%
  summarize(min_sample = min(sample_size), max_sample = max(sample_size)) %>%
  mutate(size_str = if_else(min_sample == max_sample, paste0("N=", comma(min_sample)),
                            paste0("N=", comma(min_sample), "-", comma(max_sample)))) %>%
  mutate(pheno_cat_xlabel_gwas_size = paste(pheno_cat_xlabel_gwas, size_str, sep = "\n")) %>%
  select(pheno_cat_xlabel_gwas, pheno_cat_xlabel_gwas_size) %>%
  mutate(pheno_cat_xlabel_gwas_size = str_replace_all(pheno_cat_xlabel_gwas_size, "Survey\nquestion",
                                                      "Other\nsurvey\ntraits")) %>%
  right_join(all_pheno)

# ---- GWAS regions ----
# One row per trait and region (data S3), numbered by region p value (uniqueID 1 = strongest)
unique_regions <- raw_S3_GWAS_REGIONS %>% mutate(phenotype = tolower(phenotype)) %>%
  select(CHR, region, region_P, phenotype, region_start, region_end) %>%
  distinct() %>% arrange(region_P, phenotype) %>% mutate(uniqueID = row_number())

# ---- Plot themes ----
theme_boxes <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(plot.title = element_text(size = min_txt_pt, hjust = 0, face = "bold", margin = margin(b = 5)),
          axis.title.y = element_text(angle = 90, size = 7),
          axis.title.x = element_blank(),
          axis.line.y = element_line(linewidth = 0.25),
          axis.ticks.y = element_line(linewidth = 0.25),
          axis.line.x = element_blank(),
          axis.text.x = element_text(size = 6, vjust = 1, margin = margin(t = 5), hjust = 0.5),
          axis.text.y = element_text(size = 6, margin = margin(2, 0, 0, 4), hjust = 1),
          panel.grid.major.y = element_line(linewidth = 0.25, color = "grey80"),
          axis.ticks.x = element_blank(),
          legend.position = "none",
          plot.margin = margin(t = 5, r = 5, b = 5, l = 5))
}

theme_line <- function() {
  theme_boxes() %+replace%
    theme(
      axis.text.x = element_text(size = 6, vjust = 1, margin = margin(t = 3, b = 5), hjust = 0.5, lineheight = 1),
      axis.line = element_line(linewidth = 0.25),
      legend.position = "top",
      legend.justification = c("left", "top"),
      legend.direction = "horizontal",
      legend.box.just = "left",
      legend.key.spacing.x = unit(0.1, "cm"),
      legend.key.spacing.y = unit(0.02, "cm"),
      legend.margin = margin(1, 1, 1, 1),
      legend.spacing = unit(0.15, "cm"),
      legend.text = element_text(size = 6, vjust = 0.5),
      legend.key.size = unit(0.15, "cm"),
      legend.title = element_blank(),
      legend.box.background = element_rect(color = "grey40", fill = NA, linewidth = 0.25),
      panel.grid.major = element_line(color = "grey80", linewidth = 0.2),
      plot.margin = margin(t = 3, r = 5, b = 0, l = 0)
    )
}

# ---- Heritability data and category order ----
# Estimates from the heritability table; labels and categories from all_pheno (joined by phenotype only)
her <- raw_S2_HERITABILITY %>% mutate(phenotype = tolower(phenotype)) %>%
  select(phenotype, all_of(c(her_col, her_err_col)), min_gwas_pvalue) %>%
  left_join(all_pheno, by = "phenotype")
her <- her %>% mutate(her = as.numeric(.data[[her_col]]), her_err = as.numeric(.data[[her_err_col]])) %>%
  select(phenotype, paper_phenotype_category, pheno_cat_xlabel_her, survey_vs_blood, plot_label, her, her_err,
         min_gwas_pvalue)
her <- her %>% filter(!is.na(her))

# Fix the width of a plot's panel (inches); returns a gtable for plot_grid
fix_panel_width <- function(p, width_in) {
  g <- ggplotGrob(p)
  g$widths[unique(g$layout$l[g$layout$name == "panel"])] <- unit(width_in, "in")
  g
}

# Permutation results kept in the session (perm_tbl, perm_blood, perm_blood_survey) are
# reused when the script is sourced again; they are dropped if the estimate has changed.
if (exists("perm_tbl") && !identical(attr(perm_tbl, "her_col"), her_col)) rm(perm_tbl)

# Categories ordered by median heritability (ties broken consistently)
ordered_xlabels <- her %>% group_by(paper_phenotype_category, pheno_cat_xlabel_her) %>%
  summarize(median = median(her)) %>% arrange(-median) %>% ungroup() %>% mutate(order = row_number())
ordered_xlabels <- ordered_xlabels %>%
  full_join(all_pheno %>% select(paper_phenotype_category, pheno_cat_xlabel_her, pheno_cat_xlabel_gwas) %>% distinct())
ordered_xlabels <- ordered_xlabels %>% ungroup() %>% arrange(order, pheno_cat_xlabel_gwas) %>%
  mutate(order = row_number())
ordered <- ordered_xlabels %>% arrange(order) %>% select(pheno_cat_xlabel_her) %>% distinct() %>%
  pull(pheno_cat_xlabel_her)

# Two-sided permutation test of the difference in median (or mean) between two groups: group
# labels shuffled B times; P = (number of permutations with |difference| >= observed
# |difference| + 1) / (B + 1)
perm_p_two_group <- function(y, g, ref, B = 100000, seed = 1, stat = c("median", "mean")) {
  stat <- match.arg(stat)
  set.seed(seed)

  g <- factor(g)
  y <- y[!is.na(y) & !is.na(g)]
  g <- g[!is.na(y) & !is.na(g)]

  y_ref <- y[g == ref]
  y_x   <- y[g != ref]

  stopifnot(length(y_ref) > 0, length(y_x) > 0)

  f_stat <- if (stat == "median") median else mean
  obs <- f_stat(y_ref) - f_stat(y_x)

  perm <- replicate(B, {
    g_perm <- sample(g, replace = FALSE)
    f_stat(y[g_perm == ref]) - f_stat(y[g_perm != ref])
  })

  p_perm <- (sum(abs(perm) >= abs(obs)) + 1) / (B + 1)

  list(p_perm = p_perm, delta = obs)
}
# P value label; a P value at the floor of the test is shown as <= 1/n_perm
perm_label <- function(p) if_else(p <= 1 / n_perm, fmt_p(p, rel = "≤"), fmt_p(p))

# ---- Panel A, survey traits: heritability by category ----
# Permutation p values against the questions about the dog
pd_her_survey <- her %>% filter(survey_vs_blood == "Survey question")
ordered_here <- ordered_xlabels %>% arrange(order) %>% select(pheno_cat_xlabel_her) %>%
  filter(pheno_cat_xlabel_her %in% pd_her_survey$pheno_cat_xlabel_her) %>% distinct() %>% pull(pheno_cat_xlabel_her)
pd_her_survey$pheno_cat_xlabel_her <- factor(pd_her_survey$pheno_cat_xlabel_her, levels = ordered_here)

# Label the most heritable survey traits
labelled_survey <- pd_her_survey %>% arrange(-her) %>% slice_head(n = n_lab_survey) %>%
  mutate(plot_label = str_replace(plot_label, " person", "\nperson"))

levels_x <- levels(factor(pd_her_survey$pheno_cat_xlabel_her))

if (!exists("perm_tbl")) {
  perm_tbl <- tibble(pheno_cat_xlabel_her = levels_x) %>%
    filter(pheno_cat_xlabel_her != survey_ref) %>%
    rowwise() %>%
    mutate(
      res = list(
        perm_p_two_group(
          y    = pd_her_survey$her[pd_her_survey$pheno_cat_xlabel_her %in% c(survey_ref, pheno_cat_xlabel_her)],
          g    = pd_her_survey$pheno_cat_xlabel_her[pd_her_survey$pheno_cat_xlabel_her %in% c(survey_ref, pheno_cat_xlabel_her)],
          ref  = survey_ref,
          B    = n_perm,
          seed = perm_seed,
          stat = "median"
        )
      ),
      p_perm = res$p_perm,
      delta  = res$delta
    ) %>%
    ungroup() %>%
    mutate(group1 = survey_ref, group2 = pheno_cat_xlabel_her)
}
perm_tbl <- perm_tbl %>% ungroup() %>% mutate(p_lab = perm_label(p_perm))
attr(perm_tbl, "her_col") <- her_col   # which estimate these p values are for
stat_note("Fig. 2A: survey categories vs questions about the dog, median h2SNP (two-sided permutation test)",
          as.data.frame(perm_tbl %>%
                          transmute(category = gsub("\n", " ", pheno_cat_xlabel_her),
                                    n = sapply(pheno_cat_xlabel_her,
                                               function(x) sum(pd_her_survey$pheno_cat_xlabel_her == x)),
                                    median = sapply(pheno_cat_xlabel_her,
                                                    function(x) median(pd_her_survey$her[pd_her_survey$pheno_cat_xlabel_her == x])),
                                    median_dog = median(pd_her_survey$her[pd_her_survey$pheno_cat_xlabel_her == survey_ref]),
                                    n_dog = sum(pd_her_survey$pheno_cat_xlabel_her == survey_ref),
                                    p_perm, p_lab)))

# x-axis labels with counts per category
xlabels <- pd_her_survey %>% group_by(pheno_cat_xlabel_her) %>% count()
xlabels <- xlabels %>% mutate(label_n = paste0(pheno_cat_xlabel_her, "\nN=", n)) %>%
  mutate(label_n = str_replace(label_n, "Survey\nquestion\n", "About\n")) %>%
  mutate(label_n = str_replace_all(label_n, "[\\(\\)]", ""))

# Bracket positions: numeric x of each category, evenly spaced heights above the highest
# point (body weight)
x_map <- tibble(pheno_cat_xlabel_her = levels_x, x = seq_along(levels_x))
ann <- perm_tbl %>%
  left_join(x_map %>% rename(group1 = pheno_cat_xlabel_her, x1 = x), by = "group1") %>%
  left_join(x_map %>% rename(group2 = pheno_cat_xlabel_her, x2 = x), by = "group2") %>%
  mutate(x_min = pmin(x1, x2), x_max = pmax(x1, x2))
ys <- seq(0.88, 0.94, length.out = nrow(ann))
ann <- ann %>% mutate(y = ys, x_mid = (x_min + x_max) / 2)

p <- ggplot(pd_her_survey, aes(x = pheno_cat_xlabel_her, y = her))
p <- p + geom_boxplot(fill = "#e78ac3", color = "#e78ac3", alpha = 0.25, width = her_box_width,
                      outlier.shape = NA, coef = 0)   # coef = 0: no whiskers
p <- p + geom_point(color = "grey30", shape = 20, size = 0.75, alpha = 0.4)
p <- p + geom_segment(data = ann, aes(x = x_min, xend = x_max, y = y, yend = y),
                      inherit.aes = FALSE, linewidth = 0.2, color = "grey30")
p <- p + geom_text(data = ann, aes(x = x_mid, y = y + 0.01, label = p_lab),
                   inherit.aes = FALSE, size = txt_mm, color = "grey20", vjust = 0)
p <- p + geom_text_repel(
  aes(label = plot_label),
  color = "#C51B7D", lineheight = 0.9, segment.color = "grey40",   # darker pink for text
  data = labelled_survey, hjust = 0, vjust = 1, nudge_x = 0.15, direction = "y",
  force = 2, segment.size = 0.25, min.segment.length = 0, max.overlaps = 50, size = repel_mm, seed = repel_seed
)
p <- p + ggtitle("Survey traits")
p <- p + scale_x_discrete("", labels = xlabels$label_n, breaks = xlabels$pheno_cat_xlabel_her,
                          expand = expansion(add = her_x_add_survey))
p <- p + scale_y_continuous(expression("Heritability (" * h[SNP]^2 * ")"), limits = c(0, 1.04),
                            breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0)))   # room above 1 for labels
p <- p + theme_boxes() +
  theme(
    legend.position = "none",
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.line.y = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 10)
  )
pbox_her_survey <- p
# Drawn once here (to the null graphics device under Rscript; see util.cleaning.R). ggrepel
# calls set.seed() when it draws; the panel B jitter has its own seed (jitter_seed).
print(pbox_her_survey)

# ---- Panel A, blood traits: heritability by category ----
pd_her_blood <- her %>% filter(paper_phenotype_category != "Survey question") %>% distinct()

# Label the most heritable blood traits
labelled_blood <- pd_her_blood %>% arrange(-her) %>% slice_head(n = n_lab_blood)
labelled_blood <- labelled_blood %>% mutate(plot_label = str_replace(plot_label, " ", "\n"))
labelled_blood <- labelled_blood %>% mutate(plot_label = str_replace(plot_label, "droxy", "droxy\n"))

# Line break after a hyphen that follows a word of four or more letters
# (Kynurenic-Acid, Cholesteryl-Sulfate), but not after short prefixes (L-Kynurenine)
labelled_blood <- labelled_blood %>% mutate(plot_label = str_replace(plot_label, "(?<=[A-Za-z]{4})-", "-\n"))

# Same category order as the survey panel
pd_her_blood$pheno_cat_xlabel_her <- factor(pd_her_blood$pheno_cat_xlabel_her, levels = ordered)

# x-axis labels with counts per category
xlabels <- pd_her_blood %>% group_by(pheno_cat_xlabel_her) %>% count()
xlabels <- xlabels %>% mutate(label_n = paste0(pheno_cat_xlabel_her, "\nN=", n))
stat_note("Fig. 2A: blood traits per category (x-axis N)", as.data.frame(xlabels))

p <- ggplot(pd_her_blood, aes(x = pheno_cat_xlabel_her, y = her))
p <- p + geom_boxplot(aes(fill = paper_phenotype_category, color = paper_phenotype_category), alpha = 0.25,
                      width = her_box_width, outlier.shape = NA, coef = 0)   # coef = 0: no whiskers
p <- p + geom_point(color = "grey30", shape = 20, size = 0.75, alpha = 0.4)
p <- p + ggtitle("Blood traits")

# Bracket: clinical analytes vs plasma metabolites, permutation test of the difference in medians
if (exists("perm_blood") && !identical(attr(perm_blood, "her_col"), her_col)) rm(perm_blood)
if (!exists("perm_blood")) {
  perm_blood <- perm_p_two_group(y = pd_her_blood$her, g = pd_her_blood$paper_phenotype_category,
                                 ref = "Clinical analytes", B = n_perm, seed = perm_seed, stat = "median")
  attr(perm_blood, "her_col") <- her_col
}
ann_blood <- tibble(x_min = 1, x_max = 2, x_mid = 1.5, y = 0.91, p_lab = perm_label(perm_blood$p_perm))
stat_message(sprintf("Fig. 2A: clinical analytes vs plasma metabolites: median h2SNP %.2f vs %.2f; permutation %s",
                     median(pd_her_blood$her[pd_her_blood$paper_phenotype_category == "Clinical analytes"]),
                     median(pd_her_blood$her[pd_her_blood$paper_phenotype_category == "Plasma metabolites"]),
                     ann_blood$p_lab))

# Main text: blood traits vs survey traits, difference in median h2SNP, two-sided permutation
# test of the trait labels. Traits are treated as exchangeable, although some are correlated.
if (exists("perm_blood_survey") && !identical(attr(perm_blood_survey, "her_col"), her_col)) rm(perm_blood_survey)
if (!exists("perm_blood_survey")) {
  perm_blood_survey <- perm_p_two_group(y = her$her, g = her$survey_vs_blood,
                                        ref = "Intermediate phenotype", B = n_perm, seed = perm_seed, stat = "median")
  attr(perm_blood_survey, "her_col") <- her_col
}
stat_note("Main text: blood vs survey traits, median h2SNP (two-sided permutation test of the difference in medians)",
          data.frame(estimate      = her_col,
                     n_blood       = sum(her$survey_vs_blood != "Survey question"),
                     n_survey      = sum(her$survey_vs_blood == "Survey question"),
                     median_blood  = median(her$her[her$survey_vs_blood != "Survey question"]),
                     median_survey = median(her$her[her$survey_vs_blood == "Survey question"]),
                     B             = n_perm,
                     p_perm        = perm_blood_survey$p_perm,
                     p_text        = perm_label(perm_blood_survey$p_perm)))
p <- p + geom_segment(data = ann_blood, aes(x = x_min, xend = x_max, y = y, yend = y),
                      inherit.aes = FALSE, linewidth = 0.2, color = "grey30")
p <- p + geom_text(data = ann_blood, aes(x = x_mid, y = y + 0.01, label = p_lab),
                   inherit.aes = FALSE, size = txt_mm, color = "grey20", vjust = 0)
# Trait labels: for the left-hand category, to the left of its box; for the right-hand
# category, to the right of its box, where they may run past the panel edge into the white
# space before the survey plot (clipping is off)
blood_levels <- levels(droplevels(pd_her_blood$pheno_cat_xlabel_her))
lab_left  <- labelled_blood %>% filter(pheno_cat_xlabel_her == blood_levels[1])
lab_right <- labelled_blood %>% filter(pheno_cat_xlabel_her != blood_levels[1])
p <- p + geom_text_repel(aes(label = plot_label, color = paper_phenotype_category), lineheight = 0.75,
                         segment.color = "grey40", data = lab_left, hjust = 1, vjust = 0.5, nudge_x = -0.3,
                         direction = "y", xlim = c(-Inf, 1 - her_box_width / 2 - 0.05),
                         force = 5, segment.size = 0.25, min.segment.length = 0, max.overlaps = 50, size = repel_mm, seed = repel_seed)
p <- p + geom_text_repel(aes(label = plot_label, color = paper_phenotype_category), lineheight = 0.75,
                         segment.color = "grey40", data = lab_right, hjust = 0, vjust = 0.5, nudge_x = 0.3,
                         direction = "y", xlim = c(length(blood_levels) + her_box_width / 2 + 0.05, Inf),
                         force = 5, segment.size = 0.25, min.segment.length = 0, max.overlaps = 50, size = repel_mm, seed = repel_seed)
p <- p + coord_cartesian(clip = "off")
p <- p + scale_y_continuous(expression("Heritability (" * h[SNP]^2 * ")"), limits = c(0, 1.04),
                            breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0)))   # same as survey panel
p <- p + scale_color_manual(values = c("Clinical analytes" = "#E66100",
                                       "Plasma metabolites" = "#2D8070"))   # dark colours: outlines and text
p <- p + scale_fill_manual(values = c("Clinical analytes" = "#f26c2a",
                                      "Plasma metabolites" = "#66c2a5"))    # light colours: fills
p <- p + scale_x_discrete("", labels = xlabels$label_n, breaks = xlabels$pheno_cat_xlabel_her,
                          expand = expansion(add = her_x_add_blood))
p <- p + theme_boxes() + theme(legend.position = "none")
pbox_her_blood <- p

# ---- GWAS association strength by trait group ----
# Linear mixed model of region -log10(p) on GWAS trait group (panel B categories) and
# log(sample size), with a random intercept per trait (a trait can have several regions);
# estimated marginal means per group and their pairwise contrasts (Benjamini-Hochberg
# adjusted). Traits without a region drop out. Results in the stats log (pairs() logs itself).
compare_types <- unique_regions %>% select(phenotype, region, region_P) %>% distinct()
compare_types <- all_pheno %>% select(phenotype, pheno_cat_xlabel_gwas_size, sample_size) %>%
  left_join(compare_types) %>%
  mutate(log10P = -log10(region_P))

fit_lmm <- lmer(log10P ~ pheno_cat_xlabel_gwas_size + log(sample_size) + (1 | phenotype), data = compare_types)
emm_lmm <- emmeans(fit_lmm, ~ pheno_cat_xlabel_gwas_size)
gwas_pairs <- pairs(emm_lmm, adjust = "BH")

# ---- Panel B: region -log10(p) by trait category ----
pd_gwas_sig <- unique_regions %>% select(uniqueID, region, region_P, phenotype) %>% distinct() %>%
  left_join(all_pheno %>% select(phenotype, plot_label, paper_phenotype_category, pheno_cat_xlabel_gwas))
pd_gwas_sig <- ordered_xlabels %>% select(pheno_cat_xlabel_gwas, paper_phenotype_category, order) %>%
  mutate(order = if_else(paper_phenotype_category == "Survey question", order + 0.5, order)) %>%
  select(-paper_phenotype_category) %>% group_by(pheno_cat_xlabel_gwas) %>% summarize(order = min(order)) %>%
  ungroup() %>% right_join(pd_gwas_sig)

# x positions and axis label text
xlabels <- pd_gwas_sig %>% select(order, pheno_cat_xlabel_gwas) %>% distinct()
xlabels <- xlabels %>%
  left_join(all_pheno %>% select(pheno_cat_xlabel_gwas, pheno_cat_xlabel_gwas_size) %>% distinct())
xlabels <- xlabels %>% mutate(label = pheno_cat_xlabel_gwas_size)

# Labels: the n_lab_gwas strongest regions outside the body weight category, plus the strongest
# region of a survey question other than body weight
labelled_gwas <- pd_gwas_sig %>% ungroup() %>% arrange(uniqueID) %>%
  filter(pheno_cat_xlabel_gwas != "Body\nweight") %>% slice_head(n = n_lab_gwas)
top_question <- pd_gwas_sig %>%
  filter(paper_phenotype_category == "Survey question" & phenotype != "dd_weight_lbs") %>%
  group_by(paper_phenotype_category) %>% summarize(region_P = min(region_P)) %>% inner_join(pd_gwas_sig)
top_question <- top_question %>% mutate(plot_label = str_replace_all(plot_label, "\n", " ")) %>%
  mutate(plot_label = str_replace(plot_label, "familiar ", "familiar\n")) %>%
  mutate(plot_label = str_replace_all(plot_label, "while ", "while\n")) %>%
  mutate(plot_label = str_replace_all(plot_label, " with a", "\nwith a"))

labelled_gwas <- labelled_gwas %>% bind_rows(top_question)

# Line breaks in selected labels
labelled_gwas <- labelled_gwas %>% mutate(plot_label = str_replace(plot_label, " ", "\n"))
labelled_gwas <- labelled_gwas %>% mutate(plot_label = str_replace(plot_label, "droxy", "droxy\n"))
labelled_gwas <- labelled_gwas %>% mutate(plot_label = str_replace(plot_label, "Acetic", "\nAcetic"))
labelled_gwas <- labelled_gwas %>% mutate(plot_label = str_replace(plot_label, "Lactate", "\nLactate"))

# Labelled points are drawn without jitter; the other points are jittered with jitter_seed.
pd_gwas_sig <- pd_gwas_sig %>%
  left_join(labelled_gwas %>% select(uniqueID, region, phenotype) %>% distinct() %>% mutate(labeled = TRUE)) %>%
  replace_na(list(labeled = FALSE))

# y-axis top, rounded up to a multiple of 10
y_top <- ceiling(max(-log10(pd_gwas_sig$region_P)) / 10) * 10

p <- ggplot(pd_gwas_sig, aes(x = order, y = -log10(region_P)))
p <- p + geom_jitter(aes(color = paper_phenotype_category), shape = 16, data = pd_gwas_sig %>% filter(!labeled),
                     size = 1, alpha = 0.5, position = position_jitter(width = 0.15, seed = jitter_seed))
p <- p + geom_point(aes(color = paper_phenotype_category), shape = 16, data = pd_gwas_sig %>% filter(labeled),
                    size = 1, alpha = 0.5)
p <- p + geom_hline(yintercept = -log10(gws_p), color = "grey50", linetype = 2, linewidth = 0.25)
p <- p + geom_text_repel(aes(label = plot_label, color = paste(paper_phenotype_category, "label")),
                         lineheight = 0.75,   # darker colours for text
                         segment.color = "grey40", data = labelled_gwas, hjust = 0, vjust = 0.5, nudge_x = 0.2,
                         direction = "y",
                         force = 5, segment.size = 0.25, min.segment.length = 0, max.overlaps = 50, size = repel_mm, seed = repel_seed)
p <- p + scale_y_continuous(expression("GWAS" ~ -log[10](p)),
                            limits = c(-log10(sug_p), y_top),
                            expand = expansion(mult = c(0.01, 0.05)),
                            breaks = c(0:4) * 20,
                            labels = c(0:4) * 20)
p <- p + scale_x_continuous("", breaks = xlabels$order, labels = xlabels$label, expand = expansion(mult = c(0.1, 0.2)))
p <- p + scale_color_manual(values = c("Clinical analytes" = "#f26c2a", "Plasma metabolites" = "#66c2a5",
                                       "Survey question" = "#e78ac3",
                                       # text labels in a darker shade of each colour
                                       "Clinical analytes label" = "#E66100", "Plasma metabolites label" = "#2D8070",
                                       "Survey question label" = "#C51B7D"))
p <- p + theme_boxes()
ppoint_gwas <- p
# Drawn once here, as for the survey panel (to the null graphics device under Rscript).
print(ppoint_gwas)

# ---- Panel C: dog GWAS regions overlapping a human GWAS association ----
# Share of regions by p value cutoff and match type
cutoffs <- tibble(cut = cut_vals) %>%
  arrange(desc(cut)) %>%
  mutate(
    order = row_number(),
    label_key = paste0("<", format(cut, scientific = TRUE))   # key for joins and factor levels
  )

# Dog regions lifted over to the human genome (all panel C counts and denominators)
overlap <- raw_S4_GWAS_OVERLAP %>% filter(lifted_over)

# Overlaps at two match thresholds: score <= match_same (same entity or directly related) and
# <= match_related (functionally related, which includes the first)
pd <- overlap %>%
  filter(overlap_human_peak, !is.na(match_score), match_score <= match_same) %>%
  mutate(match_type = "same entity or directly related")

pd <- overlap %>%
  filter(overlap_human_peak, !is.na(match_score), match_score <= match_related) %>%
  mutate(match_type = "functionally related") %>%
  bind_rows(pd)

# one row per region (data S4 has extra rows for tied human traits)
pd <- pd %>% select(phenotype, region, region_P, match_type) %>% distinct()

# Regions overlapped at each cutoff, by match type
pd <- crossing(pd, cutoffs) %>%
  filter(region_P <= cut) %>%
  group_by(match_type, label_key, cut) %>%
  count()

# Denominators at each cutoff: regions and traits
tots <- crossing(overlap %>% select(phenotype, region, region_P) %>% distinct(), cutoffs) %>%
  filter(region_P <= cut) %>%
  group_by(label_key, cut) %>%
  count() %>%
  rename(nregions = n)

tots <- crossing(overlap %>% select(phenotype, region_P) %>% distinct(), cutoffs) %>%
  filter(region_P <= cut) %>%
  select(-region_P) %>%
  distinct() %>%
  group_by(label_key, cut) %>%
  count() %>%
  rename(ntraits = n) %>%
  full_join(tots, by = c("label_key", "cut"))

pd <- pd %>%
  left_join(tots, by = c("label_key", "cut")) %>%
  mutate(frac = n / nregions)
stat_note("Fig. 2C: dog regions overlapping a human GWAS association, by dog p cutoff and match threshold",
          as.data.frame(pd))

# x-axis order: largest p cutoff on the left
label_levels <- cutoffs %>% arrange(order) %>% pull(label_key)
pd$label_key <- factor(pd$label_key, levels = label_levels)

# x-axis labels as plotmath: < 10^-6, < 5 x 10^-8, ...
xlabels <- cutoffs %>%
  mutate(
    xlabel = purrr::map(cut, function(x) {
      exp10 <- as.integer(floor(log10(x)))
      coeff <- x / 10^exp10
      if (abs(coeff - 1) < 1e-12) {
        bquote("<" * 10^.(exp10))
      } else {
        bquote("<" * .(coeff) %*% 10^.(exp10))   # "×", not the letter x
      }
    })
  )

# Denominators shown in the panel
annot <- cutoffs %>%
  left_join(
    pd %>%
      ungroup() %>%
      select(label_key, nregions, ntraits) %>%
      distinct(),
    by = "label_key"
  ) %>%
  mutate(
    y = 0.02,
    ann_label = paste0("N=", nregions, "\n", ntraits, " traits")
  )

p <- ggplot(pd, aes(x = label_key, y = frac)) +
  geom_line(aes(linetype = match_type, group = match_type, color = match_type), linewidth = 0.3)
p <- p + geom_point(aes(shape = match_type, color = match_type), size = 1.25)
p <- p + geom_text(
  data = annot,
  aes(x = label_key, y = y, label = ann_label),
  inherit.aes = FALSE,
  size = txt_mm,
  vjust = 0, hjust = 0.5,
  lineheight = 0.9
)
p <- p + scale_y_continuous(
  "Overlap with human GWAS (%)",
  limits = c(0, 1),
  breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1),
  labels = c("0%", "20%", "40%", "60%", "80%", "100%"),
  expand = expansion(mult = c(0, 0.02))
)
p <- p + scale_x_discrete(
  "Dog GWAS p cutoff",
  breaks = cutoffs$label_key,
  labels = xlabels$xlabel,
  expand = expansion(mult = c(0.14, 0.1))   # extra room on the left for the N / trait-count label
)
p <- p + scale_color_manual(
  labels = sentence_case,
  values = c(
    "functionally related" = "grey40",
    "same entity or directly related" = "#D7301F"
  ),
  guide = guide_legend(nrow = 2, byrow = TRUE)
)
p <- p + scale_shape_manual(
  labels = sentence_case,
  values = c(
    "functionally related" = 17,
    "same entity or directly related" = 16
  ),
  guide = guide_legend(nrow = 2, byrow = TRUE)
)
p <- p + scale_linetype_manual(
  labels = sentence_case,
  values = c(
    "functionally related" = 1,
    "same entity or directly related" = 1
  ),
  guide = guide_legend(nrow = 2, byrow = TRUE)
)
p <- p + theme_line()
p_overlap <- p

# Main text: does overlap with a human association fall as the dog evidence weakens?
# The panel's cutoffs are nested (each includes the stronger ones), so the trend is tested on
# individual dog regions instead: logistic regression of overlap (yes/no) on -log10(region p),
# for all lifted-over regions at the panel's loosest cutoff, one test per match threshold.
# Regions of the same trait are not independent, so a model with a random intercept per trait
# is also fitted (sensitivity check).
reg_ov <- overlap %>% filter(region_P <= max(cut_vals)) %>%
  group_by(phenotype, region) %>%
  summarize(region_P = min(region_P),
            ov_2 = any(overlap_human_peak & !is.na(match_score) & match_score <= match_same),
            ov_3 = any(overlap_human_peak & !is.na(match_score) & match_score <= match_related),
            .groups = "drop") %>%
  mutate(logp = -log10(region_P))
trend_test <- function(y, label) {
  fit  <- glm(reg_ov[[y]] ~ logp, family = binomial, data = reg_ov)
  fitm <- tryCatch(glmer(reg_ov[[y]] ~ scale(logp) + (1 | phenotype), family = binomial, data = reg_ov),
                   error = function(e) NULL)
  co <- summary(fit)$coefficients["logp", ]
  data.frame(match = label, n_regions = nrow(reg_ov), n_overlap = sum(reg_ov[[y]]),
             OR_per_log10P = exp(co[["Estimate"]]), p = co[["Pr(>|z|)"]],
             p_random_trait = if (is.null(fitm)) NA else summary(fitm)$coefficients[2, "Pr(>|z|)"])
}
stat_note(paste0("Fig. 2C / main text: overlap with a human association vs strength of the dog association ",
                 "(logistic regression per region; P <= 1e-6)"),
          bind_rows(trend_test("ov_2", "same entity or directly related"),
                    trend_test("ov_3", "functionally related")))

# ---- Statistics for the text: heritability vs GWAS associations ----
# Do more heritable traits have stronger and more numerous associations? Spearman correlations
# (rank-based, so body weight and other extreme traits do not dominate):
#   (1) heritability vs strength of the top association (-log10 p);
#   (2) heritability vs number of genome-wide significant associations (data S3; 0 if none).
# Blood and survey traits differ in both heritability and sample size (blood-trait samples are
# far smaller), so each is also tested within blood traits and within survey traits, where
# sample size is similar, and with trait type removed from both variables (partial correlation).
her_gwas <- her %>% select(phenotype, paper_phenotype_category, her, best_p = min_gwas_pvalue) %>% distinct()
n_gws <- raw_S3_GWAS_REGIONS %>% mutate(phenotype = tolower(phenotype), region_P = as.numeric(region_P)) %>%
  filter(region_P < gws_p) %>% distinct(phenotype, region) %>% count(phenotype, name = "n_assoc")
pd_stat <- her_gwas %>% left_join(n_gws, by = "phenotype") %>%
  mutate(n_assoc = replace_na(n_assoc, 0L), logp = -log10(best_p),
         type = if_else(paper_phenotype_category %in% c("Clinical analytes", "Plasma metabolites"),
                        "Blood traits", "Survey traits")) %>%
  drop_na(her, logp)
sp <- function(d, y, label) {
  ct <- stats_quiet(cor.test(d$her, d[[y]], method = "spearman", exact = FALSE))
  tibble(traits = label, n = nrow(d), rho = unname(ct$estimate), p = ct$p.value)
}
partial_sp <- function(y) {
  d <- pd_stat %>% mutate(rx = resid(stats_quiet(lm(rank(her) ~ type))),
                          ry = resid(stats_quiet(lm(rank(.data[[y]]) ~ type))))
  ct <- stats_quiet(cor.test(d$rx, d$ry))   # Pearson on rank residuals = partial Spearman, trait type removed
  tibble(traits = "All, trait type removed", n = nrow(d), rho = unname(ct$estimate), p = ct$p.value)
}
her_assoc_stats <- bind_rows(
  bind_rows(sp(pd_stat, "logp", "All traits"), sp(filter(pd_stat, type == "Blood traits"), "logp", "Blood traits"),
            sp(filter(pd_stat, type == "Survey traits"), "logp", "Survey traits"), partial_sp("logp")) %>%
    mutate(test = "heritability vs top association (-log10 P)"),
  bind_rows(sp(pd_stat, "n_assoc", "All traits"), sp(filter(pd_stat, type == "Blood traits"), "n_assoc", "Blood traits"),
            sp(filter(pd_stat, type == "Survey traits"), "n_assoc", "Survey traits"), partial_sp("n_assoc")) %>%
    mutate(test = "heritability vs number of genome-wide significant associations")) %>%
  select(test, traits, n, rho, p)
cat("\nMain text: heritability vs top association and number of genome-wide significant associations (Spearman; total genome-wide significant associations counted: ",
    sum(pd_stat$n_assoc), ")\n", sep = "")
print(her_assoc_stats %>% mutate(rho = round(rho, 2), p = signif(p, 2)), n = Inf, width = 200)
cat("Main text: median heritability, traits with vs without a genome-wide significant association: ",
    round(median(pd_stat$her[pd_stat$n_assoc > 0]), 2), " (n = ", sum(pd_stat$n_assoc > 0), ") vs ",
    round(median(pd_stat$her[pd_stat$n_assoc == 0]), 2), " (n = ", sum(pd_stat$n_assoc == 0), ")\n", sep = "")

# Main text: blood traits vs survey traits other than body weight, despite far smaller samples.
# Medians of sample size and of the top association per trait (no model: sample size and trait
# type are nearly collinear, so a model adjusting for sample size cannot separate them), number
# of genome-wide significant associations, and traits with at least one (Fisher's exact test).
bs <- pd_stat %>% filter(phenotype != "dd_weight_lbs") %>%
  left_join(all_pheno %>% distinct(phenotype, sample_size), by = "phenotype")
bs_summ <- bs %>% group_by(type) %>%
  summarize(n_traits = n(), median_dogs = median(sample_size, na.rm = TRUE),
            median_top_logP = median(logp), median_top_p = 10^-median(logp),
            traits_with_assoc = sum(n_assoc > 0), pct_with_assoc = 100 * mean(n_assoc > 0),
            total_assoc = sum(n_assoc), .groups = "drop")   # total last: summarize() would otherwise overwrite n_assoc
# odds ratio > 1: blood traits more often have an association
ft_bs <- fisher.test(table(blood = bs$type == "Blood traits", any_assoc = bs$n_assoc > 0))
stat_note(paste0("Main text: blood traits vs survey traits other than body weight (top association per trait; ",
                 "genome-wide significant associations, P < 5e-8)"),
          as.data.frame(bs_summ))
stat_note("Main text: traits with at least one genome-wide significant association, blood vs survey traits (Fisher's exact test)",
          data.frame(odds_ratio = unname(ft_bs$estimate), p = ft_bs$p.value))
stat_message("Main text: largest GWAS sample size: blood traits ",
             max(bs$sample_size[bs$type == "Blood traits"], na.rm = TRUE),
             " dogs; survey traits other than body weight ",
             max(bs$sample_size[bs$type == "Survey traits"], na.rm = TRUE), " dogs")

# Main text: variance explained by each trait's top SNP, approximated from its p value and the
# trait's sample size: r2 = chi2 / (chi2 + n), with chi2 the 1-df statistic for p. Reported for
# the strongest loci only (far past the threshold, so little affected by winner's curse);
# survey traits include body weight here.
ve <- pd_stat %>% left_join(all_pheno %>% distinct(phenotype, sample_size), by = "phenotype") %>%
  mutate(chi2 = qchisq(best_p, df = 1, lower.tail = FALSE),
         r2_pct = 100 * chi2 / (chi2 + sample_size))
stat_note("Main text: largest variance explained by a single top SNP, by trait type (r2 = chi2 / (chi2 + n))",
          as.data.frame(ve %>% group_by(type) %>% slice_max(r2_pct, n = 5) %>% ungroup() %>%
                          transmute(type, phenotype, paper_phenotype_category, sample_size, best_p,
                                    r2_pct = round(r2_pct, 1))))

# Main text (polygenicity): for each blood trait with a genome-wide significant association, the
# variance explained by its significant loci (sum over the lead SNP of each region, r2 as above)
# as a share of its h2SNP (traits with h2SNP above 0 only). Approximate and inflated by winner's
# curse, so an upper bound.
lead_ve <- raw_S3_GWAS_REGIONS %>% mutate(phenotype = tolower(phenotype), region_P = as.numeric(region_P)) %>%
  filter(region_P < gws_p) %>% group_by(phenotype, region) %>% summarize(p = min(region_P), .groups = "drop") %>%
  inner_join(all_pheno %>% distinct(phenotype, sample_size), by = "phenotype") %>%
  mutate(chi2 = qchisq(p, df = 1, lower.tail = FALSE), r2 = chi2 / (chi2 + sample_size)) %>%
  group_by(phenotype) %>% summarize(n_loci = n(), ve_loci = sum(r2), .groups = "drop") %>%
  inner_join(pd_stat %>% select(phenotype, type, her), by = "phenotype") %>%
  filter(type == "Blood traits", her > 0) %>% mutate(share_of_h2 = ve_loci / her)
stat_note(paste0("Main text: blood traits with >=1 association, variance explained by significant loci ",
                 "as a share of h2SNP (approximate upper bound)"),
          data.frame(n_traits = nrow(lead_ve), median_share = median(lead_ve$share_of_h2),
                     n_under_half = sum(lead_ve$share_of_h2 < 0.5),
                     pct_under_half = 100 * mean(lead_ve$share_of_h2 < 0.5),
                     n_over_h2 = sum(lead_ve$share_of_h2 > 1)))

# ---- Panels D and E: Manhattan plots; assemble and save ----
# Gene labels sit at each gene's midpoint (canFam4), above the highest point within 1 Mb.
source("plot_fig_2_panel_MANHATTAN.R")
# Gene positions: manhattan_genes (Settings)
p_Thr <- manhattan_panel(manhattan_rds[["Threonine"]],
                         title = "Threonine\nlevels",
                         genes = manhattan_genes %>% filter(panel == "Threonine") %>% select(gene, chr, bp))
p_Cys <- manhattan_panel(manhattan_rds[["Cystathionine"]],
                         title = "Cystathionine\nlevels",
                         genes = manhattan_genes %>% filter(panel == "Cystathionine") %>% select(gene, chr, bp))
stat_message("Fig. 2D-E legend: GWAS sample size (", tab_h2, "): threonine ",
             paste(unique(all_pheno$sample_size[all_pheno$phenotype == "threonine"]), collapse = ", "),
             "; cystathionine ",
             paste(unique(all_pheno$sample_size[all_pheno$phenotype == "cystathionine"]), collapse = ", "))

# Two rows: A B / C D E (sizes in Settings). Panel A's panel widths are fixed (x-axis span x
# inches per unit).
her_span_blood  <- (n_distinct(pd_her_blood$pheno_cat_xlabel_her)  - 1) + sum(her_x_add_blood)
her_span_survey <- (n_distinct(pd_her_survey$pheno_cat_xlabel_her) - 1) + sum(her_x_add_survey)
stopifnot(isTRUE(all.equal(sum(fig2_w_row1), sci_w2)), isTRUE(all.equal(sum(fig2_w_row2), sci_w2)))
row1 <- plot_grid(fix_panel_width(pbox_her_blood,  her_span_blood  * her_in_per_unit),
                  fix_panel_width(pbox_her_survey, her_span_survey * her_in_per_unit),
                  ppoint_gwas, nrow = 1, align = "h", axis = "b",   # x axes at the same height
                  labels = c("A", "", "B"), label_size = sci_panel_pt, rel_widths = fig2_w_row1)
row2 <- plot_grid(p_overlap, p_Thr, p_Cys, nrow = 1, align = "h", axis = "b",
                  labels = c("C", "D", "E"), label_size = sci_panel_pt, rel_widths = fig2_w_row2)
grid <- plot_grid(row1, NULL, row2, ncol = 1, rel_heights = c(fig2_h_row[1], fig2_row_gap, fig2_h_row[2]))

# cairo_pdf (default): Unicode minus in the Manhattan axes
save_sci_figure(grid, outpdf, width = sci_w2, height = sum(fig2_h_row) + fig2_row_gap)

# ---- Main text numbers: heritability, GWAS counts and named loci (stats log only) ----
cat_tbl <- raw_S2_ALL_PHENOS %>% mutate(phenotype = tolower(phenotype)) %>% distinct(phenotype, .keep_all = TRUE) %>%
  transmute(phenotype,
            paper_phenotype_category = str_replace_all(paper_phenotype_category, " \\([A-Z][A-Z][A-Z]\\)", ""),
            plot_label, sample_size)
h2 <- raw_S2_HERITABILITY %>% mutate(phenotype = tolower(phenotype)) %>%
  select(-any_of(c("paper_phenotype_category", "plot_label", "sample_size"))) %>%
  left_join(cat_tbl, by = "phenotype") %>%
  mutate(her = as.numeric(.data[[her_col]]), her_err = as.numeric(.data[[her_err_col]]))

stat_note("Main text: most heritable traits per category (single-component GREML; h2 +/- SE; n = GWAS sample size)",
          h2 %>% filter(!is.na(her)) %>% group_by(paper_phenotype_category) %>%
            slice_max(her, n = 3, with_ties = FALSE) %>% ungroup() %>%
            transmute(paper_phenotype_category, phenotype, plot_label, her = round(her, 3),
                      her_err = round(her_err, 3), sample_size) %>%
            as.data.frame())
stat_note(paste0("Main text: traits with heritability above ", h2_high, ", by category"),
          h2 %>% filter(her > h2_high) %>% count(paper_phenotype_category) %>% as.data.frame())

# LD-stratified estimates: for how many blood traits higher than single-component, and how many missing
lds_col <- grep("LDS.*herit", names(raw_S2_HERITABILITY), value = TRUE, ignore.case = TRUE)
stat_message("Main text: LD-stratified heritability column(s) in ", tab_h2, ": ", paste(lds_col, collapse = ", "))
if (length(lds_col) >= 1) {
  lds <- h2 %>% filter(paper_phenotype_category != "Survey question") %>%
    mutate(lds = suppressWarnings(as.numeric(.data[[lds_col[1]]])))
  stat_message(sprintf(paste0("Main text: blood traits (%d) with an LD-stratified estimate (%s): %d; ",
                              "higher than single-component in %d; ",
                              "median increase %.2f; no LD-stratified estimate (all traits): %d of %d"),
                       nrow(lds), lds_col[1], sum(!is.na(lds$lds)), sum(lds$lds > lds$her, na.rm = TRUE),
                       median(lds$lds - lds$her, na.rm = TRUE),
                       sum(is.na(suppressWarnings(as.numeric(h2[[lds_col[1]]])))), nrow(h2)))
}

# Survey traits by question prefix (survey section), for the counts in the main text
stat_note("Main text: survey traits analyzed, by question prefix (survey section)",
          h2 %>% filter(paper_phenotype_category == "Survey question") %>%
            mutate(prefix = str_extract(phenotype, "^[a-z]+")) %>% count(prefix, sort = TRUE) %>% as.data.frame())

# GWAS: genome-wide significant associations, regions and loci
s3 <- raw_S3_GWAS_REGIONS %>%
  mutate(phenotype = tolower(phenotype), region_P = as.numeric(region_P), P = as.numeric(P),
         region_start = as.numeric(region_start), region_end = as.numeric(region_end)) %>%
  select(-any_of("paper_phenotype_category")) %>%
  left_join(cat_tbl %>% select(phenotype, paper_phenotype_category), by = "phenotype")
gws <- s3 %>% filter(region_P < gws_p) %>%
  distinct(phenotype, paper_phenotype_category, CHR, region, region_start, region_end, region_P)
# Loci: genome-wide significant regions that overlap on the same chromosome, merged across
# traits (the locus counts in the main text, for all traits and for blood traits)
merge_loci <- function(d) d %>% arrange(CHR, region_start) %>% group_by(CHR) %>%
  mutate(locus = paste(CHR, cumsum(region_start > lag(cummax(region_end), default = -Inf)))) %>% ungroup()
stat_message(sprintf(paste0("Main text: %d genome-wide significant associations (trait-region pairs); ",
                            "region size mean %.0f kb, SD %.0f kb"),
                     nrow(gws),
                     mean((gws$region_end - gws$region_start) / 1000), sd((gws$region_end - gws$region_start) / 1000)))
stat_message(sprintf("Main text: all traits: %d distinct loci (overlapping regions merged)", n_distinct(merge_loci(gws)$locus)))
stat_note("Main text: traits with the most genome-wide significant associations",
          gws %>% count(phenotype, paper_phenotype_category, sort = TRUE) %>% head(8) %>% as.data.frame())
blood_l <- merge_loci(gws %>% filter(paper_phenotype_category != "Survey question"))
blood_n <- blood_l %>% count(phenotype)
stat_message(sprintf(paste0("Main text: blood traits: %d associations in %d traits; %d traits with more than one; ",
                            "%d distinct loci (overlapping regions merged), %d of them associated with more than one trait"),
                     nrow(blood_l), nrow(blood_n), sum(blood_n$n > 1), n_distinct(blood_l$locus),
                     sum(table(blood_l %>% distinct(locus, phenotype) %>% pull(locus)) > 1)))

# Named loci in the main text (a deliberate list): top SNP per trait in genome-wide significant
# regions whose RANGES list the gene. AMY2B is annotated as LOC607460 (pancreatic alpha-amylase).
if ("RANGES" %in% names(s3)) {
  named <- c("MCCC2", "GPT", "AMY2B", "LOC607460", "TDH", "RSPO2", "FGF5", "MIR497", "IGF1", "HMGA2", "LCORL")
  stat_note(paste0("Main text: top SNP P per trait in genome-wide significant regions containing named genes (",
                   tab_regions, ")"),
            map_dfr(named, function(g) s3 %>%
                      filter(region_P < gws_p, str_detect(RANGES, paste0("(^|[,; ])", g, "($|[,; ])"))) %>%
                      group_by(phenotype) %>% slice_min(P, n = 1, with_ties = FALSE) %>% ungroup() %>%
                      transmute(gene = g, phenotype, SNP, P = signif(P, 2))) %>% as.data.frame())
}

stats_end()
