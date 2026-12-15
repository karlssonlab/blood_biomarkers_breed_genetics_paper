# plot_fig_S5_TOP_HER.R
# The most heritable traits: single-component and LD-stratified constrained GREML estimates
# (+/- SE), one column of panels per estimate, points coloured and shaped by trait category.
#
# Produces: fig. S5
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2: raw_S2_HERITABILITY, raw_S2_ALL_PHENOS)
# Writes:   ../figures_pdf|png|svg/fig_S5_TOP_HER.*; ../figures_stats/plot_fig_S5_TOP_HER.stats.txt
# Run after: nothing (needs only DAP_supp_data.rds)

library(tidyverse)
source("util.cleaning.R")
stats_begin("plot_fig_S5_TOP_HER")
library(cowplot)

# ---- Settings ----
n_top <- 60   # number of traits shown: the most heritable by the single-component estimate
fig_h_base      <- 1.2   # inches: figure height without trait rows (axis, strips, legend)
fig_h_per_trait <- 0.1   # inches per trait row

outpdf <- file.path(local_dir, "figures_pdf", "fig_S5_TOP_HER.pdf")
outpng <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (runs even if dat is already loaded)

# ---- Phenotype labels and categories ----
all_pheno <- raw_S2_ALL_PHENOS %>% mutate(phenotype = tolower(phenotype)) %>%
  select(phenotype, paper_phenotype_category, plot_label) %>% distinct()

# Shorter plot labels
all_pheno <- all_pheno %>%
  mutate(plot_label = str_replace(plot_label, regex("^mean corpuscular", ignore_case = TRUE), "Corpuscular"))
all_pheno <- all_pheno %>% mutate(plot_label = str_replace(plot_label, " aminotransferase", " aminotransf."))

# Category names without the abbreviation
all_pheno <- all_pheno %>%
  mutate(paper_phenotype_category = str_replace_all(paper_phenotype_category, " \\([A-Z][A-Z][A-Z]\\)", ""))

# ---- Plot theme ----
theme_supp_fig <- function() {
  theme_cowplot(8) %+replace%
    theme(plot.title = element_text(hjust = 0, size = 10, face = "bold", margin = margin(0, 0, 4, 0)),
          plot.subtitle = element_text(hjust = 0, size = 8, margin = margin(0, 0, 4, 0), lineheight = 1),
          axis.title.x = element_text(size = 9),
          axis.title.y = element_blank(),
          axis.line = element_line(linewidth = 0.25),
          axis.ticks = element_line(linewidth = 0.25),
          axis.text.x = element_text(size = 8, vjust = 1, margin = margin(2, 0, 0, 4), hjust = 0.5),
          axis.text.y = element_text(size = 8, margin = margin(2, 0, 0, 4), hjust = 1),
          panel.grid.major.x = element_line(linewidth = 0.2, color = "grey70"),
          panel.grid.major.y = element_line(linewidth = 0.2, color = "grey90"),
          legend.position = c(0.02, 0.98),
          legend.text = element_text(size = 5.5), legend.title = element_blank(),
          legend.key.size = unit(0.25, "cm"),
          legend.justification.inside = c(-0.05, 1),
          legend.box.just = "right",
          strip.text.y = element_text(lineheight = 0.9, size = 8, angle = 90, hjust = 0.5, face = "bold",
                                      color = "grey10", margin = margin(4, 4, 4, 4)))
}

# ---- Heritability estimates ----
# Traits are ranked and selected by the single-component estimate (constrained GREML); traits
# without it are dropped. The LD-stratified constrained estimate is shown alongside where it exists.
her <- raw_S2_HERITABILITY %>% mutate(phenotype = tolower(phenotype)) %>% select(phenotype, starts_with("GREML_")) %>%
  left_join(all_pheno, by = "phenotype")   # labels and categories from all_pheno
her <- her %>% mutate(across(starts_with("GREML_"), as.numeric))
her <- her %>% select(phenotype, paper_phenotype_category, plot_label,
                      GREML_constrained_heritability, GREML_constrained_stderr,
                      GREML_LDS_constrained_heritability, GREML_LDS_constrained_stderr)
her <- her %>% filter(!is.na(GREML_constrained_heritability)) %>%
  mutate(her = GREML_constrained_heritability, her_err = GREML_constrained_stderr)

# Column labels for the two estimates shown
est_main    <- "Single-component"
est_lds_con <- "LD-stratified, constrained"
est_levels  <- c(est_main, est_lds_con)

# ---- Traits shown ----
pd <- her %>% filter(!is.na(her)) %>% select(plot_label, phenotype, her, paper_phenotype_category)

# Exclude survey questions about the owner (MDORS, the owner-dog relationship scale) and the
# environment (de_ questions): they are not traits of the dog
pd <- pd %>% filter(!str_detect(phenotype, "mdors"))
pd <- pd %>% filter(!str_detect(phenotype, "^de\\_"))

# The n_top most heritable traits overall (single-component estimate), whatever their category
pd <- pd %>% slice_max(her, n = n_top, with_ties = FALSE)
stat_message("fig. S5: ", nrow(pd), " most heritable traits shown; lowest single-component heritability ", round(min(pd$her), 3),
        "; by category: ", paste(names(table(pd$paper_phenotype_category)), table(pd$paper_phenotype_category),
                                 sep = " = ", collapse = ", "))

# ---- Figure ----
# One column of panels per estimate. Each trait is a point with a +/- SE bar, coloured and
# shaped by trait category. Traits are in one list ordered by the single-component estimate;
# a trait with no estimate from a model is absent from that column.
row_levels <- c("Plasma metabolites", "Clinical analytes", "Survey questions")

pd_est <- pd %>% select(phenotype, plot_label, paper_phenotype_category) %>%
  inner_join(her %>% select(phenotype, starts_with("GREML_")) %>% distinct(phenotype, .keep_all = TRUE),
             by = "phenotype") %>%
  pivot_longer(starts_with("GREML_"), names_to = "col", values_to = "value") %>%
  mutate(what = if_else(str_detect(col, "stderr$"), "err", "her"),
         estimate = if_else(str_detect(col, "^GREML_LDS_constrained"), est_lds_con, est_main)) %>%
  select(-col) %>% pivot_wider(names_from = what, values_from = value) %>%
  filter(!is.na(her)) %>%
  # trait_row: check that every trait is in a known category (stopifnot below)
  mutate(estimate = factor(estimate, levels = est_levels),
         trait_row = factor(if_else(paper_phenotype_category == "Survey question", "Survey questions",
                                    paper_phenotype_category),
                            levels = row_levels),
         # points and +/- SE bars limited to [0, 1]
         x = pmin(pmax(her, 0), 1),
         xstart = pmax(her - coalesce(err, 0), 0), xend = pmin(her + coalesce(err, 0), 1))
stopifnot(!any(is.na(pd_est$trait_row)))

# Traits ordered by the single-component estimate (most heritable at the top)
trait_order <- pd %>% arrange(her) %>% pull(plot_label) %>% as.character() %>% unique()
pd_est <- pd_est %>% mutate(plot_label = factor(as.character(plot_label), levels = trait_order))

stat_message("fig. S5: traits shown: ", n_distinct(pd_est$phenotype), "; with each estimate: ",
        paste(est_levels, table(pd_est$estimate)[est_levels], sep = " = ", collapse = "; "))

# Colour and symbol show the trait category
cat_levels <- c("Clinical analytes", "Plasma metabolites", "Survey question")
cat_labels <- c("Clinical analytes", "Plasma metabolites", "Survey traits")   # legend text
cat_fill   <- setNames(c("#f26c2a", "#66c2a5", "#e78ac3"), cat_levels)
cat_shape  <- setNames(c(21, 24, 22), cat_levels)   # filled circle, triangle, square

p <- ggplot(pd_est, aes(y = plot_label, x = x))
# Darker guide line after every fifth trait, counting from the bottom
n_traits <- n_distinct(pd_est$plot_label)
if (n_traits > 5)
  p <- p + geom_hline(yintercept = seq(5.5, n_traits - 0.5, by = 5), linewidth = 0.3, color = "grey45")
p <- p + geom_segment(aes(x = xstart, xend = xend, yend = plot_label, color = paper_phenotype_category),
                      linewidth = 0.3)
p <- p + geom_point(aes(shape = paper_phenotype_category, fill = paper_phenotype_category,
                        color = paper_phenotype_category), size = 1.3)
p <- p + scale_color_manual(values = cat_fill, breaks = cat_levels, labels = cat_labels)
p <- p + scale_fill_manual(values = cat_fill, breaks = cat_levels, labels = cat_labels)
p <- p + scale_shape_manual(values = cat_shape, breaks = cat_levels, labels = cat_labels)
p <- p + facet_grid(. ~ estimate)
# grid lines at every 0.25; labels at 0, 0.5, 1
p <- p + scale_x_continuous("Heritability (± SE)", limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                            labels = c("0", "", "0.5", "", "1"))
p <- p + theme_supp_fig() +
  theme(axis.text.y = element_text(size = 6.5),
        strip.text.x = element_text(size = 8, face = "bold", lineheight = 0.9, margin = margin(4, 4, 4, 4)),
        panel.spacing = unit(6, "pt"),
        legend.position = "bottom", legend.justification = "left")

# ---- Save ----
# Height scales with the number of traits shown
fig_height <- fig_h_base + fig_h_per_trait * nrow(pd)
ggsave(plot = p, filename = outpdf, width = sci_w_supp, height = fig_height, device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot = p, filename = outpng, width = sci_w_supp, height = fig_height, dpi = 300, bg = "white")
save_sci_svg(p, outpdf, width = sci_w_supp, height = fig_height)

stats_end()
