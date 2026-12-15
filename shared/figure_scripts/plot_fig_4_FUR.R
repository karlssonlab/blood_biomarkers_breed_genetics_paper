# plot_fig_4_FUR.R
# Fig. 4: fur type and cystathionine. Builds panel D here, sources the panel scripts for the other
# panels and assembles the figure.
#
# Produces: Fig. 4, panels A-G:
#             A-C  plot_fig_4_panel_GWAS.R         regional association plots and colocalization
#             D    this script                      cystathionine by fur phenotype (table S4)
#             E    plot_fig_4_panel_COAT_SHARE.R    fur-type share of the breed effect on blood traits
#             F    ../images_used_to_make_figures_do_not_share/fig_4_PATHWAY.refined.ai (drawn outside R; .svg if no .ai)
#             G    plot_fig_4_panel_BREED_SCORE.R   cystathionine Breed Trait Scores by fur type
# Reads:    ../figure_input_data/DAP_supp_data.rds (table S4, data S2, S7, S8, S12, S14);
#           caches/BLOOD_COAT_SHARE/coat_share_results.tsv; ../images_used_to_make_figures_do_not_share/fig_4_PATHWAY.refined.ai (or .svg);
#           breed photos ../images_used_to_make_figures_do_not_share/breed_images/breeds/*.png and breeds_resized/*.png in the image folder
#           (panel G, util.make_breed_image.R). The svg and photos are not shared; without them,
#           panel F is empty and panel G shows breed names without photos.
# Writes:   ../figures_pdf/fig_4_FUR.pdf, ../figures_png/fig_4_FUR.png, ../figures_svg/fig_4_FUR.svg;
#           ../figures_stats/plot_fig_4_FUR.stats.txt, .tests.tsv (panel E logs here; panels A-C and G
#           write plot_fig_4_panel_GWAS and plot_fig_4_panel_BREED_SCORE logs, and the tables they
#           print also appear in this log); scaled breed photos in breeds_resized/ in the image folder (only when
#           the photos are present)
# Run after: run.BLOOD_COAT_SHARE.R (its cache; panel E runs it if the cache is missing)
# Statistics: panel D tests and means, panel E and the cystathionine variance partition (main text)
#           are logged here.

library(tidyverse)
library(cowplot)
library(magick)    # image_read_svg (panel F; also loaded by util.make_breed_image.R)

source("util.cleaning.R")
stats_begin("plot_fig_4_FUR")

# ---- Settings ----
coat_n_perm <- 10000   # n_perm of run.BLOOD_COAT_SHARE.R (checked against its cache): permutation p floor 1 / (n + 1)
jitter_seed <- 1       # panel D: horizontal jitter of the points

outpdf <- file.path(local_dir, "figures_pdf", "fig_4_FUR.pdf")

# Figure layout, inches; 7.25 in is the Science two-column width
fig_w  <- 7.25           # whole figure
w_AB   <- 4.5            # row 1: panels A-B (C gets the rest)
w_D    <- 1.75           # row 2: panel D (E-G get the rest)
w_E_extra <- 0.3         # row 2: extra width for the E-F column beyond the pathway diagram, so the E bar labels clear the legend
h_row1 <- 2.5            # row 1 height (row 2 is as tall as E + F)
# Panel F pathway diagram (drawn outside R; not shared). Read from the Illustrator file, which is saved
# with PDF compatibility (needs the pdftools package); if it is missing, from an SVG export. The panel
# size comes from the file's artboard, so the diagram is drawn at full size.
pathway_ai  <- file.path(image_dir, "fig_4_PATHWAY.refined.ai")    # image_dir: util.cleaning.R
pathway_svg <- file.path(image_dir, "fig_4_PATHWAY.refined.svg")
pathway_dpi <- 1100
pathway_img <- NULL
if (file.exists(pathway_ai)) {
  pathway_img <- magick::image_read_pdf(pathway_ai, density = pathway_dpi)
} else if (file.exists(pathway_svg)) {
  pathway_img <- magick::image_read_svg(pathway_svg, width = round(2.169 * pathway_dpi))   # svg is 2.169 in wide
}
if (!is.null(pathway_img)) {
  w_pathway <- magick::image_info(pathway_img)$width  / pathway_dpi   # inches
  h_pathway <- magick::image_info(pathway_img)$height / pathway_dpi
} else {
  w_pathway <- 2.169; h_pathway <- 1.363   # size of the last diagram, so the layout holds without it
}
f_shift     <- 0.15      # space left of the svg, so it clears the panel letter F

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (also when dat is already loaded)
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# ---- Panels A-C: regional association plots and colocalization ----
# p_region_RSPO2, p_region_FGF5 and p_coloc come from the panel script
source("plot_fig_4_panel_GWAS.R")

p_fur_gwas <- plot_grid(
  p_region_RSPO2, p_region_FGF5,
  nrow = 1,
  align = "h",
  axis = "tb",
  rel_widths = c(1.08, 1),   # A is wider: it carries the y-axis title
  labels = c("A", "B"),
  label_size = sci_panel_pt,
  label_x = c(0.01, 0.01),
  label_y = c(0.99, 0.99),
  hjust = 0,
  vjust = 1
)

# ---- Panel D: cystathionine by fur phenotype (table S4) ----
d <- raw_S4_FIFTY_FUR %>%
  mutate(dog_id = as.numeric(dog_id))

# One row per dog and fur trait
df <- d %>%
  select(dog_id, Furnishings, Fur_length, Cystathionine) %>%
  pivot_longer(c(-dog_id, -Cystathionine)) %>%
  mutate(name = str_replace_all(name, "_", " "))

theme_boxes <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(
      plot.title   = element_text(size = 6, face = "bold", hjust = 0.5,
                                  margin = margin(b = 2)),
      axis.title.y = element_text(angle = 90, size = 7),
      axis.title.x = element_blank(),
      axis.text.x  = element_text(size = 6, vjust = 1,
                                  margin = margin(b = 0), hjust = 0.5),
      axis.text.y  = element_text(size = 6,
                                  margin = margin(2, 0, 0, 4), hjust = 1),
      panel.grid.major.y = element_line(linewidth = 0.2, color = "grey80"),
      axis.ticks.x       = element_blank(),
      legend.position    = "none",
      axis.line.x        = element_blank(),
      axis.line.y        = element_line(linewidth = 0.25),
      axis.ticks.y       = element_line(linewidth = 0.25),
      strip.background   = element_rect(fill = "white", color = NA),
      strip.text         = element_text(
        color  = "black", hjust = 0.5, vjust = 0,
        face   = "bold", size  = 6, margin = margin(b = 5)
      ),
      plot.margin = margin(t = 1, r = 5, l = 5, b = 0)
    )
}

# Facet titles and category labels for the fur codes (furnishings 1/2 = no/yes;
# fur length 1/2/3 = short/medium/long)
furn_facet   <- "furnishings\n(long, coarse\nfacial hair)"
facet_levels <- c(furn_facet, "fur length")

pd <- df %>%
  mutate(name = tolower(name)) %>%
  mutate(name = if_else(name == "furnishings", furn_facet, name)) %>%
  mutate(
    label = case_when(
      name == "fur length" & value == 1 ~ "short",
      name == "fur length" & value == 2 ~ "med.",
      name == "fur length" & value == 3 ~ "long",
      name != "fur length" & value == 1 ~ "no",
      name != "fur length" & value == 2 ~ "yes",
      TRUE ~ NA_character_
    )
  )

# Mean cystathionine per facet and category (shown at the bottom)
means <- pd %>%
  group_by(name, label) %>%
  summarise(
    mean = round(mean(Cystathionine, na.rm = TRUE), 3),
    .groups = "drop"
  )
stat_note("Fig. 4D: mean cystathionine per fur category (red numbers)", as.data.frame(means))

# P values per facet: linear regression of rank-transformed cystathionine on the fur trait
# (coded 1/2 for furnishings, 1/2/3 for fur length), without and with covariates: body weight
# (kg; correlated with fur type in this sample), age and sex. Sterilization status is not a
# covariate: almost all of these dogs are sterilized.
w <- d %>%
  select(dog_id, weight_kg, sex) %>%                      # body weight and sex (table S4)
  left_join(raw_S14_SEQ_DOGS %>%
              transmute(dog_id = as.numeric(dog_id),
                        age = as.numeric(Estimated_Age_Years_at_HLES)),  # age (data S14)
            by = "dog_id")

results <- pd %>%
  left_join(w, by = "dog_id") %>%
  group_by(name) %>%
  summarise(
    xpos = median(sort(unique(value))),   # x position of the P value text
    pval = {
      dd <- pick(everything())
      fit <- lm(rank(Cystathionine) ~ as.numeric(value), data = dd)
      summary(fit)$coefficients["as.numeric(value)", "Pr(>|t|)"]
    },
    pval_adj = {
      dd <- pick(everything())
      fit <- lm(rank(Cystathionine) ~ as.numeric(value) + weight_kg + age + sex, data = dd)
      summary(fit)$coefficients["as.numeric(value)", "Pr(>|t|)"]
    },
    .groups = "drop"
  ) %>%
  mutate(
    pval_text = paste0(fmt_p(pval), "\n", fmt_p(pval_adj, prefix = "adj. p"))
  )
stat_note("Fig. 4D and main text (adjusted): fur trait P values (pval: unadjusted; pval_adj: adjusted for weight, age and sex)",
          results %>% select(name, pval, pval_adj))

# Main text: dogs in panel D, and how many are mixed-breed (data S14 single_breed)
photo_ids <- unique(as.numeric(pd$dog_id))
sb <- raw_S14_SEQ_DOGS$single_breed[match(photo_ids, as.numeric(raw_S14_SEQ_DOGS$dog_id))]
stat_message(sprintf(paste("Main text (Fig. 4D): %d dogs with a cystathionine measurement and a photograph;",
                           "%d mixed-breed, %d without a breed type"),
                     length(photo_ids), sum(!(sb %in% c(TRUE, "TRUE", "yes", "Yes")) & !is.na(sb)), sum(is.na(sb))))

# Plot limits (for placing annotations)
min_y <- min(df$Cystathionine)
max_y <- max(df$Cystathionine)

pd <- pd %>%
  mutate(
    name  = factor(name, levels = facet_levels),
    label = factor(label, levels = c("no", "yes", "short", "med.", "long"))
  )
results <- results %>% mutate(name = factor(name, levels = facet_levels))
means   <- means   %>% mutate(name = factor(name, levels = facet_levels))

p_hair <- ggplot(pd, aes(x = label, y = Cystathionine)) +
  geom_boxplot(outlier.size = 0.25, fill = "white", width = 0.5, linewidth = 0.25,
               outlier.shape = NA) +
  geom_jitter(position = position_jitter(width = 0.15, height = 0, seed = jitter_seed), shape = 16, size = 0.5, alpha = 0.5) +
  # P values at the top of each facet
  geom_text(aes(label = pval_text, x = xpos), size = txt_mm, y = max(pd$Cystathionine, na.rm = TRUE) + 0.22,
            data = results) +
  # group means at the bottom
  geom_text(aes(label = mean), color = "#D7301F",
            size = txt_mm, y = min(pd$Cystathionine, na.rm = TRUE) - 0.12,
            data = means) +
  facet_grid(. ~ name, scales = "free_x", space = "free_x", labeller = as_labeller(sentence_case)) +
  scale_x_discrete(labels = sentence_case) +
  scale_y_continuous("Cystathionine levels", limits = c(min_y - 0.08, max_y + 0.32), breaks = c(-1, 0, 1)) +
  theme_boxes() +
  theme(plot.margin = margin(b = 2, t = 5))   # small bottom margin: D ends level with F and G

# ---- Panel G: cystathionine Breed Trait Scores by fur type ----
# grid_lmer_fur comes from the panel script
source("plot_fig_4_panel_BREED_SCORE.R")

# ---- Assemble and save ----
w_EFG <- fig_w - w_D     # inches: row 2, panels E-G

# Row 1: A-B (regional plots) and C (colocalization)
row_gwas <- plot_grid(p_fur_gwas, p_coloc, nrow = 1, labels = c("", "C"), label_size = sci_panel_pt,
                      rel_widths = c(w_AB, fig_w - w_AB))

# Row 2: D; E (p_coat_bars, h_coat_bars from the panel script) above F (pathway diagram); G
source("plot_fig_4_panel_COAT_SHARE.R")
w_EF_col    <- w_pathway + f_shift + w_E_extra   # inches: E-F column; G gets the rest
# Diagram at full size against the right and bottom edges of its panel, so F ends where D and G end.
# The diagram is not shared; without it, panel F is left empty.
if (!is.null(pathway_img)) {
  p_pathway <- ggdraw() + draw_image(pathway_img, x = 1, hjust = 1, y = 0, vjust = 0, width = w_pathway / w_EF_col)
} else {
  message("No pathway diagram at ", pathway_ai, " or ", pathway_svg, ": panel F is left empty.")
  p_pathway <- ggdraw()
}
col_EF <- plot_grid(p_coat_bars, p_pathway, ncol = 1, labels = c("E", "F"), label_size = sci_panel_pt,
                    rel_heights = c(h_coat_bars, h_pathway))
h_coat_panel <- h_coat_bars + h_pathway
row_lmer <- plot_grid(col_EF, grid_lmer_fur, nrow = 1, labels = c("", "G"), label_size = sci_panel_pt,
                      rel_widths = c(w_EF_col, w_EFG - w_EF_col))
row_2 <- plot_grid(p_hair, row_lmer, nrow = 1, labels = c("D", ""), label_size = sci_panel_pt,
                   rel_widths = c(w_D, w_EFG))

h_row2 <- h_coat_panel    # row 2 is as tall as E + F, so D and G span the same height
grid <- plot_grid(row_gwas, row_2, ncol = 1, rel_heights = c(h_row1, h_row2))

save_sci_figure(grid, outpdf, width = fig_w, height = h_row1 + h_row2, device = pdf)

# ---- Variance in cystathionine explained by breed and by coat type ----
# From run.BLOOD_COAT_SHARE.R (cs is read by plot_fig_4_panel_COAT_SHARE.R): single-breed dogs,
# cystathionine adjusted for age, sex and weight; coat type = breed-standard furnishings + fur
# length (data S12).
vp <- cs %>% filter(phenotype == "Cystathionine")
stopifnot(nrow(vp) == 1)
stat_note("Main text: cystathionine variance partition, breed vs coat type (adjusted for age, sex, weight)",
          vp %>% transmute(n_dogs, n_breeds,
                           adjR2_breed, adjR2_coat_type = adjR2_coat,
                           coat_share_of_breed_adjR2 = share,
                           F_breed_after_coat, df1 = df1_breed_after_coat, df2 = df2_breed_after_coat,
                           p_breed_after_coat) %>%
            pivot_longer(everything(), names_to = "statistic", values_to = "value") %>%
            as.data.frame())
stat_message(sprintf(paste("Main text: coat type (furnishings + fur length) explains %.0f%% of the breed effect on cystathionine",
                           "adjusted for age, sex and weight (adjusted R2 %.1f%% vs %.1f%% for breed; %d dogs, %d breeds);",
                           "breed explains more after coat type (F = %.2f, df %d, %d; p = %.2g)."),
                     100 * vp$share, 100 * vp$adjR2_coat, 100 * vp$adjR2_breed, vp$n_dogs, vp$n_breeds,
                     vp$F_breed_after_coat, as.integer(vp$df1_breed_after_coat), as.integer(vp$df2_breed_after_coat),
                     vp$p_breed_after_coat))
# Main text: breed-level significance of coat type (coat types permuted among breeds). A p value
# at the permutation floor 1 / (n_perm + 1) is reported as "<=".
if (!all(cs$n_perm == coat_n_perm))
  stop("coat_n_perm (", coat_n_perm, ") differs from the permutations in ", coat_share_tsv, " (",
       paste(unique(cs$n_perm), collapse = ", "), "): set coat_n_perm to n_perm of run.BLOOD_COAT_SHARE.R")
p_floor <- 1 / (coat_n_perm + 1)
stat_message(sprintf("Main text: cystathionine, coat type across breeds: permutation p %s %.2g (pFDR %.2g across %d blood traits); %d dogs, %d breeds.",
                     if (vp$p_coat_perm <= p_floor * 1.01) "≤" else "=", vp$p_coat_perm, vp$q_coat_perm, nrow(cs),
                     vp$n_dogs, vp$n_breeds))

stats_end()
