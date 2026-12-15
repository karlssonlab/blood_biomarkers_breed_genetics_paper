# plot_fig_4_panel_BREED_SCORE.R
# Fig. 4 panel G: cystathionine Breed Trait Scores (data S8) by breed fur type (data S12), with
# Kruskal-Wallis tests of each fur type against short fur without furnishings, above a strip of
# photos of the breeds with the lowest and highest scores (breed names only without the photos).
# Sourced by plot_fig_4_FUR.R; can also be run on its own.
#
# Produces: Fig. 4, panel G (plot grid grid_lmer_fur; no figure file)
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S8, S12); breed photos
#           ../images_used_to_make_figures_do_not_share/breed_images/breeds/*.png and
#           breeds_resized/*.png in the image folder (util.make_breed_image.R; not shared: without them, breed names only)
# Writes:   ../figures_stats/plot_fig_4_panel_BREED_SCORE.stats.txt, .tests.tsv; scaled breed photos in
#           breeds_resized/ in the image folder (util.make_breed_image.R; only when the photos are present)
# Run after: nothing.

library(tidyverse)
library(cowplot)
library(ggrepel)
library(rstatix)   # kruskal_test

source("util.cleaning.R")
stats_begin("plot_fig_4_panel_BREED_SCORE")

# ---- Settings ----
breed_fdr <- 0.05     # breeds with a breed-effect pFDR (data S8) at or below this are significant (red)
dy_default <- 0.3     # label offset (row units) for significant breeds without a set position
jitter_seed <- 1      # seed for the vertical jitter of the non-significant points
fur_label_seed <- 1   # seed for the ggrepel placement of the breed labels
n_pictured_fur <- 3   # breeds pictured at each end of the score (lowest and highest)
fur_photo_px   <- 400 # pixel height of the tallest breed photo

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (also when dat is already loaded)
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)
source("util.make_breed_image.R")   # after the data load: it uses raw_S12_BREED_PHENOS

# ---- Breed Trait Scores (data S8) and breed fur types (data S12) ----
# Phenotype labels; drop incomplete rows
lmer <- raw_S2_ALL_PHENOS %>%
  select(phenotype, paper_phenotype_category, plot_label) %>%
  distinct() %>%
  inner_join(raw_S8_LMER) %>%
  drop_na()
lmer <- standardize_breed_names(lmer, breed)

breed_pheno <- standardize_breed_names(raw_S12_BREED_PHENOS, breed)
breed_pheno <- convert_yesno_to_logical(breed_pheno)   # yes/no fields -> logical

# Short breed labels and fur-length indicators
breed_pheno <- breed_pheno %>%
  mutate(lmer_plot_breed = map_chr(str_replace(breed_case(breed), "^Cavalier ", "Cav. "), replace_middle_break)) %>%
  mutate(lmer_plot_breed = str_replace(lmer_plot_breed, "American", "Am.")) %>%
  mutate(length_med  = if_else(length == "medium", TRUE, FALSE),
         length_long = if_else(length == "long", TRUE, FALSE))

# ---- Panel G ----
theme_lmer <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(axis.line = element_line(linewidth = 0.25),
          plot.margin = margin(t = 5, r = 5, l = 5, b = 5),
          axis.ticks = element_line(linewidth = 0.25),
          legend.position = "NONE",
          panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.25),
          panel.grid.major.y = element_line(color = "grey80", linewidth = 0.2),
          panel.grid.major.x = element_blank(),
          axis.title = element_text(size = 7))
}

# Coat-type groups and their y positions
phenostrings <- tibble(
  length_long = c(FALSE, TRUE, FALSE, TRUE),
  furnishings = c(FALSE, FALSE, TRUE,  TRUE),
  phenostr    = c("medium_no_furnishings", "long_no_furnishings", "furnishings", "furnishings"),
  ypos        = c(2, 3, 4, 4))   # medium fur (2), long fur (3), furnishings with any fur length (4, top)

# Cystathionine scores with the breed coat fields
pd <- lmer %>%
  filter(phenotype == "Cystathionine") %>%
  select(plot_label, breed, REML.t.val, ML.anova.p, ML.anova.p.adj_benjhoch_FDR)
pd <- breed_pheno %>%
  select(breed, lmer_plot_breed, length, length_med, length_long, furnishings) %>%
  inner_join(pd)
# Breeds classed variable for fur length or furnishings (or without a class) are left out,
# as in the other breed-level comparisons of coat type (run.BLOOD_COAT_SHARE.R)
pd <- pd %>% filter(!is.na(furnishings), length %in% c("short", "medium", "long"))

# Coat type per breed; breeds in no other group have short fur without furnishings
pd <- pd %>%
  left_join(phenostrings) %>%
  mutate(ypos     = if_else(phenostr %in% "medium_no_furnishings" & !length_med, NA_real_, ypos),
         phenostr = if_else(phenostr %in% "medium_no_furnishings" & !length_med, NA_character_, phenostr)) %>%
  replace_na(list(phenostr = "short_no_furnishings", ypos = 1))

# Kruskal-Wallis tests of each coat group vs short fur without furnishings: furnishings (any fur length),
# long fur without furnishings, medium fur without furnishings
corr <- map_dfr(c("furnishings", "long_no_furnishings", "medium_no_furnishings"), function(g) {
  pd %>%
    filter(phenostr %in% c(g, "short_no_furnishings")) %>%
    mutate(value = phenostr == g) %>%
    { stats_quiet(kruskal_test(., REML.t.val ~ value)) } %>%   # logged in the table printed below
    mutate(name = g)
}) %>%
  mutate(
    # Plain-text P value label
    p_label_plain = if_else(
      p < 0.001,
      format(p, scientific = TRUE, digits = 2),
      as.character(signif(p, 2))
    ),
    # Plotmath P value label (scientific format only for very small P)
    corr_string = if_else(
      p < 0.001,
      {
        exp10  <- floor(log10(p))
        coeff <- p / 10^exp10
        paste0("p==", signif(coeff, 2), "%*%10^", exp10)
      },
      paste0("p==", as.character(signif(p, 2)))
    )
  ) %>%
  left_join(phenostrings %>% distinct(name = phenostr, ypos), by = "name")
stat_message("Fig. 4G and main text: Kruskal-Wallis tests of cystathionine Breed Trait Scores, each fur type vs short fur without furnishings (table below)")
print(corr)

# Breeds with a significant breed effect (data S8 pFDR <= breed_fdr): red and labelled
pd <- pd %>% mutate(sig = if_else(ML.anova.p.adj_benjhoch_FDR <= breed_fdr, TRUE, FALSE))
top <- pd %>% filter(sig) %>% arrange(REML.t.val)

# Axis labels and limits
xlabel <- pd %>% select(plot_label) %>% distinct() %>% pull(plot_label)
minX <- floor(min(pd$REML.t.val))
maxX <- ceiling(max(3, max(pd$REML.t.val) * 1.05))

# y-axis labels for the coat-type groups
phenolabels <- pd %>%
  select(phenostr, ypos) %>%
  distinct() %>%
  arrange(ypos) %>%
  mutate(ylabel = recode(phenostr,
    furnishings           = "Furnishings\n(medium/\nlong fur)",   # also the few short-coated breeds with furnishings
    long_no_furnishings   = "Long fur",
    medium_no_furnishings = "Medium fur",
    short_no_furnishings  = "Short fur"))

# Median score per coat-type group (vertical bars)
medians <- pd %>%
  group_by(ypos) %>%
  summarize(med_REML = median(REML.t.val, na.rm = TRUE))

# Fixed vertical jitter (+/- 0.1) for non-significant points, computed once so the label layer
# knows where they are; significant points stay on the row line
set.seed(jitter_seed)
pd <- pd %>% mutate(jy = if_else(sig, ypos, ypos + runif(n(), -0.1, 0.1)))
p <- ggplot(pd, aes(x = REML.t.val, y = ypos))
p <- p + geom_segment(data = medians, aes(x = med_REML, xend = med_REML, y = ypos - 0.2, yend = ypos + 0.2),
                      inherit.aes = FALSE, color = "gray20", linewidth = 0.4)
p <- p + geom_point(aes(y = jy), color = "gray40", shape = 21, data = pd %>% filter(!sig), alpha = 0.7)
p <- p + geom_point(color = "#D7301F", shape = 16, alpha = 0.7, data = pd %>% filter(sig))
p <- p + geom_vline(xintercept = 0, color = "gray40", linewidth = 0.25, linetype = 2)
# Label positions set by hand (a deliberate layout choice): dy = offset above (> 0) or below (< 0)
# the row line, in row units (rows are 1 apart); labels then spread horizontally only
# (direction = "x"). Breeds not listed go above (dy_default), with a message.
label_pos <- tribble(
  ~breed,                         ~dy,
  # furnishings
  "soft coated wheaten terrier",   0.3,
  "shih tzu",                      0.3,
  "yorkshire terrier",            -0.3,
  "poodle",                        0.45,   # above the P value
  "poodle (toy)",                 -0.3,
  # long fur (no furnishings)
  "belgian sheepdog",              0.3,
  # short fur (no furnishings)
  "american pit bull terrier",     0.3,
  "boston terrier",               -0.3,
  "french bulldog",               -0.3
)
top <- top %>% left_join(label_pos, by = "breed")
if (any(is.na(top$dy))) message("Fig. 4G labels without a set position (placed above): ",
                                 paste(top$breed[is.na(top$dy)], collapse = ", "))
top <- top %>% mutate(dy = replace_na(dy, dy_default))
p <- p + geom_text_repel(data = top, aes(label = lmer_plot_breed), nudge_y = top$dy,
                         direction = "x", force = 2, color = "#D7301F",
                         segment.color = "#D7301F", box.padding = 0.2, segment.size = 0.2,
                         point.padding = 0.05, size = repel_mm, lineheight = 0.8, min.segment.length = 0,
                         max.overlaps = Inf, seed = fur_label_seed)

# P value for each fur type, right-aligned at the right end of its row, just above the
# row line (right_x is just inside the right edge; the x scale adds 20% padding)
right_x <- maxX + 0.19 * (maxX - minX)   # just inside the right edge
p <- p + geom_text(data = corr, aes(x = right_x, y = ypos + 0.04, label = corr_string),
                   inherit.aes = FALSE, parse = TRUE, color = "grey30", size = txt_mm,
                   hjust = 1, vjust = 0)
p <- p + scale_y_continuous("", labels = phenolabels$ylabel, breaks = phenolabels$ypos,
                            limits = c(0.45, 4.75))   # room for labels above row 4 and below row 1
p <- p + scale_x_continuous(paste(xlabel, "Breed Trait Score"), limits = c(minX, maxX),
                            expand = expansion(mult = c(0.08, 0.2)),
                            oob = scales::oob_keep)   # keep the P value labels in the right padding
p <- p + theme_lmer() + theme(axis.text.y = element_text(size = 6, face = "bold"), axis.ticks.y = element_blank())

p_fur_lmer <- p

# ---- Breed photo strip: the n_pictured_fur breeds with the lowest and highest scores ----
# Only breeds with a photo (or, without the photos, in breed_photo_list) are shown, so a row can
# have fewer than n_pictured_fur.
low3 <- pd %>% arrange(REML.t.val) %>% head(n_pictured_fur) %>% pull(breed)
# the toy poodle is left out so that poodles are not pictured twice (the poodle is next to it)
high3 <- pd %>% filter(breed != "poodle (toy)") %>% arrange(REML.t.val) %>% tail(n_pictured_fur) %>% pull(breed)
breed_fur_plot <- make_breed_figure_custom_lists("odd_fur", low_breeds = low3, high_breeds = high3, max_px = fur_photo_px)

# Smaller margins on the photo strips
breed_fur_plot$low  <- breed_fur_plot$low + theme(plot.margin = margin(l = 0, r = 5, t = -5, b = 10))
breed_fur_plot$high <- breed_fur_plot$high + theme(plot.margin = margin(l = 5, r = 0, t = -5, b = 10))
breed_fur_plot_all <- plot_grid(breed_fur_plot$low, breed_fur_plot$high, nrow = 1, align = "v", axis = "b")

# Spacer column to shift the photo strip to the right
breed_fur_plot_all <- plot_grid(NULL, breed_fur_plot_all, nrow = 1, rel_widths = c(0.1, 1))

# Scatter panel above its photo strip (strip tall enough for three-line breed names)
grid_lmer_fur <- plot_grid(p_fur_lmer, breed_fur_plot_all, ncol = 1, rel_heights = c(1.2, 0.48))

stats_end()
