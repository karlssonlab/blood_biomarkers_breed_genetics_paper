# plot_fig_S2_BREEDS.R
# Breed composition of the sequenced dogs, and body weight predicted from breed vs measured weight.
#
# Produces: fig. S2, panels A-D. A: breed fraction among single-breed dogs vs share of mixed-breed
#           ancestry; B: breed fraction among single-breed dogs, Dog Aging Project vs Darwin's Ark;
#           C: top breeds among single-breed dogs and in mixed-breed ancestry; D: measured weight vs
#           weight predicted from breed (the model of table S1).
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S12, S14, S15; table S1 for the n and R²
#           labels of D and a check of the dogs per set)
# Writes:   ../figures_pdf|png|svg/fig_S2_BREEDS.*; ../figures_stats/plot_fig_S2_BREEDS.stats.txt, .tests.tsv
# Run after: make.table_S1_SIZE_PRED.R (not shared; table S1 in DAP_supp_data.rds)

library(tidyverse)
library(cowplot)
library(ggrepel)

source("util.cleaning.R")
stats_begin("plot_fig_S2_BREEDS")

# ---- Settings ----
outpdf          <- file.path(local_dir, "figures_pdf", "fig_S2_BREEDS.pdf")
outpng          <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))
nbreeds_plotted <- 10       # breeds shown in each bar chart of C
n_perm          <- 100000   # permutations for the Spearman P values (A, B)
seed_perm_B     <- 1        # seed for the permutations of B (drawn first)
seed_perm_A     <- 2        # seed for the permutations of A
min_adult_age   <- 2        # years; D uses adult dogs only (older than this); as in table S1
complex_max_anc <- 0.4      # complex mix: no more than this ancestry fraction from any one breed; as in table S1
label_min_frac  <- 0.05     # A, B: breeds labelled if either fraction is above this
seed_repel      <- 1        # A, B: ggrepel label layout
fig_w           <- 6                  # figure width, inches
row_h           <- c(2.5, 1.6, 2.1)   # row heights, inches: rows A-B, C, D

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()
drop_excluded_dogs()
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

anc <- standardize_breed_names(raw_S15_BREED_ANC, pop)
anc <- anc %>% rename(breed = pop)

breedsizes <- standardize_breed_names(raw_S12_BREED_PHENOS, breed) %>%
  distinct(breed, .keep_all = TRUE) %>%   # australian_kelpie and working_kelpie both become "australian kelpie"
  rename(Size.Group = Size.Group_DAP)   # DAP breed size group (data S12)

# Sequenced dogs by single-breed status (for axis labels)
dog_counts_dap <- raw_S14_SEQ_DOGS %>% group_by(single_breed) %>% count()

indata <- standardize_breed_names(raw_S14_SEQ_DOGS, standardized_breed) %>% rename(breed = standardized_breed)
indata <- convert_yesno_to_logical(indata)

# Darwin's Ark breed fractions (data S12)
darwinsArk <- breedsizes %>%
  select(breed, frac_single_breed = DarwinsArk_frac_single, frac_mixed_breed = DarwinsArk_frac_mixed)

# Size group per breed (missing = "Variable")
breedsizes <- anc %>% select(breed) %>% distinct() %>% full_join(breedsizes) %>%
  replace_na(list(Size.Group = "Variable")) %>% select(breed, Size.Group)

size_levels <- c("Variable", "Toy and Small", "Medium", "Standard", "Large", "Giant")
size_fill   <- c("Toy and Small" = "#8dd3c7", "Medium" = "#FFED6F", "Standard" = "#bebada",
                 "Large" = "#fb8072", "Giant" = "#80b1d3", "Variable" = "#bdbdbd")   # bars (C)
size_dark   <- c("Toy and Small" = "#1b9e77", "Medium" = "#c28f00", "Standard" = "#7570b3",
                 "Large" = "#d95f02", "Giant" = "#1f78b4", "Variable" = "#4d4d4d")   # points (A, B)

# ---- Plot themes ----
theme_categ_y <- function() {
  theme_cowplot(12) %+replace%
    theme(axis.title = element_text(size = 7),
          axis.text = element_text(size = 6),
          panel.grid.major.x = element_line(color = "grey80", linewidth = 0.2),
          legend.position = c(0.98, 0.02),
          legend.text = element_text(size = 5.5), legend.title = element_blank(),
          legend.key.size = unit(0.2, "cm"),
          legend.justification.inside = c(1, 0),
          legend.box.just = "right",
          axis.ticks.y = element_blank(),
          strip.text.x = element_text(size = 7, hjust = 0.5, face = "bold", lineheight = 1),
          plot.margin = margin(5, 3, 5, 3)
    )
}
theme_quant <- function() {
  theme_cowplot(12) %+replace%
    theme(axis.title = element_text(size = 7), axis.text = element_text(size = 6),
          legend.position = c(0.98, 0.98),
          legend.text = element_text(size = 5.5), legend.title = element_blank(),
          legend.key.size = unit(0.2, "cm"),
          legend.justification.inside = c(1, 1),
          legend.box.just = "right",
          legend.background = element_rect(color = "grey20", fill = "white", linewidth = 0.25),
          legend.margin = margin(2, 2, 2, 2),
          strip.text.x = element_text(size = 7, hjust = 0.5, face = "bold", lineheight = 1),
          plot.margin = margin(5, 3, 5, 3)
    )
}

# ---- Panel C (left): most common breeds among single-breed dogs ----
ntot <- length(indata %>% filter(single_breed) %>% pull(dog_id))

pd <- indata
pd <- pd %>% filter(single_breed) %>% inner_join(breedsizes) %>% group_by(breed, Size.Group) %>% count() %>%
  mutate(frac = n / ntot)
pd <- pd %>% ungroup() %>% arrange(-frac) %>% mutate(rank = row_number())

breeds <- pd %>% arrange(-rank) %>% pull(breed)
pd$breed <- factor(pd$breed, levels = breeds)
pd$Size.Group <- factor(pd$Size.Group, levels = size_levels)

# Shorter label for cavalier
yaxis <- pd %>% select(breed) %>% mutate(label = str_replace(breed_case(breed), "Cavalier", "Cav. "))

p <- ggplot(pd %>% filter(rank <= nbreeds_plotted), aes(x = frac, y = breed)) +
  geom_bar(aes(fill = Size.Group), alpha = 1, color = "#252525", linewidth = 0.25, stat = "identity", width = 0.75)
p <- p + scale_fill_manual(values = size_fill)
p <- p + scale_y_discrete("", breaks = yaxis$breed, labels = yaxis$label)
p <- p + scale_x_continuous("Fraction of single-breed dogs", breaks = c(0, 0.05, 0.1),
                            limits = lim_cover(c(0, 0.11), pd$frac[pd$rank <= nbreeds_plotted],
                                               "fig. S2 single-breed fractions"))
p <- p + theme_categ_y() + theme(axis.text.y = element_text(size = 6))
p_breed_top <- p
stat_note("fig. S2C (left): most common breeds among single-breed dogs (fraction of single-breed dogs)",
          pd %>% filter(rank <= nbreeds_plotted) %>% select(breed, n, frac) %>% as.data.frame())

# Single-breed fractions, for A
pd_single_vs_mixed <- pd %>% select(breed, frac_single = frac)

# ---- Panel C (right): breeds contributing most ancestry to mixed-breed dogs ----
pd <- indata
# Mixed-breed dogs with ancestry estimates (also the N in the x-axis title of A)
ntot <- pd %>% filter(!single_breed) %>% select(dog_id) %>% distinct() %>% filter(dog_id %in% anc$dog_id) %>%
  count() %>% pull(n)
n_mixed_anc <- ntot

# One row per mixed-breed dog and breed; ancestry as a fraction of all mixed-breed ancestry
pd <- pd %>% filter(!single_breed) %>% select(dog_id) %>% inner_join(anc) %>% left_join(breedsizes)
tot <- sum(pd$pct)
pd <- pd %>% group_by(breed) %>% summarize(frac = sum(pct) / tot) %>% arrange(desc(frac))
pd <- pd %>% left_join(breedsizes)
pd <- pd %>% ungroup() %>% arrange(-frac) %>% mutate(rank = row_number())

breeds <- pd %>% arrange(-rank) %>% pull(breed)
pd$breed <- factor(pd$breed, levels = breeds)
pd$Size.Group <- factor(pd$Size.Group, levels = size_levels)

p <- ggplot(pd %>% filter(rank <= nbreeds_plotted), aes(x = frac, y = breed)) +
  geom_bar(aes(fill = Size.Group), alpha = 1, color = "#252525", linewidth = 0.25, stat = "identity", width = 0.75)
p <- p + scale_fill_manual(values = size_fill)
yaxis <- pd %>% select(breed) %>% mutate(label = breed_case(breed))   # breed-name casing policy (util.cleaning.R)
p <- p + scale_y_discrete("", breaks = yaxis$breed, labels = yaxis$label)
p <- p + scale_x_continuous("Fraction of mixed-breed dog ancestry", breaks = c(0, 0.05, 0.1),
                            limits = lim_cover(c(0, 0.11), pd$frac[pd$rank <= nbreeds_plotted],
                                               "fig. S2 mixed-breed ancestry"))
p <- p + theme_categ_y() + theme(axis.text.y = element_text(size = 6))
p_mixed_top <- p
stat_note("fig. S2C (right): breeds contributing most mixed-breed ancestry (fraction of all mixed-breed ancestry)",
          pd %>% filter(rank <= nbreeds_plotted) %>% select(breed, frac) %>% as.data.frame())

# Single- and mixed-breed fractions by breed, for A
pd_single_vs_mixed <- pd %>% select(breed, frac_mixed = frac) %>% inner_join(pd_single_vs_mixed)

# Two-sided permutation P value for a Spearman correlation, as figure text: "perm. p = x" with
# x = (count of |permuted rho| >= |observed rho| + 1) / (permutations + 1); when no permuted rho
# is as extreme as the observed one, "perm. p < 1/n" (n permutations). Numbers formatted "10⁻⁵"
# rather than "1e-05".
perm_p_label <- function(perm_stats, estimate) {
  b <- sum(abs(perm_stats) >= abs(estimate))
  n <- length(perm_stats)
  if (b == 0) paste0("perm. p < ", fmt_sci(1 / n, digits = 1))
  else paste0("perm. p = ", fmt_sci((b + 1) / (n + 1), digits = 1))
}

n_single_dap <- (dog_counts_dap %>% filter(single_breed) %>% pull(n))[1]

# ---- Panel B: breed frequency, Darwin's Ark vs Dog Aging Project single-breed dogs ----
ntot_single <- indata %>% filter(single_breed) %>% select(dog_id) %>% distinct() %>% count() %>% pull(n)

# Darwin's Ark single-breed dogs: data S12 gives fractions only, so the number of
# dogs is the denominator that makes every fraction a whole number of dogs
f_da <- as.numeric(darwinsArk$frac_single_breed)
f_da <- f_da[!is.na(f_da) & f_da > 0]
n_da_single <- round(1 / min(f_da))
if (max(abs(f_da * n_da_single - round(f_da * n_da_single))) > 1e-3)
  stop("Darwin's Ark single-breed fractions are not whole numbers of dogs for N = ", n_da_single)

pdSource <- indata %>% filter(single_breed) %>% select(dog_id, breed) %>% group_by(breed) %>% count()
pdSource <- pdSource %>% mutate(source = "seqDAP") %>% mutate(frac = n / ntot_single) %>% select(-n)
pdSource <- pdSource %>%
  bind_rows(darwinsArk %>% select(breed, frac = frac_single_breed) %>% mutate(source = "DA"))
pdSource <- pdSource %>% left_join(breedsizes %>% select(breed, Size.Group) %>% distinct())
pdSource <- pdSource %>% filter(!is.na(Size.Group)) %>% distinct()

# One row per breed
pd <- pdSource %>% select(source, Size.Group, breed, frac) %>% pivot_wider(names_from = source, values_from = frac)
pd <- pd %>% replace_na(list(DA = 0, seqDAP = 0))
pd$Size.Group <- factor(pd$Size.Group, levels = size_levels)
pd <- pd %>% filter(!is.na(Size.Group))

ct <- cor.test(pd$DA, pd$seqDAP, method = "spearman")
cor_val <- round(ct$estimate, 3)
set.seed(seed_perm_B)
perm_stats_B <- replicate(n_perm, {
  cor(pd$DA, sample(pd$seqDAP), method = "spearman", use = "complete.obs")
})
label_text <- paste0("Spearman's rho = ", cor_val, "\n", perm_p_label(perm_stats_B, ct$estimate))
stat_message("Main text, fig. S2B: Darwin's Ark vs Dog Aging Project single-breed fractions (", n_perm, " permutations): ",
             gsub("\n", "; ", label_text))

p <- ggplot(pd, aes(x = DA, y = seqDAP))
p <- p + geom_abline(linetype = 2, linewidth = 0.25)
p <- p + geom_point(aes(color = Size.Group, fill = Size.Group, shape = Size.Group), size = 1.25)
# Label the most frequent breeds, to the left of the points
p <- p + ggrepel::geom_text_repel(
  data = pd %>% filter(seqDAP > label_min_frac | DA > label_min_frac),
  aes(label = str_replace(breed_case(breed), " ", "\n"), color = Size.Group),
  size = repel_mm,
  lineheight = 0.9,
  hjust = 1,
  nudge_x = -0.005,
  direction = "y",   # repel vertically only
  box.padding = 0.3,
  point.padding = 0.1,
  max.overlaps = Inf,
  segment.size = 0.2,
  show.legend = FALSE, seed = seed_repel
)
p <- p + annotate("text", x = 0, y = Inf, label = label_text, hjust = 0, vjust = 1.5, size = 2.25, lineheight = 1)
p <- p + scale_color_manual(values = size_dark)
p <- p + scale_fill_manual(values = size_dark)
p <- p + scale_shape_manual(values = c(16, 17, 15, 18, 3, 8))
p <- p + scale_y_continuous(paste0("Dog Aging Project single-breed (N=", n_single_dap, ")"),
                            limits = lim_cover(c(0, 0.12), pd$seqDAP, "fig. S2 DAP single-breed"),
                            breaks = c(0, 0.04, 0.08, 0.12))
p <- p + scale_x_continuous(paste0("Darwin's Ark single-breed (N=", n_da_single, ")"),
                            limits = lim_cover(c(0, 0.12), pd$DA, "fig. S2 Darwin's Ark"),
                            breaks = c(0, 0.04, 0.08, 0.12))
p <- p + theme_quant()
pcompare_single <- p

# ---- Panel A: single-breed fraction vs mixed-breed ancestry fraction ----
pd <- pd_single_vs_mixed %>% left_join(breedsizes)
pd$Size.Group <- factor(pd$Size.Group, levels = size_levels)
pd <- pd %>% filter(!is.na(Size.Group))

ct <- cor.test(pd$frac_single, pd$frac_mixed, method = "spearman")
cor_val <- round(ct$estimate, 3)
set.seed(seed_perm_A)
perm_stats_A <- replicate(n_perm, {
  cor(pd$frac_single, sample(pd$frac_mixed), method = "spearman", use = "complete.obs")
})
label_text <- paste0("Spearman's rho = ", cor_val, "\n", perm_p_label(perm_stats_A, ct$estimate))
stat_message("Main text, fig. S2A: single-breed fraction vs mixed-breed ancestry fraction (", n_perm, " permutations): ",
             gsub("\n", "; ", label_text))

p <- ggplot(pd, aes(x = frac_mixed, y = frac_single))
p <- p + geom_abline(linetype = 2, linewidth = 0.25)
p <- p + geom_point(aes(color = Size.Group, fill = Size.Group, shape = Size.Group), size = 1.25)
# Label the most frequent breeds
p <- p + geom_text_repel(
  data = pd %>% filter(frac_single > label_min_frac | frac_mixed > label_min_frac),
  aes(label = str_replace(breed_case(breed), " ", "\n"), color = Size.Group),
  size = repel_mm,
  lineheight = 0.9,
  box.padding = 0.3,
  point.padding = 0.1,
  max.overlaps = Inf,
  segment.size = 0.2, show.legend = FALSE, seed = seed_repel
)
p <- p + annotate("text", x = 0, y = Inf, label = label_text, hjust = 0, vjust = 1.5, size = 2.25, lineheight = 1)
p <- p + scale_color_manual(values = size_dark)
p <- p + scale_fill_manual(values = size_dark)
p <- p + scale_shape_manual(values = c(16, 17, 15, 18, 3, 8))
p <- p + scale_y_continuous(paste0("Dog Aging Project single-breed (N=", n_single_dap, ")"),
                            limits = lim_cover(c(0, 0.12), pd$frac_single, "fig. S2 single-breed"),
                            breaks = c(0, 0.04, 0.08, 0.12))
p <- p + scale_x_continuous(paste0("Dog Aging Project mixed-breed (N=", n_mixed_anc, ")"),
                            limits = lim_cover(c(0, 0.12), pd$frac_mixed, "fig. S2 mixed-breed"),
                            breaks = c(0, 0.04, 0.08, 0.12))
p <- p + theme_quant()
pcompare_withinDAP <- p
print(pcompare_withinDAP)   # drawing it here uses random numbers that fix the ggrepel label layout of the saved figure

# ---- Panel D: measured body weight vs weight predicted from breed ----
# One facet per set (single-breed dogs, mixed-breed dogs, complex mixes); adult dogs. The dogs and
# their predicted weights are those of table S1 (same rules as the table; the per-dog values are
# not stored in it). Each facet shows the 1:1 line (dashed), a least-squares line (red), and n and
# R² of the table S1 model (weight ~ predicted weight + sex status + age), read from table S1
# (raw_S1_SIZE_PRED), and the slope of that least-squares line.
# Built in its own environment so its objects (pd, p, anc, ...) do not overwrite the ones above.
p_size_pred <- local({
  breed_wt <- standardize_breed_names(raw_S12_BREED_PHENOS, breed) %>%
    transmute(breed, breed_wt = as.numeric(breed.weight.kg)) %>%
    filter(!is.na(breed_wt)) %>%
    distinct(breed, .keep_all = TRUE)

  # ancestry estimates, used for mixed-breed dogs, as in table S1
  anc <- dog_ancestry() %>%
    transmute(dog_id = as.integer(dog_id), breed, pct)

  # Mixed-breed dogs: ancestry-weighted mean of breed weights
  pred_anc <- anc %>%
    inner_join(breed_wt, by = "breed") %>%
    group_by(dog_id) %>%
    summarize(pred_anc = sum(pct * breed_wt) / sum(pct), .groups = "drop")

  dogs <- standardize_breed_names(raw_S14_SEQ_DOGS, standardized_breed) %>%
    transmute(
      dog_id,
      single_breed = as.logical(single_breed),
      age          = as.numeric(Estimated_Age_Years_at_HLES),
      weight       = as.numeric(weight_kg),
      sex,
      sterilization_status,
      max_anc      = as.numeric(max_percent_ancestry),
      breed        = standardized_breed
    ) %>%
    filter(single_breed | !is.na(max_anc)) %>%   # mixed-breed dogs need ancestry estimates
    filter(age > min_adult_age, !is.na(weight), !is.na(sex), !is.na(sterilization_status)) %>%
    left_join(breed_wt, by = "breed") %>%
    left_join(pred_anc, by = "dog_id") %>%
    mutate(
      # single-breed dogs: their breed's standard weight (left out if it has none), as in table S1
      pred_weight = if_else(single_breed, breed_wt, pred_anc)
    ) %>%
    filter(!is.na(pred_weight))

  set_levels <- c("Single-breed dogs", "Mixed-breed dogs", "Complex mixes")
  pd <- bind_rows(
    dogs %>% filter(single_breed)                              %>% mutate(set = set_levels[1]),
    dogs %>% filter(!single_breed)                             %>% mutate(set = set_levels[2]),
    dogs %>% filter(!single_breed, max_anc <= complex_max_anc) %>% mutate(set = set_levels[3])
  ) %>% mutate(set = factor(set, levels = set_levels))

  # n and R² of each set from table S1 (rows in the order single-breed, mixed-breed, complex mixes);
  # printed to the stats log with the slope of each facet's least-squares line
  s1 <- raw_S1_SIZE_PRED %>% filter(term == "pred_weight") %>%
    transmute(n = as.numeric(n), r2 = as.numeric(r2))
  stopifnot(nrow(s1) == length(set_levels))
  stats <- pd %>%
    group_by(set) %>%
    summarize(n_dogs = n(), slope = coef(lm(weight ~ pred_weight))[2], .groups = "drop") %>%
    bind_cols(s1) %>%
    mutate(label = sprintf("n = %s\nR² = %.2f\nslope = %.2f", format(n, big.mark = ","), r2, slope))
  print(stats)
  if (!identical(stats$n_dogs, as.integer(stats$n)))
    stop("Panel D dogs per set (", paste(stats$n_dogs, collapse = ", "), ") differ from table S1 n (",
         paste(stats$n, collapse = ", "), ")")

  lim <- c(0, ceiling(max(pd$weight, pd$pred_weight) / 10) * 10)

  ggplot(pd, aes(pred_weight, weight)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3, color = "grey40") +
    geom_point(shape = 16, size = 0.4, alpha = 0.2, color = "#2171b5") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.5, color = "#D7301F") +
    geom_text(data = stats, aes(x = lim[1] + 2, y = lim[2], label = label),
              hjust = 0, vjust = 1, size = txt_mm, lineheight = 0.9, inherit.aes = FALSE) +
    facet_wrap(~ set, nrow = 1) +
    scale_x_continuous("Weight predicted from breed (kg)", limits = lim, expand = expansion(mult = 0.01)) +
    scale_y_continuous("Measured weight (kg)", limits = lim, expand = expansion(mult = 0.01)) +
    coord_equal() +
    theme_cowplot(8) +
    theme(strip.background = element_rect(fill = "white", color = NA),
          strip.text = element_text(face = "bold", size = 7),
          axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
          panel.grid.major = element_line(linewidth = 0.2, color = "grey90"))
})

# ---- Assemble and save ----
# Rows: A-B (breed-frequency comparisons), C (top breeds: single-breed, mixed-breed),
# D (weight predicted from breed)
row1 <- plot_grid(pcompare_withinDAP, pcompare_single, labels = c("A", "B"), nrow = 1, label_size = sci_panel_pt)
row2 <- plot_grid(p_breed_top, p_mixed_top, labels = c("C", ""), nrow = 1, label_size = sci_panel_pt)
row3 <- plot_grid(p_size_pred, labels = c("D"), nrow = 1, label_size = sci_panel_pt)

grid <- plot_grid(row1, row2, row3, nrow = 3, rel_heights = row_h)
ggsave(plot = grid, filename = outpdf, width = fig_w, height = sum(row_h), device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot = grid, filename = outpng, width = fig_w, height = sum(row_h), dpi = 300, bg = "white")
save_sci_svg(grid, outpdf, width = fig_w, height = sum(row_h))

stats_end()
