# plot_fig_S4_REF_RANGES.R
# Clinical analyte values against two reference intervals, one panel per analyte, and the
# statistics on these values quoted in the text.
#
# Produces: fig. S4 (all panels); statistics sections A-G in the stats log
# Reads:    ../figure_input_data/DAP_supp_data.rds (raw_S6_REF_RANGES, data S6);
#           ../figure_input_data/longitudinal_ldat.rds (longitudinalData2.addingCBC_chem_data5)
# Writes:   ../figures_pdf|png|svg/fig_S4_REF_RANGES.*;
#           ../figures_stats/plot_fig_S4_REF_RANGES.stats.txt
# Run after: none (data S6 is in DAP_supp_data.rds)
#
# Each panel has two boxes: all dogs at their first blood draw (the value used as the
# phenotype) and dogs that died during follow-up at their last blood draw.
#   - Testing-laboratory interval (Texas A&M, which measured our samples): light green area.
#   - Healthy range (mean +/- 2 SD in the Mars Petcare Biobank cohort of healthy pet dogs;
#     data S6, MARS_healthy_lower / _upper; given only for analytes whose values are comparable
#     between the cohorts and whose mean - 2 SD is not below 0, Supplementary Methods): purple
#     bar above the boxes, with a purple triangle at that cohort's median. The x axis extends
#     to show the whole range.
#   - Beside each box: % of dogs within the healthy range (purple), or, for analytes without
#     one, within the Texas A&M interval (green).
# A key above the panels explains both.

source("util.cleaning.R")   # stats_begin(), sentence_case_raw_labels(), load_ldat_rds(), save_sci_svg()
stats_begin("plot_fig_S4_REF_RANGES")   # stats output -> ../figures_stats/plot_fig_S4_REF_RANGES.stats.txt

# ---- Settings ----
outpdf <- file.path(local_dir, "figures_pdf", "fig_S4_REF_RANGES.pdf")
outpng <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))
fig_label <- "fig. S4"   # this figure, as named in the stats log

# Layout: 3 columns of panels, so each panel is wide and short. The page height is fixed,
# so a larger gap between rows makes each panel shorter; raise fig_height for taller panels.
n_col       <- 3
fig_width   <- 6.5   # inches
fig_height  <- 6.25  # inches (supplementary figures at most 6.5 x 7.5 in)
panel_gap_y <- 3     # pt between rows of panels (smaller leaves more height for each panel)
key_h       <- 0.36  # inches: key above the panels (taken out of fig_height)
# Panel titles are shifted left by strip_shift so they line up with the left edge of the y axis
# labels ("died, last draw (n)"); increase if titles start right of the labels, decrease if left
strip_shift <- 52    # pt
bar_gap     <- 0.72  # healthy-range bar: drawn as a row of its own, this far above the top box (rows are 1 apart)
seed_jitter <- 1     # vertical jitter of the points

ref_col   <- "#238b45"   # testing-laboratory interval: % labels
ref_fill  <- "#c7e9c0"; ref_alpha <- 0.35   # testing-laboratory interval: light green area
ref_edge  <- "#74c476"   # thin lines at the interval limits: slightly darker green
mars_col  <- "#762a83"   # healthy range (purple: distinct from green, also for red-green colour blindness)
pct_mm    <- 5.5 / ggplot2::.pt   # percentages beside the boxes: 5.5 pt

# Tolerance for values that sit exactly on an interval limit (back-transforming leaves tiny
# floating-point errors); the same tolerance as the counts in data S6
eps <- 1e-9

# Statistics
many_outside <- 10    # an analyte has "many dogs outside" an interval above this % of dogs with a value
shift_cut    <- 0.5   # |median shift| >= this (Mars SD units): a systematic difference between cohorts
bili         <- "krt_cp_bilirubin_total_value"   # total bilirubin
bili_cut     <- 1.0   # mg/dL: total bilirubin level associated with liver disease in humans

# ---- Load data ----
if (!exists("raw_S6_REF_RANGES")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))
  rm(dat)
}
sentence_case_raw_labels()   # trait labels in sentence case (runs even if dat is already loaded)
need <- c("blood_trait", "group", "blood_draw", "MARS_ri_lower", "MARS_ri_upper",
          "MARS_healthy_lower", "MARS_healthy_upper", "MARS_healthy_source",
          "DAP_n", "DAP_median", "DAP_low", "DAP_normal", "DAP_high", "DAP_pct_within_MARS_healthy",
          "MARS_n", "MARS_median", "MARS_pct_normal")
if (!all(need %in% names(raw_S6_REF_RANGES)) || !"Surviving dogs" %in% raw_S6_REF_RANGES$group)
  stop("raw_S6_REF_RANGES lacks columns or rows (missing columns: ",
       paste(setdiff(need, names(raw_S6_REF_RANGES)), collapse = ", "),
       ") in DAP_supp_data.rds")
raw_S6_REF_RANGES <- s6_dap_pct(raw_S6_REF_RANGES)   # % of our dogs below / within / above the Antech interval, from the counts

ldat <- as_tibble(load_ldat_rds("longitudinalData2.addingCBC_chem_data5"))
# Reference intervals of the testing laboratory: one row per analyte; analytes
# with no interval (relative white-cell counts) are dropped
ref <- raw_S6_REF_RANGES %>%
  filter(!is.na(lower), !is.na(upper)) %>%
  distinct(blood_trait, phenotype_description, unit, lower, upper, transformation)
stopifnot(!anyDuplicated(ref$blood_trait))

# ---- Values: all dogs at the first draw, dogs that died at the last draw ----
# `death` is "Dead" only on a dog's final row, so define deceased per dog
dead_ids <- ldat %>% filter(death == "Dead") %>% distinct(dog_id) %>% pull(dog_id)

first_draw <- ldat %>% group_by(dog_id) %>% filter(tstart == min(tstart)) %>% ungroup()
last_draw  <- ldat %>% group_by(dog_id) %>% filter(tstop  == max(tstop))  %>% ungroup()
stopifnot(!anyDuplicated(first_draw$dog_id), !anyDuplicated(last_draw$dog_id))

missing_traits <- setdiff(ref$blood_trait, names(ldat))
if (length(missing_traits) > 0) stop("Not found in ldat: ", paste(missing_traits, collapse = ", "))

# Long format in clinical units (ldat values are sqrt- or log-transformed), with a
# flag for values outside the testing laboratory's interval
to_long <- function(d) {
  d %>%
    select(dog_id, all_of(ref$blood_trait)) %>%
    mutate(across(-dog_id, ~ suppressWarnings(as.numeric(as.character(.x))))) %>%
    pivot_longer(-dog_id, names_to = "blood_trait", values_to = "value") %>%
    filter(!is.na(value)) %>%
    inner_join(ref %>% select(blood_trait, transformation, lower, upper), by = "blood_trait") %>%
    mutate(value   = case_when(transformation == "sqrt" ~ value^2,
                               transformation == "log"  ~ exp(value),
                               TRUE                     ~ value),
           outlier = value < lower - eps | value > upper + eps) %>%
    select(-transformation, -lower, -upper)
}

pd <- bind_rows(
  to_long(first_draw) %>% mutate(group = "All dogs"),
  to_long(last_draw)  %>% filter(dog_id %in% dead_ids) %>% mutate(group = "Deceased dogs")
)

# Check against the supplementary table: dogs within the interval must match
# data S6 (all dogs at the first draw, deceased dogs at the last draw)
expected <- raw_S6_REF_RANGES %>%
  filter((group == "All dogs" & blood_draw == "first") |
         (group == "Deceased dogs" & blood_draw == "last")) %>%
  select(group, blood_trait, normal)
chk <- pd %>%
  group_by(group, blood_trait) %>%
  summarize(n_within = sum(!outlier), .groups = "drop") %>%
  left_join(expected, by = c("group", "blood_trait")) %>%
  filter(is.na(normal) | n_within != normal)
if (nrow(chk) > 0) {
  print(chk, n = Inf)
  stop("Counts within the reference interval do not match Data S6 (rows above).")
}
message("Check passed: counts match Data S6.")

# ---- Panel titles and labels ----
# Panel titles: analyte name (unit), bold; panels in alphabetical order
ref <- ref %>%
  mutate(label = paste0(str_replace_all(phenotype_description, "_", " "),
                        if_else(is.na(unit) | unit == "", "", paste0(" (", unit, ")")))) %>%
  arrange(label) %>%
  mutate(facet_label = paste0("**", label, "**"))
ref_pd <- ref %>% mutate(facet_label = factor(facet_label, levels = ref$facet_label))

# Healthy range (already in the units used here), and the % of all dogs at the first draw
# within it (data S6). Percentages that round to 100 but are below it print as >99%.
mars_pd <- raw_S6_REF_RANGES %>%
  filter(group == "All dogs", blood_draw == "first") %>%   # the percentage printed is for all dogs at the first draw
  filter(!is.na(MARS_healthy_lower)) %>%   # analytes with a healthy range
  transmute(blood_trait,
            lower = as.numeric(MARS_healthy_lower), upper = as.numeric(MARS_healthy_upper),
            median = as.numeric(MARS_median),   # median of the healthy cohort
            pct = as.numeric(DAP_pct_within_MARS_healthy),
            pct_text = if_else(pct < 100 & round(pct) == 100, ">99%", paste0(round(pct), "%"))) %>%
  inner_join(ref %>% select(blood_trait, facet_label), by = "blood_trait") %>%
  filter(!is.na(lower), !is.na(upper)) %>%
  mutate(facet_label = factor(facet_label, levels = ref$facet_label))
stat_message("Main text and fig. S4: ", nrow(mars_pd), " analytes with a healthy-range bar")

pd <- pd %>%
  left_join(ref %>% select(blood_trait, facet_label), by = "blood_trait") %>%
  mutate(facet_label = factor(facet_label, levels = ref$facet_label),
         group = factor(group, levels = c("Deceased dogs", "All dogs")))   # all dogs drawn on top

# y axis labels with the draw and the number of dogs, per analyte
pd <- pd %>%
  add_count(blood_trait, group, name = "n_group") %>%
  mutate(ylab = paste0(if_else(group == "Deceased dogs", "died, last draw", "all, first draw"),
                       " (", n_group, ")"))
ylab_levels <- pd %>% distinct(group, ylab) %>% arrange(group) %>% pull(ylab) %>% unique()
pd <- pd %>% mutate(ylab = factor(ylab, levels = ylab_levels))

# % of each group within the range each analyte is judged against, printed beside each box:
# all dogs at the first draw, and dogs that died at their last draw (data S6); whole
# percentages, bold. Purple: within the healthy range (analytes that have one,
# DAP_pct_within_MARS_healthy); green: within the Texas A&M interval (all other analytes).
frac_box <- raw_S6_REF_RANGES %>%
  filter((group == "All dogs" & blood_draw == "first") | (group == "Deceased dogs" & blood_draw == "last")) %>%
  mutate(across(any_of(c("low", "normal", "high")), ~ suppressWarnings(as.numeric(.x)))) %>%
  transmute(blood_trait, group,
            pct_hr   = as.numeric(DAP_pct_within_MARS_healthy),
            pct_tamu = if_else(!is.na(lower) & !is.na(upper) & (low + normal + high) > 0,
                               100 * normal / (low + normal + high), NA_real_),
            range    = if_else(!is.na(pct_hr), "healthy range", "Texas A&M interval"),
            pct      = if_else(!is.na(pct_hr), pct_hr, pct_tamu)) %>%
  filter(!is.na(pct)) %>%
  inner_join(pd %>% distinct(blood_trait, facet_label, group, ylab) %>% mutate(group = as.character(group)),
             by = c("blood_trait", "group")) %>%
  mutate(frac_text = if_else(pct < 100 & round(pct) == 100, ">99%", paste0(round(pct), "%")))   # whole %; just under 100 prints as >99%
stat_note(paste0("Main text (creatinine, blood urea nitrogen, potassium, sodium-potassium ratio, chloride) and ",
                 fig_label, ": % within the range each analyte is judged against ",
                 "(purple: healthy range; green: Texas A&M interval)"),
          as.data.frame(frac_box %>% select(blood_trait, range, group, pct) %>% pivot_wider(names_from = group, values_from = pct) %>%
                          arrange(range, blood_trait)))
# Expected range (healthy range where it applies, otherwise the Texas A&M interval): values
# within it, pooled over analytes, and the median and range of the % of dogs within it across
# analytes; all dogs at the first draw, and dogs that died and surviving dogs at the last draw
exp_tab <- raw_S6_REF_RANGES %>%
  filter((group == "All dogs" & blood_draw == "first") | (blood_draw == "last" & group %in% c("Deceased dogs", "Surviving dogs"))) %>%
  mutate(across(any_of(c("low", "normal", "high", "DAP_below_MARS_healthy", "DAP_within_MARS_healthy",
                         "DAP_above_MARS_healthy")), ~ suppressWarnings(as.numeric(.x))),
         has_hr = !is.na(DAP_within_MARS_healthy),
         n_exp  = if_else(has_hr, DAP_below_MARS_healthy + DAP_within_MARS_healthy + DAP_above_MARS_healthy, low + normal + high),
         within = if_else(has_hr, DAP_within_MARS_healthy, normal)) %>%
  filter(!is.na(lower), !is.na(upper), n_exp > 0) %>%
  mutate(pct = 100 * within / n_exp)
exp_sum <- exp_tab %>% group_by(group, blood_draw) %>%
  summarize(analytes = n(), with_healthy_range = sum(has_hr), values = sum(n_exp), within = sum(within),
            pooled_pct_within = round(100 * within / values, 1),
            median_pct_within = round(median(pct), 1), min_pct = round(min(pct), 1), max_pct = round(max(pct), 1),
            .groups = "drop")
old_width <- options(width = 250)
stat_note(paste("Main text: expected range (healthy range where it applies, otherwise the Texas A&M interval): % within it",
                "(all dogs, first draw: median_pct_within; deceased vs surviving dogs, last draw: pooled_pct_within)"),
          as.data.frame(exp_sum))
options(old_width)

# ---- Theme ----
theme_boxes <- function() {
  theme_cowplot(8) %+replace%
    theme(
      axis.title.x       = element_text(size = 7, face = "bold"),
      axis.title.y       = element_blank(),
      axis.text.y        = element_text(size = 6, hjust = 0),
      axis.text.x        = element_text(size = 6),
      panel.grid.major.x = element_blank(),   # no vertical grid lines
      axis.ticks.y       = element_blank(),
      legend.position    = "none",
      axis.line.y        = element_blank(),
      axis.line.x        = element_line(linewidth = 0.25),
      axis.ticks.x       = element_line(linewidth = 0.25),
      strip.background   = element_rect(fill = "white", color = NA),
      strip.text         = ggtext::element_markdown(color = "black", hjust = 0, vjust = 0,
                                                    size = 6, lineheight = 1.4,
                                                    margin = margin(b = 0, l = -strip_shift)),   # b = 0: titles sit close to their panel
      strip.clip         = "off",
      plot.margin        = margin(t = 5, r = 5, l = 5, b = 5),
      panel.spacing.y    = unit(panel_gap_y, "pt"),
      panel.spacing.x    = unit(6, "pt")
    )
}

# ---- Figure: horizontal boxplots, Texas A&M interval shaded green ----

p <- ggplot(pd, aes(x = value, y = ylab))
p <- p + geom_rect(data = ref_pd, inherit.aes = FALSE,
                   aes(ymin = -Inf, ymax = Inf, xmin = lower, xmax = upper),
                   fill = ref_fill, alpha = ref_alpha)                  # testing laboratory interval (light: secondary to the healthy range)
p <- p + geom_vline(data = ref_pd %>% select(facet_label, lower, upper) %>%
                      pivot_longer(c(lower, upper), values_to = "xint"),
                    aes(xintercept = xint), linewidth = 0.25, color = ref_edge)   # interval limits
p <- p + geom_point(aes(alpha = outlier),
                    position = position_jitter(width = 0, height = 0.08, seed = seed_jitter),   # narrow band: the median line shows above and below it
                    shape = 16, size = 0.35, color = "grey30")
p <- p + scale_alpha_manual(values = c("FALSE" = 0.4, "TRUE" = 0.6), guide = "none")
p <- p + geom_boxplot(fill = NA, width = 0.5, linewidth = 0.25, outlier.shape = NA)
p <- p + geom_text(data = frac_box %>% filter(range == "healthy range"), aes(y = ylab, x = Inf, label = frac_text),
                   hjust = 1.1, vjust = 0.5, size = pct_mm, color = mars_col, fontface = "bold")   # % within the healthy range
p <- p + geom_text(data = frac_box %>% filter(range == "Texas A&M interval"), aes(y = ylab, x = Inf, label = frac_text),
                   hjust = 1.1, vjust = 0.5, size = pct_mm, color = ref_col, fontface = "bold")    # no healthy range: % within the Texas A&M interval
# Healthy-range bar with end caps ("|---|"), drawn as a row of its own just above the top
# box. The x axis extends so the whole healthy range is shown.
val_range <- pd %>% group_by(blood_trait) %>%
  summarize(v_min = min(value, na.rm = TRUE), v_max = max(value, na.rm = TRUE),
            n_rows = n_distinct(ylab), .groups = "drop")
mars_pd <- mars_pd %>% inner_join(val_range, by = "blood_trait") %>%
  mutate(cut_lower = lower < v_min, cut_upper = upper > v_max,
         bar_y = n_rows + bar_gap)
mars_ends <- bind_rows(mars_pd %>% transmute(blood_trait, facet_label, bar_y, xint = lower),
                       mars_pd %>% transmute(blood_trait, facet_label, bar_y, xint = upper))   # a cap at both ends of every bar
stat_message(fig_label, ": healthy range (mean +/- 2 SD) drawn for ", nrow(mars_pd), " analytes",
             " (x axis extended to show it in full)", "; wider than the plotted values at the lower end for ",
             sum(mars_pd$cut_lower), " and at the upper end for ", sum(mars_pd$cut_upper))
p <- p + geom_segment(data = mars_pd, inherit.aes = FALSE,
                      aes(x = lower, xend = upper, y = bar_y, yend = bar_y),
                      linewidth = 0.54, color = mars_col, lineend = "butt")
p <- p + geom_point(data = mars_ends, inherit.aes = FALSE, aes(x = xint, y = bar_y),
                    shape = "|", size = 2.2, color = mars_col)
# median of the healthy cohort: purple triangle hanging from the bar
p <- p + geom_point(data = mars_pd %>% filter(!is.na(median)), inherit.aes = FALSE, aes(x = median, y = bar_y - 0.1),
                    shape = 25, size = 0.9, color = mars_col, fill = mars_col)
p <- p + scale_y_discrete(expand = expansion(add = c(0.5, bar_gap + 0.35)))   # room above the top box for the bar's row
p <- p + coord_cartesian(clip = "off")                             # bar and caps sit on the panel edge
p <- p + facet_wrap(~ facet_label, scales = "free", ncol = n_col)   # free y: N per group differs by analyte
p <- p + scale_x_continuous("Values",
                            expand = expansion(mult = c(0.05, 0.22)))   # room at right for the % labels; raise if labels overlap points
p <- p + theme_boxes()

# Key above the panels, one line each: the green area and the purple bar, with the meaning
# of its percentage
key <- ggdraw() +
  draw_grob(grid::rectGrob(x = 0.01, y = 0.83, width = 0.03, height = 0.22, just = "left",
                           gp = grid::gpar(fill = scales::alpha(ref_fill, ref_alpha), col = NA))) +
  draw_label("Reference interval of the Texas A&M testing laboratory; green %: dogs within it (for analytes without a healthy range)",
             x = 0.047, y = 0.83, hjust = 0, size = 6) +
  draw_line(x = c(0.01, 0.04), y = c(0.53, 0.53), color = mars_col, linewidth = 0.54) +
  draw_grob(grid::pointsGrob(x = 0.025, y = 0.46, pch = 25, size = grid::unit(1.8, "pt"), default.units = "npc",
                             gp = grid::gpar(col = mars_col, fill = mars_col))) +
  draw_label("Median and healthy range (mean \u00b1 2 SD) in the Mars Biobank cohort of healthy dogs, when used; purple %: dogs within it",
             x = 0.047, y = 0.50, hjust = 0, size = 6)
p_out <- plot_grid(key, p, ncol = 1, rel_heights = c(key_h, fig_height - key_h))

ggsave(plot = p_out, filename = outpdf, width = fig_width, height = fig_height, device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot = p_out, filename = outpng, width = fig_width, height = fig_height, dpi = 300, bg = "white")
save_sci_svg(p_out, outpdf, width = fig_width, height = fig_height)   # SVG copy in ../figures_svg

# ---- Statistics for the text ----
# Two sets of intervals, and every statistic says which: "Texas A&M" (the laboratory that
# tested our samples; data S6) and "Mars Petcare Biobank" (Alexander et al. 2026; MARS_ and
# DAP_ columns of data S6), whose mean +/- 2 SD is the healthy range used in the main text.
#   A  our dogs, first draw, Texas A&M intervals (all analytes with an interval)
#   B  our dogs, last draw, Texas A&M intervals: deceased vs surviving
#   B2 our dogs, last draw, healthy range: deceased vs surviving (main text); time from
#      the last draw to death
#   C  the analytes with an interval in both sets
#   D  per analyte: dogs within the Texas A&M interval and within the healthy range
#   E  total bilirubin above bili_cut
#   F  systematic differences between our dogs and the Mars Petcare Biobank cohort
#   G  all dogs at the first draw against the healthy range
# Percentages are of dogs with a value for that analyte, rounded to one decimal place.
lab_tab <- as_tibble(raw_S6_REF_RANGES)
# rows with a Mars Petcare Biobank interval
pmc_tab <- lab_tab %>% filter(!is.na(MARS_ri_lower)) %>%
  select(blood_trait, group, blood_draw, measure_MARS, starts_with("MARS_"), starts_with("DAP_"))
# Our dogs against the Texas A&M intervals (analytes with an interval)
lab <- lab_tab %>%
  filter(!is.na(lower), !is.na(upper)) %>%
  mutate(across(c(lower, upper, low, normal, high), as.numeric),
         n          = low + normal + high,           # dogs with a value
         pct_low    = round(100 * low    / n, 1),
         pct_normal = round(100 * normal / n, 1),
         pct_high   = round(100 * high   / n, 1))

# Our dogs (all dogs, first draw) against the Mars Petcare Biobank intervals, and the
# Mars Petcare Biobank dogs against the same intervals
pmc <- pmc_tab %>%
  filter(group == "All dogs", blood_draw == "first") %>%
  mutate(across(c(starts_with("DAP_"), starts_with("MARS_") & !ends_with("_source")), as.numeric))
stopifnot(nrow(pmc) > 0, !anyDuplicated(pmc$blood_trait))

# ---- Helpers ----
fmt  <- function(x, digits = 1) formatC(x, format = "f", digits = digits)
stat <- function(section, statistic, dogs, intervals, value, detail = "")
  tibble(section = section, statistic = statistic, dogs = dogs, intervals = intervals,
         value = as.character(value), detail = detail)
LAB <- "Texas A&M"
PMC <- "Mars Petcare Biobank"

# ---- A. Our dogs, first blood draw, Texas A&M intervals (all analytes) ----
lab_first <- lab %>% filter(group == "All dogs", blood_draw == "first")
lowest    <- lab_first %>% arrange(pct_normal) %>% head(3)

stats_A <- bind_rows(
  stat("A", "Analytes with an interval", "our dogs, all, first draw", LAB, nrow(lab_first)),
  stat("A", "Dogs", "our dogs, all, first draw", LAB,
       paste(unique(lab_tab %>% filter(group == "All dogs", blood_draw == "first") %>%
                      mutate(across(c(low, normal, high, `NA`), as.numeric)) %>%
                      transmute(t = low + normal + high + `NA`) %>% pull(t)), collapse = ", "),
       paste0("with a value, per analyte: ", min(lab_first$n), " to ", max(lab_first$n))),
  stat("A", "% of dogs within the interval, median across analytes", "our dogs, all, first draw", LAB,
       fmt(median(lab_first$pct_normal)),
       paste0("range ", fmt(min(lab_first$pct_normal)), " to ", fmt(max(lab_first$pct_normal)))),
  stat("A", paste0("Analytes with more than ", many_outside, "% of dogs outside the interval"),
       "our dogs, all, first draw", LAB,
       paste(sum(100 - lab_first$pct_normal > many_outside), "of", nrow(lab_first))),
  stat("A", "Analytes with the fewest dogs within the interval", "our dogs, all, first draw", LAB,
       "",
       paste0(lowest$phenotype_description, ": ", fmt(lowest$pct_normal), "% within, ",
              fmt(lowest$pct_low), "% below, ", fmt(lowest$pct_high), "% above", collapse = "; "))
)

# ---- B. Our dogs, last blood draw, Texas A&M intervals: deceased vs surviving dogs ----
last_summary <- lab %>%
  filter(blood_draw == "last", group %in% c("Deceased dogs", "Surviving dogs")) %>%
  group_by(group) %>%
  summarize(n_analytes        = n(),
            pooled_pct_within = 100 * sum(normal) / sum(n),     # all values pooled across analytes
            median_pct_within = median(pct_normal),             # median across analytes
            min_pct_within    = min(pct_normal),
            max_pct_within    = max(pct_normal),
            .groups = "drop")
n_dogs_last <- lab_tab %>%
  filter(blood_draw == "last", group %in% c("Deceased dogs", "Surviving dogs")) %>%
  mutate(across(c(low, normal, high, `NA`), as.numeric)) %>%
  group_by(group) %>% summarize(dogs = paste(unique(low + normal + high + `NA`), collapse = ", "), .groups = "drop")

stats_B <- bind_rows(lapply(seq_len(nrow(last_summary)), function(i) {
  g    <- last_summary$group[i]
  dogs <- paste0("our dogs, ", tolower(sub(" dogs", "", g)), ", last draw")
  bind_rows(
    stat("B", "Dogs", dogs, LAB, n_dogs_last$dogs[n_dogs_last$group == g]),
    stat("B", "% of values within the interval, all analytes pooled", dogs, LAB,
         fmt(last_summary$pooled_pct_within[i]), paste0(last_summary$n_analytes[i], " analytes")),
    stat("B", "% of dogs within the interval, median across analytes", dogs, LAB,
         fmt(last_summary$median_pct_within[i]),
         paste0("range ", fmt(last_summary$min_pct_within[i]), " to ", fmt(last_summary$max_pct_within[i])))
  )
}))

# ---- B2. Our dogs, last blood draw, healthy range: deceased vs surviving dogs ----
# Healthy range: mean +/- 2 SD in the Mars Petcare Biobank cohort of healthy dogs
# (DAP_*_MARS_healthy columns of data S6). The main text uses the healthy range.
HR <- "healthy range (Mars Petcare Biobank mean +/- 2 SD; analytes that are equivalent and not skewed)"
hr_tab <- lab_tab %>%
  filter(blood_draw == "last", group %in% c("Deceased dogs", "Surviving dogs")) %>%
  mutate(across(c(DAP_below_MARS_healthy, DAP_within_MARS_healthy, DAP_above_MARS_healthy), as.numeric)) %>%
  filter(!is.na(DAP_within_MARS_healthy)) %>%
  mutate(n_hr = DAP_below_MARS_healthy + DAP_within_MARS_healthy + DAP_above_MARS_healthy,
         pct_within_hr = as.numeric(DAP_pct_within_MARS_healthy))   # per analyte, from data S6
if (nrow(hr_tab) == 0)
  stop("Data S6 in DAP_supp_data.rds has no healthy-range counts for the last draw")
hr_summary <- hr_tab %>% group_by(group) %>%
  summarize(n_analytes        = n(),
            pooled_pct_within = 100 * sum(DAP_within_MARS_healthy) / sum(n_hr),   # all values pooled across analytes
            median_pct_within = median(pct_within_hr),
            min_pct_within    = min(pct_within_hr),
            max_pct_within    = max(pct_within_hr), .groups = "drop")
# Time from the last blood draw to death (ldat: one row per blood draw, time in years since
# the first draw; a dead dog's final row starts at its last draw and ends at death)
gap <- ldat %>% filter(dog_id %in% dead_ids) %>% group_by(dog_id) %>% filter(tstop == max(tstop)) %>%
  ungroup() %>% mutate(gap = tstop - tstart) %>% pull(gap)
stats_gap <- stat("B2", "Time from the last blood draw to death (years), median", "our dogs, deceased", "",
                  fmt(median(gap)), paste0("IQR ", fmt(quantile(gap, 0.25)), " to ", fmt(quantile(gap, 0.75)),
                                           "; ", length(gap), " dogs"))

stats_B2 <- bind_rows(lapply(seq_len(nrow(hr_summary)), function(i) {
  dogs <- paste0("our dogs, ", tolower(sub(" dogs", "", hr_summary$group[i])), ", last draw")
  bind_rows(
    stat("B2", "% of values within the healthy range, all analytes pooled", dogs, HR,
         fmt(hr_summary$pooled_pct_within[i]), paste0(hr_summary$n_analytes[i], " analytes")),
    stat("B2", "% of dogs within the healthy range, median across analytes", dogs, HR,
         fmt(hr_summary$median_pct_within[i]),
         paste0("range ", fmt(hr_summary$min_pct_within[i]), " to ", fmt(hr_summary$max_pct_within[i]))))
}))
stats_B2 <- bind_rows(stats_gap, stats_B2)

# ---- C. The analytes with an interval in both sets ----
# One row per analyte. Columns are named <dogs>_<intervals>:
#   DAPdogs_TAMUint   our dogs against the Texas A&M interval
#   DAPdogs_MARSint   our dogs against the Mars Petcare Biobank interval
#   MARSdogs_MARSint   Mars Petcare Biobank dogs against the Mars Petcare Biobank interval
ref_cmp <- pmc %>%
  inner_join(lab_first %>%
               select(blood_trait, group, blood_draw, phenotype_description, unit,
                      TAMU_lower = lower, TAMU_upper = upper, lab_n = n,
                      DAPdogs_TAMUint = pct_normal),
             by = c("blood_trait", "group", "blood_draw")) %>%
  transmute(
    blood_trait, phenotype_description, unit,
    TAMU_lower, TAMU_upper,
    MARS_lower = MARS_ri_lower, MARS_upper = MARS_ri_upper,
    DAP_n = DAP_n, lab_n, DAP_median, MARS_n = MARS_n, MARS_median = MARS_median,
    DAPdogs_TAMUint,
    DAPdogs_MARSint = DAP_pct_normal,
    MARSdogs_MARSint = MARS_pct_normal,
    change_with_MARSint = DAPdogs_MARSint - DAPdogs_TAMUint,   # same dogs, MARS minus Texas A&M interval
    diff_MARSint        = DAPdogs_MARSint - MARSdogs_MARSint    # same interval, our dogs minus Mars Petcare Biobank dogs
  )
if (nrow(ref_cmp) != nrow(pmc))
  stop("Some analytes with a healthy-cohort interval have no Texas A&M reference interval in Data S6.")
if (any(ref_cmp$DAP_n != ref_cmp$lab_n))
  stop("The two tables count different numbers of dogs for some analytes.")

cat("\nC. Per analyte: % of dogs within the interval (", nrow(ref_cmp), " analytes with an interval in both sets),\n",
    "   ordered by % of our dogs within the Texas A&M interval.\n",
    "   DAPdogs = our dogs (all dogs, first draw); MARSdogs = Mars Petcare Biobank dogs;\n",
    "   TAMUint = Texas A&M interval; MARSint = Mars Petcare Biobank interval.\n", sep = "")
print(ref_cmp %>%
        arrange(DAPdogs_TAMUint) %>%
        transmute(analyte = phenotype_description,
                  TAMU_interval = paste(TAMU_lower, "-", TAMU_upper),
                  MARS_interval = paste(MARS_lower, "-", MARS_upper),
                  DAPdogs_TAMUint, DAPdogs_MARSint, MARSdogs_MARSint,
                  change_with_MARSint = round(change_with_MARSint, 1),
                  diff_MARSint        = round(diff_MARSint, 1)) %>%
        as.data.frame(),
      right = FALSE)

n_analytes <- nrow(ref_cmp)
DAPall     <- "our dogs, all, first draw"

stats_C <- bind_rows(
  stat("C", "Analytes with an interval in both sets", "", paste(LAB, "and", PMC), n_analytes),
  stat("C", "Dogs with a value (range across analytes)", "Mars Petcare Biobank dogs", "",
       paste(min(ref_cmp$MARS_n), "to", max(ref_cmp$MARS_n))),
  stat("C", "% of dogs within the interval, median across analytes", DAPall, LAB,
       fmt(median(ref_cmp$DAPdogs_TAMUint)),
       paste0("range ", fmt(min(ref_cmp$DAPdogs_TAMUint)), " to ", fmt(max(ref_cmp$DAPdogs_TAMUint)))),
  stat("C", "% of dogs within the interval, median across analytes", DAPall, PMC,
       fmt(median(ref_cmp$DAPdogs_MARSint)),
       paste0("range ", fmt(min(ref_cmp$DAPdogs_MARSint)), " to ", fmt(max(ref_cmp$DAPdogs_MARSint)))),
  stat("C", "% of dogs within the interval, median across analytes", "Mars Petcare Biobank dogs", PMC,
       fmt(median(ref_cmp$MARSdogs_MARSint)),
       paste0("range ", fmt(min(ref_cmp$MARSdogs_MARSint)), " to ", fmt(max(ref_cmp$MARSdogs_MARSint))))
)

# ---- Print sections A-C ----
ref_stats <- bind_rows(stats_A, stats_B, stats_B2, stats_C)

headers <- c(A = "A. Our dogs, first blood draw, Texas A&M intervals (all analytes with an interval; Supplementary Methods)",
             B = "B. Our dogs, last blood draw, Texas A&M intervals: deceased vs surviving dogs",
             B2 = "B2. Our dogs, last blood draw, healthy range: deceased vs surviving dogs (main text: time to death)",
             C = "C. Analytes with an interval in both sets: Texas A&M vs MARS (main text; Supplementary Methods)")
for (s in names(headers)) {
  cat("\n", headers[[s]], "\n", strrep("-", nchar(headers[[s]])), "\n", sep = "")
  d <- ref_stats %>% filter(section == s)
  cat(sprintf("%s\n    dogs: %s | intervals: %s\n    %s%s\n",
              d$statistic,
              ifelse(d$dogs == "", "-", d$dogs),
              ifelse(d$intervals == "", "-", d$intervals),
              ifelse(d$value == "", "", paste0(d$value, "   ")),
              d$detail),
      sep = "")
}

# ---- D. Per analyte: dogs within the Texas A&M interval and within the healthy range ----
# All dogs at the first draw; dogs that died and surviving dogs at the last draw. Counts from data S6.
cnt_cols <- c("low", "normal", "high", "DAP_below_MARS_healthy", "DAP_within_MARS_healthy", "DAP_above_MARS_healthy")
per_analyte <- lab_tab %>%
  filter((group == "All dogs" & blood_draw == "first") |
         (blood_draw == "last" & group %in% c("Deceased dogs", "Surviving dogs"))) %>%
  mutate(across(any_of(cnt_cols), ~ suppressWarnings(as.numeric(.x))),
         n_tamu = low + normal + high,
         n_hr   = DAP_below_MARS_healthy + DAP_within_MARS_healthy + DAP_above_MARS_healthy,
         tamu = if_else(is.na(lower) | is.na(upper) | is.na(n_tamu) | n_tamu == 0, NA_character_,
                        sprintf("%d/%d within (%.1f%%); %d below, %d above", as.integer(normal), as.integer(n_tamu),
                                100 * normal / n_tamu, as.integer(low), as.integer(high))),
         healthy = if_else(is.na(n_hr) | n_hr == 0, NA_character_,
                           sprintf("%d/%d within (%.1f%%); %d below, %d above", as.integer(DAP_within_MARS_healthy),
                                   as.integer(n_hr), as.numeric(DAP_pct_within_MARS_healthy),
                                   as.integer(DAP_below_MARS_healthy), as.integer(DAP_above_MARS_healthy))),
         set = paste0(group, ", ", blood_draw, " draw")) %>%
  select(analyte = phenotype_description, set, `Texas A&M interval` = tamu, `healthy range` = healthy) %>%
  arrange(analyte, set)
old_width <- options(width = 250)
stat_note(paste("D. Per analyte: dogs within the Texas A&M interval and within the healthy range",
                "(Mars Petcare Biobank mean +/- 2 SD, where given); all dogs at the first draw, deceased and surviving dogs at the last draw",
                "(Supplementary Text: potassium)"),
          as.data.frame(per_analyte))
options(old_width)

# ---- E. Total bilirubin above bili_cut ----
# Dogs with a value above bili_cut at the first draw (all dogs), at the last draw (deceased and
# surviving dogs) and at any draw.
bili_long <- function(d) to_long(d) %>% filter(blood_trait == bili)
bili_sets <- list(
  "All dogs, first draw"      = bili_long(first_draw),
  "Deceased dogs, last draw"  = bili_long(last_draw) %>% filter(dog_id %in% dead_ids),
  "Surviving dogs, last draw" = bili_long(last_draw) %>% filter(!dog_id %in% dead_ids),
  "All dogs, any draw"        = bili_long(ldat))
bili_tab <- imap_dfr(bili_sets, function(x, set) {
  per_dog <- x %>% group_by(dog_id) %>% summarize(max_value = max(value), .groups = "drop")
  tibble(set = set, dogs_with_value = nrow(per_dog),
         dogs_above_cut = sum(per_dog$max_value > bili_cut + eps),
         values_above_cut = paste(sort(signif(per_dog$max_value[per_dog$max_value > bili_cut + eps], 3)), collapse = ", "),
         max_value = max(per_dog$max_value))
})
old_width <- options(width = 250)
stat_note(paste0("E. Total bilirubin: dogs with a value above ", bili_cut, " mg/dL (highest value per dog in each set)"),
          as.data.frame(bili_tab))
options(old_width)

# ---- F. Systematic differences between our dogs (first draw) and the Mars Petcare Biobank cohort ----
# Could laboratory differences shift values? Medians, and the shift in the % of dogs below and
# above the Antech interval, which both cohorts are scored against.
# Shift in Mars SD units = (our median - Mars median) / Mars SD.
lab_shift <- pmc %>%
  transmute(analyte = measure_MARS, our_median = DAP_median, mars_median = MARS_median,
            mars_mean = MARS_mean, mars_sd = MARS_sd,
            shift_sd = round((DAP_median - MARS_median) / MARS_sd, 2),
            our_pct_below = DAP_pct_low, mars_pct_below = MARS_pct_low,
            our_pct_above = DAP_pct_high, mars_pct_above = MARS_pct_high) %>%
  arrange(desc(abs(shift_sd)))
old_width <- options(width = 250)
stat_note("F. Our dogs (all dogs, first draw) vs the Mars Petcare Biobank cohort: medians, shift in Mars SD units, % below / above the Antech interval",
          as.data.frame(lab_shift))
stat_note(paste0("F. Analytes with |median shift| >= ", shift_cut,
                 " Mars SD (higher in our dogs / lower in our dogs)"),
          paste(sum(lab_shift$shift_sd >= shift_cut, na.rm = TRUE), "/", sum(lab_shift$shift_sd <= -shift_cut, na.rm = TRUE),
                "of", sum(!is.na(lab_shift$shift_sd))))
options(old_width)

# ---- G. All dogs at the first draw against the healthy range ----
# Median and range across analytes, by how the healthy range is defined, and the healthy-range
# % for analytes with more than many_outside % of dogs outside the Texas A&M interval
hr_first <- lab_tab %>%
  filter(group == "All dogs", blood_draw == "first") %>%
  mutate(across(any_of(c("low", "normal", "high", "DAP_below_MARS_healthy", "DAP_within_MARS_healthy",
                         "DAP_above_MARS_healthy")), ~ suppressWarnings(as.numeric(.x)))) %>%
  filter(!is.na(DAP_within_MARS_healthy)) %>%
  mutate(n_hr = DAP_below_MARS_healthy + DAP_within_MARS_healthy + DAP_above_MARS_healthy,
         pct_hr = as.numeric(DAP_pct_within_MARS_healthy),   # per analyte, from data S6
         pct_tamu = if_else(!is.na(lower) & !is.na(upper), 100 * normal / (low + normal + high), NA_real_))
g_sum <- function(d) sprintf("%d analytes; median %.1f%%, range %.1f%% to %.1f%%", nrow(d), median(d$pct_hr), min(d$pct_hr), max(d$pct_hr))
stat_note("G. All dogs, first draw: % within the healthy range, across analytes", g_sum(hr_first))
for (src in sort(unique(hr_first$MARS_healthy_source)))
  stat_note(paste0("G. ... healthy range defined as ", src), g_sum(hr_first %>% filter(MARS_healthy_source == src)))
out10 <- hr_first %>% filter(!is.na(pct_tamu), 100 - pct_tamu > many_outside) %>%
  transmute(analyte = phenotype_description, pct_within_TexasAM = round(pct_tamu, 1), pct_within_healthy = round(pct_hr, 1),
            healthy_range_source = MARS_healthy_source) %>% arrange(pct_within_TexasAM)
old_width <- options(width = 250)
stat_note(paste0("G. Analytes with a healthy range and more than ", many_outside,
                 "% of dogs outside the Texas A&M interval (", nrow(out10), ")"),
          as.data.frame(out10))
options(old_width)

stats_end()   # close ../figures_stats log
