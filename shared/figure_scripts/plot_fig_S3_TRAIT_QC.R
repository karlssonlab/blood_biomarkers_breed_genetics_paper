# plot_fig_S3_TRAIT_QC.R
# Survey question selection, and clinical analyte values of our dogs relative to reference
# intervals and to a healthy cohort (Mars Petcare Biobank).
#
# Produces: fig. S3, panels A (reasons survey questions were excluded), B (% of dogs within each
#           interval, one point per clinical analyte: our dogs against the healthy range (Mars
#           mean +/- 2 SD), our testing laboratory's interval (Texas A&M) and the Mars laboratory's
#           interval (Antech), and Mars dogs against the Antech interval; paired Wilcoxon p for our
#           dogs vs Mars dogs against the Antech interval), C (% within the Antech interval: Mars
#           dogs (x) vs our dogs (y); analytes with fewer than 90% of our dogs in range labelled),
#           D (our dogs within the Texas A&M (x) vs the Antech (y) interval)
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S1: raw_S1_SURVEYS; data S6: raw_S6_REF_RANGES)
# Writes:   ../figures_pdf/fig_S3_TRAIT_QC.pdf, ../figures_png/fig_S3_TRAIT_QC.png,
#           ../figures_svg/fig_S3_TRAIT_QC.svg; ../figures_stats/plot_fig_S3_TRAIT_QC.stats.txt, .tests.tsv
# Run after: make.data_S6_REF_RANGES.R (not shared; data S6 in DAP_supp_data.rds)

library(tidyverse)
source("util.cleaning.R")
stats_begin("plot_fig_S3_TRAIT_QC")
library(cowplot)
library(ggrepel)

# ---- Settings ----
# Survey exclusion criteria, in the order they were applied (each question counts under the
# first that applied); the part of exclusion_reason before the colon
reason_order <- c("More than 15% of responses missing", "Response type",
                  "Unbalanced responses", "Subject")
label_outside <- 10   # % of dogs outside an interval: analytes above it are labelled in C; red lines in D
seed_repel    <- 1    # C: ggrepel label layout
seed_jitter   <- 1    # B: vertical jitter of the points

outpdf <- file.path(local_dir, "figures_pdf", "fig_S3_TRAIT_QC.pdf")
outpng <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))

# Figure layout: supplementary width; A and B on top, C and D side by side below
fig_width  <- sci_w_supp
w_A        <- 2.4   # inches: panel A (B gets the rest of the top row)
h_top      <- 2.1   # inches: top row
h_bottom   <- 3.0   # inches: bottom row (square panels)
fig_height <- h_top + h_bottom

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (runs even if dat is already loaded)
raw_S6_REF_RANGES <- s6_dap_pct(raw_S6_REF_RANGES)   # % of our dogs within the Antech interval, from the counts

# ---- Panel A: reasons for exclusion ----
theme_bar <- function() {
  theme_cowplot(8) %+replace%
    theme(
      plot.margin = margin(t = 5, r = 5, l = 10, b = 5),
      plot.title = element_text(size = 6, face = "bold", hjust = 0),
      axis.ticks = element_line(linewidth = 0.25),
      axis.line = element_line(linewidth = 0.25),
      axis.text = element_text(size = 6),
      axis.title = element_text(size = 7),
      legend.position = "none",
      panel.grid.major = element_line(color = "grey80", linewidth = 0.2),
    )
}

survey_data <- raw_S1_SURVEYS %>%
  mutate(included = as.logical(included))

# The rule each question was excluded under (e.g. "response type: date" -> "Response type")
excluded <- survey_data %>%
  filter(!included) %>%
  mutate(exclusion_reason = str_to_sentence(str_trim(str_remove(exclusion_reason, ":.*$"))))
if (anyNA(excluded$exclusion_reason)) stop("Excluded questions without an exclusion_reason.")

# Excluded questions per reason
unknown <- setdiff(unique(excluded$exclusion_reason), reason_order)
if (length(unknown) > 0) stop("Exclusion reasons not in reason_order: ", paste(unknown, collapse = ", "))
excluded <- excluded %>%
  count(exclusion_reason) %>%
  mutate(exclusion_reason = factor(exclusion_reason, levels = reason_order)) %>%
  arrange(exclusion_reason)
stat_message(sprintf(paste0("Main text and Supplementary Methods (fig. S3A): survey questions %d; included %d; ",
                            "excluded %d, by the first criterion that applied (below)"),
                     nrow(survey_data), sum(survey_data$included, na.rm = TRUE),
                     sum(!survey_data$included, na.rm = TRUE)))
print(as.data.frame(excluded), right = FALSE)

# Axis labels: missingness on two lines; "Subject" covers questions about the household,
# routine or care, the owner, or dog demographics
missing_label <- "More than 15% of\nresponses missing"
excluded <- excluded %>%
  mutate(exclusion_reason = as.character(exclusion_reason),
         exclusion_reason = if_else(exclusion_reason == "More than 15% of responses missing",
                                    missing_label, exclusion_reason),
         exclusion_reason = if_else(exclusion_reason == "Subject",
                                    "Not a dog trait", exclusion_reason),
         # first criterion at the top (coord_flip draws the first level at the bottom)
         exclusion_reason = factor(exclusion_reason, levels = rev(exclusion_reason)))

p_reason <- ggplot(excluded, aes(x = exclusion_reason, y = n)) +
  geom_col(fill = "#2171b5", color = "grey30", linewidth = 0.5, width = 0.5) +
  coord_flip() +
  labs(
    x = "Exclusion reason",
    y = "Number of excluded questions"
  ) +
  theme_bar()

# ---- Panels C and D: dogs within reference intervals ----
# Full analyte names for labels (Mars Petcare Biobank table names -> names used in the text)
analyte_names <- c(
  "Abs. Eosinophils" = "Eosinophils", "Abs. Lymphocytes" = "Lymphocytes", "Abs. Monocytes" = "Monocytes",
  "Abs. Neutrophils" = "Neutrophils", "HCT" = "Hematocrit", "HGB" = "Hemoglobin",
  "MCH" = "Mean corpuscular\nhemoglobin", "MCHC" = "Mean corpuscular\nhemoglobin concentration",
  "MCV" = "Mean corpuscular volume", "Platelet Count" = "Platelet count", "RBC" = "Red blood cell count",
  "ALP" = "Alkaline phosphatase", "ALT" = "Alanine\naminotransferase", "T. Bilirubin" = "Total bilirubin",
  "BUN" = "Blood urea nitrogen", "NA/K" = "Sodium:potassium ratio", "T. Protein" = "Total protein")

# Our dogs outside the Texas A&M interval, all dogs at the first blood draw
tamu_outside <- raw_S6_REF_RANGES %>%
  filter(group == "All dogs", blood_draw == "first") %>%
  mutate(across(c(low, normal, high), as.numeric)) %>%
  filter(low + normal + high > 0) %>%
  transmute(blood_trait, pct_outside_tamu = 100 * (low + high) / (low + normal + high))

# Analytes with an Antech interval (MARS_ and DAP_ columns), all dogs at the first draw
pd <- raw_S6_REF_RANGES %>%
  filter(group == "All dogs", blood_draw == "first", !is.na(MARS_ri_lower)) %>%
  select(blood_trait, measure_MARS, DAP_pct_normal, MARS_pct_normal) %>%
  left_join(tamu_outside, by = "blood_trait") %>%
  transmute(analyte = if_else(measure_MARS %in% names(analyte_names), analyte_names[measure_MARS], measure_MARS),
            panel   = if_else(grepl("_cbc_", blood_trait), "Complete blood count", "Serum chemistry"),
            dap     = as.numeric(DAP_pct_normal),
            mars    = as.numeric(MARS_pct_normal),
            diff    = dap - mars,
            pct_outside_tamu)
stopifnot(nrow(pd) > 0, !anyNA(pd$dap), !anyNA(pd$mars))

ct <- suppressWarnings(cor.test(pd$dap, pd$mars, method = "spearman"))
stat_message(sprintf("Main text, fig. S3C: %d analytes; median %% within the Antech interval: our dogs %.1f, Mars dogs %.1f",
                nrow(pd), median(pd$dap), median(pd$mars)))
stat_message(sprintf("fig. S3C: difference (our dogs - Mars dogs), percentage points: median absolute %.1f, largest %.1f (%s)",
                median(abs(pd$diff)), max(abs(pd$diff)), pd$analyte[which.max(abs(pd$diff))]))
stat_message(sprintf("fig. S3C: Spearman's rho = %.2f, p = %.1e", ct$estimate, ct$p.value))
stat_text <- sprintf("Spearman's rho = %.2f\n%s", ct$estimate, fmt_p(ct$p.value, digits = 1))

# Same axis limits for panels C and D
pd <- pd %>% mutate(tamu = 100 - pct_outside_tamu)
lims <- c(floor(min(pd$dap, pd$mars, pd$tamu) / 2) * 2, 100)
# Extra room at the right of panels C and D for labels
x_expand <- expansion(mult = c(0.02, 0.15))

# Panel C labels: analytes with fewer than 100 - label_outside % of our dogs within the Antech
# interval (below the red line of panel D)
pd <- pd %>% mutate(label_c = if_else(dap < 100 - label_outside, analyte, ""))
stat_message("fig. S3C labels (< ", 100 - label_outside, "% of our dogs within the Antech interval): ",
        paste(sprintf("%s (%.1f%%)", gsub("\n", " ", pd$analyte), pd$dap)[pd$label_c != ""], collapse = ", "))
p_mars <- ggplot(pd, aes(x = mars, y = dap)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.25, color = "grey50") +
  geom_point(aes(shape = panel), size = 1.2, color = "#252525") +
  # Labels placed by ggrepel, with more force and time than the default so labels do not
  # overlap each other or the statistics text; max.overlaps = Inf: never drop a label
  geom_text_repel(aes(label = label_c), size = repel_mm, lineheight = 0.9, max.overlaps = Inf,
                  min.segment.length = 0,
                  segment.size = 0.2, segment.color = "grey50", box.padding = 0.35, point.padding = 0.15,
                  force = 2, max.iter = 1e5, max.time = 2, seed = seed_repel) +
  annotate("text", x = lims[1], y = 100, label = stat_text, hjust = 0, vjust = 1, size = txt_mm,
           lineheight = 0.95) +
  scale_shape_manual(NULL, values = c("Complete blood count" = 16, "Serum chemistry" = 1)) +
  scale_x_continuous("Healthy-cohort dogs within the same interval (%)", limits = lims, expand = x_expand) +
  scale_y_continuous("Dogs within healthy-cohort interval (%)", limits = lims) +
  coord_equal() +
  theme_cowplot(7) +
  theme(legend.position = c(0.02, 0.80), legend.justification = c(0, 1),   # key under the statistics
        legend.text = element_text(size = 5.5), legend.key.size = unit(0.25, "cm"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.title = element_text(size = 5.5))

# Panel D: our dogs, Texas A&M intervals vs Mars Petcare Biobank (Antech) intervals
stat_message(sprintf(paste0("Fig. S3D legend: analytes with more dogs in range against the Antech interval: %d of %d; ",
                       "median %% in range: Texas A&M %.1f, Antech %.1f"),
                sum(pd$dap > pd$tamu), nrow(pd), median(pd$tamu), median(pd$dap)))
p_tamu <- ggplot(pd, aes(x = tamu, y = dap)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.25, color = "grey50") +
  # 100 - label_outside % in range, the cutoff used for labels and in the text
  geom_vline(xintercept = 100 - label_outside, linetype = 2, linewidth = 0.25, color = "#D7301F") +
  geom_hline(yintercept = 100 - label_outside, linetype = 2, linewidth = 0.25, color = "#D7301F") +
  geom_point(aes(shape = panel), size = 1.2, color = "#252525", show.legend = FALSE) +   # shapes as in C (key there)
  scale_shape_manual(NULL, values = c("Complete blood count" = 16, "Serum chemistry" = 1)) +
  scale_x_continuous("Dogs within testing-laboratory interval (%)", limits = lims, expand = x_expand) +
  scale_y_continuous("Dogs within healthy-cohort interval (%)", limits = lims) +
  coord_equal() +
  theme_cowplot(7) +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))

# ---- Panel B: % of dogs within each interval, one point per clinical analyte (first draw) ----
# Our dogs within the healthy range (Mars mean +/- 2 SD), within our testing laboratory's
# interval (Texas A&M) and within the Mars laboratory's interval (Antech); Mars dogs within the
# Antech interval. (Mars dogs within their own mean +/- 2 SD, or within the Texas A&M interval,
# need the per-dog Mars values, which are not available.)
rr <- raw_S6_REF_RANGES %>%
  filter(group == "All dogs", blood_draw == "first") %>%
  mutate(across(c(low, normal, high, DAP_pct_within_MARS_healthy, DAP_pct_normal, MARS_pct_normal), as.numeric))
comparisons <- c("Our dogs\nhealthy range\n(Mars mean ± 2 SD)",
                 "Our dogs\nour lab's interval\n(Texas A&M)",
                 "Our dogs\nMars lab's interval\n(Antech)",
                 "Mars dogs\nMars lab's interval\n(Antech)")
pd_cmp <- bind_rows(
  rr %>% transmute(blood_trait, comparison = comparisons[1], pct = DAP_pct_within_MARS_healthy),
  rr %>% filter(low + normal + high > 0) %>%
    transmute(blood_trait, comparison = comparisons[2], pct = 100 * normal / (low + normal + high)),
  rr %>% transmute(blood_trait, comparison = comparisons[3], pct = DAP_pct_normal),
  rr %>% transmute(blood_trait, comparison = comparisons[4], pct = MARS_pct_normal)) %>%
  filter(!is.na(pct))
summ_cmp <- pd_cmp %>% group_by(comparison) %>%
  summarize(n = n(), median = median(pct), min = min(pct), max = max(pct), .groups = "drop")
stat_note("Main text, fig. S3B: % of dogs within each interval, per analyte (n = analytes)", as.data.frame(summ_cmp))

# Same (Antech) interval, our dogs vs Mars dogs: paired by analyte, Wilcoxon signed-rank
paired <- rr %>% filter(!is.na(DAP_pct_normal), !is.na(MARS_pct_normal))
wt_cmp <- suppressWarnings(wilcox.test(paired$DAP_pct_normal, paired$MARS_pct_normal, paired = TRUE))
stat_note("Main text, fig. S3B: Antech interval, our dogs vs Mars dogs (paired Wilcoxon signed-rank)",
          data.frame(n_analytes = nrow(paired), V = unname(wt_cmp$statistic), p = wt_cmp$p.value,
                     more_ours = sum(paired$DAP_pct_normal > paired$MARS_pct_normal),
                     more_mars = sum(paired$DAP_pct_normal < paired$MARS_pct_normal)))

# Horizontal boxes, first comparison at the top; bracket joins the two Antech rows (bottom two).
# Dashed line at 95%: the share of healthy dogs a reference interval is built to contain.
pd_cmp   <- pd_cmp   %>% mutate(comparison = factor(comparison, levels = rev(comparisons)))
summ_cmp <- summ_cmp %>% mutate(comparison = factor(comparison, levels = rev(comparisons)))
x_br <- 101
p_cmp <- ggplot(pd_cmp, aes(y = comparison, x = pct)) +
  geom_vline(xintercept = 95, linetype = 2, color = "grey60", linewidth = 0.25) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3) +
  geom_jitter(position = position_jitter(width = 0, height = 0.12, seed = seed_jitter), size = 0.6, alpha = 0.6) +
  geom_text(data = summ_cmp, aes(x = 60, label = sprintf("median %.1f%%, n = %d", median, n)),
            size = txt_mm, hjust = 0, vjust = 0.5) +   # level with the row label
  annotate("segment", x = x_br, xend = x_br, y = 1.1, yend = 1.9, linewidth = 0.25) +
  annotate("segment", x = x_br - 0.4, xend = x_br, y = c(1.1, 1.9), yend = c(1.1, 1.9), linewidth = 0.25) +
  annotate("text", x = x_br + 0.5, y = 1.5, label = fmt_p(wt_cmp$p.value), hjust = 0, size = txt_mm) +
  scale_x_continuous("Dogs within interval (%; one point per clinical analyte)",
                     breaks = seq(60, 100, 10), expand = expansion(mult = c(0.01, 0))) +
  coord_cartesian(xlim = c(60, 107)) +   # zoom, not limits: nothing dropped from the boxes
  ylab(NULL) +
  theme_cowplot(7) +
  theme(axis.text = element_text(size = 6), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), axis.ticks.y = element_blank())

# ---- Assemble and save ----
row_AB <- plot_grid(p_reason, p_cmp, nrow = 1, labels = c("A", "B"), label_size = sci_panel_pt,
                    rel_widths = c(w_A, fig_width - w_A))
row_CD <- plot_grid(p_mars, p_tamu, nrow = 1, labels = c("C", "D"), label_size = sci_panel_pt,
                    align = "h", axis = "tb")
grid <- plot_grid(row_AB, row_CD, ncol = 1, rel_heights = c(h_top, h_bottom))
ggsave(plot = grid, filename = outpdf, width = fig_width, height = fig_height, device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot = grid, filename = outpng, width = fig_width, height = fig_height, dpi = 300, bg = "white")
save_sci_svg(grid, outpdf, width = fig_width, height = fig_height)

stats_end()
