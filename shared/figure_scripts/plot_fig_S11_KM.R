# plot_fig_S11_KM.R
# Kaplan-Meier survival curves for the blood traits significant on the combined score (data S11)
# and the other clinical analytes associated with mortality (data S10): dogs in the risk
# quartile of each trait vs all other dogs, value at each dog's last blood draw.
#
# Produces: fig. S11 (one panel per trait)
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S10, S11);
#           ../figure_input_data/longitudinal_ldat.rds via load_ldat_rds() (longitudinalData2: plasma metabolites;
#           longitudinalData2.addingCBC_chem_data5: clinical analytes)
# Writes:   ../figures_pdf|png|svg/fig_S11_KM.*; ../figures_stats/plot_fig_S11_KM.stats.txt
# Run after: none in this folder (data S10 and S11 are read from DAP_supp_data.rds)

library(tidyverse)
source("util.cleaning.R")   # sentence_case_raw_labels(), fmt_sci(), load_ldat_rds()
stats_begin("plot_fig_S11_KM")
library(survival)

# ---- Settings ----
fdr_cut       <- 0.05   # plotted: pFDR <= this on the combined score, or in the Cox model (clinical analytes); subtitles show pFDR >= this as n.s.
risk_quantile <- 0.25   # risk group: top quartile for risk traits, bottom quartile for protective traits
# Curves are cut where few dogs remain at risk (clinical analytes: fewer than 10 dogs per group
# after 3 years) and extended flat to the cutoff
tmax_clinical   <- 3     # years, clinical analytes
tmax_metabolite <- 3.5   # years, plasma metabolites

in_ncol <- 4                 # panels per row
fig_w   <- 6.5; fig_h <- 7   # inches

outpdf <- file.path(local_dir, "figures_pdf", "fig_S11_KM.pdf")
outpng <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))

# ---- Load data ----
dat <- readRDS(supp_data_rds)
invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
sentence_case_raw_labels()   # trait labels in sentence case

# plasma metabolite and clinical analyte files, each restricted to each dog's last timepoint
raw_metabolite_ldat <- as_tibble(load_ldat_rds("longitudinalData2") %>%
                                   group_by(dog_id) %>% filter(tstop == max(tstop)) %>% ungroup())
raw_cbc_chem_ldat <- as_tibble(load_ldat_rds("longitudinalData2.addingCBC_chem_data5") %>%
                                 group_by(dog_id) %>% filter(tstop == max(tstop)) %>% ungroup())

# ---- Long format: one row per dog and phenotype (km_phenotype) with a single value ----
cbc_chem_ldat <- raw_cbc_chem_ldat %>%
  pivot_longer(c(-dog_id, -recruitmentAge, -sex, -Weight_Class_10KGBin_at_HLES, -tstart, -tstop, -sterile, -death)) %>%
  rename(km_phenotype = name)

# Clinical analytes are taken only from the clinical file, so krt* columns are dropped
# from the metabolite file
metabolite_ldat <- raw_metabolite_ldat %>% select(-starts_with("krt"))

metabolite_ldat <- metabolite_ldat %>%
  pivot_longer(c(-dog_id, -recruitmentAge, -sex, -sterilization, -Weight_Class_10KGBin_at_HLES, -tstart, -tstop,
                 -death, -genomeSex, -coi, -size, -bestWt)) %>%
  rename(km_phenotype = name)

# Combine; match the sterilization column name
ldat <- metabolite_ldat %>% mutate(set = "metabolite") %>%
  bind_rows(cbc_chem_ldat %>% rename(sterilization = sterile) %>% mutate(set = "analyte"))

# Phenotype names safe for matching and plotting
ldat <- ldat %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\/", "-")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, " ", "-")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\,", "-")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\(", "")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\)", ""))

# ---- Phenotype map for plot labels ----
pheno <- raw_S2_ALL_PHENOS %>% mutate(km_phenotype = phenotype) %>%
  mutate(km_phenotype = gsub("_ln_transformed", "", km_phenotype)) %>%
  mutate(km_phenotype = gsub("_sqrt_transformed", "", km_phenotype))

# Add phenotype metadata; drop missing values
ldat <- pheno %>% inner_join(ldat) %>% filter(!is.na(value))
# last timepoint per dog within each file (grouping by set keeps the clinical file's last
# draw when the metabolite file has a later one)
ldat <- ldat %>% group_by(set, dog_id) %>% filter(tstop == max(tstop)) %>% ungroup()

# ---- Traits to plot ----
# pFDR <= fdr_cut in the combined score and/or the Cox model; direction (risk vs protective)
# from the Cox HR, else from the combined z
traits_comb <- raw_S11_COMBINED %>%
  filter(Effect == "lifespan") %>%
  select(phenotype, z_comb, p_comb_fdr)

traits_cox <- raw_S10_COX_HAZ %>% select(phenotype, cox_p_adj_fdr = p_adj_fdr, cox_HR = exp_coef)

traits <- raw_S2_ALL_PHENOS %>% select(phenotype, plot_label, paper_phenotype_category) %>%
  inner_join(traits_comb %>% full_join(traits_cox))

traits <- traits %>%
  filter(!is.na(cox_HR) | !is.na(z_comb)) %>%
  filter(p_comb_fdr <= fdr_cut | cox_p_adj_fdr <= fdr_cut) %>%
  mutate(direc = if_else(!is.na(cox_HR), if_else(cox_HR > 1, "risk", "protective"),
                         if_else(z_comb > 0, "risk", "protective")))

# Plot data: one row per dog and phenotype, with direction and survival
plotdata <- ldat %>% inner_join(traits)
plotdata <- plotdata %>% select(phenotype, km_phenotype, direc, dog_id, tstop, death, value)

# ---- One Kaplan-Meier panel ----
km_tmax <- function(phenotype) if (stringr::str_detect(phenotype, "^krt_")) tmax_clinical else tmax_metabolite
truncate_km <- function(df, tmax) {
  df %>% select(-any_of("fit")) %>% filter(time <= tmax) %>% group_by(strata) %>%
    group_modify(~ bind_rows(.x, .x %>% slice_tail(n = 1) %>% mutate(time = tmax, n.event = 0, n.censor = 0))) %>%
    ungroup()
}

# Risk group from phenotype-specific quartiles (high values for risk traits, low values for
# protective traits); curve labels at the curve ends, spread to avoid overlap.
# y_lo: bottom of the y axis (shared across panels). log_sizes: write the dogs and deaths per
# group to the stats log (on the drawing pass only, so each trait is logged once).
plot_kaplan_one <- function(phenotype_name, y_lo = 0.5, log_sizes = FALSE) {
  pd <- plotdata %>%
    filter(phenotype == phenotype_name)
  risk_direction <- pd %>% pull(direc) %>% first()

  if (nrow(pd) == 0) {
    warning(paste0("No rows after filtering for phenotype='", phenotype_name),
            call. = FALSE)
    return(NULL)
  }

  cutoffs <- pd %>%
    group_by(km_phenotype) %>%
    summarize(
      q25 = quantile(value, risk_quantile, na.rm = TRUE),
      q75 = quantile(value, 1 - risk_quantile, na.rm = TRUE),
      .groups = "drop"
    )

  pd <- pd %>% left_join(cutoffs, by = "km_phenotype")

  if (risk_direction == "risk") {
    pd <- pd %>% mutate(risk_categ = if_else(value > q75, "risk", "not_risk"))
  } else {
    pd <- pd %>% mutate(risk_categ = if_else(value < q25, "risk", "not_risk"))
  }
  pd$risk_categ <- factor(pd$risk_categ, levels = c("not_risk", "risk"))

  # Dogs and deaths in each curve (one row per dog: its last blood draw); deaths also counted up
  # to the end of the plotted curves (km_tmax)
  if (log_sizes)
    stat_note(paste0("fig. S11, ", phenotype_name, ": dogs and deaths per group (direction: ", risk_direction,
                     "; curves cut at ", km_tmax(phenotype_name), " years)"),
              pd %>% group_by(risk_categ) %>%
                summarize(n_dogs = n_distinct(dog_id), n_deaths = sum(death == "Dead"),
                          n_deaths_plotted = sum(death == "Dead" & tstop <= km_tmax(phenotype_name)),
                          .groups = "drop") %>% as.data.frame())

  fit <- survfit(Surv(tstop, death == "Dead") ~ risk_categ, data = pd)
  surv_df <- broom::tidy(fit) %>%
    mutate(strata = stringr::str_remove(strata, "^risk_categ=")) %>%
    mutate(km_phenotype = pd$km_phenotype[1])
  surv_df <- truncate_km(surv_df, km_tmax(phenotype_name))

  # Curve labels, by risk direction
  labels <- pd %>%
    select(strata = risk_categ) %>%
    distinct() %>%
    mutate(gglab = if_else(strata == "risk" & risk_direction == "risk", "High",
                           if_else(strata == "risk" & risk_direction == "protective", "Low",
                                   if_else(strata == "not_risk" & risk_direction == "risk", "Not high",
                                           if_else(strata == "not_risk" & risk_direction == "protective", "Not low", "error")))))

  surv_df <- pheno %>%
    select(km_phenotype, phenotype, plot_label) %>%
    right_join(surv_df, by = "km_phenotype")

  # Last point of each curve, for labels and segments
  line_end <- surv_df %>%
    group_by(km_phenotype, strata) %>%
    summarize(time = max(time), .groups = "drop") %>%
    inner_join(surv_df, by = c("km_phenotype", "strata", "time")) %>%
    left_join(labels, by = "strata")

  # Labels just beyond the maximum follow-up
  x_lab <- max(surv_df$time, na.rm = TRUE) * 1.06
  # x axis ends just past the curve cutoff, leaving room for the labels
  x_max <- km_tmax(phenotype_name) + 1.2

  # Non-overlapping label positions, kept within bounds
  line_end <- line_end %>%
    group_by(km_phenotype) %>%
    mutate(
      yrank = rank(estimate, ties.method = "first"),
      yspan = max(estimate) - min(estimate),
      ymidpt = mean(estimate)
    ) %>%
    ungroup()

  max_spacing <- 0.2 * (1 - y_lo)   # label spacing scales with the y range

  line_end <- line_end %>%
    group_by(km_phenotype) %>%
    mutate(
      incr = max(yspan / 3, max_spacing),
      y_labelpos_raw = ymidpt + (yrank - (max(yrank) + 1) / 2) * incr,
      shift_down = pmax(0, max(y_labelpos_raw, na.rm = TRUE) - 0.96),
      shift_up   = pmax(0, y_lo + 0.1 * (1 - y_lo) - min(y_labelpos_raw, na.rm = TRUE)),
      shift      = shift_up - shift_down,
      y_labelpos = y_labelpos_raw + shift
    ) %>%
    ungroup() %>%
    select(-y_labelpos_raw, -shift_down, -shift_up, -shift)

  title <- str_to_sentence(traits %>% filter(phenotype == phenotype_name) %>%
                             pull(plot_label) %>% first())
  subtitle <- traits %>% filter(phenotype == phenotype_name) %>%
    pull(subtitle) %>% first()

  # Kaplan-Meier curve with confidence band and labels
  p <- ggplot(surv_df, aes(x = time, y = estimate, color = strata, fill = strata)) +
    geom_step(linewidth = 0.4) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, color = NA) +
    geom_text(
      data = line_end,
      aes(y = y_labelpos, x = x_lab, label = gglab, color = strata),
      hjust = 0, vjust = 0.5, lineheight = 0.75, size = txt_mm
    ) +
    geom_segment(
      data = line_end,
      aes(x = time + 0.05, xend = x_lab - 0.05, y = estimate, yend = y_labelpos, color = strata),
      linewidth = 0.2
    ) +
    scale_x_continuous("Year", breaks = 0:floor(x_max), limits = c(0, x_max), expand = expansion(mult = c(0, 0))) +
    scale_y_continuous("Survival probability",
                       breaks = seq(0, 1, by = if (y_lo >= 0.5) 0.1 else 0.25),
                       limits = c(y_lo, 1),
                       expand = expansion(mult = c(0.05, 0.05))) +
    ggtitle(title, subtitle = subtitle) +
    theme_cowplot(6) +
    theme(
      plot.title = element_text(size = 6, face = "bold", hjust = 0, margin = margin(b = 2)),
      plot.subtitle = element_text(size = 6, hjust = 0, margin = margin(b = 2)),
      axis.ticks = element_line(linewidth = 0.25),
      axis.line = element_line(linewidth = 0.25),
      axis.text = element_text(size = 6),
      axis.title = element_text(size = 6),
      legend.position = "none",
      panel.grid.major = element_line(linewidth = 0.2, color = "grey80"),
      strip.background = element_rect(fill = "white", color = NA),
      panel.spacing = unit(2, "mm")
    )

  # Risk group = purple, other dogs = grey (same palette as Fig. 6C-D)
  p +
    scale_color_manual(values = c("not_risk" = "#4D4D4D", "risk" = "#542788"), drop = TRUE) +
    scale_fill_manual(values = c("not_risk" = "#4D4D4D", "risk" = "#542788"), drop = TRUE)
}

# ---- Subtitles: direction, Cox and combined-score results ----
format_p <- function(p) {
  case_when(
    is.na(p)          ~ "n.s.",
    p >= fdr_cut      ~ "n.s.",
    TRUE              ~ fmt_sci(p)   # "7.3 × 10⁻⁶" below 0.001
  )
}

traits <- traits %>% mutate(subtitle = str_to_sentence(paste0(direc, " ", paper_phenotype_category)))
traits <- traits %>%
  mutate(
    combined_label = if_else(
      format_p(p_comb_fdr) == "n.s.",
      "Combined score pFDR = n.s.",
      paste0("Combined score z = ", round(z_comb, 2), " (pFDR = ", format_p(p_comb_fdr), ")")
    ),
    cox_p_label = if_else(
      format_p(cox_p_adj_fdr) == "n.s.",
      "Cox pFDR = n.s.",
      paste0("Cox HR = ", round(cox_HR, 2), " (pFDR = ", format_p(cox_p_adj_fdr), ")")
    )
  )

traits <- traits %>% mutate(subtitle = paste(subtitle, cox_p_label, combined_label, sep = "\n"))

# ---- Panels ----
# Order: traits significant on the combined score, then the other Cox-significant clinical analytes;
# within each, by decreasing Cox hazard ratio
phenos_vec_A <- traits %>% filter(p_comb_fdr <= fdr_cut) %>% arrange(-cox_HR, p_comb_fdr) %>% pull(phenotype)
phenos_vec_B <- traits %>%
  filter(p_comb_fdr > fdr_cut & cox_p_adj_fdr <= fdr_cut & paper_phenotype_category == "Clinical analytes") %>%
  arrange(-cox_HR, p_comb_fdr) %>% pull(phenotype)

# Y axis 0.5 to 1 in every panel, unless any curve or confidence band goes below 0.5; then the
# axis starts at the lowest value in any panel (rounded down to 0.05). The first pass finds the
# lowest value, the second draws all panels with that axis.
y_min_data <- map(c(phenos_vec_A, phenos_vec_B), ~ plot_kaplan_one(phenotype_name = .x, y_lo = 0)) %>%
  compact() %>% map_dbl(~ min(c(.x$data$estimate, .x$data$conf.low), na.rm = TRUE)) %>% min()
y_lo <- min(0.5, floor(y_min_data * 20) / 20)
plots_A <- map(phenos_vec_A, ~ plot_kaplan_one(phenotype_name = .x, y_lo = y_lo, log_sizes = TRUE))
plots_B <- map(phenos_vec_B, ~ plot_kaplan_one(phenotype_name = .x, y_lo = y_lo, log_sizes = TRUE))

# Drop NULLs (phenotypes without data), keeping the order
plots_A <- compact(plots_A)
plots_B <- compact(plots_B)

if (length(plots_A) == 0) stop("plots_A is empty (all NULL).")
if (length(plots_B) == 0) stop("plots_B is empty (all NULL).")

stat_note(paste0("fig. S11: traits plotted, in panel order (combined-score significant, then other Cox-significant ",
                 "clinical analytes); direc = curve shown (high values for risk, low for protective)"),
          traits %>% filter(phenotype %in% c(phenos_vec_A, phenos_vec_B)) %>%
            arrange(match(phenotype, c(phenos_vec_A, phenos_vec_B))) %>%
            select(phenotype, plot_label, direc, cox_HR, cox_p_adj_fdr, z_comb, p_comb_fdr) %>% as.data.frame())
stat_message("fig. S11: y axis starts at ", y_lo)

# ---- Assemble and save ----
plots_all <- c(plots_A, plots_B)
in_nrow <- ceiling(length(plots_all) / in_ncol)
grid <- plot_grid(plotlist = plots_all, ncol = in_ncol, nrow = in_nrow, align = "hv", axis = "tblr")

ggsave(plot = grid, filename = outpdf, width = fig_w, height = fig_h, device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot = grid, filename = outpng, width = fig_w, height = fig_h, dpi = 300, bg = "white")
save_sci_svg(grid, outpdf, width = fig_w, height = fig_h)   # SVG copy in ../figures_svg

stats_end()
