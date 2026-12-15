# plot_fig_6_GLOB_POT.R
# Fig. 6: globulins and potassium, two clinical analytes whose Breed Trait Scores are associated
# with breed lifespan and whose levels are associated with survival.
#
# Produces: Fig. 6, panels A-D:
#             A-B  Breed Trait Score (adjusted for breed weight) vs breed median lifespan, with photos
#                  of the breeds at the low and high ends below each panel (A globulins, B potassium)
#             C-D  Kaplan-Meier survival by risk group and recruitment age (C globulins, D potassium)
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S2, S8, S9, S11, S12);
#           ../figure_input_data/longitudinal_ldat.rds via load_ldat_rds() (longitudinalData2: plasma
#           metabolites; longitudinalData2.addingCBC_chem_data5: clinical analytes);
#           breed photos, via util.make_breed_image.R: ../images_used_to_make_figures_do_not_share/breed_images/breeds/*.png
#           and breeds_resized/*.png in the image folder (not shared: without them, breed names only)
# Writes:   ../figures_pdf|png|svg/fig_6_GLOB_POT.*; ../figures_stats/plot_fig_6_GLOB_POT.stats.txt, .tests.tsv;
#           via util.make_breed_image.R (sourced here): breeds_resized/*.png in the image folder (only when the photos are present)
# Run after: none (reads only released inputs; the breed photos are optional)

library(tidyverse)
library(cowplot)
library(ggrepel)
library(survival)   # Surv, survfit

source("util.cleaning.R")
stats_begin("plot_fig_6_GLOB_POT")

# ---- Settings ----
# The two traits of the figure (A/C and B/D), chosen by hand: no single rule on the data tables
# (e.g. data S9 or S11 P values) selects exactly these two.
glob_trait <- "krt_cp_globulins_value_ln_transformed"
pot_trait  <- "krt_cp_potassium_value_ln_transformed"
breed_fdr   <- 0.05   # breeds with a breed-effect pFDR (data S8) at or below this are significant (red)
refit_tol   <- 0.01   # warn if the effect refitted here differs from data S9 by more than this
old_age     <- 7      # recruitment age (years) above which a dog is "old" (panels C-D)
risk_q_low  <- 0.25   # risk group: values below this quantile (traits with a protective direction)
risk_q_high <- 0.75   # or above this quantile (traits with a risk direction)
# Kaplan-Meier curves are cut where few dogs remain at risk: clinical analytes at 3 years (fewer
# than 10 dogs per group after that), plasma metabolites at 3.5 years
km_tmax_analyte    <- 3
km_tmax_metabolite <- 3.5
n_label_top <- 10   # panels A-B: label this many breeds with a significant score, furthest from zero
n_pictured  <- 3    # panels A-B: breeds pictured on each side of zero
photo_px    <- 400  # panels A-B: pixel height of the tallest breed photo
repel_seed  <- 42   # ggrepel label placement (panel B)
# Figure size (inches): 1.5 Science columns wide; A-B with photos above C-D
fig6_width <- sci_w15
h_top      <- 2.45
h_km       <- 1.77

outpdf <- file.path(local_dir, "figures_pdf", "fig_6_GLOB_POT.pdf")

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (also when dat is already loaded)
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)
source("util.make_breed_image.R")   # after the data load: it uses raw_S12_BREED_PHENOS

# ---- Panels A-B: Breed Trait Score vs breed lifespan ----
theme_lmer <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(axis.line = element_line(linewidth = 0.25),
          plot.margin = margin(t = 5, r = 5, l = 5, b = 5),
          axis.ticks = element_line(linewidth = 0.5),
          legend.position = "NONE",
          panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.25),
          panel.grid.major.y = element_line(color = "grey80", linewidth = 0.2),
          strip.text = element_text(size = 6, hjust = 0, vjust = 0, face = "bold", margin = margin(t = 2, b = 2),
                                    color = "black"),
          strip.background = element_rect(fill = "white", color = NA))
}

pheno <- raw_S2_ALL_PHENOS %>% select(phenotype, paper_phenotype_category, plot_label, plot_label_raw)

# Lifespan effect (standardized effect, CI and P value) of the joint model breed weight + breed
# lifespan (data S9)
lmer_anova <- pheno %>%
  right_join(raw_S9_TRAIT_SCORE_LIFESPAN %>%
               filter(Effect == "lifespan", model_used == "REML.t.val ~ breed.weight.kg + lifespan") %>%
               select(phenotype, beta_std.lm, conf.low.lm, conf.high.lm, p.lm = p.value.lm))
# Main text: the same effects with their pFDR across blood traits (data S9 columns p_adj_fdr.anova
# and p_adj_fdr.meta)
stat_note("Main text (Fig. 6A-B): effect of breed lifespan on the Breed Trait Score, joint model with breed weight (data S9), with pFDR across blood traits",
          raw_S9_TRAIT_SCORE_LIFESPAN %>%
            filter(Effect == "lifespan", model_used == "REML.t.val ~ breed.weight.kg + lifespan",
                   phenotype %in% c(glob_trait, pot_trait)) %>%
            select(phenotype, beta_std.lm, p.value.lm, p_adj_fdr.anova, p_adj_fdr.meta) %>%
            as.data.frame())

# Breed Trait Scores per breed and phenotype (data S8)
lmer <- raw_S8_LMER %>%
  select(phenotype, breed, N, REML.t.val, ML.anova.p, ML.anova.p.adj_benjhoch_FDR) %>%
  filter(!is.na(REML.t.val))
lmer <- standardize_breed_names(lmer, breed)

# Add phenotype metadata and statistics
lmer <- lmer_anova %>% inner_join(lmer)

# Breed lifespan (data S12) for breeds with scores
breeds <- raw_S12_BREED_PHENOS %>% select(breed, breed.weight.kg, lifespan = median_age_death) %>% distinct()
breeds <- standardize_breed_names(breeds, breed) %>% filter(breed %in% lmer$breed)

# Breed labels (line breaks and abbreviations)
breeds <- breeds %>%
  mutate(lmer_plot_breed = map_chr(breed_case(breed), replace_middle_break)) %>%
  mutate(lmer_plot_breed = str_replace(lmer_plot_breed, "American", "Am.")) %>%
  filter(!is.na(lifespan), !is.na(breed.weight.kg)) %>%
  mutate(breed.weight.kg = as.numeric(breed.weight.kg))

# Data for the score panels
lmer <- lmer %>% inner_join(breeds) %>% distinct()

# Breed Trait Score adjusted for breed weight: partial residual of the joint model
# Breed Trait Score ~ breed weight + breed lifespan (SD units, as in data S9)
adjusted_scores <- function(phenotype) {
  pd <- lmer %>%
    filter(phenotype == !!phenotype) %>%
    drop_na(REML.t.val, breed.weight.kg, lifespan) %>%
    mutate(sig = !is.na(ML.anova.p.adj_benjhoch_FDR) & as.numeric(ML.anova.p.adj_benjhoch_FDR) <= breed_fdr)
  # The P value reported is the one of data S9 (plot_lmer_effect)
  fit <- stats_quiet(lm(scale(REML.t.val) ~ scale(breed.weight.kg) + scale(lifespan), data = pd))
  b   <- coef(fit)[3]
  list(pd = pd %>% mutate(pr_lifespan = resid(fit) + b * as.numeric(scale(lifespan))), b = b)
}

# Adjusted Breed Trait Score against breed lifespan for one trait. The printed effect and CI are
# from data S9; the refit here is checked against them.
# pictured: breeds shown in the photos below the panel; label_pos: optional hand-placed labels
# (breed, lx, ly, hjust)
plot_lmer_effect <- function(phenotype, pictured = character(0), label_pos = NULL) {
  a  <- adjusted_scores(phenotype)
  pd <- a$pd
  b  <- a$b
  e <- lmer_anova %>%
    filter(phenotype == !!phenotype) %>%
    distinct(beta_std.lm, conf.low.lm, conf.high.lm, p.lm)
  stopifnot(nrow(e) == 1)
  if (abs(e$beta_std.lm - b) > refit_tol)
    warning("Fig. 6 ", phenotype, ": effect refitted here (", round(b, 3), ") differs from data S9 (",
            round(e$beta_std.lm, 3), ")")
  num <- function(x) sub("-", "−", sprintf("%.2f", x))   # true minus sign
  lab <- sprintf("Standardized effect = %s\n(95%% CI %s to %s)",
                 num(e$beta_std.lm), num(e$conf.low.lm), num(e$conf.high.lm))
  stat_message("Fig. 6A-B and main text, ", phenotype, " (n = ", nrow(pd), " breeds): ", gsub("\n", " ", lab),
               "; p = ", signif(e$p.lm, 2))

  # Trait label for the axis title
  in_plot_label <- pd %>% distinct(plot_label_raw) %>% pull(plot_label_raw) %>% first()
  # "Globulins", not "globulins"
  in_plot_label <- paste0(toupper(substr(in_plot_label, 1, 1)), substring(in_plot_label, 2))

  # Label the n_label_top breeds furthest from zero on the adjusted score among those with a
  # significant score, and the pictured breeds (filled grey if their breed effect is not significant)
  pictured_std <- standardize_breed_names(tibble(breed = str_replace_all(pictured, "_", " ")), breed)$breed
  missing_pic  <- setdiff(pictured_std, pd$breed)
  if (length(missing_pic) > 0)
    warning("Fig. 6 ", phenotype, ": pictured breeds not in the panel: ", paste(missing_pic, collapse = ", "))
  top <- pd %>% filter(sig) %>% arrange(-abs(pr_lifespan)) %>% slice_head(n = n_label_top)
  # Log: breeds by breed-effect pFDR, with the adjusted score and lifespan (basis for the pictured breeds)
  cat("\nFig. 6A-B, ", phenotype, ": breeds by breed-effect pFDR (adjusted score = y axis)\n", sep = "")
  print(pd %>% arrange(as.numeric(ML.anova.p.adj_benjhoch_FDR)) %>%
          transmute(breed, pFDR = signif(as.numeric(ML.anova.p.adj_benjhoch_FDR), 2),
                    adjusted_score = round(pr_lifespan, 2), lifespan = round(lifespan, 1),
                    photo = breed %in% img_breeds) %>%
          head(20), n = 20)
  pd  <- pd %>% mutate(pt = factor(case_when(sig ~ "sig", breed %in% pictured_std ~ "pictured", TRUE ~ "other"),
                                   levels = c("sig", "pictured", "other")),
                       lab = if_else(breed %in% c(top$breed, pictured_std), lmer_plot_breed, ""))
  if (!is.null(label_pos)) {
    lp <- pd %>% filter(lab != "") %>% inner_join(label_pos, by = "breed")
    unplaced <- setdiff(pd$breed[pd$lab != ""], label_pos$breed)
    if (length(unplaced) > 0)
      warning("Fig. 6 ", phenotype, ": labeled breeds without a hand-placed position: ", paste(unplaced, collapse = ", "))
  }

  x <- pd$lifespan
  p <- ggplot(pd, aes(x = lifespan, y = pr_lifespan)) +
    geom_hline(yintercept = 0, color = "gray40", linewidth = 0.25, linetype = 2) +
    # joint-model effect
    geom_abline(slope = b / sd(x), intercept = -b * mean(x) / sd(x), color = "#D7301F", linewidth = 0.5, alpha = 0.6) +
    geom_point(aes(color = pt, shape = pt), alpha = 0.75, size = 1) +
    labs(subtitle = gsub("\n", " ", lab)) +   # effect above the panel, clear of the points and breed labels
    {if (is.null(label_pos)) geom_text_repel(
      # all breeds are passed (unlabeled ones with "") so labels avoid every point
      data = pd,
      aes(label = lab, color = pt),
      # labels for low breeds start below their point and for high breeds above it, so they spread
      # out from the cloud instead of crossing one another
      nudge_y = if_else(pd$pr_lifespan < 0, -1, 1) * 0.1 * diff(range(pd$pr_lifespan)),
      force = 2, segment.color = "black", box.padding = 0.4, segment.size = 0.25,
      point.padding = 0.1, size = repel_mm, lineheight = 0.8,
      min.segment.length = 0,   # always draw the line, so every label points to its breed
      max.overlaps = Inf, seed = repel_seed   # reproducible label placement
    ) else list(
      # hand-placed labels: a line from each label to its breed's point
      geom_segment(data = lp, aes(x = lx, y = ly, xend = lifespan, yend = pr_lifespan), inherit.aes = FALSE,
                   color = "black", linewidth = 0.25),
      geom_label(data = lp, aes(x = lx, y = ly, label = lab, color = pt, hjust = hjust), inherit.aes = FALSE,
                 size = repel_mm, lineheight = 0.8, linewidth = 0, label.padding = unit(0.5, "pt"), fill = "white")
    )} +
    scale_color_manual(values = c("sig" = "#D7301F", "pictured" = "gray30", "other" = "gray40")) +
    scale_shape_manual(values = c("sig" = 16, "pictured" = 16, "other" = 21)) +
    # extra room on the right for labels of long-lived breeds
    scale_x_continuous("Breed median lifespan (years)", expand = expansion(mult = c(0.05, 0.12))) +
    # room for labels below the lowest and above the highest breeds
    scale_y_continuous(paste0(in_plot_label, " Breed Trait Score,\nadjusted for breed weight"),
                       expand = expansion(mult = c(0.15, 0.12))) +
    theme_lmer() +
    theme(plot.subtitle = element_text(size = 6, color = "grey30", hjust = 0, margin = margin(b = 3)))

  return(p)
}

# ---- Panels C-D: Kaplan-Meier survival ----
# Longitudinal data, last blood draw per dog (skipped if already loaded)
if (!exists("raw_metabolite_ldat") | !exists("raw_cbc_chem_ldat")) {
  ldat <- load_ldat_rds("longitudinalData2")
  if ("bestWt" %in% names(ldat)) ldat$bestWt <- as.numeric(ldat$bestWt) / 2.20462   # pounds to kg
  raw_metabolite_ldat <- as_tibble(ldat %>% group_by(dog_id) %>% filter(tstop == max(tstop)) %>% ungroup())
  rm(ldat)
  ldat <- load_ldat_rds("longitudinalData2.addingCBC_chem_data5")
  if ("bestWt" %in% names(ldat)) ldat$bestWt <- as.numeric(ldat$bestWt) / 2.20462   # pounds to kg
  raw_cbc_chem_ldat <- as_tibble(ldat %>% group_by(dog_id) %>% filter(tstop == max(tstop)) %>% ungroup())
  rm(ldat)
}

theme_km <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(
      plot.title = element_text(size = min_txt_pt, face = "bold", hjust = 0, margin = margin(b = 4)),
      axis.ticks = element_line(linewidth = 0.25),
      axis.line = element_line(linewidth = 0.25),
      axis.text = element_text(size = 6),
      axis.title = element_text(size = 7),
      legend.position = "none",
      panel.grid.major = element_line(linewidth = 0.2, color = "grey80"),
      strip.text = element_text(size = 6, hjust = 0.5, vjust = 0, face = "bold", margin = margin(t = 3, b = 3)),
      strip.background = element_rect(fill = "white", color = NA)
    )
}

# Long format with phenotype names matching data S2
cbc_chem_ldat <- raw_cbc_chem_ldat %>%
  pivot_longer(c(-dog_id,-recruitmentAge,-sex,-Weight_Class_10KGBin_at_HLES,-tstart,-tstop,-sterile,-death)) %>%
  rename(km_phenotype=name)

# Clinical analytes are taken only from the clinical file, so krt* columns are dropped
# from the metabolite file before pivoting
metabolite_ldat <- raw_metabolite_ldat %>% select(-starts_with("krt"))
metabolite_ldat <- metabolite_ldat %>%
  pivot_longer(c(-dog_id,-recruitmentAge,-sex,-sterilization,-Weight_Class_10KGBin_at_HLES,-tstart,-tstop,-death,
                 -genomeSex,-coi,-size,-bestWt)) %>%
  rename(km_phenotype=name)

# Combine the two longitudinal files
ldat <- metabolite_ldat %>% mutate(set="metabolite") %>%
  bind_rows(cbc_chem_ldat %>% rename(sterilization=sterile) %>% mutate(set="analyte"))

# Phenotype strings matched to the join keys (punctuation, spaces, parentheses)
ldat <- ldat %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\/", "-")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, " ", "-")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\,", "-")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\(", "")) %>%
  mutate(km_phenotype = str_replace_all(km_phenotype, "\\)", ""))

# Phenotype key for the Kaplan-Meier data
pheno <- raw_S2_ALL_PHENOS %>% mutate(km_phenotype=phenotype) %>%
  mutate(km_phenotype=gsub("_ln_transformed", "", km_phenotype)) %>%
  mutate(km_phenotype=gsub("_sqrt_transformed", "", km_phenotype))

# Direction of the association with lifespan (data S11 combined score: z_comb > 0 = higher values
# go with shorter life, "risk"); defines the risk tail
traits <- raw_S11_COMBINED %>%
  filter(Effect == "lifespan") %>%
  mutate(direc = if_else(z_comb > 0, "risk", "protective")) %>%
  select(phenotype, direc) %>%
  distinct()

# Add phenotype metadata; keep records with a value and a known direction
ldat <- pheno %>% inner_join(ldat) %>% filter(!is.na(value)) %>% inner_join(traits)

# Recruitment age category: old = recruitment age above old_age years
ldat <- ldat %>% mutate(recruitAge_categ = case_when(recruitmentAge <= old_age ~ "not_old",
                                                     recruitmentAge > old_age ~ "old"))
ldat$recruitAge_categ <- factor(ldat$recruitAge_categ, levels = c("not_old", "old"))

# Last draw per dog within each file (Kaplan-Meier uses tstop and event status)
ldat <- ldat %>% group_by(set, dog_id) %>% filter(tstop == max(tstop)) %>% ungroup()

# Curves are cut at km_tmax (Settings); each curve is extended flat to the cutoff
km_tmax <- function(phenotype) {
  if (stringr::str_detect(phenotype, "^krt_")) km_tmax_analyte else km_tmax_metabolite
}
truncate_km <- function(df, tmax) {
  df %>% select(-any_of("fit")) %>% filter(time <= tmax) %>% group_by(strata) %>%
    group_modify(~ bind_rows(.x, .x %>% slice_tail(n = 1) %>% mutate(time = tmax, n.event = 0, n.censor = 0))) %>%
    ungroup()
}

# Kaplan-Meier curves for one trait, by risk group and recruitment age group
plot_one_kaplan <- function(in_phenotype) {
  pd <- ldat %>% filter(phenotype==in_phenotype)
  risk_direction <- pd %>% select(direc) %>% distinct() %>% pull(direc)
  title <- pd %>% select(plot_label) %>% distinct() %>% pull(plot_label)

  # Risk group: the top (risk direction) or bottom (protective direction) quarter of values at the
  # last blood draw (quantiles risk_q_high / risk_q_low within the trait)
  cutoffs <- pd %>% group_by(km_phenotype) %>%
    summarize(q25 = quantile(value, risk_q_low, na.rm = TRUE),
              q75 = quantile(value, risk_q_high, na.rm = TRUE))
  stat_note(paste0("Fig. 6C-D, ", in_phenotype, ": risk-group cutoffs (direction: ", risk_direction, ")"),
            as.data.frame(cutoffs))

  pd <- pd %>% left_join(cutoffs)
  if (risk_direction == "risk") {
    pd <- pd %>% mutate(risk_categ = if_else(value > q75,"risk","not_risk"))
  } else {
    pd <- pd %>% mutate(risk_categ = if_else(value < q25,"risk","not_risk"))
  }
  pd$risk_categ <- factor(pd$risk_categ, levels = c("not_risk","risk"))

  # Combined label for risk group and recruitment age
  pd <- pd %>% mutate(risk_age_categ = interaction(risk_categ, recruitAge_categ, sep = "_"))

  # Dogs and deaths in each curve (one row per dog: its last blood draw); deaths also counted up
  # to the end of the plotted curves (km_tmax)
  stat_note(paste0("Fig. 6C-D, ", in_phenotype, ": dogs and deaths per risk group and recruitment age group",
                   " (curves cut at ", km_tmax(in_phenotype), " years)"),
            pd %>% group_by(risk_categ, recruitAge_categ) %>%
              summarize(n_dogs = n_distinct(dog_id), n_deaths = sum(death == "Dead"),
                        n_deaths_plotted = sum(death == "Dead" & tstop <= km_tmax(in_phenotype)),
                        .groups = "drop") %>% as.data.frame())

  # Kaplan-Meier curves by risk group and age group, as a data frame
  surv_df <- pd %>%
    nest() %>%
    mutate(
      fit = map(data, ~ survfit(
        Surv(tstop, death == "Dead") ~ risk_age_categ,
        data = .x
      ))
    ) %>%
    select(fit) %>%
    mutate(curve = map(fit, ~ broom::tidy(.x))) %>%
    unnest(curve) %>%
    mutate(strata = str_remove(strata, "^risk_age_categ="))
  surv_df <- truncate_km(surv_df, km_tmax(in_phenotype))

  # Curve labels depend on whether the risk group has high or low values
  labels <- pd %>% select(strata=risk_categ) %>% distinct()
  labels <- labels %>% mutate(label=if_else(strata=="risk"&risk_direction=="risk","High",
                                            if_else(strata=="risk"&risk_direction=="protective","Low",
                                                    if_else(strata=="not_risk"&risk_direction=="risk","Not high",
                                                            if_else(strata=="not_risk"&risk_direction=="protective","Not low","error")))))
  labels_not_old <- labels %>% mutate(strata=paste0(strata,"_not_old"),label=paste0(label," (not old)"))
  labels <- labels %>% mutate(strata=paste0(strata,"_old"),label=paste0(label," (old)")) %>% bind_rows(labels_not_old) %>%
    rename(gglab=label) %>% mutate(gglab=str_replace(gglab," \\(","\n("))

  # Labels at the right end of each curve, spread vertically to avoid overlap
  line_end <- surv_df %>% group_by(strata) %>% summarize(time=max(time)) %>%
    inner_join(surv_df,relationship = "many-to-many") %>% left_join(labels)
  x_lab <- max(surv_df$time, na.rm = TRUE) * 1.06

  line_end <- line_end %>%
    mutate(yrank=rank(estimate,ties.method = "first"),yspan=max(estimate)-min(estimate),ymidpt=mean(estimate)) %>%
    ungroup()
  line_end <- line_end %>%
    mutate(incr=max(yspan/3,0.12)) %>%
    mutate(
      y_labelpos_raw = ymidpt + (yrank - (max(yrank) + 1) / 2) * incr,
      shift_down = pmax(0, max(y_labelpos_raw, na.rm = TRUE) - 0.96),
      shift_up   = pmax(0, 0.32 - min(y_labelpos_raw, na.rm = TRUE)),   # keep labels above the axis start (0.25)
      y_labelpos = y_labelpos_raw - shift_down + shift_up
    ) %>%
    ungroup() %>%
    select(-y_labelpos_raw, -shift_down, -shift_up)

  # Kaplan-Meier plot with confidence bands and labels
  p <- ggplot(surv_df,aes(x = time, y = estimate, color = strata, fill = strata))
  # Axis line and horizontal grid lines stop at the end of follow-up (km_tmax); the space to the
  # right holds the curve labels. Drawn by hand, under the curves.
  t_end <- km_tmax(in_phenotype)
  y_br  <- c(0.25, 0.50, 0.75, 1)
  p <- p + annotate("segment", x = 0, xend = t_end, y = y_br, yend = y_br, linewidth = 0.2, color = "grey80")
  p <- p + annotate("segment", x = 0, xend = t_end, y = 0.25, yend = 0.25, linewidth = 0.25, color = "black")   # x axis line
  p <- p + geom_step(linewidth = 0.4)
  p <- p + geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, color = NA)
  p <- p + geom_text(data=line_end,aes(y=y_labelpos,x=x_lab,label = gglab,color = strata),
                     hjust=0,vjust=0.5,lineheight=0.9,size=txt_mm)
  p <- p + geom_segment(data=line_end,aes(x=time+0.05,xend=x_lab-0.05,y=estimate,yend=y_labelpos,color = strata),
                        linewidth=0.25)
  p <- p + scale_x_continuous("Year",breaks=0:t_end,limits=c(0,4),expand = expansion(mult = c(0, 0)))   # ticks to the end of follow-up only
  # y axis from 0.25 (few deaths: curves would be squeezed at the top of a 0-1 axis).
  # coord_cartesian, not scale limits, so nothing below 0.25 is dropped from the curves or bands
  p <- p + scale_y_continuous("Survival probability", breaks = c(0.25, 0.50, 0.75, 1),
                              expand = expansion(mult = c(0, 0)))
  p <- p + coord_cartesian(ylim = c(0.25, 1.05), clip = "off")
  p <- p + ggtitle(title)
  # High (or low) = purple, other = grey; darker = old, lighter = not old
  km_cols <- c("risk_old" = "#542788", risk_not_old = "#998EC3", "not_risk_old" = "#4D4D4D", not_risk_not_old = "#ABABAB")
  p <- p + scale_color_manual(values = km_cols, drop = TRUE)
  p <- p + scale_fill_manual(values = km_cols, drop = TRUE)
  p <- p + theme_km() + theme(axis.line.x = element_blank(), panel.grid.major.y = element_blank())   # replaced by the segments above
  p
}

p_pot_km  <- plot_one_kaplan(pot_trait)
p_glob_km <- plot_one_kaplan(glob_trait)

# ---- Pictured breeds and panels A-B ----
# Breeds with a photo
img_breeds <- breed_photo_names(breed_resized_dir)
# Pictured breeds: on each side of zero on the adjusted score, the n_pictured breeds with the smallest
# breed-effect pFDR (data S8); ties broken by shorter breed lifespan. Only breeds with a photo:
# a breed without one is skipped and the next one down the list is used.
pick_ends <- function(phenotype, n = n_pictured) {
  all_d <- adjusted_scores(phenotype)$pd %>%
    mutate(pFDR = as.numeric(ML.anova.p.adj_benjhoch_FDR), side = if_else(pr_lifespan < 0, "low", "high")) %>%
    arrange(pFDR, lifespan)
  d <- all_d %>% filter(breed %in% img_breeds)
  sel <- list(low  = d %>% filter(side == "low")  %>% slice_head(n = n) %>% pull(breed),
              high = d %>% filter(side == "high") %>% slice_head(n = n) %>% pull(breed))
  skipped <- unlist(lapply(c("low", "high"), function(sd) {
    x <- all_d %>% filter(side == sd)
    setdiff(x$breed[seq_len(max(match(sel[[sd]], x$breed)))], img_breeds)
  }))
  stat_message("Fig. 6A-B, ", phenotype, " pictured (smallest pFDR on each side; ties, shorter lifespan): below zero ",
               paste(sel$low, collapse = ", "), "; above zero ", paste(sel$high, collapse = ", "),
               "; skipped for lack of a photo: ", if (length(skipped)) paste(skipped, collapse = ", ") else "none")
  sel
}
g <- pick_ends(glob_trait); glob_low <- g$low; glob_high <- g$high
k <- pick_ends(pot_trait);  pot_low  <- k$low; pot_high  <- k$high
# Pictured breeds in order of breed lifespan (left to right, as on the x axis of panels A and B)
breed_lifespan <- function(v) {
  std <- standardize_breed_names(tibble(breed = str_replace_all(v, "_", " ")), breed)$breed
  ls  <- breeds$lifespan[match(std, breeds$breed)]
  if (any(is.na(ls))) warning("Fig. 6: no lifespan for pictured breed(s) ", paste(v[is.na(ls)], collapse = ", "))
  ls
}
by_lifespan <- function(v) v[order(breed_lifespan(v))]
glob_low <- by_lifespan(glob_low); glob_high <- by_lifespan(glob_high)
pot_low  <- by_lifespan(pot_low);  pot_high  <- by_lifespan(pot_high)
# The group of shorter-lived breeds goes on the left
short_left <- function(bp, low, high) {
  if (mean(breed_lifespan(high), na.rm = TRUE) < mean(breed_lifespan(low), na.rm = TRUE)) list(bp$high, bp$low)
  else list(bp$low, bp$high)
}
# Panel A: labels placed by hand (automatic placement left labels crossing); positions in axis
# units (lifespan, adjusted score) for the breeds labeled in panel A
glob_label_pos <- tribble(
  ~breed,                         ~lx,   ~ly,   ~hjust,
  "bulldog",                      9.80,  2.75,  0.5,
  "rottweiler",                   10.75, 2.75,  0,
  "great dane",                   10.45, 1.45,  1,
  "american pit bull terrier",    11.90, 2.45,  0,
  "english setter",               12.35, -2.05, 1,
  "labrador retriever",           12.95, -3.10, 1,
  "australian shepherd",          13.95, -2.55, 0)
dot_plot1 <- plot_lmer_effect(phenotype = glob_trait, pictured = c(glob_low, glob_high),
                              label_pos = glob_label_pos)

# Photos of the breeds at the low and high ends of the Breed Trait Score
breed_plot1 <- make_breed_figure_custom_lists(glob_trait, low_breeds=glob_low, high_breeds=glob_high,
                                              max_px=photo_px,font_size=min_txt_pt)   # breed names: 6 pt (Science minimum)
dot_plot2 <- plot_lmer_effect(phenotype = pot_trait, pictured = c(pot_low, pot_high))
breed_plot2 <- make_breed_figure_custom_lists(pot_trait, low_breeds=pot_low, high_breeds=pot_high,
                                              max_px=photo_px,font_size=min_txt_pt)

# Margins for the breed photo rows
breed_plot1$low <- breed_plot1$low + theme(plot.margin = margin(l=0,r=5,t=-5,b=10))
breed_plot1$high <- breed_plot1$high + theme(plot.margin = margin(l=5,r=0,t=-5,b=10))
breed_plot1_dogs <- plot_grid(plotlist = short_left(breed_plot1, glob_low, glob_high), nrow = 1, align = "v", axis = "b")

breed_plot2$low <- breed_plot2$low + theme(plot.margin = margin(l=0,r=5,t=-5,b=5))
breed_plot2$high <- breed_plot2$high + theme(plot.margin = margin(l=5,r=0,t=-5,b=5))
breed_plot2_dogs <- plot_grid(plotlist = short_left(breed_plot2, pot_low, pot_high), nrow = 1, align = "v", axis = "b")

# ---- Assemble and save ----
# A and B (each with its breed photos below) above C and D; sizes in Settings
col_A <- plot_grid(dot_plot1, breed_plot1_dogs, ncol = 1, rel_heights = c(1, 0.4))
col_B <- plot_grid(dot_plot2, breed_plot2_dogs, ncol = 1, rel_heights = c(1, 0.4))
top <- plot_grid(col_A, col_B, nrow = 1, labels = c("A", "B"), label_size = sci_panel_pt)
bot <- plot_grid(p_glob_km, p_pot_km, nrow = 1, labels = c("C", "D"), label_size = sci_panel_pt)
combined <- plot_grid(top, bot, ncol = 1, rel_heights = c(h_top, h_km))
fig6_h <- h_top + h_km
save_sci_figure(combined, outpdf, width = fig6_width, height = fig6_h)

stats_end()
