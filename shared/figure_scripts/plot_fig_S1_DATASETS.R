# plot_fig_S1_DATASETS.R
# Characteristics of the sequenced Dog Aging Project dogs compared with all enrolled dogs, and of
# mixed-breed vs single-breed sequenced dogs.
#
# Produces: fig. S1, panels A-D. A: age and weight by data set; B: primary cause of death of the
#           dogs that died in the mortality analysis; C: sex and sterilization by data set;
#           D: age, adult weight, fraction male and fraction intact, single-breed vs mixed-breed dogs.
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S13 all DAP dogs; data S14 sequenced dogs)
# Writes:   ../figures_pdf|png|svg/fig_S1_DATASETS.*;
#           ../figures_stats/plot_fig_S1_DATASETS.stats.txt, .tests.tsv
# Run after: nothing (reads only the supplementary data)

library(tidyverse)
library(cowplot)
library(scales)   # comma()
source("util.cleaning.R")
stats_begin("plot_fig_S1_DATASETS")

# ---- Settings ----
outpdf        <- file.path(local_dir, "figures_pdf", "fig_S1_DATASETS.pdf")
min_adult_age <- 2   # years; weight comparisons use adult dogs only (older than this)
# Figure layout (inches): panel widths per row (each row sums to sci_w_supp) and row heights
s1_w_AB     <- c(A_age = 2.9, A_weight = 1.4, B = 2.2)
s1_w_C      <- c(C_sex = 3.9, C_ster = 2.6)
s1_w_bottom <- c(D_age = 2.1, D_weight = 1.4, D_sex = 1.55, D_ster = 1.45)
s1_h        <- c(AB = 2.4, C = 1.5, D = 1.2)

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))
}
sentence_case_raw_labels()
drop_excluded_dogs()
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

indata  <- standardize_breed_names(raw_S14_SEQ_DOGS, standardized_breed)
alldogs <- standardize_breed_names(raw_S13_DAP_ALL, Breed)

# Yes/no columns to logical; one flag for clinical analytes (chemistry panel or CBC)
indata <- indata %>%
  mutate(across(
    where(~ all(.x %in% c("yes", "no"))),
    ~ .x == "yes"
  ))
indata <- indata %>%
  mutate(clinical_analytes = if_else(serum_chemistry_panel | complete_blood_counts, TRUE, FALSE)) %>%
  select(-serum_chemistry_panel, -complete_blood_counts)

alldogs <- alldogs %>% rename(age_years = Estimated_Age_Years_at_HLES)
alldogs <- alldogs %>% mutate(dog_id = as.integer(dog_id), age_years = as.numeric(age_years))
alldogs <- alldogs %>% mutate(set = "all dogs")

# Sequenced dogs with a recorded weight (all sets of sequenced dogs in A and C, and panel D)
indata <- indata %>% filter(!is.na(dog_id) & !is.na(weight_kg))
indata <- indata %>% mutate(source = "seqDAP")
indata <- indata %>% rename(age_years = Estimated_Age_Years_at_HLES)

# ---- Data sets (y-axis rows of A and C) ----
# Each spec defines one subset of sequenced dogs; order sets the row (3 = bottom row)
label_specs <- list(
  list(filter = NULL, set = "sequenced dogs", order = 0),
  list(filter = quote(survey_data), set = "seq. dogs w/ survey data", order = 2),
  list(filter = quote(clinical_analytes), set = "seq. dogs w/ clinical analytes", order = 2),
  list(filter = quote(plasma_metabolites), set = "seq. dogs w/ plasma metabolites", order = 2),
  # Dogs that died during follow-up (same filter as panel B, here among dogs with a weight)
  list(filter = quote(as.logical(deceased_in_mortality_hazard_analysis) %in% TRUE),
       set = "dogs in mortality analysis; deceased", order = 3)
)

labels <- map_dfr(label_specs, function(spec) {
  df <- if (is.null(spec$filter)) indata else indata %>% filter(!!spec$filter)
  df %>%
    select(dog_id, source) %>%
    mutate(set = spec$set, order = spec$order)
})

labels <- bind_rows(
  labels,
  alldogs %>%
    mutate(source = "allDAP") %>%
    select(dog_id, source) %>%
    mutate(set = "all dogs", order = -1)
)

indata <- indata %>%
  select(dog_id, source, age_years, Breed = standardized_breed, single_breed, sex,
         sterilization_status, weight_kg, top_breed, max_percent_ancestry,
         num_breeds_greater_than_five_percent)
# Mixed-breed dogs without ancestry estimates are excluded from breed comparisons (NA)
indata <- indata %>% mutate(breed_type = case_when(single_breed ~ "single-breed",
                                                   is.na(max_percent_ancestry) ~ NA_character_,
                                                   TRUE ~ "mixed breed"))

# ---- Plot theme ----
theme_histo <- function() {
  theme_cowplot(12) %+replace%
    theme(axis.title = element_text(size = 8), axis.text = element_text(size = 7),
          legend.position = "none",
          legend.text = element_text(size = 6), legend.title = element_blank(),
          legend.key.size = unit(0.2, "cm"),
          legend.justification.inside = c(1.05, 1.25),
          legend.box.just = "right",
          axis.ticks.y = element_blank(),
          strip.text.x = element_text(size = 7, hjust = 0.5, face = "bold", lineheight = 1),
          plot.margin = margin(5, 3, 5, 3)
    )
}

# ---- Panel A and C data ----
# Row order and y-axis labels (with N) for each set
counts <- labels %>% group_by(set, order) %>% count() %>% arrange(-order, n) %>% ungroup() %>%
  mutate(order2 = row_number())

# Age and weight: sequenced subsets and all dogs (source shown by alpha). The join is on
# dog_id and source, so sequenced dogs get only the sequenced-dog sets.
pd <- indata %>% left_join(labels)
pd <- pd %>% select(dog_id, set, weight_kg, age_years) %>% mutate(source = "seqDAP")
pd <- alldogs %>% select(dog_id, set, weight_kg, age_years) %>% mutate(source = "allDAP") %>% bind_rows(pd)
pdAge    <- pd %>% select(dog_id, set, age_years, source) %>% filter(!is.na(age_years))
pdWeight <- pd %>% select(dog_id, set, weight_kg, source) %>% filter(!is.na(weight_kg))

# Sex and sterilization: fractions within each set and source
pd <- indata %>% left_join(labels)
pd <- pd %>% select(dog_id, set, sex, sterilization_status) %>% mutate(source = "seqDAP")
pd <- alldogs %>% select(dog_id, set, sex, sterilization_status) %>% mutate(source = "allDAP") %>%
  bind_rows(pd)
pd <- pd %>% pivot_longer(c(-dog_id, -set, -source)) %>% filter(!is.na(value)) %>%
  group_by(set, name, value, source) %>% count()
pd <- pd %>% group_by(set, name, source) %>% summarize(ntot = sum(n)) %>% full_join(pd) %>%
  mutate(frac = n / ntot)

pdSex  <- pd %>% ungroup() %>% filter(name == "sex") %>% select(source, set, frac, value) %>%
  rename(sex = value)
pdSter <- pd %>% ungroup() %>% filter(name == "sterilization_status") %>%
  select(source, set, frac, value) %>% rename(sterilization_status = value)

# y-axis labels and breaks (ordered by counts$order2); long labels wrap onto two lines
counts <- counts %>%
  mutate(ylabel = paste(sentence_case(set), " (N=", comma(n, accuracy = 1), ")", sep = "")) %>%
  mutate(ylabel = vapply(ylabel, function(x) paste(strwrap(x, width = 26), collapse = "\n"), character(1)))
ylabels <- counts %>% arrange(order2) %>% pull(ylabel)
ybreaks <- counts %>% arrange(order2) %>% pull(set)
stat_note("Main text, fig. S1A and C: number of dogs per data set (y-axis N)",
          counts %>% arrange(order2) %>% select(set, n) %>% as.data.frame())

# The deceased set appears only in A; C uses the other five sets
died_set      <- "dogs in mortality analysis; deceased"
ybreaks_main  <- setdiff(ybreaks, died_set)
ylabels_main  <- ylabels[!ybreaks %in% died_set]

# No tests in A: the sets overlap (each sequenced subset is part of the sequenced dogs, which are
# part of all dogs), so two-sample tests between them would not be valid.

pdAge$set    <- factor(pdAge$set, levels = ybreaks)
pdWeight$set <- factor(pdWeight$set, levels = ybreaks)
pdSex  <- pdSex %>% filter(!set %in% died_set)
pdSter <- pdSter %>% filter(!set %in% died_set)
pdSex$set  <- factor(pdSex$set, levels = ybreaks_main)
pdSter$set <- factor(pdSter$set, levels = ybreaks_main)

# ---- Panel A (left): age by data set ----
p <- ggplot(pdAge, aes(x = age_years, y = set))
p <- p + geom_violin(aes(alpha = source), color = NA, fill = "#969696")
p <- p + geom_boxplot(aes(alpha = source), fill = NA, outlier.size = 0.5, outlier.alpha = 0.25,
                      outlier.shape = 16, linewidth = 0.25, width = 0.5)
p <- p + scale_alpha_manual(values = c(0.9, 0.2))
p <- p + scale_y_discrete("", breaks = ybreaks, labels = ylabels, expand = expansion(mult = c(0.01, 0.1)))
p <- p + scale_x_continuous("Age (years)")
p <- p + theme_histo()
pbox_Age <- p

# ---- Panel A (right): weight by data set ----
p <- ggplot(pdWeight, aes(x = weight_kg, y = set))
p <- p + geom_violin(aes(alpha = source), color = NA, fill = "#969696")
p <- p + geom_boxplot(aes(alpha = source), fill = NA, outlier.size = 0.5, outlier.alpha = 0.25,
                      outlier.shape = 16, linewidth = 0.25, width = 0.5)
p <- p + scale_alpha_manual(values = c(0.9, 0.2))
p <- p + scale_y_discrete("", breaks = ybreaks, labels = ylabels, expand = expansion(mult = c(0.01, 0.1)))
p <- p + scale_x_continuous("Weight (kg)")
p <- p + theme_histo()
p <- p + theme(axis.title.y = element_text(margin = margin(l = 0)),
               axis.text.y = element_blank())
pbox_Weight <- p

# ---- Panel C (left): sex by data set ----
p <- ggplot(pdSex, aes(x = frac, y = set))
p <- p + geom_bar(aes(fill = factor(sex), alpha = source), width = 0.8, stat = "identity",
                  color = "#252525", linewidth = 0.25)
p <- p + scale_fill_manual(values = c("#969696", "#FFFFFF"))
p <- p + scale_alpha_manual(values = c(1, 0.5))
p <- p + geom_text(aes(label = paste0(round(frac * 100, 1), "%"), x = 0.01), lineheight = 0.9,
                   hjust = 0, vjust = 0.5, size = txt_mm, color = "#252525",
                   data = pdSex %>% filter(sex == "male"))   # % male
# "Male" / "Female" over the ends of the top bar (male fills from the left)
n_rows_C <- length(ybreaks_main)
p <- p + annotate("text", x = c(0, 1), y = n_rows_C + 0.6, label = c("Male", "Female"),
                  hjust = c(0, 1), vjust = 0, size = txt_mm, color = "#252525")
p <- p + scale_y_discrete("", breaks = ybreaks_main, labels = ylabels_main,
                          expand = expansion(add = c(0.6, 1)))   # top: room for the Male / Female labels
p <- p + scale_x_continuous("Fraction of dogs", breaks = c(0, 0.5, 1))
p <- p + theme_histo()
pbar_Sex <- p

# ---- Panel C (right): sterilization by data set ----
p <- ggplot(pdSter, aes(x = frac, y = set))
p <- p + geom_bar(aes(fill = factor(sterilization_status), alpha = source), width = 0.8,
                  stat = "identity", color = "#252525", linewidth = 0.25)
p <- p + scale_fill_manual(values = c("#969696", "#FFFFFF"))
p <- p + scale_alpha_manual(values = c(1, 0.5))
p <- p + geom_text(aes(label = paste0(round(frac * 100, 1), "%"), x = 0.01), lineheight = 0.9,
                   hjust = 0, vjust = 0.5, size = txt_mm, color = "#252525",
                   data = pdSter %>% filter(sterilization_status == "sterilized"))   # % sterilized
# "Sterilized" / "Intact" over the ends of the top bar (sterilized fills from the left)
p <- p + annotate("text", x = c(0, 1), y = n_rows_C + 0.6, label = c("Sterilized", "Intact"),
                  hjust = c(0, 1), vjust = 0, size = txt_mm, color = "#252525")
p <- p + scale_y_discrete("", breaks = ybreaks_main, labels = ylabels_main,
                          expand = expansion(add = c(0.6, 1)))   # same rows as the sex plot
p <- p + scale_x_continuous("Fraction of dogs", breaks = c(0, 0.5, 1))
p <- p + theme_histo()
p <- p + theme(axis.text.y = element_blank(),
               axis.title.y = element_text(margin = margin(l = 0)))
pbar_Ster <- p

# ---- Panel D data: mixed- vs single-breed sequenced dogs ----
# Welch t-tests for age and adult weight; chi-squared tests for sex and sterilization (sex also
# within sterilized dogs). The y-axis N are all dogs of each type; adult weight uses dogs older
# than min_adult_age (N in the stats log).
pd <- indata %>% filter(!is.na(breed_type))
pd <- pd %>% select(dog_id, breed_type, weight_kg, age_years, sex, sterilization_status)
pdAge_mix    <- pd %>% select(dog_id, breed_type, age_years) %>% filter(!is.na(age_years))
pdWeight_mix <- pd %>% filter(age_years > min_adult_age) %>% select(dog_id, breed_type, weight_kg) %>%
  filter(!is.na(weight_kg))
pdSex_mix    <- pd %>% select(dog_id, breed_type, sex) %>% filter(!is.na(sex))
pdSter_mix   <- pd %>% select(dog_id, breed_type, sterilization_status) %>% filter(!is.na(sterilization_status))
pdSex_intact <- pdSter_mix %>% filter(sterilization_status != "sterilized") %>% select(dog_id) %>%
  inner_join(pdSex_mix)
pdSex_ster   <- pdSter_mix %>% filter(sterilization_status == "sterilized") %>% select(dog_id) %>%
  inner_join(pdSex_mix)

# y-axis labels with counts by breed type (plus a blank level above the two rows)
counts <- pd %>% group_by(breed_type) %>% count() %>%
  mutate(ylabel = paste0(sentence_case(breed_type), " (N=", n, ")"))
counts <- counts %>% arrange(breed_type)
ylabels <- c(counts %>% pull(ylabel), "")
ybreaks <- c(counts %>% pull(breed_type), "")
# The test results sit at one fixed height above the two rows in all four plots (top of the
# text at y_stat)
ylim_D   <- setdiff(ybreaks, "")
y_stat   <- 3.25                                     # data units; rows are at 1 and 2
line_h   <- 0.42                                     # one 6-pt line in data units (approx.)
y_exp_D  <- expansion(add = c(0.6, y_stat - 2))      # top of the panel = top of the text
stat_txt <- function(lab, line = 1) {
  annotate("text", x = 0, y = y_stat - (line - 1) * line_h, label = lab,
           hjust = 0, vjust = 1, size = txt_mm, parse = TRUE)
}

# ---- Panel D (1): age by breed type ----
pdAge_mix_ttest <- t.test(age_years ~ breed_type, data = pdAge_mix, var.equal = FALSE)   # Welch
pdAge_mix.pval  <- fmt_p_pm(pdAge_mix_ttest$p.value, prefix = "t-test p")   # plotmath
pdAge_mix$breed_type <- factor(pdAge_mix$breed_type, levels = ybreaks)
p <- ggplot(pdAge_mix, aes(x = age_years, y = breed_type))
p <- p + geom_boxplot(aes(fill = breed_type), outlier.size = 0.5, outlier.alpha = 0.25, outlier.shape = 16,
                      linewidth = 0.25, width = 0.75)
p <- p + stat_txt(pdAge_mix.pval)
p <- p + scale_fill_manual(values = c("single-breed" = "grey100", "mixed breed" = "#969696"))
p <- p + scale_y_discrete("", breaks = ylim_D, limits = ylim_D, labels = ylabels[ybreaks != ""],
                          expand = y_exp_D)
p <- p + scale_x_continuous("Age (years)")
p <- p + theme_histo()
p <- p + theme(legend.position = "none")
pbox_Age_mix <- p

# ---- Panel D (2): adult weight by breed type ----
pdWeight_mix_ttest <- t.test(weight_kg ~ breed_type, data = pdWeight_mix, var.equal = FALSE)   # Welch
cat("fig. S1D adult weight (older than", min_adult_age, "years): N =",
    paste(names(table(pdWeight_mix$breed_type)), table(pdWeight_mix$breed_type), collapse = ", "),
    "; Welch t-test p =", signif(pdWeight_mix_ttest$p.value, 2), "\n")
cat("fig. S1D age: N =", paste(names(table(pdAge_mix$breed_type)), table(pdAge_mix$breed_type), collapse = ", "),
    "; means", paste(names(pdAge_mix_ttest$estimate), round(pdAge_mix_ttest$estimate, 2), collapse = ", "),
    "; Welch t-test p =", signif(pdAge_mix_ttest$p.value, 2), "\n")
pdWeight_mix.pval <- fmt_p_pm(pdWeight_mix_ttest$p.value, prefix = "t-test p")   # plotmath
pdWeight_mix$breed_type <- factor(pdWeight_mix$breed_type, levels = ybreaks)

p <- ggplot(pdWeight_mix, aes(x = weight_kg, y = breed_type))
p <- p + geom_boxplot(aes(fill = breed_type), outlier.size = 0.5, outlier.alpha = 0.25, outlier.shape = 16,
                      linewidth = 0.25, width = 0.75)
p <- p + stat_txt(pdWeight_mix.pval)
p <- p + scale_fill_manual(values = c("single-breed" = "grey100", "mixed breed" = "#969696"))
p <- p + scale_y_discrete("", breaks = ylim_D, limits = ylim_D, labels = ylabels[ybreaks != ""],
                          expand = y_exp_D)
p <- p + scale_x_continuous("Adult weight (kg)")
p <- p + theme_histo()
p <- p + theme(axis.text.y = element_blank())
pbox_Weight_mix <- p

# ---- Panel D (3): fraction male by breed type (also within sterilized dogs) ----
# Pearson chi-squared tests with Yates continuity correction (2 x 2)
pdSex_mix_chisq  <- chisq.test(table(pdSex_mix$breed_type, pdSex_mix$sex), correct = TRUE)
pdSex_ster_chisq <- chisq.test(table(pdSex_ster$breed_type, pdSex_ster$sex), correct = TRUE)
# Two lines, drawn as two plotmath labels (plotmath has no line breaks)
pdSex_mix.pval_l1 <- fmt_p_pm(pdSex_mix_chisq$p.value, prefix = "chisq p", suffix = ";")
pdSex_mix.pval_l2 <- fmt_p_pm(pdSex_ster_chisq$p.value, suffix = "(sterilized)")

pdTot <- pdSex_mix %>% count(breed_type, name = "n_tot")
pdSex_mix <- pdSex_mix %>% filter(sex == "male") %>% count(breed_type, name = "n_male")
pdSex_mix <- pdSex_mix %>% left_join(pdTot) %>% mutate(frac = n_male / n_tot)
pdSex_mix$breed_type <- factor(pdSex_mix$breed_type, levels = ybreaks)

# Intact males as a fraction of all dogs of each breed type (denominator pdTot), overlaid
pdSex_intact <- pdSex_intact %>% filter(sex == "male") %>% count(breed_type, name = "n_male")
pdSex_intact <- pdSex_intact %>% left_join(pdTot) %>% mutate(frac = n_male / n_tot)
pdSex_intact$breed_type <- factor(pdSex_intact$breed_type, levels = ybreaks)

p <- ggplot(pdSex_mix, aes(x = frac, y = breed_type))
p <- p + geom_col(aes(fill = breed_type), color = "#252525", width = 0.75)
p <- p + geom_col(fill = "#B2182B", color = NA, width = 0.75, alpha = 0.25, data = pdSex_intact)
p <- p + scale_fill_manual(values = c("single-breed" = "grey100", "mixed breed" = "#969696"))
p <- p + stat_txt(pdSex_mix.pval_l1) + stat_txt(pdSex_mix.pval_l2, line = 2)
p <- p + scale_y_discrete("", breaks = ylim_D, limits = ylim_D, labels = ylabels[ybreaks != ""],
                          expand = y_exp_D)
p <- p + scale_x_continuous("Fraction males",
                            limits = lim_cover(c(0, 0.54), c(pdSex_mix$frac, pdSex_intact$frac),
                                               "fig. S1 fraction males"))
p <- p + theme_histo()
pbar_Sex_mix <- p

# ---- Panel D (4): fraction intact by breed type ----
pdSter_mix_chisq <- chisq.test(table(pdSter_mix$breed_type, pdSter_mix$sterilization_status),
                               correct = TRUE)   # Pearson chi-squared, Yates continuity correction (2 x 2)
pdSter_mix.pval <- fmt_p_pm(pdSter_mix_chisq$p.value, prefix = "chisq p")   # plotmath
pdTot <- pdSter_mix %>% count(breed_type, name = "n_tot")
pdSter_mix <- pdSter_mix %>% filter(sterilization_status == "intact") %>% count(breed_type, name = "n_intact")
pdSter_mix <- pdSter_mix %>% left_join(pdTot) %>% mutate(frac = n_intact / n_tot)
pdSter_mix$breed_type <- factor(pdSter_mix$breed_type, levels = ybreaks)

p <- ggplot(pdSter_mix, aes(x = frac, y = breed_type))
p <- p + geom_col(aes(fill = breed_type), color = "#252525", width = 0.75)
p <- p + scale_fill_manual(values = c("single-breed" = "grey100", "mixed breed" = "#969696"))
p <- p + stat_txt(pdSter_mix.pval)
p <- p + scale_y_discrete("", breaks = ylim_D, limits = ylim_D, labels = ylabels[ybreaks != ""],
                          expand = y_exp_D)
p <- p + scale_x_continuous("Fraction intact")
p <- p + theme_histo()
p <- p + theme(axis.text.y = element_blank())
pbar_Ster_mix <- p

# ---- Panel B: primary cause of death ----
# All dogs that died in the mortality analysis, including those with no recorded cause;
# data S14 categories, ungrouped
cause_of_death <- raw_S14_SEQ_DOGS %>%
  filter(as.logical(deceased_in_mortality_hazard_analysis) %in% TRUE) %>%
  mutate(primary_cause_of_death = replace_na(as.character(primary_cause_of_death), "not recorded")) %>%
  count(primary_cause_of_death, name = "n") %>%
  rename(cause = primary_cause_of_death) %>%
  arrange(desc(n)) %>%
  mutate(frac  = n / sum(n),
         cause = factor(cause, levels = rev(cause)))   # largest at top

# Breaks labels longer than max_chars at the space closest to the middle
wrap_middle <- function(x, max_chars = 15) {
  sapply(x, function(s) {
    if (nchar(s) <= max_chars) return(s)
    spaces <- gregexpr(" ", s)[[1]]
    if (spaces[1] == -1) return(s)
    mid <- nchar(s) / 2
    pos <- spaces[which.min(abs(spaces - mid))]
    paste0(substr(s, 1, pos - 1), "\n", substr(s, pos + 1, nchar(s)))
  }, USE.NAMES = FALSE)
}

p <- ggplot(cause_of_death, aes(x = frac, y = cause))
p <- p + geom_bar(width = 0.6, stat = "identity", fill = "#969696",
                  color = "#252525", linewidth = 0.25)
p <- p + geom_text(aes(label = n, x = frac + 0.02),
                   hjust = 0, vjust = 0.5, size = txt_mm, color = "#252525")
p <- p + scale_y_discrete("", labels = function(x) wrap_middle(sentence_case(x)))
p <- p + scale_x_continuous("Fraction of deaths", breaks = c(0, 0.2, 0.4, 0.6),
                            limits = c(0, 0.7), expand = expansion(mult = c(0, 0.05)))
p <- p + theme_histo()
p_death <- p

# ---- Assemble and save ----
# Row 1: A (age, weight by data set) and B (causes of death); row 2: C (sex, sterilization by
# data set); row 3: D (single-breed vs mixed), category labels only on the leftmost plot
no_y_text <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
for (w in list(s1_w_AB, s1_w_C, s1_w_bottom)) stopifnot(isTRUE(all.equal(sum(w), sci_w_supp)))

row_AB <- plot_grid(pbox_Age, pbox_Weight, p_death, nrow = 1, rel_widths = s1_w_AB,
                    align = "h", axis = "tb",
                    labels = c("A", "", "B"), label_size = sci_panel_pt, label_x = 0, hjust = 0)
row_C  <- plot_grid(pbar_Sex, pbar_Ster, nrow = 1, rel_widths = s1_w_C, align = "h", axis = "tb",
                    labels = c("C", ""), label_size = sci_panel_pt, label_x = 0, hjust = 0)
row_D  <- plot_grid(pbox_Age_mix, pbox_Weight_mix + no_y_text,
                    pbar_Sex_mix + no_y_text, pbar_Ster_mix + no_y_text,
                    nrow = 1, rel_widths = s1_w_bottom, align = "h", axis = "tb",
                    labels = c("D", "", "", ""), label_size = sci_panel_pt, label_x = 0, hjust = 0)
grid <- plot_grid(row_AB, row_C, row_D, ncol = 1, rel_heights = s1_h)
save_sci_figure(grid, outpdf, width = sci_w_supp, height = sum(s1_h))

# ---- Numbers for the text ----
# Age at enrollment, sequenced dogs vs all enrolled dogs (mean ± SD and range)
stat_message(with(pdAge %>% filter(set %in% c("sequenced dogs", "all dogs")) %>% group_by(set) %>%
                    summarise(n = n(), m = mean(age_years), s = sd(age_years),
                              lo = min(age_years), hi = max(age_years), .groups = "drop"),
                  paste(sprintf("Main text (fig. S1A): age at enrollment, %s (n = %d): mean ± SD %.1f ± %.1f years; range %.2f to %.1f years",
                                as.character(set), n, m, s, lo, hi), collapse = "\n")))

stat_note("Main text: % female and % sterilized, sequenced dogs vs all enrolled dogs (fig. S1C)",
  bind_rows(pdSex %>% filter(sex == "female") %>%
              transmute(set, source, measure = "female", pct = round(100 * frac, 1)),
            pdSter %>% filter(sterilization_status == "sterilized") %>%
              transmute(set, source, measure = "sterilized", pct = round(100 * frac, 1))) %>%
    arrange(measure, set) %>% as.data.frame())

stat_note(sprintf("Main text: mixed- vs single-breed sequenced dogs (fig. S1D; adult weight: older than %g years)",
                  min_adult_age),
  pd %>% group_by(breed_type) %>%
    summarise(n = n(),
              median_age = median(age_years, na.rm = TRUE),
              mean_age   = round(mean(age_years, na.rm = TRUE), 2),
              n_adult    = sum(age_years > min_adult_age & !is.na(weight_kg), na.rm = TRUE),
              mean_adult_weight = round(mean(weight_kg[age_years > min_adult_age], na.rm = TRUE), 1),
              pct_sterilized = round(100 * mean(sterilization_status == "sterilized", na.rm = TRUE), 1),
              .groups = "drop") %>% as.data.frame())

stat_note("Main text: primary cause of death, dogs that died in the mortality analysis (fig. S1B)",
  cause_of_death %>% mutate(pct = round(100 * frac, 1)) %>% select(cause, n, pct) %>% as.data.frame())

stats_end()
