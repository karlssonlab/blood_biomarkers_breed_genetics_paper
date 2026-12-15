# plot_fig_1_DEMOG.R
# Demographics of the sequenced Dog Aging Project cohort: age, weight and ancestry complexity,
# and how breed size explains body weight in single-breed dogs and complex mixes.
#
# Produces: Fig. 1, panels A-E. A: age (top) and weight (bottom) by data set (surveys, blood traits,
#           blood traits & died); B: cumulative fraction of dogs by number of breeds with >5%
#           ancestry; C: adult weight density for single-breed dogs, all mixed-breed dogs and
#           complex mixes, with Hartigan's dip test; D: adult single-breed dogs by weight, coloured
#           by breed size group; E: ancestry of adult complex mixes by breed size group across
#           weight bins. R² of weight predicted from breed ancestry (table S1) in D and E.
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S12, S14, S15; table S1 for the R² labels);
#           caches/fig_1_DEMOG/dip_test_results.tsv (dip-test cache, if present)
# Writes:   ../figures_pdf|png|svg/fig_1_DEMOG.*; caches/fig_1_DEMOG/dip_test_results.tsv;
#           ../figures_stats/plot_fig_1_DEMOG.stats.txt, .tests.tsv
# Run after: nothing in figure_scripts/ (table S1, made by make.table_S1_SIZE_PRED.R, which is not
#           shared, is read from DAP_supp_data.rds)

library(tidyverse)
library(cowplot)
library(scales)   # comma()

source("util.cleaning.R")
stats_begin("plot_fig_1_DEMOG")

# ---- Settings ----
outpdf             <- file.path(local_dir, "figures_pdf", "fig_1_DEMOG.pdf")
max_weight_plotted <- 70       # kg, right end of the weight axes in C-E
binwidth           <- 3        # kg, weight histogram bins (D, E)
min_adult_age      <- 2        # years; C, D, E and the weight statistics use adult dogs only (older than this)
complex_max_anc    <- 0.4      # complex mix: no more than this ancestry fraction from any one breed
dip_B              <- 100000   # bootstrap replicates for the dip-test P value (part of the cache key)
dip_seed           <- 1        # seed set before each dip test
dip_alpha          <- 0.05     # dip test: p below this is evidence against unimodality (dip_reject)
sig_p              <- 0.01     # panel A: brackets and star for Wilcoxon p below this
dip_cache_file     <- file.path(cache_root, "fig_1_DEMOG", "dip_test_results.tsv")   # dip-test results (slow to simulate)
dens_max           <- 0.04     # panel C: top y break; the p values sit just above it
small_kg           <- 5        # kg, very small (toy-sized) dogs, for the text
large_kg           <- 40       # kg, very large (giant-sized) dogs, for the text
mid_lo             <- 9        # kg, lower end of the weight range described for village dogs
mid_hi             <- 27       # kg, upper end of that range
fig1_w <- c(A = 1.3, B = 1.55, C = 1.6, D = 1.4, E = 1.4)   # inches, panel widths; sum to sci_w2
fig1_h <- 2.125                                              # inches, figure height

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()
drop_excluded_dogs()
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

raw_S15_BREED_ANC    <- standardize_breed_names(raw_S15_BREED_ANC, pop)
raw_S12_BREED_PHENOS <- standardize_breed_names(raw_S12_BREED_PHENOS, breed)
raw_S14_SEQ_DOGS     <- standardize_breed_names(raw_S14_SEQ_DOGS, standardized_breed)

# Sequenced dogs (data S14), yes/no columns as logical
indata <- convert_yesno_to_logical(raw_S14_SEQ_DOGS)

# Breed ancestry per dog (data S15)
anc <- raw_S15_BREED_ANC %>% rename(Breed = pop) %>%
  mutate(Breed = tolower(str_replace_all(Breed, "_", " ")))

# Breed size group, one row per breed (column Size.Group_DAP in data S12)
breedsizes <- raw_S12_BREED_PHENOS %>%
  rename(Breed = breed, Size.Group = Size.Group_DAP) %>%
  mutate(Breed = tolower(Breed)) %>%
  select(Breed, Size.Group) %>%
  distinct()

# Ancestry breeds without a size group are "Variable"
breedsizes <- anc %>% select(Breed) %>% distinct() %>%
  full_join(breedsizes) %>% replace_na(list(Size.Group = "Variable")) %>%
  select(Breed, Size.Group)

indata <- indata %>%
  filter(!is.na(dog_id) & !is.na(weight_kg)) %>%
  mutate(source = "seqDAP") %>%
  rename(age_years = Estimated_Age_Years_at_HLES)

# ---- Data sets compared in panel A ----
labels <- indata %>%
  filter(survey_data) %>%
  select(dog_id) %>%
  mutate(set = "Surveys")

# Blood traits: CBC, chemistry or metabolites
labels <- labels %>%
  bind_rows(
    indata %>%
      filter(complete_blood_counts | serum_chemistry_panel | plasma_metabolites) %>%
      select(dog_id) %>%
      mutate(set = "Blood traits")
  )

# Dogs that died during follow-up (mortality analysis), shown as a row below "Blood traits"
deceased_ids <- indata %>%
  filter(as.logical(deceased_in_mortality_hazard_analysis) %in% TRUE) %>%
  pull(dog_id)

# ---- Population type ----
indata <- indata %>%
  select(
    dog_id, source, age_years, Breed = standardized_breed, single_breed, sex,
    sterilization_status, weight_kg, top_breed, max_percent_ancestry,
    num_breeds_greater_than_five_percent
  ) %>%
  mutate(
    # Mixed-breed dogs without ancestry estimates are excluded from breed analyses (NA)
    breed_type = case_when(
      single_breed                ~ "single-breed",
      is.na(max_percent_ancestry) ~ NA_character_,
      TRUE                        ~ "mixed breed"
    ),
    poptype    = case_when(
      breed_type == "single-breed"                ~ "single-breed",
      is.na(max_percent_ancestry)                 ~ NA_character_,
      max_percent_ancestry > complex_max_anc      ~ "simple mix",
      TRUE                                        ~ "complex mix"
    )
  )

n_mixed   <- sum(indata$breed_type == "mixed breed", na.rm = TRUE)
n_noanc   <- sum(is.na(indata$breed_type))
n_complex <- sum(indata$poptype == "complex mix", na.rm = TRUE)
stat_message(sprintf(
  "Main text, Fig. 1: sequenced dogs with a recorded weight: %d; excluded from breed analyses (mixed-breed, no ancestry estimate): %d",
  nrow(indata), n_noanc))
stat_message(sprintf(
  "Main text: complex mixes (<= %g%% from any one breed): %d (%.1f%% of mixed-breed dogs)",
  100 * complex_max_anc, n_complex, 100 * n_complex / n_mixed))

indata <- indata %>%
  mutate(weight_rounded = floor(weight_kg / binwidth) * binwidth)

# ---- Plot themes ----
theme_categ_y <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(
      axis.title = element_text(size = 7),
      axis.text  = element_text(size = 6),
      legend.position = c(0.98, 0.98),
      legend.text     = element_text(size = min_txt_pt),
      legend.title    = element_blank(),
      legend.key.size = unit(0.2, "cm"),
      legend.justification.inside = c(1.05, 1.25),
      legend.box.just = "right",
      axis.ticks.y    = element_blank(),
      axis.line.y     = element_blank(),
      axis.line.x     = element_line(linewidth = 0.25),
      axis.ticks.x    = element_line(linewidth = 0.25),
      strip.text.x    = element_text(size = 7, hjust = 0.5,
                                     face = "bold", lineheight = 1),
      plot.margin     = margin(5, 3, 5, 3)
    )
}

theme_quant <- function() {
  (theme_cowplot(7) + theme_axis_text()) %+replace%
    theme(
      axis.title = element_text(size = 7),
      axis.text  = element_text(size = 6),
      legend.position     = c(0.98, 0.98),
      legend.justification = c("right", "top"),
      legend.text         = element_text(size = min_txt_pt),
      legend.title        = element_blank(),
      legend.key.size     = unit(0.2, "cm"),
      legend.box.just     = "right",
      axis.line           = element_line(linewidth = 0.25),
      axis.ticks          = element_line(linewidth = 0.25),
      panel.grid.major.y  = element_line(linewidth = 0.2, color = "grey80"),
      strip.text.x        = element_text(size = 7, hjust = 0.5,
                                         face = "bold", lineheight = 1),
      plot.margin         = margin(5, 3, 5, 3)
    )
}

# ---- Weight of single-breed vs mixed-breed adult dogs (stats log only) ----
invisible(wilcox.test(weight_kg ~ single_breed,
                      data = indata %>% filter(age_years > min_adult_age, !is.na(breed_type))))

# ---- Panel A data: age and weight by data set ----
labels <- labels %>%
  as_tibble() %>%
  mutate(set = as.character(set))

# Dogs per set, for the y-axis labels
counts <- labels %>%
  group_by(set) %>%
  count() %>%
  ungroup()

# Upper whisker, used for the x-axis limits
get_upper_whisker <- function(x) {
  x <- x[!is.na(x)]
  qs <- quantile(x, probs = c(0.25, 0.75))
  iqr <- qs[2] - qs[1]
  max(x[x <= qs[2] + 1.5 * iqr])
}

pd <- indata %>% inner_join(labels, by = "dog_id")
pd <- pd %>% select(dog_id, set, weight_kg, age_years)
pdAge    <- pd %>% select(dog_id, set, age_years)   %>% filter(!is.na(age_years))
pdWeight <- pd %>% select(dog_id, set, weight_kg)   %>% filter(!is.na(weight_kg))

counts <- counts %>%
  mutate(ylabel = paste(set, "\n(N=", comma(n, accuracy = 1), ")", sep = ""))
stat_note("Fig. 1A: dogs per data set (y-axis N)", as.data.frame(counts))
ylabels <- counts %>% arrange(set) %>% pull(ylabel)
ybreaks <- counts %>% arrange(set) %>% pull(set)

pdAge$set    <- factor(pdAge$set,    levels = ybreaks)
pdWeight$set <- factor(pdWeight$set, levels = ybreaks)

# Row for blood-trait dogs that died, below "Blood traits" (first level = bottom row)
dead_set <- "Blood traits & deceased"
ybreaksA <- c(dead_set, ybreaks)

# Adds the died row to the age or weight data, with matching y labels
add_dead_row <- function(df) {
  dead <- df %>% filter(set == "Blood traits", dog_id %in% deceased_ids) %>% mutate(set = dead_set)
  list(data   = bind_rows(df %>% mutate(set = as.character(set)), dead) %>%
                  mutate(set = factor(set, levels = ybreaksA)),
       labels = c(paste0("Blood traits &\ndied (N=", comma(nrow(dead), accuracy = 1), ")"), ylabels))
}

# Brackets with a star, drawn only for comparisons with p < sig_p (Wilcoxon rank-sum), each between
# independent groups: blood-trait dogs vs survey dogs without blood traits (most blood-trait
# dogs also have surveys); and blood-trait dogs that died vs those that did not. Each bracket
# is drawn between the two rows.
# One star for p < sig_p (the legend says "*, p < 0.01"). All p values go to the stats log.
p_stars <- function(p) ifelse(p < sig_p, "*", "")
signif_brackets <- function(df, value, y_pos, what) {   # y_pos: x-axis scale (maxX), for offsets
  v    <- function(sets) df[[value]][df$set %in% sets]
  bt   <- df %>% filter(set == "Blood traits")
  died <- bt[[value]][bt$dog_id %in% deceased_ids]
  surv <- bt[[value]][!(bt$dog_id %in% deceased_ids)]
  sv   <- df %>% filter(set == "Surveys", !dog_id %in% bt$dog_id)   # survey dogs without blood traits
  sv_only <- sv[[value]]
  tests <- tibble(
    comparison = c("Surveys without blood traits vs Blood traits", "Died vs survived (blood-trait dogs)"),
    n1 = c(length(sv_only), length(died)),
    n2 = c(length(v("Blood traits")), length(surv)),
    p  = c(wilcox.test(sv_only, v("Blood traits"))$p.value, wilcox.test(died, surv)$p.value),
    rows = list(c("Surveys", "Blood traits"), c(dead_set, "Blood traits"))) %>%
    mutate(stars = p_stars(p))
  stat_note(paste0("Fig. 1A ", what, " (Wilcoxon rank-sum)"), as.data.frame(tests %>% select(-rows)))
  # Mean ± SD per group, for the text
  msd <- function(x) {
    sprintf("%.1f ± %.1f (n = %d)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), sum(!is.na(x)))
  }
  stat_note(paste0("Main text, Fig. 1A ", what, ": mean ± SD"),
            data.frame(group = c("Surveys", "Blood traits (all)", "Blood traits, died", "Blood traits, survived"),
                       mean_sd = c(msd(v("Surveys")), msd(v("Blood traits")), msd(died), msd(surv))))
  sig <- tests %>% filter(p < sig_p)
  if (nrow(sig) == 0) return(NULL)
  # One x position just right of the longest whisker; each bracket is shortened at both
  # ends (gap) so adjacent brackets do not join
  whisk <- df %>% group_by(set) %>% summarize(w = get_upper_whisker(.data[[value]]), .groups = "drop")
  x0  <- max(whisk$w) + 0.05 * y_pos
  tip <- 0.03 * y_pos
  gap <- 0.12
  lo  <- sapply(sig$rows, function(r) min(match(r, ybreaksA))) + gap
  hi  <- sapply(sig$rows, function(r) max(match(r, ybreaksA))) - gap
  list(
    annotate("segment", x = x0, xend = x0, y = lo, yend = hi, linewidth = 0.25),
    annotate("segment", x = x0 - tip, xend = x0, y = c(lo, hi), yend = c(lo, hi), linewidth = 0.25),
    annotate("text", x = x0 + 0.02 * y_pos, y = (lo + hi) / 2, label = sig$stars,
             hjust = 0, vjust = 0.75, size = txt_mm)   # vjust: asterisks sit high in the line
  )
}

# coord_cartesian zooms rather than setting limits (limits would drop dogs before the box
# statistics); the right side leaves room for the brackets, and clip = "off" keeps the star whole.

# ---- Panel A (top): age by data set ----
maxX <- ceiling(get_upper_whisker(pdAge$age_years)) * 1.1

ageA   <- add_dead_row(pdAge)
pdAgeA <- ageA$data

p <- ggplot(pdAgeA, aes(x = age_years, y = set))
p <- p + geom_boxplot(fill = NA, outlier.size = 0.5, outlier.alpha = 0.25,
                      outlier.shape = NA, linewidth = 0.25, width = 0.5)
p <- p + signif_brackets(pdAgeA, "age_years", maxX, "age")
p <- p + scale_y_discrete("", breaks = ybreaksA, labels = ageA$labels)
p <- p + scale_x_continuous("Age (years)", expand = expansion(mult = c(0.01, 0)))
p <- p + coord_cartesian(xlim = c(0, maxX * 1.2), clip = "off")
p <- p + theme_categ_y()
pbox_Age <- p

# ---- Panel A (bottom): weight by data set ----
maxX <- ceiling(get_upper_whisker(pdWeight$weight_kg)) * 1.1

weightA   <- add_dead_row(pdWeight)
pdWeightA <- weightA$data

p <- ggplot(pdWeightA, aes(x = weight_kg, y = set))
p <- p + geom_boxplot(fill = NA, outlier.size = 0.5, outlier.alpha = 0.25,
                      outlier.shape = NA, linewidth = 0.25, width = 0.5)
p <- p + signif_brackets(pdWeightA, "weight_kg", maxX, "weight")
p <- p + scale_y_discrete("", breaks = ybreaksA, labels = weightA$labels)
p <- p + scale_x_continuous("Dog's weight (kg)", expand = expansion(mult = c(0.01, 0)))
p <- p + coord_cartesian(xlim = c(0, maxX * 1.2), clip = "off")
p <- p + theme_categ_y()
pbox_Weight <- p

# ---- Panel B: cumulative fraction of dogs by number of breeds with >5% ancestry ----
pd <- indata %>%
  select(
    dog_id, source, single_breed, Breed, top_breed,
    max_percent_ancestry, poptype, num_breeds_greater_than_five_percent
  ) %>%
  mutate(num_breeds_greater_than_five_percent =   # single-breed dogs count as one breed
           if_else(single_breed, 1L, num_breeds_greater_than_five_percent))

# Dogs per source (all dogs have source "seqDAP")
pd_tot <- pd %>%
  select(source, dog_id) %>%
  distinct() %>%
  group_by(source) %>%
  count() %>%
  rename(number_total = n)

# Denominator of the fractions: all dogs, including those without a population type
# (number_total from pd_tot for the bars, the global number_total for the bar labels; both
# count every dog)
number_total <- length(pd$dog_id)

# Dogs by population type and number of breeds; cum = dogs with k or more breeds (bar "k+")
pd <- pd %>%
  filter(!is.na(num_breeds_greater_than_five_percent), !is.na(poptype)) %>%
  group_by(poptype, source, num_breeds_greater_than_five_percent) %>%
  count() %>%
  arrange(source, poptype, -num_breeds_greater_than_five_percent) %>%
  ungroup() %>%
  group_by(source, poptype) %>%
  mutate(cum = cumsum(n)) %>%
  filter(num_breeds_greater_than_five_percent <= 6 &
           num_breeds_greater_than_five_percent > 0) %>%
  left_join(pd_tot, by = "source") %>%
  mutate(frac = cum / number_total)

pd$poptype <- factor(pd$poptype, levels = c("single-breed", "simple mix", "complex mix"))

# Totals for the labels above bars (bins > 1)
pdsum <- pd %>%
  group_by(source, num_breeds_greater_than_five_percent) %>%
  summarize(total = sum(cum), .groups = "drop") %>%
  filter(num_breeds_greater_than_five_percent > 1)
stat_note("Fig. 1B: dogs with k or more breeds above 5% ancestry, by population type (frac of all dogs)",
          as.data.frame(pd))

p <- ggplot(pd, aes(x = num_breeds_greater_than_five_percent)) +
  geom_bar(aes(fill = poptype, y = frac), stat = "identity", width = 0.75,
           color = "#252525", linewidth = 0.25)
p <- p + geom_text(aes(label = total, y = total / number_total),
                   vjust = 0, hjust = 0.5, nudge_y = 0.02, size = txt_mm,
                   data = pdsum)
p <- p + scale_fill_manual(labels = sentence_case, values = c(
  "single-breed" = "#fafafa",
  "simple mix"   = "#969696",
  "complex mix"  = "#252525"
))
p <- p + scale_x_continuous("# breeds (>5%)",
                            breaks = c(1:6),
                            labels = paste(c(1:6), "+", sep = ""))
p <- p + scale_y_continuous(
  "% all dogs", breaks = c(0:4 / 4), limits = c(0, 1),
  labels = paste(c(0:4 / 4) * 100, "%", sep = ""),
  expand  = expansion(mult = c(0, 0))
)
p <- p + theme_quant() +
  theme(
    axis.line.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x  = element_text(margin = margin(t = 2)),
    axis.title.y = element_text(margin = margin(r = 0))
  )
psum <- p + guides(fill = guide_legend(byrow = TRUE)) +   # byrow: needed for key spacing in a vertical key
  theme(plot.margin = margin(t = 9, r = 5.5, b = 5.5, l = 5.5),   # top: keeps "100%" clear of the panel letter
        legend.key.spacing.y = unit(1.5, "pt"))

# ---- Adult dogs for panel D ----
pd <- indata %>%
  select(
    dog_id, age_years, Breed, top_breed, breed_type,
    weight_rounded, single_breed, max_percent_ancestry
  ) %>%
  mutate(
    Breed = if_else(
      single_breed,
      if_else(breed_type == "mixed breed", top_breed, Breed),
      "mixed"
    )
  ) %>%
  left_join(breedsizes %>% select(Breed, Size.Group) %>% distinct(), by = "Breed") %>%
  filter(age_years > min_adult_age, !is.na(breed_type))   # drops mixed-breed dogs without ancestry estimates

pd <- pd %>%
  mutate(poptype = case_when(
    single_breed                             ~ "single-breed",
    is.na(max_percent_ancestry)              ~ NA_character_,
    max_percent_ancestry > complex_max_anc   ~ "simple mix",
    TRUE                                     ~ "complex mix"
  ))

pd$poptype <- factor(pd$poptype, levels = c("single-breed", "simple mix", "complex mix"))

# ---- Panel C: adult weight density by ancestry type, with Hartigan's dip test ----
# Groups: single-breed, all mixed-breed dogs (rows duplicated from the mixed-breed dogs) and
# complex mixes. "All mixed" is simple and complex mixes together; mixed-breed dogs without
# ancestry estimates (breed_type NA) are in neither. Simple mixes are not shown on their own.
pd_density <- indata %>% filter(age_years > min_adult_age) %>%
  select(dog_id, breed_type, poptype, weight_kg) %>% filter(!is.na(weight_kg))
pd_density <- pd_density %>% filter(breed_type == "mixed breed") %>% mutate(poptype = "all mixed") %>%
  bind_rows(pd_density %>% filter(!is.na(poptype))) %>% select(-breed_type)
pd_density <- pd_density %>%
  filter(poptype != "simple mix") %>%
  mutate(poptype = factor(poptype, levels = c("single-breed", "all mixed", "complex mix")))

# P value as a plotmath expression: "p <= 10^-5" (drawn as ≤) when no bootstrap replicate was
# as extreme, "p == 7.3 %*% 10^-6" for small values, "p == '0.17'" otherwise
fmt_p_plotmath <- function(p, floor_exp = -5) {
  if (is.na(p)) return("p~'= NA'")
  if (p == 0) return(sprintf("p <= 10^%d", floor_exp))
  if (p >= 0.001) return(sprintf("p == '%s'", signif(p, 2)))
  e <- floor(log10(p)); m <- signif(p / 10^e, 2)
  sprintf("p == %s %%*%% 10^%d", format(m, nsmall = 1), e)
}

# Dip-test P per facet; the dip statistic goes to the stats log only (panel C is narrow)
make_bimodality_annotations <- function(results) {
  floor_exp <- round(log10(1 / dip_B))

  results %>%
    mutate(
      dip_label = sapply(dip_p, fmt_p_plotmath, floor_exp = floor_exp)
    ) %>%
    select(poptype, dip_label)
}

# Dip test per group, P by simulation (bootstrap from the uniform null, dip_B replicates).
# Without simulate.p.value = TRUE, dip.test ignores B and interpolates P from a table, which
# gives P = 0 beyond the table's last value. The simulation is slow, so results are cached;
# the cache is reused only if n, a checksum of the weights per group, and dip_B are unchanged.
dip_input <- pd_density %>%
  filter(!is.na(weight_kg)) %>%
  group_by(poptype) %>%
  summarize(n = n(), checksum = sum(round(as.numeric(weight_kg), 6) * seq_along(weight_kg)), .groups = "drop") %>%
  mutate(poptype = as.character(poptype), B = dip_B)
dip_cached <- if (file.exists(dip_cache_file)) read_tsv(dip_cache_file, show_col_types = FALSE) else NULL
dip_cache_ok <- !is.null(dip_cached) &&
  isTRUE(all.equal(dip_cached %>% select(poptype, n, checksum, B) %>% arrange(poptype),
                   dip_input %>% arrange(poptype), check.attributes = FALSE, tolerance = 1e-8))
if (dip_cache_ok) {
  message("Fig. 1C dip tests: using cache ", dip_cache_file)
  results <- dip_cached %>% select(poptype, n, dip_statistic, dip_p, dip_reject)
} else {
  message("Fig. 1C dip tests: simulating P values (B = ", dip_B, "); this takes a few minutes")
  results <- pd_density %>%
    filter(!is.na(weight_kg)) %>%
    group_by(poptype) %>%
    group_modify(~ {
      x <- as.numeric(.x$weight_kg)
      n <- length(x)
      if (n < 3 || length(unique(x)) < 2)
        return(tibble(n = n, dip_statistic = NA_real_, dip_p = NA_real_, dip_reject = NA))
      set.seed(dip_seed)
      dip_res <- diptest::dip.test(x, simulate.p.value = TRUE, B = dip_B)
      tibble(n             = n,
             dip_statistic = unname(dip_res$statistic),
             dip_p         = dip_res$p.value,
             dip_reject    = dip_res$p.value < dip_alpha)
    }) %>%
    ungroup() %>%
    mutate(poptype = as.character(poptype))
  dir.create(dirname(dip_cache_file), recursive = TRUE, showWarnings = FALSE)
  write_tsv(results %>% left_join(dip_input, by = c("poptype", "n")), dip_cache_file)
}
# A simulated P of 0 means no replicate was as extreme: P < 1/B
results <- results %>% mutate(dip_p_floor = dip_p == 0)

cat(sprintf(
  "\nFig. 1C: Hartigan's dip test of adult weight by ancestry type (bootstrap P, %s replicates)\n",
  format(dip_B, big.mark = ",", scientific = FALSE)))
print(results, width = Inf)
annot <- make_bimodality_annotations(results) %>%
  # same facet order as the curves (a character column would order facets alphabetically)
  mutate(poptype = factor(poptype, levels = levels(factor(pd_density$poptype))))

annot <- annot %>% mutate(weight_kg = 3, y = dens_max + 0.001)

label_map <- c(
  "single-breed" = "Single-\nbreed",   # two lines: panel C is narrow
  "simple mix"   = "Simple\nmixes",
  "complex mix"  = "Complex\nmixes",
  "all mixed"  = "Mixed\nbreed"
)

p <- ggplot(pd_density, aes(x = weight_kg))
p <- p + geom_density(aes(fill = poptype), color = "black", linewidth = 0.25, alpha = 0.5)
p <- p + geom_text(aes(y = y, label = dip_label), data = annot, hjust = 0, vjust = 0, size = txt_mm,
                   parse = TRUE)   # plotmath, for the superscript
p <- p + scale_fill_manual(values = c("single-breed" = "#fafafa", "complex mix" = "#252525",
                                      "all mixed" = "#969696"))
p <- p + scale_y_continuous("Density", limits = c(0, dens_max + 0.006),   # room for the one-line p text
                            breaks = c(0, 0.01, 0.02, 0.03, 0.04), expand = expansion(0, 0))
p <- p + scale_x_continuous("Dog's weight (kg)", breaks = c(0, 25, 50),
                            expand = expansion(mult = c(0.01, 0.05)))   # right: 5% so the p values fit
p <- p + coord_cartesian(xlim = c(0, max_weight_plotted))
p <- p + facet_wrap(~poptype, nrow = 1, labeller = labeller(poptype = label_map))
p <- p + theme_quant()
p <- p + theme(legend.position = "none",
               strip.text.x = element_text(size = 6, hjust = 0, vjust = 0, face = "bold",
                                           margin = margin(t = 2, b = 2), color = "black"),
               strip.background = element_rect(fill = "white", color = NA))
p_density <- p

# ---- R² of body weight predicted from breed (labels in panels D and E) ----
# From table S1 (raw_S1_SIZE_PRED): one row per set, the row of the predicted-weight term
# (it carries the set's n and R²)
size_pred <- raw_S1_SIZE_PRED %>%
  filter(term == "pred_weight") %>%
  transmute(set = as.character(set), n = as.integer(n), r2 = as.numeric(r2))
stopifnot(nrow(size_pred) == 3, !anyNA(size_pred$n), !anyNA(size_pred$r2))
print(size_pred)
r2_label <- function(pattern) {
  x <- size_pred %>% filter(str_detect(set, pattern))
  stopifnot(nrow(x) == 1)
  sprintf("R² = %.2f", x$r2)   # N is given in panel A
}
r2_label_D <- r2_label("^Single")    # single-breed dogs
r2_label_E <- r2_label("^Complex")   # complex mixes
# Top-left corner; the y axes of D and E are expanded at the top so the label sits above the
# tallest bar
r2_annot <- function(lab) {
  annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.05, vjust = 1.2, size = txt_mm,
           lineheight = 0.9)
}
r2_y_expand <- expansion(mult = c(0.02, 0.15))
size_labels <- function(x) sub("Toy and Small", "Toy/Small", x, fixed = TRUE)   # short key label

size_colors <- c(
  "Toy and Small" = "#8dd3c7",
  "Medium"        = "#FFED6F",
  "Standard"      = "#bebada",
  "Large"         = "#fb8072",
  "Giant"         = "#80b1d3",
  "Variable"      = "#bdbdbd"
)
size_levels <- names(size_colors)

# ---- Panel D: single-breed weight distribution by breed size group ----
pdCounts <- pd %>%
  filter(single_breed & !is.na(Size.Group)) %>%
  group_by(poptype, weight_rounded, Size.Group) %>%
  count() %>%
  rename(ndogs = n)

pdCounts$Size.Group <- factor(pdCounts$Size.Group, levels = size_levels)

p <- ggplot(
  pdCounts %>% filter(weight_rounded <= max_weight_plotted),
  aes(x = weight_rounded, y = ndogs, fill = Size.Group)
)
p <- p + geom_bar(
  stat = "identity",
  width = binwidth,
  alpha = 1,
  color = "grey40",
  linewidth = 0.1     # mm = 0.28 pt, Science minimum line weight
)
p <- p + scale_fill_manual(values = size_colors, labels = size_labels)
p <- p + scale_y_continuous(
  "# dogs",
  breaks = c(-5:6) * 100,
  labels = abs(c(-5:6) * 100),
  expand = r2_y_expand
)
p <- p + scale_x_continuous(
  "Dog's weight (kg)",
  limits = c(-binwidth / 2, max_weight_plotted + binwidth / 2),
  expand = expansion(mult = c(0.025, 0))
)
p <- p + labs(fill = "Breed size")
p <- p + r2_annot(r2_label_D)
p <- p + theme_quant()
# The breed-size key is shared by D and E and inset at the top right of D (R² is top left)
key_inset <- theme(legend.position = c(1, 1), legend.justification = c(1, 1),
                   legend.direction = "vertical",
                   legend.title = element_blank(),
                   legend.background = element_blank(),
                   legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
                   legend.text = element_text(size = min_txt_pt, margin = margin(l = 1.5)),
                   legend.key.size = unit(0.18, "cm"))
group_title <- theme(plot.title = element_text(size = min_txt_pt, face = "bold", hjust = 0,
                                               margin = margin(b = 2)))   # group named at the top, as in C
pbreed <- p + ggtitle("Single-breed") + key_inset + group_title

# ---- Panel E: complex-mix ancestry by breed size group across weight bins ----
# Adult complex mixes with a weight (the same age filter as C, D and the table S1 R²)
pdSums <- indata %>%
  filter(age_years > min_adult_age, !single_breed & max_percent_ancestry <= complex_max_anc) %>%
  select(dog_id, weight_rounded) %>%
  inner_join(anc, by = "dog_id")

# Sum of ancestry fractions per size group and weight bin, as a fraction of all ancestry
pdSums <- pdSums %>%
  left_join(breedsizes, by = "Breed") %>%
  group_by(Size.Group, weight_rounded) %>%
  summarize(ndogs = sum(pct), .groups = "drop")
pdSums <- pdSums %>%
  mutate(frac = ndogs / sum(pdSums$ndogs))

pdSums$Size.Group <- factor(pdSums$Size.Group, levels = size_levels)

p <- ggplot(
  pdSums %>% filter(weight_rounded <= max_weight_plotted),
  aes(x = weight_rounded, y = frac)
)
p <- p + geom_bar(
  aes(fill = Size.Group),
  stat = "identity",
  width = binwidth,
  alpha = 1,
  color = "grey40",
  linewidth = 0.1     # mm = 0.28 pt, Science minimum line weight
)
p <- p + scale_fill_manual(values = size_colors, labels = size_labels)
p <- p + scale_y_continuous(
  "Fraction of ancestry",
  breaks = c(0, 0.05, 0.1),
  expand = r2_y_expand
)
p <- p + scale_x_continuous(
  "Dog's weight (kg)",
  limits = c(-binwidth / 2, max_weight_plotted + binwidth / 2),
  expand = expansion(mult = c(0.025, 0))
)
p <- p + r2_annot(r2_label_E)
p <- p + theme_quant() + theme(legend.position = "none")
pmixed <- p + ggtitle("Complex mixes") + group_title

# ---- Combine panels and save ----
# Science 2-column width, one row: A (age above weight), B, C, D, E; rel_widths are inches
stopifnot(isTRUE(all.equal(sum(fig1_w), sci_w2)))
# A: no left margin, so the longest (right-aligned) label starts under the panel letter
col_A  <- plot_grid(pbox_Age + theme(plot.margin = margin(t = 5, r = 3, b = 5, l = 0)),
                    pbox_Weight + theme(plot.margin = margin(t = 5, r = 3, b = 5, l = 0)),
                    ncol = 1, align = "v", axis = "lr")
row_DE <- plot_grid(pbreed, pmixed, nrow = 1, labels = c("D", "E"), label_size = sci_panel_pt,
                    label_x = 0, hjust = 0)
grid   <- plot_grid(col_A, psum, p_density, row_DE, nrow = 1,
                    rel_widths = c(fig1_w[c("A", "B", "C")], sum(fig1_w[c("D", "E")])),
                    labels = c("A", "B", "C", ""), label_size = sci_panel_pt,
                    label_x = 0, hjust = 0)   # letters flush left (default hjust = -0.5 indents them)

save_sci_figure(grid, outpdf, width = sci_w2, height = fig1_h)

# ---- Numbers for the text: body weight extremes in adult dogs ----
w_text <- indata %>%
  filter(age_years > min_adult_age, !is.na(weight_kg), poptype %in% c("single-breed", "complex mix")) %>%
  group_by(poptype) %>%
  summarize(n = n(),
            pct_small   = 100 * mean(weight_kg < small_kg),
            pct_large   = 100 * mean(weight_kg > large_kg),
            pct_extreme = 100 * mean(weight_kg < small_kg | weight_kg > large_kg),
            pct_mid     = 100 * mean(weight_kg >= mid_lo & weight_kg <= mid_hi),
            .groups = "drop")
stat_message(paste(sprintf("Main text (Fig. 1, D and E): adult %s (n = %d): <%g kg %.1f%%; >%g kg %.1f%%; either %.1f%%; %g-%g kg %.1f%%",
                           w_text$poptype, w_text$n, small_kg, w_text$pct_small, large_kg, w_text$pct_large,
                           w_text$pct_extreme, mid_lo, mid_hi, w_text$pct_mid), collapse = "\n"))

# Chi-squared tests, complex mixes vs single-breed dogs
w_dogs <- indata %>%
  filter(age_years > min_adult_age, !is.na(weight_kg), poptype %in% c("single-breed", "complex mix")) %>%
  mutate(extreme = weight_kg < small_kg | weight_kg > large_kg,
         mid     = weight_kg >= mid_lo & weight_kg <= mid_hi)
chisq_extreme <- chisq.test(table(w_dogs$poptype, w_dogs$extreme))
chisq_mid     <- chisq.test(table(w_dogs$poptype, w_dogs$mid))
stat_note(sprintf(paste("Main text: adult single-breed dogs vs complex mixes,",
                        "%% weighing %g-%g kg and %% under %g or over %g kg"),
                  mid_lo, mid_hi, small_kg, large_kg),
          w_dogs %>% group_by(poptype) %>%
            summarise(n = n(), pct_mid = round(100 * mean(mid), 1),
                      pct_extreme = round(100 * mean(extreme), 1), .groups = "drop") %>%
            as.data.frame())
stat_message(sprintf("Main text: chi-squared, <%g or >%g kg: X2 = %.1f, p = %.2g; %g-%g kg: X2 = %.1f, p = %.2g",
                     small_kg, large_kg, chisq_extreme$statistic, chisq_extreme$p.value,
                     mid_lo, mid_hi, chisq_mid$statistic, chisq_mid$p.value))

stats_end()
