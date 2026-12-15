# plot_fig_S13_NUM_BREEDS.R
# How many breeds a breed-based model needs: for the top X breeds by total ancestry, the share of
# dogs whose breed ancestries (at or above a cutoff) all fall within those X breeds.
#
# Produces: fig. S13 (one panel). Stats log: breeds needed to cover 50-95% of dogs; single-breed
#           dogs in the breeds with published breed-specific reference intervals; coverage of dogs
#           by the breeds of the breed trait score model (data S8).
# Reads:    ../figure_input_data/DAP_supp_data.rds (data S8, S14, S15)
# Writes:   ../figures_pdf/fig_S13_NUM_BREEDS.pdf, ../figures_png/fig_S13_NUM_BREEDS.png,
#           ../figures_svg/fig_S13_NUM_BREEDS.svg; ../figures_stats/plot_fig_S13_NUM_BREEDS.stats.txt
# Run after: nothing (reads only the supplementary data)

library(tidyverse)
library(cowplot)

source("util.cleaning.R")
stats_begin("plot_fig_S13_NUM_BREEDS")

# ---- Settings ----
outpdf       <- file.path(local_dir, "figures_pdf", "fig_S13_NUM_BREEDS.pdf")
outpng       <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))
fig_w        <- 3.5                       # inches
fig_h        <- 3                         # inches
cutpcts      <- c(0.02, 0.05)             # ancestry cutoffs: a breed counts for a dog at or above this fraction
targets      <- c(0.5, 0.8, 0.9, 0.95)    # shares of dogs for which the breeds needed are reported
model_cutpct <- 0.05                      # ancestry cutoff for the coverage by the model breeds
model_target <- 0.95                      # share of dogs defining the "most common breeds" compared with the model
model_table  <- "data S8"                 # table of the breed trait score model (named in the stats log)
n_ri_expected <- 14                       # breeds with breed-specific reference intervals in those studies
# Breeds with published breed-specific reference intervals (Lawrence et al. 2013; Chang et al. 2016;
# Zaldivar-Lopez et al. 2011): each Dog Aging Project breed name counted for this estimate, and the
# breed name used in those studies. These equivalences apply only to this count (see below).
ri_study_breeds <- tribble(
  ~breed,                          ~study_breed,
  "labrador_retriever",            "labrador retriever",
  "german_shepherd_dog",           "german shepherd dog",
  "golden_retriever",              "golden retriever",
  "cocker_spaniel",                "cocker spaniel",
  "english_cocker_spaniel",        "cocker spaniel",
  "west_highland_white_terrier",   "west highland white terrier",
  "jack_russell_terrier",          "jack russell terrier",
  "english_springer_spaniel",      "english springer spaniel",
  "american_pit_bull_terrier",     "staffordshire bull terrier",
  "yorkshire_terrier",             "yorkshire terrier",
  "border_collie",                 "border collie",
  "rottweiler",                    "rottweiler",
  "cavalier_king_charles_spaniel", "cavalier king charles spaniel",
  "boxer",                         "boxer",
  "greyhound",                     "greyhound"
)

# ---- Load data ----
if (!exists("raw_S15_BREED_ANC")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))
  rm(dat)
}
sentence_case_raw_labels()
drop_excluded_dogs()
drop_non_breed_ancestry()   # village-dog and wolf ancestry is not breed ancestry (util.cleaning.R)

# Data S15 also holds reference-panel dogs that are not in the sequenced cohort; keep only
# sequenced dogs (data S14) so the coverage is for the Dog Aging Project dogs
anc_all <- raw_S15_BREED_ANC %>% rename(breed = pop) %>% filter(!is.na(pct)) %>%
  filter(as.character(dog_id) %in% as.character(raw_S14_SEQ_DOGS$dog_id))
anc_all <- anc_all %>% mutate(pct = as.numeric(pct))
# Fractions, as in dog_ancestry(); the cutoffs are fractions
if (max(anc_all$pct) > 1) anc_all <- anc_all %>% mutate(pct = pct / 100)

# Total ancestry per breed across the sequenced dogs (defines the top X breeds)
breed_totals <- anc_all %>%
  group_by(breed) %>%
  summarise(total_frac = sum(pct, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total_frac))

# ---- Coverage curves ----
# Number of dogs whose breeds at or above cutpct are all among the top X breeds
count_covered_dogs <- function(X, cutpct) {
  anc_cut <- anc_all %>%
    filter(pct >= cutpct) %>%
    select(dog_id, breed)

  top_breeds <- breed_totals %>%
    slice_head(n = X) %>%
    transmute(breed, fnd = TRUE)

  fnd <- anc_cut %>%
    left_join(top_breeds, by = "breed") %>%
    mutate(fnd = replace_na(fnd, FALSE))

  fnd %>%
    group_by(dog_id) %>%
    summarise(all_fnd = all(fnd), .groups = "drop") %>%
    summarise(n_dogs_covered = sum(all_fnd), .groups = "drop") %>%
    pull(n_dogs_covered)
}

max_X  <- nrow(breed_totals)
X_vals <- seq(1, max_X, by = 1)

# Denominator: dogs with at least one breed at or above the cutoff
n_total_by_cutpct <- tibble(cutpct = cutpcts) %>%
  mutate(
    n_total_dogs = map_int(
      cutpct,
      ~ n_distinct(anc_all %>% filter(pct >= .x) %>% pull(dog_id))
    )
  )

coverage_curve <- crossing(
  X = X_vals,
  cutpct = cutpcts
) %>%
  mutate(
    n_dogs_covered = map2_int(X, cutpct, count_covered_dogs)
  ) %>%
  left_join(n_total_by_cutpct, by = "cutpct") %>%
  mutate(
    frac_dogs_covered = n_dogs_covered / n_total_dogs
  )

# ---- Plot and save ----
p <- ggplot(coverage_curve, aes(x = X, y = frac_dogs_covered, group = factor(cutpct)))
p <- p + geom_line(aes(color = factor(cutpct)), linewidth = 0.5)
p <- p + scale_x_continuous("Number of breeds (top X by total contribution)", breaks = c(0:5) * 25)
p <- p + scale_y_continuous(labels = scales::percent, name = "% dogs with all breed ancestry modelled")
p <- p + scale_color_manual(name   = "Breed\nancestry\nincluded:",
                            values = c("0.05" = "#0072B2", "0.02" = "#D55E00"),
                            labels = c("0.05" = "≥5%", "0.02" = "≥2%"))
p <- p + theme_cowplot(8) + theme(panel.grid.major = element_line(color = "grey80", linewidth = 0.2),
                                  legend.position = c(0.98, 0.02),
                                  legend.text = element_text(size = 5.5),
                                  legend.title = element_text(size = 5.5, face = "bold"),
                                  legend.key.size = unit(0.2, "cm"),
                                  legend.justification.inside = c(1, 0),
                                  legend.box.just = "right",
                                  legend.background = element_rect(color = "grey20", fill = "white", linewidth = 0.25),
                                  legend.margin = margin(2, 2, 2, 2),
                                  axis.text = element_text(margin = margin(t = 5, b = 5)),
                                  axis.title = element_text(face = "bold")
)
p_cov <- p
grid <- plot_grid(p_cov, ncol = 1)
ggsave(plot = grid, filename = outpdf, width = fig_w, height = fig_h, device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot = grid, filename = outpng, width = fig_w, height = fig_h, dpi = 300, bg = "white")
save_sci_svg(grid, outpdf, width = fig_w, height = fig_h)

# ---- Breeds needed for each share of dogs ----
# Smallest X reaching each target (NA if not reached)
needed_for_targets <- crossing(
  cutpct = sort(unique(coverage_curve$cutpct)),
  target = targets
) %>%
  group_by(cutpct, target) %>%
  group_modify(~ {
    df <- coverage_curve %>% filter(cutpct == .y$cutpct[1])

    out <- df %>%
      filter(frac_dogs_covered >= .y$target[1]) %>%
      slice_min(X, with_ties = FALSE)

    if (nrow(out) == 0) {
      tibble(
        X_needed = NA_integer_,
        frac_dogs_covered = max(df$frac_dogs_covered, na.rm = TRUE)
      )
    } else {
      tibble(
        X_needed = out$X,
        frac_dogs_covered = out$frac_dogs_covered
      )
    }
  }) %>%
  ungroup()
stat_note(paste("fig. S13: breeds needed (top X by total ancestry contribution) for a share of dogs to have all",
                "their breed ancestry at or above the cutoff represented (dogs: sequenced, with a breed >= cutoff)"),
          needed_for_targets %>% arrange(cutpct, target) %>%
            transmute(ancestry_cutoff = cutpct, target = paste0(target * 100, "%"), breeds_needed = X_needed,
                      share_reached = round(frac_dogs_covered, 3)) %>% as.data.frame())

# ---- Single-breed dogs in breeds with published reference intervals ----
# Single-breed sequenced dogs per breed (recorded breed, data S14, standardized as in
# dog_ancestry())
sb_dogs <- convert_yesno_to_logical(raw_S14_SEQ_DOGS) %>%
  transmute(dog_id = as.character(dog_id), single = single_breed %in% TRUE, breed = standardized_breed) %>%
  distinct(dog_id, .keep_all = TRUE) %>% filter(single, !is.na(breed)) %>%
  standardize_breed_names(breed)
sb_counts <- sb_dogs %>% count(breed, name = "n_dogs") %>% arrange(desc(n_dogs), breed) %>%
  mutate(X = row_number(), frac_dogs_covered = cumsum(n_dogs) / sum(n_dogs))
n_all_seq <- n_distinct(raw_S14_SEQ_DOGS$dog_id)
stat_message(sprintf(paste("Supplementary methods: all sequenced dogs, mixed-breed dogs included: %d;",
                           "single-breed dogs with a recorded breed are %.1f%% of them"),
                     n_all_seq, 100 * nrow(sb_dogs) / n_all_seq))
stat_message(sprintf("Single-breed sequenced dogs with a recorded breed: %d dogs in %d breeds (largest: %s, %d dogs)",
                     nrow(sb_dogs), nrow(sb_counts), sb_counts$breed[1], sb_counts$n_dogs[1]))

# Breeds given breed-specific reference intervals: tentative intervals for 13 breeds from Lawrence
# et al. 2013 and Chang et al. 2016, and intervals for greyhounds from Zaldivar-Lopez et al. 2011.
# ri_study_breeds (Settings) gives, for each Dog Aging Project breed that stands for one of these
# breeds, the breed name used in those studies. The first two studies are from the UK, where
# "cocker spaniel" is the English cocker spaniel; both cocker spaniel names carry it, so the totals
# are, if anything, generous. The Staffordshire bull terrier is not among the breeds here: the
# American pit bull terrier stands in for it.
stopifnot("ri_study_breeds must name every study breed with breed-specific reference intervals" =
            n_distinct(ri_study_breeds$study_breed) == n_ri_expected)
n_ri_breeds <- n_distinct(ri_study_breeds$study_breed)
ri_breeds <- ri_study_breeds %>% select(breed) %>%
  standardize_breed_names(breed) %>% distinct(breed)
ri_tab <- ri_breeds %>%
  left_join(sb_counts %>% select(breed, rank_among_single_breed_dogs = X, n_dogs), by = "breed") %>%
  mutate(n_dogs = replace_na(n_dogs, 0L)) %>% arrange(desc(n_dogs))
stat_note(sprintf(paste("Single-breed sequenced dogs in the %d breeds with breed-specific reference",
                        "intervals (Lawrence et al. 2013; Chang et al. 2016; Zaldivar-Lopez et al. 2011); American pit bull terrier stands in",
                        "for Staffordshire bull terrier, and cocker spaniel is counted as both the cocker spaniel",
                        "and the English cocker spaniel (%d names). n_dogs 0 = no single-breed dogs under that name"),
                  n_ri_breeds, nrow(ri_breeds)),
          as.data.frame(ri_tab))
stat_message(sprintf(paste("Supplementary methods: breeds with published breed-specific reference intervals (%d breeds): %d single-breed",
                           "sequenced dogs, %.1f%% of single-breed dogs and %.1f%% of all sequenced dogs,",
                           "mixed-breed dogs included"),
                     n_ri_breeds, sum(ri_tab$n_dogs), 100 * sum(ri_tab$n_dogs) / nrow(sb_dogs),
                     100 * sum(ri_tab$n_dogs) / n_all_seq))

# ---- Coverage by the breeds of the breed trait score model ----
# Share of dogs whose every breed contributing >= model_cutpct of ancestry is among the modeled
# breeds. Denominator: sequenced dogs with at least one breed at or above model_cutpct, all of
# them and those with blood traits. Modeled breeds: all breeds in the model table, and, as a
# stricter set, those modeled for every trait.
s8_breeds <- raw_S8_LMER %>% standardize_breed_names(breed) %>% distinct(phenotype, breed)
model_sets <- list(
  `in any trait`   = unique(s8_breeds$breed),
  `in every trait` = s8_breeds %>% count(breed) %>% filter(n == n_distinct(s8_breeds$phenotype)) %>% pull(breed))
anc_std <- anc_all %>% mutate(dog_id = as.character(dog_id)) %>% standardize_breed_names(breed)
blood_ids <- convert_yesno_to_logical(raw_S14_SEQ_DOGS) %>%
  filter(complete_blood_counts %in% TRUE | serum_chemistry_panel %in% TRUE | plasma_metabolites %in% TRUE) %>%
  pull(dog_id) %>% as.character()
cover_model <- function(breeds, ids = NULL, cutpct = model_cutpct) {
  a <- anc_std %>% filter(pct >= cutpct)
  if (!is.null(ids)) a <- a %>% filter(dog_id %in% ids)
  a %>% group_by(dog_id) %>% summarise(all_in = all(breed %in% breeds), .groups = "drop") %>%
    summarise(dogs = n(), covered = sum(all_in), frac = mean(all_in))
}
model_cov <- imap_dfr(model_sets, function(br, nm) bind_rows(
  cover_model(br) %>% mutate(dogs_set = "sequenced dogs with a breed >= cutoff"),
  cover_model(br, blood_ids) %>% mutate(dogs_set = "dogs with blood traits and a breed >= cutoff")) %>%
  mutate(model_breeds = nm, n_model_breeds = length(br), .before = 1))
stat_note(sprintf(paste("Coverage by the breeds in the Breed Trait Score model (%s): of the dogs with a breed",
                        "contributing >= %g%% of ancestry, those whose every such breed is modeled"),
                  model_table, 100 * model_cutpct),
          model_cov %>% mutate(frac = round(frac, 3)) %>% as.data.frame())

# Model breeds compared with the most common breeds: the breeds needed for model_target of dogs
# at the model_cutpct cutoff
n_top <- needed_for_targets %>%
  filter(dplyr::near(cutpct, model_cutpct), dplyr::near(target, model_target)) %>%
  pull(X_needed)
if (length(n_top) != 1 || is.na(n_top))
  stop(sprintf("%g%% of dogs is not reached at the %g%% cutoff: cannot compare with the model breeds",
               100 * model_target, 100 * model_cutpct))
n_both <- length(intersect(model_sets$`in any trait`,
                           standardize_breed_names(breed_totals %>% slice_head(n = n_top), breed)$breed))
stat_message(sprintf(paste("Model breeds vs the %d most common breeds by total ancestry",
                           "(the breeds needed for %g%% of dogs at the %g%% cutoff): %d in both"),
                     n_top, 100 * model_target, 100 * model_cutpct, n_both))

stats_end()
