# plot_fig_4_panel_COAT_SHARE.R
# Fig. 4 panel E: blood traits for which coat type explains a significant part of the breed effect
# (breed F test and breed-level coat-type permutation test, both FDR < 0.05 across all blood traits).
# Bar = breed adjusted R2; light part = coat type (adjusted R2, capped at the breed value);
# % = coat-type share of the breed effect.
# Sourced by plot_fig_4_FUR.R (logs into its stats log); can also be run on its own (then nothing
# is logged).
#
# Produces: Fig. 4, panel E (ggplot object p_coat_bars and its height h_coat_bars in inches; no files);
#           cs (the coat-share table, used by plot_fig_4_FUR.R)
# Reads:    caches/BLOOD_COAT_SHARE/coat_share_results.tsv; data S2 trait labels (raw_S2_ALL_PHENOS),
#           if loaded
# Writes:   Fig. 4E, main-text and supplementary-methods entries in the open stats log
#           (plot_fig_4_FUR.stats.txt)
# Run after: run.BLOOD_COAT_SHARE.R (run here if its cache is missing or lacks the
#           breed-after-coat-type columns)

suppressPackageStartupMessages({library(tidyverse); library(cowplot)})
if (!exists("txt_mm")) source("util.cleaning.R")

# ---- Settings ----
coat_max_breed_fdr <- 0.05   # breed effect significant at this FDR (as in run.BLOOD_COAT_SHARE.R)
coat_max_coat_fdr  <- 0.05   # coat type significant at this FDR, breed-level permutation
breed_col <- "#3F3B82"   # breed colour of Fig. 3
coat_col  <- "#9C98D0"   # lighter shade for the coat-type part
# Traits drawn in the panel F pathway diagram (phenotype ids): bold axis labels. A deliberate
# choice that follows the diagram, not a data table.
in_pathway <- c("Methionine", "Cystathionine", "Cystine", "Cholesteryl-Sulfate")
h_coat_base    <- 0.45   # panel height (inches) without bars: axis, title and margins
h_coat_per_bar <- 0.10   # panel height (inches) added per bar

# ---- Coat-share results ----
# Rebuild the cache if it is missing or lacks the breed-after-coat-type test or the number of
# permutations
if (!file.exists(coat_share_tsv) ||
    !all(c("p_breed_after_coat", "n_perm") %in% names(read_tsv(coat_share_tsv, n_max = 0, show_col_types = FALSE)))) {
  # own environment, so its working objects do not overwrite this session's; like every script, it
  # still drops excluded dogs and non-breed ancestry from the raw_* tables in the global environment
  source("run.BLOOD_COAT_SHARE.R", local = new.env())
}
cs <- read_tsv(coat_share_tsv, show_col_types = FALSE)
if (exists("raw_S2_ALL_PHENOS"))   # use this session's trait labels (sentence case after sentence_case_raw_labels())
  cs <- cs %>% dplyr::select(-plot_label) %>%
    left_join(raw_S2_ALL_PHENOS %>% distinct(phenotype, .keep_all = TRUE) %>% dplyr::select(phenotype, plot_label),
              by = "phenotype")

# ---- Panel E ----
pd_coat <- cs %>% filter(q_breed < coat_max_breed_fdr, q_coat_perm < coat_max_coat_fdr) %>%
  mutate(coat = pmin(adjR2_coat, adjR2_breed), other = adjR2_breed - coat,
         label = fct_reorder(plot_label, adjR2_coat)) %>%
  pivot_longer(c(coat, other), names_to = "part", values_to = "r2") %>%
  mutate(part = factor(part, levels = c("other", "coat")))   # coat drawn from zero
labs_coat <- pd_coat %>% distinct(label, adjR2_breed, share)
stat_note("Fig. 4E: adjusted R2 for breed and coat type, coat-type share of the breed effect, and FDR, per trait shown",
          pd_coat %>% distinct(phenotype, plot_label, n_dogs, n_breeds, adjR2_breed, adjR2_coat, share,
                               q_breed, q_coat_perm) %>% arrange(desc(adjR2_coat)) %>% as.data.frame())
# Main text: blood traits that differ among breeds, and those for which coat type explains a significant share
stat_message(sprintf(paste("Main text (Fig. 4E): %d blood traits differ among breeds (FDR < %g) in single-breed dogs",
                           "with an assigned fur type; coat type significant (breed-level permutation, FDR < %g) for %d: %s"),
                     sum(cs$q_breed < coat_max_breed_fdr, na.rm = TRUE), coat_max_breed_fdr, coat_max_coat_fdr,
                     n_distinct(pd_coat$label), paste(sort(unique(as.character(pd_coat$plot_label))), collapse = ", ")))
# Supplementary methods: dogs and breeds per trait in this analysis, range across the traits of
# each blood-trait category
if ("paper_phenotype_category" %in% names(cs))
  stat_note("Supplementary methods (fur type share of the breed effect): dogs and breeds per trait, min and max across traits",
            cs %>% group_by(paper_phenotype_category) %>%
              summarise(n_traits = n(), min_dogs = min(n_dogs), max_dogs = max(n_dogs),
                        min_breeds = min(n_breeds), max_breeds = max(n_breeds), .groups = "drop") %>%
              as.data.frame())
n_bars <- n_distinct(pd_coat$label)
# Traits of the panel F pathway diagram get bold axis labels
bold_labs  <- unique(as.character(pd_coat$label[pd_coat$phenotype %in% in_pathway]))
coat_y_labels <- function(x) parse(text = ifelse(x %in% bold_labs, sprintf("bold('%s')", x), sprintf("'%s'", x)))
stat_message("Fig. 4E: ", n_bars, " traits shown (breed effect and coat type both significant)")

p_coat_bars <- ggplot(pd_coat, aes(x = r2, y = label, fill = part)) +
  geom_col(width = 0.7, color = "grey30", linewidth = 0.2,
           key_glyph = "point") +   # key is a fixed-size square that does not stretch to the two-line label
  geom_text(data = labs_coat, aes(x = adjR2_breed + 0.004, y = label, label = sprintf("%.0f%%", 100 * share)),
            inherit.aes = FALSE, hjust = 0, size = txt_mm, color = "grey20") +
  scale_fill_manual(values = c(coat = coat_col, other = breed_col),
                    breaks = c("coat", "other"), labels = c(coat = "Fur type", other = "Other breed\ndifferences"),
                    name = NULL) +
  # right end at 1.38 x the longest bar: empty space at the lower right for the inset key
  scale_x_continuous("Adjusted R² for breed", limits = c(0, 1.38 * max(labs_coat$adjR2_breed)),
                     breaks = seq(0, 0.5, 0.1), expand = c(0, 0)) +
  scale_y_discrete(labels = coat_y_labels) +
  guides(fill = guide_legend(override.aes = list(shape = 22, size = 2.2, stroke = 0.25, color = "grey30"))) +
  labs(y = NULL) +
  (theme_cowplot(7) + theme_axis_text()) +   # same text sizes as the other Fig. 4 panels
  theme(axis.text.y = element_text(size = 6, hjust = 1),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.x = element_line(linewidth = 0.25), axis.ticks.x = element_line(linewidth = 0.25),
        panel.grid.major.x = element_line(linewidth = 0.2, color = "grey80"),
        plot.margin = margin(t = 5, r = 3, b = 2, l = 3),
        # Inset key, lower right, same style as panel C
        legend.position      = c(0.98, 0.02),
        legend.justification = c("right", "bottom"),
        legend.direction     = "vertical",
        legend.key.spacing.y = unit(0.02, "cm"),
        legend.margin        = margin(1, 2, 1, 2),
        # text top-aligned and nudged down (t) to line up with the squares
        legend.text          = element_text(size = min_txt_pt, vjust = 1, lineheight = 0.85, margin = margin(t = 1, l = 2)),
        legend.key.justification = "top",   # square at the top of a two-line entry (ggplot2 >= 3.5)
        legend.key.height    = unit(0.15, "cm"),
        legend.key.width     = unit(0.2, "cm"),
        legend.background    = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = scales::alpha("white", 0.5), color = "grey40", linewidth = 0.25),
        legend.key           = element_rect(fill = NA, color = NA))

# Height for the figure layout (inches)
h_coat_bars <- h_coat_base + h_coat_per_bar * n_bars
