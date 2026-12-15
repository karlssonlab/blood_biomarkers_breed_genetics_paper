# plot_fig_4_panel_GWAS.R
# Fig. 4 panels A-C: cystathionine GWAS signal at RSPO2 and FGF5 and its colocalization with
# Darwin's Ark fur GWAS. Sourced by plot_fig_4_FUR.R; can also be run on its own.
#
# Produces: Fig. 4, panels A-C (ggplot objects p_region_RSPO2, p_region_FGF5, p_coloc; no figure files)
#             A-B  regional association plots for cystathionine (z.df1 of the colocalization results, from
#                  Cystathionine_N-936.loco.mlma), points coloured by LD (r2) with the lead SNP at
#                  each locus (column LD_r2_lead; PLINK 1.9 --r2 --ld-snp in the 936 dogs of the
#                  cystathionine GWAS; leads chr13:8865645:G:A and chr32:35496522:G:A). Black box:
#                  top colocalized SNP. Grey vertical line: published causal variant (RSPO2 3' UTR
#                  insertion, Cadieu et al. 2009, lifted to canFam4; FGF5 p.Cys95Phe, Housley &
#                  Venta 2006).
#             C    SNP-by-SNP -log10 P, cystathionine vs Darwin's Ark fur length and fur texture
#                  (loci x traits), coloured by each SNP's posterior probability of being the shared
#                  causal variant (SNP.PP.H4) in bins of 0.2; region-level PP.H4 in each facet.
# Reads:    ../figure_input_data/DAP_supp_data.rds (raw_COLOC_RESULTS, from coloc_results.tsv: one row per SNP and
#           comparison, coloc.abf() $results columns z.df1, z.df2, lABF.df1, lABF.df2, SNP.PP.H4,
#           and LD_r2_lead)
#           Gene positions (canFam4 RefSeq annotation) and the published causal variants are
#           Settings constants (genes, causal), with genome build and sources.
# Writes:   ../figures_stats/plot_fig_4_panel_GWAS.stats.txt (region-level posteriors)
# Run after: nothing.

suppressPackageStartupMessages({library(tidyverse); library(cowplot)})
source("util.cleaning.R")
stats_begin("plot_fig_4_panel_GWAS")

# ---- Settings ----
gw_line <- -log10(5e-8)   # genome-wide significance
p1 <- 1e-5; p2 <- 1e-5; p12 <- 1e-6   # priors for the region-level posteriors (coloc.abf() arguments p1, p2, p12; not its defaults)
fgf5_causal_snp <- "chr32:35494497:C:A"   # FGF5 p.Cys95Phe (causal table below), drawn as a diamond in A-C

# Genome positions below are on the dog genome canFam4 (UU_Cfam_GSD_1.0, GCF_011100685.1), the
# build of the GWAS.
# Plot windows and y-axis breaks (Mb)
windows <- tribble(
  ~locus,  ~chr, ~start_mb, ~end_mb, ~y_breaks,
  "RSPO2", 13,   8.5,       9.2,     list(c(0, 4, 8, 12)),
  "FGF5",  32,   35.4,      35.8,    list(c(0, 4, 8))
)

# Named genes overlapping each window: NCBI RefSeq gene annotation of canFam4 (file
# UU_Cfam_GSD_1.0_ROSY.refSeq.ensformat.genes.validchr.bed, the annotation used for the GWAS;
# unnamed LOC genes omitted). Genes extending past a window are clipped to it.
genes <- tribble(
  ~locus,  ~gene,     ~start_bp,  ~end_bp,
  "RSPO2", "ANGPT1",  8284693,    8525154,
  "RSPO2", "RSPO2",   8823007,    8971462,
  "RSPO2", "EIF3E",   9056969,    9110052,
  "FGF5",  "CFAP299", 34852498,   35433884,
  "FGF5",  "FGF5",    35474934,   35494799,
  "FGF5",  "PRDM8",   35552458,   35572911,
  "FGF5",  "ANTXR2",  35701504,   35861446
) %>%
  mutate(start_mb = start_bp / 1e6, end_mb = end_bp / 1e6)

# Published causal variants, drawn as grey vertical lines in A-B:
#   RSPO2 3' UTR insertion (furnishings): Cadieu et al. 2009, Science 326:150; position lifted
#     to canFam4 from that paper's assembly
#   FGF5 c.284G>T, p.Cys95Phe (long fur): Housley & Venta 2006, Anim Genet 37:309; the GWAS SNP
#     chr32:35494497:C:A (minus-strand gene)
causal <- tribble(
  ~locus,  ~variant,                 ~pos,
  "RSPO2", "RSPO2 3' UTR insertion", 8823200,
  "FGF5",  "FGF5 p.Cys95Phe",        35494497
)

# ---- Load data ----
if (!exists("raw_COLOC_RESULTS")) {
  dat <- readRDS(supp_data_rds)
  list2env(dat["raw_COLOC_RESULTS"], .GlobalEnv)
  rm(dat)
}

# two-sided -log10 P from z, computed on the log scale to avoid underflow for large z
neglog10p <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)

# ---- Panels A-B: regional association plots ----
# Cystathionine association per SNP (df1 is the same in every comparison at a locus, so one row
# per SNP is kept), with LD to the lead SNP
cyst_region <- raw_COLOC_RESULTS %>%
  distinct(snp, .keep_all = TRUE) %>%
  transmute(
    snp,
    chr   = as.integer(str_remove(str_split_i(snp, ":", 1), "chr")),
    pos   = as.integer(str_split_i(snp, ":", 2)),
    locus = if_else(chr == 13, "RSPO2", "FGF5"),
    logp  = neglog10p(z.df1),
    r2    = as.numeric(LD_r2_lead)   # LD with the lead SNP (column LD_r2_lead of coloc_results.tsv)
  )

message("SNPs without LD (plotted at r2 = 0): ", sum(is.na(cyst_region$r2)))

# Top colocalized SNP at each locus (highest SNP.PP.H4 for cystathionine vs fur length)
top_coloc <- raw_COLOC_RESULTS %>%
  filter(str_starts(coloc_test, "fur_length")) %>%
  mutate(locus = if_else(str_detect(snp, "^chr13:"), "RSPO2", "FGF5")) %>%
  group_by(locus) %>%
  slice_max(SNP.PP.H4, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(locus, snp)
cyst_region <- cyst_region %>% mutate(r2 = replace_na(r2, 0))   # SNPs without LD drawn in the lowest LD bin

# LD bins and colors: light grey (low r2) to red (r2 near 1); grey base, so A-B do not echo
# the breed blue of panel E
ld_breaks <- c(0, 0.2, 0.4, 0.6, 0.8, 1)
ld_labels <- c("0.2", "0.4", "0.6", "0.8", "1.0")   # upper bound of each bin
ld_colors <- c("0.2" = "#A0A0A0", "0.4" = "#AE8783", "0.6" = "#BD6D66", "0.8" = "#CB5448", "1.0" = "#D93A2B")
gene_col  <- "black"

cyst_region <- cyst_region %>%
  mutate(ld_bin = cut(r2, breaks = ld_breaks, labels = ld_labels, include.lowest = TRUE))

theme_region <- function() {
  theme_cowplot(7) + theme_axis_text() +
    theme(
      # Same style as the other main figures: 7 pt axis titles, 6 pt axis text
      axis.title       = element_text(size = 7),
      axis.text        = element_text(size = 6),
      axis.ticks       = element_line(linewidth = 0.25),
      axis.line        = element_blank(),   # both axis lines drawn by hand (below)
      axis.ticks.length = unit(0.08, "cm"),
      legend.position  = c(1, 1),   # legend inset, top right
      legend.justification = c("right", "top"),
      # Legend: bold title, grey outline and 50% white fill (it sits over points)
      legend.title     = element_text(size = min_txt_pt, face = "bold", margin = margin(b = 1)),
      legend.text      = element_text(size = min_txt_pt, vjust = 0.5),
      legend.key.size  = unit(0.15, "cm"),
      legend.key.spacing.x = unit(0.05, "cm"),
      legend.key.spacing.y = unit(0.05, "cm"),
      legend.margin    = margin(2, 2, 2, 2),
      legend.spacing   = unit(0.05, "cm"),
      legend.background     = element_rect(fill = NA, color = NA),
      legend.box.background = element_rect(fill = scales::alpha("white", 0.5), color = "grey40", linewidth = 0.25),
      plot.margin      = margin(5, 5, 5, 5)
    )
}

# Regional plot for one locus
plot_region <- function(in_locus, show_legend = FALSE) {
  w  <- windows %>% filter(locus == in_locus)
  pd <- cyst_region %>%
    filter(locus == in_locus, pos / 1e6 >= w$start_mb, pos / 1e6 <= w$end_mb) %>%
    arrange(r2)   # high-LD SNPs drawn on top
  g  <- genes %>% filter(locus == in_locus) %>%
    mutate(start_mb = pmax(start_mb, w$start_mb), end_mb = pmin(end_mb, w$end_mb))   # clip to window
  cv <- causal %>% filter(locus == in_locus)

  y_breaks <- unlist(w$y_breaks)   # list column in the windows table
  ymax     <- max(max(y_breaks), max(pd$logp) + 0.3)
  gene_y   <- -0.07 * ymax                       # gene bars just below 0
  label_y  <- -0.14 * ymax                       # gene names below the bars
  axis_y   <- -0.19 * ymax                       # x axis line below the gene track

  p <- ggplot(pd, aes(x = pos / 1e6, y = logp)) +
    # causal variant: grey line from 0 to the top (not through the gene track)
    annotate("segment", x = cv$pos / 1e6, xend = cv$pos / 1e6, y = 0, yend = ymax,
             color = "grey75", linewidth = 0.6) +
    geom_hline(yintercept = gw_line, color = "grey40", linetype = 2, linewidth = 0.3) +
    geom_point(data = pd %>% filter(snp != fgf5_causal_snp), aes(color = ld_bin), size = 1.4, alpha = 0.85, shape = 16, show.legend = TRUE) +
    # FGF5 causal variant as a filled diamond (separate layer, not in the legend)
    geom_point(data = pd %>% filter(snp == fgf5_causal_snp), aes(color = ld_bin), size = 1.8, alpha = 0.85,
               shape = 18, show.legend = FALSE) +
    # black box around the top colocalized SNP
    geom_point(data = pd %>% filter(snp %in% top_coloc$snp), shape = 0, size = 2.6,
               stroke = 0.4, color = "black") +
    # gene track
    geom_segment(data = g, aes(x = start_mb, xend = end_mb, y = gene_y, yend = gene_y),
                 inherit.aes = FALSE, linewidth = 2.2, color = gene_col) +
    geom_text(data = g, aes(x = (start_mb + end_mb) / 2, y = label_y, label = gene),
              inherit.aes = FALSE, size = txt_mm, fontface = "bold.italic", color = gene_col) +
    # axis lines: y axis from 0 to the top only; x axis below the gene track
    annotate("segment", x = -Inf, xend = -Inf, y = 0, yend = ymax, linewidth = 0.25) +
    annotate("segment", x = w$start_mb, xend = w$end_mb, y = axis_y, yend = axis_y, linewidth = 0.25) +
    scale_color_manual(expression("LD ("*r^2*")"), values = ld_colors, drop = FALSE, breaks = rev(ld_labels),
                       guide = guide_legend(title.position = "top",
                                            override.aes = list(shape = 15, size = 2, alpha = 1))) +
    scale_x_continuous(paste0("chromosome ", w$chr, " position (Mb)"),
                       limits = c(w$start_mb, w$end_mb), expand = expansion(mult = 0.01)) +
    scale_y_continuous(expression("Cystathionine GWAS" ~ -log[10](p)),   # plain, as all axis titles
                       limits = c(axis_y, ymax), breaks = y_breaks,
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(clip = "off") +
    theme_region()

  if (!show_legend) p <- p + theme(legend.position = "none")
  p
}

p_region_RSPO2 <- plot_region("RSPO2", show_legend = TRUE)
p_region_FGF5  <- plot_region("FGF5",  show_legend = FALSE) + theme(axis.title.y = element_blank())

# ---- Panel C: colocalization ----
# Fur length and fur texture comparisons at both loci
pp_breaks <- c(0, 0.2, 0.4, 0.6, 0.8, 1)
pp_labels <- c("0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1")

coloc <- raw_COLOC_RESULTS %>%
  filter(str_detect(coloc_test, "^fur_(length|texture)")) %>%
  mutate(
    chr     = as.integer(str_remove(str_split_i(snp, ":", 1), "chr")),
    pos     = as.integer(str_split_i(snp, ":", 2)),
    locus   = factor(if_else(chr == 13, "RSPO2", "FGF5"), levels = c("RSPO2", "FGF5")),
    trait   = factor(str_replace(str_extract(coloc_test, "^fur_(length|texture)"), "_", " "),
                     levels = c("fur length", "fur texture")),
    p_cyst  = neglog10p(z.df1),
    p_trait = neglog10p(z.df2),
    pp_bin  = cut(SNP.PP.H4, breaks = pp_breaks, labels = pp_labels, include.lowest = TRUE)
  ) %>%
  arrange(SNP.PP.H4)   # highest posteriors drawn last

# Lowest bin (most SNPs): small, grey, semi-transparent; other bins larger, opaque, orange to dark red
pp_colors <- c("0-0.2"   = "grey50",
               "0.2-0.4" = "#E08A1E",   # orange
               "0.4-0.6" = "#D9531E",   # red-orange
               "0.6-0.8" = "#B2182B",   # red
               "0.8-1"   = "#67001F")   # dark red
# Bins above 0.2: same point size as panels A-B
pp_sizes  <- c("0-0.2" = 0.45, "0.2-0.4" = 1.4, "0.4-0.6" = 1.4, "0.6-0.8" = 1.4, "0.8-1" = 1.4)
pp_alphas <- c("0-0.2" = 0.5, "0.2-0.4" = 0.75, "0.4-0.6" = 0.75, "0.6-0.8" = 0.75, "0.8-1" = 0.75)
pp_title  <- "prob."   # legend title (posterior probability of the shared causal variant)

# Top colocalized SNP at each locus (highest SNP.PP.H4 for fur length), boxed in every
# facet for that locus, as in panels A-B
top_coloc_snp <- coloc %>%
  filter(trait == "fur length") %>%
  group_by(locus) %>%
  slice_max(SNP.PP.H4, n = 1, with_ties = FALSE) %>%
  pull(snp)
boxed <- coloc %>% filter(snp %in% top_coloc_snp)

# Region-level posterior probabilities (PP.H0-PP.H4) for every comparison, computed from
# the per-SNP log Bayes factors (lABF.df1: cystathionine; lABF.df2: other trait) as in
# coloc.abf(), with the priors p1, p2, p12 set under Settings.
# H4: the two traits share one causal variant in the window.
logsum <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }

region_all <- raw_COLOC_RESULTS %>%
  group_by(coloc_test) %>%
  summarize(n_snps = n(),
            l1  = logsum(lABF.df1),
            l2  = logsum(lABF.df2),
            l12 = logsum(lABF.df1 + lABF.df2),
            top_snp = snp[which.max(SNP.PP.H4)],
            top_SNP.PP.H4 = max(SNP.PP.H4),
            .groups = "drop") %>%
  mutate(lH0 = 0,
         lH1 = log(p1) + l1,
         lH2 = log(p2) + l2,
         lH3 = log(p1) + log(p2) + l1 + l2 + log1p(-exp(l12 - l1 - l2)),
         lH4 = log(p12) + l12,
         lmax = pmax(lH0, lH1, lH2, lH3, lH4),
         ltot = lmax + log(exp(lH0 - lmax) + exp(lH1 - lmax) + exp(lH2 - lmax) + exp(lH3 - lmax) + exp(lH4 - lmax)),
         across(lH0:lH4, ~ exp(.x - ltot), .names = "PP.{str_remove(.col, '^l')}")) %>%
  select(coloc_test, n_snps, PP.H0:PP.H4, top_snp, top_SNP.PP.H4)
# Logged for all comparisons in coloc_results.tsv, including height
stat_message("Fig. 4C and main text: region-level posterior probabilities (PP.H4: shared causal variant) and the top SNP (SNP.PP.H4) per comparison; n_snps, SNPs per region (supplementary methods) (table below)")
print(region_all %>% mutate(across(starts_with("PP."), ~ signif(.x, 3))), width = Inf)

region_pp <- region_all %>%
  filter(str_detect(coloc_test, "^fur_(length|texture)")) %>%
  transmute(locus = factor(str_extract(coloc_test, "RSPO2|FGF5"), levels = levels(coloc$locus)),
            trait = factor(str_replace(str_extract(coloc_test, "^fur_(length|texture)"), "_", " "),
                           levels = levels(coloc$trait)),
            PP.H4) %>%
  mutate(pp_label = if_else(PP.H4 >= 0.995, "prob. (region) > 0.99", sprintf("prob. (region) = %.2f", PP.H4)))

p_coloc <- ggplot(coloc, aes(x = p_trait, y = p_cyst, color = pp_bin, size = pp_bin, alpha = pp_bin)) +
  # region-level PP.H4, top right of each facet, in the space added by the y expansion below
  geom_text(data = region_pp, aes(x = Inf, y = Inf, label = pp_label), inherit.aes = FALSE,
            hjust = 1.08, vjust = 1.5, size = txt_mm, color = "black") +
  # genome-wide significance for both GWAS
  geom_hline(yintercept = gw_line, color = "grey50", linetype = 2, linewidth = 0.25) +
  geom_vline(xintercept = gw_line, color = "grey50", linetype = 2, linewidth = 0.25) +
  geom_point(data = coloc %>% filter(snp != fgf5_causal_snp), shape = 16, show.legend = TRUE) +   # keep legend keys for bins with no circles (0.8-1 has only the diamond)
  # FGF5 causal variant as a filled diamond (separate layer, not in the legend)
  geom_point(data = coloc %>% filter(snp == fgf5_causal_snp), shape = 18, show.legend = FALSE) +
  geom_point(data = boxed, aes(x = p_trait, y = p_cyst), inherit.aes = FALSE,
             shape = 0, size = 2.6, stroke = 0.4, color = "black", show.legend = FALSE) +
  facet_grid(locus ~ trait, scales = "free", labeller = labeller(trait = sentence_case)) +   # rows: genes; columns: fur traits
  # extend the fur texture x axis to 20 (invisible point)
  geom_blank(data = tibble(trait = factor("fur texture", levels = levels(coloc$trait)), p_trait = 20, p_cyst = 0),
             aes(x = p_trait, y = p_cyst), inherit.aes = FALSE) +
  # One legend: same title and breaks for color, size and alpha
  scale_color_manual(pp_title, values = pp_colors, drop = FALSE) +
  scale_size_manual(pp_title,  values = pp_sizes,  drop = FALSE) +
  scale_alpha_manual(pp_title, values = pp_alphas, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.10))) +   # left: room for points at 0; right: room for the boxed SNP
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +   # top: room for the PP.H4 label
  labs(x = expression("Darwin's Ark fur GWAS" ~ -log[10](p)),
       y = expression("Cystathionine GWAS" ~ -log[10](p))) +   # y title as in panel A
  guides(color = guide_legend(ncol = 1), size = guide_legend(ncol = 1), alpha = guide_legend(ncol = 1)) +
  theme_cowplot(7) + theme_axis_text() +
  theme(
    # Same style as the other Fig. 4 panels: 7 pt axis titles, 6 pt axis text
    axis.title       = element_text(size = 7),
    axis.text        = element_text(size = 6),
    panel.grid       = element_blank(),   # no grid lines
    axis.line        = element_line(linewidth = 0.25),
    axis.ticks       = element_line(linewidth = 0.25),
    panel.border     = element_rect(color = "grey60", fill = NA, linewidth = 0.25),   # box around each facet
    strip.background = element_rect(fill = "white", color = NA),
    strip.text.x     = element_text(size = 6, face = "bold", margin = margin(b = 3)),                   # traits
    strip.text.y     = element_text(size = 6, face = "bold.italic", angle = -90, margin = margin(l = 3)),   # genes
    # Legend inside the lower right of the bottom-right facet
    legend.position      = c(0.98, 0.02),
    legend.justification = c("right", "bottom"),
    legend.direction     = "vertical",
    legend.box.just      = "right",
    legend.key.spacing.x = unit(0.02, "cm"),
    legend.key.spacing.y = unit(0, "cm"),
    legend.margin        = margin(1, 2, 1, 2),
    legend.spacing       = unit(0, "cm"),
    # Legend box: bold title, grey outline, 50% white fill
    legend.title         = element_text(size = min_txt_pt, face = "bold", margin = margin(b = 1)),
    legend.text          = element_text(size = min_txt_pt, vjust = 0.5, margin = margin(l = 1)),
    legend.key.size      = unit(0.12, "cm"),
    legend.background    = element_rect(fill = NA, color = NA),
    legend.box.background = element_rect(fill = scales::alpha("white", 0.5), color = "grey40", linewidth = 0.25),
    legend.key           = element_rect(fill = NA, color = NA),
    plot.margin          = margin(5, 5, 5, 5)
  )

stats_end()
