# plot_fig_2_panel_MANHATTAN.R
# Manhattan plot panel for one trait, as a ggplot: alternating dark / light chromosomes (1-38),
# dashed line at p = 5e-8, dotted line at p = 1e-6, trait name top left, gene names above their peaks.
#
# Produces: manhattan_panel(), used for Fig. 2, panels D and E
# Reads:    a GCTA .mlma(.gz) file (columns Chr, SNP, bp, ..., p), or the
#           <mlma>.manhattan_points.rds made from it; the released inputs are the two
#           ../figure_input_data/gwas_results/*_N-936.manhattan_points.rds files
# Writes:   <mlma>.manhattan_points.rds next to the mlma, only when it reads an mlma file
#           (not when given the .rds files above)
# Run after: nothing; sourced by plot_fig_2_HER_GWAS.R
#
# Usage:
#   source("plot_fig_2_panel_MANHATTAN.R")
#   p <- manhattan_panel("../figure_input_data/gwas_results/Threonine_N-936.manhattan_points.rds",
#                        title = "Threonine\nlevels", genes = tibble(gene = "TDH", chr = 25, bp = 26.7e6))

suppressPackageStartupMessages({
  library(tidyverse)
})
if (!exists("sci_w2")) source("util.cleaning.R")   # Science sizes: min_txt_pt, sci_title_pt, txt_mm

# ---- Settings ----
# Thresholds, point sizes and raster resolution are arguments of manhattan_panel() (defaults below).
manhattan_cols <- c(dark = "#010042", light = "#7978BA")   # odd / even chromosomes
manhattan_grey <- "#666666"                                # trait and gene labels

# ---- Points to plot ----
#' Read the points to plot from an mlma file (cached)
#'
#' Reading a full mlma is slow, so the points kept for plotting are saved next to the input
#' (<mlma>.manhattan_points.rds) and reused while the input is unchanged. SNPs with
#' p > thin_above_p are thinned (every thin_every-th row kept): they form the dense band at the
#' bottom of the plot, which looks the same thinned; all others are kept.
#' @param mlma Path to .mlma or .mlma.gz, or to a .manhattan_points.rds made from one (returned as is).
#' @param chroms Autosomes kept (dog: 1-38).
#' @param thin_above_p,thin_every Thinning of SNPs with p > thin_above_p.
#' @return Tibble with chr, bp, p, logp.
manhattan_points <- function(mlma, chroms = 1:38, thin_above_p = 0.01, thin_every = 10) {
  if (grepl("\\.rds$", mlma)) return(readRDS(mlma))   # points already extracted
  cache <- paste0(mlma, ".manhattan_points.rds")
  # the cache alone is enough when the mlma is not kept
  if (file.exists(cache) && (!file.exists(mlma) || file.mtime(cache) > file.mtime(mlma))) {
    return(readRDS(cache))
  }
  message("Reading ", mlma, " (slow for a full GWAS; cached afterwards)")
  d <- read_tsv(mlma, col_types = cols_only(Chr = col_character(), bp = col_double(), p = col_double()),
                progress = FALSE) %>%
    mutate(chr = suppressWarnings(as.integer(Chr))) %>%
    filter(chr %in% chroms, !is.na(p), p > 0) %>%
    select(chr, bp, p)
  keep <- d$p <= thin_above_p | (seq_len(nrow(d)) %% thin_every == 0)
  d <- d[keep, ] %>% mutate(logp = -log10(p))
  saveRDS(d, cache)
  d
}

# ---- Manhattan panel ----
#' Manhattan panel as a ggplot
#'
#' The SNP points are embedded as a high-resolution bitmap (ggrastr) inside the vector
#' PDF/SVG: hundreds of thousands of vector points make files that are slow to open and
#' edit. Axes, lines and text stay vector. Science asks for embedded images of at least
#' 300 ppi; raster_dpi defaults to 600.
#' @param mlma Path to .mlma or .mlma.gz, or to a .manhattan_points.rds made from one.
#' @param title Trait name, top left ("\n" for a line break).
#' @param genes Optional tibble(gene, chr, bp): labelled above the highest point within
#'   label_window bp of bp.
#' @param ymax Optional upper limit of the y axis (-log10 p); default 1.12 x the top point.
#' @param chroms Chromosomes plotted.
#' @param label_window Distance (bp) from a gene's position searched for its peak.
#' @param x_labels Chromosomes labelled on the x axis.
#' @param point_size,sig_point_size Point sizes (mm) below and above genome-wide significance.
#' @param sig_p Genome-wide significance (dashed line; SNPs with p below it drawn larger).
#' @param sug_logp Suggestive threshold as -log10 p (dotted line).
#' @param rasterize_points,raster_dpi Draw the SNP points as a bitmap of this resolution.
#' @param bottom_margin_pt Bottom plot margin (pt).
#' @return A ggplot.
manhattan_panel <- function(mlma, title, genes = NULL, ymax = NULL,
                            chroms = 1:38, label_window = 1e6,
                            x_labels = c(1, seq(5, 35, 5)),
                            point_size = 0.3, sig_point_size = 0.8, sig_p = 5e-8, sug_logp = 6,
                            rasterize_points = TRUE, raster_dpi = 600,
                            bottom_margin_pt = 2) {
  d <- manhattan_points(mlma, chroms = chroms)
  # cumulative genome position
  chr_len <- d %>% group_by(chr) %>% summarize(len = max(bp), .groups = "drop") %>% arrange(chr) %>%
    mutate(offset = lag(cumsum(len), default = 0), mid = offset + len / 2)
  d <- d %>% left_join(chr_len %>% select(chr, offset), by = "chr") %>%
    mutate(pos = bp + offset, col = if_else(chr %% 2 == 1, "dark", "light")) %>%
    arrange(logp)   # strongest points drawn last
  if (is.null(ymax)) ymax <- max(d$logp) * 1.12   # room above the top peak for its gene name
  # genome-wide significant SNPs (p < sig_p) are drawn larger, on top
  pts     <- geom_point(data = function(x) filter(x, p >= sig_p), size = point_size, stroke = 0, shape = 16)
  pts_sig <- geom_point(data = function(x) filter(x, p < sig_p), size = sig_point_size, stroke = 0, shape = 16)
  if (rasterize_points) {
    if (requireNamespace("ggrastr", quietly = TRUE)) {
      pts     <- ggrastr::rasterise(pts, dpi = raster_dpi)
      pts_sig <- ggrastr::rasterise(pts_sig, dpi = raster_dpi)
    } else message("ggrastr not installed: SNP points left as vector (install.packages('ggrastr'))")
  }
  p <- ggplot(d, aes(pos, logp, color = col)) +
    pts + pts_sig +
    geom_hline(yintercept = -log10(sig_p), linetype = "dashed", linewidth = 0.25, color = "grey20") +
    geom_hline(yintercept = sug_logp, linetype = "dotted", linewidth = 0.25, color = "grey20") +
    scale_color_manual(values = manhattan_cols, guide = "none") +
    scale_x_continuous("Chromosome", breaks = chr_len$mid[chr_len$chr %in% x_labels],
                       labels = chr_len$chr[chr_len$chr %in% x_labels],
                       expand = expansion(mult = c(0.005, 0.005))) +
    scale_y_continuous(expression(-log[10](p)), limits = c(0, ymax), expand = expansion(mult = c(0, 0)),
                       breaks = function(l) { b <- pretty(l, 5); b[b == round(b)] }) +   # whole numbers only
    # trait name: every line left-aligned at the same x, just inside the y axis
    annotate("text", x = 0.01 * max(d$pos), y = Inf, label = title, hjust = 0, vjust = 1.15,
             size = sci_title_pt / ggplot2::.pt, fontface = "bold", color = manhattan_grey, lineheight = 0.9) +
    theme_classic(base_size = min_txt_pt) +
    theme(axis.title = element_text(size = sci_title_pt),
          axis.text = element_text(size = min_txt_pt, color = "black"),
          axis.text.x = element_text(size = min_txt_pt, color = "black"),
          axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
          axis.ticks.length.x = unit(1, "pt"),
          plot.margin = margin(t = 2, r = 2, b = bottom_margin_pt, l = 2))
  if (!is.null(genes) && nrow(genes) > 0) {
    lab <- genes %>% rowwise() %>%
      mutate(y = max(d$logp[d$chr == chr & abs(d$bp - bp) <= label_window], 0),
             x = bp + chr_len$offset[chr_len$chr == chr]) %>% ungroup()
    p <- p + annotate("text", x = lab$x, y = lab$y, label = lab$gene, vjust = -0.8,   # a little above the peak
                      size = txt_mm, fontface = "bold.italic", color = manhattan_grey)
  }
  p
}
