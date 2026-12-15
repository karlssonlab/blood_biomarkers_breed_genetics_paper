# plot_fig_S7_ALBUMIN.R
# fig. S7: Pearson correlations among the nine blood traits with a genome-wide significant
# association at the ALB locus (albumin, globulins, their ratio and six metabolites that bind
# albumin; table S7, from make.table_S7_ALB.R), and, for the main text, the shared chromosome 13
# locus (its span, genes and the range of p values).
#
# Produces: fig. S7 (single panel)
# Reads:    ../figure_input_data/DAP_supp_data.rds (table S7, data S2, S3)
# Writes:   ../figures_pdf|png|svg/fig_S7_ALBUMIN.*; ../figures_stats/plot_fig_S7_ALBUMIN.stats.txt
# Run after: make.table_S7_ALB.R (not shared; table S7 in DAP_supp_data.rds)

library(tidyverse)
library(cowplot)

source("util.cleaning.R")
stats_begin("plot_fig_S7_ALBUMIN")

# ---- Settings ----
gw_p       <- 5e-8              # genome-wide significance of a data S3 region
alb_chr    <- "13"              # chromosome of ALB
alb_window <- c(63.1e6, 63.3e6) # regions overlapping this span count as the ALB locus (ALB at about 63.2 Mb, canFam4)
fig_w_S7   <- 6                 # inches, narrower than sci_w_supp
h_S7       <- 3.85              # inches, as short as the circles allow

outpdf <- file.path(local_dir, "figures_pdf", "fig_S7_ALBUMIN.pdf")
outpng <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", outpdf))

# ---- Load data ----
if (!exists("dat")) {
  dat <- readRDS(supp_data_rds)
  invisible(list2env(dat, .GlobalEnv))   # creates the raw_* tables in the global environment
}
sentence_case_raw_labels()   # trait labels in sentence case (also when dat is already loaded)

# ---- Correlation table (S7) and trait order ----
alb <- raw_S7_ALB %>% rename(blood_trait = ...1) %>% pivot_longer(-blood_trait) %>%
  rename(label1=blood_trait,label2=name,correlation=value)
# Table S7 names ("albumin", "albumin_globulin_ratio") differ in case and separators from the plot
# labels ("Albumin", "Albumin globulin ratio"): match on a normalized key
norm_key <- function(x) tolower(str_replace_all(x, "[_ ]+", " "))
message(sum(!(alb$label1 %in% raw_S2_ALL_PHENOS$plot_label)), " of ", nrow(alb),
        " table S7 entries have a trait name that is not a data S2 plot label (matched by normalized name below)")

# Traits in figure order: the row order of table S7, as data S2 phenotype ids
s2_labels   <- raw_S2_ALL_PHENOS %>% distinct(phenotype, plot_label)
trait_order <- tibble(phenotype = s2_labels$phenotype[match(norm_key(raw_S7_ALB$...1), norm_key(s2_labels$plot_label))])
stopifnot(!anyNA(trait_order$phenotype))
trait_order <- trait_order %>% mutate(order = rev(seq_len(n()))) %>%
  left_join(raw_S2_ALL_PHENOS %>% select(phenotype,plot_label))

# ---- Main text: the shared ALB locus (data S3) ----
# For the traits in the figure, the genome-wide significant region on chromosome 13 at ALB: the
# span shared by all of them (the intersection of their regions), the genes listed there, each
# trait's top SNP and P value, and the range of P values.
alb_assoc <- raw_S3_GWAS_REGIONS %>%
  mutate(key = tolower(phenotype), region_P = as.numeric(region_P), P = as.numeric(P),
         region_start = as.numeric(region_start), region_end = as.numeric(region_end)) %>%
  filter(key %in% tolower(trait_order$phenotype), as.character(CHR) == alb_chr, region_P < gw_p,
         region_start <= alb_window[2], region_end >= alb_window[1]) %>%
  group_by(key) %>% slice_min(P, n = 1, with_ties = FALSE) %>% ungroup()
alb_shared <- c(start = max(alb_assoc$region_start), end = min(alb_assoc$region_end))
stat_note("Main text: shared chromosome 13 (ALB) locus, top SNP per trait (data S3)",
          as.data.frame(alb_assoc %>% transmute(trait = key, SNP, P, region_start, region_end, genes = RANGES) %>%
                          arrange(P)))
stat_note("Main text: shared chromosome 13 (ALB) locus, summary",
          data.frame(n_traits = nrow(alb_assoc), of_traits_in_panel = nrow(trait_order),
                     shared_start = alb_shared[["start"]], shared_end = alb_shared[["end"]],
                     shared_kb = (alb_shared[["end"]] - alb_shared[["start"]]) / 1000,
                     top_snp_span_kb = diff(range(as.numeric(sub("^chr13:(\\d+):.*$", "\\1", alb_assoc$SNP)))) / 1000,
                     p_min = min(alb_assoc$P), p_max = max(alb_assoc$P)))

# ---- Plot labels and order for both axes ----
# All pairs of traits, in both orders
ordering <- trait_order %>% rename(label1=plot_label,order1=order) %>% select(-phenotype)
ordering <- crossing(ordering,trait_order %>% rename(label2=plot_label,order2=order))

# Table S7 names to plot labels (normalized key; a plain join would drop the albumin, globulin
# and ratio rows)
pd <- alb %>% mutate(label1 = trait_order$plot_label[match(norm_key(label1), norm_key(trait_order$plot_label))],
                     label2 = trait_order$plot_label[match(norm_key(label2), norm_key(trait_order$plot_label))])
stopifnot(!anyNA(pd$label1), !anyNA(pd$label2))   # every table S7 trait matched to a plot label
label_names <- tibble(name=c(pd$label1,pd$label2)) %>% distinct()

# Line breaks in long labels (including "/" labels)
label_names <- label_names %>% mutate(label_newline = map_chr(name, replace_middle_break)) %>%
  mutate(label_newline=str_replace(label_newline,"/","/\n"))

# Labels for both axes
pd <- pd %>% left_join(label_names %>% select(label1=name,label1_pr=label_newline)) %>%
  left_join(label_names %>% select(label2=name,label2_pr=label_newline))

# Pairs in the defined order, with axis ranks
pd <- pd %>% inner_join(ordering)
stopifnot(n_distinct(c(pd$label1, pd$label2)) == nrow(trait_order))   # every trait in the panel

# Final axis order from the (line-broken) labels
ordering <- pd %>% select(name=label1_pr,order=order1) %>% distinct()

# One triangle only
pd <- pd %>% filter(order2 < order1)
stat_note("fig. S7: correlation of each pair of traits (table S7)",
          pd %>% select(label1, label2, correlation) %>% as.data.frame())

# Symmetric color limits from the largest absolute correlation
max_corr <- max(abs(pd$correlation))

# Axis order
pd$label1_pr <- factor(pd$label1_pr,levels=ordering %>% arrange(-order) %>% pull(name))
pd$label2_pr <- factor(pd$label2_pr,levels=ordering %>% arrange(order) %>% pull(name))

# ---- Correlation dot plot ----
p <- ggplot(pd,aes(x=label1_pr,y=label2_pr))
p <- p + geom_point(aes(fill = correlation,size=abs(correlation)),shape=21)
p <- p + geom_text(aes(label=round(correlation,2)),color="black",vjust=0.5,hjust=0.5,size=tiny_mm)   # 5 pt inside the bubbles

# Diverging color scale around zero
p <- p + scale_fill_gradient2(
  low = "#4F9CE6",   # light blue
  mid = "#E6E6E6",   # light grey
  high = "#F28E2B",   # light orange
  midpoint = 0,
  na.value = "grey90",
  name = "Correlation",
  limits = c(-max_corr, max_corr)
)

# Point size by absolute correlation
# Size range set by the data: smallest to largest absolute correlation plotted, with
# legend breaks at round values inside that range
abs_lims   <- range(abs(pd$correlation), na.rm = TRUE)
abs_breaks <- pretty(abs_lims, n = 3)
abs_breaks <- abs_breaks[abs_breaks >= abs_lims[1] & abs_breaks <= abs_lims[2]]
if (length(abs_breaks) < 2) abs_breaks <- c(ceiling(abs_lims[1] * 100), floor(abs_lims[2] * 100)) / 100   # narrow range: label the two ends (rounded inward)
stat_message(sprintf("fig. S7: absolute correlations %.2f to %.2f", abs_lims[1], abs_lims[2]))
p <- p + scale_size_continuous(
  name = "Correlation\n(absolute)",
  range = c(5, 10),
  limits = abs_lims,
  breaks = abs_breaks
)

# Colour bar wide enough that its labels do not overlap
p <- p + guides(fill = guide_colorbar(barwidth = unit(2.2, "cm"), barheight = unit(0.25, "cm")))

# Same labels on both axes
p <- p + scale_x_discrete("",breaks=ordering$name,labels=sentence_case(ordering$name))
p <- p + scale_y_discrete("",breaks=ordering$name,labels=sentence_case(ordering$name))

# Theme and legend
p <- p + theme_cowplot(8)
p <- p + theme(axis.line=element_blank(),
               plot.margin = margin(t=2,r=5,l=5,b = 2),   # small top and bottom margins: the panel is as short as the circles allow
               axis.ticks=element_blank(),
               panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.5),
               panel.grid.major=element_line(color="grey80",linewidth=0.2),
               legend.position =  "top",
               legend.box = "horizontal",
               legend.box.just = "center" ,
               legend.text = element_text(size = 6),
               legend.title = element_text(size = 6,face="bold"),
               legend.key.size = unit(0.25, "cm"),
               legend.key.spacing.y = unit(0.1,"cm"),
               legend.box.background = element_blank(),   # no box around the key
               legend.margin = margin(2,4,2,4),
               legend.box.spacing = unit(3, "pt")    # less space between the key and the panel
)

# ---- Save (single panel: no panel letter) ----
ggsave(plot=p,filename=outpdf,width=fig_w_S7,height=h_S7, device = cairo_pdf)   # cairo_pdf draws Unicode (superscripts, minus, ≥)
ggsave(plot=p,filename=outpng,width=fig_w_S7,height=h_S7, dpi=300, bg="white")
save_sci_svg(p, outpdf, width = fig_w_S7, height = h_S7)   # SVG copy in ../figures_svg

stats_end()
