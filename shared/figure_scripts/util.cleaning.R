# util.cleaning.R
# Shared helpers, sourced at the top of every script. Sourcing it loads the packages, opens a null
# graphics device and wraps the common test functions for the stats log; files are read or written
# only when a script calls a helper.
#
# Provides: shared input paths; Science figure sizes and save helpers; number formatting for
#   figure text; breed-name and label cleaning; per-dog breed ancestry; breed photo lookup; the
#   stats log (../figures_stats/<script>.stats.txt) and the table of every wrapped test or model
#   (../figures_stats/<script>.tests.tsv); data S6 percentages (s6_dap_pct()); axis limits that
#   cover the data (lim_cover()); NHANES download helpers (nhanes_cycle_info, get_nhanes(),
#   get_mort()).
# Reads:  ../figure_input_data/longitudinal_ldat.rds (load_ldat_rds());
#         the scaled breed photos (breed_photo_names(); made from the breed photos, which are not
#         released: without them the built-in breed_photo_list is used);
#         the NHANES files in the folder given to get_nhanes() and get_mort()
#         (../public_data_not_in_repo/nhanes/).
# Writes: ../figures_pdf/, ../figures_png/, ../figures_svg/ (save_sci_figure(), save_sci_svg());
#         ../figures_stats/<script>.stats.txt and .tests.tsv (stats_begin() ... stats_end());
#         the NHANES folder given to get_nhanes() and get_mort() (public downloads, only of files
#         not already there).
# Used by: every script in figure_scripts/ (directly or through the figure script that sources a
#   panel script). rerun_all.R reads the
#   lines of the form name <- "path" below to find the inputs each script names.
# Run after: nothing (helpers that need the supplementary tables take them from the calling script).

library(tidyverse)
library(ggpubr)
library(cowplot)

# A null graphics device for Rscript runs. Measuring text and grobs needs an open device; without
# one, R opens its default pdf device, which writes an empty Rplots.pdf in the working folder.
# Figures are saved through their own devices (save_sci_figure(), ggsave()).
if (!interactive()) pdf(NULL)

# ---- Shared paths ----
# Everything that is not part of the code repository goes under local_dir: figures, stats logs,
# rebuilt supplementary tables, caches, NHANES downloads and the (not distributed) breed photos.
# It is the repository's top folder unless the environment variable DAP_LOCAL_DIR names another
# folder (for example, one line in ~/.Renviron: DAP_LOCAL_DIR=/path/to/folder).
local_dir  <- Sys.getenv("DAP_LOCAL_DIR")
if (!nzchar(local_dir)) local_dir <- ".."   # not set (or empty): the repository's top folder
cache_root <- file.path(local_dir, "caches")   # results of slow steps, one subfolder per script
for (d in c("figures_pdf", "figures_png", "figures_svg", "figures_stats"))
  dir.create(file.path(local_dir, d), showWarnings = FALSE, recursive = TRUE)
# Paths are relative to figure_scripts/, the working directory of every script. Caches are made by
# the run.* script named on each line.
supp_data_rds  <- "../figure_input_data/DAP_supp_data.rds"        # supplementary tables, one raw_* tibble per tab
gwas_input_rds <- "../figure_input_data/DAP_gwas_input_data.rds"  # per-dog phenotypes used as GWAS input
ldat_rds       <- "../figure_input_data/longitudinal_ldat.rds"     # longitudinal mortality tables (load_ldat_rds)
coat_share_tsv     <- file.path(cache_root, "BLOOD_COAT_SHARE", "coat_share_results.tsv")  # run.BLOOD_COAT_SHARE.R
train_single_dir   <- file.path(cache_root, "BREED_EFFECTS_TRAIN_SINGLE")               # run.BREED_EFFECTS_TRAIN_SINGLE.R
breed_excl_dir     <- file.path(cache_root, "BREED_EXCLUSION_SENSITIVITY")              # run.BREED_EXCLUSION_SENSITIVITY.R
cox_ancestry_dir   <- file.path(cache_root, "COX_ANCESTRY_ADJUSTED")                    # run.COX_ANCESTRY_ADJUSTED.R

# ---- Figure sizes ----
# Science figure specifications (Science instructions for research articles and Guide to
#   Preparing Figures, 2025): widths 1, 1.5 or 2 columns (below); figure and legend must fit on one page
#   (about 9.4 in deep in the guide's page diagram); sans serif (Helvetica/Arial);
#   panel letters 10 pt bold; other labels 6 to 9 pt, at most 3 sizes in a figure;
#   lines at least 0.28 pt (ggplot linewidth >= 0.1 mm); vector files (R: svg).
# Main figures use three sizes: panel letters 10 pt bold, axis titles 7 pt, all other
# text 6 pt (tick labels, legends, in-plot labels).
# Column widths: 1 column = 21p3 (picas), 2 columns = 43p6
sci_w1          <- 3.54   # inches, 1 column
sci_w15         <- 5.0    # inches, 1.5 columns
sci_w2          <- 7.25   # inches, 2 columns
sci_w_supp      <- 6.5    # inches, max width of supplementary figures (supplement PDF page)
sci_page_h      <- 9.4    # inches, figure + legend
sci_panel_pt    <- 10     # panel letters (plot_grid label_size), bold
sci_title_pt    <- 7      # axis titles
min_txt_pt      <- 6      # all other text
txt_mm          <- min_txt_pt / ggplot2::.pt   # geom_text / annotate size (ggplot sizes these in mm)
repel_mm        <- min_txt_pt / ggplot2::.pt   # ggrepel trait/breed labels
# 5 pt, below Science's 6 pt minimum: only where 6 pt cannot fit (dense labels in a small panel).
tiny_txt_pt     <- 5
tiny_mm         <- tiny_txt_pt / ggplot2::.pt

#' Save a figure as PDF, SVG (Science asks for vector svg from R) and PNG (300 dpi)
#' Warns when a main figure is not a Science column width, a supplementary figure
#' (file name contains "fig_S") is wider than sci_w_supp, or the height leaves less than
#' 1.5 in for the legend.
#' @param plot,width,height As for ggsave; main-figure width should be sci_w1, sci_w15 or sci_w2 (inches).
#' @param pdf_path Output PDF; the PNG goes to ../figures_png and the SVG to ../figures_svg.
#' @param device PDF device (cairo_pdf renders Greek letters and Unicode minus).
#' @return Invisibly, pdf_path.
save_sci_figure <- function(plot, pdf_path, width, height, device = cairo_pdf) {
  supp <- grepl("fig_S", basename(pdf_path))   # supplementary figures go in the supplement PDF
  if (supp && width > sci_w_supp + 1e-6)
    warning("Supplementary figure width ", width, " in is wider than ", sci_w_supp, " in")
  if (!supp && !any(sapply(c(sci_w1, sci_w15, sci_w2), function(w) isTRUE(all.equal(width, w)))))
    warning("Figure width ", width, " in is not a Science column width (", sci_w1, ", ", sci_w15, " or ", sci_w2, " in)")
  if (height > sci_page_h - 1.5)
    warning("Figure height ", height, " in leaves less than 1.5 in for the legend on a ", sci_page_h, " in page")
  png_path <- sub("\\.pdf$", ".png", sub("figures_pdf", "figures_png", pdf_path))
  ggsave(plot = plot, filename = pdf_path, width = width, height = height, device = device)
  ggsave(plot = plot, filename = png_path, width = width, height = height, dpi = 300, bg = "white")
  if (requireNamespace("svglite", quietly = TRUE)) {
    svg_path <- sub("\\.pdf$", ".svg", sub("figures_pdf", "figures_svg", pdf_path))   # ../figures_svg
    dir.create(dirname(svg_path), showWarnings = FALSE, recursive = TRUE)
    ggsave(plot = plot, filename = svg_path, width = width, height = height, device = svglite::svglite)
  } else message("svglite not installed: no SVG written (install.packages('svglite'))")
  message("Saved ", pdf_path, " (", width, " x ", height, " in)")
  invisible(pdf_path)
}

#' Save the SVG copy of a figure to ../figures_svg, for scripts that save the PDF and PNG with ggsave
#' @param plot,width,height As for ggsave.
#' @param pdf_path The figure's PDF path; the SVG takes its name.
#' @return Invisibly, the SVG path (NULL if svglite is not installed).
save_sci_svg <- function(plot, pdf_path, width, height) {
  if (!requireNamespace("svglite", quietly = TRUE)) {
    message("svglite not installed: no SVG written (install.packages('svglite'))")
    return(invisible(NULL))
  }
  svg_path <- sub("\\.pdf$", ".svg", sub("figures_pdf", "figures_svg", pdf_path))   # ../figures_svg
  dir.create(dirname(svg_path), showWarnings = FALSE, recursive = TRUE)
  ggsave(plot = plot, filename = svg_path, width = width, height = height, device = svglite::svglite)
  invisible(svg_path)
}

# ---- Numbers in figure text ----
# Numbers in the form "7.3 × 10⁻⁶" instead of R's "7.3e-06".
# Unicode superscripts work in any text (titles, labels, ggrepel, annotate) without
# plotmath; save with cairo_pdf (save_sci_figure's default) so the glyphs embed.
# fmt_sci(x): nonzero numbers with absolute value below `threshold` in scientific form (mantissa 1 is dropped:
#   1e-6 -> "10⁻⁶"); others as signif(x, digits).
# fmt_p(p, rel): "p = 7.3 × 10⁻⁶", or "p < 10⁻⁵" with rel = "<".
.sup_map <- c("0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3", "4" = "\u2074",
              "5" = "\u2075", "6" = "\u2076", "7" = "\u2077", "8" = "\u2078", "9" = "\u2079", "-" = "\u207b")
superscript <- function(x) vapply(strsplit(as.character(x), ""), function(ch) paste(.sup_map[ch], collapse = ""), "")
fmt_sci <- function(x, digits = 2, threshold = 1e-3) {
  vapply(x, function(v) {
    if (is.na(v)) return("NA")
    if (v == 0 || abs(v) >= threshold) return(as.character(signif(v, digits)))
    e <- floor(log10(abs(v))); m <- signif(v / 10^e, digits)
    if (abs(m) >= 10) { m <- m / 10; e <- e + 1 }
    pow <- paste0("10", superscript(e))
    if (isTRUE(all.equal(abs(m), 1))) return(paste0(if (m < 0) "\u2212" else "", pow))
    paste0(format(m, nsmall = if (m == round(m)) 0 else 1), " \u00d7 ", pow)
  }, character(1), USE.NAMES = FALSE)
}
fmt_p <- function(p, digits = 2, rel = "=", prefix = "p") paste0(prefix, " ", rel, " ", fmt_sci(p, digits))
# Same as fmt_p, as a plotmath string for geom_text(parse = TRUE): real superscripts.
# (Unicode superscript digits other than 1-3 come from a fallback font and sit badly.)
fmt_p_pm <- function(p, digits = 2, rel = "==", prefix = "p", suffix = NULL) {
  pre <- sprintf("'%s'", prefix)
  suf <- if (is.null(suffix)) "" else sprintf("~'%s'", suffix)
  if (is.na(p)) return(paste0(pre, "~'= NA'"))
  if (p == 0 || p >= 1e-3) return(sprintf("%s %s '%s'%s", pre, rel, signif(p, digits), suf))
  e <- floor(log10(p)); m <- signif(p / 10^e, digits)
  if (m >= 10) { m <- m / 10; e <- e + 1 }
  if (isTRUE(all.equal(m, 1))) return(sprintf("%s %s 10^%d%s", pre, rel, e, suf))
  sprintf("%s %s '%s' %%*%% 10^%d%s", pre, rel, format(m, nsmall = if (m == round(m)) 0 else 1), e, suf)
}

# ---- Axis text theme ----
#' Main-figure axis text sizes: titles 7 pt plain, tick labels 6 pt
#' Add right after theme_cowplot().
#' @return A ggplot2 theme partial.
theme_axis_text <- function() {
  theme(axis.title = element_text(size = sci_title_pt, face = "plain"),
        axis.text = element_text(size = min_txt_pt))
}

# ---- Data cleaning ----

#' Standardize breed names in a column (case, separators and known aliases)
#' @param df A data frame.
#' @param column Unquoted column name to standardize.
#' @return df with the column lower-cased and aliases/separators normalized.
standardize_breed_names <- function(df, column) {
  df %>%
    mutate(
      {{ column }} := tolower({{ column }}),
      {{ column }} := str_replace_all({{ column }}, "_", " "),
      {{ column }} := str_replace({{ column }}, "pitbull", "pit bull"),
      {{ column }} := str_replace({{ column }}, "\\bst\\.? bernard", "saint bernard"),   # "st. bernard" and "st bernard"
      {{ column }} := str_replace({{ column }}, "english bulldog", "bulldog"),
      {{ column }} := str_replace({{ column }}, "toy poodle", "poodle (toy)"),
      {{ column }} := str_replace({{ column }}, "american cocker spaniel", "cocker spaniel"),
      {{ column }} := str_replace({{ column }}, "^(chinese )?shar[ -]pei$", "chinese shar-pei"),
      {{ column }} := str_replace({{ column }}, "^entlebucher$", "entlebucher mountain dog"),
      {{ column }} := str_replace({{ column }}, "^mini ", "miniature "),
      {{ column }} := str_replace({{ column }}, "^working kelpie$", "australian kelpie"),
      {{ column }} := str_replace({{ column }}, "^kooikerhondje", "nederlandse kooikerhondje")
    )
}

#' Skull shape and airway-disease risk per breed, from data S12
#'
#' Returns one row per standardized breed name with columns:
#'   skull_shape       brachycephalic / mesocephalic / dolichocephalic (McMillan et al. 2024)
#'   brachycephalic    TRUE / FALSE; NA = breed not classified
#'   boas_risk         high / moderate / mild / none (Tomlinson et al. 2026); NA = not assessed
#'   high_risk_brachy  TRUE for brachycephalic breeds at high risk of obstructive airway syndrome
#'
#' @param s12 Data S12 breed-phenotype table.
#' @return A tibble, distinct by breed.
breed_skull_shape <- function(s12 = raw_S12_BREED_PHENOS) {
  need <- c("cephalic_index_McMillan.2024", "brachycephalic", "BOAS_risk_Tomlinson.2026")
  if (!all(need %in% names(s12)))
    stop("Data S12 has no ", paste(setdiff(need, names(s12)), collapse = ", "), " column: refresh DAP_supp_data.rds.")
  yn <- tolower(as.character(s12$brachycephalic))
  tibble(breed          = s12$breed,
         skull_shape    = tolower(s12[["cephalic_index_McMillan.2024"]]),
         brachycephalic = case_when(yn %in% c("yes", "true") ~ TRUE, yn %in% c("no", "false") ~ FALSE),
         boas_risk      = tolower(s12[["BOAS_risk_Tomlinson.2026"]])) %>%
    mutate(high_risk_brachy = brachycephalic %in% TRUE & boas_risk %in% "high") %>%
    standardize_breed_names(breed) %>%
    distinct(breed, .keep_all = TRUE)
}

#' Convert yes/no columns to logical
#'
#' Character/factor columns whose non-NA values are all in {yes, no, variable}
#' are mapped to logical: "yes" -> TRUE, "no" -> FALSE, anything else -> NA.
#' @param df A data frame.
#' @return df with qualifying columns coerced to logical.
convert_yesno_to_logical <- function(df) {
  is_yesno_col <- function(x) {
    vals <- unique(tolower(na.omit(x)))
    all(vals %in% c("yes", "no", "variable"))
  }

  # only character and factor columns are checked
  for (col_name in names(df)) {
    if (is.character(df[[col_name]]) || is.factor(df[[col_name]])) {
      if (is_yesno_col(df[[col_name]])) {
        df[[col_name]] <- sapply(tolower(as.character(df[[col_name]])), function(val) {
          if (is.na(val)) {
            NA
          } else if (val == "yes") {
            TRUE
          } else if (val == "no") {
            FALSE
          } else {
            NA
          }
        })
      }
    }
  }
  return(df)
}

# ---- Plot labels ----

#' Insert a line break near the middle of a label
#'
#' Breaks at the separator (space/underscore/hyphen/en/em dash) closest to the
#' middle, at least min_side characters from each end; dash-like separators stay
#' on the first line, spaces and underscores are dropped. Strings <= 10 chars are
#' not broken. If no valid separator exists, long strings (> 19 chars) containing
#' "iso" with at least 9 characters on each side break before it, with a hyphen
#' ("...-\niso..."). Underscores become spaces in the output.
#' @param s A label (length-1 character, NA, or NULL).
#' @param min_side Minimum characters on each side of a separator break.
#' @return The label with at most one "\n" inserted.
replace_middle_break <- function(s, min_side = 4) {
  if (is.null(s) || is.na(s)) return(NA_character_)
  s <- as.character(s)

  # Short strings: underscores to spaces only
  if (nchar(s) <= 10) return(gsub("_", " ", s, fixed = TRUE))

  # Separator-based break
  seps  <- c(" ", "_", "-", "\u2013", "\u2014")
  chars <- strsplit(s, "", fixed = FALSE)[[1]]
  len   <- length(chars)

  idx <- which(chars %in% seps)

  # Separators at least `min_side` characters from each end
  valid_idx <- idx[idx > min_side & idx < (len - min_side)]

  # Case 1: break at the valid separator closest to the middle
  if (length(valid_idx) > 0) {
    mid <- (len + 1) / 2
    pos <- valid_idx[which.min(abs(valid_idx - mid))]

    # dash-like separators stay on the first line; spaces and underscores are dropped
    sep <- chars[pos]
    keep_sep <- sep %in% c("-", "\u2013", "\u2014")

    left  <- if (pos > 1) paste0(chars[1:(pos - 1)], collapse = "") else ""
    right <- if (pos < len) paste0(chars[(pos + 1):len], collapse = "") else ""

    left  <- gsub("_", " ", left,  fixed = TRUE)
    right <- gsub("_", " ", right, fixed = TRUE)

    return(paste0(left, if (keep_sep) sep else "", "\n", right))
  }

  # Case 2: no valid separator; long strings containing "iso" break before it
  str_len <- nchar(s)

  # only for strings longer than 19 characters
  if (str_len > 19) {
    # positions of "iso" (case-insensitive)
    iso_pos <- gregexpr("iso", s, ignore.case = TRUE)[[1]]

    if (!all(iso_pos == -1)) {
      # at least 9 characters on each side
      valid_iso <- iso_pos[iso_pos > 9 & iso_pos < (str_len - 7)]

      if (length(valid_iso) > 0) {
        # "iso" closest to the middle
        mid_str <- (str_len + 1) / 2
        pos_iso <- valid_iso[which.min(abs(valid_iso - mid_str))]

        left  <- substr(s, 1, pos_iso - 1)
        right <- substr(s, pos_iso, str_len)

        left  <- gsub("_", " ", left,  fixed = TRUE)
        right <- gsub("_", " ", right, fixed = TRUE)

        return(paste0(left, "-\n", right))
      }
    }
  }

  # Otherwise: no break
  return(gsub("_", " ", s, fixed = TRUE))
}

#' Apply replace_middle_break() to a label column
#' @param df A data frame.
#' @param col Unquoted label column (default plot_label).
#' @param min_side Passed to replace_middle_break().
#' @return df with col rewritten with mid-label line breaks.
break_middle_label <- function(df, col = plot_label, min_side = 4) {
  col_sym <- rlang::ensym(col)

  df %>%
    mutate(
      {{ col_sym }} := map_chr({{ col_sym }}, ~ replace_middle_break(.x, min_side = min_side))
    )
}

# ---- Dogs and breed ancestry ----
# Dogs excluded from all analyses (by dog_id): 134073 has no enrollment age (and no survey or blood data).
exclude_dog_ids <- c(134073)

#' Drop excluded dogs from the loaded sequenced-dog and breed-ancestry tables
#'
#' Call after loading DAP_supp_data.rds. Removes exclude_dog_ids from
#' raw_S14_SEQ_DOGS (data S14) and raw_S15_BREED_ANC (data S15) in the global
#' environment, in place.
#' @return Invisibly nothing; modifies the global tables as a side effect.
drop_excluded_dogs <- function() {
  for (nm in intersect(c("raw_S14_SEQ_DOGS", "raw_S15_BREED_ANC"), ls(.GlobalEnv)))
    assign(nm, dplyr::filter(get(nm, envir = .GlobalEnv), !dog_id %in% exclude_dog_ids), envir = .GlobalEnv)
}

# ---- Non-breed reference populations ----
# The ancestry reference panel (data S15) includes village dogs and wolves as well as breeds.
# They are not breeds, so analyses of breeds leave their ancestry out: it is not counted as a
# breed, as a dog's top breed, or in a dog's number of breeds or largest breed share.
non_breed_pops <- c("village_dog", "wolf")
is_non_breed <- function(x) gsub(" ", "_", tolower(as.character(x))) %in% non_breed_pops

#' Leave non-breed ancestry out of the breed tables in the session
#'
#' Call after drop_excluded_dogs(). Changes the tables in env (the data files are unchanged):
#'   raw_S15_BREED_ANC: drops the village-dog and wolf rows;
#'   raw_S8_LMER: drops their rows (their ancestry is a term of the Breed Trait Score models,
#'     but they are not breeds);
#'   raw_S14_SEQ_DOGS: recomputes top_breed, max_percent_ancestry and
#'     num_breeds_greater_than_five_percent from breed ancestry only (as published, data S14
#'     counts every reference population). Dogs without ancestry estimates keep NA.
#' Writes the numbers of dogs affected to the stats log.
#' @param env Environment holding the raw_* tables (default .GlobalEnv).
drop_non_breed_ancestry <- function(env = .GlobalEnv) {
  if (exists("raw_S8_LMER", envir = env))
    assign("raw_S8_LMER", dplyr::filter(get("raw_S8_LMER", envir = env), !is_non_breed(breed)), envir = env)
  if (!exists("raw_S15_BREED_ANC", envir = env)) return(invisible(NULL))
  s15 <- get("raw_S15_BREED_ANC", envir = env)
  nb  <- is_non_breed(s15$pop)
  n_nb      <- dplyr::n_distinct(s15$dog_id[nb])
  n_nb_over <- dplyr::n_distinct(s15$dog_id[nb & as.numeric(s15$pct) > 0.05])
  s15 <- s15[!nb, , drop = FALSE]
  assign("raw_S15_BREED_ANC", s15, envir = env)
  n_top <- 0L
  if (exists("raw_S14_SEQ_DOGS", envir = env)) {
    s14  <- get("raw_S14_SEQ_DOGS", envir = env)
    summ <- s15 %>% dplyr::transmute(dog_id = as.character(dog_id), pop = as.character(pop), pct = as.numeric(pct)) %>%
      dplyr::filter(!is.na(pct)) %>% dplyr::group_by(dog_id) %>%
      dplyr::summarise(top = pop[which.max(pct)], mx = max(pct), n5 = sum(pct > 0.05), .groups = "drop")
    i   <- match(as.character(s14$dog_id), summ$dog_id)
    has <- !is.na(i)
    n_top <- sum(has & as.character(s14$top_breed) != summ$top[i], na.rm = TRUE)
    s14$top_breed[has] <- summ$top[i[has]]
    s14$max_percent_ancestry[has] <- summ$mx[i[has]]
    s14$num_breeds_greater_than_five_percent[has] <- summ$n5[i[has]]
    assign("raw_S14_SEQ_DOGS", s14, envir = env)
  }
  stat_message(sprintf(paste0("Non-breed ancestry (%s) left out of breed analyses: %d sequenced dogs have some ",
                              "(%d with more than 5%%); top breed recomputed for %d dogs"),
                       paste(non_breed_pops, collapse = ", "), n_nb, n_nb_over, n_top))
  invisible(NULL)
}

#' Per-dog breed ancestry for dog-level analyses, as fractions
#'
#' Every dog, single-breed or mixed-breed, by its genetic ancestry estimates (data S15), as in the
#' Breed Trait Score models (data S8); breeds only (village-dog and wolf ancestry, non_breed_pops,
#' is left out). Left out: dogs without estimates, and dogs whose estimates sum to more than
#' max_total (a check).
#' Call after drop_excluded_dogs().
#' @param s14 Data S14 (sequenced dogs).
#' @param s15 Data S15 (breed ancestry estimates; percentages are converted to fractions).
#' @param max_total Largest allowed sum of a dog's estimates (fractions).
#' @return Tibble: dog_id (character), breed (standardized name), pct (fraction). Counts are
#'   written to the stats log.
dog_ancestry <- function(s14 = raw_S14_SEQ_DOGS, s15 = raw_S15_BREED_ANC, max_total = 1.01) {
  idc <- function(x) as.character(as.integer(as.numeric(x)))
  st  <- s14 %>% transmute(dog_id = idc(dog_id), single = as.logical(single_breed)) %>%
    distinct(dog_id, .keep_all = TRUE)
  est <- s15 %>% transmute(dog_id = idc(dog_id), breed = pop, pct = as.numeric(pct)) %>% filter(!is.na(pct)) %>%
    standardize_breed_names(breed) %>%
    filter(!is_non_breed(breed))   # village dogs and wolves are not breeds (non_breed_pops)
  if (max(est$pct) > 1) est <- est %>% mutate(pct = pct / 100)
  tot  <- est %>% group_by(dog_id) %>% summarise(total = sum(pct), .groups = "drop")
  cnt  <- function(single) {
    ids  <- st$dog_id[st$single %in% single]
    with_est <- tot %>% filter(dog_id %in% ids)
    c(kept = sum(with_est$total <= max_total), over = sum(with_est$total > max_total),
      none = length(ids) - nrow(with_est))
  }
  sb <- cnt(TRUE); mx <- cnt(FALSE)
  keep <- tot$dog_id[tot$total <= max_total & tot$dog_id %in% st$dog_id[!is.na(st$single)]]
  stat_message(sprintf(paste0("Dog ancestry (genetic estimates, every dog): single-breed dogs %d (left out: %d with estimates ",
                              "summing to > %.2f, %d without estimates); mixed-breed dogs %d (left out: %d, %d)"),
                       sb[["kept"]], sb[["over"]], max_total, sb[["none"]], mx[["kept"]], mx[["over"]], mx[["none"]]))
  est %>% filter(dog_id %in% keep)
}

# ---- Breed and trait label casing ----
# Breed names for figure labels: lower case, except words derived from proper
# names (places, people), e.g. "golden retriever", "Labrador retriever",
# "German shepherd dog", "Cavalier King Charles spaniel", "toy poodle".
# Follows Chicago Manual of Style 8.128 (capitalize only proper nouns/adjectives in
# the name) and Merriam-Webster; where M-W gives lower case first ("often
# capitalized": border collie, dalmatian, rottweiler, shih tzu), lower case is used.
# Apply before inserting line breaks or abbreviating.

#' Sentence-case a figure label
#'
#' Capitalizes the first letter when the first word is all lower case
#' ("albumin globulin ratio" -> "Albumin globulin ratio"). Words with internal
#' capitals (pH, pFDR, mRNA) and proper names are left unchanged.
#' @param x Character vector.
#' @return x with qualifying first letters capitalized.
sentence_case <- function(x) {
  x <- as.character(x)
  first <- str_extract(x, "^[^ \n]+")
  up <- !is.na(first) & str_detect(first, "^[a-z]") & !str_detect(first, "[A-Z]")
  x[up] <- paste0(toupper(substr(x[up], 1, 1)), substr(x[up], 2, nchar(x[up])))
  x
}

#' Sentence-case the plot_label column of every loaded raw_* table
#'
#' Call after list2env. For each raw_* data frame with a plot_label column,
#' preserves the original label in plot_label_raw (kept across reruns) and
#' sentence-cases plot_label.
#' @param env Environment holding the raw_* tables (default .GlobalEnv).
#' @return Invisibly nothing; modifies the tables as a side effect.
sentence_case_raw_labels <- function(env = .GlobalEnv) {
  for (nm in ls(env, pattern = "^raw_")) {
    d <- get(nm, envir = env)
    if (is.data.frame(d) && "plot_label" %in% names(d))
      assign(nm, dplyr::mutate(d,
        plot_label_raw = if ("plot_label_raw" %in% names(d)) plot_label_raw else plot_label,   # original case, kept on reruns
        plot_label     = sentence_case(plot_label)), envir = env)
  }
}

#' Apply the breed-name casing policy described above
#' @param x Character vector of breed names.
#' @param sentence If TRUE, also sentence-case the result (figure labels start
#'   with a capital).
#' @return x cased per the policy, longer proper phrases matched first.
breed_case <- function(x, sentence = TRUE) {
  x <- tolower(str_squish(str_replace_all(as.character(x), "_", " ")))
  proper <- c(
    "afghan", "airedale", "akita", "alaskan", "american", "anatolian", "australian",
    "basset bleu de gascogne" = "basset bleu de Gascogne", "bedlington", "belgian", "bergamasco",
    "bernese", "bluetick" = "bluetick", "bolognese", "boston", "bouvier des flandres" = "bouvier des Flandres",
    "boykin", "brittany", "brussels", "cairn", "cardigan", "catahoula", "caucasian",
    "cavalier king charles" = "Cavalier King Charles", "central asian" = "Central Asian",
    "chesapeake bay" = "Chesapeake Bay", "chihuahua", "chinese", "clumber",
    "dandie dinmont" = "Dandie Dinmont", "doberman", "dogue de bordeaux" = "dogue de Bordeaux",
    "dutch", "english", "entlebucher", "estrela", "eurasier", "finnish", "french",
    "german", "glen of imaal" = "Glen of Imaal", "gordon", "great dane" = "Great Dane",
    "great pyrenees" = "Great Pyrenees", "great swiss" = "Greater Swiss", "greater swiss" = "Greater Swiss",
    "havanese", "himalayan", "ibizan", "icelandic", "irish", "italian", "jack russell" = "Jack Russell",
    "japanese", "karelian", "kerry", "king charles" = "King Charles", "labrador", "lakeland",
    "lagotto romagnolo" = "lagotto Romagnolo", "leonberger", "lhasa", "maltese", "manchester",
    "mexican", "neapolitan", "newfoundland", "norfolk", "norwegian", "norwich", "nova scotia" = "Nova Scotia",
    "old english" = "Old English", "parson russell" = "Parson Russell", "pekingese", "pembroke",
    "plott", "pomeranian", "portuguese", "pyrenean", "redbone", "rhodesian", "romanian",
    "russell", "russian", "saint bernard" = "Saint Bernard", "st. bernard" = "St. Bernard",
    "saluki", "samoyed", "scottish", "sealyham", "shetland", "siberian",
    "skye", "spinone italiano" = "spinone Italiano", "staffordshire", "sussex", "swedish", "swiss",
    "tibetan", "treeing walker" = "treeing Walker", "vietnam", "nigeria", "china", "weimaraner",
    "welsh", "west highland" = "West Highland", "yorkshire")
  from <- ifelse(names(proper) == "", proper, names(proper))
  to   <- ifelse(names(proper) == "", str_to_title(proper), proper)
  ord  <- order(-nchar(from))                      # longer phrases first
  for (i in ord) x <- str_replace_all(x, regex(paste0("\\b", from[i], "\\b")), to[i])
  if (sentence) x <- sentence_case(x)   # figure labels start with a capital
  x
}

# ---- Breed photos ----
# The breed photographs (licensed) and the pathway drawing of Fig. 4F are not distributed. Figures
# pick the breeds they picture from the breeds that have a photo; without the photo folder, this
# list gives the same breeds, and the figures are drawn with the breed names but no photos. The
# folder is looked for in local_dir.
image_dir         <- file.path(local_dir, "images_used_to_make_figures_do_not_share")
breed_photo_dir   <- file.path(image_dir, "breed_images")
breed_resized_dir <- file.path(image_dir, "breeds_resized")   # photos scaled to breed height (util.make_breed_image.R)
breed_photo_list <- c(
  "airedale terrier", "akita", "american pit bull terrier", "australian shepherd",
  "belgian malinois", "belgian sheepdog", "border collie", "boston terrier", "bulldog",
  "chihuahua", "dachshund", "english setter", "great dane", "greyhound", "irish wolfhound",
  "jack russell terrier", "labrador retriever", "pomeranian", "poodle", "pug", "rottweiler",
  "shih tzu", "vizsla", "wire fox terrier", "yorkshire terrier")

#' Breeds that have a photo (standardized names): from the PNG file names in dir if it has any,
#' otherwise breed_photo_list
breed_photo_names <- function(dir = breed_resized_dir) {
  f <- list.files(dir, pattern = "\\.png$")
  b <- if (length(f)) str_replace_all(str_remove(f, "\\.istock\\.png$"), "_", " ") else breed_photo_list
  standardize_breed_names(tibble(breed = b), breed)$breed
}

# ---- Stats log ----
# Every script writes ../figures_stats/<script>.stats.txt:
#   stats_begin("plot_fig_2_HER_GWAS")  ... script ...  stats_end()
# The log gets (1) everything the script prints (cat/print) and stat_message() lines, and
# (2) every call to a common test function (wrapped below), with the call and its result.
# Model fits (lm, coxph) are not printed in the log. Every wrapped test or model call is also
# written, with all its statistics (estimate, SE, statistic, df, 95% CI, p, n, method; one row
# per model term), to ../figures_stats/<script>.tests.tsv.
# Calls inside stats_quiet() (per-trait loops) go to neither: those scripts write their
# per-trait results, labelled by trait, to their own result tables.
# stat_note(label, x) adds anything else (a small table or a value).
stats_dir <- file.path(local_dir, "figures_stats")
if (!exists(".stats_env")) {   # keep open logs when a figure script sources a panel script that re-sources this file
  .stats_env <- new.env()
  .stats_env$cons <- list(); .stats_env$counts <- list()
}
if (is.null(.stats_env$files)) .stats_env$files <- list()   # for each open log: c(tmp = local file, dest = log path)
.stats_max_per_call <- 200   # same call repeated (loops): log at most this many

# Drop logs whose file connection is no longer valid. This happens when a script stopped
# with an error between stats_begin() and stats_end(), and the connection was closed or
# garbage-collected afterwards; without this, every later logged test call (e.g. coxph)
# fails with "invalid connection".
.stats_prune <- function() {
  ok <- vapply(.stats_env$cons, function(con) tryCatch(isOpen(con), error = function(e) FALSE), logical(1))
  if (length(.stats_env$files) != length(.stats_env$cons)) .stats_env$files <- rep(list(NULL), length(.stats_env$cons))
  if (any(!ok)) {
    for (fl in .stats_env$files[!ok]) .stats_copy(fl)   # keep what the stopped script logged
    .stats_env$cons  <- .stats_env$cons[ok]
    .stats_env$files <- .stats_env$files[ok]
    if (length(.stats_env$tests) == length(ok)) .stats_env$tests <- .stats_env$tests[ok]
    message("stats log: dropped ", sum(!ok), " stale log connection(s) left by a script that stopped early")
  }
  invisible()
}
# The log is written to a local temporary file and copied to ../figures_stats when it is
# closed: writing straight into a cloud-synced folder fails when the file
# is synced while the script is running ("Error writing to connection").
.stats_copy <- function(fl) {
  if (is.null(fl) || !file.exists(fl[["tmp"]])) return(invisible(FALSE))
  ok <- tryCatch(file.copy(fl[["tmp"]], fl[["dest"]], overwrite = TRUE), error = function(e) FALSE)
  if (!isTRUE(ok)) message("stats log: could not copy ", fl[["tmp"]], " to ", fl[["dest"]], "; the log is in the first file")
  invisible(ok)
}

#' Open a stats log and tee printed output into it
#' @param name Base name of the log file (../figures_stats/<name>.stats.txt).
#' @return Invisibly, the log file path.
stats_begin <- function(name) {
  .stats_prune()
  dir.create(stats_dir, showWarnings = FALSE)
  f   <- file.path(stats_dir, paste0(name, ".stats.txt"))
  tmp <- file.path(tempdir(), paste0(name, ".stats.txt"))
  con <- file(tmp, open = "wt")
  .stats_env$cons  <- c(list(con), .stats_env$cons)
  .stats_env$files <- c(list(c(tmp = tmp, dest = f)), .stats_env$files)
  .stats_env$tests <- c(list(list()), .stats_env$tests)
  writeLines(c(paste0("# ", name, ": statistics output"),
               paste0("# run ", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "; ", R.version.string), ""), con)
  sink(con, split = TRUE)   # printed output goes to the console and the log
  invisible(f)
}
#' Close the most recently opened stats log
#' Copies the log to ../figures_stats/<name>.stats.txt and writes the wrapped tests and models
#' to ../figures_stats/<name>.tests.tsv.
#' @return Invisibly nothing.
stats_end <- function() {
  .stats_prune()
  if (length(.stats_env$cons) == 0) return(invisible())
  sink(); close(.stats_env$cons[[1]])
  .stats_copy(.stats_env$files[[1]])
  .stats_write_tests(.stats_env$files[[1]][["dest"]], .stats_env$tests[[1]])
  .stats_env$tests <- .stats_env$tests[-1]
  .stats_env$cons  <- .stats_env$cons[-1]
  .stats_env$files <- .stats_env$files[-1]
  invisible()
}
.stats_write <- function(lines) {
  .stats_prune()
  if (length(.stats_env$cons) == 0) return(invisible())
  writeLines(lines, .stats_env$cons[[1]]); flush(.stats_env$cons[[1]])
}
#' Data S6: percentages of our dogs below, within and above the Mars laboratory's interval
#' (Antech), computed from the counts (as % of DAP_n, one decimal; NA where the interval is blank)
#' @param d Data S6 (raw_S6_REF_RANGES).
#' @return d with DAP_pct_low, DAP_pct_normal and DAP_pct_high added.
s6_dap_pct <- function(d) {
  pct <- function(x) round(100 * as.numeric(x) / as.numeric(d$DAP_n), 1)
  d %>% mutate(DAP_pct_low = pct(DAP_low), DAP_pct_normal = pct(DAP_normal), DAP_pct_high = pct(DAP_high))
}

#' Emit a result line to both the console and the stats log
#'
#' message() goes to stderr, which the log does not capture, so write explicitly.
#' @param ... Pasted into one line.
#' @return Invisibly, the line.
stat_message <- function(...) {
  txt <- paste0(...); message(txt); .stats_write(c(txt, "")); invisible(txt)
}
#' Run code without logging its wrapped test calls (to the log or the .tests.tsv table)
#'
#' Use e.g. for a helper analysis whose summary is logged instead.
#' @param expr Expression to evaluate.
#' @return The value of expr.
stats_quiet <- function(expr) {
  old <- .stats_env$quiet; .stats_env$quiet <- TRUE; on.exit(.stats_env$quiet <- old)
  force(expr)
}
#' Write an arbitrary labelled object (table, p value, model summary) to the log
#'
#' With to = "tests" or "both", x also goes to the .tests.tsv table (one row per term or table
#' row, as .stats_tidy() returns it), with the label in the call column. Use it for results of
#' functions that are not wrapped (e.g. survey::svycoxph), collected into a data frame.
#' @param label Section label.
#' @param x Object to print into the log.
#' @param to "log" (default): the .stats.txt log only; "tests": the .tests.tsv table only;
#'   "both": both.
#' @return Invisibly, x.
stat_note <- function(label, x, to = c("log", "tests", "both")) {
  to <- match.arg(to)
  if (to %in% c("log", "both")) .stats_write(c(paste0("---- ", label, " ----"), capture.output(print(x)), ""))
  if (to %in% c("tests", "both")) .stat_table(paste0("stat_note (", class(x)[1], ")"), label, x)
  invisible(x)
}
.stat_record <- function(fn, call, res) {
  if (length(.stats_env$cons) == 0 || isTRUE(.stats_env$quiet)) return(invisible())
  if (is.function(call[[1]])) call[[1]] <- as.name(sub(".*::", "", fn))   # called via do.call (e.g. by ggpubr)
  if (identical(call[[1]], as.name("method"))) return(invisible())         # fit drawn by geom_smooth(): not a result
  key <- paste(deparse(call, width.cutoff = 500L, nlines = 3L), collapse = " ")
  if (nchar(key) > 300) key <- paste0(substr(key, 1, 300), " ...")
  n <- if (is.null(.stats_env$counts[[key]])) 0 else .stats_env$counts[[key]]
  .stats_env$counts[[key]] <- n + 1
  if (n == .stats_max_per_call) .stats_write(c(paste0("(further calls of ", key, " not logged)"), ""))
  if (n >= .stats_max_per_call) return(invisible())
  shown <- if (inherits(res, "lm") && !inherits(res, "glm")) coef(summary(res))
           else if (inherits(res, "merMod")) summary(res)$coefficients
           else res
  if (inherits(shown, "htest") && nchar(shown$data.name) > 200)   # data passed as values, not names
    shown$data.name <- paste0(substr(shown$data.name, 1, 120), " ... [data passed as values]")
  .stats_write(c(paste0("---- ", fn, " ----"), paste("call:", key), capture.output(print(shown)), ""))
}
# All statistics of one test or model as a data frame (one row per model term)
.stats_tidy <- function(res) {
  tb <- tryCatch({
    if (inherits(res, "htest")) {
      t <- broom::tidy(res)
      if (!is.null(res$parameter)) t$df <- paste(signif(res$parameter, 6), collapse = ", ")
      t
    } else if (inherits(res, "coxph")) {
      t <- broom::tidy(res, conf.int = TRUE)
      t$hazard_ratio <- exp(t$estimate); t$hr_conf.low <- exp(t$conf.low); t$hr_conf.high <- exp(t$conf.high)
      t$n <- res$n; t$events <- res$nevent; t
    } else if (inherits(res, "lm") && !inherits(res, "glm")) {
      t <- broom::tidy(res, conf.int = TRUE)
      sm <- summary(res); t$n <- stats::nobs(res); t$r.squared <- sm$r.squared; t$df <- sm$df[2]; t
    } else if (inherits(res, "merMod")) {
      cf <- as.data.frame(summary(res)$coefficients)
      t <- tibble::as_tibble(cf, rownames = "term"); t$n <- stats::nobs(res); t
    } else if (inherits(res, "emmGrid")) {
      tibble::as_tibble(as.data.frame(summary(res, infer = TRUE)))
    } else if (inherits(res, "data.frame")) {
      tibble::as_tibble(res)
    } else NULL
  }, error = function(e) NULL)
  if (is.null(tb)) return(NULL)
  dplyr::mutate(tb, dplyr::across(dplyr::everything(), as.character))
}
.stat_table <- function(fn, key, res) {
  if (length(.stats_env$cons) == 0 || length(.stats_env$tests) == 0 || isTRUE(.stats_env$quiet)) return(invisible())
  tb <- .stats_tidy(res)
  if (is.null(tb)) return(invisible())
  i <- length(.stats_env$tests[[1]]) + 1
  tb <- dplyr::bind_cols(tibble::tibble(test_id = i, function_called = fn, call = key), tb)
  .stats_env$tests[[1]][[i]] <- tb
  invisible()
}
.stats_write_tests <- function(log_path, tests) {
  if (length(tests) == 0) return(invisible())
  out <- sub("\\.stats\\.txt$", ".tests.tsv", log_path)
  tmp <- file.path(tempdir(), basename(out))
  readr::write_tsv(dplyr::bind_rows(tests), tmp, na = "")
  ok <- tryCatch(file.copy(tmp, out, overwrite = TRUE), error = function(e) FALSE)
  if (!isTRUE(ok)) message("stats tables: could not copy ", tmp, " to ", out)
  invisible(out)
}
.wrap_test <- function(fn, pkg) {
  force(fn); force(pkg)
  function(...) {
    cl <- sys.call()
    cl[[1]] <- call("::", as.name(pkg), as.name(fn))   # pkg::fn(<same args>): models keep a re-evaluable $call
    res <- eval(cl, parent.frame())
    rc <- sys.call()
    if (is.function(rc[[1]])) rc[[1]] <- as.name(fn)                    # called via do.call (e.g. by ggpubr)
    if (!identical(rc[[1]], as.name("method"))) {                       # not a geom_smooth() fit
      key <- paste(deparse(rc, width.cutoff = 500L, nlines = 3L), collapse = " ")
      .stat_table(paste0(pkg, "::", fn), substr(key, 1, 300), res)
      if (!fn %in% c("lm", "coxph")) .stat_record(paste0(pkg, "::", fn), rc, res)   # model fits: table only
    }
    res
  }
}
local({
  tests <- list(c("wilcox.test","stats"), c("t.test","stats"), c("cor.test","stats"),
                c("kruskal.test","stats"), c("chisq.test","stats"), c("fisher.test","stats"),
                c("shapiro.test","stats"), c("ks.test","stats"), c("lm","stats"),
                c("survdiff","survival"), c("coxph","survival"), c("dip.test","diptest"),
                c("lmer","lmerTest"), c("lmer","lme4"),
                c("kruskal_test","rstatix"), c("wilcox_test","rstatix"), c("t_test","rstatix"),
                c("cor_test","rstatix"), c("dunn_test","rstatix"), c("pairwise_wilcox_test","rstatix"),
                c("emmeans","emmeans"))
  done <- character(0)
  for (t in tests) {
    if (t[1] %in% done || !requireNamespace(t[2], quietly = TRUE)) next
    assign(t[1], .wrap_test(t[1], t[2]), envir = globalenv()); done <- c(done, t[1])
  }
})
# emmeans contrasts: graphics::pairs is the generic; log only emmeans results
pairs <- function(x, ...) {
  cl <- sys.call(); cl[[1]] <- quote(graphics::pairs)
  res <- eval(cl, parent.frame())
  if (inherits(x, "emmGrid")) .stat_record("emmeans pairs", sys.call(), res)
  res
}

# ---- Axis limits ----
# Hard axis limits drop every data row outside them before statistics are computed, and
# drop bars, points and segments silently. lim_cover() widens set limits to cover the
# data (with a message), so nothing is dropped; the axis is unchanged when the data fit.
lim_cover <- function(lims, x, what = "axis") {
  r <- range(x, na.rm = TRUE)
  out <- c(min(lims[1], r[1]), max(lims[2], r[2]))
  if (!identical(out, lims)) message(what, ": data span ", signif(r[1], 3), " to ", signif(r[2], 3),
                                     "; limits widened from ", lims[1], "-", lims[2])
  out
}

# ---- NHANES downloads ----
# Public data for the human mortality hazard ratios (table S3 and its sensitivity analyses):
# NHANES continuous cycles 1999-2018 (CDC, https://wwwn.cdc.gov/nchs/nhanes/, read with the
# nhanesA package) and the NCHS 2019 public-use linked mortality files
# (https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/). Each file is
# downloaded once into the folder given (../public_data_not_in_repo/nhanes/) and read from there
# afterwards.

# NHANES table names of each cycle (standard NHANES naming): demographics, complete blood count,
# standard biochemistry profile, body measures, smoking
nhanes_cycle_info <- tibble(
  cycle    = LETTERS[1:10],
  sddsrvyr = 1:10,
  years    = c("1999_2000","2001_2002","2003_2004","2005_2006","2007_2008",
               "2009_2010","2011_2012","2013_2014","2015_2016","2017_2018"),
  demo     = c("DEMO", paste0("DEMO_", LETTERS[2:10])),
  cbc      = c("LAB25", "L25_B", "L25_C", paste0("CBC_", LETTERS[4:10])),
  biopro   = c("LAB18", "L40_B", "L40_C", paste0("BIOPRO_", LETTERS[4:10])),
  bmx      = c("BMX", paste0("BMX_", LETTERS[2:10])),
  smq      = c("SMQ", paste0("SMQ_", LETTERS[2:10]))
)

# Traits that NHANES does not report, computed from NHANES variables (the "NHANES variable" column
# of table S3 gives these formulas)
nhanes_derived_vars <- c(AGRATIO = "LBXSAL / LBXSGB", NAKRATIO = "LBXSNASI / LBXSKSI",
                         PCT = "LBXPLTSI * LBXMPSI / 10000")   # plateletcrit (%) = platelets (10^3/uL) x MPV (fL) / 10^4

#' One NHANES table, downloaded once (nhanesA) and kept as <dir>/<tbl>.rds
get_nhanes <- function(tbl, dir) {
  f <- file.path(dir, paste0(tbl, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  message("downloading NHANES table ", tbl)
  d <- tryCatch(nhanesA::nhanes(tbl, translated = FALSE), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) stop("could not download NHANES table ", tbl,
                                   " (check the table name on the NHANES site)")
  saveRDS(d, f)
  d
}

#' NCHS 2019 public-use linked mortality file of one NHANES cycle, downloaded once into dir
#' Fixed width (positions checked against the raw files: SEQN 1-6, ELIGSTAT 15, MORTSTAT 16,
#' UCOD 17-19, PERMTH_INT 43-45, PERMTH_EXM 46-48).
get_mort <- function(years, dir) {
  f <- file.path(dir, paste0("NHANES_", years, "_MORT_2019_PUBLIC.dat"))
  if (!file.exists(f)) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    url <- paste0("https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/",
                  "NHANES_", years, "_MORT_2019_PUBLIC.dat")
    message("downloading ", url)
    download.file(url, f, mode = "wb", quiet = TRUE)
  }
  m <- read_fwf(f,
                col_positions = fwf_cols(SEQN = c(1, 6), ELIGSTAT = c(15, 15),
                                         MORTSTAT = c(16, 16), UCOD_LEADING = c(17, 19),
                                         PERMTH_INT = c(43, 45), PERMTH_EXM = c(46, 48)),
                col_types = "iiicii", na = c("", "."))
  stopifnot(all(m$ELIGSTAT %in% c(1, 2, 3, NA)), all(m$MORTSTAT %in% c(0, 1, NA)))
  m
}

# ---- Longitudinal mortality data ----
# longitudinal_ldat.rds (ldat_rds) is a named list of two counting-process survival tables
# (ldat), one row per dog and blood-draw interval (tstart, tstop, death) with covariates and
# trait values, used for the Cox and Kaplan-Meier analyses.

#' One ldat table
#' @param name "longitudinalData2" (plasma metabolites) or "longitudinalData2.addingCBC_chem_data5"
#'   (clinical analytes). A path is reduced to its file name.
#' @return The ldat table; stops if ldat_rds is missing or does not hold name.
load_ldat_rds <- function(name) {
  name <- basename(name)
  if (!file.exists(ldat_rds))
    stop(ldat_rds, " not found: download it from Harvard Dataverse into ../figure_input_data/ (see ../figure_input_data/README.md)")
  ld <- readRDS(ldat_rds)
  if (!name %in% names(ld)) stop(name, " is not in ", ldat_rds, " (has: ", paste(names(ld), collapse = ", "), ")")
  ld[[name]]
}
