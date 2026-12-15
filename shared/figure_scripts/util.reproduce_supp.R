# util.reproduce_supp.R
# Helpers for the make.table_* and make.data_* scripts, which rebuild supplementary tables and
# data of the paper from the inputs in ../figure_input_data/ and the caches of the run.* scripts.
# Each of those scripts writes its table as a tab-separated file and compares it with the
# published table in ../figure_input_data/DAP_supp_data.rds.
#
# Reads:  nothing itself (the callers pass the published table's name in DAP_supp_data.rds)
# Writes: ../supp_tables_reproduced/<name>.tsv (write_supp_table())
# Used by: make.table_S1_SIZE_PRED.R, make.table_S2_SAMPLE_SIZES.R, make.table_S3_NHANES.R,
#          make.table_S5_COX_HAZ_W_BREED_ANC.R, make.table_S7_ALB.R, make.data_S4_GWAS_OVERLAP.R,
#          make.data_S5_EFFECT_SIZES.R, make.data_S6_REF_RANGES.R, make.data_S9_TRAIT_SCORE_LIFESPAN.R,
#          make.data_S10_COX_ANCESTRY_COLUMNS.R, make.data_S11_COMBINED.R

supp_out_dir <- file.path(local_dir, "supp_tables_reproduced")   # the rebuilt tables, one .tsv each

#' Write a rebuilt table as ../supp_tables_reproduced/<name>.tsv (NA as an empty cell)
#' @return Invisibly, the file path.
write_supp_table <- function(df, name) {
  dir.create(supp_out_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(supp_out_dir, paste0(name, ".tsv"))
  readr::write_tsv(df, f, na = "")
  message("Wrote ", f, " (", nrow(df), " rows, ", ncol(df), " columns)")
  invisible(f)
}

# Column names as stored in DAP_supp_data.rds: spaces and punctuation become "_"
.norm_names <- function(x) {
  x <- gsub("[^A-Za-z0-9.<>]+", "_", x)
  gsub("^_+|_+$", "", x)
}

#' Compare a rebuilt table with the published one in DAP_supp_data.rds
#'
#' Columns are matched by name (after the renaming above) unless by_position is TRUE; rows by
#' the key columns, or by position if keys is NULL. Numbers agree when they differ by less than
#' tol relative to the published value (or tol absolute, near zero); text agrees when equal
#' after trimming (NA and "" count as equal). Reports the result with stat_message() (in the
#' script's stats log) and never stops the script.
#'
#' @param new The rebuilt table.
#' @param published Name of the published table in DAP_supp_data.rds, e.g. "raw_S9_TRAIT_SCORE_LIFESPAN".
#' @param label The table's name in the paper, e.g. "data S9".
#' @param keys Columns that identify a row (names as in `new`), or NULL to match rows by position.
#' @param tol Tolerance for numbers.
#' @param by_position Match columns by position instead of by name.
#' @param supp The supplementary data list (default: read from supp_data_rds).
#' @return Invisibly, a table with one row per compared column and its number of differences;
#'   its "summary" attribute is the result line.
compare_to_published <- function(new, published, label, keys = NULL, tol = 1e-6,
                                 by_position = FALSE, supp = NULL) {
  if (is.null(supp)) supp <- readRDS(supp_data_rds)
  old <- supp[[published]]
  if (is.null(old)) {
    stat_message(label, ": no published table '", published, "' in DAP_supp_data.rds; not compared")
    return(invisible(NULL))
  }
  new <- as.data.frame(new, stringsAsFactors = FALSE)
  old <- as.data.frame(old, stringsAsFactors = FALSE)
  if (by_position) {
    if (ncol(new) != ncol(old)) {
      stat_message(label, ": ", ncol(new), " columns rebuilt, ", ncol(old), " published; not compared")
      return(invisible(NULL))
    }
    names(new) <- names(old) <- paste0("col", seq_len(ncol(new)))
    if (!is.null(keys)) keys <- paste0("col", match(keys, names(new)))
  } else {
    names(new) <- .norm_names(names(new)); names(old) <- .norm_names(names(old))
    if (!is.null(keys)) keys <- .norm_names(keys)
  }
  only_new <- setdiff(names(new), names(old)); only_old <- setdiff(names(old), names(new))
  common   <- intersect(names(new), names(old))

  # Rows: by key columns, or by position
  if (is.null(keys)) {
    if (nrow(new) != nrow(old)) {
      stat_message(label, ": ", nrow(new), " rows rebuilt, ", nrow(old), " published; rows not compared")
      return(invisible(NULL))
    }
    m_new <- new; m_old <- old; n_unmatched <- 0
  } else {
    kn <- do.call(paste, c(lapply(new[keys], as.character), sep = "\r"))
    ko <- do.call(paste, c(lapply(old[keys], as.character), sep = "\r"))
    if (anyDuplicated(kn) || anyDuplicated(ko))
      stat_message(label, ": key columns (", paste(keys, collapse = ", "), ") do not identify rows uniquely; first match used")
    i <- match(ko, kn)
    n_unmatched <- sum(is.na(i)) + sum(!kn %in% ko)
    m_old <- old[!is.na(i), , drop = FALSE]; m_new <- new[i[!is.na(i)], , drop = FALSE]
  }

  same_col <- function(a, b) {
    if (is.numeric(b) || is.logical(b)) {
      a <- suppressWarnings(as.numeric(if (is.logical(a)) a else as.character(a)))
      b <- as.numeric(b)
      both_na <- is.na(a) & is.na(b)
      ok <- both_na | (!is.na(a) & !is.na(b) & abs(a - b) <= tol * pmax(1, abs(b)))
    } else {
      a <- trimws(as.character(a)); b <- trimws(as.character(b))
      a[is.na(a)] <- ""; b[is.na(b)] <- ""
      # thousands separators are formatting only (a number may be stored as "47,444")
      no_sep <- function(x) gsub("(?<=[0-9]),(?=[0-9]{3})", "", x, perl = TRUE)
      ok <- no_sep(a) == no_sep(b)
    }
    ok
  }
  res <- data.frame(column = common,
                    differences = vapply(common, function(cn) sum(!same_col(m_new[[cn]], m_old[[cn]])), integer(1)),
                    stringsAsFactors = FALSE)
  n_diff <- sum(res$differences)
  if (n_diff == 0 && n_unmatched == 0 && !length(only_new) && !length(only_old)) {
    line <- stat_message(sprintf("%s: reproduces the published table (%d rows, %d columns)", label, nrow(old), ncol(old)))
  } else {
    line <- stat_message(sprintf("%s: differs from the published table: %d of %d values in %d columns%s%s%s", label,
                         n_diff, nrow(m_old) * length(common), sum(res$differences > 0),
                         if (n_unmatched) sprintf("; %d rows without a match", n_unmatched) else "",
                         if (length(only_new)) paste0("; columns only rebuilt: ", paste(only_new, collapse = ", ")) else "",
                         if (length(only_old)) paste0("; columns only published: ", paste(only_old, collapse = ", ")) else ""))
    if (n_diff) stat_note(paste0(label, ": columns with differences"), res[res$differences > 0, , drop = FALSE])
  }
  attr(res, "summary") <- line
  invisible(res)
}
