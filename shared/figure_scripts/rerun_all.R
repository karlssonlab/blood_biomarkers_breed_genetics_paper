# rerun_all.R
# Reruns the scripts that are out of date, in dependency order, each in its own R session.
#
# A script is out of date when one of its outputs is missing, or when any of these has changed
# since it last ran from here:
#   - its own code, or the code of a script it sources (util.cleaning.R, panel scripts);
#   - a supplementary table it uses (the raw_* tables in DAP_supp_data.rds, compared table by
#     table, so a change to one tab does not rerun every script);
#   - an input file it names, as a quoted path or as a shared path variable of util.cleaning.R.
# What each script depended on at its last run is kept in caches/rerun_all/<script>.sig
# (safe to delete: the script then counts as out of date).
#
# Usage: working directory figure_scripts/; set the options below; Rscript rerun_all.R
#   (or source("rerun_all.R")). Stops at the first script that fails.
# Panel scripts (plot_fig_2_panel_*.R, plot_fig_4_panel_*.R) run inside the figure script that
# sources them; they have no step of their own.
# A script's console output is shown only if it fails; stats logs go to ../figures_stats.
# The supplementary tables and data (../figure_input_data/DAP_supp_data.rds) are taken as up to
# date: the scripts that make them are not released with the paper and are not run from here.
# Produces: the outputs of the scripts it runs (figures, caches, stats logs); nothing of its own.
# Reads:  the scripts; the lines name <- "path" of util.cleaning.R; the inputs above.
# Writes: caches/rerun_all/*.sig, and whatever the scripts it runs write (it removes an
#   Rplots.pdf that a script run leaves in figure_scripts/).
# Run after: nothing (needs ../figure_input_data/ and, for run.STATS_REPORTED_IN_TEXT.R,
#   ../public_data_not_in_repo/nhanes/).

# ---- Settings ----

dry_run      <- FALSE   # TRUE: list what is out of date and why; run nothing
mark_current <- FALSE   # TRUE: record every script as up to date without running it
                        #   (use once, when the outputs on disk are known to be current)
big_file_bytes <- 20e6  # files larger than this are compared by size and modification time, not md5

stopifnot("Run from the figure_scripts folder" = file.exists("util.cleaning.R"))

# Where outputs and caches go: as in util.cleaning.R
local_dir  <- Sys.getenv("DAP_LOCAL_DIR")
if (!nzchar(local_dir)) local_dir <- ".."   # not set (or empty): the repository's top folder
cache_root <- file.path(local_dir, "caches")

# Shared paths of util.cleaning.R (lines of the form name <- "path")
util_paths <- local({
  txt <- readLines("util.cleaning.R", warn = FALSE)
  m <- regmatches(txt, regexec('^([A-Za-z_.][A-Za-z0-9_.]*)\\s*<-\\s*"([^"]+)"', txt))
  m <- m[lengths(m) == 3]
  # and lines of the form name <- file.path(cache_root, "a", "b"): caches, under local_dir
  m2 <- regmatches(txt, regexec('^([A-Za-z_.][A-Za-z0-9_.]*)\\s*<-\\s*file\\.path\\(cache_root, ([^)]*)\\)', txt))
  m2 <- m2[lengths(m2) == 3]
  p2 <- vapply(m2, function(x) do.call(file.path, c(list(cache_root), as.list(trimws(gsub('"', "", strsplit(x[3], ",")[[1]]))))), "")
  c(setNames(vapply(m, `[`, "", 3), vapply(m, `[`, "", 2)), setNames(p2, vapply(m2, `[`, "", 2)))
})
supp_rds <- util_paths[["supp_data_rds"]]
sig_dir  <- file.path(cache_root, "rerun_all")   # one .sig file per script: what it depended on at its last run
dir.create(sig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Steps, in the order they run ----
# makes: outputs that must exist. needs: inputs the script reads through a variable
# (inputs written as a quoted path in the script are found automatically).
step   <- function(script, makes = character(), needs = character())
  list(script = script, makes = makes, needs = needs)
fig    <- function(...) file.path(file.path(local_dir, "figures_pdf"), paste0(c(...), ".pdf"))
log_of <- function(name) file.path(file.path(local_dir, "figures_stats"), paste0(name, ".stats.txt"))
cache  <- function(dir, ...) file.path(cache_root, dir, c(...))

steps <- list(
  # analyses that figures and the text read from caches
  step("run.COX_ANCESTRY_ADJUSTED.R",
       makes = cache("COX_ANCESTRY_ADJUSTED", "cox_ancestry_all_traits.tsv", "cox_ancestry_models.tsv",
                     "cox_noweight.tsv", "cox_weight_ancestry.tsv")),
  step("run.BLOOD_COAT_SHARE.R",              makes = cache("BLOOD_COAT_SHARE", "coat_share_results.tsv")),
  step("run.BREED_EFFECTS_TRAIN_SINGLE.R",
       makes = cache("BREED_EFFECTS_TRAIN_SINGLE", "breed_effects_train_single.tsv",
                     "breed_effects_train_single_binned.tsv", "breed_effects_train_single_ratio.tsv")),
  step("run.BREED_EXCLUSION_SENSITIVITY.R",   makes = cache("BREED_EXCLUSION_SENSITIVITY", "refits.tsv")),
  step("run.BREED_PREDICTOR_RELIABILITY.R",   makes = log_of("run.BREED_PREDICTOR_RELIABILITY")),
  # statistics reported in the text and in no supplementary table
  step("run.STATS_REPORTED_IN_TEXT.R",        makes = log_of("run.STATS_REPORTED_IN_TEXT"),
       needs = file.path(local_dir, "public_data_not_in_repo", "nhanes")),
  # figures
  step("plot_fig_1_DEMOG.R",                  makes = fig("fig_1_DEMOG")),
  step("plot_fig_2_HER_GWAS.R",               makes = fig("fig_2_HER_GWAS")),
  step("plot_fig_3_ANOVA_BREED.R",            makes = fig("fig_3_ANOVA_BREED")),
  step("plot_fig_4_FUR.R",                    makes = fig("fig_4_FUR")),
  step("plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R",
       makes = fig("fig_5_BREED_SCORE_MORTALITY", "fig_S10_COX_HUMAN_AND_ANCESTRY")),
  step("plot_fig_6_GLOB_POT.R",               makes = fig("fig_6_GLOB_POT")),
  step("plot_fig_S1_DATASETS.R",              makes = fig("fig_S1_DATASETS")),
  step("plot_fig_S2_BREEDS.R",                makes = fig("fig_S2_BREEDS")),
  step("plot_fig_S3_TRAIT_QC.R",              makes = fig("fig_S3_TRAIT_QC")),
  step("plot_fig_S4_REF_RANGES.R",            makes = fig("fig_S4_REF_RANGES")),
  step("plot_fig_S5_TOP_HER.R",               makes = fig("fig_S5_TOP_HER")),
  step("plot_fig_S7_ALBUMIN.R",               makes = fig("fig_S7_ALBUMIN")),
  step("plot_fig_S8_BREED_SCORE_EFFECTS.R",   makes = fig("fig_S8_BREED_SCORE_EFFECTS")),
  step("plot_fig_S9_BRACHY.R",                makes = fig("fig_S9_BRACHY")),
  step("plot_fig_S11_KM.R",                   makes = fig("fig_S11_KM")),
  step("plot_fig_S12_IGF.R",                  makes = fig("fig_S12_IGF")),
  step("plot_fig_S13_NUM_BREEDS.R",           makes = fig("fig_S13_NUM_BREEDS"))
)

# ---- What a script depends on ----
read_text <- function(f) paste(readLines(f, warn = FALSE), collapse = "\n")
named <- function(prefix, x, values) if (length(x)) setNames(as.character(values), paste0(prefix, x)) else character(0)

# scripts a script sources, directly or through another script: source("name.R")
sourced_by <- function(script, seen = character()) {
  txt <- read_text(script)
  hit <- regmatches(txt, gregexpr('source\\(\\s*"[^"]+\\.R"', txt))[[1]]
  s   <- unique(sub('"$', "", sub('^source\\(\\s*"', "", hit)))
  s   <- setdiff(s[file.exists(s)], c(seen, script))
  for (x in s) s <- union(s, sourced_by(x, c(seen, script, s)))
  s
}

# content of a file (md5), a file over 20 MB (size and modification time) or a folder (all its files)
fingerprint <- function(f) {
  if (dir.exists(f)) {
    ff <- sort(list.files(f, recursive = TRUE, full.names = TRUE))
    return(rlang::hash(vapply(ff, fingerprint, character(1))))
  }
  if (!file.exists(f)) return("missing")
  info <- file.info(f)
  if (info$size > big_file_bytes) paste(info$size, format(info$mtime, "%Y-%m-%d %H:%M:%S")) else unname(tools::md5sum(f))
}

# files named in the code as a quoted path (figures and stats logs are outputs, so left out)
literal_files <- function(txt) {
  s <- unique(regmatches(txt, gregexpr('"[^"\n]+"', txt))[[1]])
  s <- gsub('^"|"$', "", s)
  s <- s[grepl("/", s, fixed = TRUE) & !grepl("^https?:", s) & nchar(s) < 300 &
           !grepl("^\\.\\./figures_(pdf|png|svg|stats)", s)]
  s[file.exists(s) & !dir.exists(s)]
}

# shared util.cleaning.R paths that the code names by variable (files and folders that exist)
util_files <- function(txt) {
  used <- util_paths[vapply(names(util_paths), function(v) grepl(paste0("\\b", v, "\\b"), txt), logical(1))]
  used <- unname(used[!grepl("^https?:", used)])
  if (grepl("load_ldat_rds(", txt, fixed = TRUE)) used <- union(used, util_paths[["ldat_rds"]])
  used[file.exists(used)]
}

# supplementary tables named in the code
tables_used <- function(txt) sort(unique(regmatches(txt, gregexpr("raw_S[0-9]+_[A-Za-z0-9_]+", txt))[[1]]))

# one hash per supplementary table; reread only when the RDS file has changed
supp <- new.env()
load_supp <- function() {
  md5 <- unname(tools::md5sum(supp_rds))
  if (!identical(supp$md5, md5)) {
    dat <- readRDS(supp_rds)
    supp$hash <- vapply(dat, rlang::hash, character(1))
    supp$md5  <- md5
  }
}

signature <- function(st) {
  load_supp()
  code  <- c(st$script, sourced_by(st$script))
  txt   <- paste(vapply(code, read_text, character(1)), collapse = "\n")
  own   <- paste(vapply(setdiff(code, "util.cleaning.R"), read_text, character(1)), collapse = "\n")
  tabs  <- tables_used(txt)
  files <- setdiff(unique(c(st$needs, literal_files(own), util_files(own))), c(st$makes, supp_rds))
  tab_hash <- supp$hash[tabs]; tab_hash[is.na(tab_hash)] <- "absent"
  sig <- c(named("code: ",  code,  vapply(code,  fingerprint, character(1))),
           named("table: ", tabs,  tab_hash),
           named("input: ", files, vapply(files, fingerprint, character(1))))
  sig[order(names(sig))]
}

sig_file  <- function(st) file.path(sig_dir, paste0(st$script, ".sig"))
write_sig <- function(st, sig)
  write.table(data.frame(names(sig), unname(sig)), sig_file(st), sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
read_sig <- function(st) {
  f <- sig_file(st)
  if (!file.exists(f)) return(NULL)
  x <- read.delim(f, header = FALSE, quote = "", colClasses = "character")
  setNames(x[[2]], x[[1]])
}

# NA if the script is up to date, otherwise the reason it is not
why_stale <- function(st, sig) {
  gone <- st$makes[!file.exists(st$makes)]
  if (length(gone)) return(paste("output missing:", paste(basename(gone), collapse = ", ")))
  old <- read_sig(st)
  if (is.null(old)) return("no record of a run from rerun_all")
  keys    <- union(names(old), names(sig))
  changed <- keys[is.na(old[keys]) | is.na(sig[keys]) | old[keys] != sig[keys]]
  if (!length(changed)) return(NA_character_)
  what <- sub("^(code|table|input): ", "", changed)
  paste0("changed: ", paste(head(what, 4), collapse = ", "),
         if (length(what) > 4) sprintf(" and %d more", length(what) - 4) else "")
}

# ---- Run one script in its own R session ----
run_script <- function(script) {
  out <- tempfile(fileext = ".txt")
  had_rplots <- file.exists("Rplots.pdf")
  t0 <- Sys.time()
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(script), stdout = out, stderr = out)
  if (!had_rplots && file.exists("Rplots.pdf")) file.remove("Rplots.pdf")   # left by print() of a plot in Rscript
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  if (status != 0) {
    cat(tail(readLines(out, warn = FALSE), 40), sep = "\n")
    stop(script, " failed after ", round(mins, 1), " min (the end of its output is above). ",
         "Nothing after it was run.", call. = FALSE)
  }
  mins
}

# ---- Main loop ----
n_run <- 0; not_run <- character()
for (st in steps) {
  if (!file.exists(st$script)) stop("Script not found: ", st$script, call. = FALSE)
  sig <- signature(st)
  if (mark_current) {
    if (all(file.exists(st$makes))) { write_sig(st, sig); message("  recorded     ", st$script) }
    else message("  NOT recorded ", st$script, " (an output is missing)")
    next
  }
  why <- why_stale(st, sig)
  if (is.na(why)) { message("  up to date   ", st$script); next }
  if (dry_run) { message("  would run    ", st$script, "  [", why, "]"); not_run <- c(not_run, st$script); next }
  message("  running      ", st$script, "  [", why, "]")
  mins <- run_script(st$script)
  write_sig(st, signature(st))   # recorded after the run: the script may have written a cache it also reads
  n_run <- n_run + 1
  message(sprintf("               done in %.1f min", mins))
}
message(if (mark_current) "All scripts with their outputs on disk are now recorded as up to date."
        else sprintf("%d script(s) run; %d out of date and not run%s.", n_run, length(not_run),
                     if (dry_run) " (dry run; scripts that read their results may follow once they have run)" else ""))
