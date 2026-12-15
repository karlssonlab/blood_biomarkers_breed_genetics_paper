# figure_scripts

The R scripts that make the figures of the paper (Fig. 1 to Fig. 6; fig. S1 to S5 and S7 to
S13) and the statistics reported in the text, starting from the files in
[`../figure_input_data/`](../figure_input_data/README.md). The main
[`../README.md`](../README.md#scripts) lists every script with its inputs, outputs and the paper
items it makes, and gives the R packages needed.

## How to run

Run every script from this folder:

```
cd figure_scripts
Rscript plot_fig_1_DEMOG.R     # one script
Rscript rerun_all.R            # every out-of-date script, in dependency order
```

Paths are relative to this folder: inputs in `../figure_input_data/`. Figures
(`figures_pdf/`, `figures_png/`, `figures_svg/`), statistics logs (`figures_stats/`), rebuilt
tables (`supp_tables_reproduced/`) and caches (`caches/`) go under `local_dir`: the repository's top
folder, or the folder named by the environment variable `DAP_LOCAL_DIR` (set at the top of
`util.cleaning.R`; see [`../README.md`](../README.md#where-outputs-go)).

`rerun_all.R` runs each script in its own R session and skips scripts that are up to date. A
script is rerun when one of its outputs is missing, when it has no record in `caches/rerun_all/`,
or when its code, a script it sources, a supplementary table it uses or an input file it names
differs from its last run. It stops at the first failure and shows that script's output. Set `dry_run <- TRUE`
at its top to list what is out of date without running anything.

Only `run.STATS_REPORTED_IN_TEXT.R` and `make.table_S3_NHANES.R` need internet access: on their
first run they download the NHANES files into `public_data_not_in_repo/nhanes/` under `local_dir` (see
[`../public_data_not_in_repo/README.md`](../public_data_not_in_repo/README.md)).

## Supplementary tables

The `make.table_*` and `make.data_*` scripts rebuild tables S1, S2, S3, S5 and S7 and data S4,
S5, S6, S9, S10 and S11. Each writes its table to `supp_tables_reproduced/<name>.tsv` (under `local_dir`) and
logs whether it reproduces the published table in `../figure_input_data/DAP_supp_data.rds`.
`rerun_all.R` does not run them; run each with `Rscript <script>`. A comment at the top of each
says which of its columns come from another table, an unreleased script or a published source;
the main [`../README.md`](../README.md#supplementary-tables-rebuilt) has the list.

## Panels not reproduced

Fig. 4F (a pathway diagram) and the breed photographs in Fig. 4G, Fig. 5A and Fig. 6A-B are not
reproduced. Every script runs without them: Fig. 4F is left empty, Fig. 4G and Fig. 6A-B name
the breeds with an empty space for each photo, and Fig. 5A has no photo insets. fig. S6 is not
made by this code.

## caches/

In `local_dir`, not in this folder. Results of slow steps and per-trait result tables, one subfolder per script:
`BLOOD_COAT_SHARE/`, `BREED_EFFECTS_TRAIN_SINGLE/`, `BREED_EXCLUSION_SENSITIVITY/`,
`COX_ANCESTRY_ADJUSTED/`, `fig_1_DEMOG/`, `fig_S12_IGF/`, `table_S3_NHANES/`,
`table_S5_COX_HAZ_W_BREED_ANC/`, and `rerun_all/` (what each script
depended on at its last run). The main [`../README.md`](../README.md#caches) gives the contents of
each, the script that writes and reads it, and when it is reused. Delete a cache file to force a
recompute.
