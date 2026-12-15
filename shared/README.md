# Dog Aging Project GWAS: analysis and figure code

## Overview

This code reproduces the figures of the paper (Fig. 1 to Fig. 6; fig. S1 to S5 and S7 to S13)
and the statistics reported in the main text, Materials and Methods, Supplementary Methods and
Supplementary Text. Each script writes its figure as PDF, PNG and SVG, keeps the results of slow
steps in a cache, and writes a statistics log of every number it reports.

The scripts start from the supplementary tables and data of the paper (tables S1 to S7, data S1
to S16), provided as one R file, and from per-dog data files from Harvard Dataverse. The only
files downloaded on the first run are public NHANES files (see [Inputs](#inputs)).

The `make.table_*` and `make.data_*` scripts rebuild eleven of the supplementary tables and data
(tables S1, S2, S3, S5 and S7; data S4, S5, S6, S9, S10 and S11) and check each against the
published version (see [Supplementary tables rebuilt](#supplementary-tables-rebuilt)).

fig. S6 is not made by this code. Fig. 4F (a pathway diagram) and the breed photographs in
Fig. 4G, Fig. 5A and Fig. 6A-B are not reproduced (see
[Panels not reproduced](#panels-not-reproduced)).

## Folder layout

All paths are relative to this folder. The repository holds the code and its input data:

| Folder | Contents |
|---|---|
| `figure_scripts/` | The R scripts and `rerun_all.R` ([README](figure_scripts/README.md)). Every script runs from this folder. |
| `figure_input_data/` | Input data: the supplementary tables and data, the Dataverse files, the GWAS points of Fig. 2D-E, the human GWAS comparison files and a published table ([README](figure_input_data/README.md)). |
| `public_data_not_in_repo/` | Only its [README](public_data_not_in_repo/README.md): the public NHANES files are downloaded here on the first run and are not redistributed. |

The scripts create the rest when they run, in this folder unless you choose another (see
[Where outputs go](#where-outputs-go)); none of it is in the repository:

| Folder | Contents |
|---|---|
| `figures_pdf/`, `figures_png/`, `figures_svg/` | Each figure as PDF, PNG (300 dpi) and SVG. |
| `figures_stats/` | The statistics log (`<script>.stats.txt`) and test table (`<script>.tests.tsv`) of each script (see [Outputs](#outputs)). |
| `supp_tables_reproduced/` | The supplementary tables and data rebuilt by the `make.*` scripts, one `.tsv` each (see [Supplementary tables rebuilt](#supplementary-tables-rebuilt)). |
| `caches/` | Results of slow steps and per-trait result tables, one subfolder per script (see [Caches](#caches)). |
| `public_data_not_in_repo/nhanes/` | The NHANES downloads. |

### Where outputs go

Outputs, caches and downloads go under `local_dir`, set at the top of `figure_scripts/util.cleaning.R`:
this folder by default, or the folder named by the environment variable `DAP_LOCAL_DIR` (for
example, a line `DAP_LOCAL_DIR=/path/to/outputs` in `~/.Renviron`), to keep them apart from the
code. Paths below such as `figures_pdf/` and `caches/` are relative to `local_dir`. The breed
photographs, which are not distributed, are looked for in
`local_dir/images_used_to_make_figures_do_not_share/` (see
[Panels not reproduced](#panels-not-reproduced)).

## Inputs

| Input | Contents | Source | Read by |
|---|---|---|---|
| `figure_input_data/DAP_supp_data.rds` | Tables S1 to S7 and data S1 to S16, one R table each; the trait list of data S2 with categories and labels; the per-SNP colocalization results of Fig. 4A-C (see [its README](figure_input_data/README.md)). | Supplementary tables and data of the paper. | Every analysis and figure script |
| `figure_input_data/DAP_gwas_input_data.rds` | Per-dog GWAS inputs: survey phenotypes, clinical analytes, plasma metabolites, their covariates and sex; canFam4 gene positions. | Harvard Dataverse | `run.BLOOD_COAT_SHARE.R`, `run.BREED_EFFECTS_TRAIN_SINGLE.R`, `plot_fig_S9_BRACHY.R` |
| `figure_input_data/longitudinal_ldat.rds` | Counting-process survival tables of the dogs in the mortality analyses: one row per dog and blood-draw interval, with trait values and covariates. | Harvard Dataverse | `run.COX_ANCESTRY_ADJUSTED.R`, `run.STATS_REPORTED_IN_TEXT.R`, `plot_fig_6_GLOB_POT.R`, `plot_fig_S4_REF_RANGES.R`, `plot_fig_S11_KM.R`, `plot_fig_S12_IGF.R` |
| `figure_input_data/gwas_results/` | SNP points of the threonine and cystathionine GWAS plotted in Fig. 2D-E. | Extracted from the GCTA `.mlma` results of the GWAS with `manhattan_points()` (`figure_scripts/plot_fig_2_panel_MANHATTAN.R`). | `plot_fig_2_HER_GWAS.R` |
| `figure_input_data/human_gwas_overlap/` | `S_GWAS_RAW_OVERLAP.tsv`: dog GWAS regions of the blood traits, whether each lifts over to hg38, and the GWAS Catalog associations it overlaps; `S_TRAIT_MATCH.tsv`: match scores (1 = same measure to 5 = no clear relationship) between dog traits and human GWAS Catalog traits, with the model-written rationale for each score. | Made by the human GWAS comparison scripts, which are not released (GWAS Catalog, liftOver, bedtools; trait match scores from the OpenAI API). | `make.data_S4_GWAS_OVERLAP.R` |
| `figure_input_data/published_tables/fleming2011_table2_PP.tsv` | Proportional mortality by pathophysiological process for 82 breeds. | Table 2 of Fleming JM, Creevy KE, Promislow DEL (2011), J Vet Intern Med 25:187-198. | `run.BREED_EXCLUSION_SENSITIVITY.R` |
| `public_data_not_in_repo/nhanes/` | NHANES demographics, complete blood count, standard biochemistry profile, body measures and smoking tables of the continuous cycles 1999-2000 to 2017-2018 (50 tables), and the NCHS 2019 public-use linked mortality files of the same cycles (10 files). | CDC (NHANES, read with nhanesA) and NCHS. **Downloaded on the first run** of `run.STATS_REPORTED_IN_TEXT.R` or `make.table_S3_NHANES.R`. | `run.STATS_REPORTED_IN_TEXT.R`, `make.table_S3_NHANES.R` |

Download sources and checksums are in
[`public_data_not_in_repo/README.md`](public_data_not_in_repo/README.md).

## Requirements

- **R** 4.5.3, on macOS or Linux, with cairo support (`capabilities("cairo")`; the PDFs are
  written with `cairo_pdf`). `run.STATS_REPORTED_IN_TEXT.R` fits the NHANES models in parallel
  with forked processes (`parallel::mclapply`), as does `make.table_S3_NHANES.R`; on Windows set
  `n_cores <- 1` in their settings.
- **R packages** loaded with `library()` or called with `pkg::`: tidyverse, cowplot, ggpubr,
  ggrepel, scales, broom, rlang, survival, survey, nhanesA, lme4, emmeans, rstatix, metafor,
  diptest, magick, ggtext. Base R packages used: stats, graphics, grid, parallel, tools.
- **Optional R packages** (every script runs without them):

  | Package | Used for | Without it |
  |---|---|---|
  | svglite | SVG copies of the figures | No files are written to `figures_svg/`. |
  | ggrastr | SNP points of the Manhattan plots (Fig. 2D-E) drawn as an embedded bitmap | The points are drawn as vectors; the PDF and SVG of Fig. 2 are larger. |
  | lmerTest | `lmer()` fits of Fig. 2 and Fig. 3 logged with lmerTest's tests | `lmer()` from lme4 is used and logged. |

- **External tools:** none. magick includes ImageMagick in its CRAN binaries for macOS and
  Windows; on Linux it needs the ImageMagick (Magick++) system library.
- **API keys:** none.
- **Internet access** only on the first run of `run.STATS_REPORTED_IN_TEXT.R` or
  `make.table_S3_NHANES.R` (NHANES downloads). Every other script runs offline.

Tested with tidyverse 2.0.0, cowplot 1.2.0, ggpubr 0.6.3, ggrepel 0.9.8, scales 1.4.0, broom
1.0.13, rlang 1.3.0, survival 3.8.6, survey 4.5, nhanesA 1.4.1, lme4 2.1.0, lmerTest 3.2.1,
emmeans 2.0.3, rstatix 0.7.3, metafor 5.2.1, diptest 0.77.2, magick 2.9.1, ggtext 0.2.0, svglite
2.2.2 and ggrastr 1.0.3.

## How to run

Run each script from `figure_scripts/` with Rscript. Paths in the scripts are relative to that
folder.

```
cd figure_scripts
Rscript plot_fig_1_DEMOG.R     # one script
Rscript rerun_all.R            # every out-of-date script, in dependency order
```

`rerun_all.R` runs each script in its own R session, in the order of the
[script table](#scripts), and skips scripts that are up to date. A script is rerun when one of
its outputs is missing, when it has no record in `caches/rerun_all/`, or when its
code, a script it sources, a supplementary table it uses (compared table by table) or an input
file it names differs from its last run. It shows a script's console output only if the script fails, and stops
at the first failure. Settings at the top of `rerun_all.R`:

| Setting | Default | Effect |
|---|---|---|
| `dry_run` | `FALSE` | `TRUE`: list the out-of-date scripts and why; run nothing. |
| `mark_current` | `FALSE` | `TRUE`: record every script whose outputs exist as up to date, without running it. |
| `big_file_bytes` | `20e6` | Input files larger than this are compared by size and modification time instead of MD5. |

Panel scripts (`plot_fig_2_panel_MANHATTAN.R`, `plot_fig_4_panel_*.R`) run inside the figure
script that sources them and have no step of their own.

Each script's settings (switches, permutation counts, cutoffs, seeds) are at its top, under
`# ---- Settings ----`. Each script's header lists what it produces, reads and writes, and what
it must run after.

Slow steps:

| Script | Slow part |
|---|---|
| `plot_fig_1_DEMOG.R` | Dip-test P values by simulation (100,000 replicates); cached. |
| `plot_fig_2_HER_GWAS.R`, `plot_fig_S2_BREEDS.R` | 100,000 permutations per test; not cached. |
| `run.BLOOD_COAT_SHARE.R` | 10,000 permutations per blood trait; about 1 minute. |
| `run.BREED_EFFECTS_TRAIN_SINGLE.R` | Ridge fits per trait and 1,000 bootstrap resamples, for the main analysis and each sensitivity analysis; cached. |
| `run.BREED_EXCLUSION_SENSITIVITY.R` | 3,000 null breed sets per breed set and null type; cached. |
| `plot_fig_S12_IGF.R` | 2,000 breed-label permutations; cached. |
| `run.STATS_REPORTED_IN_TEXT.R` | NHANES downloads (first run) and survey-weighted Cox models. |
| `make.table_S1_SIZE_PRED.R` | 100,000 Freedman-Lane permutations per set and 10,000 bootstrap replicates; about 1.5 minutes. |
| `make.table_S3_NHANES.R` | NHANES downloads (first run) and survey-weighted Cox models; cached. |

## Scripts

One row per script in `figure_scripts/`, in the order `rerun_all.R` runs them, followed by the
panel scripts and helpers. Abbreviations: **supp** = `figure_input_data/DAP_supp_data.rds` (the
tables and data items used are in brackets); **gwas input** =
`figure_input_data/DAP_gwas_input_data.rds`; **ldat** = `figure_input_data/longitudinal_ldat.rds`;
**figure** `<name>` = `figures_pdf/<name>.pdf`, `figures_png/<name>.png` and
`figures_svg/<name>.svg`; **stats** = `figures_stats/<script>.stats.txt`; **tests** =
`figures_stats/<script>.tests.tsv`; **caches/** = `caches/` (under `local_dir`).

| Script | What it does | Inputs | Outputs | Paper items |
|---|---|---|---|---|
| `run.COX_ANCESTRY_ADJUSTED.R` | Time-dependent Cox mortality models of every data S10 trait without and with two breed-ancestry covariates (ancestry-predicted trait level and ancestry-predicted lifespan); models without the dog's own weight; body weight and mortality with ancestry held fixed. | supp (data S2, S8, S10, S11, S12, S14, S15); ldat | caches/`COX_ANCESTRY_ADJUSTED/`; stats; tests | fig. S10B-C (through the cache); the ancestry-adjusted hazard ratios of table S5 and data S10; main text; Supplementary Text |
| `run.BLOOD_COAT_SHARE.R` | Share of each blood trait's breed effect accounted for by breed coat type (furnishings and fur length), with breed-level permutation tests. | supp (data S2, S12, S14); gwas input | caches/`BLOOD_COAT_SHARE/coat_share_results.tsv`. No stats log: its results are logged by `plot_fig_4_FUR.R`. | Fig. 4E; main text; Supplementary Methods |
| `run.BREED_EFFECTS_TRAIN_SINGLE.R` | Breed effects learned in single-breed dogs (ridge regression on ancestry) and tested in mixed-breed dogs; sensitivity analyses (stricter assigned ancestry, minimum dogs per breed, no weight covariate). | supp (data S2, S5, S8, S9, S14, S15); gwas input | caches/`BREED_EFFECTS_TRAIN_SINGLE/`; stats | Fig. 5C (through the cache); main text; Materials and Methods |
| `run.BREED_EXCLUSION_SENSITIVITY.R` | Refits the data S9 model (Breed Trait Score ~ breed weight + breed lifespan) without brachycephalic breeds and without breeds at high risk of death from one cause, against random and matched exclusions of other breeds. | supp (data S2, S8, S9, S12); `figure_input_data/published_tables/fleming2011_table2_PP.tsv` | caches/`BREED_EXCLUSION_SENSITIVITY/`; stats; tests | fig. S9E-F (through the cache) |
| `run.BREED_PREDICTOR_RELIABILITY.R` | Reliability of breed weight and breed lifespan, and errors-in-variables refits of the data S9 model. | supp (data S8, S9, S12) | stats; tests | Main text; Supplementary Text |
| `run.STATS_REPORTED_IN_TEXT.R` | Results reported only in the text: correlation across blood traits of breed-level effects with mortality hazard ratios; NHANES sensitivity analyses of the human hazard ratios of table S3; timing of blood draws. | supp (data S11; table S3); caches/`COX_ANCESTRY_ADJUSTED/` (`cox_noweight.tsv`, `cox_ancestry_all_traits.tsv`); ldat; `public_data_not_in_repo/nhanes/` (downloaded if missing) | stats; tests; the NHANES files in `public_data_not_in_repo/nhanes/` | Main text; Supplementary Text |
| `plot_fig_1_DEMOG.R` | Age, weight and ancestry complexity of the cohort; weight of single-breed dogs and complex mixes by breed size group; Hartigan's dip test. | supp (data S12, S14, S15; table S1) | figure `fig_1_DEMOG`; caches/`fig_1_DEMOG/dip_test_results.tsv`; stats; tests | Fig. 1A-E; main text |
| `plot_fig_2_HER_GWAS.R` | Heritability by trait category, GWAS regions by trait category, overlap of dog GWAS regions with human GWAS associations, Manhattan plots of threonine and cystathionine; heritability and GWAS numbers of the main text. Sources `plot_fig_2_panel_MANHATTAN.R`. | supp (data S2, S3, S4); `figure_input_data/gwas_results/` | figure `fig_2_HER_GWAS`; stats; tests | Fig. 2A-E; main text |
| `plot_fig_3_ANOVA_BREED.R` | Variance in blood traits explained by breed, age, sex and weight; comparisons with heritability and with human mortality hazard ratios. | supp (data S2, S5; tables S3, S6) | figure `fig_3_ANOVA_BREED`; stats; tests | Fig. 3A-F; main text |
| `plot_fig_4_FUR.R` | Fur type and cystathionine: draws panel D, sources the three `plot_fig_4_panel_*.R` scripts and assembles the figure. | supp (data S14; table S4; and those of the panel scripts); caches/`BLOOD_COAT_SHARE/coat_share_results.tsv` | figure `fig_4_FUR`; stats (with panel E); tests | Fig. 4A-G (Fig. 4F not reproduced); main text; Supplementary Methods |
| `plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R` | Breed Trait Scores against breed weight and breed lifespan; breed effects in mixed-breed dogs; mortality hazard ratios in dogs and humans; combined z scores. fig. S10: every trait associated with mortality labelled; hazard ratios with ancestry adjustment; breed lifespan and breed weight z scores. | supp (data S2, S8 to S12; table S3); caches/`BREED_EFFECTS_TRAIN_SINGLE/` (`breed_effects_train_single_binned.tsv`, `breed_effects_train_single_slopes.tsv`); caches/`COX_ANCESTRY_ADJUSTED/` (`cox_ancestry_all_traits.tsv`, `cox_noweight.tsv`) | figures `fig_5_BREED_SCORE_MORTALITY` and `fig_S10_COX_HUMAN_AND_ANCESTRY`; stats; tests | Fig. 5A-F; fig. S10A-C |
| `plot_fig_6_GLOB_POT.R` | Globulins and potassium: Breed Trait Score against breed lifespan; Kaplan-Meier survival by risk group and recruitment age. Sources `util.make_breed_image.R`. | supp (data S2, S8, S9, S11, S12); ldat | figure `fig_6_GLOB_POT`; stats; tests | Fig. 6A-D |
| `plot_fig_S1_DATASETS.R` | Sequenced dogs compared with all enrolled dogs; cause of death; single-breed compared with mixed-breed dogs. | supp (data S13, S14) | figure `fig_S1_DATASETS`; stats; tests | fig. S1A-D |
| `plot_fig_S2_BREEDS.R` | Breed composition of the sequenced dogs; Dog Aging Project compared with Darwin's Ark; measured weight against weight predicted from breed ancestry. | supp (data S12, S14, S15; table S1) | figure `fig_S2_BREEDS`; stats; tests | fig. S2A-D |
| `plot_fig_S3_TRAIT_QC.R` | Reasons survey questions were excluded; clinical analytes against laboratory reference intervals and the healthy range of the Mars Petcare Biobank cohort. | supp (data S1, S6) | figure `fig_S3_TRAIT_QC`; stats; tests | fig. S3A-D |
| `plot_fig_S4_REF_RANGES.R` | Each clinical analyte at the first blood draw and, in dogs that died, at the last, against the testing laboratory's interval and the healthy range. | supp (data S6); ldat | figure `fig_S4_REF_RANGES`; stats | fig. S4; Supplementary Text |
| `plot_fig_S5_TOP_HER.R` | The most heritable traits, single-component and LD-stratified GREML estimates. | supp (data S2) | figure `fig_S5_TOP_HER`; stats | fig. S5 |
| `plot_fig_S7_ALBUMIN.R` | Correlations among the nine blood traits with a genome-wide significant association at the ALB locus; span, genes and P values of the chromosome 13 locus. | supp (data S2, S3; table S7) | figure `fig_S7_ALBUMIN`; stats | fig. S7; main text |
| `plot_fig_S8_BREED_SCORE_EFFECTS.R` | Amylase against AMY2B copy number; succinate against breed lifespan; effects of breed lifespan, breed weight and mortality for each trait. | supp (data S2, S8 to S12) | figure `fig_S8_BREED_SCORE_EFFECTS`; stats; tests | fig. S8A-C; main text |
| `plot_fig_S9_BRACHY.R` | Brachycephalic breeds and the associations of blood traits with breed lifespan; brachycephalic ancestry in individual dogs. | supp (data S2, S8, S9, S12, S14, S15); caches/`BREED_EXCLUSION_SENSITIVITY/`; gwas input | figure `fig_S9_BRACHY`; stats; tests | fig. S9A-F; Supplementary Text |
| `plot_fig_S11_KM.R` | Kaplan-Meier survival for the blood traits associated with mortality: dogs in the risk quartile against all others. | supp (data S2, S10, S11); ldat | figure `fig_S11_KM`; stats | fig. S11 |
| `plot_fig_S12_IGF.R` | GH/IGF-1-related plasma metabolites compared with the other metabolites, for breed weight, breed lifespan, mortality and the combined score. | supp (data S2, S8, S10, S11, S12; table S6); ldat | figure `fig_S12_IGF`; caches/`fig_S12_IGF/perm_z.rds`; stats; tests | fig. S12A-B |
| `plot_fig_S13_NUM_BREEDS.R` | Number of breeds needed to cover the ancestry of the dogs. | supp (data S8, S14, S15) | figure `fig_S13_NUM_BREEDS`; stats | fig. S13 |
| `plot_fig_2_panel_MANHATTAN.R` | `manhattan_panel()`: the Manhattan plot of one trait. `manhattan_points()` extracts the plotted points from a GCTA `.mlma` file. Sourced by `plot_fig_2_HER_GWAS.R`. | `figure_input_data/gwas_results/*.manhattan_points.rds` (or an `.mlma` file) | Nothing from the provided inputs; `<mlma>.manhattan_points.rds` next to an `.mlma` file it is given | Fig. 2D-E |
| `plot_fig_4_panel_GWAS.R` | Regional association plots of cystathionine at RSPO2 and FGF5; SNP-by-SNP colocalization with Darwin's Ark fur length and fur texture. Sourced by `plot_fig_4_FUR.R`. | supp (colocalization results) | stats | Fig. 4A-C |
| `plot_fig_4_panel_COAT_SHARE.R` | Blood traits for which coat type explains a significant share of the breed effect. Sourced by `plot_fig_4_FUR.R`; runs `run.BLOOD_COAT_SHARE.R` if its cache is missing. | caches/`BLOOD_COAT_SHARE/coat_share_results.tsv`; supp (data S2 labels) | Entries in `plot_fig_4_FUR.stats.txt` | Fig. 4E; main text |
| `plot_fig_4_panel_BREED_SCORE.R` | Cystathionine Breed Trait Scores by breed fur type, with Kruskal-Wallis tests. Sourced by `plot_fig_4_FUR.R`; sources `util.make_breed_image.R`. | supp (data S2, S8, S12) | stats; tests | Fig. 4G |
| `util.cleaning.R` | Sourced by every script: loads packages; shared paths; figure sizes and `save_sci_figure()`; number formatting; breed-name cleaning; per-dog breed ancestry; `load_ldat_rds()`; the stats log and test wrappers; NHANES downloads (`get_nhanes()`, `get_mort()`). | Files named by the calling script | The calling script's figures, stats and tests | All |
| `util.make_breed_image.R` | Lays out the rows of breed images under Fig. 4G and Fig. 6A-B. Without the breed photographs it shows the breed names with an empty space for each photo. | supp (data S12) | Nothing without the photographs | Fig. 4G, Fig. 6A-B |
| `rerun_all.R` | Reruns out-of-date scripts in dependency order (see [How to run](#how-to-run)). | The scripts and their inputs | caches/`rerun_all/<script>.sig` | All of the above |

## Supplementary tables rebuilt

The eleven `make.*` scripts in `figure_scripts/` rebuild supplementary tables and data. Each
writes its table to `supp_tables_reproduced/<name>.tsv` and compares it with the published table
in `figure_input_data/DAP_supp_data.rds`: the result ("reproduces the published table", or the
columns that differ) is in its stats log. They read the other supplementary tables they need
from `DAP_supp_data.rds`, not from each other's outputs, so they can run in any order after the
`run.*` scripts whose caches they read. `rerun_all.R` does not run them: run each with
`Rscript <script>` from `figure_scripts/`.

Some of these tables were partly made outside this code. Each script says so at its top:

| Script | Paper item | Made here | Taken from elsewhere |
|---|---|---|---|
| `make.table_S1_SIZE_PRED.R` | table S1 | Every column | Data S12, S14, S15 (inputs) |
| `make.table_S2_SAMPLE_SIZES.R` | table S2 | Every column | Counts from tables S1, S4 and data S5, S6, S8-S10 and from three caches; the Darwin's Ark sample sizes are typed in the script |
| `make.table_S3_NHANES.R` | table S3 | Every NHANES column | NHANES and NCHS public data (downloaded); clinical analyte list and labels from data S2 |
| `make.table_S5_COX_HAZ_W_BREED_ANC.R` | table S5 | The sensitivity models (`in_figS10` = FALSE) | The `in_figS10` = TRUE rows, copied from caches/`COX_ANCESTRY_ADJUSTED/` (`run.COX_ANCESTRY_ADJUSTED.R`) |
| `make.table_S7_ALB.R` | table S7 | Every value | Per-dog blood traits (gwas input); labels from data S2 |
| `make.data_S4_GWAS_OVERLAP.R` | data S4 | Every column | `figure_input_data/human_gwas_overlap/` (made by unreleased scripts; see [Inputs](#inputs)) |
| `make.data_S5_EFFECT_SIZES.R` | data S5 | Only `epsilon_sq` and `omega_sq` | The ANOVA columns of data S5, which are not made by this code |
| `make.data_S6_REF_RANGES.R` | data S6 | Every count of our dogs | Analyte labels, units, the testing laboratory's reference intervals and the transformation, from the published data S6; the Mars Petcare Biobank values, typed in from Alexander et al. 2026 (BMC Vet Res 22:252), Table 3 |
| `make.data_S9_TRAIT_SCORE_LIFESPAN.R` | data S9 | Every column | Data S8 and S12 (inputs) |
| `make.data_S10_COX_ANCESTRY_COLUMNS.R` | data S10 | Only the eight ancestry-model columns | The other columns of data S10 (Cox models in all dogs; human cohort columns), which are not made by this code |
| `make.data_S11_COMBINED.R` | data S11 | Every column | Data S2, S9 and S10 (inputs) |

| Script | Inputs | Outputs |
|---|---|---|
| `make.table_S1_SIZE_PRED.R` | supp (data S12, S14, S15; table S1) | `supp_tables_reproduced/table_S1_SIZE_PRED.tsv`; stats |
| `make.table_S2_SAMPLE_SIZES.R` | supp (data S2, S5, S6, S8-S10, S13-S15; tables S1, S2, S4); gwas input; ldat; caches/`BLOOD_COAT_SHARE/`, caches/`COX_ANCESTRY_ADJUSTED/cox_weight_ancestry.tsv`, caches/`BREED_EFFECTS_TRAIN_SINGLE/breed_effects_train_single.tsv` | `supp_tables_reproduced/table_S2_SAMPLE_SIZES.tsv`; stats |
| `make.table_S3_NHANES.R` | supp (data S2; table S3); `public_data_not_in_repo/nhanes/` (downloaded if missing) | `supp_tables_reproduced/table_S3_NHANES.tsv`; caches/`table_S3_NHANES/`; stats |
| `make.table_S5_COX_HAZ_W_BREED_ANC.R` | supp (data S2, S6, S10-S12, S14, S15; table S5); ldat; caches/`COX_ANCESTRY_ADJUSTED/cox_ancestry_models.tsv` | `supp_tables_reproduced/table_S5_COX_HAZ_W_BREED_ANC.tsv`; caches/`table_S5_COX_HAZ_W_BREED_ANC/`; stats; tests |
| `make.table_S7_ALB.R` | supp (data S2; table S7); gwas input | `supp_tables_reproduced/table_S7_ALB.tsv`; stats |
| `make.data_S4_GWAS_OVERLAP.R` | supp (data S2, S3, S4); `figure_input_data/human_gwas_overlap/` | `supp_tables_reproduced/data_S4_GWAS_OVERLAP.tsv`; stats |
| `make.data_S5_EFFECT_SIZES.R` | supp (data S5) | `supp_tables_reproduced/data_S5_EFFECT_SIZES.tsv`; stats |
| `make.data_S6_REF_RANGES.R` | supp (data S6); ldat | `supp_tables_reproduced/data_S6_REF_RANGES.tsv`; stats |
| `make.data_S9_TRAIT_SCORE_LIFESPAN.R` | supp (data S8, S9, S12) | `supp_tables_reproduced/data_S9_TRAIT_SCORE_LIFESPAN.tsv`; stats |
| `make.data_S10_COX_ANCESTRY_COLUMNS.R` | supp (data S10); caches/`COX_ANCESTRY_ADJUSTED/cox_ancestry_models.tsv` | `supp_tables_reproduced/data_S10_COX_ANCESTRY_COLUMNS.tsv`; stats |
| `make.data_S11_COMBINED.R` | supp (data S2, S9, S10, S11) | `supp_tables_reproduced/data_S11_COMBINED.tsv`; stats; tests |
| `util.reproduce_supp.R` | Sourced by the `make.*` scripts: `write_supp_table()` and `compare_to_published()`. | The calling script's `.tsv` | |

## Panels not reproduced

| Item | Why | What the code does without it |
|---|---|---|
| Fig. 4F | Pathway diagram drawn outside R. | Panel F is left empty; the layout of Fig. 4 is unchanged. |
| Breed photographs in Fig. 4G, Fig. 5A and Fig. 6A-B | Licensed stock photographs. | Fig. 4G and Fig. 6A-B name the same breeds (`breed_photo_list` in `util.cleaning.R`) with an empty space for each photo; Fig. 5A has no photo insets. All data and statistics are unchanged. |
| fig. S6 | Made from PheWeb screenshots. | Not made. |

## Outputs

Scripts write only to `figures_pdf/`, `figures_png/`, `figures_svg/`, `figures_stats/`,
`supp_tables_reproduced/` (the `make.*` scripts) and `caches/`, all under `local_dir`.
`run.STATS_REPORTED_IN_TEXT.R` and `make.table_S3_NHANES.R` also save the NHANES files they
download in `public_data_not_in_repo/nhanes/`.

| Output | Contents |
|---|---|
| `figures_pdf/<name>.pdf`, `figures_png/<name>.png`, `figures_svg/<name>.svg` | Each figure at its print size. PNGs are 300 dpi. SVGs need svglite. |
| `supp_tables_reproduced/<name>.tsv` | A supplementary table or data item rebuilt by a `make.*` script; tab-separated, empty cells for missing values. |
| `figures_stats/<script>.stats.txt` | The results the script reports, each under a label naming the figure panel, table or section of text it belongs to. Holds everything the script prints, its `stat_message()` and `stat_note()` lines, and each call to a logged test function with its result (at most 200 repeats of the same call). Model fits (`lm`, `coxph`) are in the `.tests.tsv` only. Calls inside `stats_quiet()` (loops over traits) are left out; their results are in the per-trait tables in `caches/`. The first lines give the run time and R version. |
| `figures_stats/<script>.tests.tsv` | One row per term of every logged test or model fitted outside `stats_quiet()`: `test_id`, `function_called`, `call` and the statistics (estimate, SE, statistic, df, 95% CI, P, n, method; hazard ratios for `coxph`). Written only when such a test ran. Logged functions: `wilcox.test`, `t.test`, `cor.test`, `kruskal.test`, `chisq.test`, `fisher.test`, `shapiro.test`, `ks.test`, `lm`, `survdiff`, `coxph`, `dip.test`, `lmer`, the rstatix tests (`kruskal_test`, `wilcox_test`, `t_test`, `cor_test`, `dunn_test`, `pairwise_wilcox_test`) and `emmeans`. |

Scripts with a stats log but no tests table: `plot_fig_4_panel_GWAS.R`, `plot_fig_S4_REF_RANGES.R`,
`plot_fig_S5_TOP_HER.R`, `plot_fig_S7_ALBUMIN.R`, `plot_fig_S11_KM.R`, `plot_fig_S13_NUM_BREEDS.R`
and `run.BREED_EFFECTS_TRAIN_SINGLE.R`. Scripts with neither: `run.BLOOD_COAT_SHARE.R` and
`plot_fig_4_panel_COAT_SHARE.R` (logged in `plot_fig_4_FUR.stats.txt`),
`plot_fig_2_panel_MANHATTAN.R`, `util.cleaning.R`, `util.make_breed_image.R` and `rerun_all.R`.

### Caches

Each cache is written by one script and kept between runs. Delete a cache file to force a
recompute; `rerun_all.R` reruns the script that writes a cache when its code or inputs change.

| Cache (in `caches/`) | Contents | Written by | Read by | Reused when |
|---|---|---|---|---|
| `COX_ANCESTRY_ADJUSTED/` | `cox_ancestry_models.tsv`: both models (without and with ancestry), every trait; `cox_ancestry_all_traits.tsv`: one row per trait, hazard ratios and z scores without and with ancestry; `cox_noweight.tsv`: models without the dog's own weight; `cox_weight_ancestry.tsv`: body weight and ancestry-predicted lifespan in the same model. | `run.COX_ANCESTRY_ADJUSTED.R` | `plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R`, `run.STATS_REPORTED_IN_TEXT.R` | Always read as is; rewritten whenever the writing script runs. |
| `BLOOD_COAT_SHARE/coat_share_results.tsv` | One row per blood trait: dogs and breeds, adjusted R² of breed and of coat type, coat-type share, F-test and permutation P values and FDR, number of permutations (`n_perm`). | `run.BLOOD_COAT_SHARE.R` | `plot_fig_4_panel_COAT_SHARE.R`, `plot_fig_4_FUR.R` | Always; `plot_fig_4_panel_COAT_SHARE.R` runs `run.BLOOD_COAT_SHARE.R` if the file is missing or lacks the columns it needs, and `plot_fig_4_FUR.R` checks `n_perm`. |
| `BREED_EFFECTS_TRAIN_SINGLE/` | `breed_effects_train_single.tsv`: one row per trait; `breed_effects_train_single_binned.tsv`: deciles of expected level in single- and mixed-breed dogs; `breed_effects_train_single_slopes.tsv`: pooled slopes; `fits.rds`, `bootstrap.rds`: ridge fits and bootstrap of the main analysis; `bootstrap_assigned_sens.rds`, `fits_min_train_<k>.rds`, `bootstrap_min_train_<k>.rds` (k = 5, 8), `fits_no_weight.rds`, `bootstrap_no_weight.rds`: the sensitivity analyses. | `run.BREED_EFFECTS_TRAIN_SINGLE.R` | `plot_fig_5_BREED_SCORE_MORTALITY_and_S10_COX.R` (`_binned.tsv`, `_slopes.tsv`) | The `.rds` files store a hash of their data and settings and are reused when it matches (`force_rebuild <- TRUE` recomputes them); the `.tsv` files are rewritten on every run. |
| `BREED_EXCLUSION_SENSITIVITY/` | `breed_sets.tsv`: breeds in each excluded set; `refits.tsv`: every trait, set and effect; `per_trait_null.tsv`: observed change against its null distribution; `across_traits_null.tsv`: slopes across traits for each null set; `null_draws.rds`: the null-set refits. | `run.BREED_EXCLUSION_SENSITIVITY.R` | `plot_fig_S9_BRACHY.R` | `null_draws.rds` stores a key of its inputs and settings and is reused when it matches (`force_rebuild <- TRUE` recomputes it; the key does not include `null_seed`); the `.tsv` files are rewritten on every run. |
| `fig_1_DEMOG/dip_test_results.tsv` | Dip statistic and simulated P value for each group of dogs. | `plot_fig_1_DEMOG.R` | `plot_fig_1_DEMOG.R` | When the number of dogs, their weights per group and the number of replicates are unchanged. |
| `fig_S12_IGF/perm_z.rds` | Permuted z scores of every metabolite. | `plot_fig_S12_IGF.R` | `plot_fig_S12_IGF.R` | When its key (permutations, seed, traits and inputs) matches. |
| `table_S3_NHANES/fits_<analysis>.rds` | The NHANES model fits of table S3, one file per analysis. | `make.table_S3_NHANES.R` | `make.table_S3_NHANES.R` | When the NHANES data, traits, covariates, settings and fitting code are unchanged (`force_refit <- TRUE` refits). |
| `table_S5_COX_HAZ_W_BREED_ANC/cox_candidate_sensitivity.tsv` | Sensitivity models of every candidate biomarker of table S5. | `make.table_S5_COX_HAZ_W_BREED_ANC.R` | No script (also in its stats log) | Rewritten on every run. |
| `rerun_all/<script>.sig` | What each script depended on at its last run: fingerprints of its code, the scripts it sources, its input files and the supplementary tables it uses. | `rerun_all.R` | `rerun_all.R` | Compared on every run of `rerun_all.R`. Safe to delete: the script then counts as out of date. |

## Conventions

| Prefix | Meaning |
|---|---|
| `run.` | An analysis whose results go to `caches/` or the stats log. |
| `make.table_`, `make.data_` | Rebuilds a supplementary table or data item and checks it against the published one. |
| `plot_fig_` | Makes one figure of the paper (`plot_fig_5_..._and_S10_COX.R` makes two). |
| `plot_fig_*_panel_` | Panel script, sourced by its figure script; can also be run on its own. |
| `util.` | Helpers, sourced by the other scripts. |

Shared paths, figure sizes and the excluded dog are defined once in `util.cleaning.R`.
