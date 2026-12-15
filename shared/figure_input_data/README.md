# figure_input_data

The data files that the scripts in [`../figure_scripts/`](../figure_scripts/README.md) read.
Scripts read them by relative path (`../figure_input_data/...`). For the whole project see
[`../README.md`](../README.md).

## Files

| Name | What it is | Source | Read by |
|---|---|---|---|
| `DAP_supp_data.rds` | A named list of 25 tables: the supplementary tables and data of the paper, one table each (see below), and two more tables: `raw_S2_ALL_PHENOS`, the 313 traits of data S2 with trait category, plot label and sample size, and `raw_COLOC_RESULTS`, the per-SNP colocalization results plotted in Fig. 4A-C (one row per SNP and comparison: `coloc.abf()` columns `z.df1`, `z.df2`, `lABF.df1`, `lABF.df2`, `SNP.PP.H4`, and `LD_r2_lead`, the LD with the lead SNP). Scripts load it with `readRDS()` and put each table in the global environment. | Supplementary tables and data of the paper. | Every analysis and figure script, through `supp_data_rds` in `util.cleaning.R` |
| `DAP_gwas_input_data.rds` | A named list of per-dog GWAS inputs, rows are dogs (`dog_id`): survey phenotypes (`gwas_survey_phenos`, 7,378 dogs x 154 questions) and their covariates (`gwas_survey_covar_HLES`, `_CSLB`, `_AFUS`); chemistry panel and complete blood counts (`gwas_blood_chem`, `gwas_blood_cbc`; transformed values) with covariates (`gwas_blood_covar_chem`, `_cbc`) and sex (`gwas_blood_sex`); plasma metabolites (`gwas_metabolites`, 123 metabolites; `gwas_metabolites_all133`) with covariates (`gwas_metabolite_covar`) and sex (`gwas_metabolite_sex`); canFam4 gene positions (`gwas_genes_canfam4`). | Harvard Dataverse | `run.BLOOD_COAT_SHARE.R`, `run.BREED_EFFECTS_TRAIN_SINGLE.R`, `plot_fig_S9_BRACHY.R` |
| `longitudinal_ldat.rds` | A named list of two counting-process survival tables, one row per dog and blood-draw interval (`tstart`, `tstop`, `death`), with age at recruitment, sex, sterilization, weight and trait values: `longitudinalData2` (plasma metabolites; 937 dogs) and `longitudinalData2.addingCBC_chem_data5` (clinical analytes; 957 dogs). | Harvard Dataverse | Through `load_ldat_rds()` in `util.cleaning.R`: `run.COX_ANCESTRY_ADJUSTED.R`, `run.STATS_REPORTED_IN_TEXT.R`, `plot_fig_6_GLOB_POT.R`, `plot_fig_S4_REF_RANGES.R`, `plot_fig_S11_KM.R`, `plot_fig_S12_IGF.R` |
| `gwas_results/Cystathionine_N-936.manhattan_points.rds`, `gwas_results/Threonine_N-936.manhattan_points.rds` | The GWAS points plotted in Fig. 2D-E: columns `chr`, `bp`, `p`, `logp`; every SNP with P < 0.01 and every tenth SNP above. | Extracted by `manhattan_points()` in `../figure_scripts/plot_fig_2_panel_MANHATTAN.R` from the GCTA `.mlma` results of the GWAS. | `plot_fig_2_HER_GWAS.R` (through `plot_fig_2_panel_MANHATTAN.R`) |
| `human_gwas_overlap/S_GWAS_RAW_OVERLAP.tsv`, `human_gwas_overlap/S_TRAIT_MATCH.tsv` | The human GWAS comparison of data S4. `S_GWAS_RAW_OVERLAP.tsv`: one row per dog GWAS region of a blood trait and overlapping human association (`lifted_over`, hg38 coordinates, GWAS Catalog trait, `human_P`, `PUBMEDID`). `S_TRAIT_MATCH.tsv`: match scores (1 = same measure to 5 = no clear relationship) between dog traits (`standard_name`) and human GWAS Catalog traits, with the model-written rationale for each score. | Made by the human GWAS comparison scripts, which are not released: GWAS Catalog associations, dog regions lifted over to hg38 (liftOver) and intersected (bedtools); trait match scores from the OpenAI API. | `make.data_S4_GWAS_OVERLAP.R` |
| `published_tables/fleming2011_table2_PP.tsv` | Proportional mortality by pathophysiological process for 82 breeds: breed name as published (`breed_fleming`) and as used here (`breed`), number of dogs (`n`), and the proportion of deaths in each process. | Table 2 of Fleming JM, Creevy KE, Promislow DEL (2011), Mortality in North American dogs from 1984 to 2004: an investigation into age-, size-, and breed-related causes of death. J Vet Intern Med 25:187-198. | `run.BREED_EXCLUSION_SENSITIVITY.R` |

## Tables in DAP_supp_data.rds

| Table | Paper item | Contents |
|---|---|---|
| `raw_S1_SURVEYS` | data S1 | Survey questions and the reasons questions were excluded |
| `raw_S2_HERITABILITY` | data S2 | Heritability of every trait |
| `raw_S3_GWAS_REGIONS` | data S3 | GWAS regions |
| `raw_S4_GWAS_OVERLAP` | data S4 | Dog GWAS regions that overlap human GWAS associations, with trait-match scores |
| `raw_S5_ANOVA` | data S5 | Variance in blood traits explained by breed, age, sex and weight |
| `raw_S6_REF_RANGES` | data S6 | Clinical analytes against laboratory reference intervals and the Mars Petcare Biobank healthy range |
| `raw_S7_UK_VS_US_OUTLIERS` | data S7 | UK and US breed lifespan estimates and outlier breeds |
| `raw_S8_LMER` | data S8 | Breed Trait Scores (breed effects on each trait) |
| `raw_S9_TRAIT_SCORE_LIFESPAN` | data S9 | Breed Trait Scores against breed weight and breed lifespan |
| `raw_S10_COX_HAZ` | data S10 | Mortality hazard ratios in individual dogs |
| `raw_S11_COMBINED` | data S11 | Breed-level and mortality z scores combined per blood trait |
| `raw_S12_BREED_PHENOS` | data S12 | Breed characteristics: weight, lifespan, coat type, skull shape |
| `raw_S13_DAP_ALL` | data S13 | All enrolled Dog Aging Project dogs |
| `raw_S14_SEQ_DOGS` | data S14 | Sequenced dogs and the data sets each is in |
| `raw_S15_BREED_ANC` | data S15 | Breed ancestry of each sequenced dog |
| `raw_S16_SURVEY_CLEANING_CODEBOOK` | data S16 | Survey cleaning codebook |
| `raw_S1_SIZE_PRED` | table S1 | Body weight predicted from breed ancestry |
| `raw_S2_SAMPLE_SIZES` | table S2 | Dogs in each analysis |
| `raw_S3_NHANES` | table S3 | Human all-cause mortality hazard ratios of the clinical analytes (NHANES) |
| `raw_S4_FIFTY_FUR` | table S4 | Cystathionine by fur phenotype |
| `raw_S5_COX_HAZ_W_BREED_ANC` | table S5 | Mortality hazard ratios with and without adjustment for breed ancestry |
| `raw_S6_IGF1` | table S6 | Metabolites changed in mouse models with altered GH/IGF-1 signaling |
| `raw_S7_ALB` | table S7 | Correlations among the blood traits at the ALB locus |

Public downloads that are not redistributed (NHANES) go in
[`../public_data_not_in_repo/`](../public_data_not_in_repo/README.md), not here.
