# public_data_not_in_repo

Public NHANES files that one script reads but that are not redistributed with this code. Only
this README is included; the files are downloaded here when needed. For the whole project see
[`../README.md`](../README.md).

Every figure of the paper is made without this folder. In
[`../figure_scripts/`](../figure_scripts/README.md), two scripts read it: `make.table_S3_NHANES.R`,
which rebuilds table S3 (human mortality hazard ratios of the clinical analytes), and
`run.STATS_REPORTED_IN_TEXT.R`, for the NHANES sensitivity analyses reported in the
Supplementary Text. On its first run each downloads every missing file itself (`get_nhanes()` and
`get_mort()` in `util.cleaning.R`) and reads the saved copies afterwards.

## Datasets

| Path (relative to this folder) | Dataset and version | Where it comes from |
|---|---|---|
| `nhanes/<table>.rds` (50 files) | NHANES continuous survey, cycles 1999-2000 to 2017-2018: demographics (`DEMO`, `DEMO_B` to `DEMO_J`), complete blood count (`LAB25`, `L25_B`, `L25_C`, `CBC_D` to `CBC_J`), standard biochemistry profile (`LAB18`, `L40_B`, `L40_C`, `BIOPRO_D` to `BIOPRO_J`), body measures (`BMX`, `BMX_B` to `BMX_J`) and smoking (`SMQ`, `SMQ_B` to `SMQ_J`). Each file is the table returned by `nhanesA::nhanes(<table>, translated = FALSE)`, saved with `saveRDS()`. | CDC, https://wwwn.cdc.gov/nchs/nhanes/, through the nhanesA package. **Downloaded on the first run** of `run.STATS_REPORTED_IN_TEXT.R`. |
| `nhanes/NHANES_<years>_MORT_2019_PUBLIC.dat` (10 files, `<years>` = `1999_2000` to `2017_2018`) | NCHS 2019 public-use linked mortality files for NHANES (fixed-width text). | NCHS, https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/. **Downloaded on the first run**, as above. |

## Checksums

MD5 and size in bytes of the linked mortality files used for the paper. The NHANES `.rds` files
are R objects written by `saveRDS()`, so their checksums depend on the R and nhanesA versions and
are not listed.

| File | MD5 | Bytes |
|---|---|---|
| `nhanes/NHANES_1999_2000_MORT_2019_PUBLIC.dat` | `266ee0f3bcff8d8866972e4638127fc4` | 487,666 |
| `nhanes/NHANES_2001_2002_MORT_2019_PUBLIC.dat` | `c7e8e141dcf1a6e06816afcb534597e2` | 540,362 |
| `nhanes/NHANES_2003_2004_MORT_2019_PUBLIC.dat` | `57c68fac430ca7016849737780bab492` | 495,722 |
| `nhanes/NHANES_2005_2006_MORT_2019_PUBLIC.dat` | `82abdad18613d7c874e2fc4e13b28b54` | 506,774 |
| `nhanes/NHANES_2007_2008_MORT_2019_PUBLIC.dat` | `f10d92eaf4dc494af03f054d43a143f4` | 498,376 |
| `nhanes/NHANES_2009_2010_MORT_2019_PUBLIC.dat` | `6b2ede170faed470f0b15ad2d27ddc6d` | 517,751 |
| `nhanes/NHANES_2011_2012_MORT_2019_PUBLIC.dat` | `475c9ad5801136cdbe21499513d25925` | 475,574 |
| `nhanes/NHANES_2013_2014_MORT_2019_PUBLIC.dat` | `2c3c7bd02b4d05c3d3854c6c7030f1e7` | 494,268 |
| `nhanes/NHANES_2015_2016_MORT_2019_PUBLIC.dat` | `d8bf571980111ac15c684d240d593344` | 484,288 |
| `nhanes/NHANES_2017_2018_MORT_2019_PUBLIC.dat` | `88f8e9e36df0e7dd35ee8dc6361a4b9f` | 449,623 |
