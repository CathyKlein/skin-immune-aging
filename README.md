# Sex and the Aging Dermis

Public-data reanalysis testing whether age-related shifts in immune cell
composition of human skin differ by sex.

## Question

Do age-related shifts in dermal immune cell composition differ by sex in
human skin? This will be tested by deconvolving bulk skin RNA-seq and
fitting an age x sex interaction.

## Data

All data are public and are downloaded by R/00_download.sh.
Nothing in data/ is tracked by git.

- GTEx v11, Skin - Not Sun Exposed (Suprapubic), gene TPM
- GTEx v11, Subject phenotypes: sex, age bracket
- GTEx v11, Sample attributes: tissue, RIN, ischemic time, autolysis score

## Reproducing

1. Run ./R/00_download.sh to fetch GTEx files into data/raw
2. Run Rscript R/01_explore_metadata.R

## Reference

Swindell WR et al. Meta-profiles of gene expression during aging.
PLoS ONE 2012;7(3):e33204.
