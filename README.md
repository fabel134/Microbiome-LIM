# Microbiome-LIM

Scripts for the bioinformatic analyses of the Laboratory of Microbial Interactions (LIM):
the agave microbiome with mVOCs and SynComs, 16S/ITS amplicons from San Juan Raya, and
metagenomics.

This repository holds **code only**. The data are deposited in public archives (see
[Data availability](#data-availability)); each folder states which files it needs and where
to set their paths.

## Contents

| Folder | What it contains | Status |
|---|---|---|
| [`syncom-a-marmorata/`](syncom-a-marmorata/) | Scripts of the SynCom article in *A. marmorata*: PERMANOVA, diversity, morphology | **Reproducible**: conda environment, configurable paths, `run-all.sh` |
| [`Rscripts/amp_net/`](Rscripts/amp_net/) | 16S/ITS amplicon workflow (steps 0–7): parsing, OTU tables, bar plots, diversity, enrichment, networks | Hard-coded paths with `setwd()`; see "To do" |
| [`Rscripts/`](Rscripts/) | Metagenome analyses (taxonomy, diversity, networks, characterization) | Hard-coded paths with `setwd()` |
| [`scripts_metagenomics/`](scripts_metagenomics/) | Metagenomics workflow (filtering, trimming, assembly, binning, taxonomic assignment), one version per server: `mazorka` (PBS), `betterlab`, `alnitak` | Works on each server |
| [`backup_BT/`](backup_BT/) | Mixed backup: 8 scripts identical to `scripts_metagenomics/betterlab/` and `Rscripts/`, plus scripts found only here (`pipelines/`, `kell-neo/`, `statics/`) and data | To be reorganized (see "To do") |
| [`LabRot/`](LabRot/) | Slides and scripts from the lab rotation | Archived |

## Data availability

All scripts used in this study are available in this repository
(https://github.com/fabel134/Microbiome-LIM).

| Data | Where |
|---|---|
| Processed data needed to reproduce the analyses: OTU tables, taxonomic assignments, representative OTU sequences, sample metadata and leaf measurements | Zenodo: [10.5281/zenodo.25224763](https://doi.org/10.5281/zenodo.25224763) |
| Raw amplicon sequencing reads (16S rRNA gene V4 region and ITS2) and their sample metadata | NCBI Sequence Read Archive, BioProject [PRJNA1499858](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1499858) |

## Reproducing the SynCom article

See [`syncom-a-marmorata/README.md`](syncom-a-marmorata/README.md). In short:

```bash
cd syncom-a-marmorata
conda env create -f environment.yml && conda activate syncom-a-marmorata
cp paths.example.env paths.env     # edit with the real paths
set -a; source paths.env; set +a
bash run-all.sh all
```

## To do for better reproducibility

1. **Remove hard-coded paths** (`setwd("~/abel/...")`, iCloud paths and other users'
   paths) in `Rscripts/` and `Rscripts/amp_net/`, using the same `paths.env` approach.
2. **Reorganize `backup_BT/`:** 8 of its scripts are identical copies of files in
   `scripts_metagenomics/betterlab/` and `Rscripts/` and can be removed; scripts that exist
   only there (`pipelines/`, `kell-neo/`, `statics/scripts_Irving/`) should move to their
   final folder. Inside `backup_BT/`, `networks/` and `R-analisis/networks/` are also
   duplicated. Git keeps the history of anything removed.
3. **Data in the repository:** `backup_BT/` includes tables, Kraken reports and an `.RDS`
   file; data should live on the server and be documented here, not versioned.
4. **Archived version of the code:** when the article is accepted, create a *release* and
   archive it in Zenodo to get a DOI.
