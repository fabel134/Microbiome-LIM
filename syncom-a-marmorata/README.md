# SynComs in *Agave marmorata* — article scripts

Scripts that produce the tables and figures of the article on synthetic communities
(SynComs) in *Agave marmorata* (submitted to *Philosophical Transactions of the Royal Society B*).

Treatments in the article: **MOCK, PFC and PFCS**. EV and CAMP are removed from the
microbiome analyses before rarefaction; in the morphology analyses they appear only in the
per-plant tracking figures (`plant-trajectories.R`).

## Structure

```
syncom-a-marmorata/
├── README.md                 this file
├── environment.yml           conda environment (R 4.5 + packages)
├── sessionInfo-permanova.txt exact versions of the PERMANOVA run
├── paths.example.env         path template → copy to paths.env
├── run-all.sh                runs everything in order
├── microbiome/
│   ├── PERMANOVA_16S_ITS_soil_sampling.R      global and per-sampling PERMANOVA (16S, ITS)
│   ├── permanova-by-compartment-and-time.R    PERMANOVA by compartment and by time
│   └── diversity-extended/                    alpha/beta diversity, NMDS (see its README)
└── morphology/                                leaf size and growth
```

## How to reproduce the results

**1. Clone the repository** (on the server that holds the data):

```bash
git clone https://github.com/fabel134/Microbiome-LIM.git
cd Microbiome-LIM/syncom-a-marmorata
```

**2. Create the conda environment** (first time only):

```bash
conda env create -f environment.yml
conda activate syncom-a-marmorata
```

**3. Tell the scripts where the data are.** The data are not stored in this repository.

```bash
cp paths.example.env paths.env
nano paths.env                       # write your real paths
set -a; source paths.env; set +a     # loads the paths in this terminal
```

**4. Run**, preferably inside `screen` or `tmux` and after checking the server load
(`htop`, `free -h`):

```bash
screen -S syncom
bash run-all.sh morphology    # minutes
bash run-all.sh microbiome    # longer: thousands of permutations per test
```

Everything is written to `$SYNCOM_RESULTS_DIR`, one subfolder per analysis. Each run saves
a log (`run-all-<date>.log`) with the commit used and a `sessionInfo-run-all.txt`.

In RStudio: `readRenviron("syncom-a-marmorata/paths.env")`, then `source()` the script.

## Input data

Download the processed data from Zenodo
([10.5281/zenodo.25224763](https://doi.org/10.5281/zenodo.25224763)) and write the folder
where you saved them in `paths.env`. The raw reads are in the NCBI Sequence Read Archive,
BioProject [PRJNA1499858](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1499858); they are only
needed to rerun the amplicon processing in `Rscripts/amp_net/`.

| Variable | Files | Origin |
|---|---|---|
| `SYNCOM_16S_DIR` | `otu.table.abel.txt`, `metadata.table.abel.txt`, `taxa.table.abel.rdp.txt` | `Rscripts/amp_net/` (steps 0–2) |
| `SYNCOM_ITS_DIR` | `otu.table.abel.txt`, `metadata.table.abel.txt`, `taxa.table.abel.uniteall.txt` | `Rscripts/amp_net/` (steps 0–2) |
| `SYNCOM_MORPHOLOGY_XLSX` | `mediciones-verificadas.xlsx` | field measurements, checked against the field sheets |
| `SYNCOM_FIELD_NOTEBOOK_XLSX` | `Auge-Mezcalero-2022al2023.xlsx` | field notebook (date of each sampling) |

## Which script produces what

### Morphology (`bash run-all.sh morphology`)

| Step | Script | Main output |
|---|---|---|
| 1 | `growth-rate-leaf-area.R` | clean data with plant ID, per-plant rates, mixed model, T0→T6 rate |
| 2 | `leaf-area-figures.R`, `leaf-area-T6-T12-single-panel(-en).R`, `leaf-area-T6-T12-violin.R`, `leaf-area-T12-mono-poli.R`, `leaf-area-T18-single-panel-en.R` | leaf area (length × width, no k) and contrasts vs MOCK |
| 3 | `figures-by-system(-no-T18).R` | monoculture vs polyculture |
| 4 | `growth-per-month-*.R` | growth in cm per month |
| 5 | `time-random-effect-comparison.R` | reviewer response (time as a random effect) |
| 5 | `plant-trajectories.R` | per-plant tracking, 6 treatments |
| 5 | `sensitivity-remove-negatives.R` | **exploratory**, not for the main text |

### Microbiome (`bash run-all.sh microbiome`)

| Script | Main output |
|---|---|
| `PERMANOVA_16S_ITS_soil_sampling.R` | `PERMANOVA_all_results.tsv`, `PERMDISP_all_results.tsv`, `PERMANOVA_soil_pairwise_all_results.tsv` |
| `permanova-by-compartment-and-time.R` | PERMANOVA/PERMDISP by compartment and time, vegan format |
| `diversity-extended/5.-DiversityAnalysis-T12-ITS-16S-extended.R` | Shannon, richness, NMDS, `figure_index.tsv` |
| `diversity-extended/check-figure-files.R` | checks that the PDF/SVG files are not corrupted |
| `diversity-extended/select-significant-figures.R` | copies the figures with significant panels (BH) |

## Seeds and fixed parameters

| Analysis | Permutations | Seed |
|---|---|---|
| PERMANOVA / PERMDISP (the two scripts in `microbiome/`) | 9999 | `23171341` |
| `diversity-extended` (tests) | 1000 | `173612`, set before each test |
| `diversity-extended` (rarefaction to the minimum depth) | — | `23171341` |
| Group-rate bootstrap (morphology) | 5000 replicates | `173612` |

## Known open issues

- **Bray-Curtis is not comparable between analyses:** `diversity-extended` uses
  `binary = TRUE` (as in the original script), while the PERMANOVA scripts use
  `binary = FALSE`. Choose one and use it in both before reporting.
- `data_name = "abel"` appears in the names of the input tables; the files should be
  renamed with the project name (no personal names).
- Column names and values in the data and some figure labels are in Spanish
  (`tiempo`, `tratamiento`, `Monocultivo`…), because they match the field spreadsheets.
  The `-en` scripts produce the English versions of the figures.
