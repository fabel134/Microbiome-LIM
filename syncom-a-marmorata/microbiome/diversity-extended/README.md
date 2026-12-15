# Extended alpha and beta diversity — SynComs in *Agave marmorata*

This folder holds three scripts that replace the interactive use of `5.-DiversityAnalysis-T12-ITS-16S.R`. The original script is kept unchanged in `Rscripts/amp_net/`.

| File | Contents |
|---|---|
| `config-diversity-extended.R` | **All** editable parameters (paths, filters, rarefaction, NMDS, permutations, palettes, theme) |
| `functions-diversity-extended.R` | Functions: loading, metadata checks, tests, ordinations and figures |
| `5.-DiversityAnalysis-T12-ITS-16S-extended.R` | Main script: runs 16S and ITS2 separately |

## How to run it

```bash
cd syncom-a-marmorata                      # inside your copy of the repository
set -a; source paths.env; set +a           # input and output paths (see ../README.md)
screen -S diversity                        # or tmux; a full run takes several minutes per amplicon
conda activate syncom-a-marmorata          # environment created from environment.yml
Rscript microbiome/diversity-extended/5.-DiversityAnalysis-T12-ITS-16S-extended.R
```

It can also be run in RStudio: first `readRenviron("syncom-a-marmorata/paths.env")`, then `source("syncom-a-marmorata/microbiome/diversity-extended/5.-DiversityAnalysis-T12-ITS-16S-extended.R")`. The script uses a single core and little memory. Before starting it, check the node load with `htop` and `free -h`.

**Expected run time.** Tested on synthetic data with the same structure: about 185 samples per amplicon, 5 compartments, 5 treatments and 3 sampling times. With 199 permutations and 3 diagnostic starts it took about 8 min per amplicon on a laptop. With the defaults (1000 permutations, 20 starts) expect several times longer; for a quick test, lower `cfg$perm_n` and `cfg$nmds_check_tries`.

Each run creates `$SYNCOM_RESULTS_DIR/diversity-extended/run-NNN/`, with NNN increasing, so it **never overwrites** an earlier run.

```
run-NNN/
├── figure_index.tsv            index of ALL figures (see below)
├── figures/<amplicon>/
│   ├── original/               figures of the original script, corrected (PDF + SVG)
│   ├── alpha/                  Shannon and richness by design
│   ├── nmds-same-ordination/   the SAME reference ordination, coloured by panel
│   └── nmds-new-ordination/    a NEW ordination computed for each panel
├── stats/<amplicon>/           TSV tables (see below)
├── rds/<amplicon>_diversity_objects.rds
├── logs/  run_log.txt, run_parameters.tsv, skipped_comparisons.tsv, sessionInfo.txt
└── scripts/                    exact copy of the scripts used in that run
```

## What was fixed from the original script, and why

| # | Problem in the original | Effect | Fix |
|---|---|---|---|
| 1 | `alpha[met$ID_seq_16s, ]` and the `cbind` always used the 16S column | ITS did not run without manual edits | `cfg$id_column` per amplicon |
| 2 | `ggsave("ITS_sampling.shannon.pdf")` with a fixed name | 16S output was saved as `ITS_…` | The prefix comes from the amplicon |
| 3 | `pdf(paste(amplicon, "article_02_", file = …))` | File names with spaces (`16S article_02_ sampling-richness.pdf`) | Names without spaces |
| 4 | In distance to centroid, `kruskal.test(~site)` followed by `dunnTest(~treatment)` | The Dunn test for *site* actually tested *treatment* | Each Dunn test uses its own variable |
| 5 | Distance bar plots with a fixed `fill = c(4 colours)` | Error with 3 sampling times (16S has no T0) | Colours follow the levels present |
| 6 | Unnamed NMDS palettes | Colours changed with the levels present; with 3 treatments PFC was pink in the NMDS and green in the box plots | Fixed named palette per data set. With 5 treatments it reproduces the original mapping: MOCK #000000, EV #EB73B3, PFC #21B087, PFCS #2CB5C0, CAMP #F64971 |
| 7 | `scale_fill_manual` only had MOCK/PFC/PFCS | EV and CAMP would have had no colour | EV = #EB73B3 and CAMP = #F64971, taken from the original NMDS palette |
| 8 | `base = "silva"` also for ITS | `taxa.table.abel.silva.txt` does not exist for ITS; the taxonomy table is not used for diversity anyway | No longer loaded |
| 9 | `geom_jitter()` with default vertical jitter | Points moved slightly on the y axis | `height = 0` and a fixed seed |
| 10 | `adonis2` interactions (`sampling*compartment*treatment`) fitted without checking the design | Models with empty or unreplicated cells | Fitted only if every cell has n ≥ 2; otherwise the reason is logged |
| 11 | A single `set.seed(173612)` before all PERMANOVAs | Each p value depended on the order of execution | The seed is set before **each** test |
| 12 | Libraries loaded but unused (labdsv, MASS, Rmisc, phyloseq, tidyr, gridExtra, dplyr, stringr) | Unnecessary dependencies | Only vegan, permute, ggplot2 and FSA (`summarySE` replaced by base R) |

Unchanged: rarefaction (`rarefy` for expected richness and `rrarefy` with seed 23171341 for Shannon), minimum depth, transformation (% → log10(x+1) → sqrt), Bray-Curtis with `binary = TRUE`, default `monoMDS()`, 1000 permutations, theme, fonts and category order (`pc`). Only change in `tema`: `size` → `linewidth` in `element_rect` (a ggplot2 rename; the figures look identical).

## Decisions that need your confirmation (behaviour not changed)

1. **The rarefaction depth changes when EV and CAMP are added.** The original criterion is `min(colSums(otu))` over the included samples. If an EV/CAMP sample has fewer reads, the whole table is rarefied lower and **all** values change compared with earlier runs. The log reports both depths (with and without EV/CAMP), and `stats/<amp>/sequencing_depth.tsv` shows which sample sets the minimum. To keep the MOCK/PFC/PFCS depth, set `cfg$rarefy_depth <- <integer>`.
2. **`binary = TRUE` cancels the transformation.** With presence/absence, relative abundance, `log10` and `sqrt` change nothing: the distance is Sørensen on the rarefied table. The PERMANOVA scripts use `binary = FALSE` (abundance-based Bray-Curtis), so the two analyses are not comparable. It is kept as `TRUE` because that is the original. Decide which one to report and use it in both (`cfg$bray_binary`).
3. **`monoMDS()` with a single start.** The start is `cmdscale` and can end in a local optimum. This is kept, but each ordination is compared with a 20-start `metaMDS` (diagnostic only; the figures do not change). In `nmds_ordinations.tsv`, the `flag` column marks "possible local optimum" and stress > 0.2.
4. **Soil has `treatment = MOCK` in the metadata.** It is therefore excluded from comparisons *of* treatment (`cfg$soil_in_treatment_tests = FALSE`). It does appear when compartments or regions are compared.
5. **There is no plant identifier.** Some samples from different compartments come from the same plant. Without an ID the script cannot model that dependence and flags those tests as "unknown dependence". Check `stats/<amp>/plant_id_check.tsv`: if `replica`, together with treatment, sampling and site, identifies plants that span several compartments, set `cfg$plant_id_columns <- c("treatment", "sampling", "site", "replica")`. Soil samples get no plant ID (NA). Three rules then apply:
   - If the factor varies within a plant (compartment), a paired t test or Wilcoxon signed-rank test (2 groups) or Friedman (≥ 3) is used. In PERMANOVA and PERMDISP, permutations are restricted within plant (`how(blocks = plant)`).
   - If the factor is constant within a plant and a group has several samples per plant (pseudoreplication), whole plants are permuted when the design is balanced. Otherwise the test is flagged, or samples are averaged per plant with `cfg$pseudorep_action = "plant_mean"`.
   - If complete blocks are missing, the test falls back to independent samples and records that the dependence was **not** modelled.
6. **`gsub("X", "", colnames(otu))`** removes every X, not only the prefix R adds. This is kept, but `id_matching.tsv` warns if an ID contains an X (`cfg$strip_x = "leading"` fixes it).

## What is analysed

The variables are `compartment`, `treatment`, `sampling`, `site` and `region`. `region` is an added category built from `cfg$region_map`: *aerial* = leaf.endosphere + phyllosphere, *belowground* = soil + rhizosphere + root.endosphere. Abundances of different samples are never summed, and each sample keeps its compartment (point shape in the NMDS, x axis in the alpha plots).

A **design** combines a *compared variable* (x axis / colour) with 0 to 3 *panel variables* that define subsets (for example, treatments within each compartment × sampling time). All valid combinations are generated, plus pairs of compartments (within each region and aerial vs belowground). Each figure title states what is compared and what defines the panel.

The script avoids duplicates and impossible combinations automatically:

- If a panel has a single level of the compared variable (nested or confounded, e.g. `site` within `sampling`), it is skipped and logged.
- If two designs produce exactly the same sample partitions (e.g. `site` aliased 1:1 with `sampling`), only the first is plotted. The tests are reused and carry `duplicate_of`.
- If a "new ordination" has the same samples as the reference one, it is not repeated.

### Alpha statistics (per panel, using that panel's samples)

- **2 groups.** Normality is first checked with Shapiro-Wilk per group. If both groups are normal, variances are checked with median-centred Levene: equal variances → Student's *t*; unequal → Welch's *t*. If any group is not normal → Wilcoxon-Mann-Whitney.
- **≥ 3 groups.** Kruskal-Wallis and Dunn with BH, as in the original.
- **Groups with n < `cfg$min_n_group` (3).** Plotted but excluded from the test; the panel says so.
- **Panel annotation.** Shows the test, statistic, df, p and n per group, even when not significant.

### Beta (per panel)

- PERMANOVA (`adonis2`, one factor) on the panel's distance sub-matrix, with pseudo-F, R², p, the actual number of permutations and n.
- PERMDISP (`betadisper` + `permutest`) when every group has n ≥ 2.
- Pairwise PERMANOVA and PERMDISP, with BH, when there are ≥ 3 groups.
- `monoMDS` stress and convergence (`icause`) are shown in the figure and saved in `nmds_ordinations.tsv`.

### Global models (`permanova_global_models.tsv`)

Includes the `adonis2` models of the original script, only if the design allows them. It also includes a marginal additive model (`by = "margin"`) without nested or aliased factors; for example, if `site` is aliased with `sampling`, `sampling` is kept.

### Multiple comparisons (original p values are kept; nothing is filtered)

- `p_adj_within_panel`: BH across the pairwise comparisons of one panel.
- `p_adj_BH_figure`: BH across the panels of one figure (design × index).
- `p_adj_BH_all`: BH across all unique tests of the amplicon (per index for alpha; all panel PERMANOVAs or PERMDISPs for beta). Duplicates inherit the value of the original test.

## Main tables (`stats/<amplicon>/`)

| File | Contents |
|---|---|
| `alpha_by_sample.tsv` | Richness, Shannon, depth and metadata per sample |
| `alpha_tests.tsv`, `alpha_pairwise.tsv`, `alpha_group_summary.tsv` | Tests per panel, pairwise comparisons and group descriptives |
| `permanova_panels.tsv`, `permanova_pairwise.tsv` | PERMANOVA per panel and pairwise |
| `permdisp_panels.tsv`, `permdisp_pairwise.tsv` | PERMDISP per panel and pairwise |
| `permanova_global_models.tsv`, `original_tests.tsv` | Global models and the tests of the original script |
| `nmds_ordinations.tsv`, `nmds_coordinates.tsv`, `nmds_panel_to_ordination.tsv` | Ordinations (stress, convergence, diagnostics), coordinates and which panel uses which |
| `panels.tsv`, `designs.tsv` | Samples in each panel; status of each design |
| `metadata_*.tsv`, `id_matching.tsv`, `filter_report.tsv`, `sequencing_depth.tsv`, `plant_id_check.tsv` | Design and data checks |

`figure_index.tsv` links each figure file to its amplicon, type, index, design, compared variable, panel variables, panel IDs (see `panels.tsv` for the samples), n, filters, test and ordination. `logs/skipped_comparisons.tsv` explains everything that could not be run.
