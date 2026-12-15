#!/usr/bin/env bash
# =============================================================================
# run-all.sh — reproduces every table and figure of the SynCom A. marmorata
# article, in order.
#
# Usage (from the syncom-a-marmorata folder, inside screen or tmux):
#   conda activate syncom-a-marmorata
#   set -a; source paths.env; set +a
#   bash run-all.sh morphology     # leaf size and growth (minutes)
#   bash run-all.sh microbiome     # PERMANOVA, PERMDISP, diversity (longer)
#   bash run-all.sh all            # both
#
# Before the microbiome part, check the server load (htop, free -h).
# =============================================================================
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
part="${1:-all}"

need() {  # stop early with a clear message if a variable is missing
  for v in "$@"; do
    if [ -z "${!v:-}" ]; then
      echo "ERROR: $v is not set. Copy paths.example.env to paths.env, edit it and run:" >&2
      echo "       set -a; source paths.env; set +a" >&2
      exit 1
    fi
  done
}
expand() { eval echo "$1"; }  # expands a leading ~ written in paths.env

run() {  # prints each step so the log shows what produced each file
  echo; echo ">>> $*"; "$@"
}

need SYNCOM_RESULTS_DIR
OUT="$(expand "$SYNCOM_RESULTS_DIR")"
mkdir -p "$OUT"
LOG="$OUT/run-all-$(date +%Y%m%d-%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
echo "Commit: $(git -C "$here" rev-parse --short HEAD 2>/dev/null || echo 'not a git checkout')"
echo "Results: $OUT"

morphology() {
  need SYNCOM_MORPHOLOGY_XLSX SYNCOM_FIELD_NOTEBOOK_XLSX
  local M="$here/morphology" R="$OUT/morphology"
  local xlsx notebook
  xlsx="$(expand "$SYNCOM_MORPHOLOGY_XLSX")"
  notebook="$(expand "$SYNCOM_FIELD_NOTEBOOK_XLSX")"

  # 1. Clean data, per-plant rates, mixed model, group rate T0->T6.
  #    core = the 3 treatments of the article; all = the 6 treatments.
  run Rscript "$M/growth-rate-leaf-area.R" "$xlsx" "$notebook" "$R/core" "MOCK,PFC,PFCS"
  run Rscript "$M/growth-rate-leaf-area.R" "$xlsx" "$notebook" "$R/all-treatments"

  local clean="$R/core/clean-data-with-plant-id.csv"
  local rates="$R/core/per-plant-rates.csv"
  local vsmock="$R/core/per-plant-rates-vs-MOCK.csv"
  local t0t6="$R/core/group-rates-T0-T6.csv"

  # 2. Leaf-area figures (area = length x width, no k)
  run Rscript "$M/leaf-area-figures.R"                 "$clean" "$R/leaf-area-figures"
  run Rscript "$M/leaf-area-T6-T12-single-panel.R"     "$clean" "$R/leaf-area-T6-T12"
  run Rscript "$M/leaf-area-T6-T12-single-panel-en.R"  "$clean" "$R/leaf-area-T6-T12-en"
  run Rscript "$M/leaf-area-T6-T12-violin.R"           "$clean" "$R/leaf-area-T6-T12-violin"
  run Rscript "$M/leaf-area-T12-mono-poli.R"           "$clean" "$R/leaf-area-T12-mono-poli"
  run Rscript "$M/leaf-area-T18-single-panel-en.R"     "$clean" "$R/leaf-area-T18-en"

  # 3. Monoculture vs polyculture figures, with and without T18
  run Rscript "$M/figures-by-system.R"        "$clean" "$R/figures-by-system"        "MOCK,PFC,PFCS"
  run Rscript "$M/figures-by-system-no-T18.R" "$clean" "$R/figures-by-system-no-T18" "MOCK,PFC,PFCS"

  # 4. Growth in cm per month
  run Rscript "$M/growth-per-month-figure.R"             "$rates" "$vsmock" "$t0t6" "$R/growth-per-month"
  run Rscript "$M/growth-per-month-by-system.R"          "$rates" "$t0t6" "$R/growth-per-month-by-system"
  run Rscript "$M/growth-per-month-by-system-no-T18.R"   "$rates" "$t0t6" "$R/growth-per-month-by-system-no-T18"
  run Rscript "$M/growth-per-month-group-means.R"        "$clean" "$R/growth-per-month-group-means"
  run Rscript "$M/growth-per-month-group-means-no-T18.R" "$clean" "$R/growth-per-month-group-means-no-T18"

  # 5. Reviewer response and supplementary checks
  run Rscript "$M/time-random-effect-comparison.R" "$clean" "$R/time-random-effect"
  run Rscript "$M/plant-trajectories.R" "$R/all-treatments/clean-data-with-plant-id.csv" "$R/plant-trajectories"
  # Exploratory only (removing plants by their result biases the means):
  run Rscript "$M/sensitivity-remove-negatives.R" "$rates" "$t0t6" "$R/sensitivity-remove-negatives"
}

microbiome() {
  need SYNCOM_16S_DIR SYNCOM_ITS_DIR
  local B="$here/microbiome"
  run Rscript "$B/PERMANOVA_16S_ITS_soil_sampling.R"
  run Rscript "$B/permanova-by-compartment-and-time.R"
  run Rscript "$B/diversity-extended/5.-DiversityAnalysis-T12-ITS-16S-extended.R"

  # The diversity script creates run-001, run-002, ...; use the newest one.
  local last
  last="$(ls -d "$OUT/diversity-extended"/run-* | sort | tail -n 1)"
  run Rscript "$B/diversity-extended/check-figure-files.R" "$last"
  run Rscript "$B/diversity-extended/select-significant-figures.R" "$last"
}

case "$part" in
  morphology) morphology ;;
  microbiome) microbiome ;;
  all)        morphology; microbiome ;;
  *) echo "Usage: bash run-all.sh [morphology|microbiome|all]" >&2; exit 1 ;;
esac

Rscript -e 'sessionInfo()' > "$OUT/sessionInfo-run-all.txt"
echo; echo "Done. Log: $LOG"
