#!/usr/bin/env Rscript
# =============================================================================
#  select-significant-figures.R
#  Selects the figures with at least one statistically significant panel
#  from a run of 5.-DiversityAnalysis-T12-ITS-16S-extended.R and copies
#  (or moves) them to a separate folder, with tables explaining why each
#  one was chosen.
#
#  Usage:
#    Rscript select-significant-figures.R "$SYNCOM_RESULTS_DIR/diversity-extended/run-001"
#  (the run folder is required)
#
#  Significance is NOT in figure_index.tsv: it is taken from
#    stats/<amplicon>/alpha_tests.tsv      (alpha figures: panel x index)
#    stats/<amplicon>/permanova_panels.tsv (NMDS figures)
#    stats/<amplicon>/permdisp_panels.tsv  (dispersion, to interpret NMDS)
#  joined by the 'panels' column (panel_uid separated by ';').
# =============================================================================

# ----------------------------------------------------- EDITABLE PARAMETERS ---
sel <- list(
  run_dir        = NA_character_,   # given as an argument (see "Usage")
  # p column used to decide. From most to least conservative:
  #   "p_adj_BH_all"    BH across all tests of the amplicon (recommended)
  #   "p_adj_BH_figure" BH across the panels of the same figure
  #   "p"               no correction (exploratory only)
  p_column       = "p_adj_BH_all",
  alpha          = 0.05,
  min_sig_panels = 1,            # minimum number of significant panels to choose the figure
  # "copy" keeps the run intact (recommended; figure_index.tsv stays valid)
  # "move" moves the files (the run's figure_index.tsv no longer points to them)
  action         = "copy",
  figure_types   = c("alpha", "nmds_same_ordination", "nmds_new_ordination"),
  include_original = TRUE,       # also copy the 6 original figures (descriptive, not filtered)
  # NMDS: a significant PERMANOVA with a significant PERMDISP may be due to
  # differences in dispersion rather than composition.
  #   "split"      sorts into subfolders permdisp-ns / permdisp-sig
  #   "require_ns" only picks figures with a panel that has sig. PERMANOVA and non-sig. PERMDISP
  #   "ignore"     PERMDISP is not considered
  permdisp_rule  = "split",
  focal_keep     = NULL          # e.g. c("treatment") to keep only treatment comparisons
)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) sel$run_dir <- args[1]
if (is.na(sel$run_dir) || !dir.exists(sel$run_dir))
  stop("Give the run folder, e.g.: Rscript select-significant-figures.R <results>/diversity-extended/run-001", call. = FALSE)

# ------------------------------------------------------------- functions ----
rd_tsv <- function(f) if (file.exists(f)) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE) else NULL
fmt_p  <- function(p) ifelse(is.na(p), "NA", formatC(p, format = "g", digits = 3))
stopifnot(sel$action %in% c("copy", "move"), sel$permdisp_rule %in% c("split", "require_ns", "ignore"))

run_dir <- normalizePath(sel$run_dir, mustWork = TRUE)
fi <- rd_tsv(file.path(run_dir, "figure_index.tsv"))
if (is.null(fi)) stop("figure_index.tsv not found in ", run_dir)

crit_tag <- paste0(gsub("_", "-", sel$p_column), "-", sel$alpha)
out_root <- file.path(run_dir, paste0("significant-figures_", crit_tag))
if (dir.exists(out_root)) {                                   # do not overwrite earlier selections
  k <- 2; while (dir.exists(paste0(out_root, "_", k))) k <- k + 1
  out_root <- paste0(out_root, "_", k)
}
dir.create(out_root, recursive = TRUE)
message("Selection in: ", out_root)

summ <- list(); sigp <- list(); acts <- list()
for (amp in unique(fi$amplicon)) {
  sdir <- file.path(run_dir, "stats", amp)
  A <- rd_tsv(file.path(sdir, "alpha_tests.tsv"))
  B <- rd_tsv(file.path(sdir, "permanova_panels.tsv"))
  D <- rd_tsv(file.path(sdir, "permdisp_panels.tsv"))
  P <- rd_tsv(file.path(sdir, "panels.tsv"))
  for (tb in list(A, B)) if (!is.null(tb) && !sel$p_column %in% names(tb))
    stop("Column '", sel$p_column, "' does not exist in the tables of ", amp)
  lab <- if (!is.null(P)) stats::setNames(P$panel_label, P$panel_uid) else character(0)

  f_amp <- fi[fi$amplicon == amp, ]
  f_amp$base <- sub("\\.[A-Za-z]+$", "", f_amp$file)
  for (b in unique(f_amp$base)) {                             # one decision per figure (PDF and SVG together)
    rows <- f_amp[f_amp$base == b, ]; r <- rows[1, ]
    files <- rows$file
    if (r$figure_type == "original") {
      if (!sel$include_original) next
      dest_dir <- file.path(out_root, amp, "original")
      summ[[length(summ) + 1]] <- data.frame(amplicon = amp, figure = basename(b), figure_type = r$figure_type,
        metric = r$metric, design_id = r$design_id, scope = r$scope, focal = r$focal, conditioning = r$conditioning,
        n_panels = NA, n_panels_tested = NA, n_panels_sig = NA, min_p = NA, n_sig_permdisp_ns = NA,
        selected = TRUE, reason = "original figure (descriptive, always included)", dest_dir = dest_dir)
    } else {
      if (!r$figure_type %in% sel$figure_types) next
      if (!is.null(sel$focal_keep) && !r$focal %in% sel$focal_keep) next
      pids <- strsplit(as.character(r$panels), ";", fixed = TRUE)[[1]]
      # Note: a figure may have NO test at all (e.g. all its groups with n < 3);
      # that is why values are assigned with rep(..., nrow(tt)), so it works with 0 rows.
      if (r$figure_type == "alpha") {
        tt <- if (is.null(A)) data.frame() else A[A$panel_uid %in% pids & A$index == r$metric, , drop = FALSE]
        tt$kind <- rep(paste0("alpha-", r$metric), nrow(tt)); tt$disp_p <- rep(NA_real_, nrow(tt))
      } else {
        tt <- if (is.null(B)) data.frame() else B[B$panel_uid %in% pids, , drop = FALSE]
        tt$kind <- rep("PERMANOVA", nrow(tt))
        tt$test <- rep("PERMANOVA", nrow(tt)); tt$statistic <- if (nrow(tt)) tt$pseudo_F else numeric(0)
        tt$disp_p <- if (!is.null(D) && sel$p_column %in% names(D) && nrow(tt))
          D[[sel$p_column]][match(tt$panel_uid, D$panel_uid)] else rep(NA_real_, nrow(tt))
      }
      pv  <- if (nrow(tt)) tt[[sel$p_column]] else numeric(0)
      sig <- !is.na(pv) & pv < sel$alpha
      disp_ns <- sig & (is.na(tt$disp_p) | tt$disp_p >= sel$alpha)
      n_sig <- sum(sig); n_dns <- sum(disp_ns)
      is_nmds <- r$figure_type != "alpha"
      selected <- n_sig >= sel$min_sig_panels && (!is_nmds || sel$permdisp_rule != "require_ns" || n_dns > 0)
      sub_dir <- if (is_nmds && sel$permdisp_rule == "split") {
        if (n_dns > 0) "permanova-sig_permdisp-ns" else "permanova-sig_permdisp-sig" } else ""
      dest_dir <- file.path(out_root, amp, r$figure_type, sub_dir)
      reason <- if (selected) paste0(n_sig, " of ", nrow(tt), " panels with ", sel$p_column, " < ", sel$alpha,
                                     if (is_nmds && sel$permdisp_rule != "ignore") paste0(" (", n_dns, " with non-sig. PERMDISP)") else "")
                else if (nrow(tt) == 0) "no tests in its panels" else paste0("no panel meets the criterion (min. p = ", fmt_p(suppressWarnings(min(pv, na.rm = TRUE))), ")")
      summ[[length(summ) + 1]] <- data.frame(amplicon = amp, figure = basename(b), figure_type = r$figure_type,
        metric = r$metric, design_id = r$design_id, scope = r$scope, focal = r$focal, conditioning = r$conditioning,
        n_panels = length(pids), n_panels_tested = nrow(tt), n_panels_sig = n_sig,
        min_p = if (any(!is.na(pv))) min(pv, na.rm = TRUE) else NA, n_sig_permdisp_ns = if (is_nmds) n_dns else NA,
        selected = selected, reason = reason, dest_dir = if (selected) dest_dir else "")
      if (selected && n_sig > 0) {
        s <- tt[sig, , drop = FALSE]
        sigp[[length(sigp) + 1]] <- data.frame(amplicon = amp, figure = basename(b), figure_type = r$figure_type,
          panel_uid = s$panel_uid, panel_label = unname(lab[s$panel_uid]), focal = r$focal, test = s$test,
          statistic = s$statistic, p = s$p, p_adj_BH_figure = s$p_adj_BH_figure, p_adj_BH_all = s$p_adj_BH_all,
          permdisp_p_selected = s$disp_p, duplicate_of = s$duplicate_of, stringsAsFactors = FALSE)
      }
      if (!selected) next
    }
    dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
    for (f in files) {
      src <- file.path(run_dir, f); dst <- file.path(dest_dir, basename(f))
      ok <- if (!file.exists(src)) FALSE else if (sel$action == "copy") file.copy(src, dst, overwrite = FALSE) else
        (file.rename(src, dst) || (file.copy(src, dst, overwrite = FALSE) && file.remove(src)))
      acts[[length(acts) + 1]] <- data.frame(source = f, destination = sub(paste0(run_dir, "/"), "", dst, fixed = TRUE),
                                             action = sel$action, ok = ok)
    }
  }
}

S  <- do.call(rbind, summ); SP <- do.call(rbind, sigp); AC <- do.call(rbind, acts)
write.table(S,  file.path(out_root, "selection_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
if (!is.null(SP)) write.table(SP, file.path(out_root, "significant_panels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
if (!is.null(AC)) write.table(AC, file.path(out_root, "file_actions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# Summary to the console and to a text file
tab <- with(S[S$figure_type != "original", ], table(paste(amplicon, figure_type), selected))
txt <- c(paste0("Run: ", run_dir),
         paste0("Criterion: ", sel$p_column, " < ", sel$alpha, " in >= ", sel$min_sig_panels, " panel(s); PERMDISP: ", sel$permdisp_rule,
                if (!is.null(sel$focal_keep)) paste0("; focal: ", paste(sel$focal_keep, collapse = ",")) else ""),
         paste0("Action: ", sel$action, " | files processed: ", if (is.null(AC)) 0 else nrow(AC),
                " | failed: ", if (is.null(AC)) 0 else sum(!AC$ok)),
         "", "Figures selected (TRUE) / discarded (FALSE):", capture.output(print(tab)))
writeLines(txt, file.path(out_root, "selection_log.txt"))
cat(txt, sep = "\n")
if (sel$action == "move") message("WARNING: with action = 'move', the run's figure_index.tsv no longer points to the moved files; ",
                                  "use file_actions.tsv for the new location.")
