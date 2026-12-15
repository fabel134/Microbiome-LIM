#!/usr/bin/env Rscript
# =============================================================================
#  select-significant-figures.R
#  Selecciona las figuras con al menos un panel estadísticamente significativo
#  de una corrida de 5.-DiversityAnalysis-T12-ITS-16S-extended.R y las copia
#  (o mueve) a una carpeta aparte, con tablas que explican por qué se eligió
#  cada una.
#
#  Uso:
#    Rscript select-significant-figures.R "$SYNCOM_RESULTS_DIR/diversity-extended/run-001"
#  (la ruta de la corrida es obligatoria)
#
#  La significancia NO está en figure_index.tsv: se toma de
#    stats/<amplicón>/alpha_tests.tsv      (figuras alfa: panel x índice)
#    stats/<amplicón>/permanova_panels.tsv (figuras NMDS)
#    stats/<amplicón>/permdisp_panels.tsv  (dispersión, para interpretar NMDS)
#  uniendo por la columna 'panels' (panel_uid separados por ';').
# =============================================================================

# ----------------------------------------------------- PARÁMETROS EDITABLES --
sel <- list(
  run_dir        = NA_character_,   # se da como argumento (ver "Uso")
  # Columna de p usada para decidir. De más a menos conservadora:
  #   "p_adj_BH_all"    BH entre todas las pruebas del amplicón (recomendado)
  #   "p_adj_BH_figure" BH entre los paneles de la misma figura
  #   "p"               sin corrección (solo exploratorio)
  p_column       = "p_adj_BH_all",
  alpha          = 0.05,
  min_sig_panels = 1,            # nº mínimo de paneles significativos para elegir la figura
  # "copy" conserva la corrida intacta (recomendado; figure_index.tsv sigue siendo válido)
  # "move" mueve los archivos (figure_index.tsv de la corrida deja de apuntar a ellos)
  action         = "copy",
  figure_types   = c("alpha", "nmds_same_ordination", "nmds_new_ordination"),
  include_original = TRUE,       # copiar también las 6 figuras originales (descriptivas, sin filtro)
  # NMDS: un PERMANOVA significativo con PERMDISP significativo puede deberse a
  # diferencias de dispersión y no de composición.
  #   "split"      separa en subcarpetas permdisp-ns / permdisp-sig
  #   "require_ns" solo elige figuras con algún panel PERMANOVA sig. y PERMDISP no sig.
  #   "ignore"     no considera PERMDISP
  permdisp_rule  = "split",
  focal_keep     = NULL          # p. ej. c("treatment") para quedarte solo con comparaciones de tratamiento
)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) sel$run_dir <- args[1]
if (is.na(sel$run_dir) || !dir.exists(sel$run_dir))
  stop("Indica la carpeta de la corrida, p. ej.: Rscript select-significant-figures.R <resultados>/diversity-extended/run-001", call. = FALSE)

# ------------------------------------------------------------- funciones ----
rd_tsv <- function(f) if (file.exists(f)) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE) else NULL
fmt_p  <- function(p) ifelse(is.na(p), "NA", formatC(p, format = "g", digits = 3))
stopifnot(sel$action %in% c("copy", "move"), sel$permdisp_rule %in% c("split", "require_ns", "ignore"))

run_dir <- normalizePath(sel$run_dir, mustWork = TRUE)
fi <- rd_tsv(file.path(run_dir, "figure_index.tsv"))
if (is.null(fi)) stop("No existe figure_index.tsv en ", run_dir)

crit_tag <- paste0(gsub("_", "-", sel$p_column), "-", sel$alpha)
out_root <- file.path(run_dir, paste0("significant-figures_", crit_tag))
if (dir.exists(out_root)) {                                   # no sobrescribir selecciones previas
  k <- 2; while (dir.exists(paste0(out_root, "_", k))) k <- k + 1
  out_root <- paste0(out_root, "_", k)
}
dir.create(out_root, recursive = TRUE)
message("Selección en: ", out_root)

summ <- list(); sigp <- list(); acts <- list()
for (amp in unique(fi$amplicon)) {
  sdir <- file.path(run_dir, "stats", amp)
  A <- rd_tsv(file.path(sdir, "alpha_tests.tsv"))
  B <- rd_tsv(file.path(sdir, "permanova_panels.tsv"))
  D <- rd_tsv(file.path(sdir, "permdisp_panels.tsv"))
  P <- rd_tsv(file.path(sdir, "panels.tsv"))
  for (tb in list(A, B)) if (!is.null(tb) && !sel$p_column %in% names(tb))
    stop("La columna '", sel$p_column, "' no existe en las tablas de ", amp)
  lab <- if (!is.null(P)) stats::setNames(P$panel_label, P$panel_uid) else character(0)

  f_amp <- fi[fi$amplicon == amp, ]
  f_amp$base <- sub("\\.[A-Za-z]+$", "", f_amp$file)
  for (b in unique(f_amp$base)) {                             # una decisión por figura (PDF y SVG juntos)
    rows <- f_amp[f_amp$base == b, ]; r <- rows[1, ]
    files <- rows$file
    if (r$figure_type == "original") {
      if (!sel$include_original) next
      dest_dir <- file.path(out_root, amp, "original")
      summ[[length(summ) + 1]] <- data.frame(amplicon = amp, figure = basename(b), figure_type = r$figure_type,
        metric = r$metric, design_id = r$design_id, scope = r$scope, focal = r$focal, conditioning = r$conditioning,
        n_panels = NA, n_panels_tested = NA, n_panels_sig = NA, min_p = NA, n_sig_permdisp_ns = NA,
        selected = TRUE, reason = "figura original (descriptiva, se incluye siempre)", dest_dir = dest_dir)
    } else {
      if (!r$figure_type %in% sel$figure_types) next
      if (!is.null(sel$focal_keep) && !r$focal %in% sel$focal_keep) next
      pids <- strsplit(as.character(r$panels), ";", fixed = TRUE)[[1]]
      # Nota: una figura puede no tener NINGUNA prueba (p. ej. todos sus grupos con n < 3);
      # por eso los valores se asignan con rep(..., nrow(tt)) para que funcione con 0 filas.
      if (r$figure_type == "alpha") {
        tt <- if (is.null(A)) data.frame() else A[A$panel_uid %in% pids & A$index == r$metric, , drop = FALSE]
        tt$kind <- rep(paste0("alfa-", r$metric), nrow(tt)); tt$disp_p <- rep(NA_real_, nrow(tt))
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
      reason <- if (selected) paste0(n_sig, " de ", nrow(tt), " paneles con ", sel$p_column, " < ", sel$alpha,
                                     if (is_nmds && sel$permdisp_rule != "ignore") paste0(" (", n_dns, " con PERMDISP no sig.)") else "")
                else if (nrow(tt) == 0) "sin pruebas en sus paneles" else paste0("ningún panel cumple el criterio (mín. p = ", fmt_p(suppressWarnings(min(pv, na.rm = TRUE))), ")")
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

# Resumen en consola y en un archivo de texto
tab <- with(S[S$figure_type != "original", ], table(paste(amplicon, figure_type), selected))
txt <- c(paste0("Corrida: ", run_dir),
         paste0("Criterio: ", sel$p_column, " < ", sel$alpha, " en >= ", sel$min_sig_panels, " panel(es); PERMDISP: ", sel$permdisp_rule,
                if (!is.null(sel$focal_keep)) paste0("; focal: ", paste(sel$focal_keep, collapse = ",")) else ""),
         paste0("Acción: ", sel$action, " | archivos procesados: ", if (is.null(AC)) 0 else nrow(AC),
                " | fallidos: ", if (is.null(AC)) 0 else sum(!AC$ok)),
         "", "Figuras seleccionadas (TRUE) / descartadas (FALSE):", capture.output(print(tab)))
writeLines(txt, file.path(out_root, "selection_log.txt"))
cat(txt, sep = "\n")
if (sel$action == "move") message("AVISO: con action = 'move', figure_index.tsv de la corrida ya no apunta a los archivos movidos; ",
                                  "usa file_actions.tsv para la nueva ubicación.")
