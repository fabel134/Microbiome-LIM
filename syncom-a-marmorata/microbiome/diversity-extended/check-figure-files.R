#!/usr/bin/env Rscript
# =============================================================================
#  check-figure-files.R
#  Verifica la integridad de los PDF (y SVG) de una corrida de
#  5.-DiversityAnalysis-T12-ITS-16S-extended.R.
#
#  Uso:
#    Rscript check-figure-files.R "$SYNCOM_RESULTS_DIR/diversity-extended/run-001"
#
#  Para cada archivo revisa: que exista, su tamaño, la cabecera "%PDF-",
#  el marcador final "%%EOF", el número de páginas y, si están disponibles,
#  la validación con pdfinfo (poppler-utils) o con el paquete pdftools.
#  Escribe <run_dir>/logs/figure_file_check.tsv. No modifica ni borra nada.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || !dir.exists(args[1]))
  stop("Indica la carpeta de la corrida, p. ej.: Rscript check-figure-files.R <resultados>/diversity-extended/run-001", call. = FALSE)
run_dir <- args[1]
run_dir <- normalizePath(run_dir, mustWork = TRUE)

fi <- read.delim(file.path(run_dir, "figure_index.tsv"), stringsAsFactors = FALSE)
on_disk <- list.files(file.path(run_dir, "figures"), pattern = "\\.(pdf|svg)$", recursive = TRUE)
on_disk <- file.path("figures", on_disk)
all_files <- union(fi$file, on_disk)

has_pdfinfo  <- nzchar(Sys.which("pdfinfo"))
has_pdftools <- requireNamespace("pdftools", quietly = TRUE)
message("Validador externo: ", if (has_pdfinfo) "pdfinfo" else if (has_pdftools) "pdftools" else "ninguno (solo revisión de estructura)")

read_tail <- function(f, n = 2048) {
  sz <- file.size(f); con <- file(f, "rb"); on.exit(close(con))
  if (sz > n) seek(con, sz - n)
  rawToChar(readBin(con, "raw", min(n, sz)), multiple = TRUE) |> paste(collapse = "")
}

check_one <- function(rel) {
  f <- file.path(run_dir, rel); ext <- tolower(sub(".*\\.", "", rel))
  out <- data.frame(file = rel, ext = ext, in_index = rel %in% fi$file, on_disk = file.exists(f),
                    size_bytes = NA_real_, header_ok = NA, eof_ok = NA, n_pages = NA_integer_,
                    validator = NA_character_, status = NA_character_, detail = "", stringsAsFactors = FALSE)
  if (!out$on_disk) { out$status <- "FALTA"; out$detail <- "en figure_index.tsv pero no en disco"; return(out) }
  out$size_bytes <- file.size(f)
  if (out$size_bytes == 0) { out$status <- "VACIO"; out$detail <- "0 bytes"; return(out) }
  if (ext == "svg") {
    tl <- tryCatch(read_tail(f, 512), error = function(e) "")
    out$eof_ok <- grepl("</svg>", tl, fixed = TRUE)
    out$status <- if (out$eof_ok) "OK" else "TRUNCADO"; if (!out$eof_ok) out$detail <- "no termina en </svg>"
    return(out)
  }
  con <- file(f, "rb"); hd <- rawToChar(readBin(con, "raw", 8)); close(con)
  out$header_ok <- startsWith(hd, "%PDF-")
  tl <- tryCatch(read_tail(f), error = function(e) "")
  out$eof_ok <- grepl("%%EOF", tl, fixed = TRUE)
  if (has_pdfinfo) {
    res <- suppressWarnings(system2("pdfinfo", shQuote(f), stdout = TRUE, stderr = TRUE))
    st  <- attr(res, "status"); pg <- grep("^Pages:", res, value = TRUE)
    out$validator <- if (is.null(st) || st == 0) "pdfinfo OK" else paste("pdfinfo error:", paste(head(res, 2), collapse = " | "))
    if (length(pg)) out$n_pages <- as.integer(sub("Pages:\\s*", "", pg))
  } else if (has_pdftools) {
    inf <- tryCatch(pdftools::pdf_info(f), error = function(e) e)
    out$validator <- if (inherits(inf, "error")) paste("pdftools error:", conditionMessage(inf)) else "pdftools OK"
    if (!inherits(inf, "error")) out$n_pages <- inf$pages
  }
  bad <- c(if (!out$header_ok) "sin cabecera %PDF", if (!out$eof_ok) "sin %%EOF (archivo truncado o sin cerrar)",
           if (!is.na(out$validator) && grepl("error", out$validator)) out$validator,
           if (!is.na(out$n_pages) && out$n_pages == 0) "0 páginas")
  out$status <- if (length(bad)) "DANADO" else "OK"; out$detail <- paste(bad, collapse = "; ")
  out
}

res <- do.call(rbind, lapply(all_files, check_one))
res$orphan <- res$on_disk & !res$in_index            # en disco pero no en el índice
meta <- fi[, intersect(c("file", "amplicon", "figure_type", "metric", "design_id", "focal", "conditioning", "panels"), names(fi))]
res <- merge(res, meta, by = "file", all.x = TRUE)
res$size_MB <- round(res$size_bytes / 1e6, 2)
res <- res[order(res$status != "OK", res$file, decreasing = c(TRUE, FALSE), method = "radix"), ]
out_f <- file.path(run_dir, "logs", "figure_file_check.tsv")
write.table(res, out_f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

cat("\nArchivos revisados:", nrow(res), "| en índice:", sum(res$in_index), "| huérfanos (en disco, no en índice):", sum(res$orphan), "\n")
print(table(estado = res$status, tipo = res$ext))
bad <- res[res$status != "OK", ]
if (nrow(bad)) {
  cat("\nProblemas por tipo de figura:\n"); print(table(bad$figure_type, bad$status, useNA = "ifany"))
  cat("\nPrimeros archivos con problema:\n")
  print(utils::head(bad[, c("file", "status", "size_MB", "detail")], 20), row.names = FALSE)
}
pdfs <- res[res$ext == "pdf" & res$on_disk, ]
cat("\nTamaño de PDF (MB): mediana", stats::median(pdfs$size_MB), "| máximo", max(pdfs$size_MB),
    "| > 20 MB:", sum(pdfs$size_MB > 20), "\n")
cat("Tabla completa:", out_f, "\n")
