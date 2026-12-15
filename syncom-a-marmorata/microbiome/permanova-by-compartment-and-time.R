#!/usr/bin/env Rscript

# ==============================================================================
# PERMANOVA BY COMPARTMENT AND BY SAMPLING TIME (16S and ITS)
#
# A. By compartment (s, rz, re, le, p) - each compartment analysed separately.
#    Within one compartment each plant contributes at most one sample, so the
#    samples are independent (no pseudoreplication).
#      - Plant compartments:  Sampling + Treatment            (by = "margin")
#                             Sampling * Treatment            (by = "terms")
#                             Treatment within T6, T12M, T12P
#      - Soil:                Sampling (T12M vs T12P only; soil has no treatment)
#
# B. By sampling time
#      - T6:   Treatment + Compartment                        (by = "margin")
#      - T12:  Treatment + Compartment + Management (M vs P)  (by = "margin")
#      - T12M: Treatment + Compartment                        (by = "margin")
#      - T12P: Treatment + Compartment                        (by = "margin")
#      + single-factor models for each term
#
# C. PERMDISP (betadisper) for every factor in every subset.
# D. Benjamini-Hochberg FDR across all PERMANOVA terms within each amplicon.
#
# Outputs (in output_root):
#   PERMANOVA_by_compartment_and_time.tsv   - all terms incl. Residual/Total
#   PERMDISP_by_compartment_and_time.tsv
#   PERMANOVA_by_compartment_and_time_vegan_format.txt - adonis2-style blocks
#   samples_per_subset.tsv
#
# Required package: vegan
# ==============================================================================

library(vegan)

# ------------------------------------------------------------------------------
# 1. USER CONFIGURATION
# ------------------------------------------------------------------------------

amplicons_to_run <- c("16s", "ITS")

# Same input files used by PERMANOVA_16S_ITS_soil_sampling.R
data_name <- "abel"   # TODO: rename files to a project name (no student names)

# ---- Paths come from environment variables (see syncom-a-marmorata/paths.example.env) ----
env_path <- function(var) {
  p <- Sys.getenv(var, unset = "")
  if (!nzchar(p)) stop("Environment variable ", var, " is not set. Copy ",
                       "syncom-a-marmorata/paths.example.env to paths.env, edit it, and load it ",
                       "(bash: set -a; source paths.env; set +a | R: readRenviron('paths.env')).",
                       call. = FALSE)
  path.expand(p)
}

input_dirs <- c(
  "16s" = env_path("SYNCOM_16S_DIR"),
  "ITS" = env_path("SYNCOM_ITS_DIR")
)

output_root <- file.path(env_path("SYNCOM_RESULTS_DIR"), "permanova-by-compartment-and-time")

sampling_levels   <- c("T6", "T12M", "T12P")
# Only these treatments are analysed. Samples with any other treatment
# (EV, CAMP, ...) are REMOVED before rarefaction. Soil is kept (treatment = NA).
treatment_levels  <- c("MOCK", "PFC", "PFCS")
compartment_levels <- c("soil", "rhizosphere", "root.endosphere",
                        "leaf.endosphere", "phyllosphere")
compartment_short  <- c(soil = "s", rhizosphere = "rz", root.endosphere = "re",
                        leaf.endosphere = "le", phyllosphere = "p")

# Management is derived from the sampling label at 12 months:
#   T12M -> "M",  T12P -> "P"   (T6 -> NA)
management_map <- c(T12M = "M", T12P = "P")

sampling_column_candidates    <- c("sampling", "Sampling", "season")
treatment_column_candidates   <- c("treatment", "Treatment")
compartment_column_candidates <- c("compartment", "Compartment",
                                   "plant.compartment", "plant_compartment")

min_reads      <- 1000L
normalization  <- "rarefy"     # "rarefy" or "relative"
distance_method <- "bray"
binary_bray    <- FALSE
n_permutations <- 9999L
random_seed    <- 23171341L

# Soil samples carry a placeholder treatment label (MOCK) in the metadata.
# They are set to NA so they never enter Treatment tests.
soil_treatment_to_na <- TRUE

# Minimum replicates per group to fit a model / PERMDISP
min_per_group <- 2L


# ------------------------------------------------------------------------------
# 2. HELPERS
# ------------------------------------------------------------------------------

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

read_tab <- function(f) {
  if (!file.exists(f)) stop("Input file not found: ", f)
  x <- read.delim(f, header = TRUE, row.names = 1, check.names = FALSE,
                  stringsAsFactors = FALSE, quote = "", comment.char = "")
  if (anyDuplicated(rownames(x)) > 0L) stop("Duplicated row names in: ", f)
  x
}

find_col <- function(meta, cands, label) {
  pos <- match(tolower(cands), tolower(colnames(meta)), nomatch = 0L)
  pos <- pos[pos > 0L]
  if (!length(pos)) stop("No metadata column for ", label, ". Tried: ",
                         paste(cands, collapse = ", "))
  colnames(meta)[pos[1L]]
}

load_data <- function(amplicon) {
  dir <- input_dirs[[amplicon]]
  otu  <- read_tab(file.path(dir, paste("otu.table", data_name, "txt", sep = ".")))
  meta <- read_tab(file.path(dir, paste("metadata.table", data_name, "txt", sep = ".")))
  colnames(otu)  <- sub("^X(?=[0-9])", "", colnames(otu), perl = TRUE)
  rownames(meta) <- sub("^X(?=[0-9])", "", rownames(meta), perl = TRUE)

  otu <- as.matrix(otu); storage.mode(otu) <- "numeric"
  if (anyNA(otu) || any(otu < 0)) stop(amplicon, ": invalid OTU counts")

  s_col <- find_col(meta, sampling_column_candidates, "sampling")
  t_col <- find_col(meta, treatment_column_candidates, "treatment")
  c_col <- find_col(meta, compartment_column_candidates, "compartment")

  meta$Sampling    <- trimws(as.character(meta[[s_col]]))
  meta$Treatment   <- trimws(as.character(meta[[t_col]]))
  meta$Compartment <- trimws(as.character(meta[[c_col]]))

  common <- intersect(colnames(otu), rownames(meta))
  if (length(common) < 3L) stop(amplicon, ": <3 shared sample IDs")
  otu  <- otu[, common, drop = FALSE]
  meta <- meta[common, , drop = FALSE]

  meta$Sampling    <- factor(meta$Sampling, levels = sampling_levels)
  meta$Compartment <- factor(meta$Compartment, levels = compartment_levels)
  tr <- meta$Treatment
  is_soil <- !is.na(meta$Compartment) & as.character(meta$Compartment) == "soil"
  keep_trt <- tr %in% treatment_levels | is_soil
  if (any(!keep_trt)) message(amplicon, ": removed ", sum(!keep_trt),
                              " samples with treatments not in treatment_levels")
  meta <- meta[keep_trt, , drop = FALSE]; otu <- otu[, keep_trt, drop = FALSE]
  tr <- tr[keep_trt]
  tr[!tr %in% treatment_levels] <- NA
  if (soil_treatment_to_na) tr[as.character(meta$Compartment) == "soil"] <- NA
  meta$Treatment  <- factor(tr, levels = treatment_levels)
  meta$Management <- factor(unname(management_map[as.character(meta$Sampling)]),
                            levels = unname(management_map))

  keep <- !is.na(meta$Sampling) & !is.na(meta$Compartment)
  meta <- meta[keep, , drop = FALSE]; otu <- otu[, keep, drop = FALSE]

  depth <- colSums(otu)
  keep  <- depth >= min_reads
  if (any(!keep)) message(amplicon, ": removed ", sum(!keep),
                          " samples with < ", min_reads, " reads")
  meta <- meta[keep, , drop = FALSE]; otu <- otu[, keep, drop = FALSE]

  comm <- t(otu)
  comm <- comm[, colSums(comm) > 0, drop = FALSE]

  # Normalise once on the full data set, then subset (same depth everywhere)
  if (normalization == "rarefy") {
    depth_min <- min(rowSums(comm))
    set.seed(random_seed)
    comm <- vegan::rrarefy(comm, sample = depth_min)
    message(amplicon, ": rarefied to ", depth_min, " reads")
  } else if (normalization == "relative") {
    comm <- vegan::decostand(comm, method = "total", MARGIN = 1)
  } else stop("Unknown normalization")
  comm <- comm[, colSums(comm) > 0, drop = FALSE]

  list(comm = comm, meta = droplevels(meta[rownames(comm), , drop = FALSE]))
}

signif_stars <- function(p) {
  ifelse(is.na(p), "",
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
  ifelse(p < 0.05, "*", ifelse(p < 0.1, ".", "")))))
}

# Fit one adonis2 model on a subset ------------------------------------------
fit_model <- function(comm, meta, vars, by, interaction = FALSE,
                      amplicon, block, subset_label, model_id) {
  keep <- complete.cases(meta[, vars, drop = FALSE])
  m <- droplevels(meta[keep, , drop = FALSE]); x <- comm[keep, , drop = FALSE]
  rhs <- paste(vars, collapse = if (interaction) " * " else " + ")
  info <- list(amplicon = amplicon, block = block, subset = subset_label,
               model_id = model_id, formula = paste("dist ~", rhs), by = by,
               n = nrow(m))

  bad <- vapply(vars, function(v) nlevels(m[[v]]) < 2L ||
                  any(table(m[[v]]) < min_per_group), logical(1))
  if (nrow(m) < 4L || any(bad)) {
    message("  skipped ", model_id, " (", subset_label, "): too few levels/replicates")
    return(NULL)
  }
  x <- x[, colSums(x) > 0, drop = FALSE]
  dist_obj <- vegan::vegdist(x, method = distance_method, binary = binary_bray)
  f <- as.formula(paste("dist_obj ~", rhs))
  set.seed(random_seed)
  fit <- vegan::adonis2(f, data = m, permutations = n_permutations, by = by)
  out <- data.frame(info, term = rownames(fit), as.data.frame(fit, check.names = FALSE),
                    row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  out$group_counts <- paste(vapply(vars, function(v)
    paste0(v, "[", paste(names(table(m[[v]])), table(m[[v]]), sep = "=", collapse = ","), "]"),
    character(1)), collapse = " ")
  out
}

# PERMDISP for one factor on a subset ----------------------------------------
fit_disp <- function(comm, meta, var, amplicon, block, subset_label) {
  keep <- !is.na(meta[[var]])
  m <- droplevels(meta[keep, , drop = FALSE]); x <- comm[keep, , drop = FALSE]
  g <- m[[var]]
  if (nlevels(g) < 2L || any(table(g) < min_per_group)) return(NULL)
  x <- x[, colSums(x) > 0, drop = FALSE]
  d <- vegan::vegdist(x, method = distance_method, binary = binary_bray)
  bd <- vegan::betadisper(d, group = g, type = "median", bias.adjust = TRUE)
  set.seed(random_seed)
  pt <- vegan::permutest(bd, permutations = n_permutations)
  tab <- pt$tab
  avg <- tapply(bd$distances, g, mean)
  data.frame(amplicon = amplicon, block = block, subset = subset_label,
             factor = var, n = nrow(m),
             group_counts = paste(names(table(g)), table(g), sep = "=", collapse = "; "),
             mean_dist_to_centroid = paste(names(avg), round(avg, 4), sep = "=", collapse = "; "),
             F = tab["Groups", "F"], p_value = tab["Groups", "Pr(>F)"],
             stringsAsFactors = FALSE)
}


# ------------------------------------------------------------------------------
# 3. RUN
# ------------------------------------------------------------------------------

perm_list <- list(); disp_list <- list(); count_list <- list()
add_perm <- function(x) if (!is.null(x)) perm_list[[length(perm_list) + 1L]] <<- x
add_disp <- function(x) if (!is.null(x)) disp_list[[length(disp_list) + 1L]] <<- x

for (amplicon in amplicons_to_run) {
  message("\n==== ", amplicon, " ====")
  dat <- load_data(amplicon)
  comm <- dat$comm; meta <- dat$meta

  # ---------------- A. BY COMPARTMENT ----------------
  for (cmp in compartment_levels) {
    idx <- as.character(meta$Compartment) == cmp
    if (sum(idx) < 4L) next
    mc <- droplevels(meta[idx, , drop = FALSE]); xc <- comm[idx, , drop = FALSE]
    lab <- paste0(compartment_short[[cmp]], " (", cmp, ")")
    count_list[[length(count_list) + 1L]] <- data.frame(
      amplicon = amplicon, block = "by_compartment", subset = lab,
      as.data.frame(table(Sampling = mc$Sampling, Treatment = mc$Treatment, useNA = "ifany")))

    if (cmp == "soil") {
      add_perm(fit_model(xc, mc, "Sampling", "margin", FALSE, amplicon,
                         "by_compartment", lab, "soil_sampling"))
      add_disp(fit_disp(xc, mc, "Sampling", amplicon, "by_compartment", lab))
      next
    }

    add_perm(fit_model(xc, mc, c("Sampling", "Treatment"), "margin", FALSE,
                       amplicon, "by_compartment", lab, "sampling_plus_treatment"))
    add_perm(fit_model(xc, mc, c("Sampling", "Treatment"), "terms", TRUE,
                       amplicon, "by_compartment", lab, "sampling_x_treatment"))
    for (v in c("Sampling", "Treatment"))
      add_disp(fit_disp(xc, mc, v, amplicon, "by_compartment", lab))

    for (s in sampling_levels) {
      j <- !is.na(mc$Sampling) & as.character(mc$Sampling) == s
      if (sum(j) < 4L) next
      ms <- droplevels(mc[j, , drop = FALSE]); xs <- xc[j, , drop = FALSE]
      add_perm(fit_model(xs, ms, "Treatment", "margin", FALSE, amplicon,
                         "by_compartment", paste(lab, s), "treatment"))
      add_disp(fit_disp(xs, ms, "Treatment", amplicon, "by_compartment",
                        paste(lab, s)))
    }
  }

  # ---------------- B. BY SAMPLING TIME ----------------
  time_sets <- list(
    T6   = list(samp = "T6",            vars = c("Treatment", "Compartment")),
    T12  = list(samp = c("T12M","T12P"), vars = c("Treatment", "Compartment", "Management")),
    T12M = list(samp = "T12M",          vars = c("Treatment", "Compartment")),
    T12P = list(samp = "T12P",          vars = c("Treatment", "Compartment"))
  )
  for (tn in names(time_sets)) {
    ts <- time_sets[[tn]]
    idx <- !is.na(meta$Sampling) & as.character(meta$Sampling) %in% ts$samp &
      as.character(meta$Compartment) != "soil"   # by-time: plant compartments only
    mt <- droplevels(meta[idx, , drop = FALSE]); xt <- comm[idx, , drop = FALSE]
    # Treatment models: plant compartments only (soil has Treatment = NA)
    add_perm(fit_model(xt, mt, ts$vars, "margin", FALSE, amplicon,
                       "by_time", tn, "adjusted"))
    for (v in ts$vars) {
      add_perm(fit_model(xt, mt, v, "margin", FALSE, amplicon,
                         "by_time", tn, paste0(tolower(v), "_only")))
      add_disp(fit_disp(xt, mt, v, amplicon, "by_time", tn))
    }
  }
}


# ------------------------------------------------------------------------------
# 4. FDR, OUTPUT TABLES AND VEGAN-STYLE TEXT
# ------------------------------------------------------------------------------

res <- do.call(rbind, perm_list)
is_term <- !res$term %in% c("Residual", "Total")
res$p_FDR <- NA_real_
for (a in unique(res$amplicon)) {
  k <- is_term & res$amplicon == a
  res$p_FDR[k] <- p.adjust(res[["Pr(>F)"]][k], method = "BH")
}
res$signif_FDR <- ifelse(is_term, signif_stars(res$p_FDR), "")
res$normalization <- normalization; res$permutations <- n_permutations
write.table(res, file.path(output_root, "PERMANOVA_by_compartment_and_time.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

if (length(disp_list)) {
  disp <- do.call(rbind, disp_list)
  write.table(disp, file.path(output_root, "PERMDISP_by_compartment_and_time.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write.table(do.call(rbind, count_list), file.path(output_root, "samples_per_subset.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# adonis2-style text blocks
txt <- character(0)
key <- unique(res[, c("amplicon", "block", "subset", "model_id")])
for (i in seq_len(nrow(key))) {
  r <- res[res$amplicon == key$amplicon[i] & res$block == key$block[i] &
           res$subset == key$subset[i] & res$model_id == key$model_id[i], ]
  txt <- c(txt,
    sprintf("[%s | %s | %s | %s]  n = %d", r$amplicon[1], r$block[1],
            r$subset[1], r$model_id[1], r$n[1]),
    "Permutation test for adonis under reduced model",
    if (r$by[1] == "terms") "Terms added sequentially (first to last)"
    else "Marginal effects of terms",
    "Permutation: free",
    paste("Number of permutations:", n_permutations), "",
    sprintf('adonis2(formula = %s, data = metadata, permutations = %d, by = "%s")',
            r$formula[1], n_permutations, r$by[1]),
    sprintf("%-28s%4s%10s%9s%9s%9s     %s", "", "Df", "SumOfSqs", "R2", "F", "Pr(>F)", "p_FDR"))
  for (j in seq_len(nrow(r))) {
    last <- r$term[j] %in% c("Residual", "Total")
    txt <- c(txt, if (last)
      sprintf("%-28s%4d%10.3f%9.5f", r$term[j], r$Df[j], r$SumOfSqs[j], r$R2[j])
    else
      sprintf("%-28s%4d%10.3f%9.5f%9.4f%9.4f %-3s %.4f %s", r$term[j], r$Df[j],
              r$SumOfSqs[j], r$R2[j], r$F[j], r[["Pr(>F)"]][j],
              signif_stars(r[["Pr(>F)"]][j]), r$p_FDR[j], r$signif_FDR[j]))
  }
  txt <- c(txt, "---",
           "Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1",
           "(stars after Pr(>F) = raw p; stars after p_FDR = BH-corrected within amplicon)",
           "", "")
}
writeLines(txt, file.path(output_root, "PERMANOVA_by_compartment_and_time_vegan_format.txt"))

capture.output(sessionInfo(), file = file.path(output_root, "sessionInfo.txt"))
message("\nDone. Results in: ", output_root)
