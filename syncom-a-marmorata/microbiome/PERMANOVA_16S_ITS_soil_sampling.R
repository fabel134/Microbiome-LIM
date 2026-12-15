#!/usr/bin/env Rscript

# ==============================================================================
# PERMANOVA FOR 16S AND ITS DATA
#
# Analyses:
#   1. Run with soil excluded and/or included.
#   2. Global PERMANOVA:
#        - Sampling
#        - Treatment
#        - Compartment
#        - Adjusted additive model: Sampling + Treatment + Compartment
#   3. PERMANOVA within each sampling time:
#        - Treatment
#        - Compartment
#        - Adjusted additive model: Treatment + Compartment
#   4. Optional interaction models.
#   5. PERMDISP tests for homogeneity of multivariate dispersion.
#   6. When soil is included, pairwise tests: soil vs. each other compartment.
#
# Required package:
#   install.packages("vegan")
# ==============================================================================


# ==============================================================================
# 1. USER CONFIGURATION
# ==============================================================================

library(vegan)

# Data sets to analyze. Use c("16s"), c("ITS"), or both.
amplicons_to_run <- c("16s", "ITS")

# Soil modes:
#   c("exclude")            -> only analysis without soil
#   c("include")            -> only analysis with soil
#   c("exclude", "include") -> run both analyses
soil_modes <- c("exclude", "include")

# Text used in the input filenames:
# otu.table.<data_name>.txt
# metadata.table.<data_name>.txt
# taxa.table.<data_name>.<base>.txt
data_name <- "abel"

# ---- Paths come from environment variables (see syncom-a-marmorata/paths.example.env) ----
env_path <- function(var) {
  p <- Sys.getenv(var, unset = "")
  if (!nzchar(p)) stop("Environment variable ", var, " is not set. Copy ",
                       "syncom-a-marmorata/paths.example.env to paths.env, edit it, and load it ",
                       "(bash: set -a; source paths.env; set +a | R: readRenviron('paths.env')).",
                       call. = FALSE)
  path.expand(p)
}

# Input directories
input_dirs <- c(
  "16s" = env_path("SYNCOM_16S_DIR"),
  "ITS" = env_path("SYNCOM_ITS_DIR")
)

# Taxonomic database name appearing in each taxa filename.
# Taxonomy is loaded for file validation but is not used by PERMANOVA.
base_by_amplicon <- c(
  "16s" = "rdp",
  "ITS" = "uniteall"
)

# Main output directory
output_root <- file.path(env_path("SYNCOM_RESULTS_DIR"), "permanova-global")

#output_root <- file.path(env_path("SYNCOM_RESULTS_DIR"), "permanova-global-jaccard")

# Expected metadata levels and desired order
#sampling_levels <- c("T0", "T6", "T12M", "T12P")
sampling_levels <- c("T6", "T12M", "T12P")
#treatment_levels <- c("MOCK", "PFC", "PFCS")
treatment_levels <- c("MOCK", "PFC", "PFCS", "EV")
compartment_levels <- c(
  "leaf.endosphere",
  "phyllosphere",
  "rhizosphere",
  "root.endosphere",
  "soil"
)

# Candidate metadata column names.
# The first existing name in each vector will be used.
sampling_column_candidates <- c("sampling", "Sampling", "season")
treatment_column_candidates <- c("treatment", "Treatment")
compartment_column_candidates <- c(
  "compartment",
  "Compartment",
  "plant.compartment",
  "plant_compartment"
)

# Minimum library size. Samples below this threshold are removed.
min_reads <- 1000L

# Normalization:
#   "rarefy"   -> reproduces the logic of the original script
#   "relative" -> total-sum scaling without random subsampling
normalization <- "rarefy"

# Distance configuration
distance_method <- "bray"

#distance_method <- "jaccard"


# IMPORTANT:
# FALSE = quantitative Bray-Curtis, using abundance information.
# TRUE  = presence/absence version; for method = "bray" this is Sørensen.
binary_bray <- FALSE
#binary_bray <- TRUE

# Number of permutations and random seed
n_permutations <- 9999L
random_seed <- 23171341L

# Optional interaction models.
# Keep FALSE unless the relevant treatment × compartment combinations
# contain enough replicated samples.
run_global_three_way_interaction <- FALSE
run_within_sampling_interaction <- FALSE

# Soil-focused comparisons when soil is included.
run_soil_pairwise <- TRUE

# Optional restricted permutations for repeated/blocked designs.
#
# Examples:
# strata_column <- "plant_id"
# strata_column <- "block"
#
# Leave NULL only when samples can legitimately be permuted freely.
strata_column <- NULL


# ==============================================================================
# 2. HELPER FUNCTIONS
# ==============================================================================

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)


read_table_with_rownames <- function(file_path) {
  if (!file.exists(file_path)) {
    stop("Input file not found: ", file_path)
  }

  x <- read.delim(
    file = file_path,
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (anyDuplicated(rownames(x)) > 0L) {
    stop("Duplicated row names found in: ", file_path)
  }

  x
}


normalize_sample_ids <- function(x) {
  # Removes the automatic R prefix only when X is followed by a number.
  # With check.names = FALSE this normally has no effect, but it also
  # supports files previously read/written with modified sample names.
  sub("^X(?=[0-9])", "", x, perl = TRUE)
}


find_metadata_column <- function(metadata, candidates, variable_label) {
  metadata_names_lower <- tolower(colnames(metadata))
  candidate_names_lower <- tolower(candidates)

  matched_positions <- match(
    candidate_names_lower,
    metadata_names_lower,
    nomatch = 0L
  )
  matched_positions <- matched_positions[matched_positions > 0L]

  if (length(matched_positions) == 0L) {
    stop(
      "No metadata column was found for ", variable_label, ". ",
      "Tried: ", paste(candidates, collapse = ", "), ". ",
      "Available columns: ", paste(colnames(metadata), collapse = ", ")
    )
  }

  colnames(metadata)[matched_positions[1L]]
}


load_amplicon_data <- function(amplicon) {
  input_dir <- input_dirs[[amplicon]]
  base_name <- base_by_amplicon[[amplicon]]

  otu_file <- file.path(
    input_dir,
    paste("otu.table", data_name, "txt", sep = ".")
  )
  metadata_file <- file.path(
    input_dir,
    paste("metadata.table", data_name, "txt", sep = ".")
  )
  taxonomy_file <- file.path(
    input_dir,
    paste("taxa.table", data_name, base_name, "txt", sep = ".")
  )

  message("\nLoading ", amplicon, " data from: ", input_dir)

  otu <- read_table_with_rownames(otu_file)
  metadata <- read_table_with_rownames(metadata_file)

  taxonomy <- NULL
  if (file.exists(taxonomy_file)) {
    taxonomy <- read_table_with_rownames(taxonomy_file)
  } else {
    warning(
      "Taxonomy file was not found. PERMANOVA can still run because taxonomy ",
      "is not used in the distance calculation: ", taxonomy_file
    )
  }

  colnames(otu) <- normalize_sample_ids(colnames(otu))
  rownames(metadata) <- normalize_sample_ids(rownames(metadata))

  otu_matrix <- as.matrix(otu)
  suppressWarnings(storage.mode(otu_matrix) <- "numeric")

  if (anyNA(otu_matrix)) {
    stop(
      "The OTU table contains non-numeric or missing values after conversion: ",
      otu_file
    )
  }

  if (any(otu_matrix < 0)) {
    stop("The OTU table contains negative values: ", otu_file)
  }

  sampling_col <- find_metadata_column(
    metadata,
    sampling_column_candidates,
    "sampling"
  )
  treatment_col <- find_metadata_column(
    metadata,
    treatment_column_candidates,
    "treatment"
  )
  compartment_col <- find_metadata_column(
    metadata,
    compartment_column_candidates,
    "compartment"
  )

  # Preserve all original metadata columns and add standardized columns.
  metadata$Sampling <- trimws(as.character(metadata[[sampling_col]]))
  metadata$Treatment <- trimws(as.character(metadata[[treatment_col]]))
  metadata$Compartment <- trimws(as.character(metadata[[compartment_col]]))

  metadata$Sampling[metadata$Sampling == ""] <- NA_character_
  metadata$Treatment[metadata$Treatment == ""] <- NA_character_
  metadata$Compartment[metadata$Compartment == ""] <- NA_character_

  common_samples <- intersect(colnames(otu_matrix), rownames(metadata))

  if (length(common_samples) < 3L) {
    stop(
      "Fewer than three sample IDs match between OTU and metadata tables for ",
      amplicon, ".\n",
      "Example OTU IDs: ", paste(head(colnames(otu_matrix)), collapse = ", "), "\n",
      "Example metadata IDs: ", paste(head(rownames(metadata)), collapse = ", ")
    )
  }

  unmatched_otu <- setdiff(colnames(otu_matrix), rownames(metadata))
  unmatched_metadata <- setdiff(rownames(metadata), colnames(otu_matrix))

  if (length(unmatched_otu) > 0L) {
    warning(
      amplicon, ": ", length(unmatched_otu),
      " OTU-table samples have no metadata and will be excluded."
    )
  }

  if (length(unmatched_metadata) > 0L) {
    warning(
      amplicon, ": ", length(unmatched_metadata),
      " metadata samples have no OTU counts and will be excluded."
    )
  }

  # The same order is imposed explicitly.
  otu_matrix <- otu_matrix[, common_samples, drop = FALSE]
  metadata <- metadata[common_samples, , drop = FALSE]

  stopifnot(identical(colnames(otu_matrix), rownames(metadata)))

  list(
    otu = otu_matrix,
    metadata = metadata,
    taxonomy = taxonomy,
    input_dir = input_dir
  )
}


prepare_analysis_dataset <- function(otu, metadata, soil_mode, amplicon) {
  metadata <- metadata[colnames(otu), , drop = FALSE]

  # Keep only requested sampling times and compartments.
  metadata$Sampling <- factor(
    metadata$Sampling,
    levels = sampling_levels
  )
  metadata$Compartment <- factor(
    metadata$Compartment,
    levels = compartment_levels
  )

  # Unrequested or missing treatments are retained as NA so they can still
  # participate in compartment-only analyses, particularly soil samples.
  treatment_values <- as.character(metadata$Treatment)
  treatment_values[!treatment_values %in% treatment_levels] <- NA_character_
  metadata$Treatment <- factor(
    treatment_values,
    levels = treatment_levels
  )

  valid_design <- !is.na(metadata$Sampling) & !is.na(metadata$Compartment)

  if (sum(!valid_design) > 0L) {
    warning(
      amplicon, " / ", soil_mode, ": ", sum(!valid_design),
      " samples were removed because sampling or compartment did not match ",
      "the configured levels."
    )
  }

  metadata <- metadata[valid_design, , drop = FALSE]
  otu <- otu[, rownames(metadata), drop = FALSE]

  if (soil_mode == "exclude") {
    keep_soil <- as.character(metadata$Compartment) != "soil"
  } else if (soil_mode == "include") {
    keep_soil <- rep(TRUE, nrow(metadata))
  } else {
    stop("Unknown soil mode: ", soil_mode)
  }

  metadata <- metadata[keep_soil, , drop = FALSE]
  otu <- otu[, rownames(metadata), drop = FALSE]

  # Remove low-depth samples.
  sample_depth <- colSums(otu)
  keep_depth <- sample_depth >= min_reads

  if (sum(!keep_depth) > 0L) {
    warning(
      amplicon, " / ", soil_mode, ": ", sum(!keep_depth),
      " samples with fewer than ", min_reads, " reads were removed."
    )
  }

  otu <- otu[, keep_depth, drop = FALSE]
  metadata <- metadata[colnames(otu), , drop = FALSE]
  sample_depth <- sample_depth[keep_depth]

  if (ncol(otu) < 3L) {
    stop(
      amplicon, " / ", soil_mode,
      ": fewer than three samples remain after filtering."
    )
  }

  # Samples in rows, OTUs/ASVs in columns.
  community <- t(otu)

  # Remove taxa absent from every retained sample.
  community <- community[, colSums(community) > 0, drop = FALSE]

  if (ncol(community) == 0L) {
    stop(amplicon, " / ", soil_mode, ": no non-zero taxa remain.")
  }

  if (normalization == "rarefy") {
    rarefaction_depth <- min(rowSums(community))

    if (rarefaction_depth <= 0L) {
      stop(amplicon, " / ", soil_mode, ": invalid rarefaction depth.")
    }

    set.seed(random_seed)
    community <- vegan::rrarefy(
      community,
      sample = rarefaction_depth
    )
  } else if (normalization == "relative") {
    rarefaction_depth <- NA_integer_
    community <- vegan::decostand(
      community,
      method = "total",
      MARGIN = 1
    )
  } else {
    stop(
      "Unknown normalization: ", normalization,
      ". Use 'rarefy' or 'relative'."
    )
  }

  # Remove any taxa that became zero after rarefaction.
  community <- community[, colSums(community) > 0, drop = FALSE]

  metadata <- droplevels(metadata[rownames(community), , drop = FALSE])
  stopifnot(identical(rownames(community), rownames(metadata)))

  sample_information <- data.frame(
    sample_id = rownames(metadata),
    total_reads_before_normalization = as.numeric(
      sample_depth[rownames(metadata)]
    ),
    Sampling = as.character(metadata$Sampling),
    Treatment = as.character(metadata$Treatment),
    Compartment = as.character(metadata$Compartment),
    stringsAsFactors = FALSE
  )

  list(
    community = community,
    metadata = metadata,
    sample_information = sample_information,
    rarefaction_depth = rarefaction_depth
  )
}


make_status_row <- function(
    amplicon,
    soil_mode,
    scope,
    sampling_subset,
    analysis_id,
    model_formula,
    status,
    detail,
    n_samples = NA_integer_) {

  data.frame(
    amplicon = amplicon,
    soil_mode = soil_mode,
    scope = scope,
    sampling_subset = sampling_subset,
    analysis_id = analysis_id,
    model_formula = model_formula,
    status = status,
    detail = detail,
    n_samples = n_samples,
    stringsAsFactors = FALSE
  )
}


run_permanova_model <- function(
    community,
    metadata,
    variables,
    model_kind = c("additive", "interaction"),
    amplicon,
    soil_mode,
    scope,
    sampling_subset,
    analysis_id) {

  model_kind <- match.arg(model_kind)

  rhs <- if (model_kind == "interaction") {
    paste(variables, collapse = " * ")
  } else {
    paste(variables, collapse = " + ")
  }

  model_formula_text <- paste("distance ~", rhs)

  keep <- complete.cases(metadata[, variables, drop = FALSE])
  metadata_sub <- metadata[keep, , drop = FALSE]
  community_sub <- community[keep, , drop = FALSE]

  for (variable in variables) {
    metadata_sub[[variable]] <- droplevels(
      factor(metadata_sub[[variable]])
    )
  }

  insufficient_variables <- variables[
    vapply(
      metadata_sub[, variables, drop = FALSE],
      function(x) nlevels(x) < 2L,
      logical(1)
    )
  ]

  if (nrow(metadata_sub) < 3L) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "skipped",
      "Fewer than three complete samples were available.",
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  if (length(insufficient_variables) > 0L) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "skipped",
      paste(
        "These variables had fewer than two observed levels:",
        paste(insufficient_variables, collapse = ", ")
      ),
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  # Warn about levels represented by a single sample.
  singleton_details <- character(0)
  for (variable in variables) {
    counts <- table(metadata_sub[[variable]])
    singleton_levels <- names(counts[counts < 2L])
    if (length(singleton_levels) > 0L) {
      singleton_details <- c(
        singleton_details,
        paste0(variable, "=", paste(singleton_levels, collapse = ","))
      )
    }
  }

  distance_object <- vegan::vegdist(
    community_sub,
    method = distance_method,
    binary = binary_bray
  )

  if (any(!is.finite(as.numeric(distance_object)))) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "skipped",
      "The distance matrix contained non-finite values.",
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  # The displayed formula uses the generic label "distance", while the
  # executable formula must refer to the local R object distance_object.
  executable_formula_text <- paste("distance_object ~", rhs)
  formula_object <- as.formula(executable_formula_text)
  environment(formula_object) <- environment()

  strata_vector <- NULL
  if (!is.null(strata_column)) {
    if (!strata_column %in% colnames(metadata_sub)) {
      stop(
        "strata_column = '", strata_column,
        "' is not present in the metadata."
      )
    }
    strata_vector <- factor(metadata_sub[[strata_column]])
  }

  test_by <- if (model_kind == "interaction") "terms" else "margin"

  set.seed(random_seed)

  fit <- tryCatch(
    vegan::adonis2(
      formula = formula_object,
      data = metadata_sub,
      permutations = n_permutations,
      by = test_by,
      strata = strata_vector
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "failed",
      conditionMessage(fit),
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  fit_table <- data.frame(
    term = rownames(fit),
    as.data.frame(fit, check.names = FALSE),
    row.names = NULL,
    check.names = FALSE
  )

  result_metadata <- data.frame(
    amplicon = rep(amplicon, nrow(fit_table)),
    soil_mode = rep(soil_mode, nrow(fit_table)),
    scope = rep(scope, nrow(fit_table)),
    sampling_subset = rep(sampling_subset, nrow(fit_table)),
    analysis_id = rep(analysis_id, nrow(fit_table)),
    model_kind = rep(model_kind, nrow(fit_table)),
    model_formula = rep(model_formula_text, nrow(fit_table)),
    test_by = rep(test_by, nrow(fit_table)),
    n_samples = rep(nrow(metadata_sub), nrow(fit_table)),
    permutations = rep(n_permutations, nrow(fit_table)),
    distance = rep(distance_method, nrow(fit_table)),
    binary = rep(binary_bray, nrow(fit_table)),
    normalization = rep(normalization, nrow(fit_table)),
    stringsAsFactors = FALSE
  )

  result <- cbind(result_metadata, fit_table)

  detail <- if (length(singleton_details) > 0L) {
    paste(
      "Completed, but singleton factor levels were present:",
      paste(singleton_details, collapse = "; ")
    )
  } else {
    "Completed."
  }

  status <- make_status_row(
    amplicon, soil_mode, scope, sampling_subset, analysis_id,
    model_formula_text, "completed", detail, nrow(metadata_sub)
  )

  list(result = result, status = status)
}


run_dispersion_test <- function(
    community,
    metadata,
    grouping_variable,
    amplicon,
    soil_mode,
    scope,
    sampling_subset,
    analysis_id) {

  keep <- !is.na(metadata[[grouping_variable]])
  metadata_sub <- metadata[keep, , drop = FALSE]
  community_sub <- community[keep, , drop = FALSE]
  group <- droplevels(factor(metadata_sub[[grouping_variable]]))

  model_formula_text <- paste("dispersion ~", grouping_variable)

  if (nlevels(group) < 2L || nrow(metadata_sub) < 3L) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "skipped",
      "Fewer than two groups or fewer than three samples were available.",
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  group_counts <- table(group)

  if (any(group_counts < 2L)) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "skipped",
      paste(
        "PERMDISP requires replicated groups. Counts:",
        paste(names(group_counts), group_counts, sep = "=", collapse = "; ")
      ),
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  distance_object <- vegan::vegdist(
    community_sub,
    method = distance_method,
    binary = binary_bray
  )

  dispersion <- tryCatch(
    vegan::betadisper(
      distance_object,
      group = group,
      type = "median",
      bias.adjust = TRUE
    ),
    error = function(e) e
  )

  if (inherits(dispersion, "error")) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "failed",
      conditionMessage(dispersion),
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  set.seed(random_seed)

  dispersion_test <- tryCatch(
    vegan::permutest(
      dispersion,
      permutations = n_permutations
    ),
    error = function(e) e
  )

  if (inherits(dispersion_test, "error")) {
    status <- make_status_row(
      amplicon, soil_mode, scope, sampling_subset, analysis_id,
      model_formula_text, "failed",
      conditionMessage(dispersion_test),
      nrow(metadata_sub)
    )
    return(list(result = NULL, status = status))
  }

  dispersion_table <- data.frame(
    term = rownames(dispersion_test$tab),
    as.data.frame(dispersion_test$tab, check.names = FALSE),
    row.names = NULL,
    check.names = FALSE
  )

  result_metadata <- data.frame(
    amplicon = rep(amplicon, nrow(dispersion_table)),
    soil_mode = rep(soil_mode, nrow(dispersion_table)),
    scope = rep(scope, nrow(dispersion_table)),
    sampling_subset = rep(sampling_subset, nrow(dispersion_table)),
    analysis_id = rep(analysis_id, nrow(dispersion_table)),
    grouping_variable = rep(grouping_variable, nrow(dispersion_table)),
    n_samples = rep(nrow(metadata_sub), nrow(dispersion_table)),
    group_counts = rep(
      paste(names(group_counts), group_counts, sep = "=", collapse = "; "),
      nrow(dispersion_table)
    ),
    permutations = rep(n_permutations, nrow(dispersion_table)),
    distance = rep(distance_method, nrow(dispersion_table)),
    binary = rep(binary_bray, nrow(dispersion_table)),
    stringsAsFactors = FALSE
  )

  result <- cbind(result_metadata, dispersion_table)

  status <- make_status_row(
    amplicon, soil_mode, scope, sampling_subset, analysis_id,
    model_formula_text, "completed", "Completed.", nrow(metadata_sub)
  )

  list(result = result, status = status)
}


run_soil_vs_each_compartment <- function(
    community,
    metadata,
    amplicon,
    soil_mode,
    scope,
    sampling_subset) {

  compartments_present <- unique(
    as.character(metadata$Compartment[!is.na(metadata$Compartment)])
  )

  other_compartments <- setdiff(compartments_present, "soil")

  if (!"soil" %in% compartments_present || length(other_compartments) == 0L) {
    return(NULL)
  }

  pairwise_results <- list()
  pair_index <- 1L

  for (other_compartment in other_compartments) {
    keep <- as.character(metadata$Compartment) %in%
      c("soil", other_compartment)

    metadata_sub <- droplevels(metadata[keep, , drop = FALSE])
    community_sub <- community[keep, , drop = FALSE]

    group_counts <- table(metadata_sub$Compartment)

    if (
      length(group_counts) < 2L ||
      any(group_counts < 2L) ||
      nrow(metadata_sub) < 4L
    ) {
      next
    }

    distance_object <- vegan::vegdist(
      community_sub,
      method = distance_method,
      binary = binary_bray
    )

    strata_vector <- NULL
    if (!is.null(strata_column)) {
      if (!strata_column %in% colnames(metadata_sub)) {
        stop(
          "strata_column = '", strata_column,
          "' is not present in the metadata."
        )
      }
      strata_vector <- factor(metadata_sub[[strata_column]])
    }

    set.seed(random_seed)

    fit <- vegan::adonis2(
      distance_object ~ Compartment,
      data = metadata_sub,
      permutations = n_permutations,
      by = "margin",
      strata = strata_vector
    )

    term_row <- fit[rownames(fit) == "Compartment", , drop = FALSE]

    pairwise_results[[pair_index]] <- data.frame(
      amplicon = amplicon,
      soil_mode = soil_mode,
      scope = scope,
      sampling_subset = sampling_subset,
      comparison = paste("soil", "vs", other_compartment),
      compartment_1 = "soil",
      compartment_2 = other_compartment,
      n_soil = unname(group_counts["soil"]),
      n_other = unname(group_counts[other_compartment]),
      Df = term_row[["Df"]],
      SumOfSqs = term_row[["SumOfSqs"]],
      R2 = term_row[["R2"]],
      F = term_row[["F"]],
      p_value = term_row[["Pr(>F)"]],
      permutations = n_permutations,
      distance = distance_method,
      binary = binary_bray,
      normalization = normalization,
      stringsAsFactors = FALSE
    )

    pair_index <- pair_index + 1L
  }

  if (length(pairwise_results) == 0L) {
    return(NULL)
  }

  pairwise_table <- do.call(rbind, pairwise_results)
  pairwise_table$p_adjust_BH <- p.adjust(
    pairwise_table$p_value,
    method = "BH"
  )

  pairwise_table
}


write_tsv <- function(x, file_path) {
  write.table(
    x,
    file = file_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}


# ==============================================================================
# 3. RUN ANALYSES
# ==============================================================================

all_permanova_results <- list()
all_dispersion_results <- list()
all_soil_pairwise_results <- list()
all_status_rows <- list()

permanova_index <- 1L
dispersion_index <- 1L
soil_pairwise_index <- 1L
status_index <- 1L


for (amplicon in amplicons_to_run) {
  loaded <- load_amplicon_data(amplicon)

  for (soil_mode in soil_modes) {
    message("\n============================================================")
    message("Running: ", amplicon, " / soil mode = ", soil_mode)
    message("============================================================")

    analysis_dir <- file.path(
      output_root,
      amplicon,
      paste0(soil_mode, "_soil")
    )
    dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)

    prepared <- prepare_analysis_dataset(
      otu = loaded$otu,
      metadata = loaded$metadata,
      soil_mode = soil_mode,
      amplicon = amplicon
    )

    community <- prepared$community
    metadata <- prepared$metadata

    write_tsv(
      prepared$sample_information,
      file.path(analysis_dir, "samples_used.tsv")
    )

    sample_count_table <- as.data.frame(
      table(
        Sampling = metadata$Sampling,
        Treatment = metadata$Treatment,
        Compartment = metadata$Compartment,
        useNA = "ifany"
      ),
      stringsAsFactors = FALSE
    )
    sample_count_table <- sample_count_table[
      sample_count_table$Freq > 0L,
      ,
      drop = FALSE
    ]
    write_tsv(
      sample_count_table,
      file.path(analysis_dir, "sample_counts_by_design.tsv")
    )

    normalization_summary <- data.frame(
      amplicon = amplicon,
      soil_mode = soil_mode,
      n_samples = nrow(community),
      n_taxa = ncol(community),
      normalization = normalization,
      rarefaction_depth = prepared$rarefaction_depth,
      min_reads_filter = min_reads,
      distance = distance_method,
      binary = binary_bray,
      permutations = n_permutations,
      stringsAsFactors = FALSE
    )
    write_tsv(
      normalization_summary,
      file.path(analysis_dir, "analysis_parameters.tsv")
    )

    # --------------------------------------------------------------------------
    # 3A. GLOBAL PERMANOVA MODELS
    # --------------------------------------------------------------------------

    global_model_specs <- list(
      list(
        id = "global_sampling",
        variables = c("Sampling"),
        kind = "additive"
      ),
      list(
        id = "global_treatment",
        variables = c("Treatment"),
        kind = "additive"
      ),
      list(
        id = "global_compartment",
        variables = c("Compartment"),
        kind = "additive"
      ),
      list(
        id = "global_adjusted",
        variables = c("Sampling", "Treatment", "Compartment"),
        kind = "additive"
      )
    )

    if (run_global_three_way_interaction) {
      global_model_specs[[length(global_model_specs) + 1L]] <- list(
        id = "global_interaction",
        variables = c("Sampling", "Treatment", "Compartment"),
        kind = "interaction"
      )
    }

    for (spec in global_model_specs) {
      model_output <- run_permanova_model(
        community = community,
        metadata = metadata,
        variables = spec$variables,
        model_kind = spec$kind,
        amplicon = amplicon,
        soil_mode = soil_mode,
        scope = "global",
        sampling_subset = "all",
        analysis_id = spec$id
      )

      all_status_rows[[status_index]] <- model_output$status
      status_index <- status_index + 1L

      if (!is.null(model_output$result)) {
        write_tsv(
          model_output$result,
          file.path(
            analysis_dir,
            paste0("PERMANOVA_", spec$id, ".tsv")
          )
        )

        all_permanova_results[[permanova_index]] <- model_output$result
        permanova_index <- permanova_index + 1L
      }
    }

    # --------------------------------------------------------------------------
    # 3B. GLOBAL PERMDISP CHECKS
    # --------------------------------------------------------------------------

    for (grouping_variable in c("Sampling", "Treatment", "Compartment")) {
      dispersion_output <- run_dispersion_test(
        community = community,
        metadata = metadata,
        grouping_variable = grouping_variable,
        amplicon = amplicon,
        soil_mode = soil_mode,
        scope = "global",
        sampling_subset = "all",
        analysis_id = paste0(
          "global_dispersion_",
          tolower(grouping_variable)
        )
      )

      all_status_rows[[status_index]] <- dispersion_output$status
      status_index <- status_index + 1L

      if (!is.null(dispersion_output$result)) {
        write_tsv(
          dispersion_output$result,
          file.path(
            analysis_dir,
            paste0(
              "PERMDISP_global_",
              tolower(grouping_variable),
              ".tsv"
            )
          )
        )

        all_dispersion_results[[dispersion_index]] <-
          dispersion_output$result
        dispersion_index <- dispersion_index + 1L
      }
    }

    # --------------------------------------------------------------------------
    # 3C. ANALYSES WITHIN EACH SAMPLING TIME
    # --------------------------------------------------------------------------

    for (sampling_value in sampling_levels) {
      keep_sampling <- !is.na(metadata$Sampling) &
        as.character(metadata$Sampling) == sampling_value

      metadata_sampling <- droplevels(
        metadata[keep_sampling, , drop = FALSE]
      )
      community_sampling <- community[keep_sampling, , drop = FALSE]

      if (nrow(metadata_sampling) < 3L) {
        all_status_rows[[status_index]] <- make_status_row(
          amplicon = amplicon,
          soil_mode = soil_mode,
          scope = "within_sampling",
          sampling_subset = sampling_value,
          analysis_id = paste0(sampling_value, "_all_models"),
          model_formula = "not fitted",
          status = "skipped",
          detail = "Fewer than three samples were available.",
          n_samples = nrow(metadata_sampling)
        )
        status_index <- status_index + 1L
        next
      }

      sampling_dir <- file.path(analysis_dir, sampling_value)
      dir.create(sampling_dir, recursive = TRUE, showWarnings = FALSE)

      sampling_model_specs <- list(
        list(
          id = paste0(sampling_value, "_treatment"),
          variables = c("Treatment"),
          kind = "additive"
        ),
        list(
          id = paste0(sampling_value, "_compartment"),
          variables = c("Compartment"),
          kind = "additive"
        ),
        list(
          id = paste0(sampling_value, "_adjusted"),
          variables = c("Treatment", "Compartment"),
          kind = "additive"
        )
      )

      if (run_within_sampling_interaction) {
        sampling_model_specs[[length(sampling_model_specs) + 1L]] <- list(
          id = paste0(sampling_value, "_interaction"),
          variables = c("Treatment", "Compartment"),
          kind = "interaction"
        )
      }

      for (spec in sampling_model_specs) {
        model_output <- run_permanova_model(
          community = community_sampling,
          metadata = metadata_sampling,
          variables = spec$variables,
          model_kind = spec$kind,
          amplicon = amplicon,
          soil_mode = soil_mode,
          scope = "within_sampling",
          sampling_subset = sampling_value,
          analysis_id = spec$id
        )

        all_status_rows[[status_index]] <- model_output$status
        status_index <- status_index + 1L

        if (!is.null(model_output$result)) {
          write_tsv(
            model_output$result,
            file.path(
              sampling_dir,
              paste0("PERMANOVA_", spec$id, ".tsv")
            )
          )

          all_permanova_results[[permanova_index]] <-
            model_output$result
          permanova_index <- permanova_index + 1L
        }
      }

      # PERMDISP within sampling
      for (grouping_variable in c("Treatment", "Compartment")) {
        dispersion_output <- run_dispersion_test(
          community = community_sampling,
          metadata = metadata_sampling,
          grouping_variable = grouping_variable,
          amplicon = amplicon,
          soil_mode = soil_mode,
          scope = "within_sampling",
          sampling_subset = sampling_value,
          analysis_id = paste0(
            sampling_value,
            "_dispersion_",
            tolower(grouping_variable)
          )
        )

        all_status_rows[[status_index]] <- dispersion_output$status
        status_index <- status_index + 1L

        if (!is.null(dispersion_output$result)) {
          write_tsv(
            dispersion_output$result,
            file.path(
              sampling_dir,
              paste0(
                "PERMDISP_",
                sampling_value,
                "_",
                tolower(grouping_variable),
                ".tsv"
              )
            )
          )

          all_dispersion_results[[dispersion_index]] <-
            dispersion_output$result
          dispersion_index <- dispersion_index + 1L
        }
      }

      # Soil vs each compartment within sampling
      if (soil_mode == "include" && run_soil_pairwise) {
        soil_pairwise <- run_soil_vs_each_compartment(
          community = community_sampling,
          metadata = metadata_sampling,
          amplicon = amplicon,
          soil_mode = soil_mode,
          scope = "within_sampling",
          sampling_subset = sampling_value
        )

        if (!is.null(soil_pairwise)) {
          write_tsv(
            soil_pairwise,
            file.path(
              sampling_dir,
              paste0(
                "PERMANOVA_",
                sampling_value,
                "_soil_vs_each_compartment.tsv"
              )
            )
          )

          all_soil_pairwise_results[[soil_pairwise_index]] <-
            soil_pairwise
          soil_pairwise_index <- soil_pairwise_index + 1L
        }
      }
    }

    # --------------------------------------------------------------------------
    # 3D. GLOBAL SOIL VS EACH COMPARTMENT
    # --------------------------------------------------------------------------

    if (soil_mode == "include" && run_soil_pairwise) {
      soil_pairwise_global <- run_soil_vs_each_compartment(
        community = community,
        metadata = metadata,
        amplicon = amplicon,
        soil_mode = soil_mode,
        scope = "global",
        sampling_subset = "all"
      )

      if (!is.null(soil_pairwise_global)) {
        write_tsv(
          soil_pairwise_global,
          file.path(
            analysis_dir,
            "PERMANOVA_global_soil_vs_each_compartment.tsv"
          )
        )

        all_soil_pairwise_results[[soil_pairwise_index]] <-
          soil_pairwise_global
        soil_pairwise_index <- soil_pairwise_index + 1L
      }
    }
  }
}


# ==============================================================================
# 4. COMBINED OUTPUT TABLES
# ==============================================================================

if (length(all_permanova_results) > 0L) {
  combined_permanova <- do.call(rbind, all_permanova_results)
  write_tsv(
    combined_permanova,
    file.path(output_root, "PERMANOVA_all_results.tsv")
  )
}

if (length(all_dispersion_results) > 0L) {
  combined_dispersion <- do.call(rbind, all_dispersion_results)
  write_tsv(
    combined_dispersion,
    file.path(output_root, "PERMDISP_all_results.tsv")
  )
}

if (length(all_soil_pairwise_results) > 0L) {
  combined_soil_pairwise <- do.call(rbind, all_soil_pairwise_results)
  write_tsv(
    combined_soil_pairwise,
    file.path(output_root, "PERMANOVA_soil_pairwise_all_results.tsv")
  )
}

if (length(all_status_rows) > 0L) {
  combined_status <- do.call(rbind, all_status_rows)
  write_tsv(
    combined_status,
    file.path(output_root, "analysis_status_log.tsv")
  )
}

capture.output(
  sessionInfo(),
  file = file.path(output_root, "sessionInfo.txt")
)

message("\nPERMANOVA workflow completed.")
message("Results were written to: ", output_root)
