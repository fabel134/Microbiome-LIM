# =============================================================================
#  CONFIGURATION — Extended alpha and beta diversity (SynComs, Agave marmorata)
#  ---------------------------------------------------------------------------
#  ALL editable parameters are in this file. The main script
#  (5.-DiversityAnalysis-T12-ITS-16S-extended.R) loads it with source().
#  Values marked [ORIGINAL] reproduce the choices of the script
#  5.-DiversityAnalysis-T12-ITS-16S.R; change them only if you know why.
# =============================================================================

cfg <- list()

# ---------------------------------------------------------------- Paths -----
# Paths are read from environment variables (see syncom-a-marmorata/paths.example.env)
env_path <- function(var) {
  p <- Sys.getenv(var, unset = "")
  if (!nzchar(p)) stop("Environment variable ", var, " is not set. Copy ",
                       "syncom-a-marmorata/paths.example.env to paths.env, edit it, and load it ",
                       "(bash: set -a; source paths.env; set +a | R: readRenviron('paths.env')).",
                       call. = FALSE)
  path.expand(p)
}

# Root results folder. Each run creates run-001, run-002, ... inside it,
# so earlier results are NEVER overwritten.
cfg$output_root <- file.path(env_path("SYNCOM_RESULTS_DIR"), "diversity-extended")

# Input folders [ORIGINAL: ~/paper/16s/result and ~/paper/its/result]
cfg$input_dir <- c("16S"  = env_path("SYNCOM_16S_DIR"),
                   "ITS2" = env_path("SYNCOM_ITS_DIR"))
cfg$data_name <- "abel"                 # otu.table.<data_name>.txt, metadata.table.<data_name>.txt
cfg$amplicons <- c("16S", "ITS2")       # bacteria and fungi are analysed separately
cfg$id_column <- c("16S" = "ID_seq_16s", "ITS2" = "ID_seq_ITS")

# Cleaning of the OTU table column names.
# [ORIGINAL] "all"    = gsub("X", "", ...) -> removes EVERY X from the name.
#            "leading"= removes only the X that read.delim adds to names that
#                       start with a digit (safer if an ID contains an X).
cfg$strip_x <- "all"

# -------------------------------------------------------------- Filters -----
# [ORIGINAL] 16S excluded T0; ITS excluded no sampling time.
cfg$exclude_sampling    <- list("16S" = c("T0"), "ITS2" = character(0))
# Compartments: the original script switched them on/off by hand;
# here ALL are included (the region analysis requires it).
cfg$exclude_compartment <- list("16S" = character(0), "ITS2" = character(0))
# Treatments included in THIS run. The main ones are
# MOCK, PFC and PFCS; EV and CAMP (volatiles) can be added to see how they behave.
cfg$treatments_keep <- c("MOCK", "PFC", "PFCS", "EV", "CAMP")
cfg$treatments_core <- c("MOCK", "PFC", "PFCS")   # only for the depth log

# ---------------------------------------------------------- Rarefaction -----
cfg$rarefy_seed  <- 23171341   # [ORIGINAL]
cfg$rarefy_depth <- "min"      # [ORIGINAL] "min" = minimum reads among the included samples;
                               # or a fixed integer (samples with fewer reads are excluded)

# --------------------------------------------------------- Beta diversity ---
# [ORIGINAL] relative abundance (%) -> log10(x + 1) -> sqrt -> Bray-Curtis binary = TRUE
cfg$bray_binary <- TRUE
cfg$nmds_k      <- 2           # [ORIGINAL] monoMDS() with default values (k = 2)
cfg$nmds_seed   <- 23171341
# Local-optimum diagnostic: metaMDS with several random starts,
# ONLY to compare stress (figures do not change). 0 = off.
cfg$nmds_check_tries <- 20
cfg$min_n_ordination <- 5      # minimum samples to compute a new ordination

cfg$perm_n    <- 1000          # [ORIGINAL] permutations = 1000
cfg$perm_seed <- 173612        # [ORIGINAL] set.seed(173612); set before EACH test

# ------------------------------------------------------ Alpha statistics ----
cfg$alpha_level     <- 0.05    # threshold for Shapiro-Wilk and Levene (Brown-Forsythe)
cfg$min_n_group     <- 3       # smaller groups are plotted but excluded from the test
cfg$p_adjust_method <- "BH"    # [ORIGINAL] dunnTest(method = "bh")

# -------------------------------------------------------- Design ------------
# Columns that identify the PLANT (to detect paired samples).
# NULL = no identifier; tests are flagged "unknown (no plant ID)".
# Example, if replica numbers plants within treatment x sampling x site:
#   cfg$plant_id_columns <- c("treatment", "sampling", "site", "replica")
# Check stats/<amplicon>/plant_id_check.tsv before turning it on.
cfg$plant_id_columns <- NULL
# If several samples of one plant fall in the same group (pseudoreplication):
#   "flag"       = only flagged in the tables
#   "plant_mean" = alpha diversity averaged per plant before the test
cfg$pseudorep_action <- "flag"

# Soil samples receive no treatment; if the metadata give them a
# label (e.g. MOCK) they would contaminate the treatment tests.
cfg$soil_in_treatment_tests <- FALSE

# Plant regions (added category; abundances are NOT merged)
cfg$region_map <- c(soil = "belowground", rhizosphere = "belowground",
                    root.endosphere = "belowground",
                    leaf.endosphere = "aerial", phyllosphere = "aerial")

cfg$factors           <- c("compartment", "treatment", "sampling", "site")
cfg$max_conditioning  <- 3     # max. variables defining the subset/panel
cfg$compartment_pairs <- TRUE  # pairwise compartment comparisons (within and between regions)
cfg$global_models     <- TRUE  # global multifactor PERMANOVA + models of the original script

# ------------------------------------------------------------ Figures -------
cfg$make_alpha_figures  <- TRUE
cfg$make_nmds_same      <- TRUE  # same (reference) ordination in panels
cfg$make_nmds_new       <- TRUE  # new ordination per panel
cfg$max_panels_per_page <- 12
cfg$panel_ncol          <- 4
cfg$annot_size          <- 3.6   # size (mm) of the statistics text in each panel
cfg$pdf_compress        <- FALSE # [ORIGINAL] compress = F

# Category order [ORIGINAL pc] + new regions
cfg$level_order <- c("soil", "rhizosphere", "root.endosphere", "leaf.endosphere", "phyllosphere",
                     "T0", "T6", "T12M", "T12P",
                     "MOCK", "EV", "PFC", "PFCS", "CAMP",
                     "uno", "dos", "tres", "malla.sombra", "mono", "poli",
                     "belowground", "aerial")

# Palettes [ORIGINAL]. The unnamed palettes of the original script were assigned
# by the levels present, so the same treatment changed
# colour between figures. Here they are assigned ONCE per data set (in the
# order of level_order) and used by name in every subset.
cfg$my_pal <- colorRampPalette(c("#024AAC", "#1DACA8", "#10B62F", "#E2E41C", "#F48F06",
                                 "#F2252C", "#D140B7", "grey80", "dimgrey"))
# Box fill by treatment [ORIGINAL MOCK/PFC/PFCS]; EV and CAMP take
# the colours the original NMDS palette gave them with 5 treatments.
cfg$pal_treatment_box <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0",
                           EV = "#EB73B3", CAMP = "#F64971")
cfg$pal_nmds_compartment <- c("#231F20", "#744C28", "#F05A28", "#8BC43F", "#006738")
cfg$pal_nmds_treatment   <- c("#000000", "#EB73B3", "#21B087", "#2CB5C0", "#F64971")
cfg$pal_nmds_sampling    <- c("#000000", "#EB73B3", "#21B087", "#2CB5C0", "#F64971")
cfg$pal_region           <- c(belowground = "#744C28", aerial = "#8BC43F")   # new
cfg$pal_jitter_sampling  <- c(T0 = "gray70", T6 = "gray50", T12M = "gray30", T12P = "gray20")
cfg$shape_jitter_sampling <- c(T0 = 15, T6 = 16, T12M = 17, T12P = 18)
cfg$shapes_nmds_sampling    <- 15:18
cfg$shapes_nmds_compartment <- 15:20

# Theme [ORIGINAL]. Only change: size -> linewidth in element_rect (a
# ggplot2 >= 3.4 rename; the figures look identical).
tema <- ggplot2::theme(
  axis.text.x = ggplot2::element_text(color = "black", size = 18, angle = 0, hjust = 0.5, vjust = 1.5, family = "sans"),
  axis.text.y = ggplot2::element_text(color = "black", size = 18, vjust = 1.5, family = "sans"),
  axis.title = ggplot2::element_text(color = "black", size = 18, face = "bold", family = "sans"),
  axis.title.x.bottom = ggplot2::element_blank(),
  panel.border = ggplot2::element_rect(color = "black", fill = NA),
  strip.text.x = ggplot2::element_text(size = 18, color = "black", face = "bold", family = "sans"),
  strip.text.y = ggplot2::element_text(size = 18, color = "black", face = "bold", family = "sans"),
  strip.placement = "outside", strip.background = ggplot2::element_rect(fill = "white"),
  panel.background = ggplot2::element_rect(fill = "white", colour = "white", linewidth = 0.8, linetype = "solid"),
  panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor.x = ggplot2::element_blank(),
  legend.position = "right", legend.text = ggplot2::element_text(color = "black", size = 18, family = "sans"),
  legend.direction = "vertical", legend.title = ggplot2::element_text(color = "black", size = 18, face = "bold", family = "sans"),
  legend.key.size = ggplot2::unit(0.4, "cm"))
# Adjustments ONLY for the title and multi-panel figures (strips with
# 2-3 variables); the reproduced original figures use 'tema' as is.
tema_title <- ggplot2::theme(plot.title = ggplot2::element_text(size = 13, face = "bold", family = "sans"))
tema_multi <- ggplot2::theme(
  strip.text.x = ggplot2::element_text(size = 12, color = "black", face = "bold", family = "sans"),
  axis.text.x  = ggplot2::element_text(color = "black", size = 13, angle = 0, hjust = 0.5, vjust = 1.5, family = "sans"))
