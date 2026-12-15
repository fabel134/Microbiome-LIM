# =============================================================================
#  CONFIGURACIÓN — Diversidad alfa y beta ampliada (SynComs, Agave marmorata)
#  ---------------------------------------------------------------------------
#  TODOS los parámetros editables están en este archivo. El script principal
#  (5.-DiversityAnalysis-T12-ITS-16S-extended.R) lo carga con source().
#  Los valores marcados como [ORIGINAL] reproducen el criterio del script
#  5.-DiversityAnalysis-T12-ITS-16S.R; cámbialos solo si sabes por qué.
# =============================================================================

cfg <- list()

# ---------------------------------------------------------------- Rutas -----
# Las rutas se leen de variables de entorno (ver syncom-a-marmorata/paths.example.env)
env_path <- function(var) {
  p <- Sys.getenv(var, unset = "")
  if (!nzchar(p)) stop("Falta la variable de entorno ", var, ". Copia ",
                       "syncom-a-marmorata/paths.example.env a paths.env, edítalo y cárgalo ",
                       "(bash: set -a; source paths.env; set +a | R: readRenviron('paths.env')).",
                       call. = FALSE)
  path.expand(p)
}

# Carpeta raíz de resultados. Cada corrida crea run-001, run-002, ... dentro
# de ella, de modo que NUNCA se sobrescriben resultados anteriores.
cfg$output_root <- file.path(env_path("SYNCOM_RESULTS_DIR"), "diversity-extended")

# Carpetas de entrada [ORIGINAL: ~/paper/16s/result y ~/paper/its/result]
cfg$input_dir <- c("16S"  = env_path("SYNCOM_16S_DIR"),
                   "ITS2" = env_path("SYNCOM_ITS_DIR"))
cfg$data_name <- "abel"                 # otu.table.<data_name>.txt, metadata.table.<data_name>.txt
cfg$amplicons <- c("16S", "ITS2")       # bacterias y hongos se analizan por separado
cfg$id_column <- c("16S" = "ID_seq_16s", "ITS2" = "ID_seq_ITS")

# Limpieza de nombres de columnas de la tabla OTU.
# [ORIGINAL] "all"    = gsub("X", "", ...) -> quita TODAS las X del nombre.
#            "leading"= quita solo la X que read.delim antepone a nombres que
#                       empiezan con número (más seguro si algún ID contiene X).
cfg$strip_x <- "all"

# -------------------------------------------------------------- Filtros -----
# [ORIGINAL] 16S excluía T0; ITS no excluía ningún muestreo.
cfg$exclude_sampling    <- list("16S" = c("T0"), "ITS2" = character(0))
# Compartimentos: el script original los iba activando/desactivando a mano;
# para esta ampliación se incluyen TODOS (lo exige el análisis por región).
cfg$exclude_compartment <- list("16S" = character(0), "ITS2" = character(0))
# Tratamientos incluidos en ESTA corrida. Los de interés principal son
# MOCK, PFC y PFCS; EV y CAMP (volátiles) se añaden para ver su comportamiento.
cfg$treatments_keep <- c("MOCK", "PFC", "PFCS", "EV", "CAMP")
cfg$treatments_core <- c("MOCK", "PFC", "PFCS")   # solo para el registro de profundidad

# ---------------------------------------------------------- Rarefacción -----
cfg$rarefy_seed  <- 23171341   # [ORIGINAL]
cfg$rarefy_depth <- "min"      # [ORIGINAL] "min" = mínimo de lecturas de las muestras incluidas;
                               # o un entero fijo (las muestras con menos lecturas se excluyen)

# --------------------------------------------------------- Diversidad beta --
# [ORIGINAL] abundancia relativa (%) -> log10(x + 1) -> sqrt -> Bray-Curtis binary = TRUE
cfg$bray_binary <- TRUE
cfg$nmds_k      <- 2           # [ORIGINAL] monoMDS() con valores por defecto (k = 2)
cfg$nmds_seed   <- 23171341
# Diagnóstico de óptimos locales: metaMDS con varios arranques aleatorios
# SOLO para comparar el stress (no cambia las figuras). 0 = desactivar.
cfg$nmds_check_tries <- 20
cfg$min_n_ordination <- 5      # mínimo de muestras para calcular una ordenación nueva

cfg$perm_n    <- 1000          # [ORIGINAL] permutations = 1000
cfg$perm_seed <- 173612        # [ORIGINAL] set.seed(173612); se fija antes de CADA prueba

# ------------------------------------------------------ Estadística alfa ----
cfg$alpha_level     <- 0.05    # umbral para Shapiro-Wilk y Levene (Brown-Forsythe)
cfg$min_n_group     <- 3       # grupos con menos muestras se grafican pero se excluyen de la prueba
cfg$p_adjust_method <- "BH"    # [ORIGINAL] dunnTest(method = "bh")

# -------------------------------------------------------- Diseño ------------
# Columnas que identifican a la PLANTA (para detectar muestras pareadas).
# NULL = no hay identificador; las pruebas se marcan "dependencia desconocida".
# Ejemplo, si replica numera plantas dentro de tratamiento x muestreo x sitio:
#   cfg$plant_id_columns <- c("treatment", "sampling", "site", "replica")
# Revisa stats/<amplicón>/plant_id_check.tsv antes de activarlo.
cfg$plant_id_columns <- NULL
# Si varias muestras de una misma planta caen en un mismo grupo (pseudorreplicación):
#   "flag"       = solo se marca en las tablas
#   "plant_mean" = diversidad alfa promediada por planta antes de la prueba
cfg$pseudorep_action <- "flag"

# Las muestras de suelo no reciben tratamiento; si en los metadatos llevan
# etiqueta (p. ej. MOCK) contaminarían las pruebas de tratamiento.
cfg$soil_in_treatment_tests <- FALSE

# Regiones de la planta (categoría añadida; NO se fusionan abundancias)
cfg$region_map <- c(soil = "belowground", rhizosphere = "belowground",
                    root.endosphere = "belowground",
                    leaf.endosphere = "aerial", phyllosphere = "aerial")

cfg$factors           <- c("compartment", "treatment", "sampling", "site")
cfg$max_conditioning  <- 3     # máx. de variables que definen el subconjunto/panel
cfg$compartment_pairs <- TRUE  # comparaciones por pares de compartimentos (dentro y entre regiones)
cfg$global_models     <- TRUE  # PERMANOVA multifactorial global + modelos del script original

# ------------------------------------------------------------ Figuras -------
cfg$make_alpha_figures  <- TRUE
cfg$make_nmds_same      <- TRUE  # misma ordenación (de referencia) en paneles
cfg$make_nmds_new       <- TRUE  # ordenación nueva por panel
cfg$max_panels_per_page <- 12
cfg$panel_ncol          <- 4
cfg$annot_size          <- 3.6   # tamaño (mm) del texto estadístico en cada panel
cfg$pdf_compress        <- FALSE # [ORIGINAL] compress = F

# Orden de categorías [ORIGINAL pc] + regiones nuevas
cfg$level_order <- c("soil", "rhizosphere", "root.endosphere", "leaf.endosphere", "phyllosphere",
                     "T0", "T6", "T12M", "T12P",
                     "MOCK", "EV", "PFC", "PFCS", "CAMP",
                     "uno", "dos", "tres", "malla.sombra", "mono", "poli",
                     "belowground", "aerial")

# Paletas [ORIGINAL]. Las paletas sin nombre del script original se asignaban
# según los niveles presentes, por lo que un mismo tratamiento cambiaba de
# color entre figuras. Aquí se asignan UNA vez por conjunto de datos (en el
# orden de level_order) y se usan con nombre en todos los subconjuntos.
cfg$my_pal <- colorRampPalette(c("#024AAC", "#1DACA8", "#10B62F", "#E2E41C", "#F48F06",
                                 "#F2252C", "#D140B7", "grey80", "dimgrey"))
# Relleno de cajas por tratamiento [ORIGINAL MOCK/PFC/PFCS]; EV y CAMP toman
# los colores que les asignaba la paleta NMDS original con 5 tratamientos.
cfg$pal_treatment_box <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0",
                           EV = "#EB73B3", CAMP = "#F64971")
cfg$pal_nmds_compartment <- c("#231F20", "#744C28", "#F05A28", "#8BC43F", "#006738")
cfg$pal_nmds_treatment   <- c("#000000", "#EB73B3", "#21B087", "#2CB5C0", "#F64971")
cfg$pal_nmds_sampling    <- c("#000000", "#EB73B3", "#21B087", "#2CB5C0", "#F64971")
cfg$pal_region           <- c(belowground = "#744C28", aerial = "#8BC43F")   # nueva
cfg$pal_jitter_sampling  <- c(T0 = "gray70", T6 = "gray50", T12M = "gray30", T12P = "gray20")
cfg$shape_jitter_sampling <- c(T0 = 15, T6 = 16, T12M = 17, T12P = 18)
cfg$shapes_nmds_sampling    <- 15:18
cfg$shapes_nmds_compartment <- 15:20

# Tema [ORIGINAL]. Único cambio: size -> linewidth en element_rect (renombre
# de ggplot2 >= 3.4; el resultado visual es idéntico).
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
# Ajustes SOLO para el título y para figuras con varios paneles (tiras con
# 2-3 variables); las figuras originales reproducidas usan 'tema' tal cual.
tema_title <- ggplot2::theme(plot.title = ggplot2::element_text(size = 13, face = "bold", family = "sans"))
tema_multi <- ggplot2::theme(
  strip.text.x = ggplot2::element_text(size = 12, color = "black", face = "bold", family = "sans"),
  axis.text.x  = ggplot2::element_text(color = "black", size = 13, angle = 0, hjust = 0.5, vjust = 1.5, family = "sans"))
