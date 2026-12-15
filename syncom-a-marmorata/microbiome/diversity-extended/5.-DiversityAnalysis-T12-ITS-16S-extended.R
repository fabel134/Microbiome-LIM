#!/usr/bin/env Rscript
# =============================================================================
#  5.-DiversityAnalysis-T12-ITS-16S-extended.R
#  Diversidad alfa (Shannon, riqueza) y beta (NMDS, PERMANOVA, PERMDISP)
#  ampliada para el experimento de SynComs en Agave marmorata.
#
#  Basado en 5.-DiversityAnalysis-T12-ITS-16S.R (se conserva sin cambios).
#  Mantiene la rarefacción, la transformación, la distancia, monoMDS, paletas,
#  tema y orden de categorías del original. Los parámetros están en
#  config-diversity-extended.R y las funciones en functions-diversity-extended.R
#
#  Uso (con paths.env cargado; ver syncom-a-marmorata/README.md), de preferencia
#  dentro de screen/tmux:
#     Rscript 5.-DiversityAnalysis-T12-ITS-16S-extended.R
#  o en RStudio: source("5.-DiversityAnalysis-T12-ITS-16S-extended.R")
# =============================================================================

get_script_dir <- function() {
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a)) return(dirname(normalizePath(sub("^--file=", "", a[1]))))
  for (i in rev(seq_len(sys.nframe()))) {          # source() desde RStudio o desde otra función
    of <- tryCatch(get("ofile", envir = sys.frame(i), inherits = FALSE), error = function(e) NULL)
    if (is.character(of)) return(dirname(normalizePath(of)))
  }
  getwd()                                          # si no se detecta: carpeta actual
}
script_dir <- get_script_dir()

suppressPackageStartupMessages({
  for (pk in c("ggplot2", "vegan", "permute", "FSA")) {
    if (!requireNamespace(pk, quietly = TRUE)) stop("Falta el paquete '", pk, "'. Instálalo en tu ambiente conda.")
    library(pk, character.only = TRUE)
  }
})
if (!requireNamespace("svglite", quietly = TRUE)) message("svglite no está instalado: se usará grDevices::svg().")

source(file.path(script_dir, "config-diversity-extended.R"), encoding = "UTF-8")
source(file.path(script_dir, "functions-diversity-extended.R"), encoding = "UTF-8")

run_dir   <- make_run_dir(cfg$output_root)
.LOG$file <- file.path(run_dir, "logs", "run_log.txt")
logmsg("Resultados en: ", run_dir)
invisible(file.copy(file.path(script_dir, c("5.-DiversityAnalysis-T12-ITS-16S-extended.R",
                                            "config-diversity-extended.R", "functions-diversity-extended.R")),
                    file.path(run_dir, "scripts"), overwrite = FALSE))
params <- data.frame(parameter = names(cfg), value = vapply(cfg, function(x)
  if (is.function(x)) "<function>" else paste(deparse(x, width.cutoff = 500L), collapse = " "), ""))
write_tsv(params, file.path(run_dir, "logs", "run_parameters.tsv"))

# =============================================================================
#  Sección "original": figuras y pruebas del script 5 original, corregidas
# =============================================================================
run_original_section <- function(amp, alpha, dist_all, base_ord, pals, fdir, sdir) {
  # --- (a) riqueza por compartimento y tratamiento [ORIGINAL sampling-richness.pdf]
  p <- ggplot(alpha, aes(x = compartment, y = richness, fill = treatment)) +
    geom_boxplot(colour = "black", linewidth = 1, outlier.shape = NA, alpha = 0.7) +
    geom_point(aes(colour = sampling), size = 2, alpha = 0.6,
               position = position_jitter(width = 0.2, height = 0, seed = 1)) +
    scale_fill_manual(values = pals$fill$treatment) +
    scale_colour_manual(values = cfg$pal_jitter_sampling) + tema
  f <- save_plot(p, file.path(fdir, paste0(amp, "_original_sampling-richness")), 15, 9, cfg, "cmyk")
  log_fig(list(file = f, amplicon = amp, figure_type = "original", metric = "richness", design_id = "original",
               scope = "all", focal = "compartment + treatment (fill)", conditioning = "ninguna",
               panels = "", n_samples = nrow(alpha), test = "ninguna (descriptiva)", ordination = ""))
  # --- (b) Shannon por tratamiento, paneles por compartimento [ORIGINAL ITS_sampling.shannon]
  #     Corrección: el original guardaba siempre "ITS_..." aunque se corriera 16S.
  p1 <- ggplot(alpha, aes(x = treatment, y = shannon, fill = treatment)) +
    geom_boxplot(colour = "black", linewidth = 0.7, outlier.shape = NA, alpha = 0.7) +
    geom_point(aes(shape = sampling, color = sampling), size = 3, alpha = 0.6,
               position = position_jitter(width = 0.2, height = 0, seed = 1)) +
    scale_shape_manual(values = cfg$shape_jitter_sampling) +
    scale_fill_manual(values = pals$fill$treatment) +
    scale_colour_manual(values = cfg$pal_jitter_sampling) +
    facet_grid(~compartment) + tema
  w1 <- max(10, 2.2 * nlevels(droplevels(alpha$compartment)) * max(1, nlevels(droplevels(alpha$treatment)) / 3))
  f <- save_plot(p1, file.path(fdir, paste0(amp, "_original_sampling-shannon")), w1, 10, cfg)   # ancho según n.º de paneles
  log_fig(list(file = f, amplicon = amp, figure_type = "original", metric = "shannon", design_id = "original",
               scope = "all", focal = "treatment", conditioning = "compartment (facet)", panels = "",
               n_samples = nrow(alpha), test = "ninguna (descriptiva)", ordination = ""))
  # --- (c) NMDS de todas las muestras [ORIGINAL NMDS.comparment / NMDS.treatment-1 / NMDS.sampling]
  if (isTRUE(base_ord$ok)) {
    s3 <- merge(base_ord$points, alpha, by = "sample")
    specs <- list(list("compartment", "sampling", 7, "NMDS.compartment", TRUE),
                  list("treatment", "sampling", 9, "NMDS.treatment-1", FALSE),
                  list("sampling", "compartment", 9, "NMDS.sampling", TRUE))
    for (sp in specs) {
      n <- ggplot(s3, aes(x = MDS1, y = MDS2, colour = .data[[sp[[1]]]], shape = .data[[sp[[2]]]])) +
        geom_hline(yintercept = 0, linetype = 2) + geom_vline(xintercept = 0, linetype = 2) +
        geom_point(size = sp[[3]]) +
        scale_colour_manual(values = pals$colour[[sp[[1]]]]) +
        scale_shape_manual(values = pals$shape[[sp[[2]]]]) +
        labs(x = "NMDS1", y = "NMDS2") + tema
      if (!sp[[5]]) n <- n + theme(legend.position = "none")    # [ORIGINAL] treatment sin leyenda
      f <- save_plot(n, file.path(fdir, paste0(amp, "_original_", sp[[4]])), 11, 8.5, cfg)
      log_fig(list(file = f, amplicon = amp, figure_type = "original", metric = "NMDS", design_id = "original",
                   scope = "all", focal = sp[[1]], conditioning = "ninguna", panels = "", n_samples = nrow(s3),
                   test = "ver permanova_global_models.tsv",
                   ordination = paste0("monoMDS todas las muestras; stress = ", fmt_num(base_ord$stress, 3))))
    }
  }
  # --- (d) Distancia al centroide por muestreo [ORIGINAL treatment.distances.pdf]
  #     Corrección: el original fijaba 4 colores; falla si hay otro número de muestreos.
  mod <- betadisper(dist_all, alpha$sampling)
  alpha$distance_to_centroid <- mod$distances
  mc <- do.call(rbind, lapply(split(alpha$distance_to_centroid, droplevels(alpha$sampling)), function(x)
    data.frame(N = length(x), distance_to_centroid = mean(x), sd = stats::sd(x))))
  mc$sampling <- factor(rownames(mc), levels = levels(droplevels(alpha$sampling)))
  d <- ggplot(mc, aes(x = sampling, y = distance_to_centroid, fill = sampling)) +
    geom_bar(stat = "identity", colour = "black", linewidth = 1) +
    geom_errorbar(linewidth = 1, aes(ymin = distance_to_centroid - sd, ymax = distance_to_centroid + sd), width = 0.2) +
    scale_fill_manual(values = pals$fill$sampling) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), oob = scales::oob_keep) + tema
  f <- save_plot(d, file.path(fdir, paste0(amp, "_original_sampling-distances")), 8.5, 8.5, cfg)
  log_fig(list(file = f, amplicon = amp, figure_type = "original", metric = "distance_to_centroid",
               design_id = "original", scope = "all", focal = "sampling", conditioning = "ninguna", panels = "",
               n_samples = nrow(alpha), test = "ver original_tests.tsv (PERMDISP / Tukey / KW)", ordination = ""))

  # --- Pruebas globales del original (Shapiro, KW + Dunn, ANOVA + Tukey) por variable
  rows <- list()
  for (v in c(cfg$factors, "region")) for (idx in c("richness", "shannon")) {
    dd <- alpha[!is.na(alpha[[v]]), ]; g <- droplevels(dd[[v]])
    if (nlevels(g) < 2) { log_skip(amp, "original_tests", "original", v, "un solo nivel"); next }
    for (l in levels(g)) rows[[length(rows) + 1]] <- data.frame(variable = v, index = idx, test = "Shapiro-Wilk",
      comparison = l, statistic = NA, df = NA, p = shapiro_p(dd[[idx]][g == l]), p_adj = NA, n = sum(g == l))
    kw <- kruskal.test(dd[[idx]] ~ g)
    rows[[length(rows) + 1]] <- data.frame(variable = v, index = idx, test = "Kruskal-Wallis", comparison = "global",
      statistic = unname(kw$statistic), df = unname(kw$parameter), p = kw$p.value, p_adj = NA, n = nrow(dd))
    dn <- tryCatch(quiet_dunn(dd[[idx]], g, "bh"), error = function(e) NULL)
    if (!is.null(dn)) rows[[length(rows) + 1]] <- data.frame(variable = v, index = idx, test = "Dunn (BH)",
      comparison = dn$Comparison, statistic = dn$Z, df = NA, p = dn$P.unadj, p_adj = dn$P.adj, n = NA)
    av <- aov(dd[[idx]] ~ g); sa <- summary(av)[[1]]
    rows[[length(rows) + 1]] <- data.frame(variable = v, index = idx, test = "ANOVA", comparison = "global",
      statistic = sa$`F value`[1], df = sa$Df[1], p = sa$`Pr(>F)`[1], p_adj = NA, n = nrow(dd))
    tk <- TukeyHSD(av)[[1]]
    rows[[length(rows) + 1]] <- data.frame(variable = v, index = idx, test = "Tukey HSD", comparison = rownames(tk),
      statistic = tk[, "diff"], df = NA, p = NA, p_adj = tk[, "p adj"], n = NA)
  }
  # Dispersión (distancia al centroide de 'sampling'), corregido: el Dunn de 'site' usaba 'treatment'
  tk <- TukeyHSD(mod)$group
  rows[[length(rows) + 1]] <- data.frame(variable = "sampling", index = "distance_to_centroid", test = "Tukey HSD (betadisper)",
    comparison = rownames(tk), statistic = tk[, "diff"], df = NA, p = NA, p_adj = tk[, "p adj"], n = NA)
  set.seed(cfg$perm_seed); pt <- permutest(mod, permutations = cfg$perm_n)
  rows[[length(rows) + 1]] <- data.frame(variable = "sampling", index = "distance_to_centroid", test = "PERMDISP (permutest)",
    comparison = "global", statistic = pt$tab$F[1], df = pt$tab$Df[1], p = pt$tab$`Pr(>F)`[1], p_adj = NA, n = nrow(alpha))
  for (v in c("treatment", "site", "sampling")) {
    dd <- alpha[!is.na(alpha[[v]]), ]; g <- droplevels(dd[[v]])
    if (nlevels(g) < 2) next
    kw <- kruskal.test(dd$distance_to_centroid ~ g)
    rows[[length(rows) + 1]] <- data.frame(variable = v, index = "distance_to_centroid(sampling)", test = "Kruskal-Wallis",
      comparison = "global", statistic = unname(kw$statistic), df = unname(kw$parameter), p = kw$p.value, p_adj = NA, n = nrow(dd))
    dn <- tryCatch(quiet_dunn(dd$distance_to_centroid, g, "bh"), error = function(e) NULL)
    if (!is.null(dn)) rows[[length(rows) + 1]] <- data.frame(variable = v, index = "distance_to_centroid(sampling)",
      test = "Dunn (BH)", comparison = dn$Comparison, statistic = dn$Z, df = NA, p = dn$P.unadj, p_adj = dn$P.adj, n = NA)
  }
  write_tsv(bind_rows_safe(rows), file.path(sdir, "original_tests.tsv"))
}

# PERMANOVA multifactorial: modelos del script original (solo si el diseño lo permite)
# y modelo aditivo marginal con los factores no confundidos.
run_global_models <- function(amp, alpha, dmat, rel, sdir) {
  out <- list()
  fit <- function(label, vars, interaction, by) {
    dd <- alpha[stats::complete.cases(alpha[, vars, drop = FALSE]), ]
    note <- ""
    if ("treatment" %in% vars && !isTRUE(cfg$soil_in_treatment_tests)) {
      ns <- sum(dd$compartment == "soil"); dd <- dd[dd$compartment != "soil", ]
      if (ns) note <- paste0("suelo excluido (", ns, " muestras) por incluir treatment")
    }
    for (v in vars) dd[[v]] <- droplevels(dd[[v]])
    lv <- vapply(vars, function(v) nlevels(dd[[v]]), 1L)
    if (any(lv < 2)) { log_skip(amp, "global_model", label, "", paste("factor con un nivel:", paste(vars[lv < 2], collapse = ","))); return(NULL) }
    if (interaction && length(vars) > 1) {
      cells <- table(dd[, vars])
      bad <- sum(cells < 2)
      if (bad > 0) { log_skip(amp, "global_model", label, "", paste0("interacción no ajustada: ", bad, " de ", length(cells),
                                                                     " combinaciones con n<2 (ausentes o sin réplica)")); return(NULL) }
    }
    fml <- stats::as.formula(paste("dd_dist ~", paste(vars, collapse = if (interaction) " * " else " + ")))
    dd_dist <- stats::as.dist(dmat[dd$sample, dd$sample])
    set.seed(cfg$perm_seed)
    res <- tryCatch(adonis2(fml, data = dd, permutations = cfg$perm_n, by = by), error = function(e) e)
    if (inherits(res, "error")) { log_skip(amp, "global_model", label, "", conditionMessage(res)); return(NULL) }
    tb <- as.data.frame(res); tb$term <- rownames(tb)
    data.frame(amplicon = amp, model = label, formula = paste(deparse(fml), collapse = ""), by = by %||% "NULL",
               term = tb$term, Df = tb$Df, SumOfSqs = tb$SumOfSqs, R2 = tb$R2, pseudo_F = tb$F, p = tb$`Pr(>F)`,
               n = nrow(dd), n_perm = n_perm_used(res), permutations = "libres", note = note)
  }
  # [ORIGINAL] modelos tal como estaban en el script
  orig <- list(list("orig_treatment", "treatment", FALSE, "terms"), list("orig_sampling", "sampling", FALSE, "terms"),
               list("orig_compartment", "compartment", FALSE, "terms"),
               list("orig_sampling*treatment", c("sampling", "treatment"), TRUE, "terms"),
               list("orig_treatment*compartment", c("treatment", "compartment"), TRUE, "terms"),
               list("orig_sampling*compartment*treatment", c("sampling", "compartment", "treatment"), TRUE, "terms"),
               list("orig_treatment*sampling", c("treatment", "sampling"), TRUE, "terms"))
  for (m in orig) out[[length(out) + 1]] <- fit(m[[1]], m[[2]], m[[3]], m[[4]])
  # Aditivo marginal: se omiten factores anidados o en alias con otro factor del modelo
  vars <- cfg$factors[vapply(cfg$factors, function(v) nlevels(droplevels(alpha[[v]])) >= 2, TRUE)]
  if (!is.null(rel)) for (i in seq_len(nrow(rel))) {
    r <- rel[i, ]
    if (!(r$var1 %in% vars && r$var2 %in% vars)) next
    # alias: se conserva el factor que aparece primero en cfg$factors; anidado: se omite el más fino
    drop <- if (grepl("alias", r$relation)) c(r$var1, r$var2)[which.max(match(c(r$var1, r$var2), cfg$factors))] else
      if (grepl("var1 anidada", r$relation)) r$var1 else if (grepl("var2 anidada", r$relation)) r$var2 else NULL
    if (!is.null(drop)) { vars <- setdiff(vars, drop)
      log_skip(amp, "global_model", "additive_margin", "", paste0("se omite '", drop, "' (", r$relation, " con ", setdiff(c(r$var1, r$var2), drop), ")")) }
  }
  if (length(vars) >= 1) out[[length(out) + 1]] <- fit("additive_margin", vars, FALSE, "margin")
  tab <- bind_rows_safe(out)
  if (!is.null(tab)) {
    ok <- !is.na(tab$p)
    tab$p_adj_BH_all_models <- NA; tab$p_adj_BH_all_models[ok] <- p.adjust(tab$p[ok], method = cfg$p_adjust_method)
  }
  write_tsv(tab, file.path(sdir, "permanova_global_models.tsv"))
  tab
}

# =============================================================================
#  Análisis por amplicón
# =============================================================================
run_amplicon <- function(amp) {
  logmsg("================ ", amp, " ================")
  sdir <- file.path(run_dir, "stats", amp); dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
  fdir <- file.path(run_dir, "figures", amp)
  for (s in c("original", "alpha", "nmds-same-ordination", "nmds-new-ordination"))
    dir.create(file.path(fdir, s), recursive = TRUE, showWarnings = FALSE)
  rm(list = ls(.ORD), envir = .ORD)

  # ---------------- carga, emparejamiento y filtros
  L <- load_amplicon(amp, cfg)
  write_tsv(L$ids_match, file.path(sdir, "id_matching.tsv"))
  if (L$ids_match$n[5] > 0) logmsg("AVISO: ", L$ids_match$n[5], " columnas de la tabla OTU sin metadatos (se descartan).")
  if (L$ids_match$n[7] > 0 && cfg$strip_x == "all")
    logmsg("AVISO: hay IDs con 'X'; gsub('X','') del original puede romper el emparejamiento. Considera cfg$strip_x = 'leading'.")
  Fl <- apply_filters(L$met, amp, cfg); write_tsv(Fl$report, file.path(sdir, "filter_report.tsv"))
  met <- prepare_factors(Fl$met, cfg)
  otu <- L$otu[, rownames(met), drop = FALSE]

  # ---------------- rarefacción [ORIGINAL]
  depth_raw <- colSums(otu)
  depth <- if (identical(cfg$rarefy_depth, "min")) min(depth_raw) else as.integer(cfg$rarefy_depth)
  low <- names(depth_raw)[depth_raw < depth]
  if (length(low)) {
    logmsg("Se excluyen ", length(low), " muestras con menos de ", depth, " lecturas.")
    for (s in low) log_skip(amp, "rarefaccion", "", s, paste0("profundidad ", depth_raw[s], " < ", depth))
    met <- met[!rownames(met) %in% low, , drop = FALSE]; otu <- otu[, rownames(met), drop = FALSE]
    depth_raw <- depth_raw[rownames(met)]
  }
  core <- as.character(met$treatment) %in% cfg$treatments_core
  depth_core <- if (any(core)) min(depth_raw[core]) else NA
  dep_tab <- data.frame(sample = names(depth_raw), depth_raw = depth_raw, treatment = met$treatment,
                        compartment = met$compartment, sampling = met$sampling)
  dep_tab <- dep_tab[order(dep_tab$depth_raw), ]
  dep_tab$sets_rarefaction_depth <- dep_tab$depth_raw == depth
  write_tsv(dep_tab, file.path(sdir, "sequencing_depth.tsv"))
  logmsg("Profundidad de rarefacción: ", depth, " lecturas (", nrow(met), " muestras). Solo con ",
         paste(cfg$treatments_core, collapse = "/"), " sería: ", depth_core, ".")
  if (!is.na(depth_core) && depth_core != depth)
    logmsg("AVISO: incluir ", paste(setdiff(cfg$treatments_keep, cfg$treatments_core), collapse = "/"),
           " baja la profundidad de rarefacción de ", depth_core, " a ", depth, " lecturas.")
  set.seed(cfg$rarefy_seed)
  ric   <- rarefy(t(otu), sample = depth)                 # riqueza = riqueza esperada rarificada [ORIGINAL]
  otu.s <- t(rrarefy(t(otu), sample = depth))             # tabla rarificada [ORIGINAL]
  shan  <- diversity(t(otu.s), index = "shannon")         # Shannon sobre la tabla rarificada [ORIGINAL]

  keep_cols <- intersect(c("replica"), names(met))
  alpha <- data.frame(sample = rownames(met), depth_raw = as.numeric(depth_raw[rownames(met)]), rarefaction_depth = depth,
                      richness = as.numeric(ric[rownames(met)]), shannon = as.numeric(shan[rownames(met)]),
                      met[, c(cfg$factors, "region", "plant_id", keep_cols), drop = FALSE],
                      row.names = rownames(met), stringsAsFactors = FALSE)
  write_tsv(alpha, file.path(sdir, "alpha_by_sample.tsv"))
  mrep <- metadata_report(alpha, cfg, amp, sdir)
  logmsg("Niveles: ", paste(vapply(c(cfg$factors, "region"), function(v)
    paste0(v, "=", paste(levels(droplevels(alpha[[v]])), collapse = "/")), ""), collapse = " | "))
  for (i in seq_len(nrow(mrep$relations))) if (!grepl("cruzados completos", mrep$relations$relation[i]))
    logmsg("Diseño: ", mrep$relations$var1[i], " vs ", mrep$relations$var2[i], " -> ", mrep$relations$relation[i],
           if (!is.na(mrep$relations$empty_cells[i])) paste0(" (celdas vacías: ", mrep$relations$empty_cells[i], ")") else "")
  soil_tr <- unique(as.character(alpha$treatment[alpha$compartment == "soil"]))
  if (length(soil_tr)) logmsg("AVISO: las muestras de suelo tienen treatment = ", paste(soil_tr, collapse = ","),
                              if (!cfg$soil_in_treatment_tests) " -> se excluyen de las comparaciones de treatment." else ".")
  pals <- build_palettes(alpha, cfg)

  # ---------------- diversidad beta [ORIGINAL]
  otu.n <- as.data.frame(t(t(otu.s) / colSums(otu.s) * 100))   # abundancia relativa
  otu.n <- log10(otu.n + 1)
  otu.n <- sqrt(otu.n)
  dist_all <- vegdist(t(otu.n), method = "bray", binary = cfg$bray_binary)
  dmat <- as.matrix(dist_all)
  ord_counter <- 0
  next_ord_id <- function() { ord_counter <<- ord_counter + 1; sprintf("%s_ORD%04d", amp, ord_counter) }
  ord_register <- list()
  get_ord <- function(ids, type, ref) {
    r <- run_nmds(dmat, ids, cfg, ord_id = "tmp")
    if (isTRUE(r$ok) && identical(r$ord_id, "tmp")) {
      r$ord_id <- next_ord_id(); .ORD[[paste(sort(ids), collapse = ",")]] <- r
      ord_register[[r$ord_id]] <<- data.frame(ord_id = r$ord_id, type = type, first_used_by = ref, n_samples = r$n,
        stress = r$stress, icause = r$icause, iterations = r$iters, converged = r$converged,
        metaMDS_best_stress = r$check_stress, metaMDS_converged = r$check_converged, flag = r$flag, samples = r$samples)
    }
    r
  }
  base_ords <- list(all = get_ord(rownames(alpha), "base: todas las muestras", "all"))

  run_original_section(amp, alpha, dist_all, base_ords$all, pals, file.path(fdir, "original"), sdir)
  gm <- if (isTRUE(cfg$global_models)) run_global_models(amp, alpha, dmat, mrep$relations, sdir) else NULL

  # ---------------- diseños: variable comparada x variables que definen el panel
  designs <- build_designs(alpha, cfg)
  logmsg(length(designs), " diseños candidatos.")
  filt_txt <- paste0("exclude_sampling=", paste(cfg$exclude_sampling[[amp]], collapse = ",") %||% "-",
                     "; treatments=", paste(levels(droplevels(alpha$treatment)), collapse = ","),
                     "; rarefaccion=", depth)
  A_rows <- list(); A_pw <- list(); A_grp <- list(); B_rows <- list(); D_rows <- list(); B_pw <- list(); D_pw <- list()
  P_rows <- list(); Des_rows <- list(); PO_rows <- list()
  seen_alpha <- list(); seen_same <- list(); seen_new <- list()
  a_cache <- new.env(); b_cache <- new.env()

  for (di in seq_along(designs)) {
    des <- designs[[di]]; focal <- des$focal
    did <- sprintf("%s_D%03d", amp, di)
    cond_txt <- if (length(des$cond)) paste(des$cond, collapse = " x ") else "ninguna"
    mp <- make_panels(alpha[des$samples, , drop = FALSE], focal, des$cond, cfg)
    valid <- list()
    for (pn in names(mp$panels)) {
      d <- mp$panels[[pn]]
      if (nlevels(droplevels(d[[focal]])) < 2) {
        log_skip(amp, "panel", did, gsub("\n", " | ", pn), paste0("solo un nivel de ", focal, " (",
                 paste(unique(as.character(d[[focal]])), collapse = ","), "); no hay comparación"))
        next
      }
      valid[[pn]] <- d
    }
    Des_rows[[di]] <- data.frame(design_id = did, scope = des$scope, focal = focal, conditioning = cond_txt,
                                 n_panels_total = length(mp$panels), n_panels_valid = length(valid),
                                 soil_samples_dropped = mp$dropped_soil, status = NA)
    if (!length(valid)) {
      log_skip(amp, "diseño", did, "", paste0(focal, " | ", cond_txt, ": ningún panel con >= 2 niveles (", focal,
                                               " anidado o confundido con las variables del panel)"))
      Des_rows[[di]]$status <- "omitido: sin paneles comparables"; next
    }
    pids <- sprintf("%s_P%02d", did, seq_along(valid))
    keys <- character(length(valid)); ann_a <- list(richness = list(), shannon = list()); ann_b <- list(); bt_list <- list()
    for (j in seq_along(valid)) {
      d <- valid[[j]]; pn <- names(valid)[j]; g <- droplevels(d[[focal]])
      tb <- table(g); small <- names(tb)[tb < cfg$min_n_group]
      dt <- d[!(as.character(g) %in% small), , drop = FALSE]; gt <- droplevels(dt[[focal]])
      excluded <- if (length(small)) paste(paste0(small, "(n=", tb[small], ")"), collapse = ", ") else ""
      nby <- n_by_text(g)
      testable <- nlevels(gt) >= 2
      keys[j] <- panel_partition_key(d$sample, g)
      pkey <- if (testable) panel_partition_key(dt$sample, gt) else NA
      P_rows[[length(P_rows) + 1]] <- data.frame(panel_uid = pids[j], design_id = did, scope = des$scope, focal = focal,
        conditioning = cond_txt, panel_label = gsub("\n", " | ", pn), n_samples = nrow(d), n_tested = if (testable) nrow(dt) else 0,
        groups = paste(names(tb), tb, sep = "=", collapse = ", "), excluded_from_test = excluded,
        samples = paste(d$sample, collapse = ";"))
      # ---- alfa
      for (idx in c("richness", "shannon")) {
        for (l in levels(g)) { x <- d[[idx]][g == l]
          A_grp[[length(A_grp) + 1]] <- data.frame(panel_uid = pids[j], index = idx, group = l, n = length(x),
            mean = mean(x), sd = if (length(x) > 1) stats::sd(x) else NA, median = stats::median(x), min = min(x), max = max(x)) }
        if (!testable) {
          log_skip(amp, paste0("alfa-", idx), did, gsub("\n", " | ", pn), paste0("menos de 2 grupos con n >= ", cfg$min_n_group))
          ann_a[[idx]][[j]] <- data.frame(panel_label = pn, label = alpha_annotation(NULL, nby, excluded)); next
        }
        ck <- paste(idx, pkey); dup <- NA_character_
        if (!is.null(a_cache[[ck]])) { r <- a_cache[[ck]]$r; dup <- a_cache[[ck]]$uid } else {
          r <- tryCatch(run_alpha_test(dt, idx, focal, cfg), error = function(e) e)
          if (inherits(r, "error")) { log_skip(amp, paste0("alfa-", idx), did, gsub("\n", " | ", pn), conditionMessage(r)); r <- NULL }
          a_cache[[ck]] <- list(r = r, uid = pids[j])
          if (!is.null(r$pairwise)) A_pw[[length(A_pw) + 1]] <- cbind(panel_uid = pids[j], index = idx, r$pairwise)
        }
        ann_a[[idx]][[j]] <- data.frame(panel_label = pn, label = alpha_annotation(r, nby, excluded, nrow(dt)))
        if (!is.null(r)) A_rows[[length(A_rows) + 1]] <- data.frame(amplicon = amp, index = idx, design_id = did,
          scope = des$scope, focal = focal, conditioning = cond_txt, panel_uid = pids[j], panel_label = gsub("\n", " | ", pn),
          n_tested = r$n_used %||% nrow(dt), groups_tested = paste(names(table(gt)), table(gt), sep = "=", collapse = ", "),
          excluded_from_test = excluded, test = r$test, statistic_name = r$stat_name, statistic = r$stat, df = r$df, p = r$p,
          normality = r$normality %||% NA, variance = r$variance %||% NA, dependence = r$dependence %||% NA,
          note = r$note %||% "", duplicate_of = dup)
      }
      # ---- beta (PERMANOVA + PERMDISP sobre la submatriz de distancias del panel)
      bt <- NULL
      if (testable) {
        dup <- NA_character_
        if (!is.null(b_cache[[pkey]])) { bt <- b_cache[[pkey]]$bt; dup <- b_cache[[pkey]]$uid } else {
          bt <- tryCatch(beta_tests(dmat, dt$sample, gt, dt$plant_id, cfg), error = function(e) e)
          if (inherits(bt, "error")) { log_skip(amp, "beta", did, gsub("\n", " | ", pn), conditionMessage(bt)); bt <- NULL }
          b_cache[[pkey]] <- list(bt = bt, uid = pids[j])
          if (!is.null(bt$permanova_pw)) B_pw[[length(B_pw) + 1]] <- cbind(panel_uid = pids[j], bt$permanova_pw)
          if (!is.null(bt$permdisp_pw))  D_pw[[length(D_pw) + 1]] <- cbind(panel_uid = pids[j], bt$permdisp_pw)
        }
        head_cols <- data.frame(amplicon = amp, design_id = did, scope = des$scope, focal = focal, conditioning = cond_txt,
          panel_uid = pids[j], panel_label = gsub("\n", " | ", pn), n = nrow(dt),
          groups_tested = paste(names(table(gt)), table(gt), sep = "=", collapse = ", "), excluded_from_test = excluded)
        if (!is.null(bt)) {
          B_rows[[length(B_rows) + 1]] <- cbind(head_cols, bt$permanova, duplicate_of = dup)
          if (!is.null(bt$permdisp)) D_rows[[length(D_rows) + 1]] <- cbind(head_cols, bt$permdisp, duplicate_of = dup)
          else log_skip(amp, "permdisp", did, gsub("\n", " | ", pn), "algún grupo con n < 2")
        }
      } else log_skip(amp, "beta", did, gsub("\n", " | ", pn), paste0("menos de 2 grupos con n >= ", cfg$min_n_group))
      bt_list[[j]] <- list(bt = bt, nby = nby, excluded = excluded)
    }
    sig <- paste(sort(keys), collapse = "##")
    Des_rows[[di]]$status <- "ejecutado"
    page_sets <- page_split(seq_along(valid), cfg$max_panels_per_page)
    npages <- length(page_sets)
    cond_short <- if (length(des$cond)) paste(des$cond, collapse = "+") else "none"
    comp_abbr <- c(soil = "SO", rhizosphere = "RH", root.endosphere = "RE", leaf.endosphere = "LE", phyllosphere = "PH")
    scope_tag <- if (des$scope == "all") "" else {               # nombre corto: pair-RH-vs-RE
      pr <- strsplit(sub("^pair:", "", sub(" .*", "", des$scope)), "-vs-")[[1]]
      paste0("_pair-", paste(ifelse(pr %in% names(comp_abbr), comp_abbr[pr], pr), collapse = "-vs-")) }
    shape_var <- if (focal %in% c("sampling", "region")) "compartment" else "sampling"
    flt <- paste0(filt_txt, if (focal == "treatment" && mp$dropped_soil > 0) "; suelo excluido (focal treatment)" else "",
                  "; scope=", des$scope)

    # ---- figuras alfa
    if (isTRUE(cfg$make_alpha_figures)) {
      if (!is.null(seen_alpha[[sig]])) {
        log_skip(amp, "figura-alfa", did, "", paste0("figura duplicada de ", seen_alpha[[sig]], " (mismas particiones de muestras)"))
      } else {
        seen_alpha[[sig]] <- did
        for (idx in c("richness", "shannon")) for (pg in seq_len(npages)) {
          js <- page_sets[[pg]]
          df <- do.call(rbind, valid[js]); df$panel_label <- factor(df$panel_label, levels = names(valid)[js])
          ann <- do.call(rbind, ann_a[[idx]][js]); ann$panel_label <- factor(ann$panel_label, levels = levels(df$panel_label))
          ttl <- paste0(amp, " | ", idx, " | compara: ", focal, " | panel: ", cond_txt,
                        if (des$scope != "all") paste0(" | ", des$scope) else "", if (npages > 1) paste0(" | pág. ", pg, "/", npages) else "")
          p <- plot_alpha(df, idx, focal, ann, pals, cfg, ttl, length(js))
          wh <- fig_dims(length(js), cfg, 10, 10)
          base <- file.path(fdir, "alpha", paste0(sub(paste0(amp, "_"), "", did), "_", amp, "_alpha-", idx, "_", focal,
                                                  "_by-", cond_short, scope_tag, if (npages > 1) paste0("_p", pg) else ""))
          f <- save_plot(p, base, wh[1], wh[2], cfg)
          tests_used <- unique(vapply(A_rows[vapply(A_rows, function(z) z$design_id == did && z$index == idx && z$panel_uid %in% pids[js], TRUE)],
                                      function(z) z$test, ""))
          log_fig(list(file = f, amplicon = amp, figure_type = "alpha", metric = idx, design_id = did, scope = des$scope,
                       focal = focal, conditioning = cond_txt, panels = paste(pids[js], collapse = ";"),
                       n_samples = nrow(df), filters = flt, test = paste(tests_used, collapse = " / ") %||% "sin prueba",
                       ordination = ""))
        }
      }
    }
    # ---- figuras NMDS: misma ordenación (de referencia del alcance)
    if (isTRUE(cfg$make_nmds_same)) {
      if (is.null(base_ords[[des$base_id]])) base_ords[[des$base_id]] <- get_ord(des$samples, paste0("base: ", des$scope), did)
      bo <- base_ords[[des$base_id]]
      sk <- paste(des$base_id, sig)
      if (!isTRUE(bo$ok)) log_skip(amp, "nmds-misma", did, "", paste("ordenación base no disponible:", bo$reason %||% ""))
      else if (!is.null(seen_same[[sk]])) log_skip(amp, "nmds-misma", did, "", paste0("figura duplicada de ", seen_same[[sk]]))
      else {
        seen_same[[sk]] <- did
        for (pg in seq_len(npages)) {
          js <- page_sets[[pg]]
          pts <- do.call(rbind, lapply(valid[js], function(d) merge(bo$points, d, by = "sample")))
          pts$panel_label <- factor(pts$panel_label, levels = names(valid)[js])
          bg <- do.call(rbind, lapply(names(valid)[js], function(pn) {
            b <- bo$points[!bo$points$sample %in% valid[[pn]]$sample, ]; if (!nrow(b)) return(NULL); b$panel_label <- pn; b }))
          if (!is.null(bg) && nrow(bg)) bg$panel_label <- factor(bg$panel_label, levels = levels(pts$panel_label))
          ann <- do.call(rbind, lapply(js, function(j) data.frame(panel_label = names(valid)[j],
                   label = beta_annotation(bt_list[[j]]$bt, bo, bt_list[[j]]$nby, bt_list[[j]]$excluded, " (ord. base)"))))
          ann$panel_label <- factor(ann$panel_label, levels = levels(pts$panel_label))
          ttl <- paste0(amp, " | NMDS misma ordenación (", sub(" .*", "", des$base_id), ", n = ", bo$n, ") | compara: ", focal,
                        " | panel: ", cond_txt, if (npages > 1) paste0(" | pág. ", pg, "/", npages) else "")
          p <- plot_nmds(pts, focal, shape_var, ann, pals, cfg, ttl, length(js), background = bg)
          wh <- fig_dims(length(js), cfg, 11, 8.5)
          base <- file.path(fdir, "nmds-same-ordination", paste0(sub(paste0(amp, "_"), "", did), "_", amp, "_nmds-same_", focal,
                                                                 "_by-", cond_short, scope_tag, if (npages > 1) paste0("_p", pg) else ""))
          f <- save_plot(p, base, wh[1], wh[2], cfg)
          log_fig(list(file = f, amplicon = amp, figure_type = "nmds_same_ordination", metric = "NMDS", design_id = did,
                       scope = des$scope, focal = focal, conditioning = cond_txt, panels = paste(pids[js], collapse = ";"),
                       n_samples = nrow(pts), filters = flt, test = "PERMANOVA (adonis2, 1 factor) + PERMDISP (betadisper/permutest)",
                       ordination = paste0("misma ordenación: ", bo$ord_id, " (", des$base_id, "), stress = ", fmt_num(bo$stress, 3))))
        }
      }
    }
    # ---- figuras NMDS: ordenación nueva por panel
    if (isTRUE(cfg$make_nmds_new)) {
      bo <- base_ords[[des$base_id]]
      same_as_base <- all(vapply(valid, function(d) isTRUE(bo$ok) && setequal(d$sample, strsplit(bo$samples, ";")[[1]]), TRUE))
      if (same_as_base) log_skip(amp, "nmds-nueva", did, "", "los paneles contienen las mismas muestras que la ordenación base")
      else if (!is.null(seen_new[[sig]])) log_skip(amp, "nmds-nueva", did, "", paste0("figura duplicada de ", seen_new[[sig]]))
      else {
        seen_new[[sig]] <- did
        ords <- lapply(seq_along(valid), function(j) {
          d <- valid[[j]]
          if (nrow(d) < cfg$min_n_ordination) { log_skip(amp, "nmds-nueva", did, gsub("\n", " | ", names(valid)[j]),
                                                         paste0("n = ", nrow(d), " < ", cfg$min_n_ordination)); return(NULL) }
          o <- get_ord(d$sample, "panel", pids[j])
          if (!isTRUE(o$ok)) { log_skip(amp, "nmds-nueva", did, names(valid)[j], o$reason); return(NULL) }
          PO_rows[[length(PO_rows) + 1]] <<- data.frame(panel_uid = pids[j], ord_id = o$ord_id)
          o })
        okj <- which(!vapply(ords, is.null, TRUE))
        if (length(okj)) {
          ps2 <- page_split(okj, cfg$max_panels_per_page); np2 <- length(ps2)
          for (pg in seq_len(np2)) {
            js <- ps2[[pg]]
            pts <- do.call(rbind, lapply(js, function(j) merge(ords[[j]]$points, valid[[j]], by = "sample")))
            pts$panel_label <- factor(pts$panel_label, levels = names(valid)[js])
            ann <- do.call(rbind, lapply(js, function(j) data.frame(panel_label = names(valid)[j],
                     label = beta_annotation(bt_list[[j]]$bt, ords[[j]], bt_list[[j]]$nby, bt_list[[j]]$excluded, ""))))
            ann$panel_label <- factor(ann$panel_label, levels = levels(pts$panel_label))
            ttl <- paste0(amp, " | NMDS ordenación nueva por panel | compara: ", focal, " | panel: ", cond_txt,
                          if (des$scope != "all") paste0(" | ", des$scope) else "", if (np2 > 1) paste0(" | pág. ", pg, "/", np2) else "")
            p <- plot_nmds(pts, focal, shape_var, ann, pals, cfg, ttl, length(js), free = TRUE)
            wh <- fig_dims(length(js), cfg, 11, 8.5)
            base <- file.path(fdir, "nmds-new-ordination", paste0(sub(paste0(amp, "_"), "", did), "_", amp, "_nmds-new_", focal,
                                                                  "_by-", cond_short, scope_tag, if (np2 > 1) paste0("_p", pg) else ""))
            f <- save_plot(p, base, wh[1], wh[2], cfg)
            log_fig(list(file = f, amplicon = amp, figure_type = "nmds_new_ordination", metric = "NMDS", design_id = did,
                         scope = des$scope, focal = focal, conditioning = cond_txt, panels = paste(pids[js], collapse = ";"),
                         n_samples = nrow(pts), filters = flt, test = "PERMANOVA (adonis2, 1 factor) + PERMDISP (betadisper/permutest)",
                         ordination = paste0("nueva por panel: ", paste(vapply(ords[js], function(o) paste0(o$ord_id, " stress=", fmt_num(o$stress, 3)), ""), collapse = "; "))))
          }
        }
      }
    }
    if (di %% 10 == 0) logmsg("  diseño ", di, "/", length(designs))
  }

  # ---------------- tablas finales con ajuste por comparaciones múltiples
  adj <- function(tab, groups) {
    if (is.null(tab)) return(NULL)
    tab$p_adj_BH_figure <- NA; tab$p_adj_BH_all <- NA
    key_fig <- do.call(paste, c(tab[groups], tab["design_id"]))
    for (k in unique(key_fig)) { s <- key_fig == k & !is.na(tab$p); tab$p_adj_BH_figure[s] <- p.adjust(tab$p[s], cfg$p_adjust_method) }
    key_all <- do.call(paste, c(list(rep("x", nrow(tab))), tab[groups]))
    for (k in unique(key_all)) { s <- key_all == k & !is.na(tab$p) & is.na(tab$duplicate_of)
      tab$p_adj_BH_all[s] <- p.adjust(tab$p[s], cfg$p_adjust_method) }
    d <- which(!is.na(tab$duplicate_of))
    if (length(d)) { orig <- match(paste(do.call(paste, c(list(rep("x", nrow(tab))), tab[groups]))[d], tab$duplicate_of[d]),
                                   paste(key_all, tab$panel_uid)); tab$p_adj_BH_all[d] <- tab$p_adj_BH_all[orig] }
    tab
  }
  A <- adj(bind_rows_safe(A_rows), "index")
  B <- adj(bind_rows_safe(B_rows), character(0))
  D <- adj(bind_rows_safe(D_rows), character(0))
  write_tsv(A, file.path(sdir, "alpha_tests.tsv"))
  write_tsv(bind_rows_safe(A_pw), file.path(sdir, "alpha_pairwise.tsv"))
  write_tsv(bind_rows_safe(A_grp), file.path(sdir, "alpha_group_summary.tsv"))
  write_tsv(B, file.path(sdir, "permanova_panels.tsv"))
  write_tsv(bind_rows_safe(B_pw), file.path(sdir, "permanova_pairwise.tsv"))
  write_tsv(D, file.path(sdir, "permdisp_panels.tsv"))
  write_tsv(bind_rows_safe(D_pw), file.path(sdir, "permdisp_pairwise.tsv"))
  write_tsv(bind_rows_safe(P_rows), file.path(sdir, "panels.tsv"))
  write_tsv(bind_rows_safe(Des_rows), file.path(sdir, "designs.tsv"))
  ordtab <- bind_rows_safe(ord_register)
  write_tsv(ordtab, file.path(sdir, "nmds_ordinations.tsv"))
  write_tsv(bind_rows_safe(PO_rows), file.path(sdir, "nmds_panel_to_ordination.tsv"))
  coords <- bind_rows_safe(lapply(as.list(.ORD), function(o) if (isTRUE(o$ok)) cbind(ord_id = o$ord_id, o$points)))
  write_tsv(coords, file.path(sdir, "nmds_coordinates.tsv"))
  saveRDS(list(alpha = alpha, otu_rarefied = otu.s, otu_transformed = otu.n, dist = dist_all, rarefaction_depth = depth,
               designs = designs, ordinations = as.list(.ORD), alpha_tests = A, permanova = B, permdisp = D,
               global_models = gm, palettes = pals, cfg = cfg),
          file.path(run_dir, "rds", paste0(amp, "_diversity_objects.rds")))
  logmsg(amp, ": ", nrow(A %||% data.frame()), " pruebas alfa, ", nrow(B %||% data.frame()), " PERMANOVA por panel, ",
         nrow(ordtab %||% data.frame()), " ordenaciones.")
  invisible(TRUE)
}

# =============================================================================
#  Ejecución
# =============================================================================
for (amp in cfg$amplicons) {
  ok <- tryCatch(run_amplicon(amp), error = function(e) {
    logmsg("ERROR en ", amp, ": ", conditionMessage(e)); log_skip(amp, "amplicon", "", "", conditionMessage(e)); FALSE })
}
figs <- bind_rows_safe(lapply(.LOG$figs, function(r) {
  r <- as.data.frame(lapply(r, function(x) if (length(x) == 0) NA else x), stringsAsFactors = FALSE)
  r$file <- ifelse(startsWith(r$file, run_dir), substring(r$file, nchar(run_dir) + 2), r$file); r }))
write_tsv(figs, file.path(run_dir, "figure_index.tsv"))
write_tsv(bind_rows_safe(.LOG$skips), file.path(run_dir, "logs", "skipped_comparisons.tsv"))
writeLines(capture.output(sessionInfo()), file.path(run_dir, "logs", "sessionInfo.txt"))
logmsg("Listo. Índice de figuras: ", file.path(run_dir, "figure_index.tsv"))
