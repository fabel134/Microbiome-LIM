# =============================================================================
#  FUNCTIONS — Extended alpha and beta diversity (SynComs, Agave marmorata)
#  Loaded by 5.-DiversityAnalysis-T12-ITS-16S-extended.R. Contains no
#  parameters: everything editable is in config-diversity-extended.R
# =============================================================================

# ------------------------------------------------------------ utilities -----
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fmt_p   <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                                                    formatC(p, format = "f", digits = 3)))
fmt_num <- function(x, d = 2) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
safe_name <- function(x) gsub("-+", "-", gsub("[^A-Za-z0-9.+_-]+", "-", x))
write_tsv <- function(x, file) {
  if (is.null(x)) return(invisible(NULL))
  utils::write.table(x, file = file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
bind_rows_safe <- function(lst) {
  lst <- Filter(function(z) !is.null(z) && nrow(z) > 0, lst)
  if (length(lst) == 0) return(NULL)
  cols <- unique(unlist(lapply(lst, names)))
  lst <- lapply(lst, function(z) { for (cc in setdiff(cols, names(z))) z[[cc]] <- NA; z[, cols, drop = FALSE] })
  out <- do.call(rbind, lst); rownames(out) <- NULL; out
}

# ------------------------------------------------------------ logging -------
.LOG <- new.env()
.LOG$file <- NULL; .LOG$skips <- list(); .LOG$figs <- list()
logmsg <- function(...) {
  m <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste0(...))
  message(m)
  if (!is.null(.LOG$file)) cat(m, "\n", file = .LOG$file, append = TRUE, sep = "")
}
log_skip <- function(amplicon, analysis, design_id, panel, reason) {
  .LOG$skips[[length(.LOG$skips) + 1]] <- data.frame(
    amplicon = amplicon, analysis = analysis, design_id = design_id,
    panel = panel, reason = reason, stringsAsFactors = FALSE)
}
log_fig <- function(row) {
  if (length(row$file) == 0) return(invisible(NULL))   # the figure could not be saved (already logged)
  .LOG$figs[[length(.LOG$figs) + 1]] <- as.data.frame(row, stringsAsFactors = FALSE)
}

make_run_dir <- function(root) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  ex   <- list.dirs(root, full.names = FALSE, recursive = FALSE)
  nums <- suppressWarnings(as.integer(sub("^run-", "", ex[grepl("^run-[0-9]+$", ex)])))
  n    <- if (length(nums) == 0) 1 else max(nums) + 1
  d    <- file.path(root, sprintf("run-%03d", n))
  for (s in c("figures", "stats", "rds", "logs", "scripts")) dir.create(file.path(d, s), recursive = TRUE)
  d
}

# --------------------------------------------------------- data loading -----
load_amplicon <- function(amp, cfg) {
  dir   <- cfg$input_dir[[amp]]
  f_otu <- file.path(dir, paste("otu.table", cfg$data_name, "txt", sep = "."))
  f_met <- file.path(dir, paste("metadata.table", cfg$data_name, "txt", sep = "."))
  for (f in c(f_otu, f_met)) if (!file.exists(f)) stop("Input file not found: ", f)
  otu <- read.delim(file = f_otu)                       # [ORIGINAL] read.delim with default values
  num <- vapply(otu, is.numeric, logical(1))
  if (!all(num)) {                                      # OTU ID column with a header
    if (sum(!num) == 1 && !num[1]) { rownames(otu) <- otu[[1]]; otu <- otu[, -1, drop = FALSE] }
    else stop("The OTU table has non-numeric columns: ", paste(names(otu)[!num], collapse = ", "))
  }
  colnames(otu) <- if (cfg$strip_x == "all") gsub("X", "", colnames(otu)) else
    sub("^X(?=[0-9])", "", colnames(otu), perl = TRUE)
  met <- read.delim(file = f_met)
  idc <- cfg$id_column[[amp]]
  if (!idc %in% names(met)) stop("ID column '", idc, "' is not in ", f_met)
  met[[idc]] <- as.character(met[[idc]])
  ids_match <- data.frame(
    check = c("samples in OTU table", "samples in metadata", "duplicated IDs in metadata",
              "duplicated IDs in OTU table", "in OTU but not in metadata", "in metadata but not in OTU",
              "metadata IDs containing 'X'"),
    n = c(ncol(otu), nrow(met), sum(duplicated(met[[idc]])), sum(duplicated(colnames(otu))),
          length(setdiff(colnames(otu), met[[idc]])), length(setdiff(met[[idc]], colnames(otu))),
          sum(grepl("X", met[[idc]]))),
    ids = c("", "", paste(unique(met[[idc]][duplicated(met[[idc]])]), collapse = ";"),
            paste(unique(colnames(otu)[duplicated(colnames(otu))]), collapse = ";"),
            paste(setdiff(colnames(otu), met[[idc]]), collapse = ";"),
            paste(setdiff(met[[idc]], colnames(otu)), collapse = ";"),
            paste(met[[idc]][grepl("X", met[[idc]])], collapse = ";")),
    stringsAsFactors = FALSE)
  if (any(duplicated(met[[idc]]))) stop("Duplicated IDs in metadata (", amp, "). See id_matching.tsv")
  rownames(met) <- met[[idc]]
  met <- met[order(met[[idc]]), , drop = FALSE]
  common <- colnames(otu)[colnames(otu) %in% rownames(met)]
  met <- met[common, , drop = FALSE]                    # [ORIGINAL] met = met[colnames(otu), ]
  list(otu = otu, met = met, idc = idc, ids_match = ids_match, files = c(otu = f_otu, metadata = f_met))
}

apply_filters <- function(met, amp, cfg) {
  n0   <- nrow(met)
  ex_s <- cfg$exclude_sampling[[amp]] %||% character(0)
  ex_c <- cfg$exclude_compartment[[amp]] %||% character(0)
  keep <- rep(TRUE, nrow(met))
  # the original subset(met, x != "A") also drops the NAs of that column
  if (length(ex_s)) keep <- keep & !is.na(met$sampling) & !(met$sampling %in% ex_s)
  if (length(ex_c)) keep <- keep & !is.na(met$compartment) & !(met$compartment %in% ex_c)
  keep <- keep & !is.na(met$treatment) & met$treatment %in% cfg$treatments_keep
  rep_df <- data.frame(
    step = c("samples with metadata", paste0("exclude sampling: ", paste(ex_s, collapse = ",") %||% "-"),
             paste0("exclude compartment: ", paste(ex_c, collapse = ",")),
             paste0("keep treatment: ", paste(cfg$treatments_keep, collapse = ",")), "final samples"),
    n_removed = c(NA, sum(!is.na(met$sampling) & met$sampling %in% ex_s | (length(ex_s) > 0 & is.na(met$sampling))),
                  sum(!is.na(met$compartment) & met$compartment %in% ex_c | (length(ex_c) > 0 & is.na(met$compartment))),
                  sum(is.na(met$treatment) | !met$treatment %in% cfg$treatments_keep), NA),
    n = c(n0, NA, NA, NA, sum(keep)), stringsAsFactors = FALSE)
  list(met = met[keep, , drop = FALSE], report = rep_df)
}

prepare_factors <- function(met, cfg) {
  for (v in cfg$factors) {
    if (!v %in% names(met)) stop("Column '", v, "' is missing from the metadata.")
    x   <- as.character(met[[v]])
    unk <- setdiff(unique(x[!is.na(x)]), cfg$level_order)
    if (length(unk)) stop("Unrecognized level(s) in '", v, "': ", paste(unk, collapse = ", "),
                          ". factor(level = pc) would turn them into NA. Add them to cfg$level_order.")
    met[[v]] <- factor(x, levels = intersect(cfg$level_order, unique(x)))
  }
  reg <- unname(cfg$region_map[as.character(met$compartment)])
  met$region <- factor(reg, levels = intersect(cfg$level_order, unique(reg[!is.na(reg)])))
  if (!is.null(cfg$plant_id_columns)) {
    miss <- setdiff(cfg$plant_id_columns, names(met))
    if (length(miss)) stop("cfg$plant_id_columns has columns that do not exist: ", paste(miss, collapse = ", "))
    met$plant_id <- do.call(paste, c(lapply(cfg$plant_id_columns, function(cc) as.character(met[[cc]])), sep = "|"))
    met$plant_id[apply(is.na(met[, cfg$plant_id_columns, drop = FALSE]), 1, any)] <- NA
    met$plant_id[as.character(met$compartment) == "soil"] <- NA   # soil is not a plant
  } else met$plant_id <- NA_character_
  met
}

# ------------------------------------------------- metadata checks ---------
factor_relation <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  tab <- table(droplevels(as.factor(a[ok])), droplevels(as.factor(b[ok])))
  if (nrow(tab) < 2 || ncol(tab) < 2) return(c(relation = "single level", empty_cells = NA))
  a_in_b <- all(rowSums(tab > 0) == 1); b_in_a <- all(colSums(tab > 0) == 1)
  empty  <- sum(tab == 0)
  rel <- if (a_in_b && b_in_a) "alias 1:1 (confounded)" else if (a_in_b) "var1 nested in var2" else
    if (b_in_a) "var2 nested in var1" else if (empty == 0) "fully crossed" else "partially crossed"
  c(relation = rel, empty_cells = empty)
}

metadata_report <- function(met, cfg, amp, out_dir) {
  vars <- c(cfg$factors, "region")
  lev <- bind_rows_safe(lapply(vars, function(v) {
    tb <- table(met[[v]], useNA = "ifany")
    data.frame(variable = v, level = ifelse(is.na(names(tb)), "<NA>", names(tb)), n = as.integer(tb))
  }))
  write_tsv(lev, file.path(out_dir, "metadata_levels.tsv"))
  prs <- utils::combn(vars, 2, simplify = FALSE)
  rel <- bind_rows_safe(lapply(prs, function(p) {
    r <- factor_relation(met[[p[1]]], met[[p[2]]])
    data.frame(var1 = p[1], var2 = p[2], relation = r[["relation"]], empty_cells = r[["empty_cells"]])
  }))
  write_tsv(rel, file.path(out_dir, "metadata_factor_relations.tsv"))
  ct <- bind_rows_safe(lapply(prs, function(p) {
    tb <- as.data.frame(table(met[[p[1]]], met[[p[2]]]))
    names(tb) <- c("level1", "level2", "n"); cbind(var1 = p[1], var2 = p[2], tb)
  }))
  write_tsv(ct, file.path(out_dir, "metadata_crosstabs.tsv"))
  cells <- as.data.frame(table(met[, cfg$factors]))
  names(cells)[ncol(cells)] <- "n"
  cells$status <- ifelse(cells$n == 0, "missing", ifelse(cells$n == 1, "unreplicated", "replicated"))
  write_tsv(cells, file.path(out_dir, "metadata_design_cells.tsv"))
  na_tab <- data.frame(variable = names(met), n_NA = vapply(met, function(x) sum(is.na(x) | x == ""), integer(1)))
  write_tsv(na_tab, file.path(out_dir, "metadata_missing_values.tsv"))
  # Possible plant/replicate identifiers
  cand <- intersect(c("replica", "plant", "planta", "plant_id", "individuo", "pot", "maceta"), names(met))
  pc <- bind_rows_safe(lapply(cand, function(cc) {
    defs <- list(cc, c("treatment", "sampling", cc), c("treatment", "sampling", "site", cc))
    bind_rows_safe(lapply(defs, function(d) {
      id <- do.call(paste, c(lapply(d, function(z) as.character(met[[z]])), sep = "|"))
      ncomp <- tapply(as.character(met$compartment), id, function(x) length(unique(x)))
      nsam  <- table(id)
      data.frame(id_definition = paste(d, collapse = "+"), n_ids = length(nsam),
                 ids_with_1_sample = sum(nsam == 1), ids_with_2plus_samples = sum(nsam > 1),
                 ids_spanning_2plus_compartments = sum(ncomp > 1), max_samples_per_id = max(nsam))
    }))
  }))
  if (!is.null(pc)) write_tsv(pc, file.path(out_dir, "plant_id_check.tsv"))
  list(levels = lev, relations = rel, cells = cells, plant_check = pc)
}

# ---------------------------------------------------------- palettes --------
build_palettes <- function(met, cfg) {
  lv <- function(v) levels(droplevels(met[[v]]))
  map_unnamed <- function(levels, values, what) {
    if (length(levels) > length(values)) logmsg("WARNING: ", what, " palette has fewer colours than levels; colours are recycled.")
    stats::setNames(rep(values, length.out = length(levels)), levels)
  }
  tb <- cfg$pal_treatment_box
  miss <- setdiff(lv("treatment"), names(tb))
  if (length(miss)) { logmsg("WARNING: no box colour for ", paste(miss, collapse = ","), "; grey50 is used."); tb[miss] <- "grey50" }
  site_pal <- stats::setNames(cfg$my_pal(max(2, length(lv("site"))))[seq_along(lv("site"))], lv("site"))
  col_nmds <- list(treatment   = map_unnamed(lv("treatment"),   cfg$pal_nmds_treatment,   "treatment"),
                   compartment = map_unnamed(lv("compartment"), cfg$pal_nmds_compartment, "compartment"),
                   sampling    = map_unnamed(lv("sampling"),    cfg$pal_nmds_sampling,    "sampling"),
                   site = site_pal, region = cfg$pal_region)
  list(fill = list(treatment = tb, compartment = col_nmds$compartment, sampling = col_nmds$sampling,
                   site = site_pal, region = cfg$pal_region),
       colour = col_nmds,
       shape = list(sampling    = map_unnamed(lv("sampling"), cfg$shapes_nmds_sampling, "shape sampling"),
                    compartment = map_unnamed(lv("compartment"), cfg$shapes_nmds_compartment, "shape compartment")))
}

# ------------------------------------------------------ designs / panels -----
build_designs <- function(met, cfg) {
  vars <- c(cfg$factors, "region")
  vars <- vars[vapply(vars, function(v) nlevels(droplevels(met[[v]])) > 0, logical(1))]
  des  <- list()
  add  <- function(scope, focal, cond, samples, base_id)
    des[[length(des) + 1]] <<- list(scope = scope, focal = focal, cond = cond, samples = samples, base_id = base_id)
  for (focal in vars) {
    others <- setdiff(vars, focal)
    for (k in 0:min(cfg$max_conditioning, length(others))) {
      combs <- if (k == 0) list(character(0)) else utils::combn(others, k, simplify = FALSE)
      for (cond in combs) {
        both <- all(c("compartment", "region") %in% c(focal, cond))
        if (both && !(focal == "compartment" && "region" %in% cond)) next   # region is determined by compartment
        add("all", focal, cond, rownames(met), "all")
      }
    }
  }
  if (isTRUE(cfg$compartment_pairs)) {
    comps <- levels(droplevels(met$compartment))
    if (length(comps) >= 2) for (pr in utils::combn(comps, 2, simplify = FALSE)) {
      reg   <- unname(cfg$region_map[pr])
      scope <- paste0("pair:", pr[1], "-vs-", pr[2], if (reg[1] == reg[2]) paste0(" (within ", reg[1], ")") else " (aerial vs belowground)")
      ids   <- rownames(met)[as.character(met$compartment) %in% pr]
      oth   <- intersect(c("treatment", "sampling", "site"), vars)
      for (k in 0:min(cfg$max_conditioning, length(oth))) {
        combs <- if (k == 0) list(character(0)) else utils::combn(oth, k, simplify = FALSE)
        for (cond in combs) add(scope, "compartment", cond, ids, paste0("pair:", pr[1], "-vs-", pr[2]))
      }
    }
  }
  des
}

panel_partition_key <- function(ids, g) {
  g <- droplevels(as.factor(g))
  ks <- vapply(levels(g), function(l) paste(sort(ids[g == l]), collapse = ","), character(1))
  paste(sort(ks), collapse = "||")
}

make_panels <- function(df, focal, cond, cfg) {
  vars <- c(focal, cond)
  df   <- df[stats::complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]
  dropped_soil <- 0
  if (focal == "treatment" && !isTRUE(cfg$soil_in_treatment_tests)) {
    dropped_soil <- sum(df$compartment == "soil", na.rm = TRUE)
    df <- df[is.na(df$compartment) | df$compartment != "soil", , drop = FALSE]
  }
  if (nrow(df) == 0) return(list(panels = list(), dropped_soil = dropped_soil))
  if (length(cond) == 0) {
    pl <- list(df); labs <- "all samples"
  } else {
    key <- interaction(lapply(cond, function(v) droplevels(df[[v]])), drop = TRUE, lex.order = TRUE, sep = "\r")
    pl  <- split(df, key, drop = TRUE)
    labs <- vapply(pl, function(d) paste(paste0(cond, " = ", vapply(cond, function(v) as.character(d[[v]][1]), "")), collapse = "\n"), "")
  }
  for (i in seq_along(pl)) pl[[i]]$panel_label <- labs[i]
  list(panels = stats::setNames(pl, labs), dropped_soil = dropped_soil)
}

# ------------------------------------------------- dependence (plants) ------
dependence_code <- function(g, plant) {
  if (all(is.na(plant))) return("unknown")
  ok <- !is.na(plant)
  tab <- table(plant[ok])
  if (all(tab == 1)) return("independent")
  varies <- tapply(as.character(g[ok]), plant[ok], function(x) length(unique(x)) > 1)
  if (any(varies)) "within" else "between"
}
dependence_label <- c(unknown = "unknown (no plant ID)",
                      independent = "independent (one sample per plant)",
                      within = "repeated measures: the factor varies within plant",
                      between = "pseudoreplication: several samples per plant in the same group")

# ------------------------------------------------------ alpha tests ---------
# FSA >= 0.10 prints the dunn.test tables to the console; they are silenced.
quiet_dunn <- function(y, g, method = "bh") {
  out <- NULL
  utils::capture.output(suppressMessages(out <- FSA::dunnTest(y ~ g, data = data.frame(y = y, g = g), method = method)))
  out$res
}
shapiro_p <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3 || length(x) > 5000 || stats::sd(x) == 0) return(NA_real_)
  tryCatch(stats::shapiro.test(x)$p.value, error = function(e) NA_real_)
}
bf_levene <- function(y, g) {   # median-centred Levene (Brown-Forsythe)
  z <- abs(y - stats::ave(y, g, FUN = stats::median))
  a <- tryCatch(stats::anova(stats::lm(z ~ g)), error = function(e) NULL)
  if (is.null(a)) return(c(F = NA, p = NA))
  c(F = a$`F value`[1], p = a$`Pr(>F)`[1])
}

alpha_independent <- function(y, g, cfg) {
  g  <- droplevels(g); k <- nlevels(g)
  sw <- vapply(levels(g), function(l) shapiro_p(y[g == l]), numeric(1))
  norm_txt <- paste0("Shapiro p: ", paste(names(sw), fmt_p(sw), sep = "=", collapse = "; "))
  normal <- all(!is.na(sw)) && all(sw > cfg$alpha_level)
  res <- list(normality = norm_txt, variance = NA, pairwise = NULL)
  if (k == 2) {
    lev <- bf_levene(y, g)
    res$variance <- paste0("Levene(BF) F=", fmt_num(lev[["F"]]), ", p=", fmt_p(lev[["p"]]))
    if (normal || any(is.na(sw))) {
      equal <- normal && !is.na(lev[["p"]]) && lev[["p"]] > cfg$alpha_level
      tt <- tryCatch(stats::t.test(y ~ g, var.equal = equal), error = function(e) NULL)
      if (is.null(tt)) return(c(res, list(test = "t (not computable: zero variance)", stat_name = "t", stat = NA, df = NA, p = NA)))
      return(c(res, list(test = if (equal) "Student t" else "Welch t", stat_name = "t",
                         stat = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
                         note = if (any(is.na(sw))) "normality not testable in a group; Welch is used" else "")))
    }
    wt <- suppressWarnings(stats::wilcox.test(y ~ g, exact = NULL))
    return(c(res, list(test = "Wilcoxon-Mann-Whitney", stat_name = "W", stat = unname(wt$statistic), df = NA,
                       p = wt$p.value, note = "non-normal (Shapiro p <= alpha): rank test")))
  }
  kw <- stats::kruskal.test(y ~ g)
  dn <- tryCatch(quiet_dunn(y, g, tolower(cfg$p_adjust_method)),
                 error = function(e) NULL)
  if (!is.null(dn)) res$pairwise <- data.frame(comparison = dn$Comparison, method = paste0("Dunn (", cfg$p_adjust_method, ")"),
                                               statistic = dn$Z, p = dn$P.unadj, p_adj_within_panel = dn$P.adj)
  c(res, list(test = "Kruskal-Wallis", stat_name = "H", stat = unname(kw$statistic),
              df = unname(kw$parameter), p = kw$p.value, note = ""))
}

alpha_paired <- function(y, g, plant, cfg) {
  g <- droplevels(g); lv <- levels(g); k <- length(lv)
  compl <- names(which(tapply(as.character(g), plant, function(x) length(x) == k && setequal(x, lv))))
  if (length(compl) < cfg$min_n_group) return(NULL)
  keep <- plant %in% compl
  w <- stats::reshape(data.frame(y = y[keep], g = as.character(g[keep]), b = plant[keep]),
                      idvar = "b", timevar = "g", direction = "wide")
  m <- as.matrix(w[, paste0("y.", lv)]); colnames(m) <- lv
  note <- paste0("complete blocks: ", length(compl), " plants; dropped ", sum(!keep), " samples without a complete block")
  if (k == 2) {
    dif <- m[, 1] - m[, 2]; sp <- shapiro_p(dif)
    if (!is.na(sp) && sp > cfg$alpha_level) {
      tt <- stats::t.test(m[, 1], m[, 2], paired = TRUE)
      return(list(test = "t pareada", stat_name = "t", stat = unname(tt$statistic), df = unname(tt$parameter),
                  p = tt$p.value, normality = paste0("Shapiro (diferencias) p=", fmt_p(sp)), variance = NA,
                  pairwise = NULL, note = note, n_used = sum(keep)))
    }
    wt <- suppressWarnings(stats::wilcox.test(m[, 1], m[, 2], paired = TRUE))
    return(list(test = "Wilcoxon signed-rank", stat_name = "V", stat = unname(wt$statistic), df = NA,
                p = wt$p.value, normality = paste0("Shapiro (diferencias) p=", fmt_p(sp)), variance = NA,
                pairwise = NULL, note = note, n_used = sum(keep)))
  }
  fr <- stats::friedman.test(m)
  prs <- utils::combn(lv, 2, simplify = FALSE)
  pw <- bind_rows_safe(lapply(prs, function(p) {
    wt <- suppressWarnings(stats::wilcox.test(m[, p[1]], m[, p[2]], paired = TRUE))
    data.frame(comparison = paste(p[1], "-", p[2]), method = "Wilcoxon signed-rank",
               statistic = unname(wt$statistic), p = wt$p.value)
  }))
  pw$p_adj_within_panel <- stats::p.adjust(pw$p, method = cfg$p_adjust_method)
  list(test = "Friedman", stat_name = "Q", stat = unname(fr$statistic), df = unname(fr$parameter), p = fr$p.value,
       normality = NA, variance = NA, pairwise = pw, note = note, n_used = sum(keep))
}

run_alpha_test <- function(d, index, focal, cfg) {
  y <- d[[index]]; g <- droplevels(d[[focal]]); plant <- d$plant_id
  dep <- dependence_code(g, plant)
  if (dep == "within") {
    r <- alpha_paired(y, g, plant, cfg)
    if (!is.null(r)) return(c(r, list(dependence = dependence_label[["within"]])))
    dep_txt <- paste(dependence_label[["within"]], "| incomplete blocks: independent test (dependence NOT modelled)")
  } else dep_txt <- dependence_label[[dep]]
  if (dep == "between" && cfg$pseudorep_action == "plant_mean") {
    agg <- stats::aggregate(y ~ plant + g, data = data.frame(y = y, plant = plant, g = g), FUN = mean)
    r <- alpha_independent(agg$y, droplevels(agg$g), cfg)
    r$note <- paste(r$note %||% "", "| index averaged per plant"); r$n_used <- nrow(agg)
    return(c(r, list(dependence = dep_txt)))
  }
  r <- alpha_independent(y, g, cfg); r$n_used <- length(y)
  c(r, list(dependence = dep_txt))
}

# ------------------------------------------------- permutations / beta ------
perm_design <- function(g, plant, cfg) {
  dep <- dependence_code(g, plant)
  if (dep == "within")
    return(list(how = permute::how(blocks = factor(plant), nperm = cfg$perm_n),
                note = "permutations restricted within plant (blocks)", dep = dep))
  if (dep == "between") {
    sz <- table(plant)
    if (length(unique(sz)) == 1)
      return(list(how = permute::how(plots = permute::Plots(strata = factor(plant), type = "free"),
                                     within = permute::Within(type = "none"), nperm = cfg$perm_n),
                  note = "whole plants permuted (whole-plot)", dep = dep))
    return(list(how = permute::how(nperm = cfg$perm_n), dep = dep,
                note = "possible pseudoreplication: plants with different numbers of samples; free permutation"))
  }
  list(how = permute::how(nperm = cfg$perm_n), note = "free permutation", dep = dep)
}

n_perm_used <- function(res) {
  h <- paste(attr(res, "heading"), collapse = " ")
  as.integer(sub(".*Number of permutations: *([0-9]+).*", "\\1", h))
}

beta_tests <- function(dmat, ids, g, plant, cfg) {
  g  <- droplevels(as.factor(g)); k <- nlevels(g)
  dd <- stats::as.dist(dmat[ids, ids])
  pd <- perm_design(g, plant, cfg)
  df <- data.frame(g = g)
  set.seed(cfg$perm_seed)
  ad <- tryCatch(vegan::adonis2(dd ~ g, data = df, permutations = pd$how), error = function(e) e)
  if (inherits(ad, "error")) {
    pd <- list(how = permute::how(nperm = cfg$perm_n), note = paste("permutation design not applicable (", conditionMessage(ad), "); free permutation"), dep = pd$dep)
    set.seed(cfg$perm_seed); ad <- vegan::adonis2(dd ~ g, data = df, permutations = pd$how)
  }
  perma <- data.frame(Df = ad$Df[1], Df_resid = ad$Df[2], SumOfSqs = ad$SumOfSqs[1], pseudo_F = ad$F[1],
                      R2 = ad$R2[1], p = ad$`Pr(>F)`[1], n_perm = n_perm_used(ad), perm_design = pd$note,
                      dependence = dependence_label[[pd$dep]])
  disp <- NULL; disp_pw <- NULL
  if (all(table(g) >= 2)) {
    bd <- tryCatch(vegan::betadisper(dd, g), error = function(e) NULL)
    if (!is.null(bd)) {
      set.seed(cfg$perm_seed)
      pt <- tryCatch(vegan::permutest(bd, permutations = pd$how, pairwise = k > 2), error = function(e) NULL)
      if (!is.null(pt)) {
        disp <- data.frame(Df = pt$tab$Df[1], F = pt$tab$F[1], p = pt$tab$`Pr(>F)`[1],
                           n_perm = pt$tab$N.Perm[1], type = "median (betadisper default)",
                           mean_dist_by_group = paste(names(bd$group.distances), fmt_num(bd$group.distances, 3), sep = "=", collapse = "; "))
        if (k > 2 && !is.null(pt$pairwise$permuted)) {
          pp <- pt$pairwise$permuted
          disp_pw <- data.frame(comparison = names(pp), p = unname(pp),
                                p_adj_within_panel = stats::p.adjust(unname(pp), method = cfg$p_adjust_method))
        }
      }
    }
  }
  pw <- NULL
  if (k > 2) {
    prs <- utils::combn(levels(g), 2, simplify = FALSE)
    pw <- bind_rows_safe(lapply(prs, function(p) {
      sel <- g %in% p; g2 <- droplevels(g[sel]); ids2 <- ids[sel]
      pd2 <- perm_design(g2, plant[sel], cfg)
      set.seed(cfg$perm_seed)
      a2 <- tryCatch(vegan::adonis2(stats::as.dist(dmat[ids2, ids2]) ~ g2, data = data.frame(g2 = g2), permutations = pd2$how),
                     error = function(e) { set.seed(cfg$perm_seed)
                       vegan::adonis2(stats::as.dist(dmat[ids2, ids2]) ~ g2, data = data.frame(g2 = g2), permutations = cfg$perm_n) })
      data.frame(comparison = paste(p[1], "-", p[2]), n1 = sum(g2 == p[1]), n2 = sum(g2 == p[2]),
                 pseudo_F = a2$F[1], R2 = a2$R2[1], p = a2$`Pr(>F)`[1], n_perm = n_perm_used(a2))
    }))
    pw$p_adj_within_panel <- stats::p.adjust(pw$p, method = cfg$p_adjust_method)
  }
  list(permanova = perma, permdisp = disp, permdisp_pw = disp_pw, permanova_pw = pw)
}

# --------------------------------------------------------- ordinations ------
.ORD <- new.env()
run_nmds <- function(dmat, ids, cfg, ord_id) {
  key <- paste(sort(ids), collapse = ",")
  if (!is.null(.ORD[[key]])) return(.ORD[[key]])
  dd <- stats::as.dist(dmat[ids, ids])
  set.seed(cfg$nmds_seed)
  m <- tryCatch(vegan::monoMDS(dd, k = cfg$nmds_k), error = function(e) e)   # [ORIGINAL] monoMDS(scaling)
  if (inherits(m, "error")) return(list(ok = FALSE, reason = conditionMessage(m)))
  conv <- c("1" = "no (maxit reached)", "2" = "yes (stress < smin)", "3" = "yes (stress ratio)",
            "4" = "yes (gradient < sfgrmin)")[as.character(m$icause)]
  chk_stress <- NA; chk_conv <- NA
  if (cfg$nmds_check_tries > 0) {
    set.seed(cfg$nmds_seed)
    mm <- tryCatch(suppressWarnings(vegan::metaMDS(dd, k = cfg$nmds_k, trymax = cfg$nmds_check_tries, trace = 0)),
                   error = function(e) NULL)
    if (!is.null(mm)) { chk_stress <- mm$stress; chk_conv <- isTRUE(mm$converged) }
  }
  pts <- data.frame(sample = rownames(m$points), MDS1 = m$points[, 1], MDS2 = m$points[, 2], stringsAsFactors = FALSE)
  flag <- c(if (m$stress < 1e-4) "stress ~ 0: too few data for a reliable ordination",
            if (!is.na(chk_stress) && chk_stress < m$stress - 0.01) "possible local optimum (metaMDS found lower stress)",
            if (m$stress > 0.2) "stress > 0.2: unreliable 2D representation")
  res <- list(ok = TRUE, ord_id = ord_id, n = length(ids), points = pts, stress = m$stress, icause = m$icause,
              iters = m$iters, converged = unname(conv), check_stress = chk_stress, check_converged = chk_conv,
              flag = paste(flag, collapse = "; "), samples = paste(sort(ids), collapse = ";"))
  .ORD[[key]] <- res
  res
}

# ------------------------------------------------------------ figures -------
save_plot <- function(p, base, width, height, cfg, colormodel = "srgb") {
  files <- character(0)
  f_pdf <- paste0(base, ".pdf")
  ok_pdf <- tryCatch({
    grDevices::pdf(f_pdf, width = width, height = height, colormodel = colormodel, compress = cfg$pdf_compress)
    print(p); grDevices::dev.off(); TRUE },
    error = function(e) { if (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE)
      logmsg("WARNING: could not save ", f_pdf, ": ", conditionMessage(e))
      log_skip("", "figure", "", basename(f_pdf), paste("error while saving:", conditionMessage(e))); FALSE })
  if (!ok_pdf) return(files)
  files <- c(files, f_pdf)
  f_svg <- paste0(base, ".svg")
  ok <- tryCatch({
    if (requireNamespace("svglite", quietly = TRUE)) svglite::svglite(f_svg, width = width, height = height)
    else grDevices::svg(f_svg, width = width, height = height)
    print(p); grDevices::dev.off(); TRUE }, error = function(e) { try(grDevices::dev.off(), silent = TRUE); FALSE })
  if (ok) files <- c(files, f_svg)
  files
}

page_split <- function(labels, maxp) split(labels, ceiling(seq_along(labels) / maxp))
fig_dims <- function(n, cfg, w1, h1) {
  if (n == 1) return(c(w1, h1))
  nc <- min(n, cfg$panel_ncol); nr <- ceiling(n / nc)
  c(4.6 * nc + 3.2, 4.4 * nr + 1.6)
}

alpha_annotation <- function(r, n_by, excluded, n_panel = NA) {
  if (is.null(r)) return(paste0("no test\n", n_by))
  if (!is.na(n_panel) && !is.null(r$n_used) && r$n_used < n_panel) n_by <- paste0(n_by, "\nn used in the test: ", r$n_used,
    if (grepl("blocks", r$note %||% "")) " (complete blocks per plant)" else if (grepl("plant", r$note %||% "")) " (mean per plant)" else "")
  st <- if (is.na(r$stat)) "" else paste0(r$stat_name, " = ", fmt_num(r$stat), if (!is.na(r$df)) paste0(", gl = ", fmt_num(r$df, if (r$df %% 1 == 0) 0 else 1)) else "", ", ")
  txt <- paste0(r$test, ": ", st, "p = ", fmt_p(r$p), "\n", n_by)
  if (nzchar(excluded)) txt <- paste0(txt, "\nexcluidos (n<min): ", excluded)
  txt
}
n_by_text <- function(g) { tb <- table(droplevels(g)); paste(strwrap(paste0("n: ", paste(names(tb), tb, sep = "=", collapse = ", ")), 46), collapse = "\n") }

plot_alpha <- function(df, index, focal, ann, pals, cfg, title, n_panels) {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[focal]], y = .data[[index]], fill = .data[[focal]])) +
    ggplot2::geom_boxplot(colour = "black", linewidth = 0.7, outlier.shape = NA, alpha = 0.7) +
    ggplot2::geom_point(ggplot2::aes(shape = sampling, colour = sampling), size = 3, alpha = 0.6,
                        position = ggplot2::position_jitter(width = 0.2, height = 0, seed = 1)) +
    ggplot2::scale_shape_manual(values = cfg$shape_jitter_sampling) +
    ggplot2::scale_fill_manual(values = pals$fill[[focal]]) +
    ggplot2::scale_colour_manual(values = cfg$pal_jitter_sampling) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.42))) +
    ggplot2::geom_text(data = ann, ggplot2::aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                       hjust = -0.03, vjust = 1.1, size = cfg$annot_size, lineheight = 0.9) +
    ggplot2::scale_x_discrete(labels = function(x) sub(".", "\n", x, fixed = TRUE)) +   # root.endosphere -> root / endosphere
    ggplot2::labs(y = index, title = title) + tema + tema_title
  if (n_panels > 1 || !identical(unique(as.character(df$panel_label)), "all samples"))
    p <- p + ggplot2::facet_wrap(~panel_label, ncol = min(n_panels, cfg$panel_ncol), scales = "free_x") + tema_multi
  p
}

plot_nmds <- function(pts, focal, shape_var, ann, pals, cfg, title, n_panels, background = NULL, free = FALSE) {
  size <- if (n_panels == 1) 7 else 3.5                    # [ORIGINAL] size = 7 in single-panel figures
  p <- ggplot2::ggplot(pts, ggplot2::aes(x = MDS1, y = MDS2)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_vline(xintercept = 0, linetype = 2)
  if (!is.null(background) && nrow(background))
    p <- p + ggplot2::geom_point(data = background, ggplot2::aes(x = MDS1, y = MDS2), colour = "grey85",
                                 size = size * 0.55, inherit.aes = FALSE)
  p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data[[focal]], shape = .data[[shape_var]]), size = size) +
    ggplot2::scale_colour_manual(values = pals$colour[[focal]]) +
    ggplot2::scale_shape_manual(values = pals$shape[[shape_var]]) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.55))) +
    ggplot2::geom_text(data = ann, ggplot2::aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                       hjust = -0.03, vjust = 1.1, size = cfg$annot_size, lineheight = 0.9) +
    ggplot2::labs(x = "NMDS1", y = "NMDS2", title = title) + tema + tema_title
  if (n_panels > 1 || !identical(unique(as.character(pts$panel_label)), "all samples"))
    p <- p + ggplot2::facet_wrap(~panel_label, ncol = min(n_panels, cfg$panel_ncol), scales = if (free) "free" else "fixed") + tema_multi
  p
}

beta_annotation <- function(bt, ord, n_by, excluded, base_txt) {
  s <- if (is.null(ord) || !isTRUE(ord$ok)) "stress: NA" else
    paste0("stress", base_txt, " = ", fmt_num(ord$stress, 3), " (convergencia: ", ord$converged, ")")
  if (is.null(bt)) return(paste0(s, "\nno test\n", n_by))
  pm <- bt$permanova
  t1 <- paste0("PERMANOVA: F = ", fmt_num(pm$pseudo_F), ", R² = ", fmt_num(pm$R2, 3), ", p = ", fmt_p(pm$p), " (", pm$n_perm, " perm.)")
  t2 <- if (is.null(bt$permdisp)) "PERMDISP: not applicable" else
    paste0("PERMDISP: F = ", fmt_num(bt$permdisp$F), ", p = ", fmt_p(bt$permdisp$p))
  txt <- paste(s, t1, t2, n_by, sep = "\n")
  if (nzchar(excluded)) txt <- paste0(txt, "\nexcluded from the test (n<min): ", excluded)
  txt
}
