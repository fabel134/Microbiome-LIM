#!/usr/bin/env Rscript
# =============================================================================
# growth-rate-leaf-area.R  (v3: T18 ligado con las hojas de campo originales)
# Agave marmorata + SynComs. Responde a la crítica de pseudorreplicación:
#   (A) tasas de crecimiento POR PLANTA (T6->T12, T12->T18, T6->T18)
#   (B) modelo lineal mixto con la planta como efecto aleatorio (T6-T18)
#   (C) tasa por grupo T0->T6 (T0 no se puede ligar planta por planta)
#   (D) Kruskal-Wallis dentro de cada tiempo (estilo del manuscrito)
#
# Uso: Rscript growth-rate-leaf-area.R <datos.xlsx> <bitacora.xlsx|NA> <salida>
# Paquetes: readxl, dplyr, tidyr, ggplot2, nlme (nlme viene con R).
# =============================================================================
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(nlme)
})

# ---------------------------------------------------------------- CONFIG -----
args <- commandArgs(trailingOnly = TRUE)
input_xlsx    <- if (length(args) >= 1) args[1] else "mediciones-verificadas.xlsx"  # o el Excel original
notebook_xlsx <- if (length(args) >= 2) args[2] else "Auge-Mezcalero-2022al2023.xlsx"
out_dir       <- if (length(args) >= 3) args[3] else "growth-rate-results-v3"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

k_shape <- 0.5                         # área = k * largo * ancho (Montgomery)
dates <- as.Date(c(T0 = "2022-11-08", T6 = "2023-05-17",      # bitácora
                   T12 = "2023-10-01", T18 = "2024-05-07"))   # hoja T18: 7/05/2024
names(dates) <- c("T0", "T6", "T12", "T18")
months_from_T0 <- setNames(as.numeric(dates - dates["T0"]) / 30.4375, names(dates))
t6_label_offset <- 169        # etiqueta T6 en el archivo = etiqueta de campo + 169
min_n     <- 3
n_boot    <- 5000
seed      <- 173612
trt_all   <- c("MOCK", "PFC", "PFCS", "CAMP", "EV", "EV+CAMP")
# 4o argumento opcional: tratamientos a analizar, p.ej. "MOCK,PFC,PFCS"
trt_order <- if (length(args) >= 4) trimws(strsplit(args[4], ",")[[1]]) else trt_all
stopifnot(all(trt_order %in% trt_all), "MOCK" %in% trt_order)
ref_trt   <- "MOCK"
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0", CAMP = "#F64971",
         EV = "#EB73B3", `EV+CAMP` = "#F6A04D")
log_msg <- character()
note <- function(...) { m <- paste0(...); log_msg <<- c(log_msg, m); message(m) }

# ---------- Correcciones de T18 a partir de las hojas de campo (7/05/2024) ---
# Hoja "monocultivo": filas medidas en orden -> etiquetas 580-615 del archivo
t18_mono_ids <- c(121, 115, 128, 46, 67, 124, 123, 156, 122, 138, 134, 167, 141,
                  133, 90, 35, 88, 86, 105, 37, 45, 49, 52, 50, 56, 51, 93, 101,
                  20, 165, 25, 4, 10, 98, 66, 91)
# Hoja "policultivo": etiquetas 623-634 del archivo
t18_poli_ids <- c(`623` = 109, `624` = 104, `625` = 116, `626` = 15, `627` = 157,
                  `628` = 139, `629` = 28, `630` = 162, `631` = 81, `632` = 130,
                  `633` = 119, `634` = 80)
t18_map <- tibble(etiqueta = c(580:615, as.integer(names(t18_poli_ids))),
                  campo_id = c(t18_mono_ids, unname(t18_poli_ids)))
t18_drop <- 616:622   # plantas de policultivo capturadas otra vez como "mono"
t18_fix_num <- tribble(
  ~etiqueta, ~variable,  ~valor, ~motivo,
  623,       "largo_cm", 12,     "planta 109: largo/ancho invertidos en hoja de campo; se usa la copia en limpio",
  623,       "ancho_cm", 8.6,    "planta 109: largo/ancho invertidos en hoja de campo; se usa la copia en limpio",
  614,       "ancho_cm", 6,      "planta 66: la hoja dice 6 (Excel 5)")
# (planta 119: el usuario verificó que el largo en T18 es 21.5, igual al Excel; no se corrige)
t18_fix_trt <- tribble(~etiqueta, ~tratamiento, ~motivo,
  625, "PFC", "planta 116: rango 113-130 = PFC y PFC en T12 (hoja T18 dice PFCS)")
t18_add <- tribble(   # en la hoja de campo pero ausentes en el Excel
  ~campo_id, ~tratamiento, ~sitio, ~largo_cm, ~ancho_cm, ~n_hojas,
  48,        "EV+CAMP",    "mono", 22.5,      10,        5,
  62,        "EV+CAMP",    "mono", 10,        5,         2)

# ------------------------------------------- PASO 1: limpieza e IDs ----------
# Hay dos formas de entrada:
#  (a) TABLA VERIFICADA (recomendada): hoja "Mediciones" con id_planta y valores ya revisados.
#      Si alguien escribe un valor en VALOR_CORRECTO_* se usa ese; "ELIMINAR" en COMENTARIO quita la fila.
#  (b) EXCEL ORIGINAL: se aplican las correcciones de T18 escritas arriba y se construye id_planta.
is_verified <- "Mediciones" %in% excel_sheets(input_xlsx)
if (is_verified) {
  num <- function(x) suppressWarnings(as.numeric(x))
  m <- read_excel(input_xlsx, sheet = "Mediciones")
  fixes <- c(largo_cm = "VALOR_CORRECTO_largo", ancho_cm = "VALOR_CORRECTO_ancho", n_hojas = "VALOR_CORRECTO_n_hojas")
  n_fix <- 0
  for (v in names(fixes)) if (fixes[[v]] %in% names(m)) {
    cc <- num(m[[fixes[[v]]]]); n_fix <- n_fix + sum(!is.na(cc))
    m[[v]] <- ifelse(is.na(cc), num(m[[v]]), cc)
  }
  com <- if ("COMENTARIO" %in% names(m)) toupper(coalesce(as.character(m$COMENTARIO), "")) else rep("", nrow(m))
  n_del <- sum(grepl("ELIMINAR", com)); m <- m[!grepl("ELIMINAR", com), ]
  m <- m %>% transmute(plant_id = as.character(id_planta), campo_id = num(etiqueta_campo),
                       etiqueta = num(etiqueta_excel_original), muestreo = trimws(muestreo),
                       tratamiento = gsub(" ", "", trimws(tratamiento)),
                       sitio = recode(trimws(sitio), monocultivo = "mono", policultivo = "campo"),
                       largo_cm = num(largo_cm), ancho_cm = num(ancho_cm), n_hojas = num(n_hojas))
  basal <- m %>% filter(muestreo == "T0") %>% mutate(tratamiento = "Basal")
  dat <- m %>% filter(muestreo != "T0")
  if ("Correcciones" %in% excel_sheets(input_xlsx))
    write.csv(read_excel(input_xlsx, sheet = "Correcciones"), file.path(out_dir, "field-sheet-corrections.csv"), row.names = FALSE)
  note("Entrada: tabla verificada (", basename(input_xlsx), "): ", nrow(basal), " plantas basales T0 + ", nrow(dat),
       " mediciones T6-T18; ", n_fix, " valores en VALOR_CORRECTO_*; ", n_del, " filas marcadas ELIMINAR.")
} else {
  raw <- read_excel(input_xlsx)
  dat <- raw %>%
    transmute(etiqueta = Etiqueta,
              largo_cm = `Altura (cm)`,   # largo de la 3a hoja desde el centro
              ancho_cm = `Grosor (cm)`,   # ancho máximo de esa hoja
              n_hojas  = `No. de Hojas`,
              sitio = trimws(sitio),
              tratamiento = gsub(" ", "", trimws(Tratamiento)),
              muestreo = trimws(Muestreo))

  # 1a. T0: línea base común (40 plantas copiadas a los 6 tratamientos)
  t0_sig <- dat %>% filter(muestreo == "T0") %>% group_by(tratamiento) %>%
    arrange(etiqueta, .by_group = TRUE) %>%
    summarise(v = paste(ancho_cm, n_hojas, collapse = ";"), .groups = "drop")
  stopifnot(n_distinct(t0_sig$v) == 1)
  basal <- dat %>% filter(muestreo == "T0", tratamiento == ref_trt) %>%
    mutate(tratamiento = "Basal", plant_id = paste0("B", etiqueta))
  note("T0: ", nrow(basal), " plantas basales (copiadas a 6 tratamientos; se usan una vez).")

  # 1b. Correcciones de T18
  corr_log <- bind_rows(
    tibble(etiqueta = t18_drop, accion = "eliminada",
           motivo = "duplicado de policultivo (623-629) marcado como mono"),
    t18_fix_num %>% transmute(etiqueta, accion = paste0(variable, " = ", valor), motivo),
    t18_fix_trt %>% transmute(etiqueta, accion = paste0("tratamiento = ", tratamiento), motivo),
    t18_add %>% transmute(etiqueta = NA, accion = paste0("agregada planta ", campo_id),
                          motivo = "en hoja de campo T18 (mono) pero ausente en el Excel"))
  write.csv(corr_log, file.path(out_dir, "field-sheet-corrections.csv"), row.names = FALSE)

  t18 <- dat %>% filter(muestreo == "T18", !etiqueta %in% t18_drop)
  for (i in seq_len(nrow(t18_fix_num))) {
    j <- t18$etiqueta == t18_fix_num$etiqueta[i]
    t18[j, t18_fix_num$variable[i]] <- t18_fix_num$valor[i]
  }
  for (i in seq_len(nrow(t18_fix_trt)))
    t18$tratamiento[t18$etiqueta == t18_fix_trt$etiqueta[i]] <- t18_fix_trt$tratamiento[i]
  t18 <- t18 %>% left_join(t18_map, by = "etiqueta")
  stopifnot(!any(is.na(t18$campo_id)))
  t18 <- bind_rows(t18, t18_add %>% mutate(muestreo = "T18", etiqueta = NA_real_))
  note("T18: ", length(t18_drop), " filas duplicadas eliminadas, ", nrow(t18_fix_num) + nrow(t18_fix_trt),
       " valores corregidos, ", nrow(t18_add), " plantas agregadas -> ", nrow(t18), " plantas.")

  # 1c. plant_id común: P<etiqueta de campo>
  dat <- bind_rows(
    dat %>% filter(muestreo == "T6")  %>% mutate(campo_id = etiqueta - t6_label_offset),
    dat %>% filter(muestreo == "T12") %>% mutate(campo_id = etiqueta),
    t18) %>%
    mutate(plant_id = paste0("P", campo_id))
  t6_ids <- dat$plant_id[dat$muestreo == "T6"]
  dat <- dat %>% mutate(plant_id = ifelse(!plant_id %in% t6_ids,   # p.ej. 293, 407 (MOCK de Sandy)
                                          paste0("U", muestreo, "_", campo_id), plant_id))
}
chk <- dat %>% group_by(plant_id) %>%
  summarise(nt = n_distinct(tratamiento), ns = n_distinct(sitio[muestreo != "T6"]),
            dup = any(duplicated(muestreo)))
stopifnot(all(chk$nt == 1), all(chk$ns <= 1), !any(chk$dup))
note("Consistencia: cada planta tiene un solo tratamiento y un solo sitio en T12/T18.")

# 1d. Verificación contra la bitácora de mayo 2023 (si se proporciona)
if (!is.na(notebook_xlsx) && file.exists(notebook_xlsx)) {
  nb <- read_excel(notebook_xlsx, sheet = "SanJuanRaya_2023_05", col_names = FALSE,
                   skip = 19, .name_repair = "minimal")[, 1:5]
  names(nb) <- c("trt", "etq", "alt", "gro", "nh")
  nb <- nb %>% filter(!is.na(suppressWarnings(as.numeric(etq)))) %>%
    mutate(trt = gsub(" ", "", trt), plant_id = paste0("P", as.integer(etq)),
           across(c(alt, gro, nh), as.numeric))
  v <- dat %>% filter(muestreo == "T6") %>% inner_join(nb, by = "plant_id")
  ok <- with(v, tratamiento == trt & largo_cm == alt & ancho_cm == gro & n_hojas == nh)
  note("Verificación T6 vs bitácora: ", sum(ok), "/", nrow(v), " plantas idénticas.")
  stopifnot(all(ok))
}

dat <- dat %>%
  mutate(sistema = case_when(sitio == "mono" ~ "M", sitio == "campo" ~ "P", TRUE ~ ""),
         tiempo = paste0(muestreo, sistema),
         mes = unname(months_from_T0[muestreo]),
         area_cm2 = k_shape * largo_cm * ancho_cm)
basal <- basal %>% mutate(tiempo = "T0", mes = 0, area_cm2 = NA_real_, sistema = "")
# 1e. Tratamientos a analizar (la limpieza y las correcciones usan todos)
dat <- dat %>% filter(tratamiento %in% trt_order)
note("Tratamientos analizados: ", paste(trt_order, collapse = ", "), " (", n_distinct(dat$plant_id), " plantas).")
links <- dat %>% group_by(plant_id) %>% summarise(t = paste(sort(muestreo), collapse = "+")) %>% count(t)
note("Patrones de medición por planta: ", paste(links$t, links$n, sep = " = ", collapse = "; "))
write.csv(bind_rows(basal, dat) %>% select(plant_id, campo_id, etiqueta, muestreo, tiempo, mes,
          tratamiento, sitio, largo_cm, ancho_cm, area_cm2, n_hojas),
          file.path(out_dir, "clean-data-with-plant-id.csv"), row.names = FALSE)

vars <- c(largo_cm = "Largo de hoja (cm)", ancho_cm = "Ancho de hoja (cm)",
          area_cm2 = "Área foliar (cm²)",  n_hojas  = "Número de hojas")

# ----------------------------------- PASO 2 (A): tasas por planta -----------
# Tasa absoluta = (valor_t2 - valor_t1) / meses ; relativa = 100*(ln t2 - ln t1)/meses
# Cada planta aporta UN valor por intervalo -> observaciones independientes.
intervals <- tribble(~desde, ~hasta, "T6", "T12", "T12", "T18", "T6", "T18")
wide <- dat %>% select(plant_id, tratamiento, muestreo, sitio, all_of(names(vars))) %>%
  pivot_longer(all_of(names(vars)), names_to = "variable", values_to = "valor")
site_of <- dat %>% filter(muestreo != "T6") %>% distinct(plant_id, sitio)
paired <- list()
for (i in seq_len(nrow(intervals))) {
  t1 <- intervals$desde[i]; t2 <- intervals$hasta[i]
  dm <- unname(months_from_T0[t2] - months_from_T0[t1])
  paired[[i]] <- wide %>% filter(muestreo %in% c(t1, t2)) %>% select(-sitio) %>%
    pivot_wider(names_from = muestreo, values_from = valor) %>%
    filter(!is.na(.data[[t1]]), !is.na(.data[[t2]])) %>%
    transmute(plant_id, tratamiento, variable, intervalo = paste(t1, "->", t2), meses = dm,
              valor_desde = .data[[t1]], valor_hasta = .data[[t2]],
              tasa_abs = (valor_hasta - valor_desde) / dm,
              tasa_rel_pct = 100 * (log(valor_hasta) - log(valor_desde)) / dm)
}
paired <- bind_rows(paired) %>% left_join(site_of, by = "plant_id") %>%
  mutate(tratamiento = factor(tratamiento, trt_order),
         intervalo = factor(intervalo, c("T6 -> T12", "T12 -> T18", "T6 -> T18")),
         sistema = factor(ifelse(sitio == "mono", "Monocultivo", "Policultivo")))
write.csv(paired, file.path(out_dir, "per-plant-rates.csv"), row.names = FALSE)

rate_summary <- paired %>% group_by(intervalo, variable, sistema, tratamiento) %>%
  summarise(n = n(), media = mean(tasa_abs), de = sd(tasa_abs), mediana = median(tasa_abs),
            media_rel_pct = mean(tasa_rel_pct), .groups = "drop")
write.csv(rate_summary, file.path(out_dir, "per-plant-rates-summary.csv"), row.names = FALSE)

# Modelo lineal: tasa ~ tratamiento + sistema (1 observación por planta)
rate_tests <- list(); rate_contr <- list()
for (iv in levels(paired$intervalo)) for (v in names(vars)) {
  d <- paired %>% filter(intervalo == iv, variable == v) %>% droplevels()
  n_mock <- sum(d$tratamiento == ref_trt)
  if (n_mock < min_n) note("Tasas ", iv, " / ", v, ": MOCK n = ", n_mock,
                           " (< ", min_n, "); no se estiman contrastes vs MOCK.")
  f <- if (n_distinct(d$sistema) > 1) tasa_abs ~ tratamiento + sistema else tasa_abs ~ tratamiento
  fit <- lm(f, data = d); a <- drop1(fit, test = "F")
  rate_tests[[length(rate_tests) + 1]] <- tibble(intervalo = iv, variable = v, n_plantas = nrow(d),
    n_MOCK = n_mock, termino = rownames(a)[-1], gl = a$Df[-1], F = a$`F value`[-1], p = a$`Pr(>F)`[-1])
  if (n_mock >= min_n) {
    cf <- summary(fit)$coefficients; rr <- grep("^tratamiento", rownames(cf))
    ci <- confint(fit)[rr, , drop = FALSE]
    nt <- table(d$tratamiento)
    trt_nm <- sub("tratamiento", "", rownames(cf)[rr])
    rate_contr[[length(rate_contr) + 1]] <- tibble(intervalo = iv, variable = v,
      comparacion = paste(trt_nm, "vs", ref_trt), n_trt = as.integer(nt[trt_nm]), n_MOCK = n_mock,
      dif_tasa = cf[rr, 1], ic_inf = ci[, 1], ic_sup = ci[, 2], p = cf[rr, 4])
  }
}
rate_tests <- bind_rows(rate_tests) %>% group_by(intervalo, termino) %>%
  mutate(p_BH = p.adjust(p, "BH")) %>% ungroup()
rate_contr <- bind_rows(rate_contr) %>% group_by(intervalo, variable) %>%
  mutate(p_BH = p.adjust(p, "BH")) %>% ungroup()
write.csv(rate_tests, file.path(out_dir, "per-plant-rates-anova.csv"), row.names = FALSE)
write.csv(rate_contr, file.path(out_dir, "per-plant-rates-vs-MOCK.csv"), row.names = FALSE)

# ------------------------------------ PASO 3 (B): modelo lineal mixto -------
# y ~ celda (tratamiento x tiempo) + (1 | planta). La planta es aleatoria: el
# modelo "sabe" que las medidas de la misma planta se parecen entre sí.
# Área en escala log: los contrastes se leen como cocientes (x veces MOCK).
lmm_data <- dat %>% mutate(celda = factor(paste(tiempo, tratamiento, sep = ":")))
lmm_res <- list(); lmm_omni <- list(); lmm_icc <- list()
for (v in names(vars)) {
  d <- lmm_data %>% filter(!is.na(.data[[v]])) %>%
    mutate(y = if (v == "area_cm2") log(.data[[v]]) else .data[[v]])
  fit <- lme(y ~ 0 + celda, random = ~ 1 | plant_id, data = d, method = "REML")
  vc <- as.numeric(VarCorr(fit)[, "Variance"])
  lmm_icc[[v]] <- tibble(variable = v, var_planta = vc[1], var_residual = vc[2],
                         ICC = vc[1] / sum(vc), n_obs = nrow(d), n_plantas = n_distinct(d$plant_id))
  b <- fixef(fit); V <- vcov(fit); dfx <- fit$fixDF$X; ncell <- table(d$celda)
  for (t in c("T6", "T12M", "T12P", "T18M", "T18P")) {
    ref <- paste0("celda", t, ":", ref_trt)
    if (!ref %in% names(b) || ncell[paste0(t, ":", ref_trt)] < min_n) {
      note("Modelo mixto ", v, " ", t, ": MOCK n < ", min_n, "; sin contrastes."); next }
    rows <- list()
    for (tr in setdiff(trt_order, ref_trt)) {
      cn <- paste0("celda", t, ":", tr)
      if (!cn %in% names(b) || ncell[paste0(t, ":", tr)] < min_n) next
      cc <- setNames(rep(0, length(b)), names(b)); cc[cn] <- 1; cc[ref] <- -1
      est <- sum(cc * b); se <- sqrt(drop(t(cc) %*% V %*% cc)); df <- min(dfx[c(cn, ref)])
      lmm_res[[length(lmm_res) + 1]] <- tibble(
        variable = v, tiempo = t, comparacion = paste(tr, "vs", ref_trt),
        n_trt = as.integer(ncell[paste0(t, ":", tr)]), n_MOCK = as.integer(ncell[paste0(t, ":", ref_trt)]),
        estimado = est, ee = se, gl = df, t = est / se, p = 2 * pt(-abs(est / se), df),
        ic_inf = est - qt(.975, df) * se, ic_sup = est + qt(.975, df) * se)
      rows[[length(rows) + 1]] <- cc
    }
    if (length(rows) > 0) {
      C <- do.call(rbind, rows); w <- drop(t(C %*% b) %*% solve(C %*% V %*% t(C)) %*% (C %*% b))
      lmm_omni[[length(lmm_omni) + 1]] <- tibble(variable = v, tiempo = t,
        tratamientos_vs_MOCK = nrow(C), Wald_chi2 = w, gl = nrow(C), p = pchisq(w, nrow(C), lower.tail = FALSE))
    }
  }
}
lmm_res <- bind_rows(lmm_res) %>% group_by(variable) %>%
  mutate(p_BH = p.adjust(p, "BH"),
         cociente = ifelse(variable == "area_cm2", exp(estimado), NA),
         cociente_ic_inf = ifelse(variable == "area_cm2", exp(ic_inf), NA),
         cociente_ic_sup = ifelse(variable == "area_cm2", exp(ic_sup), NA)) %>% ungroup()
lmm_omni <- bind_rows(lmm_omni) %>% group_by(variable) %>% mutate(p_BH = p.adjust(p, "BH")) %>% ungroup()
write.csv(lmm_res,  file.path(out_dir, "mixed-model-contrasts-vs-MOCK.csv"), row.names = FALSE)
write.csv(lmm_omni, file.path(out_dir, "mixed-model-treatment-test-by-time.csv"), row.names = FALSE)
write.csv(bind_rows(lmm_icc), file.path(out_dir, "mixed-model-ICC.csv"), row.names = FALSE)

# ---------------------- PASO 4 (C): tasa por grupo T0 -> T6 (bootstrap) -----
set.seed(seed)
dm06 <- unname(months_from_T0["T6"])
grp <- list(); bref <- list()
for (v in c("ancho_cm", "n_hojas")) for (trt in trt_order) {
  x1 <- basal[[v]]; x2 <- dat %>% filter(muestreo == "T6", tratamiento == trt) %>% pull(.data[[v]])
  b <- replicate(n_boot, (mean(sample(x2, replace = TRUE)) - mean(sample(x1, replace = TRUE))) / dm06)
  if (trt == ref_trt) bref[[v]] <- b
  dd <- if (trt != ref_trt) b - bref[[v]] else NULL
  grp[[length(grp) + 1]] <- tibble(variable = v, intervalo = "T0 -> T6", meses = dm06, tratamiento = trt,
    n_T0 = length(x1), n_T6 = length(x2), tasa_abs = (mean(x2) - mean(x1)) / dm06,
    ic_inf = quantile(b, .025), ic_sup = quantile(b, .975),
    dif_vs_MOCK = NA_real_,
    dif_ic_inf = if (!is.null(dd)) quantile(dd, .025) else NA,
    dif_ic_sup = if (!is.null(dd)) quantile(dd, .975) else NA)
}
grp <- bind_rows(grp) %>% group_by(variable) %>%
  mutate(dif_vs_MOCK = ifelse(tratamiento == ref_trt, NA, tasa_abs - tasa_abs[tratamiento == ref_trt]),
         dif_signif = !is.na(dif_ic_inf) & (dif_ic_inf > 0 | dif_ic_sup < 0)) %>% ungroup()
write.csv(grp, file.path(out_dir, "group-rates-T0-T6.csv"), row.names = FALSE)

# ------------------ PASO 5 (D): Kruskal-Wallis dentro de cada tiempo -------
dunn_vs_ref <- function(y, g, ref) {
  r <- rank(y); N <- length(y); tt <- table(y)
  s2 <- N * (N + 1) / 12 - sum(tt^3 - tt) / (12 * (N - 1))
  mr <- tapply(r, g, mean); n <- tapply(r, g, length); oth <- setdiff(names(mr), ref)
  z <- (mr[oth] - mr[ref]) / sqrt(s2 * (1 / n[oth] + 1 / n[ref]))
  tibble(comparacion = paste(oth, "vs", ref), z = unname(z), p = 2 * pnorm(-abs(unname(z))))
}
kw <- list(); dn <- list()
for (v in names(vars)) for (t in c("T6", "T12M", "T12P", "T18M", "T18P")) {
  d <- dat %>% filter(tiempo == t, !is.na(.data[[v]])) %>% group_by(tratamiento) %>%
    filter(n() >= min_n) %>% ungroup()
  if (n_distinct(d$tratamiento) < 2) next
  k <- kruskal.test(d[[v]] ~ factor(d$tratamiento)); K <- n_distinct(d$tratamiento); N <- nrow(d)
  kw[[length(kw) + 1]] <- tibble(variable = v, tiempo = t, n_total = N, tratamientos = K,
    incluidos = paste(sort(unique(d$tratamiento)), collapse = ","),
    H = unname(k$statistic), p = k$p.value, epsilon2 = (unname(k$statistic) - K + 1) / (N - K))
  if (ref_trt %in% d$tratamiento)
    dn[[length(dn) + 1]] <- dunn_vs_ref(d[[v]], d$tratamiento, ref_trt) %>% mutate(variable = v, tiempo = t, .before = 1)
}
kw <- bind_rows(kw) %>% group_by(variable) %>% mutate(p_BH = p.adjust(p, "BH")) %>% ungroup()
dn <- bind_rows(dn) %>% group_by(variable, tiempo) %>% mutate(p_BH = p.adjust(p, "BH")) %>% ungroup()
write.csv(kw, file.path(out_dir, "kruskal-within-time.csv"), row.names = FALSE)
write.csv(dn, file.path(out_dir, "dunn-vs-MOCK-within-time.csv"), row.names = FALSE)
write.csv(dat %>% count(tiempo, tratamiento) %>%
            pivot_wider(names_from = tratamiento, values_from = n, values_fill = 0),
          file.path(out_dir, "sample-sizes.csv"), row.names = FALSE)

# ----------------------------------------------------- PASO 6: figuras -----
# Todas las figuras llevan la estadística: * p<0.05, ** p<0.01, *** p<0.001,
# ns = no significativo, n.e. = no estimable (algún grupo con n < 3).
p_star <- function(p) ifelse(is.na(p), "n.e.", ifelse(p < .001, "***", ifelse(p < .01, "**",
                      ifelse(p < .05, "*", "ns"))))
fmt_p  <- function(p) ifelse(p < .001, "p<0.001", paste0("p=", formatC(p, format = "f", digits = 3)))
tiempos <- c("T6", "T12M", "T12P", "T18M", "T18P")
figv <- c(area_cm2 = "Área foliar (cm²)", ancho_cm = "Ancho de hoja (cm)", largo_cm = "Largo de hoja (cm)")

# Tema del grupo
tema <- theme(axis.text.x = element_text(color = "black", size = 12, angle = 0, hjust = 0.5, vjust = 1.5, family = "sans"),
              axis.text.y = element_text(color = "black", size = 12, vjust = 0.5, family = "sans"),  # 1.5 desalineaba las etiquetas
              axis.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              axis.title.x.bottom = element_blank(),
              panel.border = element_rect(color = "black", fill = NA),
              strip.text.x = element_text(size = 12, color = "black", face = "bold", family = "sans"),
              strip.text.y = element_text(size = 12, color = "black", face = "bold", family = "sans"),
              strip.placement = "outside", strip.background = element_rect(fill = "white"),
              panel.background = element_rect(fill = "white", colour = "white", linewidth = 0.8, linetype = "solid"),
              panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(),
              legend.position = "right", legend.text = element_text(color = "black", size = 12, family = "sans"),
              legend.direction = "vertical", legend.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              legend.key.size = unit(0.4, "cm"))
th <- theme_bw(base_family = "sans") + tema +
  theme(plot.title = element_text(color = "black", size = 13, face = "bold"),
        plot.subtitle = element_text(color = "black", size = 11),
        plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))

# 6a. Valores por tiempo y tratamiento + modelo mixto (contraste vs MOCK)
fa <- dat %>% select(plant_id, tiempo, tratamiento, all_of(names(figv))) %>%
  pivot_longer(all_of(names(figv)), names_to = "variable", values_to = "valor") %>%
  filter(!is.na(valor)) %>%
  mutate(tiempo = factor(tiempo, tiempos), tratamiento = factor(tratamiento, trt_order),
         variable = factor(variable, names(figv)))
rngv <- fa %>% group_by(variable) %>% summarise(r = diff(range(valor)), lo = min(valor), hi = max(valor))
labA <- fa %>% count(variable, tiempo, tratamiento) %>%
  left_join(lmm_res %>% transmute(variable = factor(variable, names(figv)), tiempo = factor(tiempo, tiempos),
                                  tratamiento = factor(sub(" vs MOCK", "", comparacion), trt_order), p_BH),
            by = c("variable", "tiempo", "tratamiento")) %>%
  mutate(star = ifelse(tratamiento == ref_trt, "ref", p_star(p_BH))) %>%
  left_join(rngv, by = "variable") %>% mutate(y_star = hi + 0.08 * r, y_n = lo - 0.08 * r)
pA <- ggplot(fa, aes(tiempo, valor)) +
  geom_boxplot(aes(fill = tratamiento), outlier.shape = NA, position = position_dodge(.8), width = .7,
               colour = "black", linewidth = .4) +
  geom_point(aes(fill = tratamiento, group = tratamiento), shape = 21, colour = "black", stroke = .25, size = 1.4,
             position = position_jitterdodge(jitter.width = .12, dodge.width = .8), show.legend = FALSE) +
  geom_text(data = labA, aes(tiempo, y_star, label = star, group = tratamiento),
            position = position_dodge(.8), size = 4, fontface = "bold", family = "sans") +
  geom_text(data = labA, aes(tiempo, y_n, label = paste0("n=", n), group = tratamiento),
            position = position_dodge(.8), size = 3, colour = "grey25", family = "sans") +
  facet_wrap(~ variable, ncol = 1, scales = "free_y", labeller = as_labeller(figv), strip.position = "top") +
  scale_y_continuous(expand = expansion(mult = c(.06, .1))) +
  scale_fill_manual(values = pal) +
  labs(y = NULL, fill = "Tratamiento",
       title = "Tamaño de hoja por tiempo y tratamiento",
       subtitle = "T6 = antes del trasplante; T12/T18: M = monocultivo, P = policultivo",
       caption = paste0("Símbolos sobre cada caja: comparación contra MOCK (ref) en ese mismo tiempo. ",
         "Modelo lineal mixto: variable ~ tratamiento × tiempo + (1 | planta);\n",
         "área en escala log; p ajustado por FDR (Benjamini-Hochberg). ",
         "*** p<0.001  ** p<0.01  * p<0.05  ns = no significativo  n.e. = no estimable (n<3).")) +
  th
ggsave(file.path(out_dir, "leaf-size-by-time-stats.png"), pA, width = 11, height = 11, dpi = 300)

# 6b. Cocientes del modelo mixto (área) con el valor exacto
fp <- lmm_res %>% filter(variable == "area_cm2") %>%
  mutate(tiempo = factor(tiempo, tiempos),
         trt = factor(sub(" vs MOCK", "", comparacion), rev(trt_order)),
         etiqueta = paste0(sprintf("%.2f", cociente), "×  ", fmt_p(p_BH), " ", p_star(p_BH)))
pB <- ggplot(fp, aes(cociente, trt)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbar(aes(xmin = cociente_ic_inf, xmax = cociente_ic_sup), width = .15, linewidth = .6, orientation = "y") +
  geom_point(aes(fill = trt), shape = 21, size = 3.5, colour = "black", stroke = .5) +
  geom_text(aes(x = cociente_ic_sup, label = etiqueta), hjust = -0.08, size = 3.8, family = "sans") +
  facet_wrap(~ tiempo, nrow = 1, drop = TRUE) +
  scale_x_log10(expand = expansion(mult = c(.05, .9))) +
  scale_fill_manual(values = pal, guide = "none") +
  labs(y = NULL, title = "¿Cuántas veces más área foliar que MOCK?",
       subtitle = "Eje x: área foliar relativa a MOCK (veces); punto = estimado, barra = IC95%",
       caption = paste0("1 = igual que MOCK (línea punteada); 2 = el doble. Si la barra del IC95% no toca el 1, la diferencia es significativa.\n",
         "Modelo lineal mixto log(área) ~ tratamiento × tiempo + (1 | planta); p ajustado por FDR. T18 no aparece: MOCK tiene n<3.")) +
  th
ggsave(file.path(out_dir, "mixed-model-area-vs-MOCK.png"), pB, width = 12, height = 4, dpi = 300)

# 6c. Tasas por planta con la prueba de tratamiento y los contrastes vs MOCK
fr <- paired %>% filter(variable %in% names(figv)) %>%
  mutate(variable = factor(variable, names(figv)))
rngr <- fr %>% group_by(variable) %>% summarise(r = diff(range(tasa_abs)), lo = min(tasa_abs), hi = max(tasa_abs))
labC <- fr %>% count(intervalo, variable, tratamiento) %>%
  left_join(rate_contr %>% transmute(intervalo = factor(intervalo, levels(paired$intervalo)),
                                     variable = factor(variable, names(figv)),
                                     tratamiento = factor(sub(" vs MOCK", "", comparacion), trt_order), p_BH),
            by = c("intervalo", "variable", "tratamiento")) %>%
  mutate(star = ifelse(tratamiento == ref_trt, "ref", p_star(p_BH))) %>%
  left_join(rngr, by = "variable") %>% mutate(y_star = hi + 0.1 * r, y_n = lo - 0.1 * r)
labF <- rate_tests %>% filter(termino == "tratamiento", variable %in% names(figv)) %>%
  transmute(intervalo = factor(intervalo, levels(paired$intervalo)), variable = factor(variable, names(figv)),
            txt = paste0("Tratamiento: F=", sprintf("%.2f", F), ", ", fmt_p(p)))
pC <- ggplot(fr, aes(tratamiento, tasa_abs)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_boxplot(aes(fill = tratamiento), outlier.shape = NA, width = .6, colour = "black", linewidth = .4) +
  geom_jitter(aes(fill = tratamiento, shape = sistema), width = .15, height = 0, size = 1.8,
              colour = "black", stroke = .3) +
  geom_text(data = labC, aes(tratamiento, y_star, label = star), size = 4, fontface = "bold", family = "sans") +
  geom_text(data = labC, aes(tratamiento, y_n, label = paste0("n=", n)), size = 3, colour = "grey25", family = "sans") +
  geom_text(data = labF, aes(x = -Inf, y = Inf, label = txt), hjust = -0.03, vjust = 1.4, size = 3.3,
            family = "sans", inherit.aes = FALSE) +
  facet_grid(variable ~ intervalo, scales = "free_y", labeller = labeller(variable = figv), switch = "y") +
  scale_y_continuous(expand = expansion(mult = c(.1, .25))) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_shape_manual(values = c(Monocultivo = 21, Policultivo = 24)) +
  guides(shape = guide_legend(override.aes = list(fill = "grey60", size = 3))) +
  labs(y = "Tasa de crecimiento por planta (unidades/mes)", shape = "Sistema",
       title = "¿Crecieron más rápido que MOCK? (tasa = cambio de cada planta / meses)",
       caption = paste0("Cada punto es una planta medida en los dos tiempos del intervalo; 0 = no creció, negativo = se redujo.\n",
         "Arriba a la izquierda: prueba F de tratamiento (modelo lineal tasa ~ tratamiento + sistema). ",
         "Símbolos: contraste contra MOCK (ref), p ajustado por FDR.\n",
         "*** p<0.001  ** p<0.01  * p<0.05  ns = no significativo  n.e. = no estimable (MOCK con n<3).")) +
  th
ggsave(file.path(out_dir, "per-plant-rates.png"), pC, width = 12, height = 10, dpi = 300)

# 6d. Tasa por grupo T0 -> T6 (las plantas de T0 no se pueden ligar)
fg <- grp %>% mutate(tratamiento = factor(tratamiento, trt_order),
                     variable = factor(variable, c("ancho_cm", "n_hojas")),
                     star = ifelse(tratamiento == ref_trt, "ref", ifelse(dif_signif, "*", "ns")))
pD <- ggplot(fg, aes(tratamiento, tasa_abs)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = ic_inf, ymax = ic_sup), width = .15, linewidth = .6) +
  geom_point(aes(fill = tratamiento), shape = 21, size = 4, colour = "black", stroke = .5) +
  geom_text(aes(y = ic_sup, label = star), vjust = -0.8, size = 4.5, fontface = "bold", family = "sans") +
  facet_wrap(~ variable, scales = "free_y",
             labeller = as_labeller(c(ancho_cm = "Ancho de hoja (cm/mes)", n_hojas = "Número de hojas (hojas/mes)"))) +
  scale_y_continuous(expand = expansion(mult = c(.08, .2))) +
  scale_fill_manual(values = pal) +
  labs(y = "Tasa de crecimiento T0 → T6\n(media ± IC95%)", fill = "Tratamiento",
       title = "Crecimiento en los primeros 6 meses tras la inoculación",
       caption = paste0("Tasa = (media en T6 − media basal en T0) / 6.2 meses; IC95% por bootstrap (5000 réplicas).\n",
         "* = el IC95% de la diferencia contra MOCK no incluye 0 (diferencia significativa); ns = no significativo.")) +
  th
ggsave(file.path(out_dir, "group-rates-T0-T6.png"), pD, width = 9, height = 4.5, dpi = 300)

writeLines(log_msg, file.path(out_dir, "run-log.txt"))
cat("Listo. Resultados en:", normalizePath(out_dir), "\n")
