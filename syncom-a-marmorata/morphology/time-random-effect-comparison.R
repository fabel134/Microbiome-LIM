#!/usr/bin/env Rscript
# =============================================================================
# time-random-effect-comparison.R
# ¿Qué pasa si ponemos el TIEMPO como efecto aleatorio (lo que pidió el revisor)?
# Se comparan 4 modelos sobre log(área), ancho y largo (T6-T18, MOCK/PFC/PFCS):
#   M1 "manuscrito": y ~ tratamiento * tiempo           (sin planta: pseudorrepl.)
#   M2 "revisor":    y ~ tratamiento + (1 | tiempo)      (tiempo aleatorio)
#   M3 "revisor + planta": y ~ tratamiento + (1 | tiempo) + (1 | planta)
#   M4 "propuesto":  y ~ tratamiento * tiempo + (1 | planta)
# Solo usa nlme (viene con R). Uso:
#   Rscript time-random-effect-comparison.R clean-data-with-plant-id-core.csv salida
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(nlme); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id-core.csv"
out_dir <- if (length(args) >= 2) args[2] else "time-random-results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
trt_order <- c("MOCK", "PFC", "PFCS")
tiempos   <- c("T6", "T12M", "T12P", "T18M", "T18P")

d0 <- read.csv(input, check.names = FALSE) %>%
  filter(muestreo != "T0", tratamiento %in% trt_order) %>%
  mutate(tratamiento = factor(tratamiento, trt_order),
         tiempo = factor(tiempo, tiempos), plant_id = factor(plant_id))

vars <- c(area_cm2 = "log(área)", ancho_cm = "Ancho (cm)", largo_cm = "Largo (cm)")
res <- list(); vcomp <- list()
for (v in names(vars)) {
  d <- d0 %>% filter(!is.na(.data[[v]])) %>%
    mutate(y = if (v == "area_cm2") log(.data[[v]]) else .data[[v]], todos = factor(1))

  # ---- M1: tiempo fijo, SIN planta (cada medida = una planta) ----------------
  m1 <- lm(y ~ tratamiento * tiempo, data = d)
  # ---- M2: tiempo ALEATORIO, sin planta --------------------------------------
  m2 <- lme(y ~ tratamiento, random = ~ 1 | tiempo, data = d, method = "REML")
  # ---- M3: tiempo y planta ALEATORIOS (efectos cruzados) ----------------------
  # nlme maneja efectos cruzados con un grupo único "todos" y bloques pdIdent
  m3 <- lme(y ~ tratamiento, data = d, method = "REML",
            random = list(todos = pdBlocked(list(pdIdent(~ 0 + tiempo), pdIdent(~ 0 + plant_id)))))
  # ---- M4: tiempo fijo con interacción + planta aleatoria (propuesto) --------
  m4 <- lme(y ~ tratamiento * tiempo, random = ~ 1 | plant_id, data = d, method = "REML")

  # Efecto global de tratamiento (promedio sobre tiempos) -> M2, M3
  get_glob <- function(m, nombre) {
    tt <- summary(m)$tTable; rr <- grep("^tratamiento", rownames(tt))
    tibble(variable = v, modelo = nombre, tiempo = "todos (promedio)",
           comparacion = paste(sub("tratamiento", "", rownames(tt)[rr]), "vs MOCK"),
           estimado = tt[rr, "Value"], ee = tt[rr, "Std.Error"], gl = tt[rr, "DF"], p = tt[rr, "p-value"])
  }
  # Efecto por tiempo (contraste dentro de cada tiempo) -> M1, M4
  get_by_time <- function(m, nombre, is_lm = FALSE) {
    b <- coef(m); if (!is_lm) b <- fixef(m)
    V <- vcov(m); out <- list()
    nd <- expand.grid(tratamiento = factor(trt_order, trt_order), tiempo = factor(tiempos, tiempos))
    X <- model.matrix(~ tratamiento * tiempo, nd)
    keep <- colnames(X) %in% names(b)[!is.na(b)]
    X <- X[, keep, drop = FALSE]; b <- b[colnames(X)]; V <- V[colnames(X), colnames(X)]
    cnt <- table(d$tratamiento, d$tiempo)
    dfres <- if (is_lm) df.residual(m) else min(m$fixDF$X)
    for (t in tiempos) for (tr in c("PFC", "PFCS")) {
      if (cnt["MOCK", t] < 3 || cnt[tr, t] < 3) next
      cc <- X[nd$tratamiento == tr & nd$tiempo == t, ] - X[nd$tratamiento == "MOCK" & nd$tiempo == t, ]
      est <- sum(cc * b); se <- sqrt(drop(t(cc) %*% V %*% cc))
      out[[length(out) + 1]] <- tibble(variable = v, modelo = nombre, tiempo = t,
        comparacion = paste(tr, "vs MOCK"), estimado = est, ee = se, gl = dfres,
        p = 2 * pt(-abs(est / se), dfres))
    }
    bind_rows(out)
  }
  res[[v]] <- bind_rows(get_by_time(m1, "M1 manuscrito: tiempo fijo, sin planta", is_lm = TRUE),
                        get_glob(m2, "M2 revisor: tiempo aleatorio"),
                        get_glob(m3, "M3 revisor + planta: tiempo y planta aleatorios"),
                        get_by_time(m4, "M4 propuesto: tiempo fijo + planta aleatoria"))

  # Componentes de varianza: ¿cuánta variación explica tiempo vs planta?
  vc2 <- as.numeric(VarCorr(m2)[, "Variance"])
  vc3 <- VarCorr(m3); v3 <- as.numeric(vc3[, "Variance"])
  vt3 <- v3[grep("^tiempo", rownames(vc3))][1]; vp3 <- v3[grep("^plant_id", rownames(vc3))][1]
  vc4 <- as.numeric(VarCorr(m4)[, "Variance"])
  vcomp[[v]] <- tibble(variable = v,
    modelo = c("M2", "M3", "M4"),
    var_tiempo = c(vc2[1], vt3, NA), var_planta = c(NA, vp3, vc4[1]),
    var_residual = c(vc2[2], v3[length(v3)], vc4[2]),
    niveles_tiempo = nlevels(droplevels(d$tiempo)), n_plantas = n_distinct(d$plant_id), n_obs = nrow(d),
    AIC_ML = c(AIC(update(m2, method = "ML")), AIC(update(m3, method = "ML")), AIC(update(m4, method = "ML"))))
}
res <- bind_rows(res) %>% group_by(variable, modelo) %>% mutate(p_BH = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(ic_inf = estimado - qt(.975, gl) * ee, ic_sup = estimado + qt(.975, gl) * ee,
         cociente = ifelse(variable == "area_cm2", exp(estimado), NA),
         cociente_ic_inf = ifelse(variable == "area_cm2", exp(ic_inf), NA),
         cociente_ic_sup = ifelse(variable == "area_cm2", exp(ic_sup), NA))
vcomp <- bind_rows(vcomp)
write.csv(res,   file.path(out_dir, "time-random-model-comparison.csv"), row.names = FALSE)
write.csv(vcomp, file.path(out_dir, "time-random-variance-components.csv"), row.names = FALSE)

# ---------------------------------------------------------------- figura ----
tema <- theme(axis.text.x = element_text(color = "black", size = 12, family = "sans"),
              axis.text.y = element_text(color = "black", size = 12, vjust = 0.5, family = "sans"),
              axis.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              axis.title.x.bottom = element_blank(),
              panel.border = element_rect(color = "black", fill = NA),
              strip.text.x = element_text(size = 11, color = "black", face = "bold", family = "sans"),
              strip.text.y = element_text(size = 11, color = "black", face = "bold", family = "sans"),
              strip.background = element_rect(fill = "white"),
              panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(),
              legend.position = "right", legend.text = element_text(color = "black", size = 12),
              legend.title = element_text(color = "black", size = 12, face = "bold"),
              plot.title = element_text(size = 13, face = "bold"),
              plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))
p_star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))
fp <- res %>% filter(variable == "area_cm2") %>%
  mutate(trt = sub(" vs MOCK", "", comparacion),
         fila = factor(paste(tiempo, trt, sep = " · "),
                       levels = rev(c(paste(rep(c("todos (promedio)", tiempos), each = 2), c("PFC", "PFCS"), sep = " · ")))),
         modelo = factor(modelo, unique(res$modelo)),
         etiqueta = paste0(sprintf("%.2f", cociente), "× ", p_star(p_BH)))
pf <- ggplot(fp, aes(cociente, fila)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbar(aes(xmin = cociente_ic_inf, xmax = cociente_ic_sup), width = .2, orientation = "y") +
  geom_point(aes(fill = trt), shape = 21, size = 3.2, colour = "black") +
  geom_text(aes(x = cociente_ic_sup, label = etiqueta), hjust = -0.1, size = 3.4) +
  facet_wrap(~ modelo, nrow = 1, labeller = label_wrap_gen(22)) +
  scale_x_log10(expand = expansion(mult = c(.05, .7))) +
  scale_fill_manual(values = c(PFC = "#14B291", PFCS = "#2CB5C0"), name = "Tratamiento") +
  labs(y = NULL, title = "Área foliar relativa a MOCK según cómo se modela el tiempo",
       caption = paste0("Punto = cuántas veces el área de MOCK; barra = IC95%; 1 = igual que MOCK. p ajustado por FDR dentro de cada modelo.\n",
         "M2 y M3 dan un solo efecto promedio (no dicen en qué tiempo). M1 y M4 dan un efecto por tiempo. T18 no estimable (MOCK n<3).")) +
  theme_bw(base_family = "sans") + tema
ggsave(file.path(out_dir, "time-random-model-comparison.png"), pf, width = 14, height = 5, dpi = 300)
cat("Listo:", normalizePath(out_dir), "\n")
