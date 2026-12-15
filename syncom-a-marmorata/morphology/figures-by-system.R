#!/usr/bin/env Rscript
# =============================================================================
# figures-by-system.R
# Figuras separando MONOCULTIVO y POLICULTIVO, con TODAS las mediciones
# (no se elimina ninguna planta; T18 se estima aunque MOCK tenga n < 3).
#  1) Tamaño de hoja (área, ancho, largo) por tiempo, tratamiento y sistema
#  2) Cuántas veces más área foliar que MOCK, por tiempo y sistema
# Modelo: y ~ 0 + celda(tiempo x tratamiento) + (1 | planta)  [nlme]
# Uso: Rscript figures-by-system.R <clean-data-with-plant-id.csv> <salida> [MOCK,PFC,PFCS]
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(nlme) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id.csv"
out_dir <- if (length(args) >= 2) args[2] else "figures-by-system"
trt_order <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("MOCK", "PFC", "PFCS")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ref <- "MOCK"; min_n_ok <- 3
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0", CAMP = "#F64971", EV = "#EB73B3", `EV+CAMP` = "#F6A04D")
tiempos <- c("T6", "T12M", "T12P", "T18M", "T18P")
figv <- c(area_cm2 = "Área foliar (cm²)", ancho_cm = "Ancho de hoja (cm)", largo_cm = "Largo de hoja (cm)")
p_star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))
fmt_p  <- function(p) ifelse(p < .001, "p<0.001", paste0("p=", formatC(p, format = "f", digits = 3)))

d <- read.csv(input, check.names = FALSE) %>%
  filter(muestreo != "T0", tratamiento %in% trt_order) %>%
  mutate(tratamiento = factor(tratamiento, trt_order), tiempo = factor(tiempo, tiempos))
cat("Plantas:", n_distinct(d$plant_id), " mediciones:", nrow(d), "\n")

# ---- Modelo mixto y contrastes vs MOCK en TODOS los tiempos -----------------
res <- list()
for (v in names(figv)) {
  dv <- d %>% filter(!is.na(.data[[v]])) %>%
    mutate(y = if (v == "area_cm2") log(.data[[v]]) else .data[[v]],
           celda = factor(paste(tiempo, tratamiento, sep = ":")))
  fit <- lme(y ~ 0 + celda, random = ~ 1 | plant_id, data = dv, method = "REML")
  b <- fixef(fit); V <- vcov(fit); dfx <- fit$fixDF$X; nc <- table(dv$celda)
  for (t in tiempos) for (tr in setdiff(trt_order, ref)) {
    cr <- paste0("celda", t, ":", ref); ct <- paste0("celda", t, ":", tr)
    if (!all(c(cr, ct) %in% names(b))) next
    cc <- setNames(rep(0, length(b)), names(b)); cc[ct] <- 1; cc[cr] <- -1
    est <- sum(cc * b); se <- sqrt(drop(t(cc) %*% V %*% cc)); df <- min(dfx[c(ct, cr)])
    nm <- as.integer(nc[paste0(t, ":", ref)]); ntr <- as.integer(nc[paste0(t, ":", tr)])
    res[[length(res) + 1]] <- tibble(variable = v, tiempo = t, tratamiento = tr, n_trt = ntr, n_MOCK = nm,
      estimado = est, ee = se, gl = df, p = 2 * pt(-abs(est / se), df),
      ic_inf = est - qt(.975, df) * se, ic_sup = est + qt(.975, df) * se,
      cautela = nm < min_n_ok | ntr < min_n_ok)
  }
}
res <- bind_rows(res) %>% group_by(variable) %>% mutate(p_BH = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(cociente = ifelse(variable == "area_cm2", exp(estimado), NA),
         cociente_ic_inf = ifelse(variable == "area_cm2", exp(ic_inf), NA),
         cociente_ic_sup = ifelse(variable == "area_cm2", exp(ic_sup), NA),
         star = ifelse(cautela, paste0(p_star(p_BH), "†"), p_star(p_BH)))
write.csv(res, file.path(out_dir, "contrasts-vs-MOCK-by-system.csv"), row.names = FALSE)

# ---- Duplicar T6 en ambos sistemas (antes del trasplante, misma medición) -----
sys_view <- function(x) bind_rows(
  x %>% filter(tiempo %in% c("T6", "T12M", "T18M")) %>% mutate(sistema = "Monocultivo"),
  x %>% filter(tiempo %in% c("T6", "T12P", "T18P")) %>% mutate(sistema = "Policultivo")) %>%
  mutate(t_lab = factor(sub("[MP]$", "", as.character(tiempo)), c("T6", "T12", "T18"),
                        labels = c("T6\n(antes del\ntrasplante)", "T12", "T18")),
         sistema = factor(sistema, c("Monocultivo", "Policultivo")))

tema <- theme_bw(base_family = "sans") +
  theme(axis.text.x = element_text(color = "black", size = 11), axis.text.y = element_text(color = "black", size = 11, vjust = 0.5),
        axis.title = element_text(color = "black", size = 12, face = "bold"), axis.title.x.bottom = element_blank(),
        panel.border = element_rect(color = "black", fill = NA),
        strip.text = element_text(size = 12, color = "black", face = "bold"), strip.background = element_rect(fill = "white"),
        panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(),
        legend.position = "right", legend.text = element_text(color = "black", size = 12),
        legend.title = element_text(color = "black", size = 12, face = "bold"),
        plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 11),
        plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))

# ---- Figura 1: tamaño de hoja ------------------------------------------------
fa <- d %>% select(plant_id, tiempo, tratamiento, all_of(names(figv))) %>%
  pivot_longer(all_of(names(figv)), names_to = "variable", values_to = "valor") %>% filter(!is.na(valor)) %>%
  sys_view() %>% mutate(variable = factor(variable, names(figv)))
rng <- fa %>% group_by(variable) %>% summarise(r = diff(range(valor)), lo = min(valor), hi = max(valor))
lab <- fa %>% count(variable, sistema, t_lab, tiempo, tratamiento) %>%
  left_join(res %>% transmute(variable = factor(variable, names(figv)), tiempo = factor(tiempo, tiempos),
                              tratamiento = factor(tratamiento, trt_order), star), by = c("variable", "tiempo", "tratamiento")) %>%
  mutate(star = ifelse(tratamiento == ref, "ref", star)) %>%
  left_join(rng, by = "variable") %>% mutate(y_star = hi + .08 * r, y_n = lo - .08 * r)
dg <- position_dodge(.8)
p1 <- ggplot(fa, aes(t_lab, valor)) +
  geom_boxplot(aes(fill = tratamiento), outlier.shape = NA, position = dg, width = .7, colour = "black", linewidth = .4) +
  geom_point(aes(fill = tratamiento, group = tratamiento), shape = 21, colour = "black", stroke = .25, size = 1.4,
             position = position_jitterdodge(jitter.width = .12, dodge.width = .8), show.legend = FALSE) +
  geom_text(data = lab, aes(t_lab, y_star, label = star, group = tratamiento), position = dg, size = 3.8, fontface = "bold") +
  geom_text(data = lab, aes(t_lab, y_n, label = paste0("n=", n), group = tratamiento), position = dg, size = 2.8, colour = "grey25") +
  facet_grid(variable ~ sistema, scales = "free_y", labeller = labeller(variable = figv), switch = "y") +
  scale_y_continuous(expand = expansion(mult = c(.06, .1))) +
  scale_fill_manual(values = pal) +
  labs(y = NULL, fill = "Tratamiento", title = "Tamaño de hoja por tiempo, tratamiento y sistema de cultivo",
       subtitle = "Todas las plantas medidas (sin eliminar datos). T6 es la misma medición en ambos paneles (antes del trasplante).",
       caption = paste0("Símbolos: comparación contra MOCK (ref) en ese tiempo y sistema. Modelo lineal mixto variable ~ tratamiento × tiempo + (1 | planta); ",
         "área en escala log; p ajustado por FDR.\n*** p<0.001  ** p<0.01  * p<0.05  ns = no significativo.  ",
         "† = cautela: MOCK o el tratamiento tienen menos de 3 plantas en ese tiempo (T18: MOCK n=1 en mono, n=2 en poli).")) +
  tema + theme(strip.placement = "outside")
ggsave(file.path(out_dir, "leaf-size-by-time-mono-poli.png"), p1, width = 12, height = 11, dpi = 300)

# ---- Figura 2: cuántas veces más área que MOCK ---------------------------------
fr <- res %>% filter(variable == "area_cm2") %>% mutate(tiempo = factor(tiempo, tiempos)) %>% sys_view() %>%
  mutate(tratamiento = factor(tratamiento, trt_order),
         etiqueta = paste0(sprintf("%.2f", cociente), "×\n", fmt_p(p_BH), " ", star),
         confiable = ifelse(cautela, "MOCK n<3 (cautela)", "n≥3"))
dg2 <- position_dodge(.35)
p2 <- ggplot(fr, aes(t_lab, cociente, group = tratamiento)) +
  geom_hline(yintercept = 1, linetype = 2) +
  geom_line(aes(colour = tratamiento), position = dg2, linewidth = .6, alpha = .6, show.legend = FALSE) +
  geom_errorbar(aes(ymin = cociente_ic_inf, ymax = cociente_ic_sup), position = dg2, width = .15, linewidth = .6) +
  geom_point(aes(fill = ifelse(cautela, "white", unname(pal[as.character(tratamiento)])), colour = tratamiento),
             shape = 21, size = 4, stroke = 1.2, position = dg2) +
  geom_text(aes(x = t_lab, y = ifelse(tratamiento == "PFC", 7.2, 5.6), colour = tratamiento,
                label = paste0(tratamiento, ": ", sprintf("%.2f", cociente), "× (", fmt_p(p_BH), ") ", star)),
            inherit.aes = FALSE, size = 3.2, fontface = "bold", show.legend = FALSE) +
  facet_wrap(~ sistema, nrow = 1) +
  scale_y_log10(breaks = c(.5, 1, 2, 3, 5), limits = c(.6, 8), expand = expansion(mult = c(.02, .02))) +
  scale_fill_identity() +
  scale_colour_manual(values = c(PFC = "#14B291", PFCS = "#2CB5C0", CAMP = "#F64971", EV = "#EB73B3", `EV+CAMP` = "#F6A04D"),
                      name = "Tratamiento") +
  labs(y = "Área foliar relativa a MOCK (veces, escala log)",
       title = "¿Cuántas veces más área foliar que MOCK? Monocultivo vs policultivo",
       subtitle = "Punto = estimado; barra = IC95%; 1 = igual que MOCK (línea punteada). Punto blanco = cautela (MOCK n<3).",
       caption = paste0("Modelo lineal mixto log(área) ~ tratamiento × tiempo + (1 | planta), con todas las plantas; p ajustado por FDR (10 contrastes).\n",
         "Es un cociente de TAMAÑO en cada tiempo (no una tasa de crecimiento). T6 es la misma medición en ambos paneles (antes del trasplante).\n",
         "† = cautela: T18 tiene MOCK n=1 (mono) y n=2 (poli); el estimado usa la variación de todas las plantas, pero depende de muy pocas plantas MOCK.")) +
  tema
ggsave(file.path(out_dir, "area-vs-MOCK-mono-poli.png"), p2, width = 12, height = 6, dpi = 300)
cat("Listo:", normalizePath(out_dir), "\n")
