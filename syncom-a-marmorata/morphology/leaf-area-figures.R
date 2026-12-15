#!/usr/bin/env Rscript
# =============================================================================
# leaf-area-figures.R
# Leaf area = length x width (columns largo_cm x ancho_cm; no shape coefficient k), MOCK / PFC / PFCS.
#  Fig A: leaf area by time, treatment and system (Monocultivo | Policultivo),
#         with and without T18. Mixed model log(area) ~ 0 + cell + (1 | plant).
#  Fig B: leaf area at T6 only (one measurement per plant -> plain linear
#         model log(area) ~ treatment; contrasts vs MOCK, FDR).
# No measurements are removed (except T18 in the explicit no-T18 version).
# Usage: Rscript leaf-area-figures.R <clean-data-with-plant-id-core.csv> <out_dir>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(nlme) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id-core.csv"
out_dir <- if (length(args) >= 2) args[2] else "leaf-area-figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

trt_order <- c("MOCK", "PFC", "PFCS"); ref <- "MOCK"; min_n <- 3
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
p_star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))
fmt_p  <- function(p) ifelse(p < .001, "p<0.001", paste0("p=", formatC(p, format = "f", digits = 3)))

d0 <- read.csv(input, check.names = FALSE) %>%
  filter(muestreo != "T0", tratamiento %in% trt_order, !is.na(largo_cm), !is.na(ancho_cm)) %>%
  mutate(area = largo_cm * ancho_cm, tratamiento = factor(tratamiento, trt_order))

tema <- theme_bw(base_family = "sans") +
  theme(axis.text.x = element_text(color = "black", size = 12), axis.text.y = element_text(color = "black", size = 12, vjust = 0.5),
        axis.title = element_text(color = "black", size = 12, face = "bold"), axis.title.x.bottom = element_blank(),
        panel.border = element_rect(color = "black", fill = NA),
        strip.text = element_text(size = 12, color = "black", face = "bold"), strip.background = element_rect(fill = "white"),
        panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(),
        legend.position = "right", legend.text = element_text(color = "black", size = 12),
        legend.title = element_text(color = "black", size = 12, face = "bold"),
        plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 11),
        plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))

# ---- Fig A: by time and system -------------------------------------------------
fig_time <- function(with_t18) {
  tiempos <- if (with_t18) c("T6", "T12M", "T12P", "T18M", "T18P") else c("T6", "T12M", "T12P")
  d <- d0 %>% mutate(tiempo = factor(tiempo, tiempos)) %>% filter(!is.na(tiempo)) %>%
    mutate(celda = factor(paste(tiempo, tratamiento, sep = ":")), y = log(area))
  fit <- lme(y ~ 0 + celda, random = ~ 1 | plant_id, data = d, method = "REML")
  b <- fixef(fit); V <- vcov(fit); dfx <- fit$fixDF$X; nc <- table(d$celda)
  vc <- as.numeric(VarCorr(fit)[, "Variance"])
  res <- list()
  for (t in tiempos) for (tr in setdiff(trt_order, ref)) {
    cr <- paste0("celda", t, ":", ref); ct <- paste0("celda", t, ":", tr)
    if (!all(c(cr, ct) %in% names(b))) next
    cc <- setNames(rep(0, length(b)), names(b)); cc[ct] <- 1; cc[cr] <- -1
    est <- sum(cc * b); se <- sqrt(drop(t(cc) %*% V %*% cc)); df <- min(dfx[c(ct, cr)])
    nm <- as.integer(nc[paste0(t, ":", ref)]); ntr <- as.integer(nc[paste0(t, ":", tr)])
    res[[length(res) + 1]] <- tibble(tiempo = t, tratamiento = tr, n_trt = ntr, n_MOCK = nm, estimado_log = est, ee = se, gl = df,
      p = 2 * pt(-abs(est / se), df), veces = exp(est), ic_inf = exp(est - qt(.975, df) * se), ic_sup = exp(est + qt(.975, df) * se),
      cautela = nm < min_n | ntr < min_n)
  }
  res <- bind_rows(res) %>% mutate(p_BH = p.adjust(p, "BH"), star = ifelse(cautela, paste0(p_star(p_BH), "†"), p_star(p_BH)))
  sfx <- if (with_t18) "" else "-no-T18"
  write.csv(res, file.path(out_dir, paste0("leaf-area-contrasts-vs-MOCK", sfx, ".csv")), row.names = FALSE)

  sys_view <- function(x) bind_rows(
    x %>% filter(tiempo %in% c("T6", "T12M", "T18M")) %>% mutate(sistema = "Monocultivo"),
    x %>% filter(tiempo %in% c("T6", "T12P", "T18P")) %>% mutate(sistema = "Policultivo")) %>%
    mutate(t_lab = factor(sub("[MP]$", "", as.character(tiempo)), c("T6", "T12", "T18"), labels = c("T6\n(antes del\ntrasplante)", "T12", "T18")),
           sistema = factor(sistema, c("Monocultivo", "Policultivo")))
  fa <- sys_view(d) %>% mutate(t_lab = droplevels(t_lab))
  hi <- max(fa$area); lo <- 0
  lab <- fa %>% count(sistema, t_lab, tiempo, tratamiento) %>%
    left_join(res %>% mutate(tiempo = factor(tiempo, tiempos), tratamiento = factor(tratamiento, trt_order)) %>%
                select(tiempo, tratamiento, star, veces), by = c("tiempo", "tratamiento")) %>%
    mutate(star = ifelse(tratamiento == ref, "ref", star),
           veces_lab = ifelse(tratamiento == ref, "1×", sprintf("%.2f×", veces)))
  dg <- position_dodge(.8)
  cap <- paste0("Área foliar = largo × ancho de la hoja de referencia (3ª hoja desde el centro). Caja = mediana y cuartiles; punto = una planta.\n",
    "Arriba: veces el área de MOCK y comparación contra MOCK en ese tiempo y sistema. Modelo lineal mixto log(área) ~ tratamiento × tiempo + (1 | planta); p ajustado por FDR (",
    nrow(res), " contrastes).\n*** p<0.001  ** p<0.01  * p<0.05  ns = no significativo.",
    if (with_t18) "  † = cautela: MOCK o el tratamiento con menos de 3 plantas (T18: MOCK n=1 en mono, n=2 en poli)." else "  T18 excluido (MOCK n=1 en mono, n=2 en poli).")
  p <- ggplot(fa, aes(t_lab, area)) +
    geom_boxplot(aes(fill = tratamiento), outlier.shape = NA, position = dg, width = .7, colour = "black", linewidth = .4) +
    geom_point(aes(fill = tratamiento, group = tratamiento), shape = 21, colour = "black", stroke = .25, size = 1.6,
               position = position_jitterdodge(jitter.width = .12, dodge.width = .8, seed = 1), show.legend = FALSE) +
    geom_text(data = lab, aes(t_lab, hi * 1.17, label = star, group = tratamiento), position = dg, size = 3.8, fontface = "bold") +
    geom_text(data = lab, aes(t_lab, hi * 1.09, label = veces_lab, group = tratamiento), position = dg, size = 3) +
    geom_text(data = lab, aes(t_lab, -hi * 0.05, label = paste0("n=", n), group = tratamiento), position = dg, size = 2.9, colour = "grey25") +
    facet_wrap(~ sistema, nrow = 1) +
    scale_y_continuous(expand = expansion(mult = c(.03, .04))) +
    scale_fill_manual(values = pal) +
    labs(y = "Área foliar (cm²)", fill = "Tratamiento",
         title = "Área foliar por tiempo, tratamiento y sistema de cultivo",
         subtitle = paste0("Todas las plantas medidas", if (with_t18) "" else " en T6 y T12 (T18 excluido)",
                           ". T6 es la misma medición en ambos paneles (antes del trasplante)."),
         caption = cap) + tema
  ggsave(file.path(out_dir, paste0("leaf-area-by-time-mono-poli", sfx, ".png")), p, width = 12, height = 6.2, dpi = 300)
  list(res = res, icc = vc[1] / sum(vc), n = nrow(d), plants = n_distinct(d$plant_id))
}
A1 <- fig_time(TRUE); A2 <- fig_time(FALSE)

# ---- Fig B: T6 only ----------------------------------------------------------------
d6 <- d0 %>% filter(tiempo == "T6") %>% mutate(y = log(area))
fit6 <- lm(y ~ tratamiento, data = d6)
cf <- summary(fit6)$coefficients; dfr <- fit6$df.residual
an <- anova(fit6)
r6 <- tibble(tratamiento = setdiff(trt_order, ref), estimado_log = cf[-1, 1], ee = cf[-1, 2], gl = dfr, p = cf[-1, 4]) %>%
  mutate(veces = exp(estimado_log), ic_inf = exp(estimado_log - qt(.975, gl) * ee), ic_sup = exp(estimado_log + qt(.975, gl) * ee),
         p_BH = p.adjust(p, "BH"), star = p_star(p_BH))
desc6 <- d6 %>% group_by(tratamiento) %>% summarise(n = n(), media = mean(area), mediana = median(area),
  media_geometrica = exp(mean(log(area))), min = min(area), max = max(area), .groups = "drop")
write.csv(r6 %>% mutate(F_tratamiento = an$`F value`[1], p_F = an$`Pr(>F)`[1], gl_F = paste(an$Df[1], an$Df[2], sep = ",")),
          file.path(out_dir, "leaf-area-T6-contrasts-vs-MOCK.csv"), row.names = FALSE)
write.csv(desc6, file.path(out_dir, "leaf-area-T6-summary.csv"), row.names = FALSE)
hi6 <- max(d6$area)
lab6 <- desc6 %>% left_join(r6 %>% mutate(tratamiento = factor(tratamiento, trt_order)), by = "tratamiento") %>%
  mutate(top = ifelse(tratamiento == ref, "ref", paste0("p = ", formatC(signif(p, 2), format = "fg"), "\np FDR = ", formatC(signif(p_BH, 2), format = "fg"), " ", p_star(p_BH))))
p6 <- ggplot(d6, aes(tratamiento, area)) +
  geom_boxplot(aes(fill = tratamiento), outlier.shape = NA, width = .6, colour = "black", linewidth = .4) +
  geom_point(aes(fill = tratamiento), shape = 21, colour = "black", stroke = .3, size = 2.2,
             position = position_jitter(width = .12, seed = 1), show.legend = FALSE) +
  geom_text(data = lab6, aes(tratamiento, hi6 * 1.13, label = top), size = 3.6, fontface = "bold", lineheight = .9) +
  geom_text(data = lab6, aes(tratamiento, -hi6 * 0.05, label = paste0("n=", n)), size = 3.2, colour = "grey25") +
  scale_y_continuous(expand = expansion(mult = c(.03, .05))) +
  scale_fill_manual(values = pal) +
  labs(y = "Área foliar (cm²)", fill = "Tratamiento",
       title = "Área foliar en T6 (antes del trasplante)",
       subtitle = sprintf("Diferencia entre tratamientos: F(%d, %d) = %.2f, p = %s", an$Df[1], an$Df[2], an$`F value`[1],
                          formatC(an$`Pr(>F)`[1], format = "f", digits = 4)),
       caption = paste0("Área foliar = largo × ancho de la hoja de referencia. Caja = mediana y cuartiles; punto = una planta\n(una medición por planta).\n",
         "Arriba: comparación contra MOCK (ref). p = sin ajustar;\np FDR = ajustado por Benjamini-Hochberg (2 comparaciones).\nModelo lineal log(área) ~ tratamiento. Estrellas según p FDR.\n",
         "*** p<0.001  ** p<0.01  * p<0.05  ns = no significativo.")) + tema +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "leaf-area-T6.png"), p6, width = 6.5, height = 6, dpi = 300)
cat("Done:", normalizePath(out_dir), "\n")
