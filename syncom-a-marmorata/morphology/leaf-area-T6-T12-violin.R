#!/usr/bin/env Rscript
# =============================================================================
# leaf-area-T6-T12-single-panel.R
# Leaf area (largo x ancho, no k) for MOCK / PFC / PFCS at T6, T12M, T12P in a
# single panel (T6 shown once). T18 excluded (MOCK n=1 mono, n=2 poli).
# Model: log(area) ~ 0 + cell(time x treatment) + (1 | plant)  [nlme, REML]
# Contrasts vs MOCK within each time; BH-FDR over the 6 contrasts.
# Usage: Rscript leaf-area-T6-T12-single-panel.R <clean-data-with-plant-id-core.csv> <out_dir>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(nlme) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id-core.csv"
out_dir <- if (length(args) >= 2) args[2] else "leaf-area-T6-T12"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

trt_order <- c("MOCK", "PFC", "PFCS"); ref <- "MOCK"
tiempos <- c("T6", "T12M", "T12P")
t_labels <- c(T6 = "T6\n(antes del\ntrasplante)", T12M = "T12\nMonocultivo", T12P = "T12\nPolicultivo")
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
p_star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))

d <- read.csv(input, check.names = FALSE) %>%
  filter(tiempo %in% tiempos, tratamiento %in% trt_order, !is.na(largo_cm), !is.na(ancho_cm)) %>%
  mutate(area = largo_cm * ancho_cm, y = log(area),
         tratamiento = factor(tratamiento, trt_order), tiempo = factor(tiempo, tiempos),
         celda = factor(paste(tiempo, tratamiento, sep = ":")))

fit <- lme(y ~ 0 + celda, random = ~ 1 | plant_id, data = d, method = "REML")
b <- fixef(fit); V <- vcov(fit); dfx <- fit$fixDF$X; nc <- table(d$celda)
vc <- as.numeric(VarCorr(fit)[, "Variance"])
res <- list()
for (t in tiempos) for (tr in setdiff(trt_order, ref)) {
  cr <- paste0("celda", t, ":", ref); ct <- paste0("celda", t, ":", tr)
  cc <- setNames(rep(0, length(b)), names(b)); cc[ct] <- 1; cc[cr] <- -1
  est <- sum(cc * b); se <- sqrt(drop(t(cc) %*% V %*% cc)); df <- min(dfx[c(ct, cr)])
  res[[length(res) + 1]] <- tibble(tiempo = t, tratamiento = tr,
    n_trt = as.integer(nc[paste0(t, ":", tr)]), n_MOCK = as.integer(nc[paste0(t, ":", ref)]),
    estimado_log = est, ee = se, gl = df, p = 2 * pt(-abs(est / se), df),
    veces = exp(est), ic_inf = exp(est - qt(.975, df) * se), ic_sup = exp(est + qt(.975, df) * se))
}
res <- bind_rows(res) %>% mutate(p_BH = p.adjust(p, "BH"), star = p_star(p_BH))
write.csv(res %>% mutate(var_planta = vc[1], var_residual = vc[2], ICC = vc[1] / sum(vc)),
          file.path(out_dir, "leaf-area-T6-T12-violin-contrasts-vs-MOCK.csv"), row.names = FALSE)

hi <- max(d$area)
lab <- d %>% count(tiempo, tratamiento) %>%
  left_join(res %>% mutate(tiempo = factor(tiempo, tiempos), tratamiento = factor(tratamiento, trt_order)) %>%
              select(tiempo, tratamiento, star, veces), by = c("tiempo", "tratamiento")) %>%
  mutate(star = ifelse(tratamiento == ref, "ref", star),
         veces_lab = ifelse(tratamiento == ref, "1×", sprintf("%.2f×", veces)))
dg <- position_dodge(.8)
tema <- theme_bw(base_family = "sans") +
  theme(axis.text.x = element_text(color = "black", size = 12), axis.text.y = element_text(color = "black", size = 12, vjust = 0.5),
        axis.title = element_text(color = "black", size = 12, face = "bold"), axis.title.x.bottom = element_blank(),
        panel.border = element_rect(color = "black", fill = NA),
        panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank(),
        legend.position = "right", legend.text = element_text(color = "black", size = 12),
        legend.title = element_text(color = "black", size = 12, face = "bold"),
        plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 11),
        plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))
p <- ggplot(d, aes(tiempo, area)) +
  geom_vline(xintercept = 1.5, linetype = 3, colour = "grey50") +
  geom_violin(aes(fill = tratamiento), position = dg, width = .75, scale = "width", trim = TRUE, colour = "black", linewidth = .4) +
  geom_boxplot(aes(group = interaction(tiempo, tratamiento)), position = dg, width = .12, outlier.shape = NA, fill = "white", colour = "black", linewidth = .35) +
  geom_point(aes(fill = tratamiento, group = tratamiento), shape = 21, colour = "black", stroke = .25, size = 1.5, alpha = .75,
             position = position_jitterdodge(jitter.width = .12, dodge.width = .8, seed = 1), show.legend = FALSE) +
  geom_text(data = lab, aes(tiempo, hi * 1.17, label = star, group = tratamiento), position = dg, size = 4, fontface = "bold") +
  geom_text(data = lab, aes(tiempo, hi * 1.09, label = veces_lab, group = tratamiento), position = dg, size = 3.2) +
  geom_text(data = lab, aes(tiempo, -hi * 0.05, label = paste0("n=", n), group = tratamiento), position = dg, size = 3, colour = "grey25") +
  scale_x_discrete(labels = t_labels) +
  scale_y_continuous(expand = expansion(mult = c(.03, .04))) +
  scale_fill_manual(values = pal) +
  labs(y = "Área foliar (cm²)", fill = "Tratamiento",
       title = "Área foliar por tiempo, tratamiento y sistema de cultivo",
       subtitle = "T6: antes del trasplante. T12: después del trasplante a monocultivo o policultivo. T18 excluido.",
       caption = paste0("Área foliar = largo × ancho de la hoja de referencia (3ª hoja desde el centro). Violín = distribución de los datos; caja blanca = mediana y cuartiles; punto = una planta.\n",
         "Arriba: veces el área de MOCK y comparación contra MOCK en ese tiempo. Modelo lineal mixto log(área) ~ tratamiento × tiempo + (1 | planta);\n",
         "p ajustado por FDR (6 contrastes).  *** p<0.001  ** p<0.01  * p<0.05  ns = no significativo.  T18 excluido (MOCK n=1 en mono, n=2 en poli).")) +
  tema
ggsave(file.path(out_dir, "leaf-area-T6-T12-violin.png"), p, width = 10, height = 6.5, dpi = 300)
cat("Plantas:", n_distinct(d$plant_id), " mediciones:", nrow(d), " ICC:", round(vc[1] / sum(vc), 2), "\n")
