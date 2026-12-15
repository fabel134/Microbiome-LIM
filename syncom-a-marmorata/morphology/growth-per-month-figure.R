#!/usr/bin/env Rscript
# =============================================================================
# growth-per-month-figure.R
# Figura: ¿Cuántos centímetros crecen las hojas por cada mes?
# Usa las salidas de growth-rate-leaf-area.R (MOCK, PFC, PFCS):
#   per-plant-rates-core.csv         tasas por planta (T6->T12, T12->T18)
#   per-plant-rates-vs-MOCK-core.csv contrastes vs MOCK (p ajustado FDR)
#   group-rates-T0-T6-core.csv       tasa por grupo T0->T6 (bootstrap)
# Uso: Rscript growth-per-month-figure.R <rates.csv> <vsMOCK.csv> <T0T6.csv> <salida>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
f_rates <- if (length(args) >= 1) args[1] else "per-plant-rates-core.csv"
f_vs    <- if (length(args) >= 2) args[2] else "per-plant-rates-vs-MOCK-core.csv"
f_t0    <- if (length(args) >= 3) args[3] else "group-rates-T0-T6-core.csv"
out_dir <- if (length(args) >= 4) args[4] else "growth-per-month"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

trt_order <- c("MOCK", "PFC", "PFCS")
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
vars <- c(largo_cm = "Largo de hoja", ancho_cm = "Ancho de hoja")
p_star <- function(p) ifelse(is.na(p), "n.e.", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns"))))

# 1. Tasas por planta: media e IC95% (t de Student) por tratamiento e intervalo
rates <- read.csv(f_rates, check.names = FALSE) %>%
  filter(variable %in% names(vars), intervalo %in% c("T6 -> T12", "T12 -> T18"), tratamiento %in% trt_order)
meses <- rates %>% distinct(intervalo, meses)
per_plant <- rates %>% group_by(variable, intervalo, tratamiento) %>%
  summarise(n = n(), media = mean(tasa_abs), de = sd(tasa_abs), .groups = "drop") %>%
  mutate(ee = de / sqrt(n), ic_inf = ifelse(n >= 2, media - qt(.975, n - 1) * ee, NA),
         ic_sup = ifelse(n >= 2, media + qt(.975, n - 1) * ee, NA))
vs <- read.csv(f_vs, check.names = FALSE) %>%
  transmute(variable, intervalo, tratamiento = sub(" vs MOCK", "", comparacion), p_BH)
per_plant <- per_plant %>% left_join(vs, by = c("variable", "intervalo", "tratamiento")) %>%
  mutate(star = ifelse(tratamiento == "MOCK", "ref", p_star(p_BH)), tipo = "por planta")

# 2. Tasa por grupo T0 -> T6 (en T0 no se midió el largo)
t0 <- read.csv(f_t0, check.names = FALSE) %>% filter(variable == "ancho_cm", tratamiento %in% trt_order) %>%
  transmute(variable, intervalo = "T0 -> T6", tratamiento, n = n_T6, media = tasa_abs, ic_inf, ic_sup,
            star = ifelse(tratamiento == "MOCK", "ref", ifelse(dif_signif, "*", "ns")), tipo = "por grupo",
            meses = unique(meses))
dm06 <- read.csv(f_t0, check.names = FALSE)$meses[1]
fig <- bind_rows(per_plant %>% left_join(meses, by = "intervalo"), t0 %>% mutate(meses = dm06)) %>%
  mutate(intervalo_lab = paste0(sub(" -> ", "→", intervalo), "\n(", sprintf("%.1f", meses), " meses)"),
         intervalo_lab = factor(intervalo_lab, unique(intervalo_lab[order(match(intervalo, c("T0 -> T6", "T6 -> T12", "T12 -> T18")))])),
         tratamiento = factor(tratamiento, trt_order),
         variable = factor(variable, names(vars)),
         valor = sprintf("%+.2f", media))
# Panel vacío de largo T0->T6 con nota
nota <- tibble(variable = factor("largo_cm", names(vars)),
               intervalo_lab = factor(levels(fig$intervalo_lab)[1], levels(fig$intervalo_lab)),
               y = 0, txt = "sin dato\n(largo no medido en T0)")
write.csv(fig %>% select(variable, intervalo, meses, tratamiento, n, media, ic_inf, ic_sup, star, tipo),
          file.path(out_dir, "growth-per-month-summary.csv"), row.names = FALSE)

# 3. Figura
tema <- theme(axis.text.x = element_text(color = "black", size = 12, family = "sans"),
              axis.text.y = element_text(color = "black", size = 12, vjust = 0.5, family = "sans"),
              axis.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              axis.title.x.bottom = element_blank(),
              panel.border = element_rect(color = "black", fill = NA),
              strip.text.x = element_text(size = 12, color = "black", face = "bold", family = "sans"),
              strip.background = element_rect(fill = "white"),
              panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(),
              legend.position = "right", legend.text = element_text(color = "black", size = 12, family = "sans"),
              legend.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              legend.key.size = unit(0.4, "cm"),
              plot.title = element_text(size = 14, face = "bold"),
              plot.subtitle = element_text(size = 11),
              plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))
dg <- position_dodge(.75)
yr <- range(c(fig$ic_inf, fig$ic_sup, fig$media), na.rm = TRUE)
p <- ggplot(fig, aes(intervalo_lab, media, group = tratamiento)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = ic_inf, ymax = ic_sup), position = dg, width = .2, linewidth = .6, na.rm = TRUE) +
  geom_point(aes(fill = tratamiento), shape = 21, size = 3.8, colour = "black", stroke = .5, position = dg) +
  geom_text(aes(y = pmax(ic_sup, media, na.rm = TRUE), label = star), position = dg, vjust = -0.7,
            size = 3.8, fontface = "bold", family = "sans") +
  geom_text(aes(y = yr[1] - 0.10 * diff(yr), label = valor), position = dg, size = 3.6,
            fontface = "bold", family = "sans") +
  geom_text(aes(y = yr[1] - 0.19 * diff(yr), label = paste0("n=", n)), position = dg, size = 2.9,
            colour = "grey25", family = "sans") +
  geom_text(data = nota, aes(intervalo_lab, y, label = txt), inherit.aes = FALSE, size = 3.3,
            colour = "grey35", family = "sans") +
  facet_wrap(~ variable, ncol = 2, labeller = as_labeller(vars)) +
  scale_y_continuous(expand = expansion(mult = c(.05, .12))) +
  scale_fill_manual(values = pal) +
  labs(y = "Crecimiento de la hoja (cm por mes)", fill = "Tratamiento",
       title = "¿Cuántos centímetros crecen las hojas por cada mes?",
       subtitle = "Punto = promedio (número en negritas abajo, en cm/mes); barra = IC95%; 0 = no creció; negativo = la hoja se redujo",
       caption = paste0("T0→T6: tasa por grupo (media T6 − media basal T0) / meses, IC95% por bootstrap; * = diferencia vs MOCK con IC95% que no incluye 0.\n",
         "T6→T12 y T12→T18: tasa de cada planta (valor final − inicial) / meses; comparación vs MOCK con modelo lineal (tasa ~ tratamiento + sistema), p ajustado por FDR.\n",
         "*** p<0.001  ** p<0.01  * p<0.05  ns = no significativo  n.e. = no estimable (MOCK con n<3). Meses calculados con las fechas reales de medición.")) +
  theme_bw(base_family = "sans") + tema
ggsave(file.path(out_dir, "growth-cm-per-month.png"), p, width = 12, height = 5.8, dpi = 300)
cat("Listo:", normalizePath(out_dir), "\n")
