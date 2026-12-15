#!/usr/bin/env Rscript
# =============================================================================
# sensitivity-remove-negatives.R
# Análisis EXPLORATORIO: ¿qué pasa si quitamos las plantas con tasa negativa?
# ADVERTENCIA: quitar datos según su resultado sesga los promedios hacia arriba.
# No usar como análisis principal; solo para ver la sensibilidad.
# Uso: Rscript sensitivity-remove-negatives.R <per-plant-rates-core.csv> <group-rates-T0-T6-core.csv> <salida>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
f_rates <- if (length(args) >= 1) args[1] else "per-plant-rates-core.csv"
f_t0    <- if (length(args) >= 2) args[2] else "group-rates-T0-T6-core.csv"
out_dir <- if (length(args) >= 3) args[3] else "sensitivity-no-negatives"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
trt_order <- c("MOCK", "PFC", "PFCS")
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
vars <- c(largo_cm = "Largo de hoja", ancho_cm = "Ancho de hoja")
versiones <- c("Todos los datos", "Sin plantas con tasa negativa")
p_star <- function(p) ifelse(is.na(p), "n.e.", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns"))))

rates <- read.csv(f_rates, check.names = FALSE) %>%
  filter(variable %in% names(vars), intervalo %in% c("T6 -> T12", "T12 -> T18"), tratamiento %in% trt_order) %>%
  mutate(tratamiento = factor(tratamiento, trt_order))
dat <- bind_rows(rates %>% mutate(version = versiones[1]),
                 rates %>% filter(tasa_abs >= 0) %>% mutate(version = versiones[2]))

# Cuántas plantas se quitan
quitadas <- rates %>% group_by(variable, intervalo, tratamiento) %>%
  summarise(n_total = n(), n_negativas = sum(tasa_abs < 0), n_quedan = sum(tasa_abs >= 0), .groups = "drop")
write.csv(quitadas, file.path(out_dir, "plants-removed.csv"), row.names = FALSE)

# Media, IC95% y contraste vs MOCK (modelo lineal tasa ~ tratamiento + sistema) en cada versión
summ <- dat %>% group_by(version, variable, intervalo, tratamiento) %>%
  summarise(n = n(), media = mean(tasa_abs), de = sd(tasa_abs), .groups = "drop") %>%
  mutate(ic_inf = ifelse(n >= 2, media - qt(.975, n - 1) * de / sqrt(n), NA),
         ic_sup = ifelse(n >= 2, media + qt(.975, n - 1) * de / sqrt(n), NA))
contr <- list()
for (vv in versiones) for (v in names(vars)) for (iv in c("T6 -> T12", "T12 -> T18")) {
  d <- dat %>% filter(version == vv, variable == v, intervalo == iv) %>% droplevels()
  if (sum(d$tratamiento == "MOCK") < 3 || n_distinct(d$tratamiento) < 2) next
  f <- if (n_distinct(d$sistema) > 1) tasa_abs ~ tratamiento + sistema else tasa_abs ~ tratamiento
  cf <- summary(lm(f, data = d))$coefficients; rr <- grep("^tratamiento", rownames(cf))
  contr[[length(contr) + 1]] <- tibble(version = vv, variable = v, intervalo = iv,
    tratamiento = sub("tratamiento", "", rownames(cf)[rr]), dif_vs_MOCK = cf[rr, 1], p = cf[rr, 4])
}
contr <- bind_rows(contr) %>% group_by(version, variable, intervalo) %>% mutate(p_BH = p.adjust(p, "BH")) %>% ungroup()
summ <- summ %>% left_join(contr %>% select(version, variable, intervalo, tratamiento, dif_vs_MOCK, p_BH),
                           by = c("version", "variable", "intervalo", "tratamiento")) %>%
  mutate(star = ifelse(tratamiento == "MOCK", "ref", p_star(p_BH)))

# T0 -> T6 (por grupo): no tiene tasas negativas en el ancho, es igual en ambas versiones
t0 <- read.csv(f_t0, check.names = FALSE) %>% filter(variable == "ancho_cm", tratamiento %in% trt_order)
t0 <- bind_rows(lapply(versiones, function(vv) t0 %>% transmute(version = vv, variable, intervalo = "T0 -> T6",
  tratamiento = factor(tratamiento, trt_order), n = n_T6, media = tasa_abs, ic_inf, ic_sup,
  star = ifelse(tratamiento == "MOCK", "ref", ifelse(dif_signif, "*", "ns")))))
fig <- bind_rows(summ, t0) %>%
  mutate(intervalo = factor(intervalo, c("T0 -> T6", "T6 -> T12", "T12 -> T18"),
                            labels = c("T0→T6", "T6→T12", "T12→T18")),
         variable = factor(variable, names(vars)), version = factor(version, versiones),
         valor = sprintf("%+.2f", media))
write.csv(fig %>% select(version, variable, intervalo, tratamiento, n, media, ic_inf, ic_sup, dif_vs_MOCK, p_BH, star),
          file.path(out_dir, "sensitivity-summary.csv"), row.names = FALSE)

tema <- theme(axis.text.x = element_text(color = "black", size = 12, family = "sans"),
              axis.text.y = element_text(color = "black", size = 12, vjust = 0.5, family = "sans"),
              axis.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              axis.title.x.bottom = element_blank(),
              panel.border = element_rect(color = "black", fill = NA),
              strip.text.x = element_text(size = 12, color = "black", face = "bold", family = "sans"),
              strip.text.y = element_text(size = 12, color = "black", face = "bold", family = "sans"),
              strip.background = element_rect(fill = "white"),
              panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(),
              legend.position = "right", legend.text = element_text(color = "black", size = 12),
              legend.title = element_text(color = "black", size = 12, face = "bold"),
              plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 11),
              plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))
dg <- position_dodge(.75)
yr <- range(c(fig$ic_inf, fig$ic_sup, fig$media), na.rm = TRUE)
nota <- tibble(variable = factor("largo_cm", names(vars)), intervalo = factor("T0→T6", levels(fig$intervalo)),
               version = factor(versiones, versiones), y = 0, txt = "sin dato\n(largo no medido en T0)")
p <- ggplot(fig, aes(intervalo, media, group = tratamiento)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = ic_inf, ymax = ic_sup), position = dg, width = .2, linewidth = .6, na.rm = TRUE) +
  geom_point(aes(fill = tratamiento), shape = 21, size = 3.6, colour = "black", stroke = .5, position = dg) +
  geom_text(aes(y = pmax(ic_sup, media, na.rm = TRUE), label = star), position = dg, vjust = -0.7,
            size = 3.6, fontface = "bold") +
  geom_text(aes(y = yr[1] - 0.10 * diff(yr), label = valor), position = dg, size = 3.3, fontface = "bold") +
  geom_text(aes(y = yr[1] - 0.20 * diff(yr), label = paste0("n=", n)), position = dg, size = 2.9, colour = "grey25") +
  geom_text(data = nota, aes(intervalo, y, label = txt), inherit.aes = FALSE, size = 3.1, colour = "grey35") +
  facet_grid(version ~ variable, labeller = labeller(variable = vars)) +
  scale_y_continuous(expand = expansion(mult = c(.05, .12))) +
  scale_fill_manual(values = pal) +
  labs(y = "Crecimiento de la hoja (cm por mes)", fill = "Tratamiento",
       title = "Exploratorio: ¿qué pasa si se quitan las plantas con tasa negativa?",
       subtitle = "Arriba: todos los datos. Abajo: solo plantas con tasa ≥ 0 (sesgado hacia arriba; no usar como resultado principal)",
       caption = paste0("Punto = promedio (número en negritas abajo); barra = IC95%; n = plantas usadas. Comparación vs MOCK: modelo lineal tasa ~ tratamiento + sistema, p ajustado por FDR.\n",
         "*** p<0.001  ** p<0.01  * p<0.05  ns = no significativo  n.e. = no estimable (MOCK con n<3). T0→T6 es por grupo y no tiene tasas negativas.")) +
  theme_bw(base_family = "sans") + tema
ggsave(file.path(out_dir, "growth-cm-per-month-no-negatives.png"), p, width = 12, height = 9, dpi = 300)
cat("Listo:", normalizePath(out_dir), "\n")
