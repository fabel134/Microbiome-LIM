#!/usr/bin/env Rscript
# =============================================================================
# growth-per-month-by-system-no-T18.R
# Figure: leaf growth in cm per month, split by Monocultivo / Policultivo.
# Inputs (outputs of growth-rate-leaf-area.R, core = MOCK, PFC, PFCS):
#   per-plant-rates-core.csv     per-plant rates (T6->T12, T12->T18), column 'sistema'
#   group-rates-T0-T6-core.csv   group rate T0->T6 (bootstrap), pre-transplant
# No measurements are removed.
# Usage: Rscript growth-per-month-by-system-no-T18.R <rates.csv> <T0T6.csv> <out_dir>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
f_rates <- if (length(args) >= 1) args[1] else "per-plant-rates-core.csv"
f_t0    <- if (length(args) >= 2) args[2] else "group-rates-T0-T6-core.csv"
out_dir <- if (length(args) >= 3) args[3] else "growth-per-month-by-system"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

trt_order <- c("MOCK", "PFC", "PFCS")
pal  <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
vars <- c(largo_cm = "Largo de hoja", ancho_cm = "Ancho de hoja")
sist <- c("Monocultivo", "Policultivo")
min_n <- 3
p_star <- function(p) ifelse(is.na(p), "n.e.", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns"))))

# 1. Per-plant rates by system
rates <- read.csv(f_rates, check.names = FALSE) %>%
  filter(variable %in% names(vars), intervalo %in% c("T6 -> T12"), tratamiento %in% trt_order)
meses <- rates %>% distinct(intervalo, meses)

summ <- rates %>% group_by(variable, intervalo, sistema, tratamiento) %>%
  summarise(n = n(), media = mean(tasa_abs), de = sd(tasa_abs), .groups = "drop") %>%
  mutate(ee = de / sqrt(n),
         ic_inf = ifelse(n >= 2, media - qt(.975, pmax(n - 1, 1)) * ee, NA),
         ic_sup = ifelse(n >= 2, media + qt(.975, pmax(n - 1, 1)) * ee, NA))

# 2. Tests vs MOCK within each variable x interval x system: lm(tasa ~ tratamiento)
#    only when MOCK and the treatment have n >= min_n; BH across estimable contrasts per variable
tests <- rates %>% group_by(variable, intervalo, sistema) %>% group_modify(function(d, k) {
  nm <- sum(d$tratamiento == "MOCK")
  out <- lapply(c("PFC", "PFCS"), function(tr) {
    nt <- sum(d$tratamiento == tr)
    if (nm < min_n || nt < min_n) return(tibble(tratamiento = tr, dif = NA_real_, p = NA_real_))
    dd <- d %>% filter(tratamiento %in% c("MOCK", tr)) %>% mutate(tratamiento = factor(tratamiento, c("MOCK", tr)))
    cf <- summary(lm(tasa_abs ~ tratamiento, data = dd))$coefficients
    tibble(tratamiento = tr, dif = cf[2, 1], p = cf[2, 4])
  })
  bind_rows(out)
}) %>% ungroup() %>% group_by(variable) %>%
  mutate(p_BH = { x <- rep(NA_real_, n()); ok <- !is.na(p); x[ok] <- p.adjust(p[ok], "BH"); x }) %>% ungroup()

summ <- summ %>% left_join(tests, by = c("variable", "intervalo", "sistema", "tratamiento")) %>%
  mutate(star = ifelse(tratamiento == "MOCK", ifelse(n < min_n, paste0("ref (n=", n, ")"), "ref"), p_star(p_BH)),
         tipo = "por planta") %>% left_join(meses, by = "intervalo")

# 3. T0 -> T6 group rate (pre-transplant: same values shown in both systems)
t0raw <- read.csv(f_t0, check.names = FALSE)
dm06 <- t0raw$meses[1]
t0 <- t0raw %>% filter(variable == "ancho_cm", tratamiento %in% trt_order) %>%
  transmute(variable, intervalo = "T0 -> T6", tratamiento, n = n_T6, media = tasa_abs, ic_inf, ic_sup,
            star = ifelse(tratamiento == "MOCK", "ref", ifelse(dif_signif, "*", "ns")), tipo = "por grupo", meses = dm06)
t0 <- bind_rows(lapply(sist, function(s) mutate(t0, sistema = s)))

int_order <- c("T0 -> T6", "T6 -> T12")  # T18 excluded
lab_int <- function(i, m) paste0(sub(" -> ", "→", i), "\n(", sprintf("%.1f", m), " meses)")
lv <- sapply(int_order, function(i) lab_int(i, c(t0$meses[1], meses$meses[match(int_order[-1], meses$intervalo)])[match(i, int_order)]))
fig <- bind_rows(summ, t0) %>%
  mutate(intervalo_lab = factor(lab_int(intervalo, meses), lv),
         tratamiento = factor(tratamiento, trt_order), variable = factor(variable, names(vars)),
         sistema = factor(sistema, sist), valor = sprintf("%+.2f", media))
pts <- rates %>% mutate(intervalo_lab = factor(lab_int(intervalo, meses), lv),
                        tratamiento = factor(tratamiento, trt_order), variable = factor(variable, names(vars)),
                        sistema = factor(sistema, sist))

# Empty slots: largo T0->T6 (not measured at T0); Policultivo MOCK T12->T18 (no plants)
nota <- bind_rows(lapply(sist, function(s) tibble(variable = factor("largo_cm", names(vars)), sistema = factor(s, sist),
                  intervalo_lab = factor(lv[1], lv), txt = "sin dato\n(largo no medido en T0)")))
write.csv(fig %>% arrange(variable, sistema, intervalo_lab, tratamiento) %>%
            select(variable, sistema, intervalo, meses, tratamiento, n, media, ic_inf, ic_sup, dif, p, p_BH, star, tipo),
          file.path(out_dir, "growth-per-month-by-system-no-T18-summary.csv"), row.names = FALSE)

# 4. Figure
tema <- theme(axis.text.x = element_text(color = "black", size = 12, family = "sans"),
              axis.text.y = element_text(color = "black", size = 12, vjust = 0.5, family = "sans"),
              axis.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              axis.title.x.bottom = element_blank(),
              panel.border = element_rect(color = "black", fill = NA),
              strip.text = element_text(size = 12, color = "black", face = "bold", family = "sans"),
              strip.background = element_rect(fill = "white"),
              panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(),
              legend.position = "right", legend.text = element_text(color = "black", size = 12, family = "sans"),
              legend.title = element_text(color = "black", size = 12, face = "bold", family = "sans"),
              legend.key.size = unit(0.4, "cm"),
              plot.title = element_text(size = 14, face = "bold"),
              plot.subtitle = element_text(size = 11),
              plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))
dg <- position_dodge(.75)
dj <- position_jitterdodge(jitter.width = .12, dodge.width = .75, seed = 1)
yl <- fig %>% group_by(variable) %>%
  summarise(lo = min(c(ic_inf, media, pts$tasa_abs[pts$variable == first(variable)]), na.rm = TRUE),
            hi = max(c(ic_sup, media, pts$tasa_abs[pts$variable == first(variable)]), na.rm = TRUE)) %>%
  mutate(r = hi - lo, y_val = lo - .10 * r, y_n = lo - .19 * r, y_star = hi + .10 * r)
fig <- fig %>% left_join(yl, by = "variable")
nota <- nota %>% left_join(yl, by = "variable") %>% mutate(y = lo + .75 * (hi - lo))

p <- ggplot(fig, aes(intervalo_lab, media, group = tratamiento)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_point(data = pts, aes(intervalo_lab, tasa_abs, fill = tratamiento, group = tratamiento), inherit.aes = FALSE,
             shape = 21, size = 1.4, alpha = .55, colour = "grey30", stroke = .2, position = dj, show.legend = FALSE) +
  geom_errorbar(aes(ymin = ic_inf, ymax = ic_sup), position = dg, width = .2, linewidth = .6, na.rm = TRUE) +
  geom_point(aes(fill = tratamiento), shape = 21, size = 3.8, colour = "black", stroke = .5, position = dg) +
  geom_text(aes(y = y_star, label = star), position = dg, size = 3.3, fontface = "bold", family = "sans") +
  geom_text(aes(y = y_val, label = valor), position = dg, size = 3.3, fontface = "bold", family = "sans") +
  geom_text(aes(y = y_n, label = paste0("n=", n)), position = dg, size = 2.8, colour = "grey25", family = "sans") +
  geom_text(data = nota, aes(intervalo_lab, y, label = txt), inherit.aes = FALSE, size = 3.1, colour = "grey35") +
  facet_grid(variable ~ sistema, scales = "free_y", labeller = labeller(variable = vars)) +
  scale_y_continuous(expand = expansion(mult = c(.04, .06))) +
  scale_fill_manual(values = pal) +
  scale_x_discrete(limits = unname(lv)) +
  labs(y = "Crecimiento de la hoja (cm por mes)", fill = "Tratamiento",
       title = "¿Cuántos centímetros crecen las hojas por cada mes? Monocultivo vs policultivo",
       subtitle = "Punto grande = promedio (número abajo, cm/mes); barra = IC95%; puntos chicos = cada planta; 0 = no creció; negativo = la hoja se redujo",
       caption = paste0("T0→T6: antes del trasplante, por eso es igual en ambos paneles; tasa por grupo (media T6 − media basal T0)/meses, IC95% por bootstrap; * = IC95% de la diferencia vs MOCK no incluye 0.\n",
         "T6→T12: tasa de cada planta (valor final − inicial)/meses, por sistema; vs MOCK con modelo lineal (tasa ~ tratamiento) dentro de cada sistema, p ajustado por FDR.\n",
         "n.e. = no estimable: MOCK tiene menos de 3 plantas en ese intervalo y sistema (policultivo: MOCK n=1 en T6→T12). Sin T18 (excluido del análisis).  ** p<0.01  * p<0.05  ns = no significativo.")) +
  theme_bw(base_family = "sans") + tema
ggsave(file.path(out_dir, "growth-cm-per-month-mono-poli-no-T18.png"), p, width = 14, height = 8.5, dpi = 300)
cat("Done:", normalizePath(out_dir), "\n")
