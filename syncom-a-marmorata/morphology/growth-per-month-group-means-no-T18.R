#!/usr/bin/env Rscript
# =============================================================================
# growth-per-month-group-means-no-T18.R
# Leaf growth (cm/month) split by Monocultivo / Policultivo, computing EVERY
# interval with the group-mean formula used for T0 -> T6:
#   rate = (mean of group at t2 - mean of group at t1) / months(t1 -> t2)
# Uses all measured plants at each time (no data removed); plants need not be
# the same at t1 and t2. T6 (pre-transplant) is the start for both systems.
# CI95% and comparison vs MOCK by bootstrap (resampling plants within each
# group); bootstrap p adjusted by FDR (BH) per variable.
# Usage: Rscript growth-per-month-group-means-no-T18.R <clean-data-with-plant-id.csv> <out_dir>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id.csv"
out_dir <- if (length(args) >= 2) args[2] else "growth-per-month-group-means"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

trt_order <- c("MOCK", "PFC", "PFCS"); ref <- "MOCK"
pal  <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
vars <- c(largo_cm = "Largo de hoja", ancho_cm = "Ancho de hoja")
n_boot <- 5000; seed <- 173612; min_n <- 3
p_star <- function(p) ifelse(is.na(p), "n.e.", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns"))))

d <- read.csv(input, check.names = FALSE)
mes <- d %>% distinct(tiempo, mes) %>% { setNames(.$mes, .$tiempo) }
get_vals <- function(t, trt, v) {
  x <- if (t == "T0") d %>% filter(tiempo == "T0") else d %>% filter(tiempo == t, tratamiento == trt)
  x[[v]][!is.na(x[[v]])]
}
plan <- bind_rows(
  tibble(sistema = "Monocultivo", desde = c("T0", "T6"), hasta = c("T6", "T12M")),
  tibble(sistema = "Policultivo", desde = c("T0", "T6"), hasta = c("T6", "T12P"))) %>%
  mutate(intervalo = paste(sub("[MP]$", "", desde), "->", sub("[MP]$", "", hasta)))

set.seed(seed)
res <- list()
for (v in names(vars)) for (i in seq_len(nrow(plan))) {
  pr <- plan[i, ]; dm <- unname(mes[pr$hasta] - mes[pr$desde]); bref <- NULL; nref <- c(0, 0)
  for (trt in trt_order) {
    x1 <- get_vals(pr$desde, trt, v); x2 <- get_vals(pr$hasta, trt, v)
    if (length(x1) == 0 || length(x2) == 0) next
    rate <- (mean(x2) - mean(x1)) / dm
    b <- if (length(x1) >= 2 && length(x2) >= 2)
      replicate(n_boot, (mean(sample(x2, replace = TRUE)) - mean(sample(x1, replace = TRUE))) / dm) else NULL
    if (trt == ref) { bref <- b; nref <- c(length(x1), length(x2)) }
    testable <- trt != ref && !is.null(b) && !is.null(bref) && min(nref) >= min_n && min(length(x1), length(x2)) >= min_n
    dd <- if (testable) b - bref else NULL
    res[[length(res) + 1]] <- tibble(variable = v, sistema = pr$sistema, intervalo = pr$intervalo, meses = dm,
      tratamiento = trt, n_inicio = length(x1), n_final = length(x2),
      media_inicio = mean(x1), media_final = mean(x2), tasa = rate,
      ic_inf = if (!is.null(b)) unname(quantile(b, .025)) else NA, ic_sup = if (!is.null(b)) unname(quantile(b, .975)) else NA,
      dif_vs_MOCK = if (testable) rate - (mean(get_vals(pr$hasta, ref, v)) - mean(get_vals(pr$desde, ref, v))) / dm else NA,
      dif_ic_inf = if (testable) unname(quantile(dd, .025)) else NA, dif_ic_sup = if (testable) unname(quantile(dd, .975)) else NA,
      p_boot = if (testable) min(1, 2 * min(mean(dd <= 0), mean(dd >= 0))) else NA)
  }
}
res <- bind_rows(res) %>% group_by(variable) %>%
  mutate(p_BH = { x <- rep(NA_real_, n()); ok <- !is.na(p_boot); x[ok] <- p.adjust(p_boot[ok], "BH"); x }) %>% ungroup() %>%
  mutate(star = ifelse(tratamiento == ref, ifelse(pmin(n_inicio, n_final) < min_n, paste0("ref (n=", n_final, ")"), "ref"), p_star(p_BH)))
write.csv(res, file.path(out_dir, "growth-per-month-group-means-no-T18-summary.csv"), row.names = FALSE)

# ---- Figure -----------------------------------------------------------------
int_order <- c("T0 -> T6", "T6 -> T12")  # T18 excluded
lv <- sapply(int_order, function(iv) { m <- res$meses[res$intervalo == iv][1]
  paste0(sub(" -> ", "→", iv), "\n(", sprintf("%.1f", m), " meses)") })
fig <- res %>% mutate(intervalo_lab = factor(unname(lv[intervalo]), unname(lv)),
                      tratamiento = factor(tratamiento, trt_order), variable = factor(variable, names(vars)),
                      sistema = factor(sistema, c("Monocultivo", "Policultivo")), valor = sprintf("%+.2f", tasa),
                      n_lab = paste0("n=", n_inicio, "\n→", n_final))
yl <- fig %>% group_by(variable) %>%
  summarise(lo = min(c(ic_inf, tasa), na.rm = TRUE), hi = max(c(ic_sup, tasa), na.rm = TRUE)) %>%
  mutate(r = hi - lo, y_val = lo - .10 * r, y_n = lo - .22 * r, y_star = hi + .10 * r)
fig <- fig %>% left_join(yl, by = "variable")
nota <- tibble(variable = factor("largo_cm", names(vars)), sistema = factor(c("Monocultivo", "Policultivo")),
               intervalo_lab = factor(unname(lv[1]), unname(lv)), txt = "sin dato\n(largo no medido en T0)") %>%
  left_join(yl, by = "variable") %>% mutate(y = lo + .75 * r)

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
              plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 11),
              plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))
dg <- position_dodge(.75)
p <- ggplot(fig, aes(intervalo_lab, tasa, group = tratamiento)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = ic_inf, ymax = ic_sup), position = dg, width = .2, linewidth = .6, na.rm = TRUE) +
  geom_point(aes(fill = tratamiento), shape = 21, size = 3.8, colour = "black", stroke = .5, position = dg) +
  geom_text(aes(y = y_star, label = star), position = dg, size = 3.3, fontface = "bold") +
  geom_text(aes(y = y_val, label = valor), position = dg, size = 3.3, fontface = "bold") +
  geom_text(aes(y = y_n, label = n_lab), position = dg, size = 2.6, colour = "grey25") +
  geom_text(data = nota, aes(intervalo_lab, y, label = txt), inherit.aes = FALSE, size = 3.1, colour = "grey35") +
  facet_grid(variable ~ sistema, scales = "free_y", labeller = labeller(variable = vars)) +
  scale_x_discrete(limits = unname(lv)) +
  scale_y_continuous(expand = expansion(mult = c(.04, .06))) +
  scale_fill_manual(values = pal) +
  labs(y = "Crecimiento de la hoja (cm por mes)", fill = "Tratamiento",
       title = "¿Cuántos centímetros crecen las hojas por cada mes? (tasa por promedio de grupo)",
       subtitle = "Tasa = (promedio del grupo al final − promedio al inicio) / meses. Punto = tasa (número abajo); barra = IC95% bootstrap; n = plantas al inicio→final",
       caption = paste0("Todos los intervalos se calculan con promedios de grupo (como T0→T6), usando todas las plantas medidas en cada tiempo; las plantas al inicio y al final no son necesariamente las mismas. Sin T18 (excluido del análisis).\n",
         "T6 (antes del trasplante) es el punto de partida de ambos sistemas; T0 = 40 plantas basales comunes. IC95% y comparación vs MOCK por bootstrap (5000 réplicas); p ajustado por FDR.\n",
         "n.e. = no estimable: algún grupo (MOCK o tratamiento, al inicio o al final) tiene menos de 3 plantas.  *** p<0.001  ** p<0.01  * p<0.05  ns = no significativo.")) +
  theme_bw(base_family = "sans") + tema
ggsave(file.path(out_dir, "growth-cm-per-month-mono-poli-group-means-no-T18.png"), p, width = 14, height = 8.5, dpi = 300)
cat("Done:", normalizePath(out_dir), "\n")
