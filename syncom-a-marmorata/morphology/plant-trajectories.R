#!/usr/bin/env Rscript
# =============================================================================
# plant-trajectories.R
# Seguimiento por planta: valores de cada planta en T6, T12 (M/P) y T18 (M/P).
# Entrada: clean-data-with-plant-id.csv (salida de growth-rate-leaf-area.R)
# Salidas: una figura por tratamiento (un panel por planta) + tabla CSV ancha.
# Uso: Rscript plant-trajectories.R <clean-data-with-plant-id.csv> <salida>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id.csv"
out_dir <- if (length(args) >= 2) args[2] else "plant-trajectories"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
trt_order <- c("MOCK", "PFC", "PFCS", "CAMP", "EV", "EV+CAMP")
fechas <- c(T6 = "2023-05-17", T12 = "2023-10-01", T18 = "2024-05-07")
meses  <- c(T6 = 6.24, T12 = 10.74, T18 = 17.94)   # meses desde T0 (8 nov 2022)

d <- read.csv(input, check.names = FALSE) %>% filter(muestreo != "T0")
# Plantas con seguimiento = medidas en 2 o más tiempos
seg <- d %>% group_by(plant_id) %>% filter(n() >= 2) %>% ungroup() %>%
  group_by(plant_id) %>%
  mutate(sistema = first(na.omit(ifelse(muestreo == "T6", NA, sitio))),
         sistema = recode(sistema, mono = "monocultivo", campo = "policultivo"),
         medido_en = paste(muestreo[order(match(muestreo, names(fechas)))], collapse = "+")) %>%
  ungroup() %>%
  mutate(tratamiento = factor(tratamiento, trt_order),
         num = as.integer(sub("^P", "", plant_id)),
         etiqueta_tiempo = paste0(muestreo, ifelse(muestreo == "T6", "", ifelse(sistema == "monocultivo", "M", "P"))),
         mes = unname(meses[muestreo]))

# ---- Tabla ancha: una fila por planta ---------------------------------------
w <- seg %>% select(plant_id, num, tratamiento, sistema, medido_en, muestreo, largo_cm, ancho_cm, area_cm2, n_hojas) %>%
  pivot_wider(names_from = muestreo, values_from = c(largo_cm, ancho_cm, area_cm2, n_hojas), names_glue = "{.value}_{muestreo}")
for (v in c("largo_cm", "ancho_cm", "area_cm2", "n_hojas")) for (p in list(c("T6","T12"), c("T12","T18"), c("T6","T18"))) {
  a <- paste0(v, "_", p[1]); b <- paste0(v, "_", p[2])
  if (all(c(a, b) %in% names(w))) {
    w[[paste0("cambio_", v, "_", p[1], "_", p[2])]] <- w[[b]] - w[[a]]
    w[[paste0("tasa_", v, "_", p[1], "_", p[2], "_por_mes")]] <- (w[[b]] - w[[a]]) / (meses[p[2]] - meses[p[1]])
  }
}
cols <- c("plant_id", "tratamiento", "sistema", "medido_en",
          as.vector(outer(c("largo_cm", "ancho_cm", "area_cm2", "n_hojas"), c("T6", "T12", "T18"), paste, sep = "_")))
cols <- c(cols, grep("^(cambio|tasa)_", names(w), value = TRUE))
w <- w %>% arrange(tratamiento, num) %>% select(any_of(cols)) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))
write.csv(w, file.path(out_dir, "seguimiento-por-planta.csv"), row.names = FALSE, na = "")

# ---- Figuras: un panel por planta, una figura por tratamiento -----------------
long <- seg %>% select(plant_id, num, tratamiento, sistema, etiqueta_tiempo, mes, largo_cm, ancho_cm) %>%
  pivot_longer(c(largo_cm, ancho_cm), names_to = "medida", values_to = "valor") %>%
  mutate(medida = factor(medida, c("largo_cm", "ancho_cm"), labels = c("Largo", "Ancho")),
         panel = paste0("P", num, " · ", ifelse(sistema == "monocultivo", "mono", "poli")))
tema <- theme_bw(base_family = "sans") +
  theme(axis.text = element_text(color = "black", size = 9), axis.title = element_text(face = "bold", size = 11),
        strip.text = element_text(face = "bold", size = 9), strip.background = element_rect(fill = "white"),
        panel.grid.minor = element_blank(), legend.position = "top",
        legend.text = element_text(size = 11), plot.title = element_text(face = "bold", size = 13),
        plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey25"))
for (t in trt_order) {
  dd <- long %>% filter(tratamiento == t)
  if (nrow(dd) == 0) next
  dd <- dd %>% mutate(panel = factor(panel, unique(panel[order(num)])))
  np <- n_distinct(dd$panel); nc <- min(6, np); nr <- ceiling(np / nc)
  p <- ggplot(dd, aes(mes, valor, colour = medida, group = medida)) +
    geom_line(linewidth = .7) + geom_point(size = 1.8) +
    geom_text(aes(label = valor), vjust = -0.7, size = 2.6, show.legend = FALSE) +
    facet_wrap(~ panel, ncol = nc) +
    scale_x_continuous(breaks = meses, labels = c("T6", "T12", "T18"), limits = c(5, 19.5)) +
    scale_y_continuous(expand = expansion(mult = c(.08, .25))) +
    scale_colour_manual(values = c(Largo = "#1f4e79", Ancho = "#c55a11"), name = NULL) +
    labs(x = NULL, y = "cm", title = paste0("Seguimiento por planta: ", t, " (", np, " plantas)"),
         caption = paste0("Cada panel es una planta (mono = monocultivo, poli = policultivo desde el trasplante, días después de T6). ",
                          "Largo = 3a hoja desde el centro; ancho = ancho máximo de esa hoja.\n",
                          "Fechas: T6 17 may 2023, T12 1 oct 2023, T18 7 may 2024. Si falta un punto, la planta no se midió en ese tiempo.")) +
    tema
  ggsave(file.path(out_dir, paste0("seguimiento-", gsub("\\+", "-", t), ".png")), p,
         width = 2.1 * nc + 1, height = 2.0 * nr + 1.6, dpi = 250, limitsize = FALSE)
}
cat("Listo:", normalizePath(out_dir), "\n")
