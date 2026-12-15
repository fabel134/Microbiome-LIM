#!/usr/bin/env Rscript
# =============================================================================
# leaf-area-T12-mono-poli.R
# Leaf area (largo x ancho, no k) at T12 only, Monocultivo vs Policultivo,
# MOCK / PFC / PFCS. One measurement per plant at T12 -> plain linear model
#   log(area) ~ 0 + cell(treatment x system)
# Contrasts: (a) Mono vs Poli within each treatment (FDR over 3);
#            (b) each SynCom vs MOCK within each system (FDR over 4);
#            (c) interaction F test: does the SynCom effect differ by system?
# No measurements are removed (MOCK 293 and 407, T12-only plants, included).
# Usage: Rscript leaf-area-T12-mono-poli.R <clean-data-with-plant-id-core.csv> <out_dir>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id-core.csv"
out_dir <- if (length(args) >= 2) args[2] else "leaf-area-T12"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

trt_order <- c("MOCK", "PFC", "PFCS"); sys_order <- c("Monocultivo", "Policultivo")
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
p_star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))
fmt_p  <- function(p) ifelse(p < .001, "p<0.001", paste0("p=", formatC(p, format = "f", digits = 3)))

d <- read.csv(input, check.names = FALSE) %>%
  filter(tiempo %in% c("T12M", "T12P"), tratamiento %in% trt_order, !is.na(largo_cm), !is.na(ancho_cm)) %>%
  mutate(area = largo_cm * ancho_cm, y = log(area),
         tratamiento = factor(tratamiento, trt_order),
         sistema = factor(ifelse(tiempo == "T12M", "Monocultivo", "Policultivo"), sys_order),
         celda = factor(paste(tratamiento, sistema, sep = ":"),
                        levels = as.vector(outer(trt_order, sys_order, paste, sep = ":"))))
stopifnot(!any(duplicated(d$plant_id)))   # one T12 measurement per plant

fit <- lm(y ~ 0 + celda, data = d)
b <- coef(fit); V <- vcov(fit); dfr <- fit$df.residual
contr <- function(plus, minus) {
  cc <- setNames(rep(0, length(b)), names(b)); cc[paste0("celda", plus)] <- 1; cc[paste0("celda", minus)] <- -1
  est <- sum(cc * b); se <- sqrt(drop(t(cc) %*% V %*% cc))
  tibble(estimado_log = est, ee = se, gl = dfr, p = 2 * pt(-abs(est / se), dfr),
         veces = exp(est), ic_inf = exp(est - qt(.975, dfr) * se), ic_sup = exp(est + qt(.975, dfr) * se))
}
mp <- bind_rows(lapply(trt_order, function(tr)
  contr(paste0(tr, ":Policultivo"), paste0(tr, ":Monocultivo")) %>% mutate(tratamiento = tr, comparacion = "Policultivo / Monocultivo"))) %>%
  mutate(p_BH = p.adjust(p, "BH"), star = p_star(p_BH))
vm <- bind_rows(lapply(sys_order, function(s) bind_rows(lapply(c("PFC", "PFCS"), function(tr)
  contr(paste0(tr, ":", s), paste0("MOCK:", s)) %>% mutate(tratamiento = tr, sistema = s, comparacion = paste(tr, "/ MOCK")))))) %>%
  mutate(p_BH = p.adjust(p, "BH"), star = p_star(p_BH))
# interaction test: treatment x system (additive vs full model)
fit_add <- lm(y ~ tratamiento + sistema, data = d)
fit_int <- lm(y ~ tratamiento * sistema, data = d)
it <- anova(fit_add, fit_int)
desc <- d %>% group_by(tratamiento, sistema) %>%
  summarise(n = n(), media = mean(area), mediana = median(area), media_geometrica = exp(mean(y)),
            min = min(area), max = max(area), plantas = paste(sort(campo_id), collapse = ", "), .groups = "drop")
write.csv(bind_rows(mp, vm) %>% mutate(F_interaccion = it$F[2], p_interaccion = it$`Pr(>F)`[2]),
          file.path(out_dir, "leaf-area-T12-mono-poli-contrasts.csv"), row.names = FALSE)
write.csv(desc, file.path(out_dir, "leaf-area-T12-mono-poli-summary.csv"), row.names = FALSE)

# ---- Figure -------------------------------------------------------------------
hi <- max(d$area); dg <- position_dodge(.8)
xpos <- function(tr, s) match(tr, trt_order) + ifelse(s == "Monocultivo", -.2, .2)
lab_box <- desc %>% left_join(vm %>% mutate(tratamiento = factor(tratamiento, trt_order), sistema = factor(sistema, sys_order)) %>%
                                select(tratamiento, sistema, veces, star), by = c("tratamiento", "sistema")) %>%
  mutate(x = xpos(as.character(tratamiento), as.character(sistema)),
         top = ifelse(tratamiento == "MOCK", "ref", paste0(sprintf("%.2f×", veces), "\n", star)))
brk <- mp %>% mutate(x1 = xpos(tratamiento, "Monocultivo"), x2 = xpos(tratamiento, "Policultivo"),
                     lab = paste0("Poli/Mono = ", sprintf("%.2f×", veces), "\n", fmt_p(p_BH), " ", star))
yb <- hi * 1.10; yv <- hi * 1.33
tema <- theme_bw(base_family = "sans") +
  theme(axis.text.x = element_text(color = "black", size = 12), axis.text.y = element_text(color = "black", size = 12, vjust = 0.5),
        axis.title = element_text(color = "black", size = 12, face = "bold"), axis.title.x.bottom = element_blank(),
        panel.border = element_rect(color = "black", fill = NA),
        panel.grid.major.y = element_blank(), panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank(),
        legend.position = "right", legend.text = element_text(color = "black", size = 12),
        legend.title = element_text(color = "black", size = 12, face = "bold"),
        plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 11),
        plot.caption = element_text(hjust = 0, size = 9, colour = "grey20"))
p <- ggplot(d, aes(tratamiento, area)) +
  geom_boxplot(aes(fill = tratamiento, alpha = sistema, group = interaction(tratamiento, sistema)),
               outlier.shape = NA, position = dg, width = .7, colour = "black", linewidth = .4) +
  geom_point(aes(fill = tratamiento, shape = sistema, group = interaction(tratamiento, sistema)), colour = "black", stroke = .3, size = 2.2,
             position = position_jitterdodge(jitter.width = .12, dodge.width = .8, seed = 1)) +
  geom_segment(data = brk, aes(x = x1, xend = x2, y = yb, yend = yb), inherit.aes = FALSE, linewidth = .5) +
  geom_segment(data = brk, aes(x = x1, xend = x1, y = yb, yend = yb * .97), inherit.aes = FALSE, linewidth = .5) +
  geom_segment(data = brk, aes(x = x2, xend = x2, y = yb, yend = yb * .97), inherit.aes = FALSE, linewidth = .5) +
  geom_text(data = brk, aes(x = (x1 + x2) / 2, y = yb * 1.07, label = lab), inherit.aes = FALSE, size = 3.2, fontface = "bold", lineheight = .9) +
  geom_text(data = lab_box, aes(x, yv, label = top), inherit.aes = FALSE, size = 3, lineheight = .9, colour = "grey15") +
  geom_text(data = lab_box, aes(x, -hi * .05, label = paste0("n=", n)), inherit.aes = FALSE, size = 3, colour = "grey25") +
  annotate("text", x = 0.62, y = yv, label = "vs MOCK\n(mismo sistema)", hjust = 1, size = 2.8, fontface = "italic", colour = "grey30", lineheight = .9) +
  scale_x_discrete(expand = expansion(add = c(1.0, .5))) +
  scale_y_continuous(expand = expansion(mult = c(.03, .03))) +
  scale_fill_manual(values = pal, guide = "none") +
  scale_alpha_manual(values = c(Monocultivo = 1, Policultivo = .4), name = "Sistema") +
  scale_shape_manual(values = c(Monocultivo = 21, Policultivo = 24), name = "Sistema") +
  guides(alpha = guide_legend(override.aes = list(fill = "#14B291")), shape = guide_legend(override.aes = list(fill = "#14B291"))) +
  labs(y = "Área foliar (cm²)",
       title = "Área foliar en T12: monocultivo vs policultivo",
       subtitle = sprintf("¿El efecto de las SynComs cambia según el sistema? Interacción tratamiento × sistema: F(%d, %d) = %.2f, p = %s",
                          it$Df[2], it$Res.Df[2], it$F[2], formatC(it$`Pr(>F)`[2], format = "f", digits = 3)),
       caption = paste0("Área foliar = largo × ancho de la hoja de referencia. Caja = mediana y cuartiles; punto = una planta (una medición por planta en T12).\n",
         "Corchetes: policultivo vs monocultivo dentro de cada tratamiento (veces, p ajustado por FDR, 3 pruebas). Arriba: veces el área de MOCK en el mismo sistema (FDR, 4 pruebas).\n",
         "Modelo lineal log(área) ~ tratamiento × sistema. MOCK policultivo incluye las plantas 293 y 407 (medidas solo en T12).  *** p<0.001  ** p<0.01  * p<0.05  ns = no significativo.")) +
  tema
ggsave(file.path(out_dir, "leaf-area-T12-mono-poli.png"), p, width = 11, height = 7, dpi = 300)
cat("Listo:", normalizePath(out_dir), "\n")
