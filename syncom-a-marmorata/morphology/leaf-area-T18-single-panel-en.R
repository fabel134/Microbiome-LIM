#!/usr/bin/env Rscript
# =============================================================================
# leaf-area-T18-single-panel-en.R
# Leaf area (length x width, no k) at T18 only, MOCK / PFC / PFCS,
# Monoculture vs Polyculture, English labels, same style as
# leaf-area-T6-T12-single-panel-en.png.
# At T18 each plant has one measurement -> plain linear model
#   log(area) ~ 0 + cell(system x treatment), pooled residual variance.
# Contrasts vs MOCK within each system; BH-FDR over 4 contrasts.
# Caution (dagger): MOCK n = 1 (mono) and n = 2 (poli).
# Usage: Rscript leaf-area-T18-single-panel-en.R <clean-data-with-plant-id-core.csv> <out_dir>
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
input   <- if (length(args) >= 1) args[1] else "clean-data-with-plant-id-core.csv"
out_dir <- if (length(args) >= 2) args[2] else "leaf-area-T18"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

trt_order <- c("MOCK", "PFC", "PFCS"); ref <- "MOCK"; min_n <- 3
tiempos <- c("T18M", "T18P")
t_labels <- c(T18M = "T18\nMonoculture", T18P = "T18\nPolyculture")
pal <- c(MOCK = "gray90", PFC = "#14B291", PFCS = "#2CB5C0")
p_star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))

d <- read.csv(input, check.names = FALSE) %>%
  filter(tiempo %in% tiempos, tratamiento %in% trt_order, !is.na(largo_cm), !is.na(ancho_cm)) %>%
  mutate(area = largo_cm * ancho_cm, y = log(area),
         tratamiento = factor(tratamiento, trt_order), tiempo = factor(tiempo, tiempos),
         celda = factor(paste(tiempo, tratamiento, sep = ":")))
stopifnot(!any(duplicated(d$plant_id)))   # one T18 measurement per plant

fit <- lm(y ~ 0 + celda, data = d)
b <- coef(fit); V <- vcov(fit); dfr <- fit$df.residual; nc <- table(d$celda)
res <- list()
for (t in tiempos) for (tr in setdiff(trt_order, ref)) {
  cr <- paste0("celda", t, ":", ref); ct <- paste0("celda", t, ":", tr)
  cc <- setNames(rep(0, length(b)), names(b)); cc[ct] <- 1; cc[cr] <- -1
  est <- sum(cc * b); se <- sqrt(drop(t(cc) %*% V %*% cc))
  nm <- as.integer(nc[paste0(t, ":", ref)]); ntr <- as.integer(nc[paste0(t, ":", tr)])
  res[[length(res) + 1]] <- tibble(tiempo = t, tratamiento = tr, n_trt = ntr, n_MOCK = nm,
    estimado_log = est, ee = se, gl = dfr, p = 2 * pt(-abs(est / se), dfr),
    veces = exp(est), ic_inf = exp(est - qt(.975, dfr) * se), ic_sup = exp(est + qt(.975, dfr) * se),
    cautela = nm < min_n | ntr < min_n)
}
res <- bind_rows(res) %>% mutate(p_BH = p.adjust(p, "BH"),
                                 star = ifelse(cautela, paste0(p_star(p_BH), "†"), p_star(p_BH)))
write.csv(res, file.path(out_dir, "leaf-area-T18-contrasts-vs-MOCK.csv"), row.names = FALSE)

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
  geom_boxplot(aes(fill = tratamiento), outlier.shape = NA, position = dg, width = .7, colour = "black", linewidth = .4) +
  geom_point(aes(fill = tratamiento, group = tratamiento), shape = 21, colour = "black", stroke = .25, size = 1.8,
             position = position_jitterdodge(jitter.width = .12, dodge.width = .8, seed = 1), show.legend = FALSE) +
  geom_text(data = lab, aes(tiempo, hi * 1.17, label = star, group = tratamiento), position = dg, size = 4, fontface = "bold") +
  geom_text(data = lab, aes(tiempo, hi * 1.09, label = veces_lab, group = tratamiento), position = dg, size = 3.2) +
  geom_text(data = lab, aes(tiempo, -hi * 0.05, label = paste0("n=", n), group = tratamiento), position = dg, size = 3, colour = "grey25") +
  scale_x_discrete(labels = t_labels) +
  scale_y_continuous(expand = expansion(mult = c(.03, .04))) +
  scale_fill_manual(values = pal) +
  labs(y = "Leaf area (cm²)", fill = "Treatment",
       title = "Leaf area at T18 by treatment and cropping system",
       subtitle = "T18: 18 months after inoculation (about 12 months after transplanting to monoculture or polyculture).",
       caption = paste0("Leaf area = length × width of the reference leaf (3rd leaf from the rosette centre). Box = median and quartiles; point = one plant.\n",
         "Above: fold change relative to MOCK and comparison with MOCK in the same system. Linear model log(area) ~ treatment × system\n",
         "(one measurement per plant); FDR-adjusted p (4 contrasts).  *** p<0.001  ** p<0.01  * p<0.05  ns = not significant.\n",
         "† = caution: only 1 (monoculture) and 2 (polyculture) MOCK plants were measured at T18; comparisons with MOCK are not reliable.")) +
  tema
ggsave(file.path(out_dir, "leaf-area-T18-single-panel-en.png"), p, width = 8.5, height = 6.5, dpi = 300)
ggsave(file.path(out_dir, "leaf-area-T18-single-panel-en.pdf"), p, width = 8.5, height = 6.5, device = grDevices::pdf, useDingbats = FALSE)
cat("Plants:", n_distinct(d$plant_id), " measurements:", nrow(d), "\n")
