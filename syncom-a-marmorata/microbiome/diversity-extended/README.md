# Diversidad alfa y beta ampliada — SynComs en *Agave marmorata*

Esta carpeta contiene tres scripts que sustituyen el uso interactivo de `5.-DiversityAnalysis-T12-ITS-16S.R`. El original se conserva sin cambios.

| Archivo | Contenido |
|---|---|
| `config-diversity-extended.R` | **Todos** los parámetros editables (rutas, filtros, rarefacción, NMDS, permutaciones, paletas, tema) |
| `functions-diversity-extended.R` | Funciones: carga, revisión de metadatos, pruebas, ordenaciones y figuras |
| `5.-DiversityAnalysis-T12-ITS-16S-extended.R` | Script principal: corre 16S e ITS2 por separado |

## Cómo ejecutarlo

```bash
cd syncom-a-marmorata                      # dentro de tu copia del repositorio
set -a; source paths.env; set +a           # rutas de entrada y salida (ver ../README.md)
screen -S diversidad                       # o tmux; la corrida completa tarda varios minutos por amplicón
conda activate syncom-a-marmorata          # ambiente creado con environment.yml
Rscript microbiome/diversity-extended/5.-DiversityAnalysis-T12-ITS-16S-extended.R
```

También se puede correr en RStudio: primero `readRenviron("syncom-a-marmorata/paths.env")` y luego `source("syncom-a-marmorata/microbiome/diversity-extended/5.-DiversityAnalysis-T12-ITS-16S-extended.R")`. El script es de un solo núcleo y usa poca memoria. Antes de lanzarlo, revisa la carga del nodo con `htop` y `free -h`.

**Tiempo esperado.** Lo probé con datos sintéticos de la misma estructura: unas 185 muestras por amplicón, 5 compartimentos, 5 tratamientos y 3 muestreos. Con 199 permutaciones y 3 arranques de diagnóstico, tardó unos 8 min por amplicón en un portátil. Con los valores por defecto (1000 permutaciones, 20 arranques) espera varias veces más; para una prueba rápida baja `cfg$perm_n` y `cfg$nmds_check_tries`.

Cada ejecución crea `$SYNCOM_RESULTS_DIR/diversity-extended/run-NNN/`, con NNN incremental, así que **nunca sobrescribe** una corrida anterior.

```
run-NNN/
├── figure_index.tsv            índice de TODAS las figuras (ver abajo)
├── figures/<amplicón>/
│   ├── original/               figuras del script original, corregidas (PDF + SVG)
│   ├── alpha/                  Shannon y riqueza por diseño
│   ├── nmds-same-ordination/   la MISMA ordenación de referencia, coloreada por paneles
│   └── nmds-new-ordination/    una ordenación NUEVA calculada para cada panel
├── stats/<amplicón>/           tablas TSV (ver abajo)
├── rds/<amplicón>_diversity_objects.rds
├── logs/  run_log.txt, run_parameters.tsv, skipped_comparisons.tsv, sessionInfo.txt
└── scripts/                    copia exacta de los scripts usados en esa corrida
```

## Qué se corrigió del script original y por qué

| # | Problema en el original | Efecto | Corrección |
|---|---|---|---|
| 1 | `alpha[met$ID_seq_16s, ]` y el `cbind` usaban siempre la columna de 16S | ITS no corría sin editar a mano | `cfg$id_column` por amplicón |
| 2 | `ggsave("ITS_sampling.shannon.pdf")` con nombre fijo | Con 16S se guardaba como `ITS_…` | El prefijo sale del amplicón |
| 3 | `pdf(paste(amplicon, "article_02_", file = …))` | Nombres con espacios (`16S article_02_ sampling-richness.pdf`) | Nombres sin espacios |
| 4 | En distancia al centroide, `kruskal.test(~site)` seguido de `dunnTest(~treatment)` | El Dunn de *site* probaba en realidad *treatment* | Cada Dunn usa su variable |
| 5 | Barras de distancia con `fill = c(4 colores)` fijo | Error con 3 muestreos (16S sin T0) | Colores según los niveles presentes |
| 6 | Paletas NMDS sin nombre | El color cambiaba según los niveles presentes; con 3 tratamientos PFC salía rosa en el NMDS y verde en las cajas | Paleta con nombre fija por conjunto de datos. Con 5 tratamientos reproduce la asignación original: MOCK #000000, EV #EB73B3, PFC #21B087, PFCS #2CB5C0, CAMP #F64971 |
| 7 | `scale_fill_manual` solo tenía MOCK/PFC/PFCS | EV y CAMP habrían quedado sin color | EV = #EB73B3 y CAMP = #F64971, tomados de la paleta NMDS original |
| 8 | `base = "silva"` también para ITS | `taxa.table.abel.silva.txt` no existe en ITS; además la tabla de taxonomía no se usa en diversidad | Ya no se carga |
| 9 | `geom_jitter()` con desplazamiento vertical por defecto | Los puntos se movían ligeramente en el eje y | `height = 0` y semilla fija |
| 10 | Interacciones de `adonis2` (`sampling*compartment*treatment`) ajustadas sin revisar el diseño | Modelos con celdas vacías o sin réplica | Se ajustan solo si todas las celdas tienen n ≥ 2; si no, se registra el motivo |
| 11 | Un solo `set.seed(173612)` antes de todas las PERMANOVA | Cada p dependía del orden de ejecución | La semilla se fija antes de **cada** prueba |
| 12 | Librerías cargadas sin usarse (labdsv, MASS, Rmisc, phyloseq, tidyr, gridExtra, dplyr, stringr) | Dependencias innecesarias | Solo vegan, permute, ggplot2 y FSA (`summarySE` se reemplazó por R base) |

Sin cambios: rarefacción (`rarefy` para riqueza esperada y `rrarefy` con semilla 23171341 para Shannon), profundidad mínima, transformación (% → log10(x+1) → sqrt), Bray-Curtis con `binary = TRUE`, `monoMDS()` por defecto, 1000 permutaciones, tema, tipografías y orden de categorías (`pc`). Único ajuste en `tema`: `size` → `linewidth` en `element_rect` (renombre de ggplot2; el resultado visual es idéntico).

## Decisiones que necesitan tu confirmación (no cambié el comportamiento)

1. **La profundidad de rarefacción cambia al añadir EV y CAMP.** El criterio original es `min(colSums(otu))` de las muestras incluidas. Si alguna muestra EV/CAMP tiene menos lecturas, toda la tabla se rarifica más bajo y **todos** los valores cambian respecto a corridas previas. El log reporta ambas profundidades (con y sin EV/CAMP), y `stats/<amp>/sequencing_depth.tsv` indica qué muestra fija el mínimo. Si prefieres conservar la profundidad de MOCK/PFC/PFCS, pon `cfg$rarefy_depth <- <entero>`.
2. **`binary = TRUE` anula la transformación.** Con presencia/ausencia, la abundancia relativa, `log10` y `sqrt` no cambian nada: la distancia es Sørensen sobre la tabla rarificada. Tu script de PERMANOVA usa `binary = FALSE` (Bray-Curtis por abundancia), así que los dos análisis no son comparables. Lo mantuve en `TRUE` por ser el original. Decide cuál reportar y unifica (`cfg$bray_binary`).
3. **`monoMDS()` con un único arranque.** El arranque es `cmdscale` y puede quedar en un óptimo local. Lo conservé, pero cada ordenación se compara con `metaMDS` de 20 arranques (solo diagnóstico, no cambia las figuras). En `nmds_ordinations.tsv`, la columna `flag` marca "posible óptimo local" y stress > 0.2.
4. **El suelo lleva `treatment = MOCK` en los metadatos.** Por eso se excluye de las comparaciones *de* tratamiento (`cfg$soil_in_treatment_tests = FALSE`). Sí aparece cuando se comparan compartimentos o regiones.
5. **No hay identificador de planta.** Algunas muestras de compartimentos distintos vienen de la misma planta. Sin un ID, el script no puede modelar esa dependencia y marca las pruebas como "dependencia desconocida". Revisa `stats/<amp>/plant_id_check.tsv`: si `replica`, junto con treatment, sampling y site, identifica plantas que abarcan varios compartimentos, activa `cfg$plant_id_columns <- c("treatment", "sampling", "site", "replica")`. Las muestras de suelo quedan sin ID de planta (NA). Con eso se aplican tres reglas:
   - Si el factor varía dentro de la planta (compartimento), se usa t pareada o Wilcoxon con signo (2 grupos) y Friedman (≥ 3). En PERMANOVA y PERMDISP las permutaciones quedan restringidas dentro de la planta (`how(blocks = planta)`).
   - Si el factor es constante dentro de la planta y hay varias muestras por planta en un grupo (pseudorreplicación), se permutan plantas completas cuando el diseño está balanceado. Si no lo está, se marca, o se promedia por planta con `cfg$pseudorep_action = "plant_mean"`.
   - Si faltan bloques completos, la prueba vuelve a ser independiente y se anota que la dependencia **no** se modeló.
6. **`gsub("X", "", colnames(otu))`** quita todas las X, no solo el prefijo que agrega R. Se conserva, pero `id_matching.tsv` avisa si algún ID contiene X (`cfg$strip_x = "leading"` lo corrige).

## Qué se analiza

Las variables son `compartment`, `treatment`, `sampling`, `site` y `region`. Con base en `cfg$region_map`, `region` es una categoría añadida: *aerial* = leaf.endosphere + phyllosphere, *belowground* = soil + rhizosphere + root.endosphere. Nunca se suman abundancias de muestras distintas, y cada muestra conserva su compartimento (forma del punto en el NMDS, eje x en los gráficos alfa).

Un **diseño** combina una *variable comparada* (eje x / color) con 0 a 3 *variables de panel* que definen subconjuntos (por ejemplo, tratamientos dentro de cada compartimento × muestreo). Se generan todas las combinaciones válidas, más pares de compartimentos (dentro de cada región y aéreo vs inferior). Cada figura indica en el título qué se compara y qué define el panel.

El script evita duplicados y combinaciones imposibles de forma automática:

- Si un panel tiene un solo nivel de la variable comparada (anidada o confundida, p. ej. `site` dentro de `sampling`), se omite y se registra.
- Si dos diseños producen exactamente las mismas particiones de muestras (p. ej. `site` en alias 1:1 con `sampling`), solo se grafica el primero. Las pruebas se reutilizan y llevan `duplicate_of`.
- Si una "ordenación nueva" tiene las mismas muestras que la de referencia, no se repite.

### Estadística alfa (por panel, con las muestras de ese panel)

- **2 grupos.** Primero se evalúa la normalidad con Shapiro-Wilk por grupo. Si ambos grupos son normales, se revisa la varianza con Levene centrado en la mediana: varianzas iguales → *t* de Student; distintas → *t* de Welch. Si algún grupo no es normal → Wilcoxon-Mann-Whitney.
- **≥ 3 grupos.** Kruskal-Wallis y Dunn con BH, como en el original.
- **Grupos con n < `cfg$min_n_group` (3).** Se grafican pero se excluyen de la prueba; el panel lo indica.
- **Anotación de cada panel.** Muestra la prueba, el estadístico, los gl, la p y el n por grupo, aunque no sea significativa.

### Beta (por panel)

- PERMANOVA (`adonis2`, un factor) sobre la submatriz de distancias del panel, con pseudo-F, R², p, número real de permutaciones y n.
- PERMDISP (`betadisper` + `permutest`) cuando todos los grupos tienen n ≥ 2.
- PERMANOVA y PERMDISP por pares, con BH, cuando hay ≥ 3 grupos.
- El stress y la convergencia de `monoMDS` (`icause`) se muestran en la figura y se guardan en `nmds_ordinations.tsv`.

### Modelos globales (`permanova_global_models.tsv`)

Incluye los modelos `adonis2` del script original, solo si el diseño lo permite. También incluye un modelo aditivo marginal (`by = "margin"`) sin los factores anidados o en alias; por ejemplo, si `site` está en alias con `sampling`, se conserva `sampling`.

### Comparaciones múltiples (se conservan las p originales; nada se filtra)

- `p_adj_within_panel`: BH entre las comparaciones por pares de un mismo panel.
- `p_adj_BH_figure`: BH entre los paneles de una misma figura (diseño × índice).
- `p_adj_BH_all`: BH entre todas las pruebas únicas del amplicón (por índice en alfa; todas las PERMANOVA o PERMDISP de panel en beta). Los duplicados heredan el valor de la prueba original.

## Tablas principales (`stats/<amplicón>/`)

| Archivo | Contenido |
|---|---|
| `alpha_by_sample.tsv` | Riqueza, Shannon, profundidad y metadatos por muestra |
| `alpha_tests.tsv`, `alpha_pairwise.tsv`, `alpha_group_summary.tsv` | Pruebas por panel, comparaciones por pares y descriptivos por grupo |
| `permanova_panels.tsv`, `permanova_pairwise.tsv` | PERMANOVA por panel y por pares |
| `permdisp_panels.tsv`, `permdisp_pairwise.tsv` | PERMDISP por panel y por pares |
| `permanova_global_models.tsv`, `original_tests.tsv` | Modelos globales y pruebas del script original |
| `nmds_ordinations.tsv`, `nmds_coordinates.tsv`, `nmds_panel_to_ordination.tsv` | Ordenaciones (stress, convergencia, diagnóstico), coordenadas y qué panel usa cuál |
| `panels.tsv`, `designs.tsv` | Muestras de cada panel; estado de cada diseño |
| `metadata_*.tsv`, `id_matching.tsv`, `filter_report.tsv`, `sequencing_depth.tsv`, `plant_id_check.tsv` | Revisión de diseño y datos |

`figure_index.tsv` vincula cada archivo de figura con su amplicón, tipo, índice, diseño, variable comparada, variables de panel, IDs de panel (ver `panels.tsv` para las muestras), n, filtros, prueba y ordenación. `logs/skipped_comparisons.tsv` explica todo lo que no se pudo ejecutar.
