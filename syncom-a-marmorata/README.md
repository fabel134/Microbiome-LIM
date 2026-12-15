# SynComs en *Agave marmorata* — scripts del artículo

Scripts que producen las tablas y figuras del artículo sobre comunidades sintéticas
(SynComs) en *Agave marmorata* (enviado a *Philosophical Transactions of the Royal Society B*).

Tratamientos del artículo: **MOCK, PFC y PFCS**. EV y CAMP se excluyen de los análisis
de microbioma antes de rarefaccionar; en morfología aparecen solo en las figuras de
seguimiento por planta (`plant-trajectories.R`).

## Estructura

```
syncom-a-marmorata/
├── README.md                 este archivo
├── environment.yml           ambiente conda (R 4.5 + paquetes)
├── sessionInfo-permanova.txt versiones exactas de la corrida de PERMANOVA
├── paths.example.env         plantilla de rutas → copiar a paths.env
├── run-all.sh                corre todo en orden
├── microbiome/
│   ├── PERMANOVA_16S_ITS_soil_sampling.R      PERMANOVA global y por muestreo (16S, ITS)
│   ├── permanova-by-compartment-and-time.R    PERMANOVA por compartimento y por tiempo
│   └── diversity-extended/                    diversidad alfa/beta, NMDS (ver su README)
└── morphology/                                tamaño de hoja y crecimiento
```

## Cómo reproducir los resultados

**1. Clonar el repositorio** (en el servidor donde están los datos):

```bash
git clone https://github.com/fabel134/Microbiome-LIM.git
cd Microbiome-LIM/syncom-a-marmorata
```

**2. Crear el ambiente conda** (solo la primera vez):

```bash
conda env create -f environment.yml
conda activate syncom-a-marmorata
```

**3. Indicar dónde están los datos.** Los datos no están en el repositorio.

```bash
cp paths.example.env paths.env
nano paths.env                       # escribe tus rutas reales
set -a; source paths.env; set +a     # carga las rutas en esta terminal
```

**4. Correr**, de preferencia dentro de `screen` o `tmux` y después de revisar la carga
del servidor (`htop`, `free -h`):

```bash
screen -S syncom
bash run-all.sh morphology    # minutos
bash run-all.sh microbiome    # más largo: 1000 permutaciones por prueba
```

Todo se escribe en `$SYNCOM_RESULTS_DIR`, una subcarpeta por análisis. Cada corrida guarda
un log (`run-all-<fecha>.log`) con el commit usado y un `sessionInfo-run-all.txt`.

En RStudio: `readRenviron("syncom-a-marmorata/paths.env")` y después `source()` del script.

## Datos de entrada

| Variable | Archivos | Origen |
|---|---|---|
| `SYNCOM_16S_DIR` | `otu.table.abel.txt`, `metadata.table.abel.txt`, `taxa.table.abel.rdp.txt` | `Rscripts/amp_net/` (pasos 0–2) |
| `SYNCOM_ITS_DIR` | `otu.table.abel.txt`, `metadata.table.abel.txt`, `taxa.table.abel.uniteall.txt` | `Rscripts/amp_net/` (pasos 0–2) |
| `SYNCOM_MORPHOLOGY_XLSX` | `mediciones-verificadas.xlsx` | mediciones de campo verificadas contra las hojas de campo |
| `SYNCOM_FIELD_NOTEBOOK_XLSX` | `Auge-Mezcalero-2022al2023.xlsx` | bitácora (fechas de cada muestreo) |

## Qué script produce qué

### Morfología (`bash run-all.sh morphology`)

| Paso | Script | Salida principal |
|---|---|---|
| 1 | `growth-rate-leaf-area.R` | datos limpios con ID de planta, tasas por planta, modelo mixto, tasa T0→T6 |
| 2 | `leaf-area-figures.R`, `leaf-area-T6-T12-single-panel(-en).R`, `leaf-area-T6-T12-violin.R`, `leaf-area-T12-mono-poli.R`, `leaf-area-T18-single-panel-en.R` | área foliar (largo × ancho, sin k) y contrastes vs MOCK |
| 3 | `figures-by-system(-no-T18).R` | monocultivo vs policultivo |
| 4 | `growth-per-month-*.R` | crecimiento en cm/mes |
| 5 | `time-random-effect-comparison.R` | respuesta al revisor (tiempo como efecto aleatorio) |
| 5 | `plant-trajectories.R` | seguimiento por planta, 6 tratamientos |
| 5 | `sensitivity-remove-negatives.R` | **exploratorio**, no para el texto principal |

### Microbioma (`bash run-all.sh microbiome`)

| Script | Salida principal |
|---|---|
| `PERMANOVA_16S_ITS_soil_sampling.R` | `PERMANOVA_all_results.tsv`, `PERMDISP_all_results.tsv`, `PERMANOVA_soil_pairwise_all_results.tsv` |
| `permanova-by-compartment-and-time.R` | PERMANOVA/PERMDISP por compartimento y tiempo, formato vegan |
| `diversity-extended/5.-DiversityAnalysis-T12-ITS-16S-extended.R` | Shannon, riqueza, NMDS, `figure_index.tsv` |
| `diversity-extended/check-figure-files.R` | revisa que los PDF/SVG no estén dañados |
| `diversity-extended/select-significant-figures.R` | copia las figuras con paneles significativos (BH) |

## Semillas y parámetros fijos

| Análisis | Permutaciones | Semilla |
|---|---|---|
| PERMANOVA / PERMDISP (los dos scripts de `microbiome/`) | 9999 | `23171341` |
| `diversity-extended` (pruebas) | 1000 | `173612`, fijada antes de cada prueba |
| `diversity-extended` (rarefacción a la profundidad mínima) | — | `23171341` |
| Bootstrap de tasas por grupo (morfología) | 5000 réplicas | `173612` |

## Pendientes conocidos

- **Distancia de Bray-Curtis no comparable entre análisis:** `diversity-extended` usa
  `binary = TRUE` (como el script original), mientras que los PERMANOVA usan
  `binary = FALSE`. Hay que decidir una y usarla en ambos antes de reportar.
- `data_name = "abel"` aparece en los nombres de las tablas de entrada; conviene
  renombrar los archivos con el nombre del proyecto (sin nombres de personas).
