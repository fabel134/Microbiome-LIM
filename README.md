# Microbiome-LIM

Scripts de los análisis bioinformáticos del Laboratorio de Interacciones Microbianas (LIM):
microbioma de agave con mVOCs y SynComs, amplicones 16S/ITS de San Juan Raya y metagenómica.

Este repositorio contiene **solo código**. Los datos crudos y los resultados están en los
servidores del grupo; cada carpeta indica qué archivos necesita y dónde poner su ruta.

## Contenido

| Carpeta | Qué contiene | Estado |
|---|---|---|
| [`syncom-a-marmorata/`](syncom-a-marmorata/) | Scripts del artículo de SynComs en *A. marmorata*: PERMANOVA, diversidad, morfología | **Reproducible**: ambiente conda, rutas configurables, `run-all.sh` |
| [`Rscripts/amp_net/`](Rscripts/amp_net/) | Flujo de amplicones 16S/ITS (pasos 0–7): parseo, tablas de OTU, barras, diversidad, enriquecimiento, redes | Rutas fijas con `setwd()`; ver "Pendientes" |
| [`Rscripts/`](Rscripts/) | Análisis de metagenomas (taxonomía, diversidad, redes, caracterización) | Rutas fijas con `setwd()` |
| [`scripts_metagenomics/`](scripts_metagenomics/) | Flujo de metagenómica (filtrado, trimming, ensamblaje, binning, asignación taxonómica), una versión por servidor: `mazorka` (PBS), `betterlab`, `alnitak` | Funcional en cada servidor |
| [`backup_BT/`](backup_BT/) | Respaldo mixto: 8 scripts idénticos a `scripts_metagenomics/betterlab/` y `Rscripts/`, más scripts que solo están aquí (`pipelines/`, `kell-neo/`, `statics/`) y datos | Por reorganizar (ver "Pendientes") |
| [`LabRot/`](LabRot/) | Diapositivas y scripts de la rotación | Histórico |

## Reproducir el artículo de SynComs

Ver [`syncom-a-marmorata/README.md`](syncom-a-marmorata/README.md). En resumen:

```bash
cd syncom-a-marmorata
conda env create -f environment.yml && conda activate syncom-a-marmorata
cp paths.example.env paths.env     # editar con las rutas reales
set -a; source paths.env; set +a
bash run-all.sh all
```

## Pendientes para mejorar la reproducibilidad

1. **Quitar rutas fijas** (`setwd("~/abel/...")`, rutas de iCloud y de otros usuarios) en
   `Rscripts/` y `Rscripts/amp_net/`, usando el mismo esquema de `paths.env`.
2. **Reorganizar `backup_BT/`:** 8 de sus scripts son copias idénticas de
   `scripts_metagenomics/betterlab/` y `Rscripts/` y se pueden quitar; los que solo
   existen ahí (`pipelines/`, `kell-neo/`, `statics/scripts_Irving/`) deberían moverse a
   su carpeta definitiva. Dentro de `backup_BT/` además `networks/` y
   `R-analisis/networks/` están repetidos. Git conserva el historial de lo que se quite.
3. **Datos en el repositorio:** `backup_BT/` incluye tablas, reportes de Kraken y un `.RDS`;
   los datos deberían vivir en el servidor y documentarse aquí, no versionarse.
4. **Disponibilidad de datos para la revista:** depositar las lecturas en SRA/ENA y las
   tablas procesadas y de morfología en Zenodo o Dryad, y citar aquí los identificadores.
5. **Versión archivada del código:** al aceptar el artículo, crear un *release* y
   archivarlo en Zenodo para obtener un DOI.
