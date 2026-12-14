#  Estabilidad del análisis diferencial con Snakemake

## Grupo

**Grupo MS-AC-JM**

- Marco Antonio Sánchez Villodres (Marco Sanchez)
- Álvaro Cintado Chaves (Alvaro Cintado; alvarocintado19-dev)
- Juan Miranda Castillo (juanmirandacastillo5-ui; Juan Miranda)

## Qué hace este proyecto

Compara tejido tumoral primario (`Primary_Solid_Tumor`) y tejido mamario normal (`Solid_Tissue_Normal`) de la cohorte TCGA-BRCA (20502 genes × 75 muestras: 55 tumorales y 20 normales) con **PyDESeq2**. Repite después el análisis sobre submuestras aleatorias y balanceadas de la cohorte, con 3, 5, 10 y 20 muestras por grupo y 5 semillas por tamaño, para ver cuánto se parece cada resultado al de la cohorte completa (`full`).

## Lenguaje y software

| Función | Software |
|---|---|
| Lenguaje | Python 3.12 |
| Análisis diferencial | PyDESeq2 0.5 |
| Enriquecimiento (GO Biological Process, Reactome) | Enrichr a través de `gseapy` |
| Flujo de trabajo | Snakemake ≥ 9, un entorno Conda por tipo de regla (`workflow/envs/`) |
| Figuras | matplotlib |

Las versiones exactas de cada ejecución se guardan en logs/.

## Ubicación de los datos
Los datos no se suben a GitHub (data/raw/ está en .gitignore). Antes de ejecutar, es necesario que tanto los conteos como los metadatos a utilizar se encuentren en la siguiente localización y con estos nombres específicos:

data/raw/counts.csv.gz   # conteos crudos: genes en filas, 75 muestras en columnas
data/raw/metadata.csv.gz   # columnas site (Primary_Solid_Tumor / Solid_Tissue_Normal) y plate (A12P, A137, A17B)

## Cómo ejecutar el flujo

Ejecutar desde la raíz del proyecto:

```bash
conda env create -p ./.venv -f environment.yml    # entorno mínimo con Snakemake y Graphviz
conda activate ./.venv

snakemake -n                                      # dry-run: qué se va a ejecutar
snakemake                                         # ejecutar (todo el flujo)
snakemake --rulegraph | dot -Tpng > results/rulegraph.png    # grafo de reglas
snakemake --lint                                  # revisar buenas prácticas
```
- El perfil `workflow/profiles/default/config.yaml` activa Conda y usa 4 núcleos.
- La primera ejecución crea los entornos de cada regla y tarda más. La rejilla completa son 21 análisis con DESeq2 (la cohorte completa y 20 submuestras), unos 85 trabajos en total.
- El enriquecimiento necesita **conexión a internet** (Enrichr). La regla tiene `retries: 3` para absorber fallos puntuales de red.
- Para medir bien los tiempos de ejecución (figura de tiempo frente a `n`), cada DESeq2 usa un solo núcleo. Si la máquina tiene menos de 4 núcleos físicos libres, ejecuta con `snakemake --cores 1` para que los trabajos no compitan entre sí.

## Configuración (`config/config.yaml`)

Todos los parámetros están en el config y ningún script contiene rutas ni umbrales fijos.

| Variable | Significado |
|---|---|
| `data.counts`, `data.metadata` | Rutas de los datos de entrada. |
| `design.condition_column`, `design.test`, `design.reference` | Columna de condición, grupo a contrastar y grupo de referencia. |
| `design.covariates` | Covariables del modelo (por defecto, `plate`). |
| `design.plate_strategy` | Qué hacer con la covariable en análisis pequeños: `keep` (siempre se incluye) o `drop_small_n` (se quita si hay menos de `plate_min_n` muestras en el grupo más pequeño). Por defecto, `drop_small_n`. |
| `design.plate_min_n` | Umbral de `n` por grupo de `drop_small_n`. |
| `filter.min_count` | Se conservan los genes con al menos `min_count` lecturas en tantas muestras como tenga el grupo más pequeño **de ese análisis** (se recalcula en cada submuestra). |
| `deseq2.alpha`, `deseq2.lfc_threshold` | Umbrales de significación (padj < alpha) y de cambio (\|log2FC\| > umbral) para los genes DE. |
| `plots.top_n` | Número de genes de las figuras de los más cambiados y del volcano. |
| `subsampling.sizes`, `subsampling.seeds` | Muestras **por grupo** y semillas de las submuestras. |
| `enrichment.libraries` | Nombre corto → librería de Enrichr. |
| `enrichment.subsets` | Análisis sobre los que se hace el enriquecimiento (Enrichr limita las peticiones). |
| `enrichment.top_terms`, `enrichment.alpha` | Términos mostrados en cada figura y umbral de padj. |

### Reglas

| Regla | Script | Qué hace |
|---|---|---|
| `samples` | `samples.py` | Alinea conteos y metadata y escribe la tabla de muestras de la cohorte completa. |
| `subsampling` | `subsampling.py` | Elige `n` tumores y `n` normales al azar con la semilla indicada. |
| `deseq2_fit` | `deseq2_fit.py` | Filtra genes (por análisis), ajusta PyDESeq2 y guarda los resultados. Sirve para `full` y para todas las submuestras. |
| `de_tables` | `de_tables.py` | Genera las tablas de genes significativos y DE, con su dirección (up/down). |
| `plots` | `plots_deseq.py` | Figura de los genes más cambiados, volcano y MA plot. |
| `enrich` | `enrich.py` | Enriquecimiento con comodines `{library}` y `{direction}`. |
| `plot_enrichment` | `plot_enrichment.py` | Figura de cada enriquecimiento. |
| `aggregate_n_de` | `aggregate_n_de.py` | Reúne el número de genes DE de todas las submuestras. |
| `metrics` | `metrics.py` | Compara cada submuestra con `full` (sensibilidad, FDP, Jaccard, Spearman). |
| `plots_metrics` | `plot_metrics.py` | Cada métrica frente a `n`, con media y desviación típica entre semillas. |
| `exectime` | `exectime_plot.py` | Tiempo de ejecución de DESeq2 frente a `n`. |

Los comodines `subset` (`full` o `n{n}_s{seed}`), `library` y `direction` están restringidos en `workflow/rules/common.smk`.

## Resultados

Todo lo que genera el flujo queda en `results/`, `logs/` y `benchmarks/`.

- **Cohorte completa (`full`).** En `results/full/deseq/`: `deseq2_all_results.tsv` (tabla completa), `deseq2_de.tsv` (genes DE), `plot_volcano.png`, `plot_ma.png`, `plot_dispersion.png`, `plot_top10_genes.png` y tablas auxiliares (`deseq2_sig.tsv`, `Up_genes.tsv`, `Down_genes.tsv`, `top_up_genes.tsv`, `top_down_genes.tsv`, `top_ge.txt`).
- **Submuestras.** La tabla de muestras de cada una está en `results/n{n}_s{seed}/samples.tsv` y sus resultados de DESeq2 en `results/n{n}_s{seed}/deseq/`.
- **Enriquecimiento.** En `results/{subset}/enrichment/`, para los análisis de `enrichment.subsets`: `{library}_{direction}.tsv` y `plot_{library}_{direction}.png`.
- **Resumen.** En `results/summary/`: `n_de.tsv`, `metrics.tsv`, `metrics.png`, `exectime.tsv` y `exectime_vs_n.png`.
- **Grafo de reglas.** `results/rulegraph.png`.
- **Tiempos.** `benchmarks/{subset}/deseq2_fit.tsv`.

## Decisiones de análisis

- **Filtro de genes.** Se recalcula en cada análisis; aplicar el de la cohorte completa a una submuestra de `n = 3` sería un error metodológico.
- **Submuestras.** Son balanceadas (`n` tumores y `n` normales), reproducibles con la misma semilla y se generan a partir de las muestras presentes en la matriz de conteos.
- **Placa.** Con `n` pequeño, una placa puede quedarse sin muestras de un grupo. Por defecto se quita la covariable cuando `n` por grupo es menor que `design.plate_min_n` (`drop_small_n`); la justificación está en el informe.
- **Universo del enriquecimiento.** Son todos los genes testados (con `padj` no NA), no solo los DE.
- **Errores.** Si algo falla, el flujo se detiene y el motivo queda en `logs/`.

## Contribuciones

Todos los participantes han contribuido a:
- Las tomas de decisiones mencionadas anteriormente.
- La depuración del código.
- Corrección de errores silenciosos.
- La redacción del informe.

**Marco Antonio Sánchez Villodres (Marco Sanchez)**
-Creación de la regla samples.smk y script samples.py (Bloque A)
-Creación de la regla subsampling.smk y de los sripts de aggregate_n_de.py y de subsampling.py (Bloque C)
-Creación de la regla common.smk, Snakefile y config.yaml.
-Diseño de los envs utilizaods por cada regla.
-Creación del .gitignore.

**Álvaro Cintado Chaves (Alvaro Cintado; alvarocintado19-dev)**
-Creación de las reglas enrichment y plot_enrichment en enrichment.smk y sus correspondientes scripts. Creación del entorno gseapy.yaml (Bloque B)
-Creación de las reglas metrics y plot_metrics en metrics.smk y sus correspondientes scripts (Bloque D)

**Juan Miranda Castillo (juanmirandacastillo5-ui; Juan Miranda)**
- Creación de la estructura del proyecto.
- Redacción del README.md.
- Creación de las 3 reglas de DEseq2 (Bloque A): deseq2_fit, de_tables y plots_deseq. Así como sus scripts y entornos correspondientes.
- Creación de la regla exectime y su script correspondiente, para el análisis del rendimiento (Bloque D).

## Referencias

- Love, M. I., Huber, W. y Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550.
- Mölder, F. et al. (2021). Sustainable data analysis with Snakemake. *F1000Research*, 10, 33.
- Muzellec, B., Teleńczuk, M., Cabeli, V. y Andreux, M. (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics*, 39(9), btad547.
- Schurch, N. J. et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA*, 22(6), 839-851.