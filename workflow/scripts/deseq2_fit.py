import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Todo lo que se imprima va al log de la regla
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

# Entradas / salidas / parametros (nada fijo en el script)
counts_path = snakemake.input.counts
samples_path = snakemake.input.samples
results_path = snakemake.output.results
dispersion_path = snakemake.output.dispersion
design_cfg = snakemake.params.design
condition_column = design_cfg["condition_column"]
condition_test = design_cfg["test"]
condition_ref = design_cfg["reference"]
covariates = list(design_cfg["covariates"])
min_count = snakemake.params.min_count
alpha = snakemake.params.alpha

print("[1/4] Leyendo conteos y tabla de muestras...")
counts_df = pd.read_csv(counts_path, index_col=0)
samples = pd.read_csv(samples_path, sep="\t", index_col=0)

# Un TSV no conserva las categorias: se vuelven a definir aqui
for cov in covariates:
    samples[cov] = samples[cov].astype("category")
samples[condition_column] = pd.Categorical(
    samples[condition_column],
    categories=[condition_ref, condition_test],
    ordered=False,
)

# Estrategia para la covariable (placa) segun el tamano del grupo mas pequeno de ESTE analisis
n_group = int(samples[condition_column].value_counts().min())
strategy = design_cfg["plate_strategy"]
if strategy == "keep":
    pass
elif strategy == "drop_small_n":
    if n_group < design_cfg["plate_min_n"]:
        print(f"n por grupo = {n_group} < plate_min_n = {design_cfg['plate_min_n']}: se quitan las covariables {covariates}")
        covariates = []
else:
    raise ValueError(f"plate_strategy desconocida: {strategy!r} (usar 'keep' o 'drop_small_n')")

for cov in covariates:
    samples[cov] = samples[cov].astype("category")

# Quedarse solo con las muestras de samples.tsv (full o submuestra), en su orden
counts_df = counts_df.loc[:, samples.index]
assert list(counts_df.columns) == list(samples.index)
print(f"Matriz de conteos: {counts_df.shape[0]} genes x {counts_df.shape[1]} muestras")

print("[2/4] Filtrando genes de baja cuenta...")
# Filtro recalculado para este analisis: >= min_count lecturas en tantas
# muestras como tenga el grupo mas pequeno
min_samples = n_group
assert min_samples > 0, f"Algun grupo de '{condition_column}' no tiene muestras"
keep = (counts_df >= min_count).sum(axis=1) >= min_samples
counts_df_filtered = counts_df.loc[keep, :]
counts_df_dds = counts_df_filtered.T
print(f"min_count={min_count}, min_samples={min_samples}")
print(f"Genes antes del filtro: {counts_df.shape[0]}; despues: {counts_df_filtered.shape[0]}")

design = "~ " + " + ".join([condition_column] + covariates)
print(f"Diseno: {design}")

print("[3/4] Ajustando DESeq2 y guardando grafica de dispersion...")
dds = DeseqDataSet(counts=counts_df_dds, metadata=samples, design=design, n_cpus=snakemake.threads)
dds.deseq2()
# La grafica se queda en esta regla: necesita el objeto dds, que no se guarda
dds.plot_dispersions(save_path=dispersion_path)
plt.close("all")

print("[4/4] Calculando el contraste y guardando resultados...")
stats = DeseqStats(dds, contrast=[condition_column, condition_test, condition_ref], alpha=alpha, n_cpus=snakemake.threads)
stats.summary()
results = stats.results_df.copy()

# gene_id como primera columna (sin indice): asi lo leen las demas reglas
# (usecols=["gene_id"] / index_col="gene_id")
results = results.sort_values("padj", na_position="last")
results = results.rename_axis("gene_id").reset_index()
results.to_csv(results_path, sep="\t", index=False)
print(f"Escrito {results_path}: {results.shape[0]} genes")