import sys

import numpy as np
import pandas as pd

# Todo lo que se imprima va al log de la regla
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold
top_n = snakemake.params.top_n

# gene_id es una columna (no el indice); la tabla llega ordenada por padj
results = pd.read_csv(snakemake.input.results, sep="\t")
results = results.sort_values("padj", na_position="last")

# Subconjuntos relevantes
sig_df = results[results["padj"].notna() & (results["padj"] < alpha)]
de_df = sig_df[sig_df["log2FoldChange"].abs() > lfc_threshold].copy()

# Direccion del cambio: la usa el enriquecimiento (columna "direction")
de_df["direction"] = np.where(de_df["log2FoldChange"] > 0, "up", "down")
up_df = de_df[de_df["direction"] == "up"]
down_df = de_df[de_df["direction"] == "down"]

# Genes mas significativos (ya ordenados por padj)
top_up = up_df.head(top_n)
top_down = down_df.head(top_n)

# Columna que indica si el gen esta entre los top_n up/down
de_df["top_label"] = "other"
de_df.loc[de_df["gene_id"].isin(top_up["gene_id"]), "top_label"] = "top_up"
de_df.loc[de_df["gene_id"].isin(top_down["gene_id"]), "top_label"] = "top_down"

sig_df.to_csv(snakemake.output.sig, sep="\t", index=False)
de_df.to_csv(snakemake.output.de, sep="\t", index=False)
up_df.to_csv(snakemake.output.up, sep="\t", index=False)
down_df.to_csv(snakemake.output.down, sep="\t", index=False)
top_up.to_csv(snakemake.output.top_up, sep="\t", index=False)
top_down.to_csv(snakemake.output.top_down, sep="\t", index=False)

# Gen DE mas significativo
if len(de_df) > 0:
    top_gene = de_df.iloc[0]
    msg = (
        f"Gen cuya variacion de la expresion es mas significativa: {top_gene['gene_id']} "
        f"que presenta un log2FoldChange = {top_gene['log2FoldChange']} "
        f"y un padj = {top_gene['padj']}"
    )
else:
    msg = "No hay genes diferencialmente expresados con los umbrales actuales."
with open(snakemake.output.top_gene, "w") as fh:
    fh.write(msg + "\n")

print(f"genes testados con padj: {results['padj'].notna().sum()}")
print(f"significativos (padj < {alpha}): {len(sig_df)}")
print(f"DE (|log2FC| > {lfc_threshold}): {len(de_df)} (up={len(up_df)}, down={len(down_df)})")