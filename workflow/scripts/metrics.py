import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# Guardando prints y mensajes en el log (el fichero debe seguir abierto hasta el final)
sys.stdout = sys.stderr = open(snakemake.log[0], "w")


def subset_of(path: str) -> str:
    """'results/n5_s3/deseq/...' -> 'n5_s3'; 'results/full/deseq/...' -> 'full'."""
    return re.search(r"results/([^/]+)/deseq/", str(path)).group(1)


# Tablas por analisis: DE (F y S) y resultados completos (genes evaluados)
de_paths = {subset_of(p): str(p) for p in snakemake.input.de}
tested_paths = {subset_of(p): str(p) for p in snakemake.input.tested}
assert set(de_paths) == set(tested_paths), "Faltan tablas DE o de resultados completos"

# F = genes DE de la cohorte completa (referencia)
F = set(pd.read_csv(de_paths["full"], sep="\t")["gene_id"].astype(str))
print(f"|F| = {len(F)} genes DE en full")


def tested_lfc(path: str) -> pd.Series:
    """log2FC de los genes evaluados (padj no NA), indexado por gene_id."""
    df = pd.read_csv(path, sep="\t", usecols=["gene_id", "log2FoldChange", "padj"])
    df = df[df["padj"].notna() & df["log2FoldChange"].notna()]
    return pd.Series(df["log2FoldChange"].to_numpy(), index=df["gene_id"].astype(str).to_numpy())


full_lfc = tested_lfc(tested_paths["full"])

rows = []
for subset in de_paths:
    match = re.fullmatch(r"n(\d+)_s(\d+)", subset)
    if match is None:  # full: es la referencia, no una submuestra
        continue
    n, seed = int(match.group(1)), int(match.group(2))

    S = set(pd.read_csv(de_paths[subset], sep="\t")["gene_id"].astype(str))
    n_de = len(S)
    inter_size = len(S & F)
    union_size = len(S | F)

    sensitivity = inter_size / len(F) if len(F) > 0 else np.nan
    fdp = (n_de - inter_size) / n_de if n_de > 0 else np.nan  # NA si S esta vacio
    jaccard = inter_size / union_size if union_size > 0 else np.nan

    # Spearman de log2FC en los genes evaluados en ambos analisis
    sub_lfc = tested_lfc(tested_paths[subset])
    common = sub_lfc.index.intersection(full_lfc.index)
    if len(common) >= 2:
        rho, _ = spearmanr(sub_lfc.loc[common], full_lfc.loc[common])
        spearman_lfc = float(rho)
    else:
        spearman_lfc = np.nan
    print(f"{subset}: n_de={n_de}, genes comunes evaluados={len(common)}")

    rows.append(
        {
            "n": n,
            "seed": seed,
            "n_de": n_de,
            "sensitivity": sensitivity,
            "fdp": fdp,
            "jaccard": jaccard,
            "spearman_lfc": spearman_lfc,
        }
    )

metrics_df = pd.DataFrame(
    rows,
    columns=["n", "seed", "n_de", "sensitivity", "fdp", "jaccard", "spearman_lfc"],
).sort_values(["n", "seed"])

# Tabla de resultados en el path del output de la regla
metrics_df.to_csv(snakemake.output[0], sep="\t", index=False)
print(f"Guardadas {len(metrics_df)} filas de métricas")
