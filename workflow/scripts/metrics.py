import sys
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

#Guardando prints y mensajes en el log
with open(snakemake.log[0], "w") as f:
    sys.stdout = sys.stderr = f

#Funcion para extraer los genes
def extract_gene_set(df: pd.DataFrame) -> set:
    if df.empty:
        return set()
    if "gene" in df.columns:
        return set(df["gene"].dropna().astype(str))
    # Si el identificador de gen está en el índice
    idx_non_null = df.index.dropna()
    if len(idx_non_null) > 0 and df.index.name != "":
        return set(idx_non_null.astype(str))
    return set(df.iloc[:, 0].dropna().astype(str))

#Funcion para extraer el lfc
def extract_lfc_series(df: pd.DataFrame) -> pd.Series:
    lfc_cols = ["log2FoldChange", "log2fc", "log2_fc", "lfc"]
    lfc_col = next((c for c in lfc_cols if c in df.columns), None)
    if lfc_col is None or df.empty:
        return pd.Series(dtype=float)

    if "gene" in df.columns:
        s = df.set_index(df["gene"].astype(str))[lfc_col]
    else:
        s = df[lfc_col].copy()
        s.index = s.index.astype(str)

    s = pd.to_numeric(s, errors="coerce").dropna()
    return s[~s.index.duplicated(keep="first")]


full_df = pd.read_csv("results/full/deseq/deseq2_de.tsv", sep="\t")
F = extract_gene_set(full_df)
full_lfc = extract_lfc_series(full_df)

rows = []
for path in snakemake.input:
    match = re.search(r"n(\d+)_s(\d+)", path.as_posix())
    if not match:
            full_df = pd.read_csv("results/full/deseq/deseq2_de.tsv", sep="\t")
            F = extract_gene_set(full_df)
            full_lfc = extract_lfc_series(full_df)
    else:

        n = int(match.group(1))
        seed = int(match.group(2))

        sub_df = pd.read_csv(path, sep="\t")
        S = extract_gene_set(sub_df)
        n_de = len(S)

        inter_size = len(S & F)
        union_size = len(S | F)

        sensitivity = (inter_size / len(F)) if len(F) > 0 else np.nan
        fdp = ((n_de - inter_size) / n_de) if n_de > 0 else np.nan
        jaccard = (inter_size / union_size) if union_size > 0 else np.nan

        sub_lfc = extract_lfc_series(sub_df)
        common_genes = sub_lfc.index.intersection(full_lfc.index)
        if len(common_genes) >= 2:
            rho, _ = spearmanr(sub_lfc.loc[common_genes], full_lfc.loc[common_genes])
            spearman_lfc = float(rho) if pd.notna(rho) else np.nan
        else:
            spearman_lfc = np.nan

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
    columns=["n", "seed","n_de", "sensitivity", "fdp", "jaccard", "spearman_lfc"],
).sort_values(["n", "seed"])


#Crear la tabla de resultados en el path del output de la regla
metrics_df.to_csv(snakemake.output[0], sep="\t", index=False)
print(f"Guardadas {len(metrics_df)} filas de métricas")
