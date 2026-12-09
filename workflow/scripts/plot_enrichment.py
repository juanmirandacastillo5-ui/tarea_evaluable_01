#Importacion de paquetes
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Guardando prints y mensajes en el log (el fichero debe seguir abierto hasta el final)
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

df = pd.read_csv(snakemake.input[0], sep="\t")
df["n"] = pd.to_numeric(df["n"], errors="coerce")

metric_specs = [
    ("n_de", "Número de genes DE (|S|)"),
    ("sensitivity", "Sensibilidad (|S ∩ F| / |F|)"),
    ("fdp", "FDP ((|S| - |S ∩ F|) / |S|)"),
    ("jaccard", "Índice de Jaccard (|S ∩ F| / |S ∪ F|)"),
    ("spearman_lfc", "Correlación de Spearman (log2FC)"),
]

fig, axes = plt.subplots(2, 3, figsize=(14, 8), constrained_layout=True)
axes_flat = axes.flatten()

for ax, (col, title) in zip(axes_flat, metric_specs):
    df[col] = pd.to_numeric(df[col], errors="coerce")
    grouped = (
        df.groupby("n", as_index=False)[col]
        .agg(
            mean="mean",
            std=lambda x: np.nanstd(x, ddof=1) if x.notna().sum() > 1 else np.nan,
        )
        .sort_values("n")
    )

    ax.errorbar(
        grouped["n"],
        grouped["mean"],
        yerr=grouped["std"],
        fmt="-o",
        capsize=4,
        linewidth=1.8,
        markersize=6,
    )
    ax.set_title(title)
    ax.set_xlabel("Réplicas por grupo (n)")
    ax.set_ylabel(col)
    ax.set_xticks(grouped["n"].dropna().astype(int).tolist())
    ax.grid(True, linestyle="--", alpha=0.4)

# Ocultar sexto panel sobrante
axes_flat[-1].axis("off")

# Guardar figura en el path del output
fig.savefig(snakemake.output[0], dpi=150)
plt.close(fig)
print(f"Gráfico guardado en {snakemake.output[0]}")
