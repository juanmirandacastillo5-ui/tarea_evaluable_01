import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Todo lo que se imprima va al log de la regla
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

# Un benchmark por submuestra (n, seed); la columna "s" son los segundos
rows = []
for path in snakemake.input:
    match = re.search(r"n(\d+)_s(\d+)", str(path))
    if match is None:
        raise ValueError(f"No se puede identificar n y seed en {path}")
    bench = pd.read_csv(path, sep="\t")
    rows.append(
        {
            "n": int(match.group(1)),
            "seed": int(match.group(2)),
            "seconds": float(bench["s"].iloc[0]),
        }
    )

times = pd.DataFrame(rows).sort_values(["n", "seed"]).reset_index(drop=True)
summary = times.groupby("n")["seconds"].agg(mean="mean", sd="std").reset_index()
summary.to_csv(snakemake.output.table, sep="\t", index=False)
print(summary.to_string(index=False))

# Figura: puntos por semilla y media +- desviacion tipica por n
fig, ax = plt.subplots(figsize=(8, 5))
ax.scatter(times["n"], times["seconds"], color="lightgrey", s=25, label="cada semilla", zorder=2)
ax.errorbar(
    summary["n"], summary["mean"], yerr=summary["sd"],
    fmt="-o", capsize=4, linewidth=1.8, label="media ± desv. típica", zorder=3,
)
ax.set_xticks(summary["n"].tolist())
ax.set_xlabel("Número de muestras por grupo (n)")
ax.set_ylabel("Tiempo de ejecución de DESeq2 (s)")
ax.set_title("Tiempo de ejecución frente al tamaño de muestra")
ax.grid(True, alpha=0.3)
ax.legend()
fig.tight_layout()
fig.savefig(snakemake.output.plot, dpi=300)
plt.close(fig)