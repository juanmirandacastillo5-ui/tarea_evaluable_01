import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Todo lo que se imprima va al log de la regla
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

alpha = snakemake.params.alpha
lfc_threshold = snakemake.params.lfc_threshold
top_n = snakemake.params.top_n
condition_test = snakemake.params.design["test"].replace("_", " ")
condition_ref = snakemake.params.design["reference"].replace("_", " ")

results = pd.read_csv(snakemake.input.results, sep="\t")
de_df = pd.read_csv(snakemake.input.de, sep="\t")

up_df = de_df[de_df["direction"] == "up"]
down_df = de_df[de_df["direction"] == "down"]

# ---------------------------------------------------------------- Top N
print("[1/3] Figura top N...")
top_up = up_df.sort_values("log2FoldChange", ascending=False).head(top_n)
top_down = down_df.sort_values("log2FoldChange", ascending=True).head(top_n)

fig, axs = plt.subplots(1, 2, figsize=(10, 4))
axs[0].barh(y=top_down["gene_id"], width=top_down["log2FoldChange"], color="#53A3FF")
axs[0].set_title(f"Down ({condition_test} < {condition_ref})")
axs[0].set_xlabel("log2FoldChange")
axs[1].barh(y=top_up["gene_id"], width=top_up["log2FoldChange"], color="#FC694C")
axs[1].set_title(f"Up ({condition_test} > {condition_ref})")
axs[1].set_xlabel("log2FoldChange")
fig.suptitle(
    f"Top {top_n} Down- and Up-regulated Genes: {condition_test} vs. {condition_ref}",
    fontsize=12, fontweight="bold",
)
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(snakemake.output.top, dpi=300)
plt.close(fig)

# ---------------------------------------------------------------- Datos comunes
colors = {"Up": "#F73A60", "Down": "#004696", "No Significativo": "#76607A"}

plot_df = results[results["padj"].notna()].copy()
plot_df["status"] = "No Significativo"
plot_df.loc[plot_df["gene_id"].isin(up_df["gene_id"]), "status"] = "Up"
plot_df.loc[plot_df["gene_id"].isin(down_df["gene_id"]), "status"] = "Down"
plot_df["color"] = plot_df["status"].map(colors)
# Evita -log10(0) = inf si algun padj se redondea a 0
plot_df["Nlog10_padj"] = -np.log10(plot_df["padj"].clip(lower=np.finfo(float).tiny))

# ---------------------------------------------------------------- Volcano
print("[2/3] Volcano plot...")
fig, ax = plt.subplots()
ax.scatter(plot_df["log2FoldChange"], plot_df["Nlog10_padj"], s=4, c=plot_df["color"])
ax.axvline(lfc_threshold, linestyle="--", color="black", linewidth=0.8)
ax.axvline(-lfc_threshold, linestyle="--", color="black", linewidth=0.8)
ax.axhline(-np.log10(alpha), linestyle="--", color="black", linewidth=0.8)
ax.set_title(f"Volcano plot: {condition_test} vs. {condition_ref}")
ax.set_xlabel("log2 Fold Change")
ax.set_ylabel("-log10(padj)")

# results llega ordenado por padj: los top_n primeros son los mas significativos
for _, row in plot_df.head(top_n).iterrows():
    ax.text(row["log2FoldChange"], row["Nlog10_padj"] + 1, row["gene_id"], ha="center", fontsize=5)

ax.grid(True, linewidth=0.3, color="lightgrey")
fig.savefig(snakemake.output.volcano, dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- MA
print("[3/3] MA plot...")
fig, ax = plt.subplots()
ax.scatter(np.log10(plot_df["baseMean"]), plot_df["log2FoldChange"], s=4, c=plot_df["color"])
ax.axhline(0, linestyle="--", color="black", linewidth=0.8)
ax.set_title("DESeq2 MA plot")
ax.set_xlabel("Mean of normalized counts log10(baseMean)")
ax.set_ylabel("log2FoldChange")
ax.grid(True, linewidth=0.3, color="lightgrey")
fig.savefig(snakemake.output.ma, dpi=300, bbox_inches="tight")
plt.close(fig)