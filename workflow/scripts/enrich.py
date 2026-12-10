import sys

import gseapy as gp
import pandas as pd

#Guardando prints y mensajes en el log
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

#Definicion de las variables desde comodines y parametros
direction = snakemake.wildcards.direction
library = snakemake.params.enrichr_library
alpha = snakemake.params.alpha

#Definicion del universo como lista a partir del resultado del analisis deseq2, tomando solo gene_id como string
tested = pd.read_csv(snakemake.input.tested, sep="\t", usecols=["gene_id", "padj"])
universe = tested.loc[tested["padj"].notna(), "gene_id"].astype(str).unique().tolist()

#Definicion de los genes diferencialmente expresados desde el resultado de deseq2
de = pd.read_csv(snakemake.input.de, sep="\t", index_col="gene_id")

#Creacion de la lista de genes diferencialmente expresados en una sola direccion
genes = de.index[de["direction"] == direction].astype(str).tolist()

#Crear mensaje de error cuando no hay genes diferencialmente expresados. Si no da error, realizar el enriquecimiento
if not genes:
    print("No hay genes diferencialmente expresados en esta direccion. Se creará una lista vacía")
    table = pd.DataFrame(columns=["Term", "Overlap", "P-value", "Adjusted P-value", "Genes"])
else:
    enr = gp.enrichr(
        gene_list=genes,
        gene_sets=library,
        organism="human",
        background=universe,
        outdir=None,
    )
    table = enr.results.sort_values("Adjusted P-value")

#Crear la tabla de resultados en el path del output de la regla
table.to_csv(snakemake.output[0], sep="\t", index=False)
print(f"Terminos con p-valor ajustado < {alpha}: {(table['Adjusted P-value'] < alpha).sum()}")
