import sys

import gseapy as gp
import pandas as pd

#Guardando prints y mensajes en el log
with open(snakemake.log[0], "w") as f:
    sys.stdout = sys.stderr = f

#Definicion de las variables a partir de los comodines
direction = snakemake.wildcards.direction
library = snakemake.params.enrichr_library

#Definicion del universo a partir del resultado del analisis deseq2, y de los genes diferencialmente expresados
universe = pd.read_csv(snakemake.input.tested, sep="\t", usecols=["gene_id"])["gene_id"].astype(str).tolist()
de = pd.read_csv(snakemake.input.de, sep="\t", index_col="gene_id")
#Creacion de la lista de genes
genes = de.index[de["direction"] == direction].astype(str).tolist()

#Crear mensaje de error cuando no hay genes diferencialmente expresados. Si no da error, realizar el enriquecimiento
if not genes:
    print("No DE genes in this direction: writing an empty table")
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

#Crear la tabla de resultados como el output de la regla
table.to_csv(snakemake.output[0], sep="\t", index=False)
print(f"Terms with adjusted p < 0.05: {(table['Adjusted P-value'] < 0.05).sum()}")
