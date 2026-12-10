#Importacion de paquetes

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

#Guardando prints y mensajes en el log
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

#Obtencion de la tabla del analisis de enriquecimiento 
table = pd.read_csv(snakemake.input[0], sep="\t")

#Obtencion de la tabla con los genes mas enriquecidos (numero de valores segun top_terms)
top = table[table["Adjusted P-value"] < snakemake.params.alpha].head(snakemake.params.top_terms)

#Creacion del plot
fig, ax = plt.subplots(figsize=(9, 5))

#Mensaje de error si no hay genes enriquecidos. Si los hay, se dibuja el grafico
if top.empty:
    ax.text(0.5, 0.5, "Sin genes enriquecidos", ha="center", va="center")
    ax.axis("off")
else:
    #Eliminacion de las etiquetas de la base de datos (GO o Reactome)
    labels = top["Term"].str.replace(r"\s*\(GO:\d+\)|\s*R-HSA-\d+", "", regex=True).tolist()
    #Genes mas importantes quedan arriba del grafico, rojo los sobreexpresados, azul los reprimidos
    ax.barh(labels[::-1], (-np.log10(top["Adjusted P-value"])).tolist()[::-1], color="firebrick" if snakemake.wildcards.direction == "up" else "steelblue")
    ax.set_xlabel("-log10(p-valor ajustado)")
ax.set_title(f"{snakemake.wildcards.subset}_{snakemake.wildcards.library} - {snakemake.wildcards.direction}")
fig.tight_layout()

#Guardar figura en el path del output
fig.savefig(snakemake.output[0], dpi=150)
plt.close(fig)
print(f"Genes representados: {len(top)}")