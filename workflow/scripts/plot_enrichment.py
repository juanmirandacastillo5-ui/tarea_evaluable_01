#Importacion de paquetes

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

#Guardando prints y mensajes en el log
with open(snakemake.log[0], "w") as f:
    sys.stdout = sys.stderr = f

#Obtencion de la tabla desde el input y de los valores mas representativos
table = pd.read_csv(snakemake.input[0], sep="\t")
top = table[table["Adjusted P-value"] < snakemake.params.alpha].head(snakemake.params.top_terms)

#Creacion del plot
fig, ax = plt.subplots(figsize=(9, 5))

#Mensaje de error cuando no se encuentran los genes mas representados
if top.empty:
    ax.text(0.5, 0.5, "Sin términos significativos", ha="center", va="center")
    ax.axis("off")
else:
    #Eliminacion de las etiquetas de la base de datos (GO o Reactome)
    labels = top["Term"].str.replace(r"\s*\(GO:\d+\)|\s*R-HSA-\d+", "", regex=True)
    #Termino mas importante queda arriba del grafico, rojo los sobreexpresados, azul los reprimidos
    ax.barh(labels[::-1], -np.log10(top["Adjusted P-value"][::-1]), color="firebrick" if snakemake.direction == "up" else "steelblue")
    ax.set_xlabel("-log10(Adjusted P-value)")
ax.set_title(f"{snakemake.library} - {snakemake.direction}")
fig.tight_layout()
fig.savefig(snakemake.output[0], dpi=150)
print(f"Terms plotted: {len(top)}")