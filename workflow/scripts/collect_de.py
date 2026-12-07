#Cargando los paquetes
import re
import sys
import pandas as pd

#Guardando prints y mensajes en el log
with open(snakemake.log[0], "w") as f:
    sys.stdout = sys.stderr = f

rows = []
#Para cada input, buscamos el patron n y s
for filepath in snakemake.input:
    match = re.search(r"n(\d+)_s(\d+)", str(filepath))
    
    #Mensaje de error si no hay n y s, cuando subset es full
    if not match:
        raise ValueError(f"No se pudo extraer n y seed de la ruta: {filepath}")

    #Extraemos el valor de n y de s
    n = int(match.group(1))
    seed = int(match.group(2))

    #Lectura de la tabla y adicion de valores a lista row
    df = pd.read_csv(filepath, sep="\t")
    rows.append({
        "n": n,
        "seed": seed,
        "n_de": len(df),
    })

#Creacion de la tabla summary que engloba todas las tablas_de
summary_df = pd.DataFrame(rows, columns=["n", "seed", "n_de"]).sort_values(["n", "seed"])
#Guardar la tabla en el path del output
summary_df.to_csv(snakemake.output[0], sep="\t", index=False)