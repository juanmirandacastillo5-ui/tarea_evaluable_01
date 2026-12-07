import os
import re
import sys
import pandas as pd

# Guardar la salida de la ejecución en el log
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

rows = []

for path in snakemake.input:

    # Extraer n y seed de la ruta
    match = re.search(r"n(\d+)_s(\d+)", path,)

    if match is None:
        raise ValueError(f"No se puede identificar n y seed en {path}")

    n = int(match.group(1))
    seed = int(match.group(2))

    # Leer tabla de genes diferencialmente expresados
    if os.path.getsize(path) == 0:
        n_de = 0

    else:
        de_table = pd.read_csv(path, sep="\t",)
        n_de = len(de_table)

    rows.append({"n": n, "seed": seed, "n_de": n_de,})

# Construir tabla resumen
summary = pd.DataFrame(rows, columns=["n", "seed", "n_de"],)

summary = summary.sort_values(["n", "seed"]).reset_index(drop=True)

# Guardar resultado
summary.to_csv(snakemake.output[0], sep="\t", index=False,)

print(f"Tabla agregada: {snakemake.output[0]}")
print(summary.to_string(index=False))
