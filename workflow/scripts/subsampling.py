import sys
import numpy as np
import pandas as pd

# Se guarda la salida de la ejecución en el log
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

# Parámetros de la regla
n = int(snakemake.wildcards.n)
seed = int(snakemake.wildcards.seed)

design = snakemake.params.design
condition = design["condition_column"]
test = design["test"]
reference = design["reference"]
covariates = list(design["covariates"])

# Columnas necesarias 
columns = list(dict.fromkeys([condition] + covariates))

print(f"Generando submuestra n={n}, seed={seed}")

# Leer nombres de muestras de la matriz de conteos
count_samples = pd.read_csv(snakemake.input.counts, index_col=0, nrows=0,).columns

# Leer metadata
metadata = pd.read_csv(snakemake.input.metadata, index_col=0,)

# Comprobar muestras sin metadata
missing = sorted(set(count_samples) - set(metadata.index))

if missing:
    raise ValueError(f"Muestras sin metadata: {missing}")

# Construir tabla de muestras disponibles
table = metadata.loc[count_samples, columns].copy()

# Comprobar valores ausentes
if table.isna().any().any():
    raise ValueError("Hay valores NA en metadata")

# Comprobar que existen los dos grupos
found = set(table[condition].unique())

if found != {test, reference}:
    raise ValueError(f"Se esperaban los grupos {test} y {reference}, " f"pero se encontraron {found}")

# Generador aleatorio reproducible
rng = np.random.default_rng(seed)

selected = []

# Seleccionar n muestras de cada grupo
for group in [test, reference]:

    group_samples = table.index[table[condition] == group].to_numpy()

    if len(group_samples) < n:
        raise ValueError(f"No hay suficientes muestras para {group}: "f"{len(group_samples)} disponibles, n={n}")

    chosen = rng.choice(group_samples, size=n, replace=False,)

    selected.extend(chosen)

# Crear tabla final
subsample = table.loc[selected].copy()
subsample.index.name = "sample"

# Guardar tabla
subsample.to_csv(snakemake.output.samples, sep="\t",)

print(f"Tabla generada: {snakemake.output.samples}")
print(subsample[condition].value_counts().to_string())
