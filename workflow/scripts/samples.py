import sys
import pandas as pd

##Salida de la ejecución de la regla al log correspondiente
sys.stdout = sys.stderr = open(snakemake.log[0], "w")

##Llamada de parámetros de la regla desde config (a través de parámetros)
design = snakemake.params.design
condition = design["condition_column"]
test = design["test"]
reference = design["reference"]
columns = [condition] + list(design["covariates"])

##Solo se necesita la cabecera de la matriz de conteos (nombres de muestras)
count_samples = pd.read_csv(snakemake.input.counts, index_col=0, nrows=0).columns
metadata = pd.read_csv(snakemake.input.metadata, index_col=0)

##Cribado de datos perdidos, salta en log als muestras que faltan sin etiqueta
missing = sorted(set(count_samples) - set(metadata.index))
if missing:
    raise ValueError(f"Muestras en conteos sin metadata: {missing}")

##Construcción de la tabla
table = metadata.loc[count_samples, columns].copy()
table.index.name = "sample"

##Comparación de los valores obtenidos de la columna de condición (found) con el esperado (test)
found = set(table[condition].unique())
if found != {test, reference}:
    raise ValueError(
        f"Se esperaban los grupos {{'{test}', '{reference}'}} en '{condition}', "
        f"pero hay {sorted(found)}")

##Comprobación de si existe algún valor ausente en cualquier celda de la tabla
if table.isna().any().any():
    raise ValueError("Hay valores NA en el metadata")

##Construcción del TSV
table.to_csv(snakemake.output[0], sep="\t")
print(f"Muestras: {len(table)}")
print(table[condition].value_counts().to_string())