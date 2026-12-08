import pandas as pd
import matplotlib.pyplot as plt

for benchmark in snakemake.input:
    df = pd.read_csv(benchmark, sep="\t")
    times.append(float(df.iloc[0, 0]))

# Ordenar los datos según el tamaño de muestra
data = sorted(zip(ns, times))
ns, times = zip(*data)

# Representar la gráfica
plt.figure(figsize=(8, 5))
plt.plot(ns, times, marker="o")

plt.xlabel("Número de muestras por grupo (n)")
plt.ylabel("Tiempo de ejecución (s)")
plt.title("Tiempo de ejecución frente al tamaño de muestra")

plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(snakemake.output[0], dpi=300)
plt.close()