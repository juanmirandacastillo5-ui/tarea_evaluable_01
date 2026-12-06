from snakemake.utils import min_version

min_version("9.0")

# Listas del config para determianr rule all expand
LIBRARIES = list(config["enrichment"]["libraries"])
DIRECTIONS = ["up", "down"]

SIZES = config["subsampling"]["sizes"]
SEEDS = config["subsampling"]["seeds"]

# Cohorte completa más la submuestra por cada combinación tamaño(n) x semilla(seed)
SUBSETS = ["full"] + expand("n{n}_s{seed}", n=SIZES, seed=SEEDS)

# Análisis sobre los que se hace enriquecimiento (evitar repeticiones)
ENRICH_SUBSETS = config["enrichment"]["subsets"]


# Restricción del texto que puede tomar cada comodín, para evitar ambigüedades entre las reglas posibles
wildcard_constraints:
    library="|".join(LIBRARIES),
    direction="|".join(DIRECTIONS),
    subset=r"full|n[0-9]+_s[0-9]+",
    n=r"[0-9]+",
    seed=r"[0-9]+",