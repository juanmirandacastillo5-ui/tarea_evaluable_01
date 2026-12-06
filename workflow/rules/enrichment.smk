# Ejecucion del enriquecimiento para cada libreria para genes sobreexpresados y reprimidos


rule enrich:
    input:
        de="results/deseq2/de_genes.tsv",
        tested="results/deseq2/results.tsv",
    output:
        "results/enrichment/{library}_{direction}.tsv",
    log:
        "logs/enrich_{library}_{direction}.log",
    retries: 3  
    conda:
        "../envs/gseapy.yaml"
    params:
        enrichr_library=lambda wildcards: config["enrichment"]["libraries"][
            wildcards.library
        ],
    script:
        "../scripts/enrich.py"

#Creacion de los plots para cada analisis de enriquecimiento


rule plot_enrichment:
    input:
        "results/enrichment/{library}_{direction}.tsv",
    output:
        "results/enrichment/{library}_{direction}.png",
    log:
        "logs/plot_enrichment_{library}_{direction}.log",
    conda:
        "../envs/python.yaml"
    params:
        top_terms=config["enrichment"]["top_terms"],
        alpha=config["deseq2"]["alpha"],
    script:
        "../scripts/plot_enrichment.py"