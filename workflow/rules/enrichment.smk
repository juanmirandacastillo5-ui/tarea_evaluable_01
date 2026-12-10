# Ejecucion del enriquecimiento para cada libreria para genes sobreexpresados y reprimidos


rule enrich:
    input:
        tested="results/{subset}/deseq/deseq2_all_results.tsv",
        de="results/{subset}/deseq/deseq2_de.tsv",
        
    output:
        "results/{subset}/enrichment/{library}_{direction}.tsv",
    log:
        "logs/{subset}/enrich_{library}_{direction}.log",
    retries: 3  
    conda:
        "../envs/gseapy.yaml"
    params:
        enrichr_library=lambda wildcards: config["enrichment"]["libraries"][
            wildcards.library
        ],
        alpha=config["enrichment"]["alpha"],
    script:
        "../scripts/enrich.py"

#Creacion de los plots para cada analisis de enriquecimiento


rule plot_enrichment:
    input:
        "results/{subset}/enrichment/{library}_{direction}.tsv",
    output:
        "results/{subset}/enrichment/plot_{library}_{direction}.png",
    log:
        "logs/{subset}/plot_{library}_{direction}.log",
    conda:
        "../envs/python.yaml"
    params:
        top_terms=config["enrichment"]["top_terms"],
        alpha=config["enrichment"]["alpha"],
    script:
        "../scripts/plot_enrichment.py"