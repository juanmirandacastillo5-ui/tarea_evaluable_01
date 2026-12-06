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