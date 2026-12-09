#Obtencion de metricas de cada tabla_de de subset

rule metrics:
    input:
        de=expand("results/{subset}/deseq/deseq2_de.tsv", subset=SUBSETS),
        tested=expand("results/{subset}/deseq/deseq2_all_results.tsv", subset=SUBSETS),
    output:
        "results/summary/metrics.tsv",
    log:
        "logs/summary/metrics.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/metrics.py"

#Creacion de los plots de cada metrica

rule plots_metrics:
    input:
        "results/summary/metrics.tsv",
    output:
        "results/summary/metrics.png",
    log:
        "logs/summary/plot_metrics.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/plot_metrics.py"