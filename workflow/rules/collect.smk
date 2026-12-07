#Agregacion y resumen de todas las tablas de genes diferencialmente expresados


rule collect_de:
    input:
        expand("results/{subset}/deseq/deseq2_de.tsv", subset=SUBSETS)
    output:
        "results/summary/n_de.tsv",
    log:
        "logs/summary/n_de.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/collect_de.py"