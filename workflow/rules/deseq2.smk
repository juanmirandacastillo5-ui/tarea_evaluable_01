# Analisis diferencial con PyDESeq2, para la cohorte completa y para las submuestras


def samples_file(wildcards):
    # full: tabla de prepare_samples; submuestras: tabla de la regla de submuestreo
    if wildcards.subset == "full":
        return "results/prepare_samples/samples.tsv"
    return f"results/{wildcards.subset}/samples.tsv"


rule deseq2_fit:
    input:
        counts=config["data"]["counts"],
        samples=samples_file,
    output:
        results="results/{subset}/deseq/deseq2_all_results.tsv",
        dispersion="results/{subset}/deseq/plot_dispersion.png",
    log:
        "logs/{subset}/deseq2_fit.log",
    benchmark:
        "benchmarks/{subset}/deseq2_fit.tsv"
    threads: 1
    conda:
        "../envs/pydeseq2.yaml"
    params:
        design=config["design"],
        min_count=config["filter"]["min_count"],
        alpha=config["deseq2"]["alpha"],
    script:
        "../scripts/deseq2_fit.py"


# Tablas de genes DE (incluye la columna "direction": up/down)
rule de_tables:
    input:
        results="results/{subset}/deseq/deseq2_all_results.tsv",
    output:
        sig="results/{subset}/deseq/deseq2_sig.tsv",
        de="results/{subset}/deseq/deseq2_de.tsv",
        up="results/{subset}/deseq/Up_genes.tsv",
        down="results/{subset}/deseq/Down_genes.tsv",
        top_up="results/{subset}/deseq/top_up_genes.tsv",
        top_down="results/{subset}/deseq/top_down_genes.tsv",
        top_gene="results/{subset}/deseq/top_ge.txt",
    log:
        "logs/{subset}/de_tables.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
        top_n=config["plots"]["top_n"]
    script:
        "../scripts/de_tables.py"


# Figuras: top N, volcano y MA
rule plots_deseq:
    input:
        results="results/{subset}/deseq/deseq2_all_results.tsv",
        de="results/{subset}/deseq/deseq2_de.tsv",
    output:
        top="results/{subset}/deseq/plot_top10_genes.png",
        volcano="results/{subset}/deseq/plot_volcano.png",
        ma="results/{subset}/deseq/plot_ma.png",
    log:
        "logs/{subset}/plots.log",
    conda:
        "../envs/python.yaml"
    params:
        alpha=config["deseq2"]["alpha"],
        lfc_threshold=config["deseq2"]["lfc_threshold"],
        top_n=config["plots"]["top_n"],
        design=config["design"],
    script:
        "../scripts/plots_deseq.py"
