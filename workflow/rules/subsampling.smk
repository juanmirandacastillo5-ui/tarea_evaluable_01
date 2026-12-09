##Rules correspondientes al Bloque C; subsampling y aggreagate_n_de

rule subsampling:
    input:
        counts=config["data"]["counts"],
        metadata=config["data"]["metadata"],
    output:
        samples="results/n{n}_s{seed}/samples.tsv",
    log:
        "logs/n{n}_s{seed}/subsampling.log",
    conda:
        "../envs/python.yaml",
    params:
        design=config["design"],
    script:
        "../scripts/subsampling.py"


rule aggregate_n_de:
    input:
        expand("results/n{n}_s{seed}/deseq/deseq2_de.tsv", 
            n=SIZES, seed=SEEDS,),
    output:
        "results/summary/n_de.tsv",
    log:
        "logs/summary/aggregate_n_de.log",
    conda:
        "../envs/python.yaml",
    script:
        "../scripts/aggregate_n_de.py"
