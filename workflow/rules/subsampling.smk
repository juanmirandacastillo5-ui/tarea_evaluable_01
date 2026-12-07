##Rules correspondientes al Bloque C; subsample y aggreagate_n_de


rule subsample:
    input:
        counts=config["data"]["counts"],
        metadata=config["data"]["metadata"],
    output:
        samples="results/n{n}_s{seed}/samples.tsv",
    log:
        "logs/n{n}_s{seed}/subsample.log",
    conda:
        "../envs/python.yaml",
    params:
        design=config["design"],
    script:
        "../scripts/subsample.py"
