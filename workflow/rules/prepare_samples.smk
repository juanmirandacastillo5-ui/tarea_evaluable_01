#Lectura de datos y alineamiento de conteos y metadata

rule prepare_samples:
    input:
        counts=config["data"]["counts"],
        metadata=config["data"]["metadata"],
    output:
        "results/samples.tsv",
    log:
        "logs/prepare_samples.log",
    conda:
        "../envs/python.yaml"
    params:
        design=config["design"],
    script:
        "../scripts/prepare_samples.py"