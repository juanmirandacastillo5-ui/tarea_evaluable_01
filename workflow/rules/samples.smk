#Lectura de datos y alineamiento de conteos y metadata

rule samples:
    input:
        counts=config["data"]["counts"],
        metadata=config["data"]["metadata"],
    output:
        "results/prepare_samples/samples.tsv",
    log:
        "logs/prepare_samples/samples.log",
    conda:
        "../envs/python.yaml"
    params:
        design=config["design"],
    script:
        "../scripts/samples.py"