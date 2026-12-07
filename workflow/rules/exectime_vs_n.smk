rule exectime:
    input:
        expand(
            "benchmarks/{subset}/deseq2_fit.tsv",
            subset=config["subsampling"]["sizes"]
        )
        
    output:
        "results/{subset}/deseq/plot_exectime_vs_n.png",
    
    log:
        "logs/{subset}/exectime.log",  
    
    conda:
        "../envs/python.yaml"
    
    params:
        n=config["subsampling"]["sizes"],
    
    script:
        "../scripts/exectime_plot.py"