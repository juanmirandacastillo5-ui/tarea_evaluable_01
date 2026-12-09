rule exectime:
    input:
        expand(
            "benchmarks/n{n}_s{seed}/deseq2_fit.tsv", n=SIZES, seed=SEEDS)
        
    output:
        plot="results/summary/exectime_vs_n.png",
        table="results/summary/exectime.tsv",
    
    log:
        "logs/summary/exectime.log",  
    
    conda:
        "../envs/python.yaml"
    
    script:
        "../scripts/exectime_plot.py"