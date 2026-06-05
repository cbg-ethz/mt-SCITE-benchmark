# NJ on the low-coverage (50-read) legacy-sampler data (revision c).
# Dir-swapped copy of rules/run_nj.smk.

rule run_nj_cov50:
    input:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/inference_output_cov50_cell/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/nj_{seed}.newick"

    shell:"""python ../src/baselines/run_nj.py {input} {output}"""
