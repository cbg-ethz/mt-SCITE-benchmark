rule run_upgma_resampled:
    input:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/inference_output_resampled_cell/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/upgma_{seed}.newick"

    shell:"""python ../src/baselines/run_upgma.py {input} {output}"""
