# NJ on the ISA-violation legacy-sampler data (revision b).
# Dir-swapped copy of rules/run_nj.smk; calls the unchanged baseline script.

rule run_nj_isa:
    input:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/inference_output_isa_cell/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/nj_{seed}.newick"

    shell:"""python ../src/baselines/run_nj.py {input} {output}"""
