
rule simulate_data_resampled:
    output:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/tree_{seed}.gml",
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy",
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/mutation_prob_{seed}.npy",
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/attachments_{seed}.npy"

    params:
        num_mutations=lambda wildcards: wildcards.num_mutations,
        concentration=lambda wildcards: wildcards.concentration,
        error_rate=lambda wildcards: wildcards.error_rate,
        num_reads=lambda wildcards: wildcards.num_reads,
        num_cells=lambda wildcards: wildcards.num_cells,
        seed=lambda wildcards: wildcards.seed,
        initial_mutation_freq=lambda wildcards: wildcards.initial_mutation_freq

    shell: """python ../src/simulation_resampled/simulate_data.py {params.num_mutations} {params.concentration} {params.error_rate} {params.num_reads} {params.num_cells} ../results/simulated_data_resampled/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq} {params.seed} {params.initial_mutation_freq}"""


rule compute_ground_truth_cell_cell_distance_resampled:
    input:
        tree="../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/tree_{seed}.gml",
        attachments="../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/attachments_{seed}.npy"
    output:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/cell_cell_distance_{seed}.npy"

    shell:"""python ../src/simulation_resampled/compute_ground_truth_cell_cell_distance.py {input.tree} {input.attachments} {output}"""


rule adapt_data_for_scite_resampled:
    input:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_input_{seed}.txt"

    shell:"""python ../src/simulation_resampled/adapt_data_for_scite.py {input} ../results/simulated_data_resampled/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/ {wildcards.seed}"""


rule adapt_data_for_merlin_resampled:
    input:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_variant_matrix_{seed}.csv"

    shell:"""python ../src/simulation_resampled/adapt_data_for_merlin.py {input} ../results/simulated_data_resampled/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/ {wildcards.seed}"""
