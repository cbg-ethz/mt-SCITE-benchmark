# Low-coverage (50-read) legacy-sampler simulation pipeline (revision c).
# Dir-swapped copy of rules/simulation.smk: outputs land under
# results/simulated_data_cov50/, rule names are suffixed _cov50, but the shell
# commands still call the LEGACY src/simulation/ sampler + adapters (Option A).
# This keeps coverage-50 directly comparable to the legacy coverage-500 sims.

rule simulate_data_cov50:
    output:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/tree_{seed}.gml",
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy",
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/mutation_prob_{seed}.npy"

    params:
        num_mutations=lambda wildcards: wildcards.num_mutations,
        concentration=lambda wildcards: wildcards.concentration,
        error_rate=lambda wildcards: wildcards.error_rate,
        num_reads=lambda wildcards: wildcards.num_reads,
        num_cells=lambda wildcards: wildcards.num_cells,
        seed=lambda wildcards: wildcards.seed,
        initial_mutation_freq=lambda wildcards: wildcards.initial_mutation_freq

    shell: """python ../src/simulation/simulate_data.py {params.num_mutations} {params.concentration} {params.error_rate} {params.num_reads} {params.num_cells} ../results/simulated_data_cov50/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq} {params.seed} {params.initial_mutation_freq}"""


rule compute_ground_truth_cell_cell_distance_cov50:
    input:
        tree="../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/tree_{seed}.gml",
        mutation_prob="../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/mutation_prob_{seed}.npy"
    output:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/cell_cell_distance_{seed}.npy"

    shell:"""python ../src/simulation/compute_ground_truth_cell_cell_distance.py {input.tree} {input.mutation_prob} {output}"""


rule adapt_data_for_scite_cov50:
    input:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_input_{seed}.txt"

    shell:"""python ../src/simulation/adapt_data_for_scite.py {input}  ../results/simulated_data_cov50/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/ {wildcards.seed}"""


rule adapt_data_for_merlin_cov50:
    input:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_variant_matrix_{seed}.csv"

    shell:"""python ../src/simulation/adapt_data_for_merlin.py {input} ../results/simulated_data_cov50/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/ {wildcards.seed}"""
