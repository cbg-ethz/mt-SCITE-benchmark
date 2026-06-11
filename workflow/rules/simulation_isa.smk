# ISA-violation simulation pipeline (revision b).
# Uses the LEGACY once-per-node read-count model: the only new script is
# src/simulation_isa/simulate_data.py, which builds an ISA tree (one mutation
# duplicated onto a disjoint clade) and writes an isa_metadata_{seed}.json
# sidecar alongside the usual tree / read_counts / mutation_prob files.
# The SCITE and Merlin adapters are the unchanged legacy src/simulation/ scripts
# (they are path-agnostic), so no adapter code is duplicated here.

rule simulate_data_isa:
    output:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/tree_{seed}.gml",
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/isa_metadata_{seed}.json",
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy",
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/mutation_prob_{seed}.npy"

    params:
        num_mutations=lambda wildcards: wildcards.num_mutations,
        concentration=lambda wildcards: wildcards.concentration,
        error_rate=lambda wildcards: wildcards.error_rate,
        num_reads=lambda wildcards: wildcards.num_reads,
        num_cells=lambda wildcards: wildcards.num_cells,
        seed=lambda wildcards: wildcards.seed,
        initial_mutation_freq=lambda wildcards: wildcards.initial_mutation_freq

    shell: """python ../src/simulation_isa/simulate_data.py {params.num_mutations} {params.concentration} {params.error_rate} {params.num_reads} {params.num_cells} ../results/simulated_data_isa/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq} {params.seed} {params.initial_mutation_freq}"""


rule compute_ground_truth_cell_cell_distance_isa:
    # The legacy exact-match recovery script works unchanged on the 12-node ISA
    # tree: each cell's mutation_prob row equals its attachment node's freq vector
    # verbatim (legacy once-per-node model), and the duplicate node has a distinct
    # freq vector, so recovery is unambiguous.
    input:
        tree="../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/tree_{seed}.gml",
        mutation_prob="../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/mutation_prob_{seed}.npy"
    output:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/cell_cell_distance_{seed}.npy"

    shell:"""python ../src/simulation/compute_ground_truth_cell_cell_distance.py {input.tree} {input.mutation_prob} {output}"""


rule adapt_data_for_scite_isa:
    input:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_input_{seed}.txt"

    shell:"""python ../src/simulation/adapt_data_for_scite.py {input}  ../results/simulated_data_isa/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/ {wildcards.seed}"""


rule adapt_data_for_merlin_isa:
    input:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy"
    output:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_variant_matrix_{seed}.csv"

    shell:"""python ../src/simulation/adapt_data_for_merlin.py {input} ../results/simulated_data_isa/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/ {wildcards.seed}"""
