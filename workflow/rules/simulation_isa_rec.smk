# ISA-violation simulation with a FIXED recurrent-mutation heteroplasmy
# (VAF-asymmetry prototype). Same legacy once-per-node sampler as simulation_isa.smk,
# but the duplicated mutation is placed at a controlled frequency
# ({recurrent_freq}) instead of a fresh Beta-at-init-freq draw, passed as the 9th
# CLI arg to src/simulation_isa/simulate_data.py.
#
# Paths carry an extra trailing {recurrent_freq} field and live under dedicated
# *_isa_rec* dirs so the existing simulation_isa outputs are untouched and both
# variants coexist. Adapters/distance reuse the unchanged legacy scripts.

_ISA_REC = "{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}_{recurrent_freq}"


rule simulate_data_isa_rec:
    output:
        f"../results/simulated_data_isa_rec/{_ISA_REC}/tree_{{seed}}.gml",
        f"../results/simulated_data_isa_rec/{_ISA_REC}/isa_metadata_{{seed}}.json",
        f"../results/simulated_data_isa_rec/{_ISA_REC}/read_counts_{{seed}}.npy",
        f"../results/simulated_data_isa_rec/{_ISA_REC}/mutation_prob_{{seed}}.npy"

    params:
        out_dir=f"../results/simulated_data_isa_rec/{_ISA_REC}"

    shell: """python ../src/simulation_isa/simulate_data.py {wildcards.num_mutations} {wildcards.concentration} {wildcards.error_rate} {wildcards.num_reads} {wildcards.num_cells} {params.out_dir} {wildcards.seed} {wildcards.initial_mutation_freq} {wildcards.recurrent_freq}"""


rule compute_ground_truth_cell_cell_distance_isa_rec:
    input:
        tree=f"../results/simulated_data_isa_rec/{_ISA_REC}/tree_{{seed}}.gml",
        mutation_prob=f"../results/simulated_data_isa_rec/{_ISA_REC}/mutation_prob_{{seed}}.npy"
    output:
        f"../results/simulated_data_isa_rec/{_ISA_REC}/cell_cell_distance_{{seed}}.npy"

    shell:"""python ../src/simulation/compute_ground_truth_cell_cell_distance.py {input.tree} {input.mutation_prob} {output}"""


rule adapt_data_for_scite_isa_rec:
    input:
        f"../results/simulated_data_isa_rec/{_ISA_REC}/read_counts_{{seed}}.npy"
    output:
        f"../results/simulated_data_isa_rec/{_ISA_REC}/scite_input_{{seed}}.txt"
    params:
        out_dir=f"../results/simulated_data_isa_rec/{_ISA_REC}/"

    shell:"""python ../src/simulation/adapt_data_for_scite.py {input} {params.out_dir} {wildcards.seed}"""


rule adapt_data_for_merlin_isa_rec:
    input:
        f"../results/simulated_data_isa_rec/{_ISA_REC}/read_counts_{{seed}}.npy"
    output:
        f"../results/simulated_data_isa_rec/{_ISA_REC}/merlin_variant_matrix_{{seed}}.csv"
    params:
        out_dir=f"../results/simulated_data_isa_rec/{_ISA_REC}/"

    shell:"""python ../src/simulation/adapt_data_for_merlin.py {input} {params.out_dir} {wildcards.seed}"""
