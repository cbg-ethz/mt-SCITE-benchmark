# Merlin on the low-coverage (50-read) legacy-sampler data (revision c).
# Dir-swapped copy of rules/run_merlin.smk: clone-tree edge list + Amatrix land
# under inference_output_cov50/, the derived cell tree under
# inference_output_cov50_cell/.

rule run_merlin_cov50:
    input:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_variant_matrix_{seed}.csv"
    output:
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_{seed}_clone_tree_edge_list.txt",
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_{seed}_Amatrix.csv"

    resources:
        mem_mb=4000,
        runtime=120
    params:
        variant_matrix="../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_variant_matrix_{seed}.csv",
        total_matrix="../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_total_matrix_{seed}.csv"

    shell:"""python ./../software/MERLIN/src/merlin.py -v {params.variant_matrix} -t {params.total_matrix}  -o ../results/inference_output_cov50/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/merlin_{wildcards.seed}"""


rule build_merlin_cell_tree_cov50:
    input:
        amatrix="../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_{seed}_Amatrix.csv"
    output:
        "../results/inference_output_cov50_cell/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/merlin_{seed}.newick"

    shell:"""python ./../software/MERLIN/src/A_matrix_to_newick.py -m {input.amatrix} -o {output}"""
