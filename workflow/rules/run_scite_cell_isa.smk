# SCITE WITH `-a` (cell attachments) on the ISA-violation legacy-sampler data
# (revision b). Dir-swapped copy of rules/run_scite_cell_cov50.smk. The `.gv`
# carries `int -> s<idx>` attachment edges used by the cell-cell distance plot.

rule run_scite_with_attachments_isa:
    input:
        "../results/simulated_data_isa/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_input_{seed}.txt"

    resources:
        runtime=30

    output:
        "../results/inference_output_isa_cell/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_{inf_error_rate}_{seed}_ml0.gv"

    shell:"""./../software/SCITE/scite -n {wildcards.num_mutations} -m {wildcards.num_cells} -r 1 -l 1000000 -fd {wildcards.inf_error_rate} -ad 0.001 -a -max_treelist_size 1  -i {input} -o ../results/inference_output_isa_cell/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/scite_{wildcards.inf_error_rate}_{wildcards.seed}"""
