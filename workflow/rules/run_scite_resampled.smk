# SCITE without `-a` for the resampled pipeline (mirrors the legacy
# rules/run_scite.smk structure: legacy has both run_scite.smk and
# run_scite_cell.smk).
#
# SCITE writes both a `.newick` and a `.gv` file at the same output prefix;
# without `-a` the `.gv` contains only mutation-tree edges (no `int -> s<idx>`
# attachment edges). We declare the `.gv` as the rule output because the
# parent-child plot reads `.gv` with the same parser used for mt-SCITE.

rule run_scite_resampled:
    input:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_input_{seed}.txt"

    resources:
        runtime=30

    output:
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_{inf_error_rate}_{seed}_ml0.gv"

    shell:"""./../software/SCITE/scite -n {wildcards.num_mutations} -m {wildcards.num_cells} -r 1 -l 1000000 -fd {wildcards.inf_error_rate} -ad 0.001 -max_treelist_size 1  -i {input} -o ../results/inference_output_resampled/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/scite_{wildcards.inf_error_rate}_{wildcards.seed}"""
