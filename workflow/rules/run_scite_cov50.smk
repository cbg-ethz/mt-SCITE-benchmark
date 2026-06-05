# SCITE WITHOUT `-a` on the low-coverage (50-read) legacy-sampler data
# (revision c). Mirrors rules/run_scite_resampled.smk: SCITE writes both a
# `.newick` and a `.gv` at the output prefix; without `-a` the `.gv` holds only
# mutation-tree edges, so we declare the `.gv` as the rule output and the
# parent-child plot reads `.gv` uniformly across SCITE and mt-SCITE.

rule run_scite_cov50:
    input:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_input_{seed}.txt"

    resources:
        runtime=30

    output:
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/scite_{inf_error_rate}_{seed}_ml0.gv"

    shell:"""./../software/SCITE/scite -n {wildcards.num_mutations} -m {wildcards.num_cells} -r 1 -l 1000000 -fd {wildcards.inf_error_rate} -ad 0.001 -max_treelist_size 1  -i {input} -o ../results/inference_output_cov50/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/scite_{wildcards.inf_error_rate}_{wildcards.seed}"""
