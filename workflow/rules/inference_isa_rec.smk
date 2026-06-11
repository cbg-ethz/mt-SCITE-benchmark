# Inference rules for the fixed-recurrent-frequency ISA prototype
# (VAF-asymmetry experiment). Dir-swapped copies of the run_*_isa rules carrying
# the extra trailing {recurrent_freq} path field and writing under *_isa_rec*
# dirs. Every shell command calls the SAME unchanged binaries/scripts as the main
# ISA pipeline, so the prototype inference is identical to production.

_C = "{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}_{recurrent_freq}"

_SIM = "../results/simulated_data_isa_rec/" + _C
_INF = "../results/inference_output_isa_rec/" + _C
_INF_CELL = "../results/inference_output_isa_rec_cell/" + _C


# --- baselines -------------------------------------------------------------
rule run_nj_isa_rec:
    input:
        f"{_SIM}/read_counts_{{seed}}.npy"
    output:
        f"{_INF_CELL}/nj_{{seed}}.newick"
    shell:"""python ../src/baselines/run_nj.py {input} {output}"""


rule run_upgma_isa_rec:
    input:
        f"{_SIM}/read_counts_{{seed}}.npy"
    output:
        f"{_INF_CELL}/upgma_{{seed}}.newick"
    shell:"""python ../src/baselines/run_upgma.py {input} {output}"""


# --- SCITE -----------------------------------------------------------------
rule run_scite_isa_rec:
    # SCITE without -a (mutation-tree-only .gv) for the parent-child plot.
    input:
        f"{_SIM}/scite_input_{{seed}}.txt"
    resources:
        runtime=30
    output:
        f"{_INF}/scite_{{inf_error_rate}}_{{seed}}_ml0.gv"
    params:
        out_prefix=f"{_INF}/scite_{{inf_error_rate}}_{{seed}}"
    shell:"""./../software/SCITE/scite -n {wildcards.num_mutations} -m {wildcards.num_cells} -r 1 -l 1000000 -fd {wildcards.inf_error_rate} -ad 0.001 -max_treelist_size 1  -i {input} -o {params.out_prefix}"""


rule run_scite_with_attachments_isa_rec:
    # SCITE with -a (cell attachments) for the cell-cell distance plot.
    input:
        f"{_SIM}/scite_input_{{seed}}.txt"
    resources:
        runtime=30
    output:
        f"{_INF_CELL}/scite_{{inf_error_rate}}_{{seed}}_ml0.gv"
    params:
        out_prefix=f"{_INF_CELL}/scite_{{inf_error_rate}}_{{seed}}"
    shell:"""./../software/SCITE/scite -n {wildcards.num_mutations} -m {wildcards.num_cells} -r 1 -l 1000000 -fd {wildcards.inf_error_rate} -ad 0.001 -a -max_treelist_size 1  -i {input} -o {params.out_prefix}"""


# --- Merlin ----------------------------------------------------------------
rule run_merlin_isa_rec:
    input:
        f"{_SIM}/merlin_variant_matrix_{{seed}}.csv"
    output:
        f"{_INF}/merlin_{{seed}}_clone_tree_edge_list.txt",
        f"{_INF}/merlin_{{seed}}_Amatrix.csv"
    resources:
        mem_mb=4000,
        runtime=120
    params:
        variant_matrix=f"{_SIM}/merlin_variant_matrix_{{seed}}.csv",
        total_matrix=f"{_SIM}/merlin_total_matrix_{{seed}}.csv",
        out_prefix=f"{_INF}/merlin_{{seed}}"
    shell:"""python ./../software/MERLIN/src/merlin.py -v {params.variant_matrix} -t {params.total_matrix}  -o {params.out_prefix}"""


rule build_merlin_cell_tree_isa_rec:
    input:
        amatrix=f"{_INF}/merlin_{{seed}}_Amatrix.csv"
    output:
        f"{_INF_CELL}/merlin_{{seed}}.newick"
    shell:"""python ./../software/MERLIN/src/A_matrix_to_newick.py -m {input.amatrix} -o {output}"""


# --- mt-SCITE strategy-5 (LLQ) error-learning chain ------------------------
rule generate_mutation_probability_matrices_for_range_of_error_rates_isa_rec:
    input:
        f"{_SIM}/read_counts_{{seed}}.npy",
        "../src/learn_error_rates/compute_mutation_probs_for_error_learning.py"
    output:
        f"{_INF}/seed_{{seed}}/mutation_probs.done"
    params:
        input_dir=f"{_SIM}/",
        output_dir=f"{_INF}/",
        seed_dir=f"{_INF}/seed_{{seed}}"
    shell:
        """
        python ../src/learn_error_rates/compute_mutation_probs_for_error_learning.py {wildcards.error_rate} {params.input_dir} {params.output_dir} {wildcards.seed}
        touch {params.seed_dir}/mutation_probs.done
        """


rule perform_kcval_to_learn_error_isa_rec:
    input:
        f"{_INF}/seed_{{seed}}/mutation_probs.done"
    output:
        f"{_INF}/seed_{{seed}}/val_scores.txt",
        f"{_INF}/seed_{{seed}}/val_scores_star_trees.txt"
    params:
        input_dir=f"{_INF}/seed_{{seed}}"
    shell:"""python ../software/mt-SCITE/scripts/cv.py --mtscite_bin_path ../software/mt-SCITE/mtscite --directory {params.input_dir} -o {params.input_dir} -n False"""


rule pick_best_error_rate_given_LLQ_isa_rec:
    input:
        f"{_INF}/seed_{{seed}}/val_scores.txt",
        f"{_INF}/seed_{{seed}}/val_scores_star_trees.txt",
        "../src/learn_error_rates/pick_best_error_rate_5.py"
    output:
        f"{_INF}/seed_{{seed}}/best_learned_tree_5.gv",
        f"{_INF}/seed_{{seed}}/best_error_rate_5.csv"
    params:
        output_dir=f"{_INF}/seed_{{seed}}/"
    shell:
        """
        python ../src/learn_error_rates/pick_best_error_rate_5.py --tree_scores_file {input[0]} --star_tree_scores_file {input[1]} --output_dir {params.output_dir}
        """


rule estimate_learned_tree_with_attachments_isa_rec:
    input:
        learned_rate_csv=f"{_INF}/seed_{{seed}}/best_error_rate_5.csv",
        mutation_probs_done=f"{_INF}/seed_{{seed}}/mutation_probs.done"
    resources:
        runtime=30
    output:
        f"{_INF_CELL}/best_learned_tree_5_{{seed}}_map0.gv"
    params:
        seed_dir=f"{_INF}/seed_{{seed}}",
        out_prefix=f"{_INF_CELL}/best_learned_tree_5_{{seed}}"
    shell:
        """
        rate=$(awk -F',' 'NR==2 {{print $1}}' {input.learned_rate_csv})
        rate_6f=$(python -c "import sys; print(f'{{float(sys.argv[1]):.6f}}')" "$rate")
        ./../software/mt-SCITE/mtscite -n {wildcards.num_mutations} -m {wildcards.num_cells} -r 1 -l 1000000 -fd 0.0001 -ad 0.0001 -s -a -max_treelist_size 1 -i {params.seed_dir}/${{rate_6f}}.csv -o {params.out_prefix}
        """
