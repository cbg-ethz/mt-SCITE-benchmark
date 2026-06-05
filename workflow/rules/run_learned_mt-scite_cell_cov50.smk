# Learned mt-SCITE (strategy 5) WITH attachments on the low-coverage (50-read)
# legacy-sampler data (revision c). Dir-swapped copy of
# rules/run_learned_mt-scite_cell.smk: reads the learned error rate + mutation
# prob matrices from inference_output_cov50/, writes the attached tree to
# inference_output_cov50_cell/.

rule estimate_learned_tree_with_attachments_cov50:
    input:
        learned_rate_csv="../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/best_error_rate_5.csv",
        mutation_probs_done="../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/mutation_probs.done"

    resources:
        runtime=30

    output:
        "../results/inference_output_cov50_cell/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/best_learned_tree_5_{seed}_map0.gv"

    params:
        seed_dir="../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}",
        out_prefix="../results/inference_output_cov50_cell/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/best_learned_tree_5_{seed}"

    shell:
        """
        rate=$(awk -F',' 'NR==2 {{print $1}}' {input.learned_rate_csv})
        rate_6f=$(python -c "import sys; print(f'{{float(sys.argv[1]):.6f}}')" "$rate")
        ./../software/mt-SCITE/mtscite -n {wildcards.num_mutations} -m {wildcards.num_cells} -r 1 -l 1000000 -fd 0.0001 -ad 0.0001 -s -a -max_treelist_size 1 -i {params.seed_dir}/${{rate_6f}}.csv -o {params.out_prefix}
        """
