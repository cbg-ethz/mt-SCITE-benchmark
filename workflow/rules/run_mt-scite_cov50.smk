# mt-SCITE strategy-5 (LLQ) error-rate-learning chain for the low-coverage
# (50-read) legacy-sampler data (revision c). Mirrors run_mt-scite_resampled.smk
# (trimmed to the strategy-5 path used in the manuscript) but reads from
# results/simulated_data_cov50/ and writes to results/inference_output_cov50/.

rule generate_mutation_probability_matrices_for_range_of_error_rates_cov50:
    input:
        "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy",
        "../src/learn_error_rates/compute_mutation_probs_for_error_learning.py"

    output:
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/mutation_probs.done"
    params:
        input_dir = "../results/simulated_data_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/",
        output_dir = "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/"

    shell:
        """
        python ../src/learn_error_rates/compute_mutation_probs_for_error_learning.py {wildcards.error_rate} {params.input_dir} {params.output_dir} {wildcards.seed}
        touch ../results/inference_output_cov50/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/seed_{wildcards.seed}/mutation_probs.done
        """


rule perform_kcval_to_learn_error_cov50:
    input:
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/mutation_probs.done"
    output:
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores.txt",
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores_star_trees.txt"

    params:
        input_dir = "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}"

    shell:"""python ../software/mt-SCITE/scripts/cv.py --mtscite_bin_path ../software/mt-SCITE/mtscite --directory {params.input_dir} -o {params.input_dir} -n False"""


# Strategy 5 (LLQ) — the one used in the manuscript.
rule pick_best_error_rate_given_LLQ_cov50:
    input:
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores.txt",
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores_star_trees.txt",
        "../src/learn_error_rates/pick_best_error_rate_5.py"
    output:
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/best_learned_tree_5.gv",
        "../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/best_error_rate_5.csv"
    params:
        output_dir="../results/inference_output_cov50/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/"

    shell:
        """
        python ../src/learn_error_rates/pick_best_error_rate_5.py --tree_scores_file {input[0]} --star_tree_scores_file {input[1]} --output_dir {params.output_dir}
        """
