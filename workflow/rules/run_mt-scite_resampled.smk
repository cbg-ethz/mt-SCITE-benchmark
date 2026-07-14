# mt-SCITE strategy-5 (LLQ) error-rate-learning chain for the resampled
# simulation pipeline. Mirrors the corresponding rules in run_mt-scite.smk
# but reads from results/simulated_data_resampled/ and writes to
# results/inference_output_resampled/.

rule generate_mutation_probability_matrices_for_range_of_error_rates_resampled:
    input:
        "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/read_counts_{seed}.npy",
        "../src/learn_error_rates/compute_mutation_probs_for_error_learning.py"

    output:
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/mutation_probs.done"
    params:
        input_dir = "../results/simulated_data_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/",
        output_dir = "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/"

    shell:
        """
        python ../src/learn_error_rates/compute_mutation_probs_for_error_learning.py {wildcards.error_rate} {params.input_dir} {params.output_dir} {wildcards.seed}
        touch ../results/inference_output_resampled/{wildcards.num_mutations}_{wildcards.concentration}_{wildcards.error_rate}_{wildcards.num_reads}_{wildcards.num_cells}_{wildcards.initial_mutation_freq}/seed_{wildcards.seed}/mutation_probs.done
        """


rule perform_kcval_to_learn_error_resampled:
    input:
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/mutation_probs.done"
    output:
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores.txt",
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores_star_trees.txt"

    threads: 7

    params:
        input_dir = "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}"

    # Parallelised CV (cv_parallel.py) over the candidate error rates x reps -- the
    # heavy step at 50 mutations. Omitting --no-normalise keeps normalised=True
    # (matching cv.py's effective behaviour); cv_parallel.py's output format is
    # patched to match cv.py so pick_best_error_rate_5.py parses it unchanged.
    shell:"""python ../software/mt-SCITE/scripts/cv_parallel.py --mtscite_bin_path ../software/mt-SCITE/mtscite --directory {params.input_dir} -o {params.input_dir} --n_workers {threads}"""


# Strategy 5 (LLQ) — the one used in the manuscript.
rule pick_best_error_rate_given_LLQ_resampled:
    input:
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores.txt",
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/val_scores_star_trees.txt",
        "../src/learn_error_rates/pick_best_error_rate_5.py"
    output:
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/best_learned_tree_5.gv",
        "../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/best_error_rate_5.csv"
    params:
        output_dir="../results/inference_output_resampled/{num_mutations}_{concentration}_{error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}/seed_{seed}/"

    shell:
        """
        python ../src/learn_error_rates/pick_best_error_rate_5.py --tree_scores_file {input[0]} --star_tree_scores_file {input[1]} --output_dir {params.output_dir}
        """
