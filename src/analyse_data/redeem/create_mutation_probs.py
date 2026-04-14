import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __():
    import marimo as mo
    import os, sys
    from importlib.util import find_spec
    import numpy as np
    import pandas as pd

    from pathlib import Path

    sys.path.append("/Users/soseidel/Projects/mitochondria/mt-scite-benchmark/src")
    sys.path.append("/Users/soseidel/Projects/mitochondria/mt-scite-benchmark/src/analyse_data/maester")

    from simulation.functions_mtscite import (
        compute_mutation_prob_per_cell,
        compute_mutation_prob_matrix,
    )
    from functions import filter_mutation_prob_matrix
    return (
        Path,
        compute_mutation_prob_matrix,
        compute_mutation_prob_per_cell,
        filter_mutation_prob_matrix,
        find_spec,
        mo,
        np,
        os,
        pd,
        sys,
    )


@app.cell
def __(__file__):
    import os as _os            
    _genotyping_path = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../software/mt-SCITE/Notebooks/mito/genotyping.py')                                                            
    with open(_genotyping_path) as f:                                                            exec(f.read())
    return (f,)


@app.cell
def __():
    n_var = 2511
    return (n_var,)


@app.cell
def __(n_var, np):
    #read_counts_array = np.load("results/data_analysis/redeem/bmmc_read_counts.npy")
    #read_counts_array = np.load("results/data_analysis/redeem/bmmc_read_counts_500.npy")
    #read_counts_array = np.load("results/data_analysis/redeem/bmmc_read_counts_1000.npy")
    read_counts_array = np.load(f"results/data_analysis/redeem/bmmc_read_counts_{n_var}.npy")
    #read_counts_array = np.load("results/data_analysis/redeem/bmmc_read_counts_116.npy")

    num_cells, num_mutations, num_states = read_counts_array.shape
    return num_cells, num_mutations, num_states, read_counts_array


@app.cell
def __():
    prior_mut = 10.0 / 16600
    return (prior_mut,)


@app.cell
def __(n_var, pd):
    #reference = "results/data_analysis/redeem/bmmc_ref.csv"
    #reference = "results/data_analysis/redeem/bmmc_ref_500.csv"
    #reference = "results/data_analysis/redeem/bmmc_ref_1000.csv"
    #reference = "results/data_analysis/redeem/bmmc_ref_116.csv"
    reference = f"results/data_analysis/redeem/bmmc_ref_{n_var}.csv"


    reference = pd.read_table(reference, delimiter= ",")
    #reference["x"]
    reference_to_pass = pd.Series(reference["x"])
    return reference, reference_to_pass


@app.cell
def __(n_var, np, pd):
    positions_df = pd.read_csv(f"results/data_analysis/redeem/bmmc_pos_{n_var}.csv")
    genomic_positions = positions_df["x"].values.astype(int)
    print(f"Positions: {len(genomic_positions)} (range {np.min(genomic_positions)}-{np.max(genomic_positions)})")
    return genomic_positions, positions_df


@app.cell
def __(np):
    error_rates = np.logspace(-3, -7, num=20)
    error_rates = (error_rates).astype(float)
    return (error_rates,)


@app.cell
def __(error_rates):
    error_rates
    return


@app.cell
def __(n_var):
    import os as _os
    output_dir = f"results/data_analysis/redeem/mutation_prob_matrices/n_{n_var}_variants"
    _os.makedirs(output_dir, exist_ok=True)
    return (output_dir,)


@app.cell
def __(genomic_positions, num_cells, pd, read_counts_array):
    # Build read count DataFrames once (identical across error rates)
    read_count_list = []
    for i in range(num_cells):
            cell_df = pd.DataFrame(read_counts_array[i], columns=['Count_A', 'Count_C', 'Count_G', 'Count_T'])
            cell_df['#CHR'] = 'chr1'
            cell_df['POS'] = genomic_positions
            read_count_list.append(cell_df)
    print(f"Built {len(read_count_list)} cell DataFrames")
    return cell_df, i, read_count_list


@app.cell
def __(read_count_list):
    read_count_list[1]
    return


@app.cell
def __(
    compute_mutation_prob_matrix,
    error_rates,
    filter_mutation_prob_matrix,
    genomic_positions,
    output_dir,
    prior_mut,
    read_count_list,
    reference_to_pass,
):
    import time

    t0 = time.time()
    logs = {}
    for idx, error_rate in enumerate(error_rates):
        t1 = time.time()
        print(f"[{idx+1}/{len(error_rates)}] error rate {error_rate:.9f}")

        mutation_prob_matrix = compute_mutation_prob_matrix(
            read_count_list, reference_to_pass, error_rate, prior_mutation_prob=prior_mut
        )
        mutation_prob_values = mutation_prob_matrix.iloc[:, 2:]

        # Apply post-hoc filters (completeness, signal, proximity)
        filtered_values, filtered_positions, log = filter_mutation_prob_matrix(
            mutation_prob_values, genomic_positions, prior_mut
        )
        logs[error_rate] = log

        output_file = f"{output_dir}/{error_rate:.9f}.csv"
        filtered_values.to_csv(output_file, sep=',', index=False, header=False)

        dt = time.time() - t1
        print(f"  {log['n_input']} → {log['n_after_completeness']} (completeness)"                   
            f" → {log['n_after_signal']} (signal)"                                                 
            f" → {log['n_after_proximity']} (proximity)"                                           
            f"  [capped {log['n_ones_capped']} ones, {dt:.1f}s]")   

    elapsed = time.time() - t0
    print(f"\nDone: {len(error_rates)} error rates in {elapsed:.1f}s ({elapsed/len(error_rates):.1f}s avg)")
    return (
        dt,
        elapsed,
        error_rate,
        filtered_positions,
        filtered_values,
        idx,
        log,
        logs,
        mutation_prob_matrix,
        mutation_prob_values,
        output_file,
        t0,
        t1,
        time,
    )


@app.cell
def __(mutation_prob_values):
    print(f"Matrix shape: {mutation_prob_values.shape}")
    print(f"NaN count: {mutation_prob_values.isna().sum().sum()}")
    print(f"Min: {mutation_prob_values.values.min():.6e}, Max: {mutation_prob_values.values.max():.6e}")
    # Check previously-NaN positions (row 56, col 21) if the matrix is large enough
    if mutation_prob_values.shape[0] > 56 and mutation_prob_values.shape[1] > 21:
        print(f"Value at [56, 21]: {mutation_prob_values.iloc[56, 21]}")
    else:
        print(f"Matrix too small for [56, 21] — only {mutation_prob_values.shape[1]} cells (R script ran with cells_bmmc[1:3])")
    return


@app.cell
def __():
    return


if __name__ == "__main__":
    app.run()
