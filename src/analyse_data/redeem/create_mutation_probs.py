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

    from simulation.functions_mtscite import (
        compute_mutation_prob_per_cell,
        compute_mutation_prob_matrix,
    )
    return (
        Path,
        compute_mutation_prob_matrix,
        compute_mutation_prob_per_cell,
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
    n_var = 518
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
def __(num_mutations):
    mutation_positions = range(num_mutations) #pd.read_table("results/data_analysis/redeem/bmmc_pos.csv")
    #mutation_positions["x"]
    return (mutation_positions,)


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
def __(
    compute_mutation_prob_matrix,
    error_rates,
    mutation_positions,
    n_var,
    num_cells,
    pd,
    prior_mut,
    read_counts_array,
    reference_to_pass,
):
    # --- Change 1: Drop sites with unknown reference base (N) ---
    # Note: for ReDeeM data this is a no-op because references are extracted
    # from variant names (e.g. "1234_A_C") which are always A/C/G/T.
    valid_ref_mask = reference_to_pass.isin(['A', 'C', 'G', 'T'])
    n_dropped = int((~valid_ref_mask).sum())
    if n_dropped > 0:
        print(f"Dropping {n_dropped} sites with unknown reference base (N)")
    filtered_reference = reference_to_pass[valid_ref_mask].reset_index(drop=True)
    filtered_read_counts = read_counts_array[:, valid_ref_mask.values, :]
    filtered_positions = [p for p, v in zip(mutation_positions, valid_ref_mask) if v]

    # Convert the 3D numpy array into a list of DataFrames
    for error_rate in error_rates:
        print(f"Computing mutation probability matrix for error rate {error_rate:.9f}")
        output_file = f"results/data_analysis/redeem/mutation_prob_matrices/n_{n_var}_variants/{error_rate:.9f}.csv"
        read_count_list = []
        for i in range(num_cells):
                # Create a DataFrame for each cell's read counts with required columns
                cell_df = pd.DataFrame(filtered_read_counts[i], columns=['Count_A', 'Count_C', 'Count_G', 'Count_T'])
                cell_df['#CHR'] = 'chr1'  # Placeholder chromosome identifier
                cell_df['POS'] = filtered_positions
                read_count_list.append(cell_df)

        # Call the compute_mutation_prob_matrix function
        mutation_prob_matrix = compute_mutation_prob_matrix(read_count_list, filtered_reference, error_rate, prior_mutation_prob=prior_mut)

        # Drop the #CHR and POS columns, keeping only numerical values for mutation probabilities
        mutation_prob_values = mutation_prob_matrix.iloc[:, 2:]  # Skip the first two columns (#CHR, POS)

        # --- Change 2: Replace NaN (from zero-read cells) with the prior ---
        # With no reads, the posterior P(mutation) equals the prior.
        n_nan = int(mutation_prob_values.isna().sum().sum())
        print(f"  NaN values filled with prior {prior_mut:.6f}: {n_nan}")
        mutation_prob_values = mutation_prob_values.fillna(prior_mut)

        # Verify output is clean
        assert not mutation_prob_values.isna().any().any(), "Output matrix still contains NaN"
        assert (mutation_prob_values.values >= 0).all(), "Output matrix contains negative values"

        # Save the matrix to the output file without headers or index
        mutation_prob_values.to_csv(output_file, sep=',', index=False, header=False)

    print(f"\nSummary: dropped {n_dropped} sites (unknown ref), output has {len(filtered_positions)} sites x {num_cells} cells")
    return (
        cell_df,
        error_rate,
        filtered_positions,
        filtered_read_counts,
        filtered_reference,
        i,
        mutation_prob_matrix,
        mutation_prob_values,
        n_dropped,
        n_nan,
        output_file,
        read_count_list,
        valid_ref_mask,
    )


@app.cell
def __(n_nan):
    n_nan
    return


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
