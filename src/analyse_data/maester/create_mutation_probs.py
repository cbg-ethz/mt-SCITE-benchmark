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
def __(np):
    read_counts_array = np.load("results/data_analysis/maester/read_counts.npy")

    num_cells, num_mutations, num_states = read_counts_array.shape
    return num_cells, num_mutations, num_states, read_counts_array


@app.cell
def __(num_cells):
    num_cells
    return


@app.cell
def __():
    prior_mut = 10.0 / 16600
    return (prior_mut,)


@app.cell
def __(pd):
    reference = "results/data_analysis/maester/ref.csv"

    reference = pd.read_table(reference, delimiter= ",")
    #reference["x"]
    reference_to_pass = pd.Series(reference["x"])
    return reference, reference_to_pass


@app.cell
def __():
    return


@app.cell
def __(num_mutations):
    mutation_positions = range(num_mutations) #pd.read_table("results/data_analysis/redeem/bmmc_pos.csv")
    #mutation_positions["x"]
    return (mutation_positions,)


@app.cell
def __(np):
    error_rates = np.logspace(-2, -7, num=20)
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
    pd,
    prior_mut,
    read_counts_array,
    reference_to_pass,
):
    # Convert the 3D numpy array into a list of DataFrames
    for error_rate in error_rates:
        print(f"Computing mutation probability matrix for error rate {error_rate:.9f}")
        output_file = f"results/data_analysis/maester/mutation_prob_matrices/n_26_variants/{error_rate:.9f}.csv"
        read_count_list = []
        for i in range(400):
                # Create a DataFrame for each cell's read counts with required columns
                cell_df = pd.DataFrame(read_counts_array[i], columns=['Count_A', 'Count_C', 'Count_G', 'Count_T'])
                cell_df['#CHR'] = 'chr1'  # Placeholder chromosome identifier
                cell_df['POS'] = mutation_positions  # 
                read_count_list.append(cell_df)


        # Call the compute_mutation_prob_matrix function
        mutation_prob_matrix = compute_mutation_prob_matrix(read_count_list, reference_to_pass, error_rate, prior_mutation_prob=prior_mut)

        # Drop the #CHR and POS columns, keeping only numerical values for mutation probabilities
        mutation_prob_values = mutation_prob_matrix.iloc[:, 2:]  # Skip the first two columns (#CHR, POS)

        # Save the matrix to the output file without headers or index
        mutation_prob_values.to_csv(output_file, sep=',', index=False, header=False)
    return (
        cell_df,
        error_rate,
        i,
        mutation_prob_matrix,
        mutation_prob_values,
        output_file,
        read_count_list,
    )


@app.cell
def __(mutation_prob_values):
    mutation_prob_values
    return


@app.cell
def __():
    return


if __name__ == "__main__":
    app.run()
