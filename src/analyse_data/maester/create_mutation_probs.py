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
def __(np):
    read_counts_array = np.load("results/data_analysis/maester/read_counts_mtscite.npy")

    num_cells, num_mutations, num_states = read_counts_array.shape
    return num_cells, num_mutations, num_states, read_counts_array


@app.cell
def __(num_cells, num_mutations):
    num_cells, num_mutations
    return


@app.cell
def __():
    prior_mut = 10.0 / 16600
    return (prior_mut,)


@app.cell
def __(mo):
    mo.md(r"""## Reference""")
    return


@app.cell
def __(pd):
    reference = "results/data_analysis/maester/ref_mtscite.csv"

    reference = pd.read_table(reference, delimiter= ",")
    reference_to_pass = pd.Series(reference["x"])
    return reference, reference_to_pass


@app.cell
def __(pd):
    positions_df = pd.read_csv("results/data_analysis/maester/pos_mtscite.csv")
    genomic_positions = positions_df["x"].values  # actual MT genome coordinates
    return genomic_positions, positions_df


@app.cell
def __(genomic_positions):
    genomic_positions
    return


@app.cell
def __(genomic_positions, read_counts_array, reference_to_pass):
    # --- Drop sites with unknown reference base (N) ---                                     
    # For MAESTER data this is a no-op because references are always A/C/G/T.
    valid_ref_mask = reference_to_pass.isin(['A', 'C', 'G', 'T'])                            
    n_dropped = int((~valid_ref_mask).sum())                                                 
    if n_dropped > 0:                                                                        
              print(f"Dropping {n_dropped} sites with unknown reference base (N)")                 
    filtered_reference = reference_to_pass[valid_ref_mask].reset_index(drop=True)            
    filtered_read_counts = read_counts_array[:, valid_ref_mask.values, :]                   
    filtered_positions = [p for p, v in zip(genomic_positions, valid_ref_mask) if v]
    return (
        filtered_positions,
        filtered_read_counts,
        filtered_reference,
        n_dropped,
        valid_ref_mask,
    )


@app.cell
def __(mo):
    mo.md(r"""## Error rates""")
    return


@app.cell
def __(np):
    error_rates = np.logspace(-1, -5, num=20)
    error_rates = (error_rates).astype(float)
    return (error_rates,)


@app.cell
def __(error_rates):
    error_rates
    return


@app.cell
def __():
    import os as _os
    output_dir = "results/data_analysis/maester/mutation_prob_matrices/relaxed_filters/"
    _os.makedirs(output_dir, exist_ok=True)
    return (output_dir,)


@app.cell
def __(
    compute_mutation_prob_matrix,
    error_rates,
    filter_mutation_prob_matrix,
    genomic_positions,
    mutation_positions,
    num_cells,
    output_dir,
    pd,
    prior_mut,
    read_counts_array,
    reference_to_pass,
):
    for error_rate in error_rates:
        print(f"Computing mutation probability matrix for error rate {error_rate:.9f}")
        read_count_list = []
        for i in range(num_cells):
                cell_df = pd.DataFrame(read_counts_array[i], columns=['Count_A', 'Count_C', 'Count_G', 'Count_T'])
                cell_df['#CHR'] = 'chr1'
                cell_df['POS'] = mutation_positions
                read_count_list.append(cell_df)

        mutation_prob_matrix = compute_mutation_prob_matrix(read_count_list, reference_to_pass, error_rate, prior_mutation_prob=prior_mut)
        mutation_prob_values = mutation_prob_matrix.iloc[:, 2:]

        # Apply post-hoc filters (completeness, signal, proximity)
        filtered_values, filtered_positions, log = filter_mutation_prob_matrix(
            mutation_prob_values, genomic_positions, prior_mut
        )
        print(f"  {log['n_input']} → {log['n_after_completeness']} (completeness)"
              f" → {log['n_after_signal']} (signal)"
              f" → {log['n_after_proximity']} (proximity)")
        print(f"  NaN filled with prior: {log['n_nan_filled']}")

        output_file = f"{output_dir}/{error_rate:.9f}.csv"
        filtered_values.to_csv(output_file, sep=',', index=False, header=False)

    print(f"\nLast error rate ({error_rate:.9f}): {log['n_after_proximity']} variants x {num_cells} cells")
    return (
        error_rate,
        filtered_positions,
        filtered_values,
        log,
        mutation_prob_matrix,
        output_file,
    )


@app.cell
def __():
    return


if __name__ == "__main__":
    app.run()
