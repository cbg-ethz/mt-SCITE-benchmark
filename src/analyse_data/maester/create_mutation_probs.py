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
def __(num_cells, num_mutations):
    num_cells, num_mutations 
    return


@app.cell
def __():
    prior_mut = 10.0 / 16600
    return (prior_mut,)


@app.cell
def __(mo):
    mo.md(r"""## Reference """)
    return


@app.cell
def __(pd):
    reference = "results/data_analysis/maester/ref.csv"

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
def __(mutation_positions, read_counts_array, reference_to_pass):
    # --- Drop sites with unknown reference base (N) ---                                     
    # For MAESTER data this is a no-op because references are always A/C/G/T.
    valid_ref_mask = reference_to_pass.isin(['A', 'C', 'G', 'T'])                            
    n_dropped = int((~valid_ref_mask).sum())                                                 
    if n_dropped > 0:                                                                        
              print(f"Dropping {n_dropped} sites with unknown reference base (N)")                 
    filtered_reference = reference_to_pass[valid_ref_mask].reset_index(drop=True)            
    filtered_read_counts = read_counts_array[:, valid_ref_mask.values, :]                   
    filtered_positions = [p for p, v in zip(mutation_positions, valid_ref_mask) if v]        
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
def __(
    compute_mutation_prob_matrix,
    error_rates,
    filtered_positions,
    mutation_positions,
    n_dropped,
    num_cells,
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
        for i in range(num_cells):
                # Create a DataFrame for each cell's read counts with required columns
                cell_df = pd.DataFrame(read_counts_array[i], columns=['Count_A', 'Count_C', 'Count_G', 'Count_T'])
                cell_df['#CHR'] = 'chr1'  # Placeholder chromosome identifier
                cell_df['POS'] = mutation_positions  # 
                read_count_list.append(cell_df)


        # Call the compute_mutation_prob_matrix function
        mutation_prob_matrix = compute_mutation_prob_matrix(read_count_list, reference_to_pass, error_rate, prior_mutation_prob=prior_mut)

        # Drop the #CHR and POS columns, keeping only numerical values for mutation probabilities
        mutation_prob_values = mutation_prob_matrix.iloc[:, 2:]  # Skip the first two columns (#CHR, POS)

        # --- Replace NaN (from zero-read cells) with the prior ---                          
        # With no reads, the posterior P(mutation) equals the prior.
        n_nan = int(mutation_prob_values.isna().sum().sum())
        # --- Diagnose NaN pattern ---                                                       
        if n_nan > 0:
                  nan_per_site = mutation_prob_values.isna().sum(axis=1)  # across cells           
                  nan_per_cell = mutation_prob_values.isna().sum(axis=0)  # across sites           
                  sites_with_nan = int((nan_per_site > 0).sum())
                  cells_with_nan = int((nan_per_cell > 0).sum())                                   
                  print(f"  NaN pattern: {sites_with_nan}/{mutation_prob_values.shape[0]} sites affected, ", f"{cells_with_nan}/{mutation_prob_values.shape[1]} cells affected")
                  if sites_with_nan > 0:                                                           
                      worst_sites = nan_per_site.nlargest(5)
                      print(f"  Top sites by NaN count: {dict(worst_sites)}")                      
                  if cells_with_nan > 0:                                                           
                      worst_cells = nan_per_cell.nlargest(5)                                       
                      print(f"  Top cells by NaN count: {dict(worst_cells)}")   
        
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
        cells_with_nan,
        error_rate,
        i,
        mutation_prob_matrix,
        mutation_prob_values,
        n_nan,
        nan_per_cell,
        nan_per_site,
        output_file,
        read_count_list,
        sites_with_nan,
        worst_cells,
        worst_sites,
    )


@app.cell
def __():
    return


if __name__ == "__main__":
    app.run()
