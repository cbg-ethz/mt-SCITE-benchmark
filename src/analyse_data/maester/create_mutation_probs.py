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
def __():
    # === CONFIG: switch between variant sets ===
    # "26_variants" — authors' published 26 variants (validation)
    # "relaxed"     — all quality-filtered variants for mt-SCITE (50% germline)
    # "strict"      — strict germline (90%) + clone size (n10 >= 5) for mt-SCITE
    VARIANT_SET = "strict"

    DATA_DIR = "results/data_analysis/maester"
    configs = {
        "26_variants": {
            "read_counts": f"{DATA_DIR}/read_counts.npy",
            "reference":   f"{DATA_DIR}/ref.csv",
            "positions":   f"{DATA_DIR}/pos.csv",
            "output_dir":  f"{DATA_DIR}/mutation_prob_matrices/n_26_variants",
        },
        "relaxed": {
            "read_counts": f"{DATA_DIR}/read_counts_mtscite.npy",
            "reference":   f"{DATA_DIR}/ref_mtscite.csv",
            "positions":   f"{DATA_DIR}/pos_mtscite.csv",
            "output_dir":  f"{DATA_DIR}/mutation_prob_matrices/relaxed_filters",
        },
        "strict": {
            "read_counts": f"{DATA_DIR}/read_counts_mtscite_2.npy",
            "reference":   f"{DATA_DIR}/ref_mtscite_2.csv",
            "positions":   f"{DATA_DIR}/pos_mtscite_2.csv",
            "output_dir":  f"{DATA_DIR}/mutation_prob_matrices/strict_filters",
        },
    }
    cfg = configs[VARIANT_SET]
    print(f"Variant set: {VARIANT_SET}")
    print(f"  read_counts: {cfg['read_counts']}")
    print(f"  output_dir:  {cfg['output_dir']}")
    return DATA_DIR, VARIANT_SET, cfg, configs


@app.cell
def __(cfg, np):
    read_counts_array = np.load(cfg["read_counts"])
    num_cells, num_mutations, num_states = read_counts_array.shape
    print(f"Loaded: {num_cells} cells x {num_mutations} variants x {num_states} bases")
    return num_cells, num_mutations, num_states, read_counts_array


@app.cell
def __():
    prior_mut = 10.0 / 16600
    return (prior_mut,)


@app.cell
def __(cfg, pd):
    reference = pd.read_table(cfg["reference"], delimiter=",")
    reference_to_pass = pd.Series(reference["x"])
    return reference, reference_to_pass


@app.cell
def __(cfg, np, pd):
    positions_df = pd.read_csv(cfg["positions"])
    genomic_positions = positions_df["x"].values.astype(int)
    print(f"Positions: {len(genomic_positions)} (range {np.min(genomic_positions)}-{np.max(genomic_positions)})")
    return genomic_positions, positions_df


@app.cell
def __():
    # --- Drop sites with unknown reference base (N) ---                                     
    # For MAESTER data this is a no-op because references are always A/C/G/T.
    #valid_ref_mask = reference_to_pass.isin(['A', 'C', 'G', 'T'])                            
    #n_dropped = int((~valid_ref_mask).sum())                                                 
    #if n_dropped > 0:                                                                        
    #          print(f"Dropping {n_dropped} sites with unknown reference base (N)")                 
    #filtered_reference = reference_to_pass[valid_ref_mask].reset_index(drop=True)            
    #filtered_read_counts = read_counts_array[:, valid_ref_mask.values, :]                   
    #filtered_positions = [p for p, v in zip(genomic_positions, valid_ref_mask) if v]
    return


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
def __(cfg):
    import os as _os
    output_dir = cfg["output_dir"]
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

        filtered_values, filtered_positions, log = filter_mutation_prob_matrix(
            mutation_prob_values, genomic_positions, prior_mut
        )
        logs[error_rate] = log

        output_file = f"{output_dir}/{error_rate:.9f}.csv"
        filtered_values.to_csv(output_file, sep=' ', index=False, header=False)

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
def __():
    import seaborn as sns
    import matplotlib.pyplot as plt
    # Generate 13 distinct colors
    palette = sns.color_palette("husl", 14)

    # Display the palette
    sns.palplot(palette)
    plt.show()
    return palette, plt, sns


@app.cell
def __(plt, sns):
    colors = sns.color_palette("tab10", 10)
    sns.palplot(colors)
    plt.show()
    return (colors,)


@app.cell
def __(plt, sns):
    colors_ = sns.color_palette("Set3", 11)
    sns.palplot(colors_)
    plt.show()
    return (colors_,)


@app.cell
def __(plt, sns):
    colors_l = sns.color_palette("Paired", 20)[1, 9:10]
    sns.palplot(colors_l)
    plt.show()
    return (colors_l,)


@app.cell
def __():
    return


if __name__ == "__main__":
    app.run()
