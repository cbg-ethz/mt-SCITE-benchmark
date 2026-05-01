import numpy as np
import pandas as pd


def filter_mutation_prob_matrix(mutation_prob_values, genomic_positions, prior_mut,
                                 min_completeness=0.5, mutation_threshold=0.9,
                                 min_cells_with_mutation=2, min_distance=4,
                                 references=None):
    """
    Post-hoc filtering of a mutation probability matrix, analogous to the
    flt_pmat() pipeline in compute_mutations_probabilities_YFV2001_and_run_mtSCITE.ipynb.

    Parameters
    ----------
    mutation_prob_values : pd.DataFrame
        Rows = variants, columns = cells. May contain NaN (zero-read cells).
    genomic_positions : np.ndarray
        MT genome coordinate for each row (same length as mutation_prob_values).
    prior_mut : float
        Prior P(mutation), used to fill NaN after completeness filter.
    min_completeness : float
        Drop variants with NaN fraction > this (default 0.5).
    mutation_threshold : float
        P(mutation) threshold for the signal filter (default 0.9).
    min_cells_with_mutation : int
        Minimum number of cells exceeding mutation_threshold (default 2).
    min_distance : int
        Minimum bp distance between retained variants (default 4).
    references : np.ndarray or list, optional
        Reference base per variant (same length as mutation_prob_values).
        If provided, filtered in parallel and returned as filter_log["filtered_references"].

    Returns
    -------
    filtered_values : pd.DataFrame
        Filtered and NaN-filled mutation probability matrix.
    filtered_positions : np.ndarray
        Genomic positions of retained variants.
    filter_log : dict
        Counts at each filtering stage. If `references` was provided, also
        contains "filtered_references" (np.ndarray aligned with filtered_positions).
    """
    genomic_positions = np.asarray(genomic_positions)
    references_arr = np.asarray(references) if references is not None else None
    n_input = mutation_prob_values.shape[0]
    n_cells = mutation_prob_values.shape[1]

    # --- Filter 1: drop variants with >50% NaN ---
    nan_per_site = mutation_prob_values.isna().sum(axis=1)
    max_nan = n_cells * min_completeness
    completeness_mask = nan_per_site <= max_nan
    mutation_prob_values = mutation_prob_values.loc[completeness_mask].reset_index(drop=True)
    genomic_positions = genomic_positions[completeness_mask.values]
    if references_arr is not None:
        references_arr = references_arr[completeness_mask.values]
    n_after_completeness = mutation_prob_values.shape[0]

    # Fill remaining NaN with prior
    n_nan_filled = int(mutation_prob_values.isna().sum().sum())
    mutation_prob_values = mutation_prob_values.fillna(prior_mut)

    # Cap exact 1.0 to 0.99999 (avoids log(1-p) = -inf in mt-SCITE likelihood)
    n_ones_capped = int((mutation_prob_values == 1.0).sum().sum())
    mutation_prob_values = mutation_prob_values.replace(1.0, 0.99999)

    # --- Filter 2: require P(mutation) > threshold in >= min_cells cells ---
    n_cells_above = (mutation_prob_values.values > mutation_threshold).sum(axis=1)
    signal_mask = n_cells_above >= min_cells_with_mutation
    mutation_prob_values = mutation_prob_values.loc[signal_mask].reset_index(drop=True)
    genomic_positions = genomic_positions[signal_mask]
    if references_arr is not None:
        references_arr = references_arr[signal_mask]
    n_after_signal = mutation_prob_values.shape[0]

    # --- Filter 3: remove clustered positions (within min_distance bp) ---
    if len(genomic_positions) > 0:
        sorted_idx = np.argsort(genomic_positions)
        sorted_pos = genomic_positions[sorted_idx]
        keep_sorted = np.ones(len(sorted_pos), dtype=bool)
        for j in range(len(sorted_pos) - 1):
            if sorted_pos[j + 1] - sorted_pos[j] <= min_distance:
                keep_sorted[j] = False
                keep_sorted[j + 1] = False
        # Map back to original ordering
        keep_mask = np.zeros(len(genomic_positions), dtype=bool)
        keep_mask[sorted_idx[keep_sorted]] = True
        mutation_prob_values = mutation_prob_values.loc[keep_mask].reset_index(drop=True)
        genomic_positions = genomic_positions[keep_mask]
        if references_arr is not None:
            references_arr = references_arr[keep_mask]

    n_after_proximity = mutation_prob_values.shape[0]

    filter_log = {
        "n_input": n_input,
        "n_after_completeness": n_after_completeness,
        "n_nan_filled": n_nan_filled,
        "n_ones_capped": n_ones_capped,
        "n_after_signal": n_after_signal,
        "n_after_proximity": n_after_proximity,
    }
    if references_arr is not None:
        filter_log["filtered_references"] = references_arr

    return mutation_prob_values, genomic_positions, filter_log
