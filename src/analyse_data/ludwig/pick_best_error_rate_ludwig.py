"""Select the best error rate from the parallel cv_parallel.py output (Strategy 5).

cv_parallel.py writes `val_scores.txt` ALREADY normalised (learned-tree LL / star-tree
LL) with a header row of error rates plus a trailing `rep` column, and one column of
all-NaN for any error rate whose filtered matrix had < 7 variants (mt-SCITE skipped it).

This differs from the layout `src/learn_error_rates/pick_best_error_rate_5.py` expects
(headerless, and it re-divides by the star scores -> would double-normalise here), so we
implement Strategy 5's rule directly: for each error rate, take the mean normalised
LL-quotient across all folds x reps, and pick the error rate with the MINIMUM mean
(smaller quotient = learned tree beats the star tree by more).

Outputs in --output-dir:
    best_error_rate_5.csv        best_error_rate, mean_likelihood, sd_likelihood
    error_rate_ranking.csv       every error rate ranked by mean (with sd, n)

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/pick_best_error_rate_ludwig.py \
        --tree-scores-file results/data_analysis/ludwig/cv_output/val_scores.txt \
        --output-dir results/data_analysis/ludwig/cv_output
"""

import argparse
import os

import numpy as np
import pandas as pd


def select_best_error_rate(tree_scores_file, star_scores_file=None):
    """Return (ranking_df, best_row) from a cv_parallel val_scores.txt.

    If `star_scores_file` is given (the run was un-normalised), the normalised
    LL-quotient tree/star is computed here; otherwise `tree_scores_file` is taken
    to already hold normalised quotients.
    """
    dat = pd.read_csv(tree_scores_file)  # header row = error rates + 'rep'
    if "rep" in dat.columns:
        dat = dat.drop(columns=["rep"])
    dat = dat.apply(pd.to_numeric, errors="coerce")

    if star_scores_file is not None:
        star = pd.read_csv(star_scores_file)
        if "rep" in star.columns:
            star = star.drop(columns=["rep"])
        star = star.apply(pd.to_numeric, errors="coerce")
        # tree/star elementwise (both LLs negative -> positive quotient; lower=better)
        dat = dat[star.columns] / star  # align columns by label

    # Columns are error-rate strings; values are normalised LL quotients.
    # Drop error rates with no usable scores (e.g. < 7 variants -> all NaN).
    dat = dat.dropna(axis=1, how="all")

    means = dat.mean(axis=0, skipna=True)
    stds = dat.std(axis=0, skipna=True)
    counts = dat.notna().sum(axis=0)

    ranking = (
        pd.DataFrame(
            {
                "error_rate": means.index.astype(float),
                "mean_norm_ll": means.values,
                "sd_norm_ll": stds.values,
                "n_scores": counts.values,
            }
        )
        .sort_values("mean_norm_ll")
        .reset_index(drop=True)
    )
    best_row = ranking.iloc[0]
    return ranking, best_row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree-scores-file", required=True)
    parser.add_argument("--star-scores-file", default=None,
                        help="star-tree scores (needed if the CV was un-normalised)")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    ranking, best = select_best_error_rate(args.tree_scores_file, args.star_scores_file)
    os.makedirs(args.output_dir, exist_ok=True)

    ranking.to_csv(
        os.path.join(args.output_dir, "error_rate_ranking.csv"), index=False
    )
    pd.DataFrame(
        {
            "best_error_rate": [best["error_rate"]],
            "mean_likelihood": [best["mean_norm_ll"]],
            "sd_likelihood": [best["sd_norm_ll"]],
        }
    ).to_csv(os.path.join(args.output_dir, "best_error_rate_5.csv"), index=False)

    pd.set_option("display.float_format", lambda v: f"{v:.6g}")
    print("Error rates ranked by mean normalised LL-quotient (lower = better):")
    print(ranking.to_string(index=False))
    print(
        f"\nBest error rate: {best['error_rate']:.9f}  "
        f"(mean {best['mean_norm_ll']:.3e}, sd {best['sd_norm_ll']:.3e}, "
        f"n={int(best['n_scores'])})"
    )


if __name__ == "__main__":
    main()
