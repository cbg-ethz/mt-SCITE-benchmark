import pandas as pd
import numpy as np
import os
import argparse
import shutil


def main():
    parser = argparse.ArgumentParser(
        description="Pick the best error rate by likelihood quotient (LLQ = tree_LL / star_LL)."
    )
    parser.add_argument("--tree_scores_file", type=str, required=True,
                        help="val_scores.txt produced by cv.py is already normalised, because this leads to optimal performance.")
    parser.add_argument("--star_tree_scores_file", type=str, required=False,
                        help="Unused; accepted for snakemake-rule compatibility.")
    parser.add_argument("--output_dir", type=str, required=True,
                        help="Output directory to save the best tree file.")
    args = parser.parse_args()

    # val_scores.txt is already the LLQ. Row 0 holds the candidate error rates;
    # rows 1.. hold one LLQ per CV fold per error rate.
    llq = pd.read_csv(args.tree_scores_file, header=None)

    error_rates = llq.iloc[0, 1:].values
    mean_llq = np.mean(llq.iloc[1:, 1:], axis=0)
    sd_llq = np.std(llq.iloc[1:, 1:], axis=0)

    # tree_LL and star_LL are both negative log-likelihoods, so LLQ > 0;
    # smaller LLQ = tree_LL closer to 0 = better fit, so argmin.
    best_idx = int(np.argmin(mean_llq))
    best_error_rate = error_rates[best_idx]

    df = pd.DataFrame({
        "best_error_rate": [best_error_rate],
        "mean_likelihood": [float(mean_llq.iloc[best_idx])],
        "sd_likelihood": [float(sd_llq.iloc[best_idx])],
    })

    output_dir = args.output_dir
    os.makedirs(output_dir, exist_ok=True)

    best_tree_file_gv = os.path.join(output_dir, f"learned_{best_error_rate:6f}_0_0_map0.gv")
    best_tree_file_newick = os.path.join(output_dir, f"learned_{best_error_rate:6f}_0_0_map0.newick")

    new_tree_file_gv = os.path.join(output_dir, "best_learned_tree_5.gv")
    new_tree_file_newick = os.path.join(output_dir, "best_learned_tree_5.newick")
    new_error_rate_file = os.path.join(output_dir, "best_error_rate_5.csv")

    if os.path.exists(best_tree_file_gv):
        shutil.copy(best_tree_file_gv, new_tree_file_gv)
        print(f"Copied best tree file to {new_tree_file_gv}")

    if os.path.exists(best_tree_file_newick):
        shutil.copy(best_tree_file_newick, new_tree_file_newick)
        print(f"Copied best tree file to {new_tree_file_newick}")

        df.to_csv(new_error_rate_file, index=False)
        print(f"Written best error rate and likelihood to {new_error_rate_file}")
    else:
        print(f"Best tree file not found: {best_tree_file_newick}")


if __name__ == "__main__":
    main()
