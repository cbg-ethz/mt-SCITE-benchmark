import pandas as pd
import numpy as np
import os
import argparse
import shutil


def main():
    parser = argparse.ArgumentParser(
        description="Pick the best error rate by raw tree log-likelihood."
    )
    parser.add_argument("--tree_scores_file", type=str, required=True,
                        help="val_scores.txt produced by cv.py are already-normalised "
                             "tree_LL / star_LL")
    parser.add_argument("--star_tree_scores_file", type=str, required=True,
                        help="val_scores_star_trees.txt — raw star-tree log-likelihoods.")
    parser.add_argument("--output_dir", type=str, required=True,
                        help="Output directory to save the best tree file.")
    args = parser.parse_args()

    # Row 0 holds the candidate error rates as the column header line; rows 1..
    # hold one likelihood per CV fold per error rate.
    llq = pd.read_csv(args.tree_scores_file, header=None)
    star = pd.read_csv(args.star_tree_scores_file, header=None)

    # Recover raw tree log-likelihood by multiplying: tree_LL / star_LL.
    tree_ll = llq.iloc[1:, 1:].values * star.iloc[1:, 1:].values
    error_rates = llq.iloc[0, 1:].values

    mean_log_lik = np.mean(tree_ll, axis=0)
    sd_log_lik = np.std(tree_ll, axis=0)

    # Get ML tree.
    best_idx = int(np.argmax(mean_log_lik))
    best_error_rate = error_rates[best_idx]

    df = pd.DataFrame({
        "best_error_rate": [best_error_rate],
        "mean_likelihood": [float(mean_log_lik[best_idx])],
        "sd_likelihood": [float(sd_log_lik[best_idx])],
    })

    output_dir = args.output_dir
    os.makedirs(output_dir, exist_ok=True)

    best_tree_file_gv = os.path.join(output_dir, f"learned_{best_error_rate:6f}_0_0_map0.gv")
    best_tree_file_newick = os.path.join(output_dir, f"learned_{best_error_rate:6f}_0_0_map0.newick")

    new_tree_file_gv = os.path.join(output_dir, "best_learned_tree_1.gv")
    new_tree_file_newick = os.path.join(output_dir, "best_learned_tree_1.newick")
    new_error_rate_file = os.path.join(output_dir, "best_error_rate_1.csv")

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
