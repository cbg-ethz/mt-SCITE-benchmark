"""Phase 6: cell-cell distance RMSE of inferred mt-SCITE trees vs the Ludwig
ground-truth subcloning pedigree.

For each error rate, parse the mt-SCITE `_map0.gv` (produced with `-a`) into a
mutation tree + per-cell attachments (`parse_scite_attachment_gv`, ported from the
rev-simulation method-comparison notebook), compute the inferred cell-cell distance
matrix, and compare it to the pedigree ground-truth distance matrix (same 67
samples, same column order).

UNITS CAVEAT: the inferred distance is in mutation-tree edges, the ground truth in
pedigree (generation) edges -- different units. So besides the raw RMSE we report
a mean-normalised RMSE (each matrix divided by its off-diagonal mean) and the
Spearman/Pearson correlation of the off-diagonal entries, which are scale-invariant
and the more honest agreement metrics here.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/compute_cell_cell_rmse_ludwig.py \
        --trees-dir results/data_analysis/ludwig/trees \
        --samples-file results/data_analysis/ludwig/mutation_prob_matrices_germline_filtered/samples.csv \
        --rates 0.000600801 0.002305571 0.013851887
"""

import argparse
import os

import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import spearmanr, pearsonr

from cell_cell_distance import cell_cell_distance_from_mutation_tree
from ludwig_ground_truth_pedigree import ground_truth_distance


def parse_scite_attachment_gv(path):
    """Parse a SCITE/mt-SCITE `.gv` produced with `-a`.

    Mutation-tree edges are `int -> int`; cell-attachment edges are `int -> s<idx>`
    (0-based cell index). Returns (mutation tree: nx.DiGraph, attachments: int array
    where attachments[i] = mutation node cell s<i> attaches to).  Ported verbatim
    from src/method_comparison/marimo-plot-method-comparison_cell.py (rev-simulation).
    """
    tree = nx.DiGraph()
    cell_to_node = {}
    with open(path) as fh:
        for raw in fh:
            line = raw.strip().rstrip(";")
            if "->" not in line:
                continue
            src, _, tgt = line.partition("->")
            src, tgt = src.strip(), tgt.strip()
            if tgt.startswith("s"):
                cell_to_node[int(tgt[1:])] = int(src)
            else:
                tree.add_edge(int(src), int(tgt))
    n_cells = max(cell_to_node) + 1 if cell_to_node else 0
    attachments = np.array([cell_to_node[i] for i in range(n_cells)], dtype=int)
    return tree, attachments


def offdiag(M):
    iu = np.triu_indices(M.shape[0], k=1)
    return M[iu]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--trees-dir", required=True)
    ap.add_argument("--samples-file", required=True)
    ap.add_argument("--rates", nargs="+", required=True)
    args = ap.parse_args()

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    n = len(samples)

    # ground-truth pedigree distance (same sample order)
    D_gt, _, _, _, _ = ground_truth_distance(samples)
    gt_off = offdiag(D_gt).astype(float)

    rows = []
    for rate in args.rates:
        gv = os.path.join(args.trees_dir, f"tree_{rate}_map0.gv")
        if not os.path.exists(gv):
            print(f"  MISSING: {gv}"); continue
        tree, attachments = parse_scite_attachment_gv(gv)
        if len(attachments) != n:
            print(f"  WARNING e={rate}: {len(attachments)} attachments != {n} samples")
        D_inf = cell_cell_distance_from_mutation_tree(tree, attachments)
        np.save(os.path.join(args.trees_dir, f"inferred_cell_cell_distance_{rate}.npy"), D_inf)

        inf_off = offdiag(D_inf).astype(float)
        # raw RMSE
        rmse_raw = float(np.sqrt(np.mean((inf_off - gt_off) ** 2)))
        # mean-normalised RMSE (scale-invariant): divide each by its off-diagonal mean
        inf_n = inf_off / inf_off.mean() if inf_off.mean() > 0 else inf_off
        gt_n = gt_off / gt_off.mean() if gt_off.mean() > 0 else gt_off
        rmse_norm = float(np.sqrt(np.mean((inf_n - gt_n) ** 2)))
        sp = float(spearmanr(inf_off, gt_off).correlation)
        pe = float(pearsonr(inf_off, gt_off)[0])
        rows.append({
            "error_rate": float(rate),
            "n_mut_nodes": tree.number_of_nodes(),
            "inf_dist_mean": inf_off.mean(),
            "inf_dist_max": inf_off.max(),
            "rmse_raw": rmse_raw,
            "rmse_mean_normalised": rmse_norm,
            "spearman": sp,
            "pearson": pe,
        })

    res = pd.DataFrame(rows).sort_values("rmse_mean_normalised")
    out = os.path.join(args.trees_dir, "cell_cell_rmse_vs_pedigree.csv")
    res.to_csv(out, index=False)
    pd.set_option("display.float_format", lambda v: f"{v:.4f}")
    print(f"Ground-truth pedigree: off-diagonal mean {gt_off.mean():.2f}, max {gt_off.max():.0f}")
    print(res.to_string(index=False))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
