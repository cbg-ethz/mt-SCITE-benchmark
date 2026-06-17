"""Average MERLIN over random 30-variant subsets (m <= 30 = its documented tractable
regime) drawn from each VAF-filtered pool, giving one mean +/- SD row per pool.

For each pool (VAF>5% -> 42-variant pool, VAF>1% -> 38-variant pool) and each seed we
already ran MERLIN on a 30-variant subset (merlin_<tag>_rand30_seed<seed>/). Here we
score each converged subset tree -- norm cell-cell RMSE / purity / coverage
(compute_metrics) plus RF / triplet (compute_tree_distances.R) -- then average across
seeds. Output rows carry both the mean and the SD (<col>_sd) for error bars.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/aggregate_merlin_subsets.py \
        --out results/data_analysis/ludwig/merlin_subset_performance.csv
"""

import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compute_metrics_for_tree import compute_metrics
from cell_tree_utils import relabel_cells_to_samples
from assemble_method_performance import merlin_opt_gap

L = os.path.join(HERE, "..", "..", "..", "results", "data_analysis", "ludwig")
POOLS = [("MERLIN (VAF>5%, rand30)", "vaf5"), ("MERLIN (VAF>1%, rand30)", "vaf1")]
METRIC_COLS = ["norm_rmse", "purity", "coverage", "rf_norm", "triplet_norm"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file", default=os.path.join(L, "samples.csv"))
    ap.add_argument("--seeds", default="1,2,3")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--gt", default=os.path.join(L, "cell_trees", "ground_truth.newick"))
    ap.add_argument("--out", default=os.path.join(L, "merlin_subset_performance.csv"))
    args = ap.parse_args()
    seeds = [int(s) for s in args.seeds.split(",")]
    samples = pd.read_csv(args.samples_file)["sample"].tolist()

    per_seed, manifest = [], []
    for label, tag in POOLS:
        for s in seeds:
            d = os.path.join(L, f"merlin_{tag}_rand30_seed{s}")
            tree = os.path.join(d, "merlin_cell_tree_fromA.newick")
            if not os.path.exists(tree):
                print(f"  {tag} seed{s}: no converged perfect-phylogeny tree -> skipped")
                continue
            m = compute_metrics(tree, "cell", samples, f"{tag}_s{s}", root_at_bulk=True)
            sl = os.path.join(d, "cell_tree.newick")          # sample-labelled, for RF/triplet
            with open(tree) as fh, open(sl, "w") as out:
                out.write(relabel_cells_to_samples(fh.read(), samples))
            uid = f"{tag}_s{s}"
            per_seed.append({"pool": label, "uid": uid, "norm_rmse": m["norm_rmse"],
                             "purity": m["avg_purity"], "coverage": m["avg_coverage_multicell"],
                             "opt_gap": merlin_opt_gap(tree)})
            manifest.append({"method": uid, "group": "MERLIN", "kind": "cell", "newick": sl})

    if not per_seed:
        raise SystemExit("no converged MERLIN subset trees found; run the subset runs first")

    # RF / triplet for all subset trees in one R call
    man_path = os.path.join(L, "_merlin_subset_manifest.csv")
    td_path = os.path.join(L, "_merlin_subset_distances.csv")
    pd.DataFrame(manifest).to_csv(man_path, index=False)
    subprocess.run([args.rscript, os.path.join(HERE, "compute_tree_distances.R"),
                    man_path, args.gt, td_path], check=True)
    td = pd.read_csv(td_path)[["method", "rf_norm", "triplet_norm"]]

    ps = pd.DataFrame(per_seed).merge(td, left_on="uid", right_on="method", how="left")
    rows = []
    for label, _ in POOLS:
        g = ps[ps["pool"] == label]
        if g.empty:
            continue
        row = {"method": label, "group": "MERLIN", "n_seeds": len(g),
               "opt_gap": float(g["opt_gap"].mean())}   # mean gap; flags the bar if >1%
        for c in METRIC_COLS:
            row[c] = float(g[c].mean())
            row[c + "_sd"] = float(g[c].std(ddof=0))
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)
    pd.set_option("display.float_format", lambda v: f"{v:.3f}")
    print(out.to_string(index=False))
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
