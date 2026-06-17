"""Supplement figure: Robinson-Foulds and triplet distance to the ground-truth tree,
in the same benchmark style as the main performance figure.

Reads method_performance.csv (which carries the merged rf_norm / triplet_norm columns
from compute_tree_distances.R) and draws two panels -- normalised RF and normalised
triplet distance -- via the shared plot_metrics() (family ordering/colours, dashed-red
optimal line at 0, hatched N/A bars). PNG + PDF.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/plot_tree_distances.py \
        --csv results/data_analysis/ludwig/method_performance.csv \
        --out results/data_analysis/ludwig/tree_distances.png
"""

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_method_performance import plot_metrics

# both distances: 0 = identical to ground truth, lower = better
METRICS = [
    ("rf_norm", "Normalised Robinson-Foulds distance", 0.0),
    ("triplet_norm", "Normalised triplet distance", 0.0),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", default="results/data_analysis/ludwig/method_performance.csv")
    ap.add_argument("--out", default="results/data_analysis/ludwig/tree_distances.png")
    args = ap.parse_args()
    df = pd.read_csv(args.csv)
    missing = [c for c, _, _ in METRICS if c not in df.columns]
    if missing:
        raise SystemExit(f"{args.csv} lacks {missing}; run compute_tree_distances.R + "
                         "assemble_method_performance.py first.")
    plot_metrics(df, METRICS, args.out)


if __name__ == "__main__":
    main()
