"""Assemble the Ludwig method-performance table from each method's inferred tree.

Single source of truth for the comparison figure: a registry of methods, each
pointing at its best tree, scored identically via compute_metrics_for_tree. Cell
trees (NJ / UPGMA / MERLIN) are re-rooted at the bulk founder so node purity /
coverage are comparable to the germline-rooted mutation trees (mt-SCITE / SCITE).
Methods whose tree cannot be built (MERLIN on all 44 -> no perfect phylogeny, since
the ancestral variants violate the infinite-sites assumption) are recorded as a row
of NaN (rendered N/A in the figure).

Output columns: method, group, kind, norm_rmse, purity, coverage (+ spearman,
pearson, frac_pure for the record). 'purity' = avg node purity, 'coverage' =
avg multi-cell-clone coverage.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/assemble_method_performance.py \
        --out results/data_analysis/ludwig/method_performance.csv
"""

import argparse
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compute_metrics_for_tree import compute_metrics, cell_tree_key, DEFAULT_CELL_TREES_DIR

HERE = os.path.dirname(os.path.abspath(__file__))


def merlin_opt_gap(tree_path):
    """Gurobi optimality gap (fraction; 0 = converged, NaN = unknown) parsed from the
    merlin_run.log next to a MERLIN tree -- flags runs that hit the time limit."""
    log = os.path.join(os.path.dirname(tree_path), "merlin_run.log")
    if not os.path.exists(log):
        return float("nan")
    with open(log, errors="ignore") as fh:
        txt = fh.read()
    m = re.findall(r"gap\s+([\d.]+)%", txt)
    if m:
        return float(m[-1]) / 100.0
    return 0.0 if "Optimal solution found" in txt else float("nan")
L = os.path.join(HERE, "..", "..", "..", "results", "data_analysis", "ludwig")
SAMPLES = os.path.join(L, "mutation_prob_matrices_published44", "samples.csv")

# (label, group, kind, tree path, root_at_bulk) -- in figure order.
# MERLIN cell trees use the binary A-matrix newick (merlin_cell_tree_fromA.newick),
# NOT the fractional U-matrix.
REGISTRY = [
    ("mt-SCITE (no filter)", "mt-SCITE", "mutation",
     f"{L}/trees_published44_nofilter/tree_0.005455595_map0.gv", False),
    ("mt-SCITE (P(mut) filter)", "mt-SCITE", "mutation",
     f"{L}/trees_published44_bulkprob90_max0.1/tree_0.002636651_map0.gv", False),
    ("mt-SCITE (VAF>5%)", "mt-SCITE", "mutation",
     f"{L}/trees_published42_vaf5_nofilter/tree_0.002636651_map0.gv", False),
    ("mt-SCITE (VAF>1%)", "mt-SCITE", "mutation",
     f"{L}/trees_published38_vaf1_nofilter/tree_0.003792690_map0.gv", False),
    ("SCITE (no filter)", "SCITE", "mutation",
     f"{L}/baselines_published44/scite_ml0.gv", False),
    ("SCITE (VAF>5%)", "SCITE", "mutation",
     f"{L}/baselines_published42_bulkvaf5/scite_ml0.gv", False),
    ("SCITE (VAF>1%)", "SCITE", "mutation",
     f"{L}/baselines_published38_bulkvaf1/scite_ml0.gv", False),
    ("MERLIN (all 44)", "MERLIN", "cell",
     f"{L}/merlin_published44/merlin_cell_tree_fromA.newick", True),
    ("MERLIN (VAF>5%)", "MERLIN", "cell",
     f"{L}/baselines_published42_bulkvaf5/merlin_cell_tree_fromA.newick", True),
    ("MERLIN (VAF>1%)", "MERLIN", "cell",
     f"{L}/baselines_published38_bulkvaf1/merlin_cell_tree_fromA.newick", True),
    ("NJ", "distance", "cell", f"{L}/baselines_published44/nj_collapsed.newick", True),
    ("UPGMA", "distance", "cell", f"{L}/baselines_published44/upgma_collapsed.newick", True),
]

# MERLIN A-matrix newicks are produced by:
#   software/MERLIN/src/A_matrix_to_newick.py -m <dir>/merlin_Amatrix.csv -o <dir>/merlin_cell_tree_fromA.newick
# (only succeeds when the A-matrix is a perfect phylogeny).


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file", default=SAMPLES)
    ap.add_argument("--out", default=os.path.join(L, "method_performance.csv"))
    ap.add_argument("--tree-distances", default=os.path.join(L, "tree_distances.csv"),
                    help="RF/triplet distances (from compute_tree_distances.R) to merge in")
    ap.add_argument("--merlin-subsets", default=os.path.join(L, "merlin_subset_performance.csv"),
                    help="averaged MERLIN 30-variant-subset rows (mean +/- SD) to append")
    args = ap.parse_args()

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    rows = []
    for label, group, kind, path, root_at_bulk in REGISTRY:
        base = dict(method=label, group=group, kind=kind,
                    opt_gap=merlin_opt_gap(path) if group == "MERLIN" else float("nan"))
        if not os.path.exists(path):
            print(f"  {label}: tree MISSING ({path}) -> N/A")
            rows.append({**base, "norm_rmse": float("nan"), "purity": float("nan"),
                         "coverage": float("nan"), "note": "tree not found"})
            continue
        try:
            # cell-cell distance read from the committed cell_trees/<key>.newick
            # (same tree used for RF/triplet); falls back to on-the-fly if absent
            dist_newick = os.path.join(DEFAULT_CELL_TREES_DIR, cell_tree_key(label) + ".newick")
            m = compute_metrics(path, kind, samples, label, root_at_bulk=root_at_bulk,
                                dist_newick=dist_newick)
            rows.append({**base, "norm_rmse": m["norm_rmse"],
                         "purity": m["avg_purity"], "coverage": m["avg_coverage_multicell"],
                         "spearman": m["spearman"], "pearson": m["pearson"],
                         "frac_pure": m["frac_pure"], "rooting": m["rooting"], "note": ""})
            print(f"  {label}: rmse={m['norm_rmse']:.3f} purity={m['avg_purity']:.3f} "
                  f"cov={m['avg_coverage_multicell']:.3f}")
        except Exception as e:
            print(f"  {label}: NO VALID TREE -> N/A ({type(e).__name__}: {e})")
            rows.append({**base, "norm_rmse": float("nan"), "purity": float("nan"),
                         "coverage": float("nan"), "note": f"no valid tree: {e}"})

    df = pd.DataFrame(rows)

    # merge RF / triplet tree distances (from compute_tree_distances.R), if present
    show = ["method", "group", "norm_rmse", "purity", "coverage"]
    if os.path.exists(args.tree_distances):
        td = pd.read_csv(args.tree_distances)
        keep = [c for c in ["method", "n_splits", "rf", "rf_norm", "triplet", "triplet_norm"]
                if c in td.columns]
        df = df.merge(td[keep], on="method", how="left")
        show += ["rf_norm", "triplet_norm"]
        print(f"  merged tree distances from {args.tree_distances}")
    else:
        print(f"  (no tree distances at {args.tree_distances}; run compute_tree_distances.R first)")

    # append averaged MERLIN-on-30-variant-subset rows (mean +/- SD), if present
    if os.path.exists(args.merlin_subsets):
        sub = pd.read_csv(args.merlin_subsets)
        df = pd.concat([df, sub], ignore_index=True)
        print(f"  appended {len(sub)} averaged MERLIN-subset rows from {args.merlin_subsets}")

    df.to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")
    print(df[[c for c in show if c in df.columns]].to_string(index=False))


if __name__ == "__main__":
    main()
