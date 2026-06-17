"""Compute the three method-comparison metrics for ONE inferred tree.

Reuses the existing Ludwig metric machinery so SCITE/MERLIN baseline runs (original
vs. bulk-VAF-filtered) are scored identically to the headline table:

  * cell-cell distance RMSE vs the pedigree (Spearman / Pearson / mean-normalised
    RMSE) -- mutation trees use attachment distances, cell trees use topological
    leaf distances.
  * node purity (avg, fraction 100% pure) and clonal coverage (all non-bulk clones
    and multi-cell clones only) -- from compute_purity_coverage_published44.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/compute_metrics_for_tree.py \
        --tree <path.gv|path.newick> --kind {mutation,cell} \
        --samples-file <samples.csv> --label <name> [--root-at-bulk]
"""

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compute_cell_cell_rmse_ludwig as mut_rmse        # parse_scite_attachment_gv
import compute_purity_coverage_published44 as pc
from cell_tree_utils import (
    tree_attachments_to_cell_newick, relabel_cells_to_samples, cell_topological_offdiag,
)

# committed cell-tree artifacts (written by export_ground_truth_tree.py /
# export_method_cell_trees.py)
_L = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                  "..", "..", "..", "results", "data_analysis", "ludwig")
DEFAULT_GT_CELL = os.path.join(_L, "ground_truth_cell_tree.newick")
DEFAULT_CELL_TREES_DIR = os.path.join(_L, "cell_trees")


def cell_tree_key(label):
    """Filename key for a method's committed cell tree (shared by the exporter and
    the assembler so they agree on cell_trees/<key>.newick)."""
    return re.sub(r"[^0-9A-Za-z]+", "_", label).strip("_")


def method_cell_newick(tree_path, kind, samples):
    """Cell-tree Newick (sample-name leaves) for one method: mt-SCITE/SCITE mutation
    trees are converted (cells -> pendant leaves); NJ/UPGMA/MERLIN cell trees are
    relabelled cellN -> sample names."""
    if kind == "mutation":
        tree, attach = mut_rmse.parse_scite_attachment_gv(tree_path)
        return tree_attachments_to_cell_newick(tree, attach, samples)
    with open(tree_path) as fh:
        return relabel_cells_to_samples(fh.read(), samples)


def compute_metrics(tree_path, kind, samples, label, root_at_bulk=False,
                    gt_cell_newick=DEFAULT_GT_CELL, dist_newick=None):
    """Score one tree against the ground-truth CELL tree. Returns a dict of metrics.

    Cell-cell distance is the TOPOLOGICAL path length (edge counts) between sample
    leaves on the cell tree -- both the ground truth and each method are on a common
    sample-name leaf set, so the GT polytomy is handled by edges rather than node
    sharing. Purity/coverage still use the native tree structure.

    Distance source: if `dist_newick` is given and exists, the method's cell-cell
    distance is read from that committed cell-tree Newick (cell_trees/<key>.newick) so
    the distance and the RF/triplet comparison use the SAME tree; otherwise the cell
    tree is rebuilt on the fly from `tree_path` (identical result).

    kind: 'mutation' (mt-SCITE/SCITE .gv) or 'cell' (NJ/UPGMA/MERLIN .newick).
    For cell trees, root_at_bulk re-roots at the two bulk leaves (cell1/cell2) for the
    purity/coverage computation. Raises whatever the loaders raise (e.g. ValueError if
    a MERLIN A-matrix is not a perfect phylogeny) -- callers wanting an N/A row catch it.
    """
    clones = [pc.clone_of(s) for s in samples]
    # ground-truth cell-cell distances: edge counts on the GT cell tree
    with open(gt_cell_newick) as fh:
        gt_off = cell_topological_offdiag(fh.read(), samples)

    # method cell-cell distances: edge counts on the method's cell tree -- prefer the
    # committed cell_trees/<key>.newick artifact, else rebuild on the fly
    if dist_newick and os.path.exists(dist_newick):
        with open(dist_newick) as fh:
            inf_text = fh.read()
    else:
        inf_text = method_cell_newick(tree_path, kind, samples)
    inf_off = cell_topological_offdiag(inf_text, samples)

    if kind == "mutation":
        tree, _ = mut_rmse.parse_scite_attachment_gv(tree_path)
        G, nc, cc = pc.from_mutation_tree(tree_path, clones)
        n_nodes = tree.number_of_nodes()
    else:
        G, nc, cc = pc.from_cell_tree(tree_path, clones, root_at_bulk=root_at_bulk)
        n_nodes = G.number_of_nodes()

    rmse_norm = float(np.sqrt(np.mean((inf_off / inf_off.mean() - gt_off / gt_off.mean()) ** 2)))
    pcov = pc.purity_and_coverage(G, nc, cc)
    return {
        "method": label, "kind": kind,
        "rooting": ("bulk-rooted" if root_at_bulk else "native") if kind == "cell" else "germline",
        "n_tree_nodes": n_nodes,
        "spearman": float(spearmanr(inf_off, gt_off).correlation),
        "pearson": float(pearsonr(inf_off, gt_off)[0]),
        "norm_rmse": rmse_norm,
        "avg_purity": pcov["avg_purity"], "frac_pure": pcov["frac_pure"],
        "avg_coverage": pcov["avg_coverage"],
        "avg_coverage_multicell": pcov["avg_coverage_multicell"],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--kind", required=True, choices=["mutation", "cell"])
    ap.add_argument("--samples-file", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--root-at-bulk", action="store_true",
                    help="(cell trees) re-root at the two bulk leaves cell1/cell2")
    ap.add_argument("--output", default=None)
    args = ap.parse_args()

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    row = compute_metrics(args.tree, args.kind, samples, args.label,
                          root_at_bulk=args.root_at_bulk)
    res = pd.DataFrame([row])
    pd.set_option("display.float_format", lambda v: f"{v:.4f}")
    print(res.to_string(index=False))
    if args.output:
        res.to_csv(args.output, index=False)
        print(f"\nwrote {args.output}")


if __name__ == "__main__":
    main()
