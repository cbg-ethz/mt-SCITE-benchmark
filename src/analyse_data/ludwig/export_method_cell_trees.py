"""Export a Newick CELL tree (sample-name leaves) for every inference method.

mt-SCITE / SCITE natively emit only mutation trees (.gv); NJ / UPGMA / MERLIN emit
cell trees with generic cellN labels. This writes a uniform, committed cell-tree
artifact per method -- the same representation used for the topological cell-cell
distance and the RF / triplet comparisons -- on the shared sample-name leaf set:

  * mt-SCITE / SCITE : .gv mutation tree -> cells as pendant leaves (sampled-ancestor convention)
  * NJ / UPGMA       : zero-length-collapsed cell tree, cellN -> sample names
  * MERLIN           : A-matrix cell tree, cellN -> sample names

Outputs <output-dir>/<key>.newick for each method (+ a copy of the ground-truth
cell tree for convenience) and a manifest.csv (method, group, kind, newick).

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/export_method_cell_trees.py \
        --samples-file results/data_analysis/ludwig/samples.csv \
        --output-dir results/data_analysis/ludwig/cell_trees
"""

import argparse
import os
import shutil
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from assemble_method_performance import REGISTRY, L
from compute_metrics_for_tree import method_cell_newick, DEFAULT_GT_CELL, cell_tree_key as key


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file",
                    default=os.path.join(L, "samples.csv"))
    ap.add_argument("--output-dir", default=os.path.join(L, "cell_trees"))
    args = ap.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    rows = []
    for label, group, kind, path, _root in REGISTRY:
        out = os.path.join(args.output_dir, f"{key(label)}.newick")
        if not os.path.exists(path):
            print(f"  {label}: source tree missing ({os.path.basename(path)}) -> skip")
            rows.append(dict(method=label, group=group, kind=kind, newick="", note="no tree"))
            continue
        newick = method_cell_newick(path, kind, samples)
        with open(out, "w") as fh:
            fh.write(newick.rstrip("\n") + "\n")
        n_leaves = sum(1 for s in samples if s in newick)
        print(f"  {label}: {n_leaves} leaves -> {os.path.basename(out)}")
        rows.append(dict(method=label, group=group, kind=kind, newick=out, note=""))

    # include the ground-truth cell tree for convenience
    if os.path.exists(DEFAULT_GT_CELL):
        gt_out = os.path.join(args.output_dir, "ground_truth.newick")
        shutil.copyfile(DEFAULT_GT_CELL, gt_out)
        rows.append(dict(method="ground_truth", group="truth", kind="cell",
                         newick=gt_out, note=""))

    manifest = os.path.join(args.output_dir, "manifest.csv")
    pd.DataFrame(rows).to_csv(manifest, index=False)
    print(f"\nwrote {sum(1 for r in rows if r['newick'])} cell trees + {manifest}")


if __name__ == "__main__":
    main()
