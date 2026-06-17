"""Export the Ludwig TF1 ground-truth subcloning pedigree as a committed Newick
tree (+ a cell->node attachment table), for inspection and for the method
comparison to consume.

The ground truth is a *pedigree* (Ludwig Fig 1c): samples attach to clone nodes,
and clone nodes can be internal (a sampled clone is the parent of its subclones).
We therefore write Newick with NAMED INTERNAL nodes (clone short-names; the two
G000 bulk parents sit at the named root "__root__"). The companion
ground_truth_attachments.csv records, for each cell (cell1..cellN in samples-file
order), the sample name and the clone node it attaches to -- so cell-cell distances
can be recomputed from the files alone, identically to the in-code pedigree.

Outputs (in --output-dir):
    ground_truth_tree.newick          named-internal-node pedigree
    ground_truth_attachments.csv      cell, sample, node

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/export_ground_truth_tree.py \
        --samples-file results/data_analysis/ludwig/mutation_prob_matrices_published44_bulkprob90_max0.1/samples.csv \
        --output-dir results/data_analysis/ludwig
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ludwig_ground_truth_pedigree import (
    build_pedigree, to_newick, parse_pedigree_newick,
    ground_truth_distance, ground_truth_distance_from_newick,
)
from cell_tree_utils import tree_attachments_to_cell_newick


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file", required=True,
                    help="samples.csv (column 'sample') giving cell order (cell1..cellN)")
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    tree, attachments, name2id, attach_name = build_pedigree(samples)
    id2name = {i: n for n, i in name2id.items()}

    # locate the root (in-degree 0) and serialise
    root_id = next(n for n in tree.nodes() if tree.in_degree(n) == 0)
    newick = to_newick(tree, root_id, id2name) + ";"
    nwk_path = os.path.join(args.output_dir, "ground_truth_tree.newick")
    with open(nwk_path, "w") as fh:
        fh.write(newick + "\n")

    # cell -> (sample, attachment node) table
    att_path = os.path.join(args.output_dir, "ground_truth_attachments.csv")
    pd.DataFrame({
        "cell": [f"cell{i + 1}" for i in range(len(samples))],
        "sample": samples,
        "node": [attach_name[s] for s in samples],
    }).to_csv(att_path, index=False)

    # cell-tree version (every cell a pendant leaf) -- for Robinson-Foulds, which
    # needs all trees on the same leaf set. Leaves are labelled by SAMPLE NAME.
    cell_newick = tree_attachments_to_cell_newick(tree, attachments, samples)
    cell_nwk_path = os.path.join(args.output_dir, "ground_truth_cell_tree.newick")
    with open(cell_nwk_path, "w") as fh:
        fh.write(cell_newick + "\n")
    n_leaves = sum(1 for s in samples if s in cell_newick)

    # verify the Newick round-trips to the identical cell-cell distance matrix
    D_code, *_ = ground_truth_distance(samples)
    D_nwk, _ = ground_truth_distance_from_newick(nwk_path, att_path)
    assert np.array_equal(D_code, D_nwk), "Newick round-trip changed the GT distances!"

    print(f"wrote {nwk_path}")
    print(f"wrote {att_path}")
    print(f"wrote {cell_nwk_path}  ({n_leaves} cell leaves)")
    print(f"pedigree: {tree.number_of_nodes()} nodes, {len(samples)} cells; "
          f"Newick round-trip distance check: PASS (identical to in-code pedigree)")


if __name__ == "__main__":
    main()
