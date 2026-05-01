"""CLI: compute the ground-truth cell-cell topological distance matrix for one
simulated dataset.

Reads `tree_<seed>.gml` (mutation tree) and `mutation_prob_<seed>.npy` (per-cell
true mutation frequency vectors), recovers the per-cell attachment node by
exact match against the tree's `mutation_freq` node attributes, and writes the
(num_cells, num_cells) integer distance matrix as a `.npy` file.

The recovery / distance helpers live in src/method_comparison/cell_cell_distance.py
and are loaded by absolute path so this script keeps working regardless of cwd
and without requiring src/method_comparison/ to be on PYTHONPATH.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import networkx as nx


def _load_cell_cell_distance_module():
    here = Path(__file__).resolve()
    project_root = here.parents[2]  # src/simulation/<this> -> project root
    cc_path = project_root / "src" / "method_comparison" / "cell_cell_distance.py"
    spec = importlib.util.spec_from_file_location(
        "mt_scite_cell_cell_distance", cc_path
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_cc = _load_cell_cell_distance_module()


def main(tree_path, mutation_prob_path, output_path):
    tree = nx.read_gml(tree_path, label="id")
    mutation_prob = np.load(mutation_prob_path)

    attachments = _cc.recover_ground_truth_attachments(mutation_prob, tree)
    distance_matrix = _cc.cell_cell_distance_from_mutation_tree(tree, attachments)

    np.save(output_path, distance_matrix)


if __name__ == "__main__":
    tree_path = sys.argv[1]
    mutation_prob_path = sys.argv[2]
    output_path = sys.argv[3]
    main(tree_path, mutation_prob_path, output_path)
