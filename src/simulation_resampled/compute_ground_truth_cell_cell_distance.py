"""CLI: compute the ground-truth cell-cell topological distance matrix for one
resampled simulated dataset.

Differs from src/simulation/compute_ground_truth_cell_cell_distance.py in one
respect: under the resampled sampler each cell's heteroplasmy is drawn afresh
from Beta(mode=node_freq, concentration), so the noisy `mutation_prob_<seed>.npy`
no longer matches any tree node attribute exactly. The simulation now writes the
true attachment node ID for each cell to `attachments_<seed>.npy`, and this
script consumes that directly -- no recovery step.

Reuses `cell_cell_distance_from_mutation_tree` from
src/method_comparison/cell_cell_distance.py, loaded by absolute path so this
script works regardless of cwd and without requiring src/method_comparison/ on
PYTHONPATH.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import networkx as nx


def _load_cell_cell_distance_module():
    here = Path(__file__).resolve()
    project_root = here.parents[2]
    cc_path = project_root / "src" / "method_comparison" / "cell_cell_distance.py"
    spec = importlib.util.spec_from_file_location(
        "mt_scite_cell_cell_distance", cc_path
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_cc = _load_cell_cell_distance_module()


def main(tree_path, attachments_path, output_path):
    tree = nx.read_gml(tree_path, label="id")
    attachments = np.load(attachments_path)
    distance_matrix = _cc.cell_cell_distance_from_mutation_tree(tree, attachments)
    np.save(output_path, distance_matrix)


if __name__ == "__main__":
    tree_path = sys.argv[1]
    attachments_path = sys.argv[2]
    output_path = sys.argv[3]
    main(tree_path, attachments_path, output_path)
