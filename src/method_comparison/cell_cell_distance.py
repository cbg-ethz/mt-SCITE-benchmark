"""Utilities for computing cell-cell topological distances on mutation trees.

`recover_ground_truth_attachments` is specific to the ground-truth simulation
output (it matches a noiseless `mutation_prob` matrix against the tree's
`mutation_freq` node attributes).

`cell_cell_distance_from_mutation_tree` is generic: it works for any mutation
tree whose nodes carry per-cell attachment information, so it serves both the
ground truth and inferred mutation trees from SCITE / mt-SCITE.
"""

import numpy as np
import networkx as nx


def recover_ground_truth_attachments(mutation_prob, tree):
    """Recover the cell -> mutation-node attachment map from simulation output.

    Each row of `mutation_prob` is the attachment node's `mutation_freq`
    vector copied verbatim by `simulate_read_counts`, so an exact-equality
    match against the tree's node attributes is well-defined. Floats survive
    GML round-trip bit-exactly because Python's `repr()` preserves IEEE 754
    doubles.

    Parameters
    ----------
    mutation_prob : np.ndarray, shape (num_cells, num_mutations)
        Per-cell, per-mutation true frequencies (the noiseless tensor saved
        as `mutation_prob_<seed>.npy`).
    tree : nx.DiGraph
        Mutation tree; each node carries a `mutation_freq` attribute of
        length `num_mutations`.

    Returns
    -------
    np.ndarray of int, shape (num_cells,)
        `attachments[i]` is the tree node id that cell i was attached to.

    Raises
    ------
    ValueError
        If any cell row has no matching node in the tree.
    """
    node_ids = list(tree.nodes())
    node_freqs = np.array(
        [list(tree.nodes[n]["mutation_freq"]) for n in node_ids], dtype=float
    )

    attachments = np.empty(mutation_prob.shape[0], dtype=int)
    for cell_idx, cell_row in enumerate(mutation_prob):
        matches = np.where((node_freqs == cell_row).all(axis=1))[0]
        if len(matches) == 0:
            raise ValueError(
                f"Cell {cell_idx} freq vector has no matching tree node."
            )
        # Cells attached to the same node share an identical row by construction;
        # any of the matches is correct, take the first for determinism.
        attachments[cell_idx] = node_ids[matches[0]]
    return attachments


def cell_cell_distance_from_mutation_tree(tree, attachments):
    """Topological cell-cell distance on a mutation tree.

    Defined as the path length between cell attachment nodes on the
    undirected tree::

        D[i, j] = path_length(attach_i, attach_j)

    Cells attached to the same mutation node are at distance 0 (they share an
    indistinguishable position in the tree). Cells on adjacent mutation nodes
    are at distance 1, etc. Diagonal is zero. Works for any mutation tree --
    ground truth, SCITE, or mt-SCITE -- given the corresponding cell
    attachments.

    Parameters
    ----------
    tree : nx.DiGraph or nx.Graph
        Mutation tree. Direction is ignored.
    attachments : array-like of int, shape (num_cells,)
        Per-cell attachment node ids. All ids must exist in `tree`.

    Returns
    -------
    np.ndarray of int, shape (num_cells, num_cells)
        Symmetric, zero-diagonal distance matrix.
    """
    undirected = tree.to_undirected() if tree.is_directed() else tree
    unique_nodes = sorted({int(a) for a in attachments})
    node_dist = {
        u: nx.single_source_shortest_path_length(undirected, u)
        for u in unique_nodes
    }

    n = len(attachments)
    D = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            d = node_dist[int(attachments[i])][int(attachments[j])]
            D[i, j] = D[j, i] = d
    return D
