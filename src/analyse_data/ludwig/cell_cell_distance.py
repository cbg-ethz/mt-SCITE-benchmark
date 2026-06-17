"""Cell-cell topological distance on a (mutation or pedigree) tree.

Ported verbatim from `src/method_comparison/cell_cell_distance.py` on the
rev-simulation branch so the Ludwig validation uses the IDENTICAL distance
definition as the simulation benchmark. `cell_cell_distance_from_mutation_tree`
is generic: it works for any tree whose nodes carry per-cell attachment
information -- the inferred mt-SCITE mutation tree (cells -> mutation nodes) and
the ground-truth subcloning pedigree (each sample attaches to its own node).
"""

import numpy as np
import networkx as nx


def cell_cell_distance_from_mutation_tree(tree, attachments):
    """Topological cell-cell distance on a tree.

    D[i, j] = path_length(attach_i, attach_j) on the undirected tree. Cells
    attached to the same node are at distance 0; adjacent nodes distance 1; etc.

    Parameters
    ----------
    tree : nx.DiGraph or nx.Graph
        Tree. Direction is ignored.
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
