"""Shared cell-tree utilities used for BOTH the ground truth and the estimated
methods -- building, relabelling, parsing, and measuring leaves-only cell trees.
This is the toolkit, not one specific tree: the `ground_truth_cell_tree.newick`
artifact and the per-method cell trees are all produced/measured with it.

It gives all methods a common leaf set so topological (edge-count) cell-cell
distances and Robinson-Foulds / triplet distances are well defined: the
ground-truth pedigree (samples at clone nodes, bulk at root) and the mt-SCITE /
SCITE mutation trees (cells at mutation nodes) are converted the same way;
NJ / UPGMA / MERLIN are already cell trees (just relabelled to sample names).

Sampled-ancestor convention: when a node carries its own cell(s) AND has descendant
sub-lineages, the descendants are grouped into their own clade and the node's own
cell(s) are placed sister (basal) to that clade -- NOT in a flat polytomy with them.
So e.g. founder A9 (S0003_A9) splits off before its subclones A9-B3 / A9-D2:
    (S0003_A9, (S0024_A9-B3, S0025_A9-D2))
reflecting that the ancestor existed before its descendant lineages diverged.

Unifurcations (a single surviving child, no own cell) are suppressed, and empty
internal leaves (nodes with no descendant cell) are dropped -- neither carries a
bipartition on the cell leaf set.
"""

import re
from collections import defaultdict

import numpy as np
import networkx as nx


def tree_attachments_to_cell_newick(tree, attachments, cell_labels):
    """tree: nx.DiGraph parent->child. attachments: per-cell node id. cell_labels:
    per-cell leaf label. Returns a Newick string over the cell labels."""
    cells_at = defaultdict(list)
    for ci, node in enumerate(attachments):
        cells_at[int(node)].append(ci)
    root = next(n for n in tree.nodes() if tree.in_degree(n) == 0)

    def join(parts):
        return parts[0] if len(parts) == 1 else "(" + ",".join(parts) + ")"

    def build(node):
        kid_parts = []
        for ch in sorted(tree.successors(node), key=str):
            sub = build(ch)
            if sub:
                kid_parts.append(sub)
        own = [cell_labels[ci] for ci in cells_at.get(int(node), [])]

        if not kid_parts and not own:
            return None                      # empty internal node -> drop
        if not kid_parts:
            return join(own)                 # leaf clone: only its own cell(s)
        if not own:
            return join(kid_parts)           # unsampled internal: descendant clade only
        # sampled ancestor: own cell(s) sister (basal) to the grouped descendant clade
        return "(" + ",".join(own + [join(kid_parts)]) + ")"

    return build(root) + ";"


def relabel_cells_to_samples(newick_text, samples):
    """Replace cellN leaf labels (cell1..cellN, 1-based) with sample names, so a
    cell tree written with generic cell labels shares the sample-name leaf set used
    by the ground-truth cell tree."""
    return re.sub(r"cell(\d+)", lambda m: samples[int(m.group(1)) - 1], newick_text)


def parse_cell_newick(newick_text):
    """Parse a branch-length-free Newick CELL tree into an undirected unit-edge
    nx.Graph with unique integer node ids. Returns (graph, {leaf_label: node_id}).
    Leaf labels are preserved verbatim (underscores/hyphens kept), unlike ape /
    Bio.Phylo which rewrite underscores. Internal node labels are ignored."""
    s = newick_text.strip().rstrip(";")
    pos = 0
    g = nx.Graph()
    ctr = [0]
    leaf = {}

    def parse():
        nonlocal pos
        nid = ctr[0]
        ctr[0] += 1
        g.add_node(nid)
        is_leaf = True
        if s[pos] == "(":
            is_leaf = False
            pos += 1
            while True:
                g.add_edge(nid, parse())
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
        start = pos
        while pos < len(s) and s[pos] not in ":,()":
            pos += 1
        name = s[start:pos]
        if pos < len(s) and s[pos] == ":":     # skip an optional :branch_length
            pos += 1
            while pos < len(s) and s[pos] not in ",()":
                pos += 1
        if is_leaf and name:
            leaf[name] = nid
        return nid

    parse()
    return g, leaf


def cell_topological_offdiag(newick_text, samples):
    """Off-diagonal cell-cell distances = topological path length (edge counts)
    between sample leaves on a cell tree. Handles the ground-truth polytomy: each
    cell is a distinct leaf, so distances come from edge counts, not node sharing."""
    g, leaf = parse_cell_newick(newick_text)
    missing = [s for s in samples if s not in leaf]
    if missing:
        raise KeyError(f"{len(missing)} sample leaves missing from cell tree: {missing[:3]}")
    nodes = [leaf[s] for s in samples]
    n = len(samples)
    D = np.zeros((n, n), dtype=int)
    for i, ni in enumerate(nodes):
        dist = nx.single_source_shortest_path_length(g, ni)
        for j, nj in enumerate(nodes):
            D[i, j] = dist[nj]
    iu = np.triu_indices(n, k=1)
    return D[iu].astype(float)
