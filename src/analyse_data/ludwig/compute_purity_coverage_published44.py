"""Node purity and clonal coverage for the best tree of each method (published-44).

Adapts the P9855/YFV2001 notebook metrics (software/mt-SCITE/Notebooks/
performance_P9855.py, performance_YFV2001.py):

  * dfs_clones_count: propagate per-clone cell counts up the tree, so each node
    carries the clone composition of the cells in its subtree.
  * node purity: for each node with >1 cell (excluding nodes that span ALL clones,
    e.g. the germline root), purity = dominant-clone fraction. Report avg purity
    and the fraction of such nodes that are 100% pure.
  * clonal coverage (at full purity): is_pure = purity==1; for each clone,
    coverage = max over pure nodes of (clone cells in node / clone total). Report
    avg (excluding Bulk) and min across clones.

Clone label = founder lineage (sample-name token 2): C9, C9-E1, ... -> C9; the two
G000 parents -> "Bulk" (its own clone). No Mix in this dataset.

Tree types:
  - mt-SCITE / SCITE: MUTATION trees (.gv via parse_scite_attachment_gv); cells sit
    at their attachment nodes; inherently germline-rooted.
  - NJ / UPGMA / MERLIN: CELL trees (.newick); cells are the leaves. NJ is unrooted
    (trifurcating root), UPGMA/MERLIN are algorithm-rooted. For these we report BOTH
    the native rooting and a re-rooting at the Bulk samples (the known founder).

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/compute_purity_coverage_published44.py
"""

import os
import sys
from collections import Counter

import numpy as np
import pandas as pd
import networkx as nx
from Bio import Phylo

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compute_cell_cell_rmse_ludwig as rmse_mod   # parse_scite_attachment_gv

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
L = os.path.join(REPO, "results", "data_analysis", "ludwig")


def clone_of(sample):
    lin = sample.split("_")[2]
    return "Bulk" if lin == "bulk" else lin


# ---------- core metric on a rooted tree ----------
def subtree_clone_counts(G, node_cells, cell_clone):
    """G: rooted nx.DiGraph (edges parent->child). node_cells: node -> list of cell
    indices located AT that node. Returns node -> Counter(clone) over its subtree."""
    counts = {}
    for n in reversed(list(nx.topological_sort(G))):   # children before parents
        c = Counter(cell_clone[ci] for ci in node_cells.get(n, []))
        for ch in G.successors(n):
            c += counts[ch]
        counts[n] = c
    return counts


def purity_and_coverage(G, node_cells, cell_clone):
    counts = subtree_clone_counts(G, node_cells, cell_clone)
    all_clones = set(cell_clone.values())
    n_per_clone = Counter(cell_clone.values())

    # --- node purity (nodes with >1 cell, excluding all-clone/germline nodes) ---
    purities = []
    for n, c in counts.items():
        total = sum(c.values())
        if total <= 1:
            continue
        if len(c) == len(all_clones):     # spans every clone -> germline/root, skip
            continue
        purities.append(max(c.values()) / total)
    avg_purity = float(np.mean(purities)) if purities else np.nan
    frac_pure = float(np.mean([np.isclose(p, 1.0) for p in purities])) if purities else np.nan

    # --- clonal coverage at full purity ---
    cov = {cl: 0.0 for cl in all_clones}
    for n, c in counts.items():
        total = sum(c.values())
        if total == 0:
            continue
        if max(c.values()) == total:       # pure node (single clone)
            cl = next(iter(c))
            cov[cl] = max(cov[cl], c[cl] / n_per_clone[cl])
    cov_no_bulk = {k: v for k, v in cov.items() if k != "Bulk"}
    avg_cov = float(np.mean(list(cov_no_bulk.values())))
    min_cov = float(min(cov.values()))
    # FAIR coverage: multi-cell clones only (singletons are trivially 1.0 in cell
    # trees, which inflates cell-tree methods and unfairly punishes mt-SCITE's rake)
    multicell = [cl for cl in all_clones if cl != "Bulk" and n_per_clone[cl] > 1]
    avg_cov_multicell = float(np.mean([cov[cl] for cl in multicell])) if multicell else np.nan
    return dict(n_purity_nodes=len(purities), avg_purity=avg_purity,
                frac_pure=frac_pure, avg_coverage=avg_cov,
                avg_coverage_multicell=avg_cov_multicell, min_coverage=min_cov)


# ---------- tree loaders -> (G, node_cells) ----------
def from_mutation_tree(gv_path, clones):
    tree, attach = rmse_mod.parse_scite_attachment_gv(gv_path)   # DiGraph + attachments
    G = nx.DiGraph(tree)
    node_cells = {}
    for cell_idx, node in enumerate(attach):
        node_cells.setdefault(int(node), []).append(cell_idx)
    cell_clone = {i: clones[i] for i in range(len(attach))}
    return G, node_cells, cell_clone


def from_cell_tree(newick_path, clones, root_at_bulk=False):
    tree = Phylo.read(newick_path, "newick")
    if root_at_bulk:
        tree.root_with_outgroup("cell1", "cell2")    # bulk1, bulk2
    G = nx.DiGraph()
    node_cells = {}
    ctr = [0]
    stack = [(tree.root, None)]
    while stack:
        clade, parent = stack.pop()
        nid = ctr[0]; ctr[0] += 1
        G.add_node(nid)
        if parent is not None:
            G.add_edge(parent, nid)
        if not clade.clades and clade.name and clade.name.startswith("cell"):
            node_cells[nid] = [int(clade.name.replace("cell", "")) - 1]
        for ch in clade.clades:
            stack.append((ch, nid))
    cell_clone = {i: clones[i] for i in range(len(clones))}
    return G, node_cells, cell_clone


def main():
    samples = pd.read_csv(os.path.join(L, "mutation_prob_matrices_published44", "samples.csv"))["sample"].tolist()
    clones = [clone_of(s) for s in samples]

    rows = []
    # mutation trees (germline-rooted)
    for label, gv in [
        ("mt-SCITE (bulk-P filter)", f"{L}/trees_published44_bulkprob90/tree_0.002633362_map0.gv"),
        ("SCITE", f"{L}/baselines_published44/scite_ml0.gv"),
    ]:
        G, nc, cc = from_mutation_tree(gv, clones)
        rows.append(dict(method=label, rooting="germline", **purity_and_coverage(G, nc, cc)))

    # cell trees (native + bulk-rooted)
    for label, nw in [
        ("NJ", f"{L}/baselines_published44/nj.newick"),
        ("UPGMA", f"{L}/baselines_published44/upgma.newick"),
        ("MERLIN (rand30)", f"{L}/merlin_published44_rand30/merlin_cell_tree.newick"),
    ]:
        for mode, rb in [("native", False), ("bulk-rooted", True)]:
            G, nc, cc = from_cell_tree(nw, clones, root_at_bulk=rb)
            rows.append(dict(method=label, rooting=mode, **purity_and_coverage(G, nc, cc)))

    res = pd.DataFrame(rows)
    out = os.path.join(L, "purity_coverage_published44.csv")
    res.to_csv(out, index=False)
    pd.set_option("display.float_format", lambda v: f"{v:.3f}")
    print(res.to_string(index=False))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
