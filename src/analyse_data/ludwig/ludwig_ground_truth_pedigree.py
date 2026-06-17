"""Build the Ludwig TF1 ground-truth subcloning pedigree + its cell-cell distance.

The known lineage is encoded in the hyphenated clone names: a clone's immediate
parent is its name with the last "-segment" removed (e.g. B3-B6-G6 <- B3-B6 <- B3),
the G001 founders (no hyphen, e.g. A9) are children of the ancestral root, and the
two G000 bulk parents (bulk1/bulk2) ARE the root population. Each sample attaches
to the node for its own clone; the bulk parents attach to the root.

The cell-cell distance is then the topological path length between sample
attachment nodes (same definition as the inferred mt-SCITE trees), via the ported
`cell_cell_distance_from_mutation_tree`.

Usage:
    conda run -n phyloenv python src/analyse_data/ludwig/ludwig_ground_truth_pedigree.py \
        --samples-file results/data_analysis/ludwig/mutation_prob_matrices_germline_filtered/samples.csv \
        --output-dir results/data_analysis/ludwig/trees
"""

import argparse
import os

import numpy as np
import pandas as pd
import networkx as nx

from cell_cell_distance import cell_cell_distance_from_mutation_tree

ROOT_NAME = "__root__"


def short_name(sample):
    return sample.split("_")[1]


def generation(sample):
    return sample.split("_")[3]


def ancestry_chain(sn):
    """[self, parent, ..., G001 founder] by stripping trailing '-segment's."""
    chain = [sn]
    cur = sn
    while "-" in cur:
        cur = cur.rsplit("-", 1)[0]
        chain.append(cur)
    return chain


def build_pedigree(samples):
    """Return (tree: nx.DiGraph[int nodes], attachments: int array, name2id, attach_name)."""
    edges = set()
    nodes = {ROOT_NAME}
    attach_name = {}
    for s in samples:
        sn, gen = short_name(s), generation(s)
        if gen == "G000" or sn.startswith("bulk"):
            attach_name[s] = ROOT_NAME            # bulk parents == ancestral root
            continue
        chain = ancestry_chain(sn)                # [self ... founder]
        nodes.update(chain)
        for i in range(len(chain) - 1):
            edges.add((chain[i + 1], chain[i]))   # parent -> child
        edges.add((ROOT_NAME, chain[-1]))         # root -> G001 founder
        attach_name[s] = sn

    name2id = {n: i for i, n in enumerate(sorted(nodes))}
    tree = nx.DiGraph()
    tree.add_nodes_from(name2id.values())
    for p, c in edges:
        tree.add_edge(name2id[p], name2id[c])
    attachments = np.array([name2id[attach_name[s]] for s in samples], dtype=int)
    return tree, attachments, name2id, attach_name


def ground_truth_distance(samples):
    tree, attachments, name2id, attach_name = build_pedigree(samples)
    D = cell_cell_distance_from_mutation_tree(tree, attachments)
    return D, tree, attachments, name2id, attach_name


# ---- Newick round-trip (for the committed ground-truth tree artifact) ----
def to_newick(tree, node, id2name):
    """Serialise the pedigree DiGraph to Newick with NAMED INTERNAL nodes.
    Children are sorted for a deterministic string."""
    kids = sorted(tree.successors(node), key=lambda c: id2name[c])
    label = id2name[node]
    if not kids:
        return label
    return "(" + ",".join(to_newick(tree, k, id2name) for k in kids) + ")" + label


def parse_pedigree_newick(text):
    """Parse a (branch-length-free) Newick with named internal nodes into a
    nx.DiGraph (parent -> child), returning (graph, root_name). Node labels may
    contain hyphens/underscores; the parser stops a name only at ',', '(', ')'."""
    s = text.strip().rstrip(";")
    pos = 0
    G = nx.DiGraph()

    def parse_clade():
        nonlocal pos
        children = []
        if s[pos] == "(":
            pos += 1
            while True:
                children.append(parse_clade())
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
        start = pos
        while pos < len(s) and s[pos] not in ",()":
            pos += 1
        name = s[start:pos]
        G.add_node(name)
        for c in children:
            G.add_edge(name, c)
        return name

    root = parse_clade()
    return G, root


def ground_truth_distance_from_newick(newick_path, attach_path):
    """Cell-cell ground-truth distance from the committed Newick tree + attachment
    table (cell, sample, node). Reproduces ground_truth_distance() exactly: each
    sample attaches to its clone node and distance is the node-attachment path
    length on the pedigree. Returns (D, samples)."""
    with open(newick_path) as fh:
        G_named, _root = parse_pedigree_newick(fh.read())
    name2id = {n: i for i, n in enumerate(sorted(G_named.nodes()))}
    G = nx.DiGraph()
    G.add_nodes_from(name2id.values())
    for u, v in G_named.edges():
        G.add_edge(name2id[u], name2id[v])
    att = pd.read_csv(attach_path)
    attachments = np.array([name2id[n] for n in att["node"]], dtype=int)
    D = cell_cell_distance_from_mutation_tree(G, attachments)
    return D, att["sample"].tolist()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file", required=True,
                    help="samples.csv (column 'sample') giving the matrix column order")
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    D, tree, attachments, name2id, attach_name = ground_truth_distance(samples)

    os.makedirs(args.output_dir, exist_ok=True)
    np.save(os.path.join(args.output_dir, "ground_truth_cell_cell_distance.npy"), D)
    pd.DataFrame(D, index=samples, columns=samples).to_csv(
        os.path.join(args.output_dir, "ground_truth_cell_cell_distance.csv")
    )

    # --- sanity summary ---
    name_by_sample = {s: short_name(s) for s in samples}
    iu = np.triu_indices(len(samples), k=1)
    print(f"samples: {len(samples)}  pedigree nodes: {tree.number_of_nodes()} "
          f"(incl root + unsampled internals)")
    print(f"distance matrix: {D.shape}, off-diagonal range {D[iu].min()}-{D[iu].max()}, "
          f"mean {D[iu].mean():.2f}")
    # spot checks
    def dist(a_short, b_short):
        ai = next(i for i, s in enumerate(samples) if name_by_sample[s] == a_short)
        bi = next(i for i, s in enumerate(samples) if name_by_sample[s] == b_short)
        return D[ai, bi]
    try:
        print(f"  d(bulk1,bulk2)              = {dist('bulk1','bulk2')}  (expect 0)")
        print(f"  d(bulk1, A9)                = {dist('bulk1','A9')}  (expect 1)")
        print(f"  d(A9, B11)                  = {dist('A9','B11')}  (expect 2: A9<-root->B11)")
        print(f"  d(B3, B3-B6)                = {dist('B3','B3-B6')}  (expect 1: parent-child)")
        print(f"  d(B3-B6, B3-B6-G6)          = {dist('B3-B6','B3-B6-G6')}  (expect 1)")
    except StopIteration:
        print("  (a spot-check clone is not in this sample set)")


if __name__ == "__main__":
    main()
