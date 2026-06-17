"""Plot the Ludwig TF1 ground-truth CELL LINEAGE (pedigree), not a mutation tree.

Driven by the subcloning pedigree (ludwig_ground_truth_pedigree.build_pedigree):
each clone is a cell node, the G001 founders are direct children of the unobserved
root founding cell, and subclones nest under their founder. The two bulk samples are
split out into their own coloured cell nodes that are direct children of the root.

Rendering convention (so it reads as a cell lineage, NOT a mutation tree):
  * Every node is the SAME circle marker; only the fill differs.
  * Observed (sampled) cells -> filled with the clone (founder lineage) colour.
  * Unobserved cells (the root founding cell + any intermediate ancestor clone with
    no sampled cell attached) -> WHITE fill with a dark edge.
Top-down graphviz `dot` layout, thin grey edges, clone-colour legend plus an
"unobserved cell" legend entry. PNG + PDF.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/plot_ground_truth_tree.py \
        --samples-file results/data_analysis/ludwig/samples.csv \
        --out results/data_analysis/ludwig/ground_truth_tree_plot.png
"""

import argparse
import os
import sys

import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from networkx.drawing.nx_pydot import graphviz_layout

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ludwig_ground_truth_pedigree import build_pedigree, ROOT_NAME, ancestry_chain
from compute_purity_coverage_published44 import clone_of
from plot_best_trees import CLONE_COLOR

UNOBSERVED_FILL = "white"


def clone_of_node(node_name):
    """Founder-lineage clone (colour key) of a pedigree clone node, e.g.
    A9-B3 -> A9, B3-B6-G6 -> B3, A9 -> A9."""
    return ancestry_chain(node_name)[-1]


def build_lineage_graph(samples):
    """Build the cell-lineage DiGraph to draw.

    Returns (G, node_fill, node_clone, root_id, n_observed, n_unobserved) where
    G has the pedigree topology with the two bulk samples split into their own
    coloured cell nodes that are direct children of the root. node_fill maps each
    node to a matplotlib colour (clone colour if observed, white if unobserved).
    """
    tree, _attachments, name2id, attach_name = build_pedigree(samples)
    id2name = {i: n for n, i in name2id.items()}

    roots = [n for n in tree.nodes() if tree.in_degree(n) == 0]
    assert len(roots) == 1, f"expected exactly one root, got {roots}"
    root_id = roots[0]
    assert id2name[root_id] == ROOT_NAME

    # Which pedigree clone nodes carry a sampled cell? (bulk attaches at root but
    # is rendered as its own node, so the root stays unobserved.)
    observed_node_names = {
        attach_name[s] for s in samples
        if attach_name[s] != ROOT_NAME
    }

    G = nx.DiGraph()
    node_fill = {}
    node_clone = {}        # only observed nodes -> clone colour key (for the legend)

    for nid in tree.nodes():
        name = id2name[nid]
        G.add_node(nid)
        if name == ROOT_NAME:
            node_fill[nid] = UNOBSERVED_FILL          # root founding cell, unobserved
        elif name in observed_node_names:
            cl = clone_of_node(name)
            node_fill[nid] = CLONE_COLOR[cl]
            node_clone[nid] = cl
        else:
            node_fill[nid] = UNOBSERVED_FILL          # intermediate ancestor, unobserved
    for u, v in tree.edges():
        G.add_edge(u, v)

    # Split the two bulk samples into their own coloured cell nodes under the root.
    next_id = max(tree.nodes()) + 1
    for s in samples:
        if attach_name[s] == ROOT_NAME:               # a bulk sample
            cl = clone_of(s)                          # "Bulk"
            G.add_node(next_id)
            G.add_edge(root_id, next_id)
            node_fill[next_id] = CLONE_COLOR[cl]
            node_clone[next_id] = cl
            next_id += 1

    n_unobserved = sum(1 for f in node_fill.values() if f == UNOBSERVED_FILL)
    n_observed = len(node_fill) - n_unobserved
    return G, node_fill, node_clone, root_id, n_observed, n_unobserved


def draw_lineage(ax, G, node_fill, node_clone, node_size=110):
    """Render the cell-lineage graph; returns the set of clone colour keys drawn."""
    pos = graphviz_layout(G, prog="dot")
    nx.draw_networkx_edges(G, pos, ax=ax, arrows=False, alpha=0.35, width=0.7)

    # unobserved cells (white) -- same circle marker, dark edge
    unobs = [n for n, f in node_fill.items() if f == UNOBSERVED_FILL]
    nx.draw_networkx_nodes(G, pos, nodelist=unobs, node_shape="o",
                           node_color=UNOBSERVED_FILL, edgecolors="0.2",
                           linewidths=0.7, node_size=node_size, ax=ax)

    # observed (sampled) cells, coloured by clone (founder lineage)
    present = set()
    for cl in CLONE_COLOR:
        nds = [n for n, c in node_clone.items() if c == cl]
        if not nds:
            continue
        present.add(cl)
        nx.draw_networkx_nodes(G, pos, nodelist=nds, node_shape="o",
                               node_color=CLONE_COLOR[cl], edgecolors="black",
                               linewidths=0.3, node_size=node_size, ax=ax)
    ax.axis("off")
    return present


def lineage_legend(fig, present):
    handles = [Line2D([0], [0], marker="o", ls="", mec="black", mfc=CLONE_COLOR[c],
                      ms=8, label=c) for c in CLONE_COLOR if c in present]
    handles.append(Line2D([0], [0], marker="o", ls="", mec="0.2", mfc=UNOBSERVED_FILL,
                          ms=8, label="unobserved cell"))
    fig.legend(handles=handles, title="Clone (founder lineage)", loc="center right",
               fontsize=8, title_fontsize=9, frameon=False, bbox_to_anchor=(1.0, 0.5))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file",
                    default="results/data_analysis/ludwig/samples.csv")
    ap.add_argument("--out",
                    default="results/data_analysis/ludwig/ground_truth_tree_plot.png")
    args = ap.parse_args()

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    G, node_fill, node_clone, root_id, n_obs, n_unobs = build_lineage_graph(samples)

    fig, ax = plt.subplots(figsize=(11, 9))
    present = draw_lineage(ax, G, node_fill, node_clone)
    lineage_legend(fig, present)
    fig.suptitle("Ludwig TF1 ground-truth cell lineage (pedigree)\n"
                 "coloured cells = sampled clones, white circles = unobserved cells",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 0.9, 0.95])
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    fig.savefig(args.out, dpi=150, bbox_inches="tight")
    pdf_out = os.path.splitext(args.out)[0] + ".pdf"
    fig.savefig(pdf_out, bbox_inches="tight")
    print(f"wrote {args.out}\nwrote {pdf_out}")


if __name__ == "__main__":
    main()
