"""Plot each method's best inferred tree side by side, leaves coloured by clone.

Uses the uniform, sample-name-labelled cell trees in cell_trees/ (written by
export_method_cell_trees.py), so all methods are the same object and render
identically: a top-down cell tree (graphviz `dot`) with internal nodes as small
grey squares and cell leaves as dots coloured by clone (founder lineage), using the
exact Ludwig clone palette. One panel per method, shared clone legend, PNG + PDF.

"Best" tree per method (each method's own best-scoring condition):
    mt-SCITE -> P(mut) filter      SCITE -> VAF>5%      MERLIN -> VAF>1%

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/plot_best_trees.py \
        --cell-trees-dir results/data_analysis/ludwig/cell_trees \
        --out results/data_analysis/ludwig/best_trees.png
"""

import argparse
import os
import sys

import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from networkx.drawing.nx_pydot import graphviz_layout

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cell_tree_utils import parse_cell_newick
from compute_purity_coverage_published44 import clone_of

CLONE_COLOR = {
    "C9": "#ff4346", "D6": "#00a54e", "G10": "#0089c9", "B9": "#dcabd0",
    "C10": "#78dcec", "C4": "#ffa09f", "C7": "#ffce6e", "D3": "#a6daa4",
    "A9": "#00b5b0", "B11": "#ff7787", "B5": "#997f53", "F4": "#9f9f9f",
    "D2": "#ffec3b", "B3": "#ffa816", "G11": "#b36bad", "Bulk": "#233c85",
}
# (panel title, cell_trees/<file>) -- each method's best-scoring condition
# (title, cell_trees/<file>, internal-node kind)
#   "mutation" -> mt-SCITE/SCITE mutation trees: internal nodes ARE mutation nodes (squares)
#   "cell"     -> MERLIN/NJ/UPGMA cell trees: internal nodes are inferred ancestral
#                 (unobserved) cells, NOT mutations (white circles)
BEST = [
    ("mt-SCITE (P(mut))", "mt_SCITE_P_mut_filter.newick", "mutation"),
    ("SCITE (VAF>5%)", "SCITE_VAF_5.newick", "mutation"),
    ("MERLIN (VAF>1%)", "MERLIN_VAF_1.newick", "cell"),
    ("NJ", "NJ.newick", "cell"),
]


def load_tree(path):
    """Cell newick -> (rooted DiGraph, {leaf_node_id: clone})."""
    with open(path) as fh:
        g_undir, leaf = parse_cell_newick(fh.read())   # node 0 is the root
    T = nx.bfs_tree(g_undir, 0)
    node_clone = {nid: clone_of(label) for label, nid in leaf.items()}
    return T, node_clone


def draw_tree(ax, path, title, node_size=70, internal_kind="mutation"):
    """Render one clone-coloured tree on `ax`; returns the set of clones drawn.

    internal_kind controls how internal nodes are drawn, reflecting what they mean:
      "mutation" (mt-SCITE/SCITE) -> grey-edged SQUARES (mutation nodes);
      "cell" (MERLIN/NJ/UPGMA)    -> white CIRCLES with a dark edge (inferred
                                     ancestral/unobserved cells, NOT mutations).
    """
    T, node_clone = load_tree(path)
    pos = graphviz_layout(T, prog="dot")
    leaves = set(node_clone)
    internal = [n for n in T.nodes() if n not in leaves]
    present = set()

    nx.draw_networkx_edges(T, pos, ax=ax, arrows=False, alpha=0.35, width=0.7)
    if internal_kind == "mutation":
        nx.draw_networkx_nodes(T, pos, nodelist=internal, node_shape="s",
                               node_color="white", edgecolors="0.6", linewidths=0.5,
                               node_size=max(12, node_size // 3), ax=ax)
    else:   # "cell": ancestral/unobserved cells -> white circles (like the GT lineage)
        nx.draw_networkx_nodes(T, pos, nodelist=internal, node_shape="o",
                               node_color="white", edgecolors="0.2", linewidths=0.6,
                               node_size=node_size, ax=ax)
    for cl in CLONE_COLOR:
        nds = [n for n, c in node_clone.items() if c == cl]
        if not nds:
            continue
        present.add(cl)
        nx.draw_networkx_nodes(T, pos, nodelist=nds, node_shape="o",
                               node_color=CLONE_COLOR[cl], edgecolors="black",
                               linewidths=0.3, node_size=node_size, ax=ax)
    ax.set_title(f"{title}\n({T.number_of_nodes()} nodes, {len(leaves)} cells)",
                 fontsize=11)
    ax.axis("off")
    return present


def clone_legend(fig, present):
    handles = [Line2D([0], [0], marker="o", ls="", mec="black", mfc=CLONE_COLOR[c],
                      ms=8, label=c) for c in CLONE_COLOR if c in present]
    fig.legend(handles=handles, title="Clone (founder lineage)", loc="center right",
               fontsize=8, title_fontsize=9, frameon=False, bbox_to_anchor=(1.0, 0.5))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cell-trees-dir",
                    default="results/data_analysis/ludwig/cell_trees")
    ap.add_argument("--out", default="results/data_analysis/ludwig/best_trees.png")
    args = ap.parse_args()

    # 2 columns (mutation trees mt-SCITE/SCITE on top row, cell trees MERLIN/NJ below),
    # row-major in BEST order -> fits an A4 page
    ncols = 2
    nrows = (len(BEST) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.8 * ncols, 5.6 * nrows),
                             squeeze=False)
    axes = axes.ravel()
    present = set()
    for ax, (title, fname, internal_kind) in zip(axes, BEST):
        present |= draw_tree(ax, os.path.join(args.cell_trees_dir, fname), title,
                             internal_kind=internal_kind)
    for ax in axes[len(BEST):]:        # hide any unused cells
        ax.axis("off")

    clone_legend(fig, present)
    fig.suptitle("Best inferred tree per method (cells coloured by clone)", fontsize=13)
    fig.tight_layout(rect=[0, 0, 0.9, 0.97])
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    fig.savefig(args.out, dpi=150, bbox_inches="tight")
    pdf_out = os.path.splitext(args.out)[0] + ".pdf"
    fig.savefig(pdf_out, bbox_inches="tight")
    print(f"wrote {args.out}\nwrote {pdf_out}")


if __name__ == "__main__":
    main()
