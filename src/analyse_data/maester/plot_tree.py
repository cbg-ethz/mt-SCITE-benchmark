import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __(mo):
    mo.md(
        """
        **Author Note**
        Date: 2026-04-13
        Author: Sophie Seidel
        Purpose:
        1) Plot the mt-SCITE inferred tree for the MAESTER dataset.
        2) Keep the notebook easily adaptable so the same pipeline can be
           re-run on the relaxed-filter variant set by switching `VARIANT_SET`.
        3) Leave a clearly marked placeholder section for overlaying
           gene-expression data onto the tree in a follow-up step
           (cf. `software/mt-SCITE/Notebooks/pretty_trees_with_gene_expression_YFV2001.ipynb`).
        """
    )
    return


@app.cell
def __():
    from collections import Counter
    import os
    from pathlib import Path

    from graphviz import Source
    import networkx as nx
    from networkx.drawing.nx_pydot import to_pydot
    import numpy as np
    import pandas as pd
    import seaborn as sns
    import matplotlib.pyplot as plt

    sns.set_style("white")
    sns.set_context("notebook")
    return Counter, Path, Source, np, nx, os, pd, plt, sns, to_pydot


@app.cell
def __(mo):
    mo.md(r"""## Config: switch between variant sets""")
    return


@app.cell
def __():
    # === CONFIG ===
    # Switch between the three variant sets:
    #   "n_26_variants"    — authors' published 26 variants (validation).
    #   "relaxed_filters"  — all quality-filtered variants for mt-SCITE (50% germline).
    #   "strict_filters"   — strict germline (90%) + clone size (n10 >= 5).
    # The variant set controls both the tree directory and the pos/ref files.
    VARIANT_SET = "n_26_variants"

    # MAP tree file to plot (relative to the tree_inference/<VARIANT_SET>/ dir).
    TREE_FILENAME = "learned_0.008858668_2_2_map0.gv" # n_26_variants
    TREE_FILENAME = "_ml0.gv" # n_26_variants optimised
    #TREE_FILENAME = "learned_0.014384499_2_1_map0.gv" # relaxed filters
    #TREE_FILENAME = "optim_ml0.gv" # relaxed filters optimised
    # TCR clonotype file.
    TCR_PATH = "data/data_miller_maester_2022/GSM5534712_BPDCN712_TCR_clonotypes.csv"

    # If the tree was inferred from a FILTERED mutation prob matrix (the
    # relaxed_filters case), set ERROR_RATE to the value used by the filter so
    # plot_tree.py reads the sidecar pos/ref files written by
    # `export_filtered_variants.py`. Leave as None if the tree labels match
    # the full pos/ref files (e.g. n_26_variants where the filter is a no-op).
    ERROR_RATE = 0.008858668#0.014384499

    DATA_DIR = "results/data_analysis/maester"
    FIG_DIR = f"{DATA_DIR}/figures/{VARIANT_SET}"
    MUT_DIR = f"{DATA_DIR}/mutation_prob_matrices/{VARIANT_SET}"

    er_stem = f"{ERROR_RATE:.9f}" if ERROR_RATE is not None else None
    if er_stem is not None:
        # Sidecar files are per-error-rate and per-variant-set and live next
        # to the filtered mutation prob matrix. MUT_DIR already encodes
        # VARIANT_SET, so the path is the same for both sets below (each will
        # resolve to its own directory via the configs dict).
        pos_path_26 = f"{DATA_DIR}/mutation_prob_matrices/n_26_variants/{er_stem}_pos.csv"
        ref_path_26 = f"{DATA_DIR}/mutation_prob_matrices/n_26_variants/{er_stem}_ref.csv"
        pos_path_relaxed = f"{DATA_DIR}/mutation_prob_matrices/relaxed_filters/{er_stem}_pos.csv"
        ref_path_relaxed = f"{DATA_DIR}/mutation_prob_matrices/relaxed_filters/{er_stem}_ref.csv"
        pos_path_strict = f"{DATA_DIR}/mutation_prob_matrices/strict_filters/{er_stem}_pos.csv"
        ref_path_strict = f"{DATA_DIR}/mutation_prob_matrices/strict_filters/{er_stem}_ref.csv"
    else:
        pos_path_26 = f"{DATA_DIR}/pos.csv"
        ref_path_26 = f"{DATA_DIR}/ref.csv"
        pos_path_relaxed = f"{DATA_DIR}/pos_mtscite.csv"
        ref_path_relaxed = f"{DATA_DIR}/ref_mtscite.csv"
        pos_path_strict = f"{DATA_DIR}/pos_mtscite_2.csv"
        ref_path_strict = f"{DATA_DIR}/ref_mtscite_2.csv"

    configs = {
        "n_26_variants": {
            "tree_dir":   f"{DATA_DIR}/tree_inference/n_26_variants",
            "positions":  pos_path_26,
            "reference":  ref_path_26,
            "cell_names": f"{DATA_DIR}/cell_names.csv",
        },
        "relaxed_filters": {
            "tree_dir":   f"{DATA_DIR}/tree_inference/relaxed_filters",
            "positions":  pos_path_relaxed,
            "reference":  ref_path_relaxed,
            "cell_names": f"{DATA_DIR}/cell_names_mtscite.csv",
        },
        "strict_filters": {
            "tree_dir":   f"{DATA_DIR}/tree_inference/strict_filters",
            "positions":  pos_path_strict,
            "reference":  ref_path_strict,
            "cell_names": f"{DATA_DIR}/cell_names_mtscite_2.csv",
        },
    }
    cfg = configs[VARIANT_SET]
    print(f"Variant set:   {VARIANT_SET}")
    print(f"  tree_dir:    {cfg['tree_dir']}")
    print(f"  tree file:   {TREE_FILENAME}")
    print(f"  error rate:  {ERROR_RATE}")
    print(f"  positions:   {cfg['positions']}")
    print(f"  reference:   {cfg['reference']}")
    print(f"  cell_names:  {cfg['cell_names']}")
    print(f"  fig out dir: {FIG_DIR}")
    return (
        DATA_DIR,
        ERROR_RATE,
        FIG_DIR,
        MUT_DIR,
        TCR_PATH,
        TREE_FILENAME,
        VARIANT_SET,
        cfg,
        configs,
        er_stem,
        pos_path_26,
        pos_path_relaxed,
        pos_path_strict,
        ref_path_26,
        ref_path_relaxed,
        ref_path_strict,
    )


@app.cell
def __(mo):
    mo.md(r"""## Load the inferred tree and the variant annotation""")
    return


@app.cell
def __(TREE_FILENAME, cfg, nx, os):
    tree_path = os.path.join(cfg["tree_dir"], TREE_FILENAME)
    tree = nx.drawing.nx_pydot.read_dot(tree_path)

    # mt-SCITE sometimes serializes a stray "\n" node; drop it if present.
    if "\\n" in tree.nodes():
        tree.remove_node("\\n")

    print(f"Loaded tree with {len(tree.nodes())} nodes and {len(tree.edges())} edges")
    return tree, tree_path


@app.cell
def __(VARIANT_SET, cfg, os, pd):
    # pos.csv / ref.csv have a single column "x" and one row per variant, in the
    # same order as the mutation indices used by mt-SCITE (1-indexed in the .gv).
    positions = pd.read_csv(cfg["positions"])["x"].tolist()
    references = pd.read_csv(cfg["reference"])["x"].tolist()
    assert len(positions) == len(references), "pos.csv / ref.csv length mismatch"

    n_variants = len(positions)
    print(f"Loaded {n_variants} variants")

    # For n_26_variants the upstream VOI file carries the alt allele in
    # "pos_REF>ALT" format, in the same row order as pos.csv. The R script
    # doesn't serialize alt to a sidecar, so we re-parse the VOI file here
    # to get labels like "2593G>A". For the relaxed / strict variant sets
    # the alt isn't available as a pre-existing file, so we fall back to
    # the plain "pos_REF" label.
    voi_path = "data/data_miller_maester_2022/4.3_vois_order.txt"
    alts = None
    if VARIANT_SET == "n_26_variants" and os.path.exists(voi_path):
        voi_lines = pd.read_csv(voi_path, header=None)[0].tolist()
        assert len(voi_lines) == n_variants, (
            f"VOI file length {len(voi_lines)} != n_variants {n_variants}"
        )
        # Each line is "<pos>_<REF>><ALT>" e.g. "2593_G>A".
        alts = [line.split(">")[-1] for line in voi_lines]

    if alts is not None:
        variant_label = {
            str(i + 1): f"{positions[i]}{references[i]}>{alts[i]}"
            for i in range(n_variants)
        }
    else:
        variant_label = {
            str(i + 1): f"{positions[i]}_{references[i]}"
            for i in range(n_variants)
        }
    return (
        alts,
        n_variants,
        positions,
        references,
        variant_label,
        voi_lines,
        voi_path,
    )


@app.cell
def __(cfg, os, pd):
    # Load cell barcode order for the current variant set. Row j (0-based) of
    # this file corresponds to mt-SCITE cell node "s<j>" in trees rendered
    # with the -a flag (cell attachment). Saved by create_count_input_mtSCITE_maester.R
    # alongside read_counts.npy / read_counts_mtscite.npy.
    assert os.path.exists(cfg["cell_names"]), (
        f"Cell names file not found: {cfg['cell_names']}. "
        "Re-run create_count_input_mtSCITE_maester.R to generate it."
    )
    cell_names = pd.read_csv(cfg["cell_names"])["cell"].tolist()
    cell_index_to_barcode = {f"s{j}": bc for j, bc in enumerate(cell_names)}
    print(f"Loaded {len(cell_names)} cell barcodes ({len(set(cell_names))} unique)")
    return cell_index_to_barcode, cell_names


@app.cell
def __(Counter, TCR_PATH, np, pd, sns):
    # ── Fixed clonotype palette ──────────────────────────────────────────────
    # Only colour the 11 clonotypes reported in the MAESTER paper (Miller et
    # al. 2022). Order and membership are fixed so colours stay identical
    # across variant sets.
    tcr_df = pd.read_csv(TCR_PATH, index_col=0)
    tcr_df = tcr_df[["BC", "TRB_CDR3"]].dropna(subset=["TRB_CDR3"]).copy()
    tcr_df["cell"] = tcr_df["BC"] + "-1"
    barcode_to_clonotype = dict(zip(tcr_df["cell"], tcr_df["TRB_CDR3"]))

    global_clonotype_counts = Counter(tcr_df["TRB_CDR3"])

    # Fixed list: the 11 clonotypes from the MAESTER paper
    top_clonotypes = [
        "CASSLVEEKLFF",
        "CASSFRQGYNEQFF",
        "CASSLEWGNPSTYEQYF",
        "CASSLTGGSYNEQFF",
        "CASSRYRGGTEAFF",
        "CASSPFEETQYF",
        "CSVEDLGMDSPSYNEQFF",
        "CATSGGWGGETQYF",
        "CASSQAGAANTEAFF",
        "CASSQVGHSADTQYF",
        "CASSLTSGDPTDTQYF",
    ]
    top_set = set(top_clonotypes)
    all_clones = list(top_clonotypes) + ["other", "no_tcr"]

    # Palette: first 10 from tab10, then indices 1 and 9-10 from Paired(20)
    tab10 = list(sns.color_palette("tab10", 10))
    paired = list(sns.color_palette("Paired", 20))
    extra = [paired[1], paired[9], paired[10]]
    palette = tab10 + extra  # 13 colours, we need 11

    clone_color = {
        ct: tuple(int(c * 255) for c in palette[i])
        for i, ct in enumerate(top_clonotypes)
    }
    clone_color["other"] = (192, 192, 192)   # silver
    clone_color["no_tcr"] = (240, 240, 240)  # near-white

    def rgb_to_hex(rgb):
        r, g, b = (int(np.clip(c, 0, 255)) for c in rgb)
        return f"#{r:02X}{g:02X}{b:02X}"

    print(f"Fixed palette: {len(top_clonotypes)} paper clonotypes (global counts):")
    for _ct in top_clonotypes:
        print(f"  {_ct:25s} {global_clonotype_counts.get(_ct, 0):5d}  {rgb_to_hex(clone_color[_ct])}")
    return (
        all_clones,
        barcode_to_clonotype,
        clone_color,
        extra,
        global_clonotype_counts,
        paired,
        palette,
        rgb_to_hex,
        tab10,
        tcr_df,
        top_clonotypes,
        top_set,
    )


@app.cell
def __():
    #tcr_df["TRB_CDR3"].value_counts().iloc[0:15]
    return


@app.cell
def __(Counter, barcode_to_clonotype, cell_index_to_barcode, top_set):
    # Map each cell node (s<j>) in the current tree to its clonotype bucket,
    # using the globally-fixed top_set / all_clones from the palette cell.
    raw_clonotype = {
        s: barcode_to_clonotype.get(bc) for s, bc in cell_index_to_barcode.items()
    }
    clonotype_counts = Counter(ct for ct in raw_clonotype.values() if ct is not None)

    clones_map = {}
    for s, ct in raw_clonotype.items():
        if ct is None:
            clones_map[s] = "no_tcr"
        elif ct in top_set:
            clones_map[s] = ct
        else:
            clones_map[s] = "other"

    n_with_tcr = sum(1 for v in raw_clonotype.values() if v is not None)
    n_other = sum(1 for v in clones_map.values() if v == "other")
    print(f"Cells with TCR data: {n_with_tcr} / {len(raw_clonotype)}")
    print(f"  in top clonotypes: {n_with_tcr - n_other}")
    print(f"  other:             {n_other}")
    print(f"  no_tcr:            {len(raw_clonotype) - n_with_tcr}")
    return (
        clones_map,
        clonotype_counts,
        ct,
        n_other,
        n_with_tcr,
        raw_clonotype,
        s,
    )


@app.cell
def __(tree):
    # mt-SCITE adds a pseudo-root above all variants (node index = n_variants + 1).
    # We identify it as the unique in-degree-0 node.
    root_candidates = [n for n, d in tree.in_degree() if d == 0]
    assert len(root_candidates) == 1, f"Expected 1 root, found {root_candidates}"
    root_node = root_candidates[0]
    print(f"Root (pseudo-root) node: {root_node}")
    return root_candidates, root_node


@app.cell
def __(all_clones, clones_map, nx, pd, root_node, tree):
    # Propagate clonotype counts up the tree. Each leaf cell (s<j>) contributes
    # one count to its clonotype bucket; each internal mutation node accumulates
    # counts from all descendants. This mirrors dfs_clones_count / purity /
    # mix_clones_colors from the YFV notebook (pretty_trees_*_YFV2001.ipynb).
    def new_count_row(all_clone_names, clone_name=None):
        row = pd.Series(data=0, index=all_clone_names)
        if clone_name is not None:
            row[clone_name] = 1
        return row

    def dfs_clones_count(g, clones, all_clone_names, source_node):
        # Seed each leaf cell node with a one-hot row for its clonotype.
        clones_count = pd.DataFrame({
            s: new_count_row(all_clone_names, ct)
            for s, ct in clones.items()
            if s in g.nodes
        })
        # Walk DFS; on each reverse edge (backtracking out of the subtree rooted
        # at post_node), add the subtree counts into its parent's column.
        for pre_node, post_node, edge_label in nx.dfs_labeled_edges(g, source_node):
            if edge_label != "reverse" or pre_node == post_node:
                continue
            pre_counter = clones_count.get(
                pre_node, new_count_row(all_clone_names)
            )
            if post_node not in clones_count.columns:
                continue
            clones_count[pre_node] = pre_counter + clones_count[post_node]
        return clones_count

    def purity(clones_count):
        # Normalize per-column so each node's counts sum to 1.
        totals = clones_count.sum(axis=0)
        return clones_count.div(totals.replace(0, 1), axis=1)

    clones_count = dfs_clones_count(tree, clones_map, all_clones, root_node)
    clones_purity = purity(clones_count)
    n_leaves_mapped = sum(1 for s in clones_map if s in tree.nodes)
    print(
        f"Propagated clonotype counts for {n_leaves_mapped} cell leaves "
        f"across {clones_count.shape[1]} nodes"
    )
    return (
        clones_count,
        clones_purity,
        dfs_clones_count,
        n_leaves_mapped,
        new_count_row,
        purity,
    )


@app.cell
def __(tree):
    tree
    return


@app.cell
def __(root_node):
    root_node
    return


@app.cell
def __(all_clones):
    all_clones
    return


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Style and render the tree

        Conventions (kept compatible with the YFV notebook so a gene-expression
        overlay can be dropped in later):

        - Pseudo-root: a small, distinct node.
        - Mutation nodes: light-gray fill, labeled `pos_ref`.
        - Edges: thin arrows, so labels stay legible for larger trees.
        """
    )
    return


@app.cell
def __(
    clone_color,
    clones_purity,
    np,
    rgb_to_hex,
    root_node,
    tree,
    variant_label,
):
    # Mix descendant clonotype colors for a mutation node, weighted by purity
    # (equivalent to YFV's mix_clones_colors). `no_tcr` cells are treated as
    # transparent -- they don't contribute to the mix, and the remaining
    # clonotype fractions are renormalized to sum to 1. If every descendant
    # lacks a TCR (or the node has no descendants in the map), return None
    # so the caller can fall back to a neutral gray.
    def mix_clones_colors(node_name, purities, color_by_clone):
        node_purities = purities[node_name].copy()
        if "no_tcr" in node_purities.index:
            node_purities["no_tcr"] = 0
        total = node_purities.sum()
        if total == 0:
            return None
        node_purities = node_purities / total
        color = np.zeros(3)
        for clone, frac in node_purities.items():
            color += frac * np.array(color_by_clone[clone])
        return color.astype(int)

    # Set global defaults. Note: we re-assign `tree.graph["node"/"edge"/"graph"]`
    # wholesale rather than mutating, so the read_dot defaults (e.g. deeppink4)
    # don't survive and override our per-node fills.
    # pydot does not quote multi-value attributes like "filled,solid", which
    # graphviz then parses as a syntax error; keep each attr a single token.
    tree.graph["node"] = {
        "shape": "ellipse",
        "style": "filled",
        "color": "black",
        "fontcolor": "black",
        "fontname": "Helvetica",
        "fontsize" : 24
    }
    tree.graph["edge"] = {"arrowsize": "0.6", "color": "black"}
    tree.graph["graph"] = {"rankdir": "TB", "bgcolor": "white"}

    # Per-node styling. Cell nodes (s<j>) are marked for removal so only
    # mutation nodes + root are rendered; their clonotypes have already been
    # aggregated into mutation node colors via clones_purity.
    cell_nodes_to_remove = []
    for n in tree.nodes:
        node_dict = tree.nodes[n]
        if n == root_node:
            node_dict["label"] = "root"
            node_dict["shape"] = "point"
            node_dict["fillcolor"] = "black"
            node_dict["color"] = "black"
            #node_dict["width"] = "0.15"
            #node_dict["height"] = "0.15"
        elif n.startswith("s"):
            cell_nodes_to_remove.append(n)
        elif n in variant_label:
            node_dict["label"] = variant_label[n]
            node_dict["fontcolor"] = "black"
            mixed = None
            if n in clones_purity.columns:
                mixed = mix_clones_colors(n, clones_purity, clone_color)
            if mixed is not None:
                node_dict["fillcolor"] = rgb_to_hex(mixed)
            else:
                # No TCR-annotated descendants -> fallback gray.
                node_dict["fillcolor"] = "#EEF0F0"
        else:
            # Dangling node (should not happen after the \n cleanup above).
            node_dict["label"] = n
            node_dict["fillcolor"] = "red"

    # Drop cell leaves so the rendered tree stays compact (26 mutation nodes
    # + root for n_26_variants). ~1400 leaves would be unreadable.
    tree.remove_nodes_from(cell_nodes_to_remove)

    # Expose the same tree object under a new name so the render cell can
    # declare an explicit dependency on "styled_tree" — this forces marimo
    # (and the dependency-ordered exported script) to run styling first.
    styled_tree = tree
    print(
        f"Styled {len(tree.nodes)} nodes "
        f"(removed {len(cell_nodes_to_remove)} cell leaves)"
    )
    return (
        cell_nodes_to_remove,
        mix_clones_colors,
        mixed,
        n,
        node_dict,
        styled_tree,
    )


@app.cell
def __(FIG_DIR, TREE_FILENAME, nx, os, plt, root_node, styled_tree):
    # Graphviz computes the tree layout (node x/y); matplotlib draws the
    # figure. This way fontsize, figsize, and DPI follow matplotlib
    # conventions -- identical to plot_error_rates.py / plot_purity.py --
    # so the SVG lands at the exact physical size and Inkscape never
    # has to rescale.

    os.makedirs(FIG_DIR, exist_ok=True)
    stem = os.path.splitext(TREE_FILENAME)[0]
    svg_out = os.path.join(FIG_DIR, f"{stem}_tree.svg")
    pdf_out = os.path.join(FIG_DIR, f"{stem}_tree.pdf")
    png_out = os.path.join(FIG_DIR, f"{stem}_tree.png")

    # Layout via pydot (uses the graphviz binary on $PATH). `rankdir=TB` is
    # already attached to styled_tree.graph["graph"] from the styling cell,
    # so pydot_layout honors it without extra args.
    pos = nx.drawing.nx_pydot.pydot_layout(styled_tree, prog="dot")

    # Physical canvas -- set here to whatever the tree panel in the combined
    # figure should be. No downstream scaling in Inkscape, so fontsize below
    # is what appears on the page.
    FIG_W_CM, FIG_H_CM = 12.5, 8
    fig, ax = plt.subplots(figsize=(FIG_W_CM / 2.54, FIG_H_CM / 2.54))

    # Edges: thin black lines parent -> child.
    for _u, _v in styled_tree.edges():
        _x0, _y0 = pos[_u]
        _x1, _y1 = pos[_v]
        ax.plot([_x0, _x1], [_y0, _y1],
                color="black", linewidth=0.6, zorder=1)

    # Nodes: root is a small black dot, mutation nodes are filled ellipses
    # colored by the purity-weighted clonotype mix computed in the styling
    # cell (read via styled_tree.nodes[n]["fillcolor"]).
    NODE_SIZE_PT2 = 170     # scatter marker area (pt^2)
    ROOT_SIZE_PT2 = 55
    LABEL_FONTSIZE = 10
    LABEL_OFFSET_PT = -10   # negative: shift label below the node

    for _n in styled_tree.nodes():
        _x, _y = pos[_n]
        _attrs = styled_tree.nodes[_n]
        if _n == root_node:
            ax.scatter(_x, _y, s=ROOT_SIZE_PT2, c="black", zorder=2)
            continue
        ax.scatter(
            _x, _y,
            s=NODE_SIZE_PT2,
            marker="s",           # square for mutation nodes
            c=[_attrs.get("fillcolor", "#CCCCCC")],
            edgecolors="black",
            linewidths=0.4,
            zorder=2,
        )
        _label = _attrs.get("label")
        if _label:
            ax.annotate(
                _label,
                xy=(_x, _y),
                xytext=(0, LABEL_OFFSET_PT),
                textcoords="offset points",
                ha="center",
                va="top",             # anchor top of label; text extends downward
                fontsize=LABEL_FONTSIZE,
                rotation=90,         # read top-to-bottom so first char sits near node
            )

    # Small margin so rotated labels don't clip at the top edge.
    ax.margins(x=0.02, y=0.25)
    ax.set_axis_off()
    fig.tight_layout(pad=0.2)

    fig.savefig(svg_out, bbox_inches="tight", transparent=True)
    fig.savefig(pdf_out, bbox_inches="tight", transparent=True)
    fig.savefig(png_out, bbox_inches="tight", dpi=300)
    print(f"Wrote {svg_out}")
    print(f"Wrote {pdf_out}")
    print(f"Wrote {png_out}")
    fig
    return (
        FIG_H_CM,
        FIG_W_CM,
        LABEL_FONTSIZE,
        LABEL_OFFSET_PT,
        NODE_SIZE_PT2,
        ROOT_SIZE_PT2,
        ax,
        fig,
        pdf_out,
        png_out,
        pos,
        stem,
        svg_out,
    )


@app.cell
def __(
    FIG_DIR,
    clone_color,
    clonotype_counts,
    os,
    plt,
    rgb_to_hex,
    stem,
    styled_tree,
    top_clonotypes,
):
    # Legend mapping fill color to TRB_CDR3 clonotype. Saved alongside the
    # tree render so the figure can be composed externally. Depends on
    # styled_tree so it only runs once the tree is styled and rendered.
    import matplotlib.patches as mpatches

    _ = styled_tree  # enforce ordering after styling/render

    legend_entries = []
    for _ct in top_clonotypes:
        n_in_tree = clonotype_counts.get(_ct, 0)
        label = f"{_ct}  (n={n_in_tree})"
        legend_entries.append((rgb_to_hex(clone_color[_ct]), label, "black"))
    legend_entries.append((rgb_to_hex(clone_color["other"]), "Other clonotype", "black"))
    legend_entries.append((rgb_to_hex(clone_color["no_tcr"]), "No TCR data", "#999999"))

    handles = [
        mpatches.Patch(facecolor=fc, edgecolor=ec, label=lbl)
        for fc, lbl, ec in legend_entries
    ]

    legend_fig, legend_ax = plt.subplots(
        figsize=(4.5, 0.28 * len(handles) + 0.3)
    )
    legend_ax.legend(
        handles=handles,
        loc="center",
        frameon=False,
        fontsize=9,
        handlelength=1.5,
        handleheight=1.2,
    )
    legend_ax.axis("off")
    legend_fig.tight_layout()

    legend_pdf = os.path.join(FIG_DIR, f"{stem}_tcr_legend.pdf")
    legend_png = os.path.join(FIG_DIR, f"{stem}_tcr_legend.png")
    legend_svg = os.path.join(FIG_DIR, f"{stem}_tcr_legend.svg")

    legend_fig.savefig(legend_pdf, bbox_inches="tight", transparent=True)
    legend_fig.savefig(legend_png, bbox_inches="tight", dpi=300)
    legend_fig.savefig(legend_svg, bbox_inches="tight", dpi=300)

    print(f"Wrote {legend_pdf}")
    print(f"Wrote {legend_png}")

    legend_fig
    return (
        handles,
        label,
        legend_ax,
        legend_entries,
        legend_fig,
        legend_pdf,
        legend_png,
        legend_svg,
        mpatches,
        n_in_tree,
    )


@app.cell
def __(mo):
    mo.md(
        r"""
        ## TODO: overlay gene expression on the tree

        Planned next step — analogous to the YFV notebook
        (`software/mt-SCITE/Notebooks/pretty_trees_with_gene_expression_YFV2001.ipynb`):

        1. Load a per-cell gene-expression matrix for the MAESTER dataset.
        2. Map each cell to its placement in the tree (leaf node or mutation node).
        3. Color cell/leaf nodes by a chosen gene's normalized expression
           using a viridis palette, leaving mutation nodes in light gray.

        MAESTER trees inferred so far only contain mutation nodes (no per-cell
        leaves) because mt-SCITE output here is a mutation tree, so the overlay
        will require either (a) attaching cells as leaves via their
        highest-posterior attachment, or (b) coloring mutation nodes by the
        mean expression of the cells attached to them.
        """
    )
    return


@app.cell
def __():
    import marimo as mo
    return (mo,)


if __name__ == "__main__":
    app.run()
