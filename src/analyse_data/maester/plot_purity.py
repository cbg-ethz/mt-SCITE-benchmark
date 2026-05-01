import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __(mo):
    mo.md(
        r"""
        # Tree-node purity for MAESTER mt-SCITE inference

        Adapts `software/mt-SCITE/Notebooks/Purity_in_Seurat_clones_P9855.ipynb`
        and `Purity_in_Seurat_clones_YFV2001.ipynb` to the MAESTER BPDCN712
        dataset. The ground-truth "clone" labels are T-cell receptor
        (TRB_CDR3) clonotypes — restricted to the 11 clonotypes reported in
        Miller et al. 2022 — and the grouping side is the descendant set of
        each mutation node in the mt-SCITE tree.

        For each mutation node $n$ with $|S_d(n)| \ge 2$ annotated
        descendants:

        $$\text{node\_purity}(n)
          = \max_{c=1,\dots,C}
            \frac{|S_d(n) \cap S_b(c)|}{|S_d(n)|}$$

        $$\text{tree\_purity} = \frac{1}{N} \sum_n \text{node\_purity}(n)$$

        Cells without a top-11 TCR are dropped from $S$ entirely (no
        `other` / `no_tcr` bucket), so $|S|$ is a strict subset of the tree
        leaves.
        """
    )
    return


@app.cell
def __():
    from collections import Counter
    import os

    import networkx as nx
    import pandas as pd
    return Counter, nx, os, pd


@app.cell
def __(mo):
    mo.md(r"""## Config: switch between variant sets""")
    return


@app.cell
def __():
    # Switch between variant sets. Currently only the n_26_variants tree is
    # required for the manuscript; relaxed/strict are ready for follow-up.
    VARIANT_SET = "n_26_variants"

    TREE_FILENAMES = {
        "n_26_variants":   "_ml0.gv",        # optimised MAP tree
        "relaxed_filters": "optim_ml0.gv",
        "strict_filters":  "optim_ml0.gv",
    }

    DATA_DIR = "results/data_analysis/maester"
    TCR_PATH = "data/data_miller_maester_2022/GSM5534712_BPDCN712_TCR_clonotypes.csv"

    configs = {
        "n_26_variants": {
            "tree_dir":   f"{DATA_DIR}/tree_inference/n_26_variants",
            "cell_names": f"{DATA_DIR}/cell_names.csv",
        },
        "relaxed_filters": {
            "tree_dir":   f"{DATA_DIR}/tree_inference/relaxed_filters",
            "cell_names": f"{DATA_DIR}/cell_names_mtscite.csv",
        },
        "strict_filters": {
            "tree_dir":   f"{DATA_DIR}/tree_inference/strict_filters",
            "cell_names": f"{DATA_DIR}/cell_names_mtscite_2.csv",
        },
    }
    cfg = configs[VARIANT_SET]
    TREE_FILENAME = TREE_FILENAMES[VARIANT_SET]

    print(f"Variant set: {VARIANT_SET}")
    print(f"  tree_dir:    {cfg['tree_dir']}")
    print(f"  tree file:   {TREE_FILENAME}")
    print(f"  cell_names:  {cfg['cell_names']}")
    print(f"  TCR file:    {TCR_PATH}")
    return (
        DATA_DIR,
        TCR_PATH,
        TREE_FILENAME,
        TREE_FILENAMES,
        VARIANT_SET,
        cfg,
        configs,
    )


@app.cell
def __(mo):
    mo.md(r"""## Load cell-barcode ↔ tree-leaf mapping""")
    return


@app.cell
def __(cfg, os, pd):
    # Row j (0-based) of cell_names.csv = mt-SCITE leaf node s<j>.
    # Saved by create_count_input_mtSCITE_maester.R.
    assert os.path.exists(cfg["cell_names"]), (
        f"Cell names file not found: {cfg['cell_names']}"
    )
    cell_names = pd.read_csv(cfg["cell_names"])["cell"].tolist()
    cell_index_to_barcode = {f"s{j}": bc for j, bc in enumerate(cell_names)}
    print(f"Loaded {len(cell_names)} cell barcodes ({len(set(cell_names))} unique)")
    return cell_index_to_barcode, cell_names


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Ground-truth clones: 11 MAESTER TRB_CDR3 clonotypes

        Fixed list copied from `plot_tree.py` (the 11 TCR clonotypes reported
        in the MAESTER paper). Cells with any other TRB_CDR3 or with no TCR
        call are dropped — they are not mapped to a single `other` bucket
        (which would inflate purity for subtrees they dominate).
        """
    )
    return


@app.cell
def __(TCR_PATH, pd):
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

    tcr_df = pd.read_csv(TCR_PATH, index_col=0)
    tcr_df = tcr_df[["BC", "TRB_CDR3"]].dropna(subset=["TRB_CDR3"]).copy()
    tcr_df["cell"] = tcr_df["BC"].astype(str) + "-1"

    tcr_top = tcr_df[tcr_df["TRB_CDR3"].isin(top_set)]
    barcode_to_clonotype = dict(zip(tcr_top["cell"], tcr_top["TRB_CDR3"]))

    print(f"Cells with any TRB_CDR3:           {len(tcr_df):>5d}")
    print(f"Cells with a top-11 TRB_CDR3:      {len(tcr_top):>5d}")
    print(
        f"Top-11 clonotypes present in data: "
        f"{tcr_top['TRB_CDR3'].nunique()} / {len(top_clonotypes)}"
    )
    return barcode_to_clonotype, tcr_df, tcr_top, top_clonotypes, top_set


@app.cell
def __():
    return


@app.cell
def __(
    Counter,
    barcode_to_clonotype,
    cell_index_to_barcode,
    pd,
    top_clonotypes,
):
    # clones_map: {s<j>: top-11 TRB_CDR3} for tree leaves whose barcode has
    # a top-11 TCR call. Leaves without a top-11 TCR are dropped — no bucket.
    clones_map = {
        s: barcode_to_clonotype[bc]
        for s, bc in cell_index_to_barcode.items()
        if bc in barcode_to_clonotype
    }

    print(
        f"|S| = leaves with a top-11 TCR: "
        f"{len(clones_map)} / {len(cell_index_to_barcode)}"
    )
    print("\nPer-clone counts in S:")
    print(
        pd.Series(Counter(clones_map.values()))
        .reindex(top_clonotypes)
        .fillna(0)
        .astype(int)
        .to_string()
    )
    return (clones_map,)


@app.cell
def __(mo):
    mo.md(r"""## Load the inferred tree""")
    return


@app.cell
def __():
    return


@app.cell
def __(TREE_FILENAME, cfg, nx, os):
    tree_path = os.path.join(cfg["tree_dir"], TREE_FILENAME)
    tree = nx.drawing.nx_pydot.read_dot(tree_path)
    # mt-SCITE sometimes serialises a stray "\n" node; drop it if present.
    if "\\n" in tree.nodes():
        tree.remove_node("\\n")
    print(f"Loaded tree with {len(tree.nodes())} nodes and {len(tree.edges())} edges")
    return tree, tree_path


@app.cell
def __(tree):
    root_candidates = [n for n, d in tree.in_degree() if d == 0]
    assert len(root_candidates) == 1, f"Expected 1 root, found {root_candidates}"
    root_node = root_candidates[0]
    print(f"Root (pseudo-root) node: {root_node}")
    return root_candidates, root_node


@app.cell
def __(mo):
    mo.md(
        r"""
        ## DFS: per-node descendant counts, per clone

        Mirrors `dfs_clones_count` in `plot_tree.py`. Each leaf `s<j>`
        contributes a one-hot row for its clone; each mutation node
        accumulates counts from all its descendants.
        """
    )
    return


@app.cell
def __(clones_map, nx, pd, root_node, top_clonotypes, tree):
    def new_count_row(all_clone_names, clone_name=None):
        row = pd.Series(data=0, index=all_clone_names)
        if clone_name is not None:
            row[clone_name] = 1
        return row

    def dfs_clones_count(g, clones, all_clone_names, source_node):
        clones_count = pd.DataFrame({
            s: new_count_row(all_clone_names, ct)
            for s, ct in clones.items()
            if s in g.nodes
        })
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

    clones_count = dfs_clones_count(tree, clones_map, top_clonotypes, root_node)
    print(
        f"clones_count shape: {clones_count.shape}  "
        f"(rows=clones, cols=nodes with descendants in S)"
    )
    return clones_count, dfs_clones_count, new_count_row


@app.cell
def __(clones_count):
    clones_count
    return


@app.cell
def __(clones_count, clones_map, tree):
    mut_nodes_all   = [n for n in tree.nodes if not str(n).startswith("s")]
    mut_nodes_in_cc = [n for n in clones_count.columns if not str(n).startswith("s")]            
    empty = sorted(set(mut_nodes_all) - set(mut_nodes_in_cc), key=int)
    print(f"mutation nodes in tree:        {len(mut_nodes_all)}")                                
    print(f"mutation nodes in clones_count:{len(mut_nodes_in_cc)}")
    print(f"empty (no top-11 descendants): {empty}")  
    print(f"Thus the number of columns is: #mutation nodes with at least 2 decendants + #cells with a TCR  == {len(mut_nodes_in_cc) + len(clones_map)}")
    return empty, mut_nodes_all, mut_nodes_in_cc


@app.cell
def __():
    return


@app.cell
def __(mo):
    mo.md(r"""## Reduce to tree purity""")
    return


@app.cell
def __(totals):
    totals
    return


@app.cell
def __(clones_count, root_node):
    totals = clones_count.sum(axis=0)
    clones_purity = clones_count.div(totals.replace(0, 1), axis=1)
    node_purity = clones_purity.max(axis=0)

    # Average over mutation nodes only (exclude leaf s<j> columns), with
    # |S_d(n)| >= 2 annotated descendants.
    mutation_nodes = [
        n for n in clones_count.columns if not str(n).startswith("s")
    ]
    eligible = [n for n in mutation_nodes if totals[n] >= 2]

    tree_purity = node_purity[eligible].mean()

    print(f"N mutation nodes with |S_d(n)| >= 2: {len(eligible)}")
    print(f"|S| at root ({root_node}):            {int(totals[root_node])}")
    print()
    print(f"tree_purity = {tree_purity:.4f}")
    return (
        clones_purity,
        eligible,
        mutation_nodes,
        node_purity,
        totals,
        tree_purity,
    )


@app.cell
def __(mo):
    mo.md(r"""## Per-mutation-node breakdown""")
    return


@app.cell
def __(clones_purity, eligible, node_purity, pd, totals):
    breakdown = pd.DataFrame({
        "descendants": totals[eligible].astype(int),
        "node_purity": node_purity[eligible].round(4),

        "top_clone":   clones_purity[eligible].idxmax(axis=0),
    })
    breakdown.index = breakdown.index.astype(str)
    breakdown = breakdown.sort_index(key=lambda idx: idx.astype(int))
    breakdown
    return (breakdown,)


@app.cell
def __(mo):
    mo.md(r"""## Spot-check against a direct descendant enumeration""")
    return


@app.cell
def __(DATA_DIR, VARIANT_SET, pd):
    # pos.csv / ref.csv use the same variant ordering as mt-SCITE's 1-based
    # mutation node IDs, so variant_label["1"] == "2593_G" for n_26_variants
    # — matches the labels in plot_tree.py's rendered trees.
    _variant_files = {
        "n_26_variants":   (f"{DATA_DIR}/pos.csv",           f"{DATA_DIR}/ref.csv"),
        "relaxed_filters": (f"{DATA_DIR}/pos_mtscite.csv",   f"{DATA_DIR}/ref_mtscite.csv"),
        "strict_filters":  (f"{DATA_DIR}/pos_mtscite_2.csv", f"{DATA_DIR}/ref_mtscite_2.csv"),
    }
    _pos_path, _ref_path = _variant_files[VARIANT_SET]
    _positions  = pd.read_csv(_pos_path)["x"].tolist()
    _references = pd.read_csv(_ref_path)["x"].tolist()
    variant_label = {
        str(i + 1): f"{_positions[i]}_{_references[i]}"
        for i in range(len(_positions))
    }
    return (variant_label,)


@app.cell
def __(
    Counter,
    clones_map,
    eligible,
    node_purity,
    nx,
    root_node,
    tree,
    variant_label,
):
    # Independent recomputation of node_purity for the non-root mutation node
    # with the most annotated descendants, to confirm the DFS reduction.
    nonroot = [n for n in eligible if n != root_node]
    check_node = "1" #max(nonroot, key=lambda n: totals[n])
    check_label = variant_label.get(str(check_node), "(pseudo-root)")

    leaves_below = [
        d for d in nx.descendants(tree, check_node)
        if str(d).startswith("s") and d in clones_map
    ]
    ctr = Counter(clones_map[s] for s in leaves_below)
    top_clone, top_n = ctr.most_common(1)[0]
    manual = top_n / len(leaves_below)

    print(f"Spot-check node {check_node} ({check_label}):")
    print(f"  descendants in S: {len(leaves_below)}")
    print(f"  top clone: {top_clone} ({top_n}/{len(leaves_below)})")
    print(f"  manual node_purity:  {manual:.4f}")
    print(f"  reduced node_purity: {node_purity[check_node]:.4f}")
    assert abs(manual - node_purity[check_node]) < 1e-9
    return (
        check_label,
        check_node,
        ctr,
        leaves_below,
        manual,
        nonroot,
        top_clone,
        top_n,
    )


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Tree purity across error rates

        Read every `<error_rate>_ml0.gv` tree in the tree dir, run the same
        purity reduction, and plot the curve — analogous to panel b of the
        error-rate figure in the manuscript. The learned (CV-best) error
        rate is auto-detected from the `learned_<error_rate>_*.gv` file that
        the workflow writes at the chosen rate and drawn as a red dashed
        line.
        """
    )
    return


@app.cell
def __():
    from glob import glob
    import re

    import matplotlib.pyplot as plt
    import seaborn as sns
    return glob, plt, re, sns


@app.cell
def __(plt, sns):
    # Shared styling, matches plot_error_rates.py so purity/likelihood
    # panels can be laid out side-by-side with consistent fonts and spines.
    sns.set_style("white")
    sns.set_context("notebook")

    def plot_style(figsize=(12, 6), labelsize=20, titlesize=24,
                   ticklabelsize=14, **kwargs):
        basic_style = {
            "figure.figsize":    figsize,
            "axes.labelsize":    labelsize,
            "axes.titlesize":    titlesize,
            "xtick.labelsize":   ticklabelsize,
            "ytick.labelsize":   ticklabelsize,
            "axes.spines.top":   True,
            "axes.spines.right": True,
            "axes.spines.left":  True,
            "axes.grid":         False,
            "axes.grid.axis":    "y",
        }
        basic_style.update(kwargs)
        return plt.rc_context(rc=basic_style)

    blue = sns.xkcd_rgb["ocean blue"]
    return blue, plot_style


@app.cell
def __(cfg, glob, os, re):
    # Collect per-error-rate optimised trees: <error_rate>_ml0.gv.
    per_er_paths = sorted(
        p for p in glob(os.path.join(cfg["tree_dir"], "*_ml0.gv"))
        if re.match(r"^[0-9.]+_ml0\.gv$", os.path.basename(p))
    )
    per_er_rates = [
        float(re.match(r"^([0-9.]+)_ml0\.gv$", os.path.basename(p)).group(1))
        for p in per_er_paths
    ]

    # Learned (CV-best) error rate: read from the learned_<er>_*.gv sentinel.
    learned_matches = [
        re.match(r"^learned_([0-9.]+)_.*\.gv$", os.path.basename(p))
        for p in glob(os.path.join(cfg["tree_dir"], "learned_*.gv"))
    ]
    learned_rates = sorted({float(m.group(1)) for m in learned_matches if m})
    assert len(learned_rates) == 1, (
        f"Expected exactly one learned error rate, got {learned_rates}"
    )
    learned_er = learned_rates[0]

    print(f"Per-error-rate trees: {len(per_er_paths)}")
    print(f"Learned error rate:   {learned_er}")
    return (
        learned_er,
        learned_matches,
        learned_rates,
        per_er_paths,
        per_er_rates,
    )


@app.cell
def __(clones_map, dfs_clones_count, nx, top_clonotypes):
    def compute_tree_purity(tree_path):
        g = nx.drawing.nx_pydot.read_dot(tree_path)
        if "\\n" in g.nodes():
            g.remove_node("\\n")
        roots = [n for n, d in g.in_degree() if d == 0]
        assert len(roots) == 1, f"{tree_path}: expected 1 root, got {roots}"
        root = roots[0]

        counts = dfs_clones_count(g, clones_map, top_clonotypes, root)
        totals_ = counts.sum(axis=0)
        per_node = counts.div(totals_.replace(0, 1), axis=1).max(axis=0)

        mut_nodes = [n for n in counts.columns if not str(n).startswith("s")]
        eligible_ = [n for n in mut_nodes if totals_[n] >= 2]
        return {
            "tree_purity": per_node[eligible_].mean(),
            "n_eligible_nodes": len(eligible_),
            "n_samples_at_root": int(totals_[root]),
        }
    return (compute_tree_purity,)


@app.cell
def __(compute_tree_purity, pd, per_er_paths, per_er_rates):
    purity_by_er = pd.DataFrame(
        [
            {"error_rate": er, **compute_tree_purity(p)}
            for er, p in zip(per_er_rates, per_er_paths)
        ]
    ).sort_values("error_rate").reset_index(drop=True)
    purity_by_er
    return (purity_by_er,)


@app.cell
def __(VARIANT_SET, learned_er, os, plot_style, plt, purity_by_er):
    er_order = purity_by_er["error_rate"].tolist()
    positions = list(range(len(er_order)))

    # Learned error rate as red dashed vertical line. Interpolate its
    # position on the categorical x-axis if it's not exactly in the grid.
    if learned_er in er_order:
        learned_pos = er_order.index(learned_er)
    else:
        import bisect
        learned_pos = bisect.bisect_left(er_order, learned_er) - 0.5

    with plot_style(figsize=(3.8, 2.3), ticklabelsize=12, labelsize=12):
        fig, ax = plt.subplots(figsize=(3.8, 2.3))

        ax.plot(positions, purity_by_er["tree_purity"].values,
                color="black", linewidth=1.5, marker="o", markersize=3)
        ax.axvline(learned_pos, color="red", linestyle="dashed",
                   linewidth=1.5, label="Learned error rate")

        ax.set_xticks(positions)
        ax.set_xticklabels(
            [f"{er:.5f}".rstrip("0").rstrip(".") for er in er_order],
            rotation=90,
        )
        ax.xaxis.set_tick_params(pad=-4)
        ax.set_xlabel("Error rate")
        ax.set_ylabel("Purity")
        ax.set_ylim(0.0, 1.0)
        ax.grid(axis="both")
        ax.legend(loc="lower left", frameon=False)

        fig_path = f"results/data_analysis/maester/figures/{VARIANT_SET}/purity_vs_error_rate.png"
        svg_path = f"results/data_analysis/maester/figures/{VARIANT_SET}/purity_vs_error_rate.svg"
        os.makedirs(os.path.dirname(fig_path), exist_ok=True)
        fig.savefig(fig_path, bbox_inches="tight", dpi=300)
        fig.savefig(svg_path, bbox_inches="tight")
        print(f"Saved: {fig_path}")
        plt.show()
    return (
        ax,
        bisect,
        er_order,
        fig,
        fig_path,
        learned_pos,
        positions,
        svg_path,
    )


@app.cell
def __():
    import marimo as mo
    return (mo,)


if __name__ == "__main__":
    app.run()
