import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __():
    import marimo as mo
    import importlib.util
    from pathlib import Path

    import numpy as np
    import networkx as nx
    import pandas as pd

    from Bio import Phylo

    def _find_project_root():
        for parent in [Path.cwd(), *Path.cwd().parents]:
            if (parent / "src" / "method_comparison" / "cell_cell_distance.py").is_file():
                return parent
        raise RuntimeError(
            "Could not locate project root from cwd "
            f"{Path.cwd()}; launch marimo from inside the project tree."
        )

    project_root = _find_project_root()
    sim_data_dir = project_root / "results" / "simulated_data"
    inference_cell_dir = project_root / "results" / "inference_output_cell"

    # Reuse cell_cell_distance_from_mutation_tree for SCITE/mt-SCITE loaders later.
    _cc_path = project_root / "src" / "method_comparison" / "cell_cell_distance.py"
    _spec = importlib.util.spec_from_file_location(
        "mt_scite_cell_cell_distance", _cc_path
    )
    _cc_module = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_cc_module)
    cell_cell_distance_from_mutation_tree = _cc_module.cell_cell_distance_from_mutation_tree
    return (
        Path,
        Phylo,
        cell_cell_distance_from_mutation_tree,
        importlib,
        inference_cell_dir,
        mo,
        np,
        nx,
        pd,
        project_root,
        sim_data_dir,
    )


@app.cell
def __(mo):
    mo.md(
        r"""
        # Cell-cell distance RMSE — method comparison

        For each true error rate, computes the per-seed root mean squared
        error (RMSE = sqrt(mean(diff²))) between every inference method's
        cell-cell distance matrix and the ground-truth distance matrix
        (`cell_cell_distance_<seed>.npy`), then averages over 10 seeds. Same
        units as D_true (a single pair's typical absolute error); the sqrt
        compresses the dynamic range vs raw MSE so smaller-error methods
        stay legible next to UPGMA. Bars show mean RMSE; whiskers show ±0.5 SD.

        Currently registered: **UPGMA**. To plug in another method, write a
        loader with signature `(condition, seed, num_cells) -> np.ndarray`
        (the cell-cell distance matrix) and add it to the `METHODS` dict.
        """
    )
    return


@app.cell
def __(Phylo, np, nx):
    def parse_cell_tree_newick(path):
        """Parse a Newick file with cells at the leaves into an undirected
        weighted networkx.Graph. Edge weights are the Newick branch lengths
        (zero for sister leaves merged at zero distance by UPGMA). Internal
        nodes are auto-labeled and ignored by the leaf-only distance lookup.
        """
        tree = Phylo.read(str(path), "newick")
        graph = nx.Graph()

        def _add(clade, parent_label):
            label = clade.name or f"_inner_{id(clade)}"
            graph.add_node(label)
            if parent_label is not None:
                # Bio.Phylo stores branch length on the child clade.
                weight = float(clade.branch_length or 0.0)
                graph.add_edge(parent_label, label, weight=weight)
            for child in clade.clades:
                _add(child, label)

        _add(tree.root, None)
        return graph


    def cell_cell_distance_from_cell_tree(graph, num_cells):
        """Patristic cell-cell distance for a tree where cells are leaves
        (UPGMA, NJ, …). Sums Newick branch lengths along the path between
        each `cell{i+1}` pair, so identical-profile cells joined by a zero-
        length cherry have distance 0 -- consistent with the mutation-tree
        metric where cells on the same attachment node also have distance 0.
        """
        cell_idx = {f"cell{i + 1}": i for i in range(num_cells)}
        D = np.zeros((num_cells, num_cells), dtype=float)
        for src, dists in nx.all_pairs_dijkstra_path_length(graph, weight="weight"):
            if src not in cell_idx:
                continue
            i = cell_idx[src]
            for tgt, d in dists.items():
                j = cell_idx.get(tgt)
                if j is not None:
                    D[i, j] = d
        return D
    return cell_cell_distance_from_cell_tree, parse_cell_tree_newick


@app.cell
def __(np, nx):
    def parse_scite_attachment_gv(path):
        """Parse a SCITE/mt-SCITE `.gv` file produced with the `-a` flag.

        The file lists mutation-tree edges (`int -> int`) followed by
        cell-attachment edges (`int -> s<idx>`, with `<idx>` 0-based).
        Returns:
            tree:        nx.DiGraph over the mutation nodes.
            attachments: np.ndarray of length n_cells, where
                         `attachments[i]` is the integer mutation-node ID
                         to which cell `s<i>` is attached.
        """
        tree = nx.DiGraph()
        cell_to_node = {}
        with open(path) as fh:
            for raw in fh:
                line = raw.strip().rstrip(";")
                if "->" not in line:
                    continue
                src, _, tgt = line.partition("->")
                src, tgt = src.strip(), tgt.strip()
                if tgt.startswith("s"):
                    cell_to_node[int(tgt[1:])] = int(src)
                else:
                    tree.add_edge(int(src), int(tgt))
        n_cells = max(cell_to_node) + 1 if cell_to_node else 0
        attachments = np.array(
            [cell_to_node[i] for i in range(n_cells)], dtype=int
        )
        return tree, attachments
    return (parse_scite_attachment_gv,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Verify `.gv` parser on a learned mt-SCITE tree

        Loads one `best_learned_tree_5_<seed>_map0.gv`, draws the mutation
        tree as the backbone (deeppink nodes), and overlays each cell as a
        light-grey leaf attached to its inferred mutation node. The
        attachment count per mutation node should match the second section
        of the raw `.gv` file.
        """
    )
    return


@app.cell
def __(inference_cell_dir, nx, parse_scite_attachment_gv):
    import matplotlib.pyplot as plt
    from collections import Counter

    _verify_condition = "10_120_0.005_500_100_0.1"
    _verify_seed = 1
    _verify_path = (
        inference_cell_dir
        / _verify_condition
        / f"best_learned_tree_5_{_verify_seed}_map0.gv"
    )
    _tree, _attachments = parse_scite_attachment_gv(_verify_path)

    # Build a combined graph for drawing: mutation tree + cell attachment edges.
    _combined = nx.DiGraph()
    _combined.add_edges_from(_tree.edges())
    for _i, _node in enumerate(_attachments):
        _combined.add_edge(int(_node), f"s{_i}")

    _mutation_nodes = list(_tree.nodes())
    _cell_nodes = [n for n in _combined.nodes() if isinstance(n, str)]

    try:
        _pos = nx.nx_agraph.graphviz_layout(_combined, prog="dot")
    except (ImportError, ModuleNotFoundError):
        _pos = nx.spring_layout(_combined, seed=0)

    _attach_counts = Counter(int(a) for a in _attachments)
    print(
        f"{_verify_path.name}: {_tree.number_of_nodes()} mutation nodes, "
        f"{_tree.number_of_edges()} tree edges, "
        f"{len(_attachments)} cells attached."
    )
    print("attachments per mutation node:", dict(sorted(_attach_counts.items())))

    _fig, _ax = plt.subplots(figsize=(10, 8))
    nx.draw_networkx_edges(_combined, _pos, ax=_ax, arrows=False, alpha=0.5)
    nx.draw_networkx_nodes(
        _combined, _pos, nodelist=_mutation_nodes,
        node_color="#8b1c52", node_size=600, ax=_ax,
    )
    nx.draw_networkx_nodes(
        _combined, _pos, nodelist=_cell_nodes,
        node_color="#d9d9d9", node_size=80, ax=_ax,
    )
    nx.draw_networkx_labels(
        _combined, _pos, labels={n: str(n) for n in _mutation_nodes},
        font_color="white", font_size=10, ax=_ax,
    )
    _ax.set_title(
        f"{_verify_condition}, seed {_verify_seed}: learned mt-SCITE tree "
        f"with {len(_attachments)} cell attachments"
    )
    _ax.axis("off")
    _fig
    return Counter, plt


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Method registry

        Each loader receives `(condition, seed, num_cells)` and returns the
        `(num_cells, num_cells)` cell-cell distance matrix. To add a new
        method, define its loader and register it under `METHODS`.
        """
    )
    return


@app.cell
def __(
    cell_cell_distance_from_cell_tree,
    cell_cell_distance_from_mutation_tree,
    inference_cell_dir,
    parse_cell_tree_newick,
    parse_scite_attachment_gv,
):
    def load_upgma_distance(condition, seed, num_cells):
        path = inference_cell_dir / condition / f"upgma_{seed}.newick"
        graph = parse_cell_tree_newick(path)
        return cell_cell_distance_from_cell_tree(graph, num_cells)

    def load_nj_distance(condition, seed, num_cells):
        path = inference_cell_dir / condition / f"nj_{seed}.newick"
        graph = parse_cell_tree_newick(path)
        return cell_cell_distance_from_cell_tree(graph, num_cells)

    def load_merlin_distance(condition, seed, num_cells):
        # MERLIN's A matrix is a perfect-phylogeny matrix concordant with
        # the inferred clone tree (NPPM concordance constraint). The unique
        # tree representing A — recovered by software/MERLIN/src/A_matrix_to_newick.py
        # in the build_merlin_cell_tree rule — is MERLIN's inferred cell
        # lineage tree. Distance is patristic, identical in shape to UPGMA / NJ.
        path = inference_cell_dir / condition / f"merlin_{seed}.newick"
        graph = parse_cell_tree_newick(path)
        return cell_cell_distance_from_cell_tree(graph, num_cells)

    def _load_mutation_tree_distance(path):
        tree, attachments = parse_scite_attachment_gv(path)
        return cell_cell_distance_from_mutation_tree(tree, attachments).astype(float)

    def make_scite_loader(inf_error_rate):
        def loader(condition, seed, num_cells):
            path = (
                inference_cell_dir
                / condition
                / f"scite_{inf_error_rate}_{seed}_ml0.gv"
            )
            return _load_mutation_tree_distance(path)
        return loader

    def load_mtscite_learned_distance(condition, seed, num_cells):
        path = (
            inference_cell_dir
            / condition
            / f"best_learned_tree_5_{seed}_map0.gv"
        )
        return _load_mutation_tree_distance(path)

    # Loader signature: (condition: str, seed: int, num_cells: int) -> np.ndarray (num_cells x num_cells)
    METHODS = {
        "UPGMA":            load_upgma_distance,
        "NJ":               load_nj_distance,
        "Merlin":           load_merlin_distance,
        "SCITE@0.0005":     make_scite_loader("0.0005"),
        "SCITE@0.005":      make_scite_loader("0.005"),
        "SCITE@0.05":       make_scite_loader("0.05"),
        "mt-SCITE@Learned": load_mtscite_learned_distance,
    }
    return (
        METHODS,
        load_merlin_distance,
        load_mtscite_learned_distance,
        load_nj_distance,
        load_upgma_distance,
        make_scite_loader,
    )


@app.cell
def __(np, sim_data_dir):
    def load_true_distance(condition, seed):
        return np.load(sim_data_dir / condition / f"cell_cell_distance_{seed}.npy")
    return (load_true_distance,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Compute RMSE per method × true error rate

        RMSE = sqrt(mean(diff²)) is computed per seed over the upper triangle
        of the (num_cells × num_cells) matrix (diagonal is zero in both
        inferred and true, off-diagonal is symmetric, so the upper triangle
        is the unique signal), then aggregated as mean ± SD across the 10
        seeds.
        """
    )
    return


@app.cell
def __(METHODS, load_true_distance, np, pd):
    num_mutations = 50
    concentration = 120
    num_reads = 500 
    num_cells = 500
    initial_mutation_freq = 0.01
    seeds = list(range(1, 11))
    true_error_rates = [0.0005, 0.005, 0.05]

    def _split_method_key(key):
        """Split a METHODS dict key into (Method label, Error_Rate label).

        Distance-tree methods like UPGMA / NJ / Merlin take no inferred
        error rate; they share the `"None"` legend slot (grey).
        """
        if "@" in key:
            method, rate = key.split("@", 1)
            return method, rate
        return key, "None"

    iu = np.triu_indices(num_cells, k=1)
    rows = []
    skipped = []
    for true_err in true_error_rates:
        condition = (
            f"{num_mutations}_{concentration}_{true_err}_{num_reads}_"
            f"{num_cells}_{initial_mutation_freq}"
        )
        for method_name, loader in METHODS.items():
            rmse_per_seed = []
            seeds_used = []
            for seed in seeds:
                try:
                    D_true = load_true_distance(condition, seed)
                    D_inferred = loader(condition, seed, num_cells)
                except FileNotFoundError as exc:
                    skipped.append((method_name, true_err, seed, str(exc)))
                    continue
                diff = D_true.astype(float)[iu] - D_inferred.astype(float)[iu]
                # Per-seed RMSE = sqrt(mean(diff²)). Same units as D_true
                # (a single cell-cell pair's typical error), so the y-axis
                # is interpretable as "average per-pair distance error".
                # Sqrt compresses the dynamic range vs raw MSE, which keeps
                # UPGMA from steamrollering the smaller bars on this plot.
                rmse_per_seed.append(float(np.sqrt(np.mean(diff ** 2))))
                seeds_used.append(seed)
            if not rmse_per_seed:
                continue
            method_label, error_rate_label = _split_method_key(method_name)
            rows.append(
                {
                    "Method": method_label,
                    "Error_Rate": error_rate_label,
                    "True_Error_Rate": true_err,
                    "RMSE_mean": float(np.mean(rmse_per_seed)),
                    "RMSE_std": float(np.std(rmse_per_seed)),
                    "n_seeds": len(rmse_per_seed),
                }
            )
    rmse_df = pd.DataFrame(rows)
    method_order = ["UPGMA", "NJ", "Merlin", "SCITE", "mt-SCITE"]
    error_rate_order = ["0.0005", "0.005", "0.05", "Learned", "None"]
    rmse_df["Method"] = pd.Categorical(
        rmse_df["Method"], categories=method_order, ordered=True
    )
    rmse_df["Error_Rate"] = pd.Categorical(
        rmse_df["Error_Rate"], categories=error_rate_order, ordered=True
    )
    if skipped:
        print(f"Skipped {len(skipped)} (method, err, seed) combos due to missing files; first 5:")
        for entry in skipped[:5]:
            print(" ", entry)
    print(rmse_df)
    return (
        D_inferred,
        D_true,
        concentration,
        condition,
        diff,
        entry,
        error_rate_label,
        error_rate_order,
        initial_mutation_freq,
        iu,
        loader,
        method_label,
        method_name,
        method_order,
        num_cells,
        num_mutations,
        num_reads,
        rmse_df,
        rmse_per_seed,
        rows,
        seed,
        seeds,
        seeds_used,
        skipped,
        true_err,
        true_error_rates,
    )


@app.cell
def __(rmse_df):
    rmse_df
    return


@app.cell
def __(mo):
    mo.md(r"""## Plot""")
    return


@app.cell
def __(
    initial_mutation_freq,
    num_cells,
    num_mutations,
    project_root,
    rmse_df,
):
    from plotnine import (
        aes,
        element_text,
        facet_wrap,
        geom_bar,
        geom_errorbar,
        ggplot,
        labs,
        position_dodge,
        scale_fill_manual,
        theme,
        theme_bw,
    )

    fill_palette = {
        "0.0005":  "#a9cdeb",
        "0.005":   "#7b99c2",
        "0.05":    "#3e597f",
        "Learned": "#4c804c",
        "None":    "#7f7f7f",
    }

    plot = (
        ggplot(
            rmse_df,
            aes(
                x="Method",
                y="RMSE_mean",
                fill="factor(Error_Rate)",
                group="factor(Error_Rate)",
            ),
        )
        + geom_bar(stat="identity", width=0.7, position=position_dodge(0.7))
        + geom_errorbar(
            aes(
                ymin="RMSE_mean - 0.5 * RMSE_std",
                ymax="RMSE_mean + 0.5 * RMSE_std",
            ),
            width=0.2,
            position=position_dodge(0.7),
        )
        + facet_wrap("~True_Error_Rate")
        + scale_fill_manual(values=fill_palette)
        + labs(
            x="Method",
            y="Cell-cell distance RMSE",
            fill="Fixed Error rates",
            title=(
                f"{num_mutations} mutations, {num_cells} cells, "
                f"init freq {initial_mutation_freq}"
            ),
        )
        + theme_bw()
        + theme(
            legend_position="top",
            text=element_text(size=12),
            axis_title=element_text(size=14),
        )
    )

    out_dir = project_root / "results" / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_stem = (
        out_dir
        / f"cellcell_rmse_{num_mutations}mut_{num_cells}cells_{initial_mutation_freq}"
    )
    plot.save(f"{out_stem}.pdf", width=12, height=6, dpi=300)
    plot.save(f"{out_stem}.svg", width=12, height=6, dpi=300)
    plot
    return (
        aes,
        element_text,
        facet_wrap,
        fill_palette,
        geom_bar,
        geom_errorbar,
        ggplot,
        labs,
        out_dir,
        out_stem,
        plot,
        position_dodge,
        scale_fill_manual,
        theme,
        theme_bw,
    )


@app.cell
def __(plot):
    plot
    return


if __name__ == "__main__":
    app.run()
