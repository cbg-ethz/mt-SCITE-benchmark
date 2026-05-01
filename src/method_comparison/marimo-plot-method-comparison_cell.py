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
        # Cell-cell distance MSE — method comparison

        For each true error rate, computes the mean squared error between every
        inference method's cell-cell distance matrix and the ground-truth distance
        matrix (`cell_cell_distance_<seed>.npy`), averaged over 10 seeds. Bars
        show mean MSE; whiskers show ±0.5 SD.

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
    inference_cell_dir,
    parse_cell_tree_newick,
):
    def load_upgma_distance(condition, seed, num_cells):
        path = inference_cell_dir / condition / f"upgma_{seed}.newick"
        graph = parse_cell_tree_newick(path)
        return cell_cell_distance_from_cell_tree(graph, num_cells)

    # Loader signature: (condition: str, seed: int, num_cells: int) -> np.ndarray (num_cells x num_cells)
    METHODS = {
        "UPGMA": load_upgma_distance,
        # "NJ":       load_nj_distance,        # cell-tree, same shape as UPGMA
        # "SCITE":    load_scite_distance,     # mutation-tree; needs -a attachments + cell_cell_distance_from_mutation_tree
        # "mt-SCITE": load_mtscite_distance,
        # "Merlin":   load_merlin_distance,    # clone-tree; reuse Amatrix.csv for cell -> clone
    }
    return METHODS, load_upgma_distance


@app.cell
def __(np, sim_data_dir):
    def load_true_distance(condition, seed):
        return np.load(sim_data_dir / condition / f"cell_cell_distance_{seed}.npy")
    return (load_true_distance,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Compute MSE per method × true error rate

        MSE is computed over the upper triangle of the (num_cells × num_cells)
        matrix (diagonal is zero in both inferred and true, off-diagonal is
        symmetric, so the upper triangle is the unique signal).
        """
    )
    return


@app.cell
def __(METHODS, load_true_distance, np, pd):
    num_mutations = 10
    concentration = 120
    num_reads = 500
    num_cells = 500
    initial_mutation_freq = 0.1
    seeds = list(range(1, 11))
    true_error_rates = [0.0005, 0.005, 0.05]

    iu = np.triu_indices(num_cells, k=1)
    rows = []
    for true_err in true_error_rates:
        condition = (
            f"{num_mutations}_{concentration}_{true_err}_{num_reads}_"
            f"{num_cells}_{initial_mutation_freq}"
        )
        for method_name, loader in METHODS.items():
            mse_per_seed = []
            for seed in seeds:
                D_true = load_true_distance(condition, seed)
                D_inferred = loader(condition, seed, num_cells)
                diff = D_true.astype(float)[iu] - D_inferred.astype(float)[iu]
                mse_per_seed.append(float(np.mean(diff ** 2)))
            rows.append(
                {
                    "Method": method_name,
                    "True_Error_Rate": true_err,
                    "MSE_mean": float(np.mean(mse_per_seed)),
                    "MSE_std": float(np.std(mse_per_seed)),
                }
            )
    mse_df = pd.DataFrame(rows)
    print(mse_df)
    return (
        D_inferred,
        D_true,
        concentration,
        condition,
        diff,
        initial_mutation_freq,
        iu,
        loader,
        method_name,
        mse_df,
        mse_per_seed,
        num_cells,
        num_mutations,
        num_reads,
        rows,
        seed,
        seeds,
        true_err,
        true_error_rates,
    )


@app.cell
def __(mo):
    mo.md(r"""## Plot""")
    return


@app.cell
def __(
    initial_mutation_freq,
    mse_df,
    num_cells,
    num_mutations,
    project_root,
):
    from plotnine import (
        aes,
        element_text,
        facet_wrap,
        geom_bar,
        geom_errorbar,
        ggplot,
        labs,
        theme,
        theme_bw,
    )

    plot = (
        ggplot(mse_df, aes(x="Method", y="MSE_mean", fill="Method"))
        + geom_bar(stat="identity", width=0.6)
        + geom_errorbar(
            aes(
                ymin="MSE_mean - 0.5 * MSE_std",
                ymax="MSE_mean + 0.5 * MSE_std",
            ),
            width=0.2,
        )
        + facet_wrap("~True_Error_Rate")
        + labs(
            x="Method",
            y="MSE(D_true, D_inferred)",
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
        / f"cellcell_mse_{num_mutations}mut_{num_cells}cells_{initial_mutation_freq}"
    )
    plot.save(str(out_stem.with_suffix(".pdf")), width=12, height=6, dpi=300)
    plot.save(str(out_stem.with_suffix(".svg")), width=12, height=6, dpi=300)
    plot
    return (
        aes,
        element_text,
        facet_wrap,
        geom_bar,
        geom_errorbar,
        ggplot,
        labs,
        out_dir,
        out_stem,
        plot,
        theme,
        theme_bw,
    )


@app.cell
def __(plot):
    plot
    return


if __name__ == "__main__":
    app.run()
