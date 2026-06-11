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
    # Fixed-recurrent-frequency ISA prototype dirs (7-field conditions).
    sim_data_dir = project_root / "results" / "simulated_data_isa_rec"
    inference_cell_dir = project_root / "results" / "inference_output_isa_rec_cell"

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
        # Cell-cell distance RMSE — fixed-recurrent-frequency ISA prototype

        VAF-asymmetry prototype (revision b). Same as
        `marimo-plot-method-comparison_cell_isa.py`, but the recurrent mutation is
        pinned at a FIXED heteroplasmy (5% and 7%), straddling the NJ/UPGMA 0.05
        VAF filter. This is the figure where the VAF-asymmetry story should show:
        as the recurrent frequency clears the 0.05 filter, NJ/UPGMA are forced to
        binarise the recurrence (→ degrade), while mt-SCITE's read-count model can
        down-weight it relative to the ~10% primaries.

        Ground truth `cell_cell_distance_<seed>.npy` is recovered by exact-matching
        the noiseless `mutation_prob_<seed>.npy` against the FULL 12-node ISA tree.
        Prototype scope: 500 cells, init freq 0.1, **3 seeds**, recurrent freq ∈
        {0.05, 0.07}, 3 error rates. A separate figure is saved per recurrent freq.
        """
    )
    return


@app.cell
def __(Phylo, np, nx):
    def parse_cell_tree_newick(path):
        """Parse a Newick file with cells at the leaves into an undirected
        weighted networkx.Graph. Negative NJ branch lengths are clamped to 0.
        """
        tree = Phylo.read(str(path), "newick")
        graph = nx.Graph()

        def _add(clade, parent_label):
            label = clade.name or f"_inner_{id(clade)}"
            graph.add_node(label)
            if parent_label is not None:
                weight = float(clade.branch_length or 0.0)
                weight = max(weight, 0.0)
                graph.add_edge(parent_label, label, weight=weight)
            for child in clade.clades:
                _add(child, label)

        _add(tree.root, None)
        return graph


    def cell_cell_distance_from_cell_tree(graph, num_cells):
        """Patristic cell-cell distance for a tree where cells are leaves
        (UPGMA, NJ, Merlin).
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
        """Parse a SCITE / mt-SCITE `.gv` file produced with `-a`: mutation-tree
        edges (`int -> int`) plus cell-attachment edges (`int -> s<idx>`).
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
        ## Method registry

        Each loader receives `(condition, seed, num_cells)` and returns the
        `(num_cells, num_cells)` cell-cell distance matrix.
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
        ## Compute RMSE per method × true error rate × recurrent freq

        RMSE = sqrt(mean(diff²)) over the upper triangle, aggregated as mean ± SD
        across the 3 prototype seeds.
        """
    )
    return


@app.cell
def __(METHODS, load_true_distance, np, pd):
    # Fixed-recurrent-frequency ISA prototype: 10 mutations × 500 cells, 500 reads,
    # init freq 0.1, 3 seeds, recurrent freq in {0.05, 0.07}, 3 error rates.
    num_mutations = 10
    concentration = 120
    num_reads = 500
    num_cells = 500
    initial_mutation_freq = 0.1
    recurrent_freqs = [0.05, 0.07]
    seeds = [1, 2, 3]
    true_error_rates = [0.0005, 0.005, 0.05]

    def _split_method_key(key):
        if "@" in key:
            method, rate = key.split("@", 1)
            return method, rate
        return key, "None"

    iu = np.triu_indices(num_cells, k=1)
    rows = []
    skipped = []
    for recurrent_freq in recurrent_freqs:
        for true_err in true_error_rates:
            condition = (
                f"{num_mutations}_{concentration}_{true_err}_{num_reads}_"
                f"{num_cells}_{initial_mutation_freq}_{recurrent_freq}"
            )
            for method_name, loader in METHODS.items():
                rmse_per_seed = []
                for seed in seeds:
                    try:
                        D_true = load_true_distance(condition, seed)
                        D_inferred = loader(condition, seed, num_cells)
                    except FileNotFoundError as exc:
                        skipped.append((method_name, recurrent_freq, true_err, seed, str(exc)))
                        continue
                    diff = D_true.astype(float)[iu] - D_inferred.astype(float)[iu]
                    rmse_per_seed.append(float(np.sqrt(np.mean(diff ** 2))))
                if not rmse_per_seed:
                    continue
                method_label, error_rate_label = _split_method_key(method_name)
                rows.append(
                    {
                        "Method": method_label,
                        "Error_Rate": error_rate_label,
                        "True_Error_Rate": true_err,
                        "Recurrent_Freq": recurrent_freq,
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
        print(f"Skipped {len(skipped)} (method, rec, err, seed) combos due to missing files; first 5:")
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
        recurrent_freq,
        recurrent_freqs,
        rmse_df,
        rmse_per_seed,
        rows,
        seed,
        seeds,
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
    mo.md(r"""## Plot (one figure per recurrent freq)""")
    return


@app.cell
def __(
    initial_mutation_freq,
    num_cells,
    num_mutations,
    num_reads,
    project_root,
    recurrent_freqs,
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

    out_dir = project_root / "results" / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)

    def make_cellcell_plot(df, rec_freq):
        sub = df[df["Recurrent_Freq"] == rec_freq]
        plot = (
            ggplot(
                sub,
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
                    f"ISA recurrent@{rec_freq} — {num_mutations} mutations, {num_cells} cells, "
                    f"init freq {initial_mutation_freq}, {num_reads} reads"
                ),
            )
            + theme_bw()
            + theme(
                legend_position="top",
                text=element_text(size=12),
                axis_title=element_text(size=14),
            )
        )
        out_stem = (
            out_dir
            / f"cellcell_rmse_isa_rec_{num_mutations}mut_{num_cells}cells_{initial_mutation_freq}_{num_reads}reads_rec{rec_freq}"
        )
        plot.save(f"{out_stem}.pdf", width=12, height=6, dpi=300)
        plot.save(f"{out_stem}.svg", width=12, height=6, dpi=300)
        return plot

    cellcell_plots = {rf: make_cellcell_plot(rmse_df, rf) for rf in recurrent_freqs}
    [cellcell_plots[rf] for rf in recurrent_freqs]
    return (
        aes,
        cellcell_plots,
        element_text,
        facet_wrap,
        fill_palette,
        geom_bar,
        geom_errorbar,
        ggplot,
        labs,
        make_cellcell_plot,
        out_dir,
        position_dodge,
        scale_fill_manual,
        theme,
        theme_bw,
    )


if __name__ == "__main__":
    app.run()
