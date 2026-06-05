import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __():
    import marimo as mo
    import numpy as np
    import networkx as nx
    import os
    import matplotlib.pyplot as plt
    import pandas as pd
    return mo, np, nx, os, pd, plt


@app.cell
def __(mo):
    mo.md(
        r"""
        # Tree topology comparison — parent-child distance (coverage = 50 sims)

        Low-coverage (50-read) counterpart of `marimo-plot-method-comparison.py`.
        These sims use the LEGACY once-per-node sampler (revision c, Option A)
        with 50 reads per site instead of 500.

        **This notebook compares mutation-tree topologies only.** No cell
        attachments are needed and no path here references
        `inference_output_cov50_cell/`. Every method input is `.gv` (or
        Merlin's edge list), parsed by a single `.gv` parser:

        - **SCITE** — `inference_output_cov50/{cond}/scite_{r}_{seed}_ml0.gv`
          (rule `run_scite_cov50` runs SCITE without `-a`, so the `.gv` holds
          only mutation-tree edges).
        - **mt-SCITE @ Learned** — `inference_output_cov50/{cond}/seed_{seed}/best_learned_tree_5.gv`
          (strategy-5 picker output; cv.py runs mt-SCITE without `-a`).
        - **Merlin** — `inference_output_cov50/{cond}/merlin_{seed}_clone_tree_edge_list.txt`
          (Merlin's native clone-tree edge list).

        Launch from the project root so `results/...` resolves correctly.
        """
    )
    return


@app.cell
def __(mo):
    mo.md(r"""## Ground truth tree""")
    return


@app.cell
def __(nx, os, plt):
    path_to_truth = "results/simulated_data_cov50/"
    example_condition = "10_120_0.005_50_500_0.1"
    true_tree_file = os.path.join(path_to_truth, example_condition, "tree_1.gml")
    true_tree = nx.read_gml(true_tree_file)
    nx.draw_networkx(true_tree, pos=nx.shell_layout(true_tree))
    plt.show()
    return example_condition, path_to_truth, true_tree, true_tree_file


@app.cell
def __(mo):
    mo.md(r"""## Parsers""")
    return


@app.cell
def __(nx):
    def parse_gv_mutation_tree(file_path, num_mutations):
        """Parse a SCITE / mt-SCITE `.gv` mutation tree.

        Handles both the strategy-5 mt-SCITE picker output and the SCITE output
        from `run_scite_cov50` (SCITE run without `-a`, so already
        mutation-tree-only). Cell-attachment edges (`int -> s<idx>`) are skipped
        defensively, but the cov50 SCITE outputs in `inference_output_cov50/`
        should never contain them.

        SCITE / mt-SCITE label the conceptual root as the largest integer ID
        (`num_mutations`); we relabel that node to "0" so it matches the
        ground-truth GML's root labelling, and stringify the other IDs.
        """
        edges = []
        for raw in open(file_path):
            line = raw.strip().rstrip(";")
            if "->" not in line:
                continue
            src, _, tgt = line.partition("->")
            src, tgt = src.strip(), tgt.strip()
            if tgt.startswith("s"):
                continue
            edges.append((int(src), int(tgt)))
        tree = nx.DiGraph()
        tree.add_edges_from(edges)
        if tree.number_of_nodes() > 0:
            scite_root = max(tree.nodes())
            mapping = {n: str(n) if n != scite_root else "0" for n in tree.nodes()}
            tree = nx.relabel_nodes(tree, mapping)
        return tree
    return (parse_gv_mutation_tree,)


@app.cell
def __():
    def create_merlin_mutation_dict(n):
        mutation_dict = {"root": 0}
        for i in range(1, n + 1):
            mutation_dict[f"mut{i}"] = f"{i}"
        return mutation_dict
    return (create_merlin_mutation_dict,)


@app.cell
def __(create_merlin_mutation_dict, nx):
    def parse_merlin(file_path, num_mutations):
        merlin_graph = nx.read_edgelist(
            file_path, create_using=nx.DiGraph, delimiter=", "
        )
        mutation_dict = create_merlin_mutation_dict(num_mutations)
        return nx.relabel_nodes(merlin_graph, mapping=mutation_dict, copy=False)
    return (parse_merlin,)


@app.cell
def __(nx):
    def parse_true(file_path, num_mutations):
        return nx.read_gml(file_path)
    return (parse_true,)


@app.cell
def __(mo):
    mo.md(r"""## Parent-child distance""")
    return


@app.cell
def __():
    def compute_parent_child_distance(E1, E2):
        return len(set(E1).symmetric_difference(set(E2)))

    def compute_normalised_parent_child_distance(E1, E2):
        # E1 is the ground-truth edge list; denom matches the legacy notebook.
        return compute_parent_child_distance(E1, E2) / (len(E1) * 2)
    return (
        compute_normalised_parent_child_distance,
        compute_parent_child_distance,
    )


@app.cell
def __(
    compute_normalised_parent_child_distance,
    np,
    parse_gv_mutation_tree,
    parse_merlin,
    parse_true,
):
    parsing_functions = {
        "merlin":   parse_merlin,
        "scite":    parse_gv_mutation_tree,
        "mtscite":  parse_gv_mutation_tree,
        "true":     parse_true,
    }

    def load_trees(path_template, seed_range, method, num_mutations=10):
        parser = parsing_functions.get(method)
        if parser is None:
            raise ValueError(f"Unknown method: {method}")
        return [
            parser(path_template.replace("[seed]", str(seed)), num_mutations)
            for seed in seed_range
        ]

    def compute_average_distances(true_trees, inferred_trees_list):
        avg_distances, sd_distances = [], []
        for inferred_trees in inferred_trees_list:
            distances = [
                compute_normalised_parent_child_distance(t.edges, i.edges)
                for t, i in zip(true_trees, inferred_trees)
            ]
            avg_distances.append(np.mean(distances))
            sd_distances.append(np.std(distances))
        return avg_distances, sd_distances
    return compute_average_distances, load_trees, parsing_functions


@app.cell
def __(load_trees, os):
    SEED_RANGE = range(1, 11)

    def get_true_trees(condition):
        path = os.path.join(
            "results/simulated_data_cov50/", condition, "tree_[seed].gml"
        )
        return load_trees(path, SEED_RANGE, "true")

    def get_inferred_trees(condition, inferred_error_rates=(0.05, 0.005, 0.0005)):
        # All paths live under inference_output_cov50/ (no _cell). Every input
        # file is mutation-tree-only `.gv` (or Merlin's edge list):
        #   - SCITE: scite_{r}_{seed}_ml0.gv (run_scite_cov50, without -a)
        #   - mt-SCITE @ Learned: seed_{seed}/best_learned_tree_5.gv (picker output)
        #   - Merlin: merlin_{seed}_clone_tree_edge_list.txt
        inf_dir = os.path.join("results/inference_output_cov50/", condition)

        method_configs = [
            ("Merlin", "None", "merlin",
             os.path.join(inf_dir, "merlin_[seed]_clone_tree_edge_list.txt")),
            *[("SCITE", str(r), "scite",
               os.path.join(inf_dir, f"scite_{r}_[seed]_ml0.gv"))
              for r in inferred_error_rates],
            ("mt-SCITE", "Learned", "mtscite",
             os.path.join(inf_dir, "seed_[seed]", "best_learned_tree_5.gv")),
        ]

        inferred_trees_list, method_names, error_rate_labels = [], [], []
        for method_name, error_rate, parser_key, template in method_configs:
            inferred_trees_list.append(load_trees(template, SEED_RANGE, parser_key))
            method_names.append(method_name)
            error_rate_labels.append(error_rate)

        return inferred_trees_list, method_names, error_rate_labels
    return SEED_RANGE, get_inferred_trees, get_true_trees


@app.cell
def __(compute_average_distances, get_inferred_trees, get_true_trees, pd):
    # Coverage=50 sweep (revision c): 10 mutations × 500 cells × init freq 0.1,
    # 50 reads per site, 3 error rates.
    num_mutations = 10
    num_cells = 500
    num_reads = 50
    initial_mutation_freq = 0.1
    true_error_rates = [0.05, 0.005, 0.0005]
    dfs = []

    for true_error_rate in true_error_rates:
        condition = (
            f"{num_mutations}_120_{true_error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq}"
        )

        true_trees = get_true_trees(condition)
        inferred_trees_list, method_names, error_rate_labels = get_inferred_trees(condition)
        avg_distances, sd_distances = compute_average_distances(
            true_trees, inferred_trees_list
        )

        dfs.append(pd.DataFrame({
            "Method": method_names,
            "Error_Rate": error_rate_labels,
            "Avg_Distance": avg_distances,
            "Sd_Distance": sd_distances,
            "True_Error_Rate": true_error_rate,
        }))

    combined_df = pd.concat(dfs, ignore_index=True)
    return (
        avg_distances,
        combined_df,
        condition,
        dfs,
        error_rate_labels,
        inferred_trees_list,
        initial_mutation_freq,
        method_names,
        num_cells,
        num_mutations,
        num_reads,
        sd_distances,
        true_error_rate,
        true_error_rates,
        true_trees,
    )


@app.cell
def __(combined_df):
    combined_df
    return


@app.cell
def __():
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
    return (
        aes,
        element_text,
        facet_wrap,
        fill_palette,
        geom_bar,
        geom_errorbar,
        ggplot,
        labs,
        position_dodge,
        scale_fill_manual,
        theme,
        theme_bw,
    )


@app.cell
def __(
    aes,
    combined_df,
    element_text,
    facet_wrap,
    fill_palette,
    geom_bar,
    geom_errorbar,
    ggplot,
    initial_mutation_freq,
    labs,
    num_cells,
    num_mutations,
    num_reads,
    position_dodge,
    scale_fill_manual,
    theme,
    theme_bw,
):
    plot_combined = (
        ggplot(combined_df, aes(x="Method", y="Avg_Distance",
                                fill="factor(Error_Rate)",
                                group="factor(Error_Rate)"))
        + geom_bar(stat="identity", width=0.7, position=position_dodge(0.7))
        + facet_wrap("~True_Error_Rate")
        + geom_errorbar(aes(ymin="Avg_Distance - 0.5 * Sd_Distance",
                            ymax="Avg_Distance + 0.5 * Sd_Distance"),
                        width=0.2, position=position_dodge(0.7))
        + labs(
            x="Method",
            y="Normalised Parent-Child Distance",
            fill="Fixed Error rates",
            title=(
                f"Coverage=50 sims — {num_mutations} mutations, {num_cells} cells, "
                f"init freq {initial_mutation_freq}, {num_reads} reads"
            ),
        )
        + scale_fill_manual(values=fill_palette)
        + theme_bw()
        + theme(legend_position="top",
                text=element_text(size=12),
                axis_title=element_text(size=14))
    )
    plot_combined.show()
    out_stem = (
        f"results/plots/parentchild_cov50_"
        f"{num_mutations}mut_{num_cells}cells_{initial_mutation_freq}_{num_reads}reads"
    )
    plot_combined.save(f"{out_stem}.svg", width=12, height=6, dpi=300)
    plot_combined.save(f"{out_stem}.pdf", width=12, height=6, dpi=300)
    return out_stem, plot_combined


@app.cell
def __(combined_df):
    combined_df_learned = combined_df[
        (combined_df["Method"] != "mt-SCITE")
        | (combined_df["Error_Rate"] == "Learned")
    ]
    return (combined_df_learned,)


@app.cell
def __(
    aes,
    combined_df_learned,
    element_text,
    facet_wrap,
    fill_palette,
    geom_bar,
    geom_errorbar,
    ggplot,
    initial_mutation_freq,
    labs,
    num_cells,
    num_mutations,
    num_reads,
    position_dodge,
    scale_fill_manual,
    theme,
    theme_bw,
):
    plot_learned = (
        ggplot(combined_df_learned, aes(x="Method", y="Avg_Distance",
                                        fill="factor(Error_Rate)",
                                        group="factor(Error_Rate)"))
        + geom_bar(stat="identity", width=0.7, position=position_dodge(0.7))
        + facet_wrap("~True_Error_Rate")
        + geom_errorbar(aes(ymin="Avg_Distance - 0.5 * Sd_Distance",
                            ymax="Avg_Distance + 0.5 * Sd_Distance"),
                        width=0.2, position=position_dodge(0.7))
        + labs(
            x="Method",
            y="Normalised Parent-Child Distance",
            fill="Fixed Error rates",
            title=(
                f"Coverage=50 sims — {num_mutations} mutations, {num_cells} cells, "
                f"init freq {initial_mutation_freq}, {num_reads} reads (learned mt-SCITE only)"
            ),
        )
        + scale_fill_manual(values=fill_palette)
        + theme_bw()
        + theme(legend_position="top",
                text=element_text(size=12),
                axis_title=element_text(size=14))
    )
    plot_learned.show()
    out_stem_learned = (
        f"results/plots/parentchild_cov50_learned_"
        f"{num_mutations}mut_{num_cells}cells_{initial_mutation_freq}_{num_reads}reads"
    )
    plot_learned.save(f"{out_stem_learned}.svg", width=12, height=6, dpi=300)
    plot_learned.save(f"{out_stem_learned}.pdf", width=12, height=6, dpi=300)
    return out_stem_learned, plot_learned


if __name__ == "__main__":
    app.run()
