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
    from Bio import Phylo
    import pandas as pd
    return Phylo, mo, np, nx, os, pd, plt


@app.cell
def __(mo):
    mo.md(r"""# Get all trees to the same format""")
    return


@app.cell
def __(mo):
    mo.md(r"""## Ground truth tree""")
    return


@app.cell
def __(nx, os, plt):
    path_to_truth = "../../results/simulated_data/"
    example_condition = "10_120_0.0005_500_100_0.01"
    true_tree_file = os.path.join(path_to_truth, example_condition, "tree_1.gml")
    true_tree = nx.read_gml(true_tree_file)
    nx.draw_networkx(true_tree, pos=nx.shell_layout(true_tree))
    plt.show()
    return example_condition, path_to_truth, true_tree, true_tree_file


@app.cell
def __(mo):
    mo.md(r"""## mt scite tree""")
    return


@app.cell
def __():
    from typing import Optional
    return (Optional,)


@app.cell
def __(Phylo, nx):
    def create_scite_mutation_dict(n):
        # SCITE labels the root as `n+1`; remap to "0" so it matches the
        # simulated tree's root labelling.
        return {str(n + 1): "0"}

    def get_node_label(clade):
        return str(clade.name or clade.confidence or f"Node_{id(clade)}")

    def add_edge_with_attributes(graph, parent_label, child_label, clade):
        edge_data = {"weight": clade.branch_length or 1.0}
        if hasattr(clade, "color") and clade.color:
            edge_data["color"] = clade.color.to_hex()
        if hasattr(clade, "width") and clade.width is not None:
            edge_data["width"] = clade.width
        graph.add_edge(parent_label, child_label, **edge_data)

    def build_graph(clade, graph, parent_label=None):
        clade_label = get_node_label(clade)
        graph.add_node(clade_label)
        if parent_label:
            add_edge_with_attributes(graph, parent_label, clade_label, clade)
        for child in clade.clades:
            build_graph(child, graph, clade_label)

    def tree_to_networkx(tree):
        if not isinstance(tree, Phylo.BaseTree.Tree):
            raise ValueError("Input must be a Biopython Phylo Tree object")
        graph = nx.DiGraph()
        build_graph(tree.root, graph)
        return graph
    return (
        add_edge_with_attributes,
        build_graph,
        create_scite_mutation_dict,
        get_node_label,
        tree_to_networkx,
    )


@app.cell
def __(mo):
    mo.md(r"""# Compare trees using parent-child distance""")
    return


@app.cell
def __():
    def compute_parent_child_distance(E1, E2):
        return len(set(E1).symmetric_difference(set(E2)))

    def compute_normalised_parent_child_distance(E1, E2):
        return compute_parent_child_distance(E1, E2) / (len(E1) * 2)
    return (
        compute_normalised_parent_child_distance,
        compute_parent_child_distance,
    )


@app.cell
def __(mo):
    mo.md(r"""# Plot results""")
    return


@app.cell
def __():
    def create_merlin_mutation_dict(n):
        mutation_dict = {"root": 0}
        for i in range(1, n + 1):
            mutation_dict[f"mut{i}"] = f"{i}"
        return mutation_dict
    return (create_merlin_mutation_dict,)


@app.cell
def __(
    Phylo,
    compute_normalised_parent_child_distance,
    create_merlin_mutation_dict,
    create_scite_mutation_dict,
    np,
    nx,
    tree_to_networkx,
):
    def parse_merlin(file_path, num_mutations):
        merlin_graph = nx.read_edgelist(
            file_path, create_using=nx.DiGraph, delimiter=", "
        )
        mutation_dict = create_merlin_mutation_dict(num_mutations)
        return nx.relabel_nodes(merlin_graph, mapping=mutation_dict, copy=False)

    def parse_scite_mtscite(file_path, num_mutations):
        # `num_mutations` is required: it determines which node label
        # (`{n+1}`) is the SCITE root and gets remapped to "0" so the
        # tree's root matches the simulated tree's root.
        scite_tree = Phylo.read(file_path, format="newick", rooted=True)
        scite_graph = tree_to_networkx(scite_tree)
        return nx.relabel_nodes(scite_graph, create_scite_mutation_dict(num_mutations))

    def parse_true(file_path, num_mutations):
        return nx.read_gml(file_path)

    parsing_functions = {
        "merlin": parse_merlin,
        "mtscite": parse_scite_mtscite,
        "scite": parse_scite_mtscite,
        "true": parse_true,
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
    return (
        compute_average_distances,
        load_trees,
        parse_merlin,
        parse_scite_mtscite,
        parse_true,
        parsing_functions,
    )


@app.cell
def __(load_trees, os):
    SEED_RANGE = range(1, 11)

    def get_true_trees(condition):
        path = os.path.join("../../results/simulated_data/", condition, "tree_[seed].gml")
        return load_trees(path, SEED_RANGE, "true")

    def get_inferred_trees(condition, inferred_error_rates=(0.05, 0.005, 0.0005)):
        condition_path = os.path.join("../../results/inference_output/", condition)

        method_configs = [
            ("Merlin", "None", "merlin",
             os.path.join(condition_path, "merlin_[seed]_clone_tree_edge_list.txt")),
            *[("SCITE", str(r), "scite",
               os.path.join(condition_path, f"scite_{r}_[seed]_ml0.newick"))
              for r in inferred_error_rates],
            *[("mt-SCITE", str(r), "mtscite",
               os.path.join(condition_path, f"mt_scite_mutation_prob_{r}_[seed]_map0.newick"))
              for r in inferred_error_rates],
            ("mt-SCITE", "Learned", "mtscite",
             os.path.join(condition_path, "seed_[seed]", "best_learned_tree_5.newick")),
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
    true_error_rates = [0.05, 0.005, 0.0005]
    dfs = []

    for true_error_rate in true_error_rates:
        condition = f"50_120_{true_error_rate}_500_100_0.01"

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
        method_names,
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
    condition,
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
):
    plot_2 = (
        ggplot(combined_df, aes(x="Method", y="Avg_Distance",
                                fill="factor(Error_Rate)",
                                group="factor(Error_Rate)"))
        + geom_bar(stat="identity", width=0.7, position=position_dodge(0.7))
        + facet_wrap("~True_Error_Rate")
        + geom_errorbar(aes(ymin="Avg_Distance - 0.5 * Sd_Distance",
                            ymax="Avg_Distance + 0.5 * Sd_Distance"),
                        width=0.2, position=position_dodge(0.7))
        + labs(x="Method", y="Normalised Parent-Child Distance",
               fill="Fixed Error rates")
        + scale_fill_manual(values=fill_palette)
        + theme_bw()
        + theme(legend_position="top",
                text=element_text(size=12),
                axis_title=element_text(size=14))
    )
    plot_2.show()
    plot_2.save(
        f"../../results/plots/{condition}_combined_fixedErrors_tree_topology_comparison.svg",
        width=12, height=6, dpi=300,
    )
    plot_2.save(
        f"../../results/plots/{condition}_combined_fixedErrors_tree_topology_comparison.pdf",
        width=12, height=6, dpi=300,
    )
    return (plot_2,)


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
    condition,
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
        + labs(x="Method", y="Normalised Parent-Child Distance",
               fill="Fixed Error rates")
        + scale_fill_manual(values=fill_palette)
        + theme_bw()
        + theme(legend_position="top",
                text=element_text(size=12),
                axis_title=element_text(size=14))
    )
    plot_learned.show()
    plot_learned.save(
        f"../../results/plots/{condition}_learned_tree_topology_comparison.svg",
        width=12, height=6, dpi=300,
    )
    plot_learned.save(
        f"../../results/plots/{condition}_learned_tree_topology_comparison.pdf",
        width=12, height=6, dpi=300,
    )
    return (plot_learned,)


if __name__ == "__main__":
    app.run()
