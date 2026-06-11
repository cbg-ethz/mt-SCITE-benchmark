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
        # Tree topology comparison — parent-child distance (ISA-violation sims)

        ISA-violation counterpart of `marimo-plot-method-comparison.py`
        (revision b). These sims use the LEGACY once-per-node sampler with one
        mutation duplicated onto a disjoint clade, 500 reads per site.

        **Ground truth = the FULL 12-node ISA tree** (root + 10 mutation nodes +
        the duplicate node, id `num_mutations + 1`). No inferred method can
        represent the duplicate, so its edge (`new_parent -> 11`) is always a
        mismatch — i.e. each method is scored on its distance to the actual
        generative tree, parallel mutation included. (To instead score recovery
        of the underlying base tree, you would strip node `num_mutations + 1`
        from the ground truth before comparison; not done here.)

        **This notebook compares mutation-tree topologies only.** Every method
        input is `.gv` (or Merlin's edge list), parsed by a single `.gv` parser:

        - **SCITE** — `inference_output_isa/{cond}/scite_{r}_{seed}_ml0.gv`
          (rule `run_scite_isa` runs SCITE without `-a`).
        - **mt-SCITE @ Learned** — `inference_output_isa/{cond}/seed_{seed}/best_learned_tree_5.gv`.
        - **Merlin** — `inference_output_isa/{cond}/merlin_{seed}_clone_tree_edge_list.txt`.

        The ISA sweep spans two `initial_mutation_freq` values (0.01, 0.1); a
        separate figure is saved per init freq. Launch from the project root so
        `results/...` resolves correctly.
        """
    )
    return


@app.cell
def __(mo):
    mo.md(r"""## Ground truth tree (full ISA tree, includes the duplicate node)""")
    return


@app.cell
def __(nx, os, plt):
    path_to_truth = "results/simulated_data_isa/"
    example_condition = "10_120_0.005_500_500_0.1"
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
        from `run_scite_isa` (SCITE run without `-a`, so already
        mutation-tree-only). Cell-attachment edges (`int -> s<idx>`) are skipped
        defensively, but the ISA SCITE outputs in `inference_output_isa/` should
        never contain them.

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
        # Full ISA tree, including the duplicate node (id num_mutations + 1).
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
        # For the full ISA tree E1 has num_mutations + 1 edges, so the denom is
        # (num_mutations + 1) * 2.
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
            "results/simulated_data_isa/", condition, "tree_[seed].gml"
        )
        return load_trees(path, SEED_RANGE, "true")

    def get_inferred_trees(condition, inferred_error_rates=(0.05, 0.005, 0.0005)):
        # All paths live under inference_output_isa/ (no _cell). Every input file
        # is mutation-tree-only `.gv` (or Merlin's edge list):
        #   - SCITE: scite_{r}_{seed}_ml0.gv (run_scite_isa, without -a)
        #   - mt-SCITE @ Learned: seed_{seed}/best_learned_tree_5.gv (picker output)
        #   - Merlin: merlin_{seed}_clone_tree_edge_list.txt
        inf_dir = os.path.join("results/inference_output_isa/", condition)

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
    # ISA sweep (revision b): 10 mutations × 500 cells, 500 reads per site, 3
    # error rates, 2 init freqs. One mutation duplicated onto a disjoint clade.
    num_mutations = 10
    num_cells = 500
    num_reads = 500
    initial_mutation_freqs = [0.01, 0.1]
    true_error_rates = [0.05, 0.005, 0.0005]
    dfs = []

    for initial_mutation_freq_val in initial_mutation_freqs:
        for true_error_rate in true_error_rates:
            condition = (
                f"{num_mutations}_120_{true_error_rate}_{num_reads}_{num_cells}_{initial_mutation_freq_val}"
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
                "Initial_Mutation_Freq": initial_mutation_freq_val,
            }))

    combined_df = pd.concat(dfs, ignore_index=True)
    return (
        avg_distances,
        combined_df,
        condition,
        dfs,
        error_rate_labels,
        inferred_trees_list,
        initial_mutation_freq_val,
        initial_mutation_freqs,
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
    initial_mutation_freqs,
    labs,
    num_cells,
    num_mutations,
    num_reads,
    os,
    position_dodge,
    scale_fill_manual,
    theme,
    theme_bw,
):
    os.makedirs("results/plots", exist_ok=True)

    def make_parentchild_plot(df, init_freq, learned_only):
        sub = df[df["Initial_Mutation_Freq"] == init_freq]
        if learned_only:
            sub = sub[(sub["Method"] != "mt-SCITE") | (sub["Error_Rate"] == "Learned")]
        suffix = " (learned mt-SCITE only)" if learned_only else ""
        plot = (
            ggplot(sub, aes(x="Method", y="Avg_Distance",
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
                    f"ISA-violation sims — {num_mutations} mutations, {num_cells} cells, "
                    f"init freq {init_freq}, {num_reads} reads (full ISA tree){suffix}"
                ),
            )
            + scale_fill_manual(values=fill_palette)
            + theme_bw()
            + theme(legend_position="top",
                    text=element_text(size=12),
                    axis_title=element_text(size=14))
        )
        tag = "_learned" if learned_only else ""
        out_stem = (
            f"results/plots/parentchild_isa{tag}_"
            f"{num_mutations}mut_{num_cells}cells_{init_freq}_{num_reads}reads"
        )
        plot.save(f"{out_stem}.svg", width=12, height=6, dpi=300)
        plot.save(f"{out_stem}.pdf", width=12, height=6, dpi=300)
        return plot

    parentchild_plots = {}
    for _freq in initial_mutation_freqs:
        parentchild_plots[(_freq, False)] = make_parentchild_plot(combined_df, _freq, False)
        parentchild_plots[(_freq, True)] = make_parentchild_plot(combined_df, _freq, True)

    # Display all four (2 init freqs × {all, learned-only}).
    [parentchild_plots[k] for k in parentchild_plots]
    return make_parentchild_plot, parentchild_plots


if __name__ == "__main__":
    app.run()
