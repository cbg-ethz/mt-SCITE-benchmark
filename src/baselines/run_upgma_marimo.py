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
    import matplotlib.pyplot as plt

    from scipy.cluster.hierarchy import linkage, to_tree, dendrogram
    from scipy.spatial.distance import squareform

    # Locate the project root by walking up from cwd until we find src/simulation/functions.py.
    # Avoids relying on the marimo working directory and the unrelated `functions.py`
    # that ships in some Python environments' site-packages.
    def _find_simulation_functions():
        for parent in [Path.cwd(), *Path.cwd().parents]:
            candidate = parent / "src" / "simulation" / "functions.py"
            if candidate.is_file():
                return candidate
        raise RuntimeError(
            "Could not locate src/simulation/functions.py from cwd "
            f"{Path.cwd()}; launch marimo from inside the project tree."
        )

    _sim_path = _find_simulation_functions()
    _spec = importlib.util.spec_from_file_location("mt_scite_simulation_functions", _sim_path)
    _sim_module = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_sim_module)
    simulate_mutation_freq_tree = _sim_module.simulate_mutation_freq_tree
    simulate_read_counts = _sim_module.simulate_read_counts
    return (
        Path,
        dendrogram,
        importlib,
        linkage,
        mo,
        np,
        nx,
        plt,
        simulate_mutation_freq_tree,
        simulate_read_counts,
        squareform,
        to_tree,
    )


@app.cell
def __(mo):
    mo.md(
        r"""
        # UPGMA baseline — interactive sandbox

        Walks through the same code path as `run_upgma.py`, but on a small
        simulated dataset (3 mutations, 10 cells) so the binary matrix, distance
        matrix, and resulting tree can be inspected by hand.

        UPGMA is implemented as average-linkage hierarchical clustering via
        `scipy.cluster.hierarchy.linkage(method='average')` — this is exactly
        UPGMA, with no Biopython dependency.
        """
    )
    return


@app.cell
def __(linkage, np, squareform, to_tree):
    VAF_THRESHOLD = 0.05  # Merlin's variant-calling threshold

    def binary_cell_mutation_matrix(read_counts, vaf_threshold=VAF_THRESHOLD):
        """Reduce (cells, mutations, 4) allele counts to a binary
        cell-by-mutation presence/absence matrix.

        A mutation is present in a cell when VAF = variant_reads / total_reads
        exceeds `vaf_threshold`. Default 0.05 matches the Merlin benchmark.
        Sites with zero coverage are treated as absent.
        """
        variant_reads = read_counts[:, :, 1:].sum(axis=2)
        total_reads = read_counts.sum(axis=2)
        with np.errstate(divide="ignore", invalid="ignore"):
            vaf = np.where(total_reads > 0, variant_reads / total_reads, 0.0)
        return (vaf > vaf_threshold).astype(int)

    def pairwise_hamming(binary_matrix):
        """Pairwise Hamming distance between rows."""
        diffs = binary_matrix[:, None, :] != binary_matrix[None, :, :]
        return diffs.sum(axis=2).astype(int)

    def build_upgma_tree(distance_matrix):
        """UPGMA via scipy average linkage. Returns scipy ClusterNode root."""
        condensed = squareform(distance_matrix.astype(float), checks=False)
        Z = linkage(condensed, method="average")
        return Z, to_tree(Z, rd=False)

    def cluster_node_to_newick(node, leaf_names):
        """Recursively serialise a scipy ClusterNode tree to Newick."""
        def _recurse(n, parent_height):
            if n.is_leaf():
                branch = parent_height
                return f"{leaf_names[n.id]}:{branch:g}"
            left = _recurse(n.left, n.dist)
            right = _recurse(n.right, n.dist)
            branch = parent_height - n.dist
            return f"({left},{right}):{branch:g}"

        if node.is_leaf():
            return f"{leaf_names[node.id]};"
        left = _recurse(node.left, node.dist)
        right = _recurse(node.right, node.dist)
        return f"({left},{right});"
    return (
        VAF_THRESHOLD,
        binary_cell_mutation_matrix,
        build_upgma_tree,
        cluster_node_to_newick,
        pairwise_hamming,
    )


@app.cell
def __(mo):
    mo.md(r"""## Simulate a small dataset""")
    return


@app.cell
def __(np, simulate_mutation_freq_tree):
    np.random.seed(42)
    sim_tree = simulate_mutation_freq_tree(
        num_mutations=3, concentration=120, initial_mutation_freq=0.1
    )
    print("Edges:", list(sim_tree.edges()))
    for n in sim_tree.nodes():
        print(f"  node {n}: mutation_freq = {sim_tree.nodes[n]['mutation_freq']}")
    return n, sim_tree


@app.cell
def __(nx, plt, sim_tree):
    fig_tree, ax_tree = plt.subplots(figsize=(5, 4))
    pos = nx.spring_layout(sim_tree, seed=0)
    nx.draw_networkx(
        sim_tree,
        pos=pos,
        ax=ax_tree,
        node_color="lightblue",
        node_size=700,
        font_size=10,
    )
    ax_tree.set_title("Ground-truth mutation tree (3 mutations)")
    ax_tree.set_axis_off()
    fig_tree
    return ax_tree, fig_tree, pos


@app.cell
def __(np, sim_tree, simulate_read_counts):
    np.random.seed(123)
    read_counts, mutation_prob = simulate_read_counts(
        mutation_tree=sim_tree, error_rate=0.005, num_reads=500, num_cells=10
    )
    print("read_counts shape:", read_counts.shape)
    print("mutation_prob shape:", mutation_prob.shape)
    return mutation_prob, read_counts


@app.cell
def __(read_counts):
    read_counts
    return


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Binary cell × mutation matrix

        Rows are cells, columns are mutations. A `1` means the cell has at least
        one non-reference read at that site.
        """
    )
    return


@app.cell
def __(binary_cell_mutation_matrix, read_counts):
    binary = binary_cell_mutation_matrix(read_counts)
    print(binary)
    return (binary,)


@app.cell
def __(mo):
    mo.md(r"""## Pairwise Hamming distance""")
    return


@app.cell
def __(binary, pairwise_hamming):
    distances = pairwise_hamming(binary)
    print(distances)
    return (distances,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## UPGMA tree

        Cells with identical mutation profiles should sit on adjacent branches
        with branch length 0.
        """
    )
    return


@app.cell
def __(build_upgma_tree, distances):
    cell_names = [f"cell{i + 1}" for i in range(distances.shape[0])]
    Z, root = build_upgma_tree(distances)
    return Z, cell_names, root


@app.cell
def __(Z, cell_names, dendrogram, plt):
    fig_dendro, ax_dendro = plt.subplots(figsize=(8, 4))
    dendrogram(Z, labels=cell_names, ax=ax_dendro)
    ax_dendro.set_ylabel("Hamming distance")
    ax_dendro.set_title("UPGMA dendrogram")
    fig_dendro
    return ax_dendro, fig_dendro


@app.cell
def __(mo):
    mo.md(r"""## Newick output""")
    return


@app.cell
def __(cell_names, cluster_node_to_newick, root):
    newick_str = cluster_node_to_newick(root, cell_names)
    print(newick_str)
    return (newick_str,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Sanity checks

        - 10 leaves, all named `cell1..cell10`
        - tree is binary (every internal node has exactly two children)
        - leaves are at depth 0 (UPGMA is ultrametric, so root-to-leaf distance is the same for every leaf — check by traversing branch lengths)
        """
    )
    return


@app.cell
def __():
    leaves = []

    def collect_leaves(n, depth):
        if n.is_leaf():
            leaves.append((n.id, depth))
        else:
            collect_leaves(n.left, depth + (n.dist - n.left.dist))
            collect_leaves(n.right, depth + (n.dist - n.right.dist))


    return collect_leaves, leaves


@app.cell
def __(collect_leaves, leaves, np, root):
    collect_leaves(root, 0.0)
    leaf_depths = np.array([d for _, d in sorted(leaves)])
    print("Leaf count:", len(leaves))
    print("Leaf depths (root-to-leaf):", leaf_depths)
    print("Ultrametric (all equal):", np.allclose(leaf_depths, leaf_depths[0]))
    return (leaf_depths,)


if __name__ == "__main__":
    app.run()
