import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __():
    import marimo as mo
    import importlib.util
    from io import StringIO
    from pathlib import Path

    import numpy as np
    import networkx as nx
    import matplotlib.pyplot as plt

    from Bio import Phylo
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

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
        DistanceMatrix,
        DistanceTreeConstructor,
        Path,
        Phylo,
        StringIO,
        importlib,
        mo,
        np,
        nx,
        plt,
        simulate_mutation_freq_tree,
        simulate_read_counts,
    )


@app.cell
def __(mo):
    mo.md(
        r"""
        # Neighbour-Joining baseline — interactive sandbox

        Walks through the same code path as the upcoming `run_nj.py`, but on a
        small simulated dataset (3 mutations, 10 cells) so the binary matrix,
        distance matrix, and resulting tree can be inspected by hand.

        NJ is implemented via Biopython's
        `Bio.Phylo.TreeConstruction.DistanceTreeConstructor().nj(dm)` — fed
        the same VAF-binarised Hamming distance matrix that UPGMA uses, so
        the two methods differ only in how they translate that distance
        matrix into a tree.

        Unlike UPGMA, NJ produces an **unrooted** tree (Biopython presents it
        pseudo-rooted) and is **not ultrametric**: leaf-to-root distances
        vary across cells. NJ may also emit small negative branch lengths —
        this is a well-known NJ artifact, not a bug.
        """
    )
    return


@app.cell
def __(DistanceMatrix, DistanceTreeConstructor, Phylo, StringIO, np):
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

    def build_nj_tree(distance_matrix, cell_names):
        """NJ via Biopython. Returns a Bio.Phylo.BaseTree.Tree with cells at
        the leaves. Branch lengths can occasionally be negative (NJ artifact).
        """
        n = len(cell_names)
        lower_triangular = [
            [float(distance_matrix[i, j]) for j in range(i + 1)]
            for i in range(n)
        ]
        dm = DistanceMatrix(names=cell_names, matrix=lower_triangular)
        return DistanceTreeConstructor().nj(dm)

    def tree_to_newick(tree):
        """Serialize a Bio.Phylo tree to a Newick string."""
        buf = StringIO()
        Phylo.write(tree, buf, "newick")
        return buf.getvalue().strip()
    return (
        VAF_THRESHOLD,
        binary_cell_mutation_matrix,
        build_nj_tree,
        pairwise_hamming,
        tree_to_newick,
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
    np.random.seed(11)
    read_counts, mutation_prob = simulate_read_counts(
        mutation_tree=sim_tree, error_rate=0.005, num_reads=500, num_cells=10
    )
    print("read_counts shape:", read_counts.shape)
    print("mutation_prob shape:", mutation_prob.shape)
    return mutation_prob, read_counts


@app.cell
def __(mutation_prob):
    mutation_prob
    return


@app.cell
def __(read_counts):
    read_counts
    return


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Binary cell × mutation matrix

        Rows are cells, columns are mutations. A `1` means the cell's VAF at
        that site exceeds 0.05.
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
        ## NJ tree

        Cells with similar mutation profiles should sit on close branches.
        Unlike UPGMA, leaves are not all at the same depth.
        """
    )
    return


@app.cell
def __(build_nj_tree, distances):
    cell_names = [f"cell{i + 1}" for i in range(distances.shape[0])]
    tree = build_nj_tree(distances, cell_names)
    return cell_names, tree


@app.cell
def __(Phylo, plt, tree):
    fig_nj, ax_nj = plt.subplots(figsize=(8, 4))
    Phylo.draw(tree, do_show=False, axes=ax_nj)
    ax_nj.set_title("NJ tree")
    fig_nj
    return ax_nj, fig_nj


@app.cell
def __(mo):
    mo.md(r"""## Newick output""")
    return


@app.cell
def __(tree, tree_to_newick):
    newick_str = tree_to_newick(tree)
    print(newick_str)
    return (newick_str,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Sanity checks

        - 10 terminal leaves, all named `cell1..cell10`
        - internal nodes are mostly bifurcating (the root may be trifurcating
          since NJ is unrooted and Biopython adds a synthetic root)
        - negative branch lengths are listed but not treated as errors —
          they are a well-known NJ artifact when the input distance matrix
          violates the four-point condition only slightly
        """
    )
    return


@app.cell
def __(tree):
    leaves = tree.get_terminals()
    names = {c.name for c in leaves}
    expected = {f"cell{i + 1}" for i in range(10)}
    print("Leaf count:", len(leaves))
    print("Leaf names match cell1..cell10:", names == expected)
    internal_children = [len(c.clades) for c in tree.get_nonterminals()]
    print("Internal node child counts:", internal_children)
    neg = [
        c for c in tree.find_clades()
        if c.branch_length is not None and c.branch_length < 0
    ]
    print(f"Negative branch lengths: {len(neg)} (NJ artifact, not a bug)")
    return expected, internal_children, leaves, names, neg


@app.cell
def __(Phylo, StringIO, newick_str):
    roundtrip = Phylo.read(StringIO(newick_str), "newick")
    print("Round-trip leaves:", [c.name for c in roundtrip.get_terminals()])
    return (roundtrip,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Cell-cell distance matrix

        Mirrors `parse_cell_tree_newick` + `cell_cell_distance_from_cell_tree`
        in `src/method_comparison/marimo-plot-method-comparison_cell.py`:
        convert the Bio.Phylo tree to a weighted undirected `networkx.Graph`,
        then take patristic distance (sum of branch lengths along the path
        between every pair of `cell{i+1}` leaves) via Dijkstra. Cells with
        identical mutation profiles, joined by zero-length branches, sit at
        distance 0 — consistent with the mutation-tree metric used for
        SCITE / mt-SCITE.
        """
    )
    return


@app.cell
def __(np, nx):
    def cell_tree_to_weighted_graph(tree):
        """Bio.Phylo Tree -> undirected weighted nx.Graph. Internal nodes
        get auto-generated labels; leaf labels come from `clade.name`.
        """
        graph = nx.Graph()

        def _add(clade, parent_label):
            label = clade.name or f"_inner_{id(clade)}"
            graph.add_node(label)
            if parent_label is not None:
                weight = float(clade.branch_length or 0.0)
                graph.add_edge(parent_label, label, weight=weight)
            for child in clade.clades:
                _add(child, label)

        _add(tree.root, None)
        return graph

    def cell_cell_distance_from_cell_tree(graph, num_cells):
        """Patristic distance between every `cell{i+1}` pair."""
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
    return cell_cell_distance_from_cell_tree, cell_tree_to_weighted_graph


@app.cell
def __(
    cell_cell_distance_from_cell_tree,
    cell_tree_to_weighted_graph,
    np,
    tree,
):
    nj_graph = cell_tree_to_weighted_graph(tree)
    D_cellcell = cell_cell_distance_from_cell_tree(nj_graph, num_cells=10)
    np.set_printoptions(precision=3, suppress=True)
    print(D_cellcell)
    print()
    print("shape:", D_cellcell.shape)
    print("symmetric:", np.allclose(D_cellcell, D_cellcell.T))
    print("zero diagonal:", np.allclose(np.diag(D_cellcell), 0.0))
    print("min off-diagonal:", D_cellcell[~np.eye(10, dtype=bool)].min())
    print("max off-diagonal:", D_cellcell[~np.eye(10, dtype=bool)].max())
    return D_cellcell, nj_graph


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Compare to ground-truth cell-cell distance

        Uses `recover_ground_truth_attachments` +
        `cell_cell_distance_from_mutation_tree` from
        `src/method_comparison/cell_cell_distance.py` (the same code path the
        simulation pipeline uses to compute
        `cell_cell_distance_<seed>.npy`). Each cell's `mutation_prob` row
        exact-matches one node's `mutation_freq` attribute on the simulated
        tree, so attachments are recovered without noise. The resulting
        `D_true` is topological — cells on the same attachment node get
        distance 0 — directly comparable to the NJ patristic matrix
        because both share the convention of zero distance for matched
        cells.
        """
    )
    return


@app.cell
def __(Path, importlib):
    def _find_cell_cell_distance():
        for parent in [Path.cwd(), *Path.cwd().parents]:
            candidate = parent / "src" / "method_comparison" / "cell_cell_distance.py"
            if candidate.is_file():
                return candidate
        raise RuntimeError(
            "Could not locate src/method_comparison/cell_cell_distance.py"
        )

    _cc_path = _find_cell_cell_distance()
    _spec = importlib.util.spec_from_file_location(
        "mt_scite_cell_cell_distance", _cc_path
    )
    _cc_module = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_cc_module)
    recover_ground_truth_attachments = _cc_module.recover_ground_truth_attachments
    cell_cell_distance_from_mutation_tree = _cc_module.cell_cell_distance_from_mutation_tree
    return (
        cell_cell_distance_from_mutation_tree,
        recover_ground_truth_attachments,
    )


@app.cell
def __(
    cell_cell_distance_from_mutation_tree,
    mutation_prob,
    np,
    recover_ground_truth_attachments,
    sim_tree,
):
    attachments = recover_ground_truth_attachments(mutation_prob, sim_tree)
    D_true = cell_cell_distance_from_mutation_tree(sim_tree, attachments).astype(float)
    print("Cell -> mutation node attachments:")
    print(attachments)
    print()
    print("Ground-truth cell-cell distance matrix:")
    print(D_true)
    return D_true, attachments


@app.cell
def __(D_cellcell, D_true, np):
    diff = D_true - D_cellcell
    iu = np.triu_indices(10, k=1)
    mse = float(np.mean(diff[iu] ** 2))
    mae = float(np.mean(np.abs(diff[iu])))
    print("NJ-inferred minus true (off-diagonal):")
    print(diff)
    print()
    print(f"MSE  on upper triangle: {mse:.4f}")
    print(f"MAE  on upper triangle: {mae:.4f}")
    print(f"identical entries:      {int(np.sum(diff[iu] == 0))}/{len(iu[0])}")
    return diff, iu, mae, mse


if __name__ == "__main__":
    app.run()
