import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __():
    import marimo as mo
    import importlib.util
    import io
    from pathlib import Path

    import numpy as np
    import networkx as nx
    import matplotlib.pyplot as plt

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
    project_root = _sim_path.parents[2]
    _spec = importlib.util.spec_from_file_location(
        "mt_scite_simulation_functions", _sim_path
    )
    _sim_module = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_sim_module)
    simulate_mutation_freq_tree = _sim_module.simulate_mutation_freq_tree
    simulate_read_counts = _sim_module.simulate_read_counts

    _cc_path = project_root / "src" / "method_comparison" / "cell_cell_distance.py"
    _cc_spec = importlib.util.spec_from_file_location(
        "mt_scite_cell_cell_distance", _cc_path
    )
    _cc_module = importlib.util.module_from_spec(_cc_spec)
    _cc_spec.loader.exec_module(_cc_module)
    recover_ground_truth_attachments = _cc_module.recover_ground_truth_attachments
    cell_cell_distance_from_mutation_tree = _cc_module.cell_cell_distance_from_mutation_tree

    return (
        Path,
        cell_cell_distance_from_mutation_tree,
        importlib,
        io,
        mo,
        np,
        nx,
        plt,
        project_root,
        recover_ground_truth_attachments,
        simulate_mutation_freq_tree,
        simulate_read_counts,
    )


@app.cell
def __(mo):
    mo.md(
        r"""
        # Ground-truth cell ↔ mutation-node mapping

        `simulate_read_counts` randomly attaches each cell to a node of the
        mutation tree and writes that node's `mutation_freq` vector into row
        `cell` of the per-cell mutation probability matrix — but it never
        records the attachment node itself. This notebook shows that the
        cell→node mapping can be recovered from the existing simulation
        outputs (`tree_<seed>.gml` + `mutation_prob_<seed>.npy`) by exact
        equality matching, with no need to rerun the simulations.

        The recovery is then used to compute a cell-cell topological distance
        matrix on the mutation tree, treating each cell as a leaf dangling off
        its attachment node.
        """
    )
    return


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Test helper: capture true attachments

        Mirror `simulate_read_counts` but also record the per-cell attachment
        node, so recovery can be checked against ground truth.
        """
    )
    return


@app.cell
def __(np):
    def simulate_read_counts_with_attachments(
        mutation_tree, error_rate, num_reads, num_cells
    ):
        """Drop-in equivalent of simulate_read_counts that additionally returns
        the per-cell attachment node array. Logic is copied verbatim so the
        RNG sequence is identical."""
        n_nodes = mutation_tree.number_of_nodes()
        n_mutations = n_nodes - 1

        read_counts = np.zeros((num_cells, n_mutations, 4), dtype=int)
        mutation_probabilities = np.zeros((num_cells, n_mutations), dtype=float)
        attachments = np.zeros(num_cells, dtype=int)

        for cell in range(num_cells):
            attachment_node = np.random.randint(n_nodes)
            attachments[cell] = attachment_node
            mutation_freqs_node = mutation_tree.nodes[attachment_node]["mutation_freq"]
            mutation_probabilities[cell, :] = mutation_freqs_node

            for mutation_nr in range(n_mutations):
                freq = mutation_freqs_node[mutation_nr]
                if freq == 0:
                    allele_counts = np.random.multinomial(
                        num_reads,
                        [1 - error_rate, error_rate / 3, error_rate / 3, error_rate / 3],
                    )
                else:
                    p0 = 1 - freq - error_rate
                    p1 = freq
                    p2 = p3 = error_rate / 2
                    allele_counts = np.random.multinomial(num_reads, [p0, p1, p2, p3])
                read_counts[cell, mutation_nr] = allele_counts

        return read_counts, mutation_probabilities, attachments
    return (simulate_read_counts_with_attachments,)


@app.cell
def __(mo):
    mo.md(r"""## Sandbox 1 — 3 mutations, 10 cells, in memory""")
    return


@app.cell
def __(np, simulate_mutation_freq_tree):
    np.random.seed(42)
    sim_tree = simulate_mutation_freq_tree(
        num_mutations=3, concentration=120, initial_mutation_freq=0.1
    )
    print("Edges:", list(sim_tree.edges()))
    for _n in sim_tree.nodes():
        print(f"  node {_n}: mutation_freq = {sim_tree.nodes[_n]['mutation_freq']}")
    return (sim_tree,)


@app.cell
def __(nx, plt, sim_tree):
    fig_tree, ax_tree = plt.subplots(figsize=(5, 4))
    nx.draw_networkx(
        sim_tree,
        pos=nx.spring_layout(sim_tree, seed=0),
        ax=ax_tree,
        node_color="lightblue",
        node_size=700,
        font_size=10,
    )
    ax_tree.set_title("Ground-truth mutation tree (3 mutations)")
    ax_tree.set_axis_off()
    fig_tree
    return ax_tree, fig_tree


@app.cell
def __(np, sim_tree, simulate_read_counts_with_attachments):
    np.random.seed(123)
    rc_small, mp_small, true_attach_small = simulate_read_counts_with_attachments(
        mutation_tree=sim_tree, error_rate=0.005, num_reads=500, num_cells=10
    )
    print("True attachments:", true_attach_small)
    return mp_small, rc_small, true_attach_small


@app.cell
def __(mp_small):
    mp_small
    return


@app.cell
def __(
    mp_small,
    np,
    recover_ground_truth_attachments,
    sim_tree,
    true_attach_small,
):
    recovered_small = recover_ground_truth_attachments(mp_small, sim_tree)
    print("Recovered:        ", recovered_small)
    print("True:             ", true_attach_small)
    assert np.array_equal(recovered_small, true_attach_small), "in-memory recovery mismatch"
    print("\n✓ In-memory recovery exact for all 10 cells.")
    return (recovered_small,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Cell-cell distance matrix

        Each cell hangs as a leaf off its attachment mutation node. So for two
        cells on the same node, distance = 2; for cells on adjacent nodes,
        distance = 3; for cells two hops apart in the tree, distance = 4; etc.
        """
    )
    return


@app.cell
def __(cell_cell_distance_from_mutation_tree, recovered_small, sim_tree):
    D_small = cell_cell_distance_from_mutation_tree(sim_tree, recovered_small)
    print("Cell-cell distance matrix:")
    print(D_small)
    return (D_small,)


@app.cell
def __(D_small, np, nx, recovered_small, sim_tree):
    # Manual sanity check: enumerate distances by attachment-node pair
    print(
        "Cell attachments:",
        dict(zip(range(len(recovered_small)), recovered_small.tolist())),
    )
    undirected = sim_tree.to_undirected()
    print("\nPairwise verification (cell_i, cell_j) -> expected vs computed:")
    n = len(recovered_small)
    for i in range(n):
        for j in range(i + 1, n):
            a_i, a_j = int(recovered_small[i]), int(recovered_small[j])
            expected = nx.shortest_path_length(undirected, a_i, a_j)
            got = int(D_small[i, j])
            mark = "✓" if got == expected else "✗"
            print(
                f"  cell{i + 1}(n{a_i}) - cell{j + 1}(n{a_j}): expected {expected}, got {got}  {mark}"
            )
    print("\nMatrix invariants:")
    print("  symmetric:", np.array_equal(D_small, D_small.T))
    print("  zero diagonal:", (np.diag(D_small) == 0).all())
    print("  min off-diagonal (>=0):", D_small[~np.eye(n, dtype=bool)].min())
    return a_i, a_j, expected, got, i, j, mark, n, undirected


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Sandbox 2 — GML round-trip

        The production pipeline writes `tree_<seed>.gml` to disk via
        `nx.write_gml`. Verify that reading it back and recovering attachments
        still produces an exact match. Critical for the recovery to work on
        existing simulation outputs.
        """
    )
    return


@app.cell
def __(
    io,
    mp_small,
    nx,
    recover_ground_truth_attachments,
    sim_tree,
    true_attach_small,
):
    gml_buf = io.BytesIO()
    nx.write_gml(sim_tree, gml_buf)
    gml_buf.seek(0)
    reloaded_tree = nx.read_gml(gml_buf, label="id")
    print("Reloaded edges:", list(reloaded_tree.edges()))
    print("Reloaded node 1 mutation_freq:", reloaded_tree.nodes[1]["mutation_freq"])
    print(
        "Same as in-memory:",
        list(sim_tree.nodes[1]["mutation_freq"])
        == list(reloaded_tree.nodes[1]["mutation_freq"]),
    )

    recovered_after_roundtrip = recover_ground_truth_attachments(
        mp_small, reloaded_tree
    )
    print("\nRecovered after GML round-trip:", recovered_after_roundtrip)
    print("True attachments:               ", true_attach_small)
    assert (recovered_after_roundtrip == true_attach_small).all(), "GML round-trip broke matching"
    print("\n✓ GML round-trip preserves bit-exact float matching.")
    return gml_buf, recovered_after_roundtrip, reloaded_tree


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Sandbox 3 — recovery on existing simulation output

        Load `tree_1.gml` and `mutation_prob_1.npy` from a real condition
        directory and confirm every cell can be assigned a tree node.
        """
    )
    return


@app.cell
def __(np, nx, project_root, recover_ground_truth_attachments):
    cond_dir = (
        project_root
        / "results"
        / "simulated_data"
        / "10_120_0.005_500_100_0.1"
    )
    real_tree = nx.read_gml(str(cond_dir / "tree_1.gml"), label="id")
    real_mp = np.load(str(cond_dir / "mutation_prob_1.npy"))
    print("Tree:", real_tree)
    print("mutation_prob shape:", real_mp.shape)

    real_attach = recover_ground_truth_attachments(real_mp, real_tree)
    print("\nRecovered attachments (first 20):", real_attach[:20])
    print("Unique attachment nodes:", sorted(set(real_attach.tolist())))
    print("Cells per attachment node:")
    for node in sorted(set(real_attach.tolist())):
        n_here = int((real_attach == node).sum())
        print(f"  node {node}: {n_here} cells")
    return cond_dir, n_here, node, real_attach, real_mp, real_tree


@app.cell
def __(cell_cell_distance_from_mutation_tree, np, real_attach, real_tree):
    D_real = cell_cell_distance_from_mutation_tree(real_tree, real_attach)
    print("Cell-cell distance matrix shape:", D_real.shape)
    print("min off-diagonal:", D_real[~np.eye(len(D_real), dtype=bool)].min())
    print("max:", D_real.max())
    print("mean off-diagonal:", D_real[~np.eye(len(D_real), dtype=bool)].mean().round(2))
    print("symmetric:", np.array_equal(D_real, D_real.T))
    print("zero diagonal:", (np.diag(D_real) == 0).all())
    return (D_real,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Sandbox 4 — larger scale (50 mutations, 500 cells, all 10 seeds)

        Stress test: walk every seed in a 50-mutation / 500-cell condition and
        confirm recovery succeeds without a single unmatched cell.
        """
    )
    return


@app.cell
def __(np, nx, project_root, recover_ground_truth_attachments):
    big_dir = (
        project_root
        / "results"
        / "simulated_data"
        / "50_120_0.005_500_500_0.1"
    )
    if big_dir.is_dir():
        for seed in range(1, 11):
            tree_path = big_dir / f"tree_{seed}.gml"
            mp_path = big_dir / f"mutation_prob_{seed}.npy"
            if not (tree_path.is_file() and mp_path.is_file()):
                print(f"  seed {seed}: missing files, skipping")
                continue
            t = nx.read_gml(str(tree_path), label="id")
            mp = np.load(str(mp_path))
            attach = recover_ground_truth_attachments(mp, t)
            print(
                f"  seed {seed}: n_cells={mp.shape[0]:>4d}  "
                f"n_unique_attach_nodes={len(set(attach.tolist())):>3d}  "
                f"node_id_range=[{int(attach.min())}, {int(attach.max())}]"
            )
        print("\n✓ Recovery succeeded on every seed.")
    else:
        print(f"Directory not present: {big_dir}")
    return attach, big_dir, mp, mp_path, seed, t, tree_path


if __name__ == "__main__":
    app.run()
