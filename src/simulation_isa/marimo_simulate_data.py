import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def __():
    import marimo as mo
    import networkx as nx
    import numpy as np
    import matplotlib.pyplot as plt
    import pandas as pd
    return mo, np, nx, pd, plt


@app.cell
def __(mo):
    mo.md(
        r"""
        # ISA-violation simulation (revision b)

        This notebook is the ISA-violation counterpart to
        `src/simulation/marimo_simulate_data.py`. Functions are defined inline so
        the notebook runs without an installed package; they must stay in sync
        with `src/simulation_isa/functions.py`.

        The ISA simulator uses the **original once-per-node** read-count model (the
        same heteroplasmy is drawn once per node and broadcast to every attached
        cell) — *not* the per-cell resampling of revision (a). The only new pieces
        are:

        * `simulate_mutation_freq_tree_isa` — builds a normal tree, then duplicates
          one mutation onto a **disjoint** clade (a parallel emergence event).
        * `simulate_read_counts_isa` — the legacy sampler, but it derives the
          mutation count from the node frequency-list length (the ISA tree has one
          extra node, so the legacy `n_mutations = n_nodes - 1` would be off by one).

        **Key idea to verify here:** the duplicate carries the *same mutation
        index* as the original, so in the read counts a single column is "present"
        in two unrelated lineages — that is the ISA violation.
        """
    )
    return


@app.cell
def __(np, nx):
    def reparameterize_beta(mode, concentration):
        if not (0 < mode < 1):
            raise ValueError("Mode must be between 0 and 1.")
        if concentration <= 2:
            raise ValueError("Concentration must be greater than 2 to be valid for this parameterization.")

        alpha = mode * (concentration - 2) + 1
        beta = (1 - mode) * (concentration - 2) + 1
        return alpha, beta


    def simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq=0.01):
        if not isinstance(num_mutations, int) or num_mutations < 1:
            raise ValueError("num_mutations must be a positive integer.")

        tree = nx.DiGraph()
        mutation_freqs = [0] * num_mutations
        tree.add_node(0, mutation_freq=mutation_freqs)

        for i in range(1, num_mutations + 1):
            parent = np.random.randint(i)
            node_freqs = tree.nodes[parent]['mutation_freq'].copy()

            for mutation_nr, freq in enumerate(node_freqs):
                if freq == 0 or freq == 1:
                    continue
                alpha, beta = reparameterize_beta(mode=freq, concentration=concentration)
                node_freqs[mutation_nr] = np.random.beta(alpha, beta)

            a, b = reparameterize_beta(mode=initial_mutation_freq, concentration=concentration)
            new_mutation_freq = np.random.beta(a, b)
            node_freqs[i - 1] = new_mutation_freq

            tree.add_node(i, mutation_freq=node_freqs)
            tree.add_edge(parent, i)

        return tree
    return reparameterize_beta, simulate_mutation_freq_tree


@app.cell
def __(np, nx, reparameterize_beta, simulate_mutation_freq_tree):
    def _valid_isa_placements(tree, num_mutations):
        """Map each non-root node x admitting a valid duplicate parent to
        (forbidden_set, valid_parents). Empty dict iff the tree is a linear chain."""
        placements = {}
        for x in range(1, num_mutations + 1):
            parent_x = next(tree.predecessors(x))
            forbidden = {parent_x, x} | nx.ancestors(tree, x) | nx.descendants(tree, x)
            valid_parents = [n for n in tree.nodes if n not in forbidden]
            if valid_parents:
                placements[x] = (forbidden, valid_parents)
        return placements


    def simulate_mutation_freq_tree_isa(num_mutations, concentration, initial_mutation_freq=0.01,
                                        max_tree_attempts=1000):
        """Build a normal tree, then duplicate one mutation onto a disjoint clade.

        Mirrors src/simulation_isa/functions.py:simulate_mutation_freq_tree_isa.
        A linear-chain tree admits no valid placement, so a fresh tree is drawn
        and retried (up to max_tree_attempts); a merely unlucky x just picks
        among the valid nodes without a full redraw.
        """
        tree = None
        placements = {}
        for _attempt in range(max_tree_attempts):
            tree = simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq)
            placements = _valid_isa_placements(tree, num_mutations)
            if placements:
                break

        if not placements:
            raise RuntimeError(
                f"Could not draw a non-linear mutation tree admitting an ISA "
                f"placement after {max_tree_attempts} attempts "
                f"(num_mutations={num_mutations}). num_mutations >= 2 is required."
            )

        # Pick a valid mutation node uniformly. Node x introduces mutation x - 1.
        x = int(np.random.choice(sorted(placements.keys())))
        duplicated_mutation_idx = x - 1
        forbidden, valid_parents = placements[x]
        new_parent = int(np.random.choice(valid_parents))

        # Inherit frequencies from new_parent; resample non-boundary entries,
        # skip the duplicated index (set explicitly below).
        new_node_freqs = tree.nodes[new_parent]['mutation_freq'].copy()
        for mut_idx, freq in enumerate(new_node_freqs):
            if mut_idx == duplicated_mutation_idx:
                continue
            if freq == 0 or freq == 1:
                continue
            alpha, beta = reparameterize_beta(mode=freq, concentration=concentration)
            new_node_freqs[mut_idx] = np.random.beta(alpha, beta)

        # Fresh draw for the duplicated mutation — the parallel emergence.
        a, b = reparameterize_beta(mode=initial_mutation_freq, concentration=concentration)
        new_node_freqs[duplicated_mutation_idx] = np.random.beta(a, b)

        new_node_id = int(num_mutations + 1)
        tree.add_node(new_node_id, mutation_freq=new_node_freqs)
        tree.add_edge(new_parent, new_node_id)

        metadata = {
            "duplicate_node": new_node_id,
            "original_node": int(x),
            "new_parent": new_parent,
            "duplicated_mutation_idx": int(duplicated_mutation_idx),
            "forbidden_parents": sorted(int(n) for n in forbidden),
        }
        return tree, metadata
    return (simulate_mutation_freq_tree_isa,)


@app.cell
def __(np):
    def simulate_read_counts_isa_tracked(mutation_tree, error_rate, num_reads, num_cells):
        """Notebook variant of src/simulation_isa/functions.py:simulate_read_counts_isa.

        Identical logic, but ALSO returns the per-cell attachment node so we can
        group cells by lineage below and *see* the ISA violation. The production
        function returns only [read_counts, mutation_probabilities].
        """
        n_nodes = mutation_tree.number_of_nodes()
        # Derive mutation count from the freq-list length, NOT n_nodes - 1
        # (the ISA duplicate node makes those differ by one).
        n_mutations = len(mutation_tree.nodes[0]['mutation_freq'])

        read_counts = np.zeros((num_cells, n_mutations, 4), dtype=int)
        mutation_probabilities = np.zeros((num_cells, n_mutations), dtype=float)
        attachment_nodes = np.zeros(num_cells, dtype=int)

        for cell in range(num_cells):
            attachment_node = np.random.randint(n_nodes)
            attachment_nodes[cell] = attachment_node
            mutation_freqs_node = mutation_tree.nodes[attachment_node]['mutation_freq']
            mutation_probabilities[cell, ] = mutation_freqs_node

            for mutation_nr in range(n_mutations):
                freq = mutation_freqs_node[mutation_nr]
                if freq == 0:
                    allele_counts = np.random.multinomial(
                        num_reads, [1 - error_rate, error_rate / 3, error_rate / 3, error_rate / 3]
                    )
                else:
                    p0 = 1 - freq - error_rate
                    p1 = freq
                    if not (0 <= p0 <= 1):
                        raise RuntimeError(f"Invalid probability p0={p0}. Expected value between 0 and 1.")
                    if not (0 <= p1 <= 1):
                        raise RuntimeError(f"Invalid probability p1={p1}. Expected value between 0 and 1.")
                    p2 = p3 = error_rate / 2
                    allele_counts = np.random.multinomial(num_reads, [p0, p1, p2, p3])
                read_counts[cell, mutation_nr] = allele_counts

        return read_counts, mutation_probabilities, attachment_nodes
    return (simulate_read_counts_isa_tracked,)


@app.cell
def __(mo):
    mo.md(
        r"""
        ## 1. Build an ISA mutation tree

        Change the seed to draw different ISA configurations. `metadata` records
        which node duplicates which mutation onto which disjoint parent.
        """
    )
    return


@app.cell
def __(mo):
    seed_slider = mo.ui.slider(1, 50, value=3, label="seed")
    num_mut_slider = mo.ui.slider(3, 30, value=10, label="num_mutations")
    seed_slider, num_mut_slider
    return num_mut_slider, seed_slider


@app.cell
def __(np, num_mut_slider, seed_slider, simulate_mutation_freq_tree_isa):
    np.random.seed(seed_slider.value)
    isa_tree, isa_meta = simulate_mutation_freq_tree_isa(
        num_mutations=num_mut_slider.value, concentration=120, initial_mutation_freq=0.1
    )
    isa_meta
    return isa_meta, isa_tree


@app.cell
def __(mo):
    mo.md(
        r"""
        ### Tree view

        The **original** node (introduces the mutation), the **duplicate** node
        (re-introduces the same mutation index), and the **new_parent** edge are
        highlighted. Confirm visually that the duplicate sits in a clade with no
        ancestor/descendant relationship to the original.
        """
    )
    return


@app.cell
def __(isa_meta, isa_tree, nx, plt):
    fig_tree, ax_tree = plt.subplots(figsize=(7, 6))
    try:
        pos = nx.nx_agraph.graphviz_layout(isa_tree, prog="dot")
    except Exception:
        pos = nx.spring_layout(isa_tree, seed=0)

    dup = isa_meta["duplicate_node"]
    orig = isa_meta["original_node"]
    new_parent = isa_meta["new_parent"]

    node_colors = []
    for n in isa_tree.nodes:
        if n == dup:
            node_colors.append("tab:red")
        elif n == orig:
            node_colors.append("tab:green")
        elif n == new_parent:
            node_colors.append("tab:orange")
        else:
            node_colors.append("lightgray")

    edge_colors = ["tab:red" if (u == new_parent and v == dup) else "black"
                   for u, v in isa_tree.edges]
    edge_widths = [2.5 if (u == new_parent and v == dup) else 1.0
                   for u, v in isa_tree.edges]

    nx.draw_networkx(
        isa_tree, pos, with_labels=True, arrows=True, ax=ax_tree,
        node_color=node_colors, edge_color=edge_colors, width=edge_widths,
    )
    ax_tree.set_title(
        f"ISA tree — green=original({orig}), red=duplicate({dup}), "
        f"orange=new_parent({new_parent})\nduplicated mutation index = "
        f"{isa_meta['duplicated_mutation_idx']}"
    )
    ax_tree.axis("off")
    fig_tree
    return (
        ax_tree,
        dup,
        edge_colors,
        edge_widths,
        fig_tree,
        n,
        new_parent,
        node_colors,
        orig,
        pos,
    )


@app.cell
def __(isa_meta, isa_tree, nx):
    # Sanity checks on the tree (mirrors tests/test_functions.py:test_isa_constraint_strict).
    _dup = isa_meta["duplicate_node"]
    _orig = isa_meta["original_node"]
    _idx = isa_meta["duplicated_mutation_idx"]

    orig_subtree = {_orig} | nx.descendants(isa_tree, _orig)
    dup_subtree = {_dup} | nx.descendants(isa_tree, _dup)

    checks = {
        "new_parent NOT in forbidden": isa_meta["new_parent"] not in isa_meta["forbidden_parents"],
        "duplicate edge present": isa_tree.has_edge(isa_meta["new_parent"], _dup),
        "subtrees disjoint": orig_subtree.isdisjoint(dup_subtree),
        "freq[idx] > 0 at original": isa_tree.nodes[_orig]["mutation_freq"][_idx] > 0,
        "freq[idx] > 0 at duplicate": isa_tree.nodes[_dup]["mutation_freq"][_idx] > 0,
        "freq[idx] == 0 at new_parent": isa_tree.nodes[isa_meta["new_parent"]]["mutation_freq"][_idx] == 0,
    }
    checks
    return checks, dup_subtree, orig_subtree


@app.cell
def __(mo):
    mo.md(
        r"""
        ## 2. Simulate read counts (original once-per-node model)

        Cells attach uniformly to one of the `num_mutations + 2` nodes (including
        the duplicate). The read-count matrix has width `num_mutations` — the
        duplicate reuses the original's column, it does not add a new one.
        """
    )
    return


@app.cell
def __(mo):
    error_slider = mo.ui.slider(0.0005, 0.05, value=0.005, step=0.0005, label="error_rate")
    reads_slider = mo.ui.slider(50, 1000, value=500, step=50, label="num_reads")
    cells_slider = mo.ui.slider(50, 2000, value=500, step=50, label="num_cells")
    mo.hstack([error_slider, reads_slider, cells_slider])
    return cells_slider, error_slider, reads_slider


@app.cell
def __(
    cells_slider,
    error_slider,
    isa_tree,
    reads_slider,
    simulate_read_counts_isa_tracked,
):
    isa_read_counts, isa_mut_probs, isa_attachments = simulate_read_counts_isa_tracked(
        isa_tree,
        error_rate=error_slider.value,
        num_reads=reads_slider.value,
        num_cells=cells_slider.value,
    )
    print("read_counts shape:", isa_read_counts.shape)
    print("mutation_probabilities shape:", isa_mut_probs.shape)
    return isa_attachments, isa_mut_probs, isa_read_counts


@app.cell
def __(mo):
    mo.md(
        r"""
        ### The ISA violation, made visible

        Group cells by which subtree they attach to. The duplicated mutation
        column should be **present (variant reads > 0) in cells from BOTH the
        original subtree and the duplicate subtree** — two lineages that are not
        ancestrally related. That single shared column is what looks like a
        recurrent mutation to ISA-assuming methods.

        (Cells outside both subtrees may still show the column as "present" purely
        from sequencing error — that false-positive rate is `1-(1-e)^reads` and is
        unrelated to the ISA signal.)
        """
    )
    return


@app.cell
def __(
    dup_subtree,
    isa_attachments,
    isa_meta,
    isa_read_counts,
    np,
    orig_subtree,
    pd,
):
    _idx = isa_meta["duplicated_mutation_idx"]
    present = (isa_read_counts[:, :, 1:] > 0).any(axis=2)  # cells x mutations

    in_orig = np.isin(isa_attachments, list(orig_subtree))
    in_dup = np.isin(isa_attachments, list(dup_subtree))
    in_other = ~(in_orig | in_dup)

    def _frac_present(mask):
        return float(present[mask, _idx].mean()) if mask.any() else float("nan")

    summary = pd.DataFrame(
        [
            {"group": "original subtree", "n_cells": int(in_orig.sum()),
             "frac_present(dup mut)": _frac_present(in_orig)},
            {"group": "duplicate subtree", "n_cells": int(in_dup.sum()),
             "frac_present(dup mut)": _frac_present(in_dup)},
            {"group": "other (error only)", "n_cells": int(in_other.sum()),
             "frac_present(dup mut)": _frac_present(in_other)},
        ]
    )
    summary
    return in_dup, in_orig, in_other, present, summary


@app.cell
def __(mo):
    mo.md(
        r"""
        ### Heteroplasmy at the duplicated index across attachment nodes

        Each node carries one heteroplasmy value for the duplicated mutation
        (broadcast to its cells under the legacy model). Both the original node
        and the duplicate node should show a non-zero value; nodes outside both
        lineages should be at 0.
        """
    )
    return


@app.cell
def __(isa_meta, isa_tree, pd):
    _idx2 = isa_meta["duplicated_mutation_idx"]
    node_rows = [
        {"node": int(n), "freq_at_dup_index": isa_tree.nodes[n]["mutation_freq"][_idx2]}
        for n in sorted(isa_tree.nodes)
    ]
    pd.DataFrame(node_rows)
    return (node_rows,)


@app.cell
def __(isa_tree):
    isa_tree.nodes[8]['mutation_freq']
    isa_tree.nodes[10]['mutation_freq']
    isa_tree.nodes[11]['mutation_freq']
    return


if __name__ == "__main__":
    app.run()
