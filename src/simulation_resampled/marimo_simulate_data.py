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
        # Resampled-genotype simulation (revision a)

        This notebook is the resampled-sampler counterpart to
        `src/simulation/marimo_simulate_data.py`. Functions are defined inline
        so the notebook can be run without an installed package; they must stay
        in sync with `src/simulation_resampled/functions.py`.

        The key change is in `simulate_read_counts_resampled`: each cell draws
        its own heteroplasmy from `Beta(mode=node_freq, concentration)` instead
        of reusing the node's frequencies verbatim.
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
def __(np, reparameterize_beta):
    def sample_allele_counts(freq, error_rate, num_reads):
        p0 = 1 - freq - error_rate
        p1 = freq
        if not (0 <= p0 <= 1):
            raise RuntimeError(f"Invalid probability p0={p0}. Expected value between 0 and 1.")
        if not (0 <= p1 <= 1):
            raise RuntimeError(f"Invalid probability p1={p1}. Expected value between 0 and 1.")
        p2 = p3 = error_rate / 2
        return np.random.multinomial(num_reads, [p0, p1, p2, p3])


    def resample_cell_freqs(node_freqs, concentration):
        cell_freqs = []
        for freq in node_freqs:
            if freq == 0 or freq == 1:
                cell_freqs.append(freq)
            else:
                alpha, beta = reparameterize_beta(mode=freq, concentration=concentration)
                cell_freqs.append(float(np.random.beta(alpha, beta)))
        return cell_freqs


    def simulate_read_counts_resampled(mutation_tree, error_rate, num_reads, num_cells, concentration):
        n_nodes = mutation_tree.number_of_nodes()
        n_mutations = n_nodes - 1

        read_counts = np.zeros((num_cells, n_mutations, 4), dtype=int)
        mutation_probabilities = np.zeros((num_cells, n_mutations), dtype=float)
        attachment_nodes = np.zeros(num_cells, dtype=int)

        for cell in range(num_cells):
            attachment_node = int(np.random.randint(n_nodes))
            attachment_nodes[cell] = attachment_node
            node_freqs = mutation_tree.nodes[attachment_node]['mutation_freq']

            cell_freqs = resample_cell_freqs(node_freqs, concentration)
            mutation_probabilities[cell, ] = cell_freqs

            for mutation_nr, freq in enumerate(cell_freqs):
                if freq == 0:
                    allele_counts = np.random.multinomial(
                        num_reads,
                        [1 - error_rate, error_rate / 3, error_rate / 3, error_rate / 3],
                    )
                else:
                    allele_counts = sample_allele_counts(freq, error_rate, num_reads)
                read_counts[cell, mutation_nr] = allele_counts

        return read_counts, mutation_probabilities, attachment_nodes
    return (
        resample_cell_freqs,
        sample_allele_counts,
        simulate_read_counts_resampled,
    )


@app.cell
def __(mo):
    mo.md(r"""## Build a mutation-frequency tree""")
    return


@app.cell
def __(np, nx, simulate_mutation_freq_tree):
    np.random.seed(1)
    mf_tree = simulate_mutation_freq_tree(num_mutations=10, concentration=120, initial_mutation_freq=0.1)
    mut_freq = nx.get_node_attributes(mf_tree, 'mutation_freq')
    mut_freq
    return mf_tree, mut_freq


@app.cell
def __(mf_tree, nx, plt):
    fig_tree, ax_tree = plt.subplots(figsize=(6, 5))
    nx.draw_networkx(mf_tree, with_labels=True, arrows=True, ax=ax_tree)
    ax_tree.set_title("Mutation tree (node 0 = root)")
    fig_tree
    return ax_tree, fig_tree


@app.cell
def __(mo):
    mo.md(
        r"""
        ## Draw read counts with per-cell resampling

        Cells attaching to the same node should now have *different* heteroplasmy
        values — drawn from `Beta(mode=node_freq, concentration)`. We collect the
        attachment node per cell so we can group below.
        """
    )
    return


@app.cell
def __(mf_tree, simulate_read_counts_resampled):
    read_counts, mut_probs, attachments = simulate_read_counts_resampled(
        mutation_tree=mf_tree,
        error_rate=0.001,
        num_reads=500,
        num_cells=20,
        concentration=120,
    )
    return attachments, mut_probs, read_counts


@app.cell
def __(mut_probs):
    mut_probs

    return


@app.cell
def __(mut_probs, read_counts):
    print("read_counts shape:", read_counts.shape)
    print("mutation_probabilities shape:", mut_probs.shape)
    return


@app.cell
def __(mo):
    mo.md(
        r"""
        ### Within-clone heteroplasmy variance

        Group cells by attachment node and look at the empirical variance of
        `mutation_probabilities` for each mutation. Under the legacy sampler
        these would all be exactly zero (every cell carried the node's freq
        verbatim). Under resampling they should be > 0 for non-boundary
        frequencies.
        """
    )
    return


@app.cell
def __(attachments, mut_probs, np, pd):
    rows = []
    for node_id in np.unique(attachments):
        mask = attachments == node_id
        n_cells_in_clone = int(mask.sum())
        if n_cells_in_clone < 2:
            continue
        clone_freqs = mut_probs[mask]
        rows.append(
            {
                "attachment_node": int(node_id),
                "n_cells": n_cells_in_clone,
                "mean_freq": clone_freqs.mean(axis=0),
                "var_freq": clone_freqs.var(axis=0),
            }
        )
    clone_summary = pd.DataFrame(rows)
    clone_summary
    return clone_freqs, clone_summary, mask, n_cells_in_clone, node_id, rows


@app.cell
def __(clone_summary, np):
    max_var_per_clone = np.array([v.max() for v in clone_summary["var_freq"]])
    print("max within-clone variance per attachment node:", max_var_per_clone)
    print("any non-zero?", bool((max_var_per_clone > 0).any()))
    return (max_var_per_clone,)


@app.cell
def __(attachments, mut_probs, plt):
    # Pick the attachment node with the most cells; plot heteroplasmy histograms
    # per mutation for cells in that clone.
    import numpy as _np
    nodes_unique, counts = _np.unique(attachments, return_counts=True)
    busy_node = int(nodes_unique[counts.argmax()])
    busy_mask = attachments == busy_node
    busy_freqs = mut_probs[busy_mask]
    n_mut = busy_freqs.shape[1]

    fig_hist, axs_hist = plt.subplots(
        nrows=1, ncols=n_mut, figsize=(2 * n_mut, 2.5), sharey=True
    )
    if n_mut == 1:
        axs_hist = [axs_hist]
    for mut_idx, ax in enumerate(axs_hist):
        ax.hist(busy_freqs[:, mut_idx], bins=20)
        ax.set_title(f"mut {mut_idx}")
        ax.set_xlabel("freq")
    fig_hist.suptitle(
        f"Within-clone heteroplasmy (attachment node = {busy_node}, n = {int(busy_mask.sum())})"
    )
    fig_hist.tight_layout()
    fig_hist
    return (
        ax,
        axs_hist,
        busy_freqs,
        busy_mask,
        busy_node,
        counts,
        fig_hist,
        mut_idx,
        n_mut,
        nodes_unique,
    )


if __name__ == "__main__":
    app.run()
