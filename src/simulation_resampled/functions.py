import networkx as nx
import numpy as np
import pandas as pd

def reparameterize_beta(mode, concentration):
    """
    Reparameterize the Beta distribution using mode and concentration.

    Parameters:
    mode (float): The mode of the Beta distribution (the central tendency of the distribution).
                  Must be between 0 and 1.
    concentration (float): The concentration parameter controlling the variance/spread of the distribution.
                           Must be greater than 2.

    Returns:
    (float, float): The alpha and beta shape parameters of the Beta distribution.
    """
    if not (0 < mode < 1):
        raise ValueError("Mode must be between 0 and 1.")
    if concentration <= 2:
        raise ValueError("Concentration must be greater than 2 to be valid for this parameterization.")

    alpha = mode * (concentration - 2) + 1
    beta = (1 - mode) * (concentration - 2) + 1

    return alpha, beta


def simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq=0.01):

    # input validation
    if not isinstance(num_mutations, int) or num_mutations < 1:
        raise ValueError("num_mutations must be a positive integer.")

    tree = nx.DiGraph()
    # Add root node with label 0
    mutation_freqs = [0] * num_mutations
    tree.add_node(0, mutation_freq=mutation_freqs)

    ## Note: Here i from 1, ..., num_mutations +1, denotes the mutation nodes.
    ## i-1 from 0,  ..., num_mutations indexes the mutations in the node_freqs list
    for i in range(1, num_mutations + 1):
        # Randomly select an existing node as the parent
        parent = np.random.randint(i)

        # Set node mutation frequencies to parent's mutation frequencies
        node_freqs = tree.nodes[parent]['mutation_freq'].copy()

        # Adjust mutation frequencies for descendant nodes, drawing from a Beta distribution
        # centered on the parent frequency
        for mutation_nr, freq in enumerate(node_freqs):
            if freq == 0 or freq == 1:
                continue
            alpha, beta = reparameterize_beta(mode=freq, concentration=concentration)
            node_freqs[mutation_nr] = np.random.beta(alpha, beta)

        # Draw a new mutation frequency from Beta centered around intial mutation freq
        a, b = reparameterize_beta(mode=initial_mutation_freq, concentration=concentration)
        new_mutation_freq = np.random.beta(a, b)

        # Add the new mutation and its frequency
        node_freqs[i-1] = new_mutation_freq

        # Add the new node with mutation frequencies
        tree.add_node(i, mutation_freq=node_freqs)
        tree.add_edge(parent, i)

    return tree


def sample_allele_counts(freq, error_rate, num_reads):
    """
    Multinomial draw of allele counts for a single (cell, mutation) site given
    a heteroplasmy `freq` (in (0, 1]) and sequencing `error_rate`.

    Mirrors the inline block in src/simulation/functions.py:simulate_read_counts
    so that the resampled sampler does not duplicate the probability arithmetic.
    """
    p0 = 1 - freq - error_rate  # reference allele
    p1 = freq                    # mutated allele

    if not (0 <= p0 <= 1):
        raise RuntimeError(f"Invalid probability p0={p0}. Expected value between 0 and 1.")
    if not (0 <= p1 <= 1):
        raise RuntimeError(f"Invalid probability p1={p1}. Expected value between 0 and 1.")

    p2 = p3 = error_rate / 2

    return np.random.multinomial(num_reads, [p0, p1, p2, p3])


def resample_cell_freqs(node_freqs, concentration):
    """
    Resample a cell's heteroplasmy from the same Beta(mode=parent_freq, concentration)
    used during tree construction. Frequencies fixed at 0 or 1 are returned unchanged
    (mutation absent or fully fixed at the attachment node).
    """
    cell_freqs = []
    for freq in node_freqs:
        if freq == 0 or freq == 1:
            cell_freqs.append(freq)
        else:
            alpha, beta = reparameterize_beta(mode=freq, concentration=concentration)
            cell_freqs.append(float(np.random.beta(alpha, beta)))
    return cell_freqs


def simulate_read_counts_resampled(mutation_tree, error_rate, num_reads, num_cells, concentration):
    """
    Read-count simulator with per-cell heteroplasmy resampling (revision a).

    For each cell, after picking an attachment node, the cell's heteroplasmy
    is drawn afresh from Beta(mode=node_freq, concentration). This replaces
    the legacy behaviour (one frequency per node, broadcast to every attached
    cell) in src/simulation/functions.py:simulate_read_counts.

    Parameters:
        mutation_tree (networkx.DiGraph): Tree where each node has attribute
            `mutation_freq` (list of length n_mutations).
        error_rate (float): Sequencing error probability.
        num_reads (int): Coverage per site per cell.
        num_cells (int): Number of cells to simulate.
        concentration (float): Beta concentration used for resampling. Must
            match the concentration used to build the tree so the per-cell
            draws follow the same distribution as descendant-node draws.

    Returns:
        (read_counts, mutation_probabilities, attachment_nodes)
            read_counts: (num_cells, n_mutations, 4) int array of allele counts.
            mutation_probabilities: (num_cells, n_mutations) float array of the
                per-cell heteroplasmy actually used to draw reads.
            attachment_nodes: (num_cells,) int array of attachment node IDs.
                Saved alongside read counts so downstream ground-truth metrics
                (e.g. cell-cell distance) don't need to recover attachments
                from the noisy per-cell mutation_probabilities.
    """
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


def transform_array_to_presence_absence_matrix(array):
    """
    Transforms a 3D numpy array (cells x mutations x states) into a presence/absence matrix.
    Rows represent mutations, columns represent cells.
    Presence is marked as 1 if any of X, Y, Z is greater than 0 for a mutation in a given cell.

    Parameters:
    array (numpy array): 3D numpy array where shape is (cells, mutations, states), and states are [R, X, Y, Z].

    Returns:
    numpy array: A presence/absence matrix with mutations as rows and cells as columns. This will be used as the input to scite.
    """
    presence_absence_matrix = (array[:, :, 1:] > 0).any(axis=2).astype(int)
    return presence_absence_matrix.T


def transform_to_variant_matrix(read_count_matrix):
    """
    Transforms the original read count matrix into a variant matrix.

    Parameters:
    - read_count_matrix (np.array): A 3D numpy array where each cell contains
                                    counts for each mutation state.

    Returns:
    - pd.DataFrame: A DataFrame representing the variant matrix, where each row
                    is a mutation, each column is a cell, and each entry
                    represents the number of variant reads.
    """
    num_cells = read_count_matrix.shape[0]
    num_mutations = read_count_matrix.shape[1]

    variant_matrix = np.zeros((num_mutations, num_cells), dtype=int)

    for cell_idx in range(num_cells):
        for mut_idx in range(num_mutations):
            variant_reads = read_count_matrix[cell_idx, mut_idx, 1:]
            variant_matrix[mut_idx, cell_idx] = np.sum(variant_reads)

    variant_df = pd.DataFrame(
        variant_matrix,
        index=[f"mut{i+1}" for i in range(num_mutations)],
        columns=[f"cell{j+1}" for j in range(num_cells)]
    )

    return variant_df


def transform_to_total_matrix(read_count_matrix):
    """
    Transforms the original read count matrix into a total matrix.

    Parameters:
    - read_count_matrix (np.array): A 3D numpy array where each cell contains
                                    counts for each mutation state.

    Returns:
    - pd.DataFrame: A DataFrame representing the total matrix, where each row
                    is a mutation, each column is a cell, and each entry
                    represents the total number of reads for that mutation.
    """
    num_cells = read_count_matrix.shape[0]
    num_mutations = read_count_matrix.shape[1]

    total_matrix = np.zeros((num_mutations, num_cells), dtype=int)

    for cell_idx in range(num_cells):
        for mut_idx in range(num_mutations):
            total_reads = np.sum(read_count_matrix[cell_idx, mut_idx, :])
            total_matrix[mut_idx, cell_idx] = total_reads

    total_df = pd.DataFrame(
        total_matrix,
        index=[f"mut{i+1}" for i in range(num_mutations)],
        columns=[f"cell{j+1}" for j in range(num_cells)]
    )

    return total_df
