import sys
import os
import networkx as nx
import numpy as np

from functions import simulate_mutation_freq_tree, simulate_read_counts_resampled


def simulate_data(num_mutations, concentration, error_rate, num_reads,
                  num_cells, output_dir, seed, initial_mutation_freq):

    np.random.seed(seed)

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    tree = simulate_mutation_freq_tree(
        num_mutations, concentration, initial_mutation_freq=initial_mutation_freq
    )

    tree_file = os.path.join(output_dir, f"tree_{seed}.gml")
    nx.write_gml(tree, tree_file)

    read_counts, mutation_prob_matrix, attachment_nodes = simulate_read_counts_resampled(
        tree, error_rate, num_reads, num_cells, concentration
    )

    read_counts_file = os.path.join(output_dir, f"read_counts_{seed}.npy")
    np.save(read_counts_file, read_counts)

    mutation_matrix_file = os.path.join(output_dir, f"mutation_prob_{seed}.npy")
    np.save(mutation_matrix_file, mutation_prob_matrix)

    attachments_file = os.path.join(output_dir, f"attachments_{seed}.npy")
    np.save(attachments_file, attachment_nodes)


if __name__ == "__main__":

    num_mutations = int(sys.argv[1])
    concentration = float(sys.argv[2])
    error_rate = float(sys.argv[3])
    num_reads = int(sys.argv[4])
    num_cells = int(sys.argv[5])
    output_dir = sys.argv[6]
    seed = int(sys.argv[7])
    initial_mutation_freq = float(sys.argv[8])

    simulate_data(num_mutations, concentration, error_rate, num_reads,
                  num_cells, output_dir, seed, initial_mutation_freq)
