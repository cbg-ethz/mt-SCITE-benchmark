import sys
import os
import json
import networkx as nx
import numpy as np

from functions import simulate_mutation_freq_tree_isa, simulate_read_counts_isa


def simulate_data(num_mutations, concentration, error_rate, num_reads, num_cells,
                  output_dir, seed, initial_mutation_freq, recurrent_mutation_freq=None):

    # set seed
    np.random.seed(seed)

    # Ensure the output directory exists
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # Simulate the mutation frequency tree with a single ISA violation
    tree, metadata = simulate_mutation_freq_tree_isa(
        num_mutations, concentration, initial_mutation_freq=initial_mutation_freq,
        recurrent_mutation_freq=recurrent_mutation_freq,
    )

    # Write the tree to a file using networkx
    tree_file = os.path.join(output_dir, f"tree_{seed}.gml")
    nx.write_gml(tree, tree_file)

    # Write the ISA metadata sidecar (which node duplicates which mutation, etc.)
    metadata_file = os.path.join(output_dir, f"isa_metadata_{seed}.json")
    with open(metadata_file, "w") as fh:
        json.dump(metadata, fh, indent=2)

    # Simulate the read counts (legacy once-per-node model)
    read_counts, mutation_prob_matrix = simulate_read_counts_isa(
        tree, error_rate, num_reads, num_cells
    )

    read_counts_file = os.path.join(output_dir, f"read_counts_{seed}.npy")
    np.save(read_counts_file, read_counts)

    mutation_matrix_file = os.path.join(output_dir, f"mutation_prob_{seed}.npy")
    np.save(mutation_matrix_file, mutation_prob_matrix)


if __name__ == "__main__":

    # Get the parameters from the command line arguments
    num_mutations = int(sys.argv[1])
    concentration = float(sys.argv[2])
    error_rate = float(sys.argv[3])
    num_reads = int(sys.argv[4])
    num_cells = int(sys.argv[5])
    output_dir = sys.argv[6]
    seed = int(sys.argv[7])
    initial_mutation_freq = float(sys.argv[8])
    # Optional 9th arg: fixed recurrent-mutation heteroplasmy (VAF-asymmetry
    # experiment). Omitted -> fresh Beta-at-init-freq draw (default ISA behaviour).
    recurrent_mutation_freq = float(sys.argv[9]) if len(sys.argv) > 9 else None

    # Run the simulation
    simulate_data(num_mutations, concentration, error_rate, num_reads, num_cells,
                  output_dir, seed, initial_mutation_freq, recurrent_mutation_freq)
