import sys
import os
import numpy as np

from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform


VAF_THRESHOLD = 0.05  # Merlin's variant-calling threshold


def binary_cell_mutation_matrix(read_counts, vaf_threshold=VAF_THRESHOLD):
    """Reduce a (cells, mutations, 4) allele-count tensor to a binary
    cell-by-mutation presence/absence matrix.

    A mutation is called present in a cell when its variant allele frequency
    (VAF = variant reads / total reads) exceeds `vaf_threshold`. Default
    matches the Merlin benchmark (0.05). Sites with zero coverage are treated
    as absent.
    """
    variant_reads = read_counts[:, :, 1:].sum(axis=2)
    total_reads = read_counts.sum(axis=2)
    with np.errstate(divide="ignore", invalid="ignore"):
        vaf = np.where(total_reads > 0, variant_reads / total_reads, 0.0)
    return (vaf > vaf_threshold).astype(int)


def pairwise_hamming(binary_matrix):
    """Pairwise Hamming distance between rows of a binary matrix.

    Returns an (n, n) symmetric integer matrix; diagonal is zero.
    """
    diffs = binary_matrix[:, None, :] != binary_matrix[None, :, :]
    return diffs.sum(axis=2).astype(int)


def build_upgma_tree(distance_matrix):
    """Run UPGMA (average-linkage hierarchical clustering) on a square
    distance matrix and return a scipy ClusterNode root.
    """
    condensed = squareform(distance_matrix.astype(float), checks=False)
    Z = linkage(condensed, method="average")
    return to_tree(Z, rd=False)


def cluster_node_to_newick(node, leaf_names):
    """Recursively serialise a scipy ClusterNode tree to Newick.

    Leaves use the supplied names; branch lengths are the difference between
    a node's height and its child's height (UPGMA produces ultrametric trees,
    so all leaves end up at depth 0). The root has no branch length.
    """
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


def run_upgma(read_counts_path, output_newick_path):
    read_counts = np.load(read_counts_path)
    binary = binary_cell_mutation_matrix(read_counts)
    distances = pairwise_hamming(binary)
    cell_names = [f"cell{i + 1}" for i in range(binary.shape[0])]
    root = build_upgma_tree(distances)
    newick = cluster_node_to_newick(root, cell_names)

    output_dir = os.path.dirname(output_newick_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    with open(output_newick_path, "w") as f:
        f.write(newick + "\n")


if __name__ == "__main__":
    read_counts_path = sys.argv[1]
    output_newick_path = sys.argv[2]
    run_upgma(read_counts_path, output_newick_path)
