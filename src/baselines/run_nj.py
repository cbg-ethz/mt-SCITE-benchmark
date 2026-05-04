import sys
import os
import numpy as np

from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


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


def build_nj_tree(distance_matrix, cell_names):
    """Run Neighbour-Joining via Biopython on a square distance matrix and
    return a Bio.Phylo.BaseTree.Tree with cells at the leaves.

    NJ produces an unrooted tree (Biopython presents it pseudo-rooted) and is
    not ultrametric. Branch lengths can occasionally be negative — a known NJ
    artifact that arises when the input distance matrix slightly violates the
    four-point condition.
    """
    n = len(cell_names)
    lower_triangular = [
        [float(distance_matrix[i, j]) for j in range(i + 1)]
        for i in range(n)
    ]
    dm = DistanceMatrix(names=cell_names, matrix=lower_triangular)
    return DistanceTreeConstructor().nj(dm)


def run_nj(read_counts_path, output_newick_path):
    read_counts = np.load(read_counts_path)
    binary = binary_cell_mutation_matrix(read_counts)
    distances = pairwise_hamming(binary)
    cell_names = [f"cell{i + 1}" for i in range(binary.shape[0])]
    tree = build_nj_tree(distances, cell_names)

    output_dir = os.path.dirname(output_newick_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    # Bio.Phylo.NewickIO serialises recursively, and each tree level pushes
    # several frames (newickize -> re.match -> _compile -> isinstance ...).
    # Raise the ceiling generously so deeply-unbalanced NJ trees on large
    # cell counts can be written.
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 100 * binary.shape[0]))
    Phylo.write(tree, output_newick_path, "newick")


if __name__ == "__main__":
    read_counts_path = sys.argv[1]
    output_newick_path = sys.argv[2]
    run_nj(read_counts_path, output_newick_path)
