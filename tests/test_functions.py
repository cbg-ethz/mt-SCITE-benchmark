# import libs
import os
import sys
import pytest

# import functions to be tested
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../src/simulation')))
from functions import reparameterize_beta, simulate_mutation_freq_tree, simulate_read_counts

## Test beta distribution reparameterisation ##
def test_reparameterize_beta_valid_input():
    # Test with a valid mode and concentration
    mode = 0.5
    concentration = 5
    alpha, beta = reparameterize_beta(mode, concentration)
    assert alpha == pytest.approx(2.5, rel=1e-2)
    assert beta == pytest.approx(2.5, rel=1e-2)

def test_reparameterize_beta_invalid_mode():
    # Test with invalid mode (outside 0 to 1 range)
    with pytest.raises(ValueError, match="Mode must be between 0 and 1."):
        reparameterize_beta(-0.1, 5)

    with pytest.raises(ValueError, match="Mode must be between 0 and 1."):
        reparameterize_beta(1.1, 5)

def test_reparameterize_beta_invalid_concentration():
    # Test with invalid concentration (less than or equal to 2)
    with pytest.raises(ValueError, match="Concentration must be greater than 2 to be valid for this parameterization."):
        reparameterize_beta(0.5, 2)

    with pytest.raises(ValueError, match="Concentration must be greater than 2 to be valid for this parameterization."):
        reparameterize_beta(0.5, 1.5)

def test_reparameterize_beta_edge_case():
    # Test edge cases with mode near 0 and 1
    mode = 0.01
    concentration = 10
    alpha, beta = reparameterize_beta(mode, concentration)
    assert alpha == pytest.approx(1.08, rel=1e-2)
    assert beta == pytest.approx(8.92, rel=1e-2)

    mode = 0.99
    alpha, beta = reparameterize_beta(mode, concentration)
    assert alpha == pytest.approx(8.92, rel=1e-2)
    assert beta == pytest.approx(1.08, rel=1e-2)


## Test mutation tree simulation ## 
import networkx as nx
import numpy as np

def test_simulate_mutation_freq_tree_valid_input():
    np.random.seed(42)  # For reproducibility
    num_mutations = 5
    concentration = 10
    initial_mutation_freq = 0.01

    tree = simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq)

    # Test that the tree has the correct number of nodes and edges
    assert len(tree.nodes) == num_mutations + 1  # Root node + num_mutations
    assert len(tree.edges) == num_mutations      # One edge per mutation

    # Test that each node has the correct attributes
    for node in tree.nodes:
        mutation_freqs = tree.nodes[node]['mutation_freq']
        assert isinstance(mutation_freqs, list)
        assert len(mutation_freqs) == num_mutations
        # Frequencies should be between 0 and 1
        for freq in mutation_freqs:
            assert 0 <= freq <= 1

def test_simulate_mutation_freq_tree_invalid_num_mutations():
    concentration = 10
    with pytest.raises(ValueError, match="num_mutations must be a positive integer."):
        simulate_mutation_freq_tree(0, concentration)
    with pytest.raises(ValueError, match="num_mutations must be a positive integer."):
        simulate_mutation_freq_tree(-5, concentration)
    with pytest.raises(ValueError, match="num_mutations must be a positive integer."):
        simulate_mutation_freq_tree(3.5, concentration)

def test_simulate_mutation_freq_tree_mutation_freqs_in_range():
    np.random.seed(42)
    num_mutations = 3
    concentration = 5
    tree = simulate_mutation_freq_tree(num_mutations, concentration)
    for node in tree.nodes:
        mutation_freqs = tree.nodes[node]['mutation_freq']
        for freq in mutation_freqs:
            assert 0 <= freq <= 1

def test_simulate_mutation_freq_tree_tree_structure():
    num_mutations = 10
    concentration = 5
    tree = simulate_mutation_freq_tree(num_mutations, concentration)
    # Check if the graph is connected and acyclic (i.e., a tree)
    assert nx.is_tree(tree)
    # Check that there are no isolated nodes
    assert nx.number_connected_components(tree.to_undirected()) == 1

def test_simulate_mutation_freq_tree_initial_mutation_freq_effect():
    np.random.seed(42)
    num_mutations = 5
    concentration = 200
    initial_mutation_freq = 0.5

    tree = simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq)

    # Check that the new mutations are centered around initial_mutation_freq
    for node in tree.nodes:
        mutation_freqs = tree.nodes[node]['mutation_freq']
        # The frequencies of new mutations should be around initial_mutation_freq
        new_mutation_freq = mutation_freqs[node - 1] if node != 0 else None
        if new_mutation_freq is not None and new_mutation_freq != 0:
            assert pytest.approx(new_mutation_freq, 0.1) == initial_mutation_freq

def test_simulate_mutation_freq_tree_similar_parent_child_freqs():
    np.random.seed(42)
    num_mutations = 10
    concentration = 500
    initial_mutation_freq = 0.5

    tree = simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq)

    # Compare the mutation frequencies between parent and child nodes
    for node in tree.nodes:
        if node == 0:
            continue  # Skip the root node

        parent = list(tree.predecessors(node))[0]  # Get the parent node
        parent_freqs = tree.nodes[parent]['mutation_freq']
        node_freqs = tree.nodes[node]['mutation_freq']

        # Check if the mutation frequencies are similar for existing mutations between parent and child
        for i in range(num_mutations):
            if parent_freqs[i] == 0 or parent_freqs[i] == 1:
                # Skip mutations that haven't been initialized or are fixed
                continue
            assert pytest.approx(node_freqs[i], 0.1) == parent_freqs[i], \
                f"Mutation frequency of node {node} for mutation {i} does not match parent node {parent}"

def test_simulate_mutation_freq_tree_random_seed_consistency():
    num_mutations = 5
    concentration = 5
    initial_mutation_freq = 0.01

    np.random.seed(42)
    tree1 = simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq)

    np.random.seed(42)
    tree2 = simulate_mutation_freq_tree(num_mutations, concentration, initial_mutation_freq)

    # Compare the mutation frequencies of the two trees
    for node in tree1.nodes:
        freqs1 = tree1.nodes[node]['mutation_freq']
        freqs2 = tree2.nodes[node]['mutation_freq']
        assert freqs1 == freqs2

def test_simulate_mutation_freq_tree_large_num_mutations():
    num_mutations = 100
    concentration = 10
    tree = simulate_mutation_freq_tree(num_mutations, concentration)
    assert len(tree.nodes) == num_mutations + 1
    assert len(tree.edges) == num_mutations




## Test read count simulation ##
# Example mutation tree setup
def create_dummy_mutation_tree():
    # Create a simple mutation tree
    tree = nx.DiGraph()

    # Add nodes with mutation frequencies for testing
    tree.add_node(0, mutation_freq=[0, 0])  # Root node
    tree.add_node(1, mutation_freq=[0.5, 0])  # Child node
    tree.add_node(2, mutation_freq=[0.5, 0.3])  # Child node

    tree.add_edge(0, 1)
    tree.add_edge(1, 2)

    return tree

# Test the simulate_read_counts function
def test_simulate_read_counts():
    np.random.seed(42)  # Set seed for reproducibility

    # Create a dummy mutation tree with 2 mutations
    mutation_tree = create_dummy_mutation_tree()

    # Define parameters
    error_rate = 0.01
    num_reads = 100
    num_cells = 5

    # Call the function
    read_counts = simulate_read_counts(mutation_tree, error_rate, num_reads, num_cells)

    # Check that the shape of the read_counts tensor is correct
    assert read_counts.shape == (num_cells, 2, 4), "Unexpected shape of read_counts tensor."

    # Check that the allele counts sum up to the number of reads for each site
    for cell in range(num_cells):
        for mutation_nr in range(2):  # Assuming 2 mutations in the tree
            assert read_counts[cell, mutation_nr].sum() == num_reads, f"Allele counts for cell {cell}, mutation {mutation_nr} do not sum to {num_reads}."

    # Check that the counts are integers
    assert np.issubdtype(read_counts.dtype, np.integer), "Allele counts should be integers."

# Additional test to check invalid probability handling
def test_invalid_probability_handling():
    np.random.seed(42)

    # Create a dummy mutation tree
    mutation_tree = create_dummy_mutation_tree()

    # Introduce an invalid mutation frequency
    mutation_tree.nodes[1]['mutation_freq'][0] = 1.5  # Invalid mutation frequency

    error_rate = 0.01
    num_reads = 100
    num_cells = 5

    # Expecting a RuntimeError for invalid probabilities
    with pytest.raises(RuntimeError, match="Invalid probability p0="):
        simulate_read_counts(mutation_tree, error_rate, num_reads, num_cells)


## Test resampled-genotype simulator (revision a) ##
# Load src/simulation_resampled/functions.py under a unique module name to
# avoid colliding with the already-imported src/simulation/functions.
import importlib.util as _importlib_util  # noqa: E402

_resampled_path = os.path.abspath(os.path.join(
    os.path.dirname(__file__), '../src/simulation_resampled/functions.py'
))
_spec = _importlib_util.spec_from_file_location("functions_resampled", _resampled_path)
_resampled_mod = _importlib_util.module_from_spec(_spec)
_spec.loader.exec_module(_resampled_mod)
simulate_read_counts_resampled = _resampled_mod.simulate_read_counts_resampled


def test_simulate_read_counts_resampled_shape_and_sums():
    np.random.seed(0)
    mutation_tree = create_dummy_mutation_tree()
    num_reads = 100
    num_cells = 5

    read_counts, mutation_probabilities, attachments = simulate_read_counts_resampled(
        mutation_tree, error_rate=0.01, num_reads=num_reads,
        num_cells=num_cells, concentration=120,
    )

    assert read_counts.shape == (num_cells, 2, 4)
    assert mutation_probabilities.shape == (num_cells, 2)
    assert attachments.shape == (num_cells,)
    assert np.issubdtype(read_counts.dtype, np.integer)
    assert np.issubdtype(attachments.dtype, np.integer)
    # Every attachment must be a valid node ID.
    n_nodes = mutation_tree.number_of_nodes()
    assert (attachments >= 0).all() and (attachments < n_nodes).all()
    for cell in range(num_cells):
        for mutation_nr in range(2):
            assert read_counts[cell, mutation_nr].sum() == num_reads


def test_simulate_read_counts_resampled_introduces_within_clone_variation():
    """
    Under the legacy sampler every cell attached to the same node carries the
    node's heteroplasmy verbatim, so the within-clone variance of
    `mutation_probabilities` is exactly zero. The resampled sampler should
    produce non-zero variance whenever the node's freq is in (0, 1).

    Uses `create_dummy_mutation_tree` so node attribute list lengths match
    n_nodes - 1 as required by simulate_read_counts_resampled.
    """
    np.random.seed(0)
    tree = create_dummy_mutation_tree()
    # tree has 3 nodes; n_mutations = 2. Node 2 carries [0.5, 0.3] (both
    # non-boundary) so cells attaching there get both freqs resampled.

    _, mutation_probabilities, _ = simulate_read_counts_resampled(
        tree, error_rate=0.005, num_reads=500,
        num_cells=500, concentration=120,
    )

    var_per_mutation = mutation_probabilities.var(axis=0)
    assert (var_per_mutation > 0).all(), (
        f"Expected non-zero variance across cells for every mutation, got {var_per_mutation}"
    )


def test_simulate_read_counts_resampled_preserves_zero_freqs():
    """
    A mutation with freq=0 at the attachment node represents 'mutation absent';
    resampling must not introduce spurious heteroplasmy. (freq=1 is also a
    boundary but is never produced by simulate_mutation_freq_tree, and the
    legacy sampler raises on freq=1 too, so we only test freq=0 here.)
    """
    np.random.seed(0)
    tree = nx.DiGraph()
    # 3 nodes => n_mutations = 2. Both mutations pinned to 0 at every node.
    tree.add_node(0, mutation_freq=[0.0, 0.0])
    tree.add_node(1, mutation_freq=[0.0, 0.0])
    tree.add_node(2, mutation_freq=[0.0, 0.0])
    tree.add_edge(0, 1)
    tree.add_edge(1, 2)

    _, mutation_probabilities, _ = simulate_read_counts_resampled(
        tree, error_rate=0.001, num_reads=200,
        num_cells=50, concentration=120,
    )

    assert np.all(mutation_probabilities == 0.0)


def test_simulate_read_counts_resampled_seed_consistency():
    np.random.seed(7)
    tree = nx.DiGraph()
    tree.add_node(0, mutation_freq=[0.0, 0.0])
    tree.add_node(1, mutation_freq=[0.4, 0.0])
    tree.add_node(2, mutation_freq=[0.4, 0.2])
    tree.add_edge(0, 1)
    tree.add_edge(1, 2)

    np.random.seed(7)
    rc1, mp1, att1 = simulate_read_counts_resampled(
        tree, error_rate=0.005, num_reads=100, num_cells=20, concentration=120,
    )
    np.random.seed(7)
    rc2, mp2, att2 = simulate_read_counts_resampled(
        tree, error_rate=0.005, num_reads=100, num_cells=20, concentration=120,
    )
    assert np.array_equal(rc1, rc2)
    assert np.array_equal(mp1, mp2)
    assert np.array_equal(att1, att2)


## Test ISA-violation simulator (revision b) ##
# Load src/simulation_isa/functions.py under a unique module name, mirroring the
# resampled loader above.
_isa_path = os.path.abspath(os.path.join(
    os.path.dirname(__file__), '../src/simulation_isa/functions.py'
))
_isa_spec = _importlib_util.spec_from_file_location("functions_isa", _isa_path)
_isa_mod = _importlib_util.module_from_spec(_isa_spec)
_isa_spec.loader.exec_module(_isa_mod)
simulate_mutation_freq_tree_isa = _isa_mod.simulate_mutation_freq_tree_isa
simulate_read_counts_isa = _isa_mod.simulate_read_counts_isa


def test_isa_constraint_strict():
    """
    For many seeds and tree sizes, the ISA duplicate must respect the strict
    exclusion set and form a genuine parallel emergence: the new parent is not
    forbidden, the duplicate node/edge exist, the duplicated mutation index has
    non-zero frequency in TWO disjoint subtrees, and the frequency-list width is
    unchanged (we duplicate an index, not add a column).
    """
    for num_mutations in (5, 10, 20):
        for seed in range(100):
            np.random.seed(seed)
            tree, meta = simulate_mutation_freq_tree_isa(
                num_mutations, concentration=120, initial_mutation_freq=0.1
            )

            dup = meta["duplicate_node"]
            orig = meta["original_node"]
            idx = meta["duplicated_mutation_idx"]

            # Tree shape: base tree (num_mutations + 1 nodes) plus the duplicate.
            assert tree.number_of_nodes() == num_mutations + 2
            assert nx.is_tree(tree)
            # Frequency-list width is unchanged (no new mutation column).
            assert len(tree.nodes[0]["mutation_freq"]) == num_mutations

            # Strict exclusion + structure.
            assert meta["new_parent"] not in meta["forbidden_parents"]
            assert tree.has_node(dup)
            assert tree.has_edge(meta["new_parent"], dup)
            assert idx == orig - 1

            # The duplicated mutation lives in two disjoint subtrees.
            orig_subtree = {orig} | nx.descendants(tree, orig)
            dup_subtree = {dup} | nx.descendants(tree, dup)
            assert orig_subtree.isdisjoint(dup_subtree)
            assert tree.nodes[orig]["mutation_freq"][idx] > 0
            assert tree.nodes[dup]["mutation_freq"][idx] > 0
            # The new parent (outside the original lineage) carries it at 0.
            assert tree.nodes[meta["new_parent"]]["mutation_freq"][idx] == 0


def test_isa_read_counts_share_original_index():
    """
    The read-count matrix keeps width `num_mutations` (the duplicate reuses the
    original mutation's column) and never raises the off-by-one IndexError that
    the legacy `n_mutations = n_nodes - 1` would trigger on the extra ISA node.
    Allele counts still sum to num_reads at every site.
    """
    np.random.seed(0)
    num_mutations = 10
    tree, meta = simulate_mutation_freq_tree_isa(
        num_mutations, concentration=120, initial_mutation_freq=0.1
    )

    num_reads = 200
    num_cells = 50
    read_counts, mutation_probabilities = simulate_read_counts_isa(
        tree, error_rate=0.005, num_reads=num_reads, num_cells=num_cells
    )

    # Width equals num_mutations, NOT n_nodes - 1 (= num_mutations + 1).
    assert read_counts.shape == (num_cells, num_mutations, 4)
    assert mutation_probabilities.shape == (num_cells, num_mutations)
    assert np.issubdtype(read_counts.dtype, np.integer)
    for cell in range(num_cells):
        for mutation_nr in range(num_mutations):
            assert read_counts[cell, mutation_nr].sum() == num_reads


def test_isa_metadata_json_roundtrip(tmp_path):
    """
    Run the ISA CLI end-to-end on a temp dir and confirm the JSON sidecar has the
    expected keys/types and that the recorded constraint holds after a round-trip.
    """
    import json
    import subprocess

    sim_script = os.path.abspath(os.path.join(
        os.path.dirname(__file__), '../src/simulation_isa/simulate_data.py'
    ))

    num_mutations, concentration, error_rate = 10, 120.0, 0.005
    num_reads, num_cells, initial_mutation_freq = 500, 100, 0.1

    for seed in (1, 2, 3):
        subprocess.run(
            [
                sys.executable, sim_script,
                str(num_mutations), str(concentration), str(error_rate),
                str(num_reads), str(num_cells), str(tmp_path), str(seed),
                str(initial_mutation_freq),
            ],
            check=True,
        )

        meta_file = tmp_path / f"isa_metadata_{seed}.json"
        assert meta_file.exists()
        with open(meta_file) as fh:
            meta = json.load(fh)

        assert set(meta.keys()) == {
            "duplicate_node", "original_node", "new_parent",
            "duplicated_mutation_idx", "forbidden_parents",
        }
        assert isinstance(meta["duplicate_node"], int)
        assert isinstance(meta["original_node"], int)
        assert isinstance(meta["new_parent"], int)
        assert isinstance(meta["duplicated_mutation_idx"], int)
        assert isinstance(meta["forbidden_parents"], list)
        assert all(isinstance(n, int) for n in meta["forbidden_parents"])

        assert meta["duplicate_node"] == num_mutations + 1
        assert meta["duplicated_mutation_idx"] == meta["original_node"] - 1
        assert meta["new_parent"] not in meta["forbidden_parents"]

        # The companion data files are written too.
        assert (tmp_path / f"tree_{seed}.gml").exists()
        assert (tmp_path / f"read_counts_{seed}.npy").exists()
        assert (tmp_path / f"mutation_prob_{seed}.npy").exists()


## Test ISA-violation simulator WITH per-cell heteroplasmy resampling ##
# Loads src/simulation_isa_resampled/functions.py, which itself importlib-loads
# the ISA tree builder and the resampled read-count helpers.
_isa_res_path = os.path.abspath(os.path.join(
    os.path.dirname(__file__), '../src/simulation_isa_resampled/functions.py'
))
_isa_res_spec = _importlib_util.spec_from_file_location("functions_isa_resampled", _isa_res_path)
_isa_res_mod = _importlib_util.module_from_spec(_isa_res_spec)
_isa_res_spec.loader.exec_module(_isa_res_mod)
simulate_read_counts_isa_resampled = _isa_res_mod.simulate_read_counts_isa_resampled
simulate_mutation_freq_tree_isa_res = _isa_res_mod.simulate_mutation_freq_tree_isa


def test_isa_resampled_per_cell_variation():
    """
    The resampled ISA sampler keeps the read-count width at `num_mutations`
    (the duplicate reuses an existing column, so n_nodes - 1 would be off by one),
    returns valid attachment node IDs, and produces non-zero within-clone
    per-cell heteroplasmy variance (the legacy once-per-node ISA sampler would
    give exactly zero within-clone variance).
    """
    np.random.seed(0)
    num_mutations = 10
    tree, meta = simulate_mutation_freq_tree_isa_res(
        num_mutations, concentration=120, initial_mutation_freq=0.1
    )

    num_reads, num_cells = 500, 500
    read_counts, mutation_probabilities, attachments = simulate_read_counts_isa_resampled(
        tree, error_rate=0.005, num_reads=num_reads, num_cells=num_cells, concentration=120
    )

    # Width is num_mutations, NOT n_nodes - 1 (= num_mutations + 1 for an ISA tree).
    assert read_counts.shape == (num_cells, num_mutations, 4)
    assert mutation_probabilities.shape == (num_cells, num_mutations)
    assert attachments.shape == (num_cells,)
    assert np.issubdtype(read_counts.dtype, np.integer)
    assert np.issubdtype(attachments.dtype, np.integer)

    # Attachments are valid node ids (including the duplicate node).
    n_nodes = tree.number_of_nodes()
    assert (attachments >= 0).all() and (attachments < n_nodes).all()

    # Allele counts sum to num_reads at every site.
    assert (read_counts.sum(axis=2) == num_reads).all()

    # Within-clone per-cell variation: some clone has >0 variance for a mutation
    # whose attachment-node frequency is non-boundary.
    found_variation = False
    for node in set(attachments.tolist()):
        rows = mutation_probabilities[attachments == node]
        if rows.shape[0] < 2:
            continue
        node_freq = np.asarray(tree.nodes[node]['mutation_freq'], dtype=float)
        for m in range(num_mutations):
            if 0 < node_freq[m] < 1 and rows[:, m].var() > 0:
                found_variation = True
                break
        if found_variation:
            break
    assert found_variation, "Expected non-zero within-clone per-cell heteroplasmy variation."


def test_isa_resampled_recurrent_freq_fixed():
    """
    With a pinned `recurrent_mutation_freq`, the duplicate node's frequency for
    the duplicated mutation equals that value exactly (node level), and cells
    attaching to the duplicate node resample around it (mode-preserving Beta), so
    their mean stays in a loose band around the pinned value.
    """
    np.random.seed(1)
    num_mutations = 10
    recurrent = 0.07
    tree, meta = simulate_mutation_freq_tree_isa_res(
        num_mutations, concentration=120, initial_mutation_freq=0.1,
        recurrent_mutation_freq=recurrent,
    )

    dup = meta["duplicate_node"]
    idx = meta["duplicated_mutation_idx"]
    assert tree.nodes[dup]["mutation_freq"][idx] == recurrent
    assert meta["recurrent_mutation_freq"] == recurrent

    np.random.seed(1)
    _, mutation_probabilities, attachments = simulate_read_counts_isa_resampled(
        tree, error_rate=0.005, num_reads=500, num_cells=1000, concentration=120
    )
    dup_rows = mutation_probabilities[attachments == dup]
    assert dup_rows.shape[0] > 0
    # Resampled => values vary; mode-preserving => mean near the pinned value.
    assert dup_rows[:, idx].std() > 0
    assert 0.04 < dup_rows[:, idx].mean() < 0.12
