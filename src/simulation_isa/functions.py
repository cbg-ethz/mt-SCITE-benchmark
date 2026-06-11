"""Functions for the ISA-violation simulator (revision b).

This module deliberately uses the LEGACY once-per-node read-count model (the same
heteroplasmy is drawn once per tree node and broadcast to every cell that attaches
there), NOT the per-cell resampling sampler of src/simulation_resampled/. The ISA
experiment isolates the effect of an infinite-sites-assumption violation, so the
read-count model is kept identical to the legacy manuscript simulations.

To avoid repeating the original simulator, `reparameterize_beta` and
`simulate_mutation_freq_tree` are IMPORTED from src/simulation/functions.py. They
are loaded by absolute path under a distinct module name (mirroring the importlib
pattern in src/simulation_resampled/compute_ground_truth_cell_cell_distance.py)
because this file is itself imported as the module `functions` by the CLI, so a
plain `from functions import ...` would re-import this file rather than the legacy
one.

Only two functions are genuinely new and defined here:
  * `simulate_mutation_freq_tree_isa` -- builds a normal mutation tree and then
    duplicates one mutation onto a disjoint part of the tree (a parallel
    emergence event), returning the tree plus JSON-serialisable metadata.
  * `simulate_read_counts_isa` -- the legacy once-per-node sampler, but it derives
    the mutation count from the node frequency-list length rather than
    (n_nodes - 1). The ISA tree adds one extra node, so the legacy
    `n_mutations = n_nodes - 1` would over-count by one and raise an IndexError.
    The legacy `simulate_read_counts` cannot be reused directly for this reason,
    and its per-site multinomial logic is not exposed as an importable helper, so
    this thin variant is the minimal new code required.
"""

import importlib.util
import os

import networkx as nx
import numpy as np

# --- Reuse the unchanged tree builder + Beta helper from the original simulator.
_legacy_path = os.path.join(os.path.dirname(__file__), "..", "simulation", "functions.py")
_spec = importlib.util.spec_from_file_location("simulation_legacy_functions", _legacy_path)
_legacy = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_legacy)

reparameterize_beta = _legacy.reparameterize_beta
simulate_mutation_freq_tree = _legacy.simulate_mutation_freq_tree


def _valid_isa_placements(tree, num_mutations):
    """
    Map each non-root node `x` that admits at least one valid ISA-duplicate parent
    to (forbidden_set, valid_parents). A node `x` is a valid choice when some node
    lies outside its strict exclusion set

        forbidden = {parent(x), x} | ancestors(x) | descendants(x)

    so the duplicate of mutation `x - 1` can attach to a clade with no ancestral
    relationship to `x`. Returns an empty dict iff the tree is a linear chain
    (then every node's forbidden set covers the whole tree).
    """
    placements = {}
    for x in range(1, num_mutations + 1):
        parent_x = next(tree.predecessors(x))
        forbidden = {parent_x, x} | nx.ancestors(tree, x) | nx.descendants(tree, x)
        valid_parents = [n for n in tree.nodes if n not in forbidden]
        if valid_parents:
            placements[x] = (forbidden, valid_parents)
    return placements


def simulate_mutation_freq_tree_isa(num_mutations, concentration, initial_mutation_freq=0.01,
                                    max_tree_attempts=1000, recurrent_mutation_freq=None):
    """
    Build a normal mutation tree, then introduce a single infinite-sites-assumption
    (ISA) violation by duplicating one mutation onto a disjoint part of the tree.

    A non-root node `x` (introducing mutation index `x - 1`) is chosen uniformly
    among the nodes that admit a valid duplicate parent. A NEW node carrying that
    SAME mutation is then attached under a parent drawn from the nodes that lie
    outside the lineage of `x` -- a parallel emergence event. The strict exclusion
    set is:

        forbidden = {parent(x), x} | ancestors(x) | descendants(x)

    so the duplicate's mutation arises in a clade with no ancestral relationship
    to `x` (and not as a child of the same parent, which would be indistinguishable
    from `x` itself).

    A linear-chain tree admits no valid placement (every node's forbidden set
    covers the whole tree); in that case a fresh tree is drawn and the process
    retried, up to `max_tree_attempts`. A merely unlucky `x` is NOT cause for a
    redraw -- a non-chain tree always has at least one valid `x`, so we simply
    pick among those.

    The duplicate node:
      * has node ID `num_mutations + 1` (the next free integer ID),
      * inherits its parent's frequency vector (length stays `num_mutations` -- we
        duplicate WHERE a mutation appears, we do not add a new mutation column),
        with the non-boundary inherited entries resampled exactly as in
        `simulate_mutation_freq_tree`,
      * carries a FRESH Beta(mode=initial_mutation_freq, concentration) draw for the
        duplicated mutation index (the parallel emergence).

    Parameters:
        num_mutations (int): Number of mutations in the base tree.
        concentration (float): Beta concentration used to build the tree.
        initial_mutation_freq (float): Mode of the Beta for newly emerging mutations.
        max_tree_attempts (int): Maximum number of trees to draw while searching
            for one that is not a linear chain.
        recurrent_mutation_freq (float or None): Heteroplasmy of the recurrent
            (duplicated) mutation at the duplicate node. If None (default), it is
            a fresh Beta(mode=initial_mutation_freq, concentration) draw, i.e. the
            recurrence is frequency-matched to the primary mutations. If a float,
            the duplicate-node frequency for the duplicated index is set to that
            FIXED, deterministic value -- used to place the parallel emergence at a
            controlled heteroplasmy relative to the NJ/UPGMA VAF filter (0.05) and
            the primary mutations (the VAF-asymmetry experiment). Cells attaching
            to the duplicate node still sample reads around this value.

    Returns:
        (tree, metadata):
            tree (networkx.DiGraph): the base tree plus the duplicate node/edge.
            metadata (dict): JSON-serialisable record of the ISA violation, with
                keys duplicate_node, original_node, new_parent,
                duplicated_mutation_idx, forbidden_parents, recurrent_mutation_freq.

    Raises:
        RuntimeError: if no non-chain tree is found within `max_tree_attempts`.
            For num_mutations >= 2 a non-chain tree is the common case, so this is
            effectively unreachable; num_mutations == 1 cannot host an ISA
            violation and will exhaust the attempts.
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

    # Inherit frequencies from new_parent and resample non-boundary entries,
    # skipping the duplicated index (set explicitly below). Under the strict
    # exclusion new_parent lies outside the subtree of x, so its frequency for
    # the duplicated mutation is 0 anyway; the explicit skip makes that intent
    # unambiguous and robust.
    new_node_freqs = tree.nodes[new_parent]['mutation_freq'].copy()
    for mut_idx, freq in enumerate(new_node_freqs):
        if mut_idx == duplicated_mutation_idx:
            continue
        if freq == 0 or freq == 1:
            continue
        alpha, beta = reparameterize_beta(mode=freq, concentration=concentration)
        new_node_freqs[mut_idx] = np.random.beta(alpha, beta)

    # Set the duplicated mutation's heteroplasmy at the duplicate node.
    if recurrent_mutation_freq is None:
        # Fresh draw -- a parallel emergence frequency-matched to the primaries,
        # analogous to the new-mutation draw in simulate_mutation_freq_tree.
        a, b = reparameterize_beta(mode=initial_mutation_freq, concentration=concentration)
        new_node_freqs[duplicated_mutation_idx] = np.random.beta(a, b)
    else:
        # Fixed, controlled recurrent heteroplasmy (deterministic node-level value)
        # for the VAF-asymmetry experiment. Cells attaching to the duplicate node
        # still sample reads around this value in simulate_read_counts_isa.
        new_node_freqs[duplicated_mutation_idx] = float(recurrent_mutation_freq)

    new_node_id = int(num_mutations + 1)
    tree.add_node(new_node_id, mutation_freq=new_node_freqs)
    tree.add_edge(new_parent, new_node_id)

    metadata = {
        "duplicate_node": new_node_id,
        "original_node": int(x),
        "new_parent": new_parent,
        "duplicated_mutation_idx": int(duplicated_mutation_idx),
        "forbidden_parents": sorted(int(n) for n in forbidden),
        "recurrent_mutation_freq": (
            None if recurrent_mutation_freq is None else float(recurrent_mutation_freq)
        ),
    }
    return tree, metadata


def simulate_read_counts_isa(mutation_tree, error_rate, num_reads, num_cells):
    """
    Legacy once-per-node read-count sampler, adapted for the ISA tree.

    Identical in behaviour to src/simulation/functions.py:simulate_read_counts --
    each cell picks an attachment node uniformly and inherits that node's
    heteroplasmy vector verbatim (no per-cell resampling) -- except that the
    mutation count is derived from the node frequency-list length rather than
    (n_nodes - 1). The ISA tree adds one extra (duplicate) node, so the legacy
    `n_mutations = n_nodes - 1` would over-count by one and raise an IndexError
    when indexing the length-`num_mutations` frequency lists. This is the sole
    reason the legacy function cannot be imported and reused as-is here.

    Returns:
        [read_counts, mutation_probabilities]
            read_counts: (num_cells, n_mutations, 4) int array of allele counts.
            mutation_probabilities: (num_cells, n_mutations) float array of the
                attachment-node heteroplasmy broadcast to each cell.
    """
    n_nodes = mutation_tree.number_of_nodes()
    # Derive mutation count from a node's frequency-list length (constant across
    # nodes), NOT n_nodes - 1: the ISA duplicate node makes those differ by one.
    n_mutations = len(mutation_tree.nodes[0]['mutation_freq'])

    read_counts = np.zeros((num_cells, n_mutations, 4), dtype=int)
    mutation_probabilities = np.zeros((num_cells, n_mutations), dtype=float)

    for cell in range(num_cells):

        # pick cell attachment node at random (includes the ISA duplicate node)
        attachment_node = np.random.randint(n_nodes)
        mutation_freqs_node = mutation_tree.nodes[attachment_node]['mutation_freq']
        mutation_probabilities[cell, ] = mutation_freqs_node

        for mutation_nr in range(n_mutations):

            # Draw frequency of mitochondrial mutation within cell (heteroplasmy)
            freq = mutation_freqs_node[mutation_nr]

            # Handle allele counts for no mutations (sequencing errors only)
            if freq == 0:
                allele_counts = np.random.multinomial(num_reads, [1 - error_rate, error_rate / 3, error_rate / 3, error_rate / 3])

            # Simulate allele counts given mutation frequency, accounting for sequencing error
            else:
                p0 = 1 - freq - error_rate  # Probability for reference allele
                p1 = freq                    # Probability for mutated allele

                if not (0 <= p0 <= 1):
                    raise RuntimeError(f"Invalid probability p0={p0}. Expected value between 0 and 1.")
                if not (0 <= p1 <= 1):
                    raise RuntimeError(f"Invalid probability p1={p1}. Expected value between 0 and 1.")

                p2 = p3 = error_rate / 2  # Probability for sequencing error

                allele_counts = np.random.multinomial(num_reads, [p0, p1, p2, p3])

            read_counts[cell, mutation_nr] = allele_counts

    return [read_counts, mutation_probabilities]
