import numpy as np
import pandas as pd
import sys
sys.path.insert(0, "src/analyse_data/maester")
from functions import filter_mutation_prob_matrix


def make_toy_matrix():
    """
    10 sites x 20 cells, designed so each filter removes exactly 2 sites:

    Sites 0-1: 80% NaN            -> removed by filter 1 (completeness)
    Sites 2-3: 10% NaN, low prob  -> kept by filter 1, NaN filled with prior
    Sites 4-5: no NaN, P<0.9      -> removed by filter 2 (signal)
    Sites 6-7: no NaN, P>0.9 in 3 cells -> kept by filter 2
    Sites 8-9: same as 6-7, but positions 1000 & 1002 -> removed by filter 3 (proximity)
    """
    n_sites = 10
    n_cells = 20
    prior = 10.0 / 16600

    mat = np.full((n_sites, n_cells), 0.01)  # baseline: low probability

    # Sites 0-1: 80% NaN (16 out of 20 cells)
    mat[0, 4:] = np.nan
    mat[1, 4:] = np.nan

    # Sites 2-3: 10% NaN (2 out of 20 cells), low prob otherwise
    mat[2, 18:] = np.nan
    mat[3, 18:] = np.nan

    # Sites 4-5: no NaN, but P(mutation) never exceeds 0.9
    mat[4, :] = 0.3
    mat[5, :] = 0.5

    # Sites 6-7: P(mutation) > 0.9 in 3 cells
    mat[6, :3] = 0.95
    mat[7, :3] = 0.95

    # Sites 8-9: P(mutation) > 0.9 in 3 cells, but positions are within 4 bp
    mat[8, :3] = 0.95
    mat[9, :3] = 0.95

    df = pd.DataFrame(mat)
    positions = np.array([100, 200, 300, 400, 500, 600, 700, 800, 1000, 1002])

    return df, positions, prior


# ---------------------------------------------------------------------------
# Integration test: full pipeline
# ---------------------------------------------------------------------------

def test_all_filters_integration():
    """All three filters work together, each removing exactly 2 sites."""
    df, positions, prior = make_toy_matrix()

    filtered, filtered_pos, log = filter_mutation_prob_matrix(df, positions, prior)

    assert log["n_input"] == 10
    assert log["n_after_completeness"] == 8
    assert log["n_after_signal"] == 4
    assert log["n_after_proximity"] == 2

    assert list(filtered_pos) == [700, 800]
    assert not filtered.isna().any().any()


# ---------------------------------------------------------------------------
# Filter 1: completeness (drop sites with >50% NaN)
# ---------------------------------------------------------------------------

def test_completeness_drops_high_nan_sites():
    """Sites with >50% NaN are dropped; sites with <=50% NaN are kept."""
    mat = np.full((3, 10), 0.95)  # high prob so filter 2 is not confounding
    mat[0, 2:] = np.nan   # 80% NaN -> dropped
    mat[1, 6:] = np.nan   # 40% NaN -> kept
    # mat[2] has no NaN   -> kept
    df = pd.DataFrame(mat)
    positions = np.array([100, 200, 300])

    _, filtered_pos, log = filter_mutation_prob_matrix(
        df, positions, 0.001, min_distance=0
    )
    assert log["n_after_completeness"] == 2
    assert list(filtered_pos) == [200, 300]


def test_nan_filled_with_prior():
    """After the completeness filter, remaining NaN are replaced by the prior."""
    prior = 10.0 / 16600
    mat = np.full((2, 10), 0.95)
    mat[0, 8:] = np.nan  # 20% NaN -> kept, 2 cells filled
    mat[1, 9] = np.nan   # 10% NaN -> kept, 1 cell filled
    df = pd.DataFrame(mat)
    positions = np.array([100, 200])

    filtered, _, log = filter_mutation_prob_matrix(
        df, positions, prior,
        min_cells_with_mutation=0, min_distance=0
    )
    assert log["n_nan_filled"] == 3
    assert filtered.iloc[0, 8] == prior
    assert filtered.iloc[0, 9] == prior
    assert filtered.iloc[1, 9] == prior
    # Non-NaN values unchanged
    assert filtered.iloc[0, 0] == 0.95


# ---------------------------------------------------------------------------
# Filter 2: signal (require P(mutation) > threshold in >= N cells)
# ---------------------------------------------------------------------------

def test_signal_filter_boundary():
    """Exactly 2 cells above threshold: kept. Exactly 1: dropped."""
    mat = np.full((3, 10), 0.01)
    mat[0, :2] = 0.95  # 2 cells > 0.9 -> kept (at boundary)
    mat[1, :1] = 0.95  # 1 cell  > 0.9 -> dropped (below boundary)
    mat[2, :5] = 0.95  # 5 cells > 0.9 -> kept
    df = pd.DataFrame(mat)
    positions = np.array([100, 200, 300])

    filtered, filtered_pos, log = filter_mutation_prob_matrix(
        df, positions, 0.001, min_distance=0
    )
    assert log["n_after_signal"] == 2
    assert list(filtered_pos) == [100, 300]


def test_signal_filter_no_cell_above_threshold():
    """All probabilities below threshold: everything removed."""
    mat = np.full((4, 10), 0.5)
    df = pd.DataFrame(mat)
    positions = np.array([100, 200, 300, 400])

    _, _, log = filter_mutation_prob_matrix(df, positions, 0.001, min_distance=0)
    assert log["n_after_signal"] == 0


# ---------------------------------------------------------------------------
# Filter 3: proximity (remove positions within min_distance bp)
# ---------------------------------------------------------------------------

def test_proximity_pair_removed():
    """Two sites within 4 bp: both removed. Isolated site: kept."""
    mat = np.full((3, 10), 0.95)
    df = pd.DataFrame(mat)
    positions = np.array([100, 102, 500])

    filtered, filtered_pos, log = filter_mutation_prob_matrix(df, positions, 0.001)

    assert log["n_after_signal"] == 3
    assert log["n_after_proximity"] == 1
    assert list(filtered_pos) == [500]


def test_proximity_three_in_a_row():
    """Three sites within 4 bp of each other: all three removed."""
    mat = np.full((4, 10), 0.95)
    df = pd.DataFrame(mat)
    positions = np.array([100, 102, 104, 500])

    _, filtered_pos, log = filter_mutation_prob_matrix(df, positions, 0.001)

    assert log["n_after_proximity"] == 1
    assert list(filtered_pos) == [500]


def test_proximity_two_separate_clusters():
    """Two independent clusters and one isolated site."""
    mat = np.full((5, 10), 0.95)
    df = pd.DataFrame(mat)
    # Cluster 1: 100, 103  |  Isolated: 500  |  Cluster 2: 900, 901
    positions = np.array([100, 103, 500, 900, 901])

    _, filtered_pos, log = filter_mutation_prob_matrix(df, positions, 0.001)

    assert log["n_after_proximity"] == 1
    assert list(filtered_pos) == [500]


# ---------------------------------------------------------------------------
# Cap 1.0 -> 0.99999
# ---------------------------------------------------------------------------

def test_ones_capped_to_099999():
    """Exact 1.0 values are replaced with 0.99999 to avoid log(0) in mt-SCITE."""
    mat = np.array([[1.0, 0.95, 1.0, 0.8],
                    [0.5, 1.0,  0.3, 0.2]])
    df = pd.DataFrame(mat)
    positions = np.array([100, 200])

    filtered, _, log = filter_mutation_prob_matrix(
        df, positions, 0.001,
        min_cells_with_mutation=0, min_distance=0
    )
    assert log["n_ones_capped"] == 3
    assert (filtered.values != 1.0).all(), "No exact 1.0 should remain"
    # The capped values should be 0.99999
    assert filtered.iloc[0, 0] == 0.99999
    assert filtered.iloc[0, 2] == 0.99999
    assert filtered.iloc[1, 1] == 0.99999
    # Non-1.0 values unchanged
    assert filtered.iloc[0, 1] == 0.95
    assert filtered.iloc[1, 0] == 0.5


# ---------------------------------------------------------------------------
# Edge cases
# ---------------------------------------------------------------------------

def test_no_variants_survive():
    """All sites have 100% NaN -> completeness filter removes everything."""
    df = pd.DataFrame(np.full((5, 10), np.nan))
    positions = np.array([100, 200, 300, 400, 500])
    filtered, filtered_pos, log = filter_mutation_prob_matrix(df, positions, 0.001)

    assert log["n_after_completeness"] == 0
    assert log["n_nan_filled"] == 0
    assert log["n_after_signal"] == 0
    assert log["n_after_proximity"] == 0
    assert len(filtered_pos) == 0
    assert filtered.shape[0] == 0


def test_empty_input():
    """Zero-row input produces empty output."""
    df = pd.DataFrame(np.empty((0, 10)))
    positions = np.array([])
    filtered, filtered_pos, log = filter_mutation_prob_matrix(df, positions, 0.001)

    assert log["n_input"] == 0
    assert log["n_after_proximity"] == 0
    assert filtered.shape[0] == 0


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

ALL_TESTS = [
    test_all_filters_integration,
    test_completeness_drops_high_nan_sites,
    test_nan_filled_with_prior,
    test_ones_capped_to_099999,
    test_signal_filter_boundary,
    test_signal_filter_no_cell_above_threshold,
    test_proximity_pair_removed,
    test_proximity_three_in_a_row,
    test_proximity_two_separate_clusters,
    test_no_variants_survive,
    test_empty_input,
]

if __name__ == "__main__":
    for test in ALL_TESTS:
        test()
        print(f"{test.__name__} PASSED")
    print(f"\nAll {len(ALL_TESTS)} tests passed!")
