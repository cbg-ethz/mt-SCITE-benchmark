"""Convert the Ludwig et al. 2019 TF1-clone mgatk output into mt-SCITE input.

The bulk-clone mtDNA counts (shared by Caleb Lareau) come in mgatk's sparse
long format: for each base A/C/G/T (and for coverage) one gzipped CSV with rows
``position, sample, value[, mean_quality]`` listing only nonzero entries.

mt-SCITE's ``compute_mutation_prob_matrix`` (software/mt-SCITE/scripts/functions.py)
instead expects, per cell, a *wide* tab-delimited table with columns
``#CHR, POS, Count_A, Count_C, Count_G, Count_T, Good_depth`` covering the same
genomic positions, in the same order, for every cell -- exactly the layout of the
P9855 ``*_ac.txt`` files in software/mt-SCITE/data/P9855_and_bulk_ac/.

This module pivots the sparse mgatk tables into one wide ``{sample}_ac.txt`` per
clone (filling absent entries with 0), writes a matching ``reference.csv``, and
validates the result by reconstructing the alternate-allele frequencies at the 44
published variant positions and comparing them to the deposited
``GSE115208_TF1_clones_ATAC_alleleFrequencies.csv``.

The loader functions are importable so the companion marimo notebook
(``marimo-inspect-ludwig-conversion.py``) can display the *actual* conversion
logic rather than a reimplementation.
"""

import argparse
import os

import numpy as np
import pandas as pd

# --- repo-relative default paths -------------------------------------------
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))

DEFAULT_CALEB_DIR = os.path.join(
    REPO_ROOT, "data", "data_leifLudwig2019", "shared_by_caleb"
)
DEFAULT_ALLELE_FREQ = os.path.join(
    REPO_ROOT,
    "data",
    "data_leifLudwig2019",
    "fig1-tf1-atac",
    "GSE115208_TF1_clones_ATAC_alleleFrequencies.csv",
)
DEFAULT_OUT_DIR = os.path.join(
    REPO_ROOT, "data", "data_leifLudwig2019", "mtscite_input"
)

BASES = ["A", "C", "G", "T"]
CHROM = "chrM"


# --- loaders ----------------------------------------------------------------
def load_reference(caleb_dir=DEFAULT_CALEB_DIR):
    """Return the reference base per position as a Series indexed by POS (1-based).

    chrM_refAllele.txt has two tab-separated columns: position, reference base.
    The position index defines the full genomic axis every output table shares.
    """
    path = os.path.join(caleb_dir, "chrM_refAllele.txt")
    ref = pd.read_csv(path, sep="\t", header=None, names=["POS", "ref"])
    ref = ref.set_index("POS")["ref"].str.upper()
    return ref


def load_long_matrix(path, value_name):
    """Pivot one sparse mgatk long file into a (position x sample) DataFrame.

    The base files have columns ``pos, sample, count, mean_quality``; the coverage
    file has ``pos, sample, coverage`` (no quality column). We only need the value
    column. Returns counts as-is (NOT yet reindexed to the full position/sample
    axes -- callers do that so every base shares one common axis).
    """
    # usecols by position keeps this robust to the extra quality column.
    df = pd.read_csv(
        path, header=None, usecols=[0, 1, 2], names=["POS", "sample", value_name]
    )
    wide = df.pivot(index="POS", columns="sample", values=value_name)
    return wide


def build_count_tables(caleb_dir=DEFAULT_CALEB_DIR):
    """Assemble per-clone wide count tables from the mgatk output.

    Returns
    -------
    tables : dict[str, pd.DataFrame]
        sample name -> DataFrame with columns
        ``#CHR, POS, Count_A, Count_C, Count_G, Count_T, Good_depth``,
        one row per position in 1..N order.
    reference : pd.Series
        reference base indexed by POS.
    samples : list[str]
        sorted sample names (S0001... numeric order).
    diagnostics : dict
        bookkeeping used by the notebook / validation (fill fractions etc.).
    """
    reference = load_reference(caleb_dir)
    positions = reference.index  # full 1..N axis

    # Pivot each base + coverage into (position x sample).
    base_wide = {
        b: load_long_matrix(
            os.path.join(caleb_dir, f"atac_TF1.{b}.txt.gz"), f"Count_{b}"
        )
        for b in BASES
    }
    cov_wide = load_long_matrix(
        os.path.join(caleb_dir, "atac_TF1.coverage.txt.gz"), "Good_depth"
    )

    # Common, ordered sample axis (S0001 first ... S0069 last).
    samples = sorted(cov_wide.columns)

    # Reindex every matrix onto the shared (position x sample) axes; sparse files
    # omit zero entries, so missing (pos, sample) -> 0.
    def conform(wide):
        return (
            wide.reindex(index=positions, columns=samples)
            .fillna(0)
            .astype(int)
        )

    base_wide = {b: conform(w) for b, w in base_wide.items()}
    cov_wide = conform(cov_wide)

    diagnostics = {
        "n_positions": int(len(positions)),
        "n_samples": int(len(samples)),
        # fraction of (pos, sample) cells that were absent (i.e. zero-filled) in
        # the coverage matrix -- a measure of how sparse the data is.
        "coverage_zero_fraction": float(
            (cov_wide.values == 0).mean()
        ),
    }

    tables = {}
    for s in samples:
        tbl = pd.DataFrame(
            {
                "#CHR": CHROM,
                "POS": positions,
                "Count_A": base_wide["A"][s].values,
                "Count_C": base_wide["C"][s].values,
                "Count_G": base_wide["G"][s].values,
                "Count_T": base_wide["T"][s].values,
                "Good_depth": cov_wide[s].values,
            }
        )
        tables[s] = tbl

    return tables, reference, samples, diagnostics


# --- writing ----------------------------------------------------------------
def write_mtscite_inputs(tables, reference, out_dir=DEFAULT_OUT_DIR):
    """Write one tab-delimited ``{sample}_ac.txt`` per clone, plus reference.csv."""
    os.makedirs(out_dir, exist_ok=True)
    for sample, tbl in tables.items():
        tbl.to_csv(
            os.path.join(out_dir, f"{sample}_ac.txt"), sep="\t", index=False
        )
    # reference.csv: single column 'x' aligned to POS order (matches the P9855
    # reference convention used by the existing pipeline).
    pd.DataFrame({"x": reference.values}).to_csv(
        os.path.join(out_dir, "reference.csv"), index=False
    )
    return out_dir


# --- validation -------------------------------------------------------------
def _short_to_full(samples):
    """Map the short clone id (S0001) to the full mgatk sample name."""
    return {s.split("_")[0]: s for s in samples}


def load_published_allele_freq(path=DEFAULT_ALLELE_FREQ):
    """Load the deposited allele-frequency matrix (44 variants x 69 clones).

    Index rows are ``POS_ALT`` (e.g. ``824_A``); columns are short ids S0001...
    """
    return pd.read_csv(path, index_col=0)


def validate_against_allele_freq(
    tables, samples, allele_freq_path=DEFAULT_ALLELE_FREQ
):
    """Reconstruct ALT frequency = Count_ALT / Good_depth at each published variant
    and compare to the deposited allele frequencies.

    Returns a tidy DataFrame with one row per (variant, clone): the published and
    reconstructed frequencies and their difference. The companion notebook plots
    these; a small max-abs-difference / high correlation confirms the reshape and
    reference orientation are correct.
    """
    published = load_published_allele_freq(allele_freq_path)
    short_to_full = _short_to_full(samples)

    # Index every per-sample table by POS once for fast lookup.
    indexed = {s: t.set_index("POS") for s, t in tables.items()}

    records = []
    for variant in published.index:
        pos_str, alt = variant.rsplit("_", 1)
        pos = int(pos_str)
        alt = alt.upper()
        count_col = f"Count_{alt}"
        for short_id in published.columns:
            full = short_to_full.get(short_id)
            if full is None or pos not in indexed[full].index:
                continue
            row = indexed[full].loc[pos]
            depth = row["Good_depth"]
            recon = (row[count_col] / depth) if depth > 0 else np.nan
            records.append(
                {
                    "variant": variant,
                    "pos": pos,
                    "alt": alt,
                    "clone": short_id,
                    "published_freq": float(published.at[variant, short_id]),
                    "reconstructed_freq": recon,
                    "depth": int(depth),
                }
            )

    val = pd.DataFrame.from_records(records)
    val["abs_diff"] = (val["published_freq"] - val["reconstructed_freq"]).abs()
    return val


def summarize_validation(val):
    """Return headline agreement statistics for the validation table."""
    paired = val.dropna(subset=["reconstructed_freq"])
    corr = paired["published_freq"].corr(paired["reconstructed_freq"])
    return {
        "n_compared": int(len(paired)),
        "pearson_r": float(corr),
        "max_abs_diff": float(paired["abs_diff"].max()),
        "mean_abs_diff": float(paired["abs_diff"].mean()),
        "median_abs_diff": float(paired["abs_diff"].median()),
    }


# --- CLI --------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--caleb-dir", default=DEFAULT_CALEB_DIR)
    parser.add_argument("--allele-freq", default=DEFAULT_ALLELE_FREQ)
    parser.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    print(f"Reading mgatk output from {args.caleb_dir}")
    tables, reference, samples, diag = build_count_tables(args.caleb_dir)
    print(
        f"  {diag['n_samples']} clones x {diag['n_positions']} positions; "
        f"coverage zero-fill fraction = {diag['coverage_zero_fraction']:.3f}"
    )

    out_dir = write_mtscite_inputs(tables, reference, args.out_dir)
    print(f"Wrote {len(samples)} *_ac.txt files + reference.csv to {out_dir}")

    val = validate_against_allele_freq(tables, samples, args.allele_freq)
    stats = summarize_validation(val)
    val_path = os.path.join(out_dir, "validation_allele_freq.csv")
    val.to_csv(val_path, index=False)
    print("Validation vs deposited allele frequencies:")
    for k, v in stats.items():
        print(f"  {k}: {v}")
    print(f"  wrote per-variant comparison to {val_path}")


if __name__ == "__main__":
    main()
