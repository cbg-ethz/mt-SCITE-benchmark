"""Create mutation-probability matrices for the Ludwig TF1 clones over an
error-rate grid (Phase 3 of the mt-SCITE validation).

Reads the full-genome per-clone `*_ac.txt` tables produced by
`convert_ludwig_mgatk_to_mtscite.py` (16571 positions x 69 samples) and, for each
error rate, computes P(mutation | reads) per site/clone with
`compute_mutation_prob_matrix`, then applies the shared post-hoc filter
`filter_mutation_prob_matrix` (completeness -> fill prior -> cap 1.0 -> >=2-cell
signal -> proximity).

Two dataset-specific steps are applied up front (error-rate-independent), once:

  * Mix exclusion: the Gmix mixture controls (S0068_mix1, S0069_mix2) are
    mixtures of several clones, not lineage members, so their columns are dropped.

  * Germline filter (matched normal): the G000 bulk parents (S0001_bulk1,
    S0002_bulk2) are the ancestral population the clones were derived from. A site
    already fixed in them is germline/ancestral and carries no lineage signal, so
    positions with pooled non-reference VAF in the bulk parents >= a threshold
    (default 0.95) are removed before computing probabilities. The bulk parents
    are kept as columns by default (post-germline they are ~all-zero and anchor
    the tree root); pass --drop-bulk to exclude them too. The literal two-part
    criterion ("fixed in bulk AND invariant across the 65 subclones") is available
    via --require-subclone-invariant (equivalent to the matched-normal form on
    this dataset, where no site is fixed-in-bulk-but-variable-across-subclones).

Outputs, in the output dir:
    <rate>.csv            filtered probability matrix (rows=variants, cols=samples;
                          space-delimited, no header) -- the input cv expects.
    <rate>_pos.csv        genomic positions of the retained variants.
    <rate>_ref.csv        reference base of the retained variants.
    samples.csv           column order of every matrix (mix-excluded).
    germline_excluded.csv every germline-removed position + its bulk VAF.

Usage:
    cd /Users/soseidel/Projects/mitochondria/mt-SCITE-benchmark
    conda run -n phyloenv python src/analyse_data/ludwig/create_mutation_probs_ludwig.py \
        --error-rate-min 1e-4 --error-rate-max 0.5
"""

from __future__ import annotations

import argparse
import glob
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

# Resolve imports the same way export_filtered_variants.py does: maester dir
# first so `from functions import ...` binds to the maester filter, not any
# other module named `functions`.
REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(REPO_ROOT / "src" / "analyse_data" / "maester"))

from simulation.functions_mtscite import compute_mutation_prob_matrix  # noqa: E402
from functions import filter_mutation_prob_matrix  # noqa: E402

DEFAULT_INPUT_DIR = REPO_ROOT / "data" / "data_leifLudwig2019" / "mtscite_input"
DEFAULT_OUTPUT_DIR = (
    REPO_ROOT / "results" / "data_analysis" / "ludwig"
    / "mutation_prob_matrices_germline_filtered"
)
# Prior P(mutation) per site, matching the maester template's convention
# (~expected true variants / genome length). Weak relative to the high bulk
# coverage here; mainly used to fill any zero-read cells. Override with --prior-mut.
DEFAULT_PRIOR_MUT = 10.0 / 16600

BASES = ["A", "C", "G", "T"]
COUNT_COLS = ["#CHR", "POS"] + [f"Count_{b}" for b in BASES]


def load_inputs(input_dir):
    """Load every per-clone count table + reference.

    Returns (read_count_list, reference_series, genomic_positions, references_arr,
    samples). `samples` is the sorted sample order (S0001 ... S0069); each
    read-count table is row-aligned to `genomic_positions` / `reference_series`.
    """
    ac_files = sorted(glob.glob(os.path.join(input_dir, "*_ac.txt")))
    if not ac_files:
        raise FileNotFoundError(f"No *_ac.txt files in {input_dir}")

    samples = [os.path.basename(f)[: -len("_ac.txt")] for f in ac_files]

    read_count_list = []
    positions = None
    for f in ac_files:
        df = pd.read_csv(f, sep="\t")
        read_count_list.append(df[COUNT_COLS].copy())
        if positions is None:
            positions = df["POS"].to_numpy().astype(int)

    ref_df = pd.read_csv(os.path.join(input_dir, "reference.csv"))
    reference_series = pd.Series(ref_df["x"].to_numpy())
    references_arr = ref_df["x"].to_numpy()

    if len(reference_series) != len(positions):
        raise ValueError(
            f"reference length {len(reference_series)} != n positions {len(positions)}"
        )
    return read_count_list, reference_series, positions, references_arr, samples


def classify_samples(samples):
    """Split sample names into (bulk, mix, subclones) by the Ludwig naming pattern.

    Names look like S0001_bulk1_bulk_G000_BAN (bulk parent, gen G000),
    S0068_mix1_mix_Gmix_BAN (mixture control), S0003_A9_A9_G001_BAN (subclone).
    """
    bulk = [s for s in samples if "_bulk_" in s]
    mix = [s for s in samples if "_mix_" in s]
    subclones = [s for s in samples if s not in bulk and s not in mix]
    return bulk, mix, subclones


def _pooled_nonref_vaf(read_count_list, samples, reference_series, sample_subset):
    """Pooled non-reference VAF per position over `sample_subset` (depth-weighted)."""
    name_to_df = dict(zip(samples, read_count_list))
    cc = [f"Count_{b}" for b in BASES]
    pooled = sum(
        name_to_df[s][cc].to_numpy().astype(float) for s in sample_subset
    )  # n_pos x 4
    total = pooled.sum(axis=1)
    ref_idx = np.array(
        [BASES.index(b) if b in BASES else -1 for b in reference_series]
    )
    ref_count = np.full(len(total), np.nan)
    ok = ref_idx >= 0
    ref_count[ok] = pooled[np.arange(len(total))[ok], ref_idx[ok]]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(total > 0, (total - ref_count) / total, np.nan)


def compute_germline_mask(
    read_count_list, samples, reference_series, bulk_samples, threshold,
    subclone_samples=None, require_invariant=False, invariant_vaf=0.5,
):
    """Return (germline_mask, vaf_bulk) over positions.

    Germline := pooled non-reference VAF in the bulk parents >= threshold. If
    require_invariant, additionally require the site be 'present' (VAF >=
    invariant_vaf) in EVERY subclone -- the literal two-part criterion.
    """
    vaf_bulk = _pooled_nonref_vaf(
        read_count_list, samples, reference_series, bulk_samples
    )
    germline = np.nan_to_num(vaf_bulk, nan=0.0) >= threshold

    if require_invariant and subclone_samples:
        name_to_df = dict(zip(samples, read_count_list))
        cc = [f"Count_{b}" for b in BASES]
        ref_idx = np.array(
            [BASES.index(b) if b in BASES else -1 for b in reference_series]
        )
        min_sub_vaf = np.full(len(reference_series), np.inf)
        for s in subclone_samples:
            arr = name_to_df[s][cc].to_numpy().astype(float)
            total = arr.sum(axis=1)
            rc = np.full(len(total), np.nan)
            ok = ref_idx >= 0
            rc[ok] = arr[np.arange(len(total))[ok], ref_idx[ok]]
            with np.errstate(invalid="ignore", divide="ignore"):
                v = np.where(total > 0, (total - rc) / total, np.nan)
            min_sub_vaf = np.minimum(min_sub_vaf, np.nan_to_num(v, nan=0.0))
        germline = germline & (min_sub_vaf >= invariant_vaf)

    return germline, vaf_bulk


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", default=str(DEFAULT_INPUT_DIR))
    parser.add_argument("--output-dir", default=str(DEFAULT_OUTPUT_DIR))
    parser.add_argument("--prior-mut", type=float, default=DEFAULT_PRIOR_MUT)
    parser.add_argument("--n-error-rates", type=int, default=20)
    parser.add_argument("--error-rate-min", type=float, default=1e-4)
    parser.add_argument("--error-rate-max", type=float, default=0.5)
    parser.add_argument(
        "--germline-vaf-threshold", type=float, default=0.95,
        help="drop positions with pooled bulk-parent non-ref VAF >= this",
    )
    parser.add_argument(
        "--require-subclone-invariant", action="store_true",
        help="also require the site be present in EVERY subclone to call germline",
    )
    parser.add_argument(
        "--drop-bulk", action="store_true",
        help="exclude the bulk parents from the matrix columns (default: keep as root anchor)",
    )
    parser.add_argument(
        "--restrict-to-published", action="store_true",
        help="keep ONLY the variant positions the Ludwig paper selected "
             "(from the deposited allele-frequency file)",
    )
    parser.add_argument(
        "--published-allele-freq",
        default=str(REPO_ROOT / "data" / "data_leifLudwig2019" / "fig1-tf1-atac"
                    / "GSE115208_TF1_clones_ATAC_alleleFrequencies.csv"),
    )
    parser.add_argument(
        "--bulk-prob-threshold", type=float, default=None,
        help="per-error-rate germline filter: drop variants whose P(mutation) in the "
             "bulk parents is >= this (Joanna's P9855 flt_pmat approach; e.g. 0.9). "
             "Unlike --germline-vaf-threshold this catches depth-saturated low-VAF "
             "ancestral heteroplasmy. Off by default.",
    )
    parser.add_argument(
        "--keep-variants", default=None,
        help="CSV with a 'variant' (POS_ALT) column; restrict the matrix to EXACTLY "
             "these positions (e.g. the shared VAF-filtered set SCITE/MERLIN use, "
             "kept_variants.csv) so the variant set is identical across methods.",
    )
    parser.add_argument(
        "--keep-all-variants", action="store_true",
        help="disable mt-SCITE's intrinsic completeness/signal/proximity filtering "
             "(min_completeness=1.0, min_cells_with_mutation=0, min_distance=0) so "
             "every candidate variant is retained -- for the strict 'no filtering' "
             "baseline. NaN fill + 1.0-cap still applied.",
    )
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    error_rates = np.logspace(
        np.log10(args.error_rate_min),
        np.log10(args.error_rate_max),
        num=args.n_error_rates,
    ).astype(float)

    print(f"Loading per-clone count tables from {args.input_dir}")
    (read_count_list, reference_series, genomic_positions, references_arr,
     samples) = load_inputs(args.input_dir)

    bulk, mix, subclones = classify_samples(samples)
    print(f"  roles: {len(bulk)} bulk {bulk}, {len(mix)} mix {mix}, "
          f"{len(subclones)} subclones")
    if len(bulk) != 2 or len(mix) != 2:
        print("  WARNING: expected exactly 2 bulk + 2 mix samples")

    # --- germline mask from the bulk parents (error-rate-independent, once) ---
    germline_mask, vaf_bulk = compute_germline_mask(
        read_count_list, samples, reference_series, bulk,
        threshold=args.germline_vaf_threshold,
        subclone_samples=subclones,
        require_invariant=args.require_subclone_invariant,
    )
    keep_pos = ~germline_mask
    n_germline = int(germline_mask.sum())
    print(f"  germline filter (bulk VAF >= {args.germline_vaf_threshold}"
          f"{', invariant' if args.require_subclone_invariant else ''}): "
          f"removing {n_germline} positions, keeping {int(keep_pos.sum())}")

    # audit trail of removed germline positions
    pd.DataFrame({
        "pos": genomic_positions[germline_mask],
        "ref": references_arr[germline_mask],
        "vaf_bulk": vaf_bulk[germline_mask],
    }).to_csv(os.path.join(args.output_dir, "germline_excluded.csv"), index=False)

    # --- optional: restrict to the paper's curated variant positions ---
    if args.restrict_to_published:
        pub = pd.read_csv(args.published_allele_freq, index_col=0)
        pub_pos = {int(s.split("_")[0]) for s in pub.index}
        in_pub = np.array([p in pub_pos for p in genomic_positions])
        keep_pos = keep_pos & in_pub
        print(f"  restrict-to-published: {len(pub_pos)} published positions -> "
              f"{int(keep_pos.sum())} kept (after germline)")

    # --- optional: restrict to an explicit shared variant set (POS_ALT list) ---
    if args.keep_variants:
        kv = pd.read_csv(args.keep_variants)
        col = "variant" if "variant" in kv.columns else kv.columns[0]
        keep_set = {int(str(v).split("_")[0]) for v in kv[col]}
        in_keep = np.array([p in keep_set for p in genomic_positions])
        keep_pos = keep_pos & in_keep
        print(f"  keep-variants: restricting to {len(keep_set)} positions -> "
              f"{int(keep_pos.sum())} kept")

    # --- choose columns: drop mix, optionally drop bulk ---
    kept_samples = [
        s for s in samples
        if (s in subclones) or (s in bulk and not args.drop_bulk)
    ]
    name_to_df = dict(zip(samples, read_count_list))
    # restrict to non-germline positions AND chosen columns
    read_count_kept = [
        name_to_df[s][keep_pos].reset_index(drop=True) for s in kept_samples
    ]
    reference_kept = reference_series[keep_pos].reset_index(drop=True)
    positions_kept = genomic_positions[keep_pos]
    references_kept = references_arr[keep_pos]

    print(f"  matrix columns: {len(kept_samples)} samples "
          f"({len(subclones)} subclones + {0 if args.drop_bulk else len(bulk)} bulk), "
          f"{len(positions_kept)} candidate positions; prior_mut={args.prior_mut:.6g}")

    pd.DataFrame({"sample": kept_samples}).to_csv(
        os.path.join(args.output_dir, "samples.csv"), index=False
    )

    # column positions of the bulk parents (for the per-error-rate bulk-P(mut) filter)
    bulk_cols = [i for i, s in enumerate(kept_samples) if "_bulk_" in s]

    print(f"Error rates ({len(error_rates)}): {error_rates}")
    t0 = time.time()
    for idx, error_rate in enumerate(error_rates):
        t1 = time.time()
        mutation_prob_matrix = compute_mutation_prob_matrix(
            read_count_kept, reference_kept, error_rate,
            prior_mutation_prob=args.prior_mut,
        )
        mutation_prob_values = mutation_prob_matrix.iloc[:, 2:]  # drop #CHR, POS

        # --- per-error-rate germline filter on bulk P(mutation) (Joanna flt_pmat) ---
        pos_i, ref_i, n_bulkprob = positions_kept, references_kept, 0
        if args.bulk_prob_threshold is not None and bulk_cols:
            bulk_max = mutation_prob_values.iloc[:, bulk_cols].max(axis=1).to_numpy()
            keep = bulk_max < args.bulk_prob_threshold
            n_bulkprob = int((~keep).sum())
            mutation_prob_values = mutation_prob_values.loc[keep].reset_index(drop=True)
            pos_i = positions_kept[keep]
            ref_i = references_kept[keep]

        filt_kwargs = dict(
            min_completeness=1.0, min_cells_with_mutation=0, min_distance=0
        ) if args.keep_all_variants else {}
        filtered_values, filtered_positions, log = filter_mutation_prob_matrix(
            mutation_prob_values, pos_i, args.prior_mut,
            references=ref_i, **filt_kwargs,
        )

        stem = os.path.join(args.output_dir, f"{error_rate:.9f}")
        filtered_values.to_csv(f"{stem}.csv", sep=" ", index=False, header=False)
        pd.DataFrame({"pos": filtered_positions}).to_csv(
            f"{stem}_pos.csv", index=False
        )
        pd.DataFrame({"ref": log["filtered_references"]}).to_csv(
            f"{stem}_ref.csv", index=False
        )

        dt = time.time() - t1
        print(
            f"[{idx + 1}/{len(error_rates)}] e={error_rate:.9f}  "
            f"bulkP>={args.bulk_prob_threshold} dropped {n_bulkprob} -> "
            f"{log['n_input']} -> {log['n_after_completeness']} (complete) "
            f"-> {log['n_after_signal']} (signal) "
            f"-> {log['n_after_proximity']} (proximity)  "
            f"[filled {log['n_nan_filled']} NaN, capped {log['n_ones_capped']} ones, {dt:.1f}s]"
        )

    elapsed = time.time() - t0
    print(f"\nDone: {len(error_rates)} matrices in {elapsed:.1f}s -> {args.output_dir}")


if __name__ == "__main__":
    main()
