"""Build MERLIN input (total + variant read-count matrices) for the Ludwig
published-44 variant set.

MERLIN wants two CSVs (mutations x cells, index = mutation, header = cell1..cellN,
integer counts): total read counts and variant (alt) read counts. We take the 44
paper-selected variants (POS_ALT) and, per clone, read the ALT-allele count and the
coverage from the mgatk-derived per-clone tables. Cells are written in the SAME
order as the matrix `samples.csv` (named cell1..cell67) so the resulting MERLIN
cell tree aligns with the pedigree ground truth for the cell-cell RMSE.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/build_merlin_input_published44.py \
        --samples-file results/data_analysis/ludwig/mutation_prob_matrices_published44/samples.csv \
        --output-dir results/data_analysis/ludwig/merlin_published44
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convert_ludwig_mgatk_to_mtscite as conv


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file", required=True)
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--allele-freq", default=conv.DEFAULT_ALLELE_FREQ)
    ap.add_argument("--keep-variants", default=None,
                    help="CSV with a 'variant' (POS_ALT) column; restrict to this pool "
                         "BEFORE any --n-random subsampling (e.g. the VAF-filtered set)")
    ap.add_argument("--n-random", type=int, default=None,
                    help="randomly subsample this many of the (pool of) variants")
    ap.add_argument("--seed", type=int, default=42,
                    help="RNG seed for the random subset (reproducible)")
    args = ap.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    cell_names = [f"cell{i + 1}" for i in range(len(samples))]

    # per-clone count tables (POS-indexed) + the 44 published variants (POS_ALT)
    tables, reference, all_samples, _ = conv.build_count_tables()
    idx = {s: t.set_index("POS") for s, t in tables.items()}
    published = list(conv.load_published_allele_freq(args.allele_freq).index)  # 'POS_ALT'

    if args.keep_variants:                              # restrict to a pool first
        keep = set(pd.read_csv(args.keep_variants)["variant"])
        published = [v for v in published if v in keep]
        print(f"keep-variants: restricted to pool of {len(published)} variants")

    if args.n_random is not None and args.n_random < len(published):
        rng = np.random.RandomState(args.seed)
        chosen = sorted(rng.choice(len(published), size=args.n_random, replace=False))
        published = [published[i] for i in chosen]
        print(f"random subset: {len(published)} of variants (seed {args.seed})")
        pd.DataFrame({"variant": published}).to_csv(
            os.path.join(args.output_dir, "random_subset_variants.csv"), index=False
        )

    variant = pd.DataFrame(index=published, columns=cell_names, dtype=int)
    total = pd.DataFrame(index=published, columns=cell_names, dtype=int)
    for var in published:
        pos_s, alt = var.rsplit("_", 1)
        pos, alt = int(pos_s), alt.upper()
        for s, cell in zip(samples, cell_names):
            row = idx[s].loc[pos]
            variant.at[var, cell] = int(row[f"Count_{alt}"])
            total.at[var, cell] = int(row["Good_depth"])

    vfile = os.path.join(args.output_dir, "merlin_variant_matrix.csv")
    tfile = os.path.join(args.output_dir, "merlin_total_matrix.csv")
    variant.to_csv(vfile)
    total.to_csv(tfile)
    # record the cell-name -> sample mapping for downstream alignment
    pd.DataFrame({"cell": cell_names, "sample": samples}).to_csv(
        os.path.join(args.output_dir, "cell_to_sample.csv"), index=False
    )
    print(f"{len(published)} variants x {len(samples)} cells")
    print(f"  wrote {vfile}\n  wrote {tfile}")
    # quick VAF sanity: fraction of (variant,cell) calls above MERLIN's 0.05 vaf threshold
    vaf = variant.values / np.maximum(total.values, 1)
    print(f"  calls with VAF>=0.05 (MERLIN 'present'): "
          f"{(vaf >= 0.05).sum()}/{vaf.size} ({100*(vaf>=0.05).mean():.1f}%)")


if __name__ == "__main__":
    main()
