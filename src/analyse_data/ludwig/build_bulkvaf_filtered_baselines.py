"""Build bulk-VAF germline-filtered SCITE and MERLIN inputs for the Ludwig
published-44 variant set.

SCITE and MERLIN both assume infinite sites, but neither filters germline/ancestral
variants itself. We remove variants present at > --vaf-threshold VAF in EITHER bulk
sample (the two G000 founders), which carry no within-tree lineage information and
violate the perfect-phylogeny / infinite-sites assumption. This is the VAF-based
analog of mt-SCITE's bulk P(mutation) > 0.9 filter.

For each threshold this writes, into <out>/:
  - scite_input.txt        (mutations x cells, VAF>0.05 presence/absence)   [SCITE]
  - read_counts.npy        (cells x mutations x 4, ch0=ref)                  [NJ/UPGMA]
  - merlin_variant_matrix.csv, merlin_total_matrix.csv                       [MERLIN]
  - cell_to_sample.csv, kept_variants.csv, dropped_variants.csv

It records the dropped variants (with their per-bulk VAF) so the filter is fully
reproducible from committed code.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/build_bulkvaf_filtered_baselines.py \
        --vaf-threshold 0.05 \
        --output-dir results/data_analysis/ludwig/baselines_published42_bulkvaf5
    conda run -n merlin-env python src/analyse_data/ludwig/build_bulkvaf_filtered_baselines.py \
        --vaf-threshold 0.01 \
        --output-dir results/data_analysis/ludwig/baselines_published38_bulkvaf1
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convert_ludwig_mgatk_to_mtscite as conv

BASES = ["A", "C", "G", "T"]
VAF_PRESENT = 0.05   # binarisation threshold for SCITE presence/absence


def is_bulk(sample):
    return sample.split("_")[2] == "bulk"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file",
                    default=os.path.join(conv.REPO_ROOT, "results", "data_analysis",
                                         "ludwig", "mutation_prob_matrices_published44",
                                         "samples.csv"))
    ap.add_argument("--vaf-threshold", type=float, required=True,
                    help="drop variants with max bulk VAF strictly greater than this "
                         "(e.g. 0.05 or 0.01)")
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    cell_names = [f"cell{i + 1}" for i in range(len(samples))]
    bulk_idx = [i for i, s in enumerate(samples) if is_bulk(s)]

    tables, reference, _all, _ = conv.build_count_tables()
    idx = {s: t.set_index("POS") for s, t in tables.items()}
    published = list(conv.load_published_allele_freq().index)   # 'POS_ALT'

    # --- read counts (cells x variants x 4), channel 0 = reference allele ---
    n_cells, n_var = len(samples), len(published)
    rc = np.zeros((n_cells, n_var, 4), dtype=int)
    alt_count = np.zeros((n_cells, n_var), dtype=int)
    depth = np.zeros((n_cells, n_var), dtype=int)
    for j, var in enumerate(published):
        pos_s, alt = var.rsplit("_", 1)
        pos, alt = int(pos_s), alt.upper()
        refb = reference.get(pos)
        others = [b for b in BASES if b != refb]
        for i, s in enumerate(samples):
            row = idx[s].loc[pos]
            rc[i, j, 0] = int(row[f"Count_{refb}"])
            for k, b in enumerate(others):
                rc[i, j, 1 + k] = int(row[f"Count_{b}"])
            alt_count[i, j] = int(row[f"Count_{alt}"])
            depth[i, j] = int(row["Good_depth"])

    # --- bulk VAF per variant, identify germline drops ---
    # VAF = non-reference fraction (sum of all non-ref alleles / total depth),
    # consistent with the SCITE/NJ presence call below; this is what defines the
    # approved 5% (drop 2) and 1% (drop 6) filtered sets.
    nonref_all = rc[:, :, 1:].sum(axis=2)
    total_all = rc.sum(axis=2)
    with np.errstate(divide="ignore", invalid="ignore"):
        vaf_all = np.where(total_all > 0, nonref_all / total_all, 0.0)
    bulk_vaf = vaf_all[bulk_idx, :]                      # (n_bulk, n_var)
    max_bulk = bulk_vaf.max(axis=0)
    drop = max_bulk > args.vaf_threshold
    keep_j = np.where(~drop)[0]
    kept = [published[j] for j in keep_j]

    dropped = pd.DataFrame({
        "variant": [published[j] for j in np.where(drop)[0]],
        **{f"bulk{b+1}_vaf": bulk_vaf[b, drop] for b in range(len(bulk_idx))},
        "max_bulk_vaf": max_bulk[drop],
    }).sort_values("max_bulk_vaf", ascending=False)
    dropped.to_csv(os.path.join(args.output_dir, "dropped_variants.csv"), index=False)
    pd.DataFrame({"variant": kept}).to_csv(
        os.path.join(args.output_dir, "kept_variants.csv"), index=False)

    # --- SCITE / NJ-UPGMA inputs (kept variants only) ---
    rc_k = rc[:, keep_j, :]
    np.save(os.path.join(args.output_dir, "read_counts.npy"), rc_k)
    nonref = rc_k[:, :, 1:].sum(axis=2)
    total = rc_k.sum(axis=2)
    with np.errstate(divide="ignore", invalid="ignore"):
        vaf = np.where(total > 0, nonref / total, 0.0)
    presence = (vaf > VAF_PRESENT).astype(int).T          # (muts, cells)
    np.savetxt(os.path.join(args.output_dir, "scite_input.txt"),
               presence, delimiter=" ", fmt="%d")

    # --- MERLIN inputs (variant + total counts, kept variants only) ---
    variant = pd.DataFrame(alt_count[:, keep_j].T, index=kept, columns=cell_names)
    totalm = pd.DataFrame(depth[:, keep_j].T, index=kept, columns=cell_names)
    variant.to_csv(os.path.join(args.output_dir, "merlin_variant_matrix.csv"))
    totalm.to_csv(os.path.join(args.output_dir, "merlin_total_matrix.csv"))

    pd.DataFrame({"cell": cell_names, "sample": samples}).to_csv(
        os.path.join(args.output_dir, "cell_to_sample.csv"), index=False)

    print(f"bulk samples: {[samples[i] for i in bulk_idx]}")
    print(f"threshold: max bulk VAF > {args.vaf_threshold}  ->  "
          f"dropped {int(drop.sum())} of {n_var}, kept {len(kept)}")
    print("dropped variants:")
    print(dropped.to_string(index=False))
    print(f"\nwrote SCITE/NJ/UPGMA + MERLIN inputs to {args.output_dir}")


if __name__ == "__main__":
    main()
