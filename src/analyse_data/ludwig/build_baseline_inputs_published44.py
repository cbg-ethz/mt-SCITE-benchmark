"""Build NJ/UPGMA and SCITE inputs for the Ludwig published-44 variant set.

- read_counts.npy: (cells, mutations, 4) tensor with channel 0 = REFERENCE-allele
  count and channels 1-3 = the three non-reference base counts. This matches the
  layout `src/baselines/run_nj.py` / `run_upgma.py` assume (variant reads =
  channels 1:), so VAF = non-reference fraction, binarised at >0.05.
- scite_input.txt: (mutations x cells) binary presence/absence matrix, same
  VAF>0.05 call, space-delimited ints (SCITE input format).

Cell order = the matrix `samples.csv` order (so cell{i+1} aligns with the pedigree
ground truth).

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/build_baseline_inputs_published44.py \
        --output-dir results/data_analysis/ludwig/baselines_published44
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convert_ludwig_mgatk_to_mtscite as conv

BASES = ["A", "C", "G", "T"]
VAF_THRESHOLD = 0.05


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples-file",
                    default=os.path.join(conv.REPO_ROOT, "results", "data_analysis",
                                         "ludwig", "mutation_prob_matrices_published44",
                                         "samples.csv"))
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    samples = pd.read_csv(args.samples_file)["sample"].tolist()
    tables, reference, _all, _ = conv.build_count_tables()
    idx = {s: t.set_index("POS") for s, t in tables.items()}
    published = list(conv.load_published_allele_freq().index)  # POS_ALT

    n_cells, n_mut = len(samples), len(published)
    rc = np.zeros((n_cells, n_mut, 4), dtype=int)
    for j, var in enumerate(published):
        pos = int(var.rsplit("_", 1)[0])
        refb = reference.get(pos)
        others = [b for b in BASES if b != refb]
        for i, s in enumerate(samples):
            row = idx[s].loc[pos]
            rc[i, j, 0] = int(row[f"Count_{refb}"])           # channel 0 = reference
            for k, b in enumerate(others):
                rc[i, j, 1 + k] = int(row[f"Count_{b}"])       # channels 1-3 = non-ref

    npy_path = os.path.join(args.output_dir, "read_counts.npy")
    np.save(npy_path, rc)

    # presence/absence (mutations x cells), VAF = non-ref / total > 0.05
    nonref = rc[:, :, 1:].sum(axis=2)            # (cells, muts)
    total = rc.sum(axis=2)
    with np.errstate(divide="ignore", invalid="ignore"):
        vaf = np.where(total > 0, nonref / total, 0.0)
    presence = (vaf > VAF_THRESHOLD).astype(int).T   # (muts, cells)
    scite_path = os.path.join(args.output_dir, "scite_input.txt")
    np.savetxt(scite_path, presence, delimiter=" ", fmt="%d")

    pd.DataFrame({"cell": [f"cell{i+1}" for i in range(n_cells)],
                  "sample": samples}).to_csv(
        os.path.join(args.output_dir, "cell_to_sample.csv"), index=False)

    print(f"{n_cells} cells x {n_mut} variants")
    print(f"  read_counts.npy {rc.shape} -> {npy_path}")
    print(f"  scite_input.txt {presence.shape} (mut x cell) -> {scite_path}")
    print(f"  present calls (VAF>{VAF_THRESHOLD}): {presence.sum()}/{presence.size} "
          f"({100*presence.mean():.1f}%)")


if __name__ == "__main__":
    main()
