"""Write the canonical Ludwig sample order used by the whole comparison.

The 67 cells are the 69 mgatk samples minus the two 'mix' controls, in
ALPHANUMERICAL order of their sample names (the S0001_, S0002_, ... prefixes sort
naturally). This order is deterministic and independent of any downstream step, so
it can be fixed at stage 0 -- the ground-truth tree, the per-method inputs, and the
metric step all key off it (cell{i+1} = the i-th sample here).

create_mutation_probs_ludwig.py produces the identical order for its matrix columns;
run_analysis.sh asserts the two agree.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/write_canonical_samples.py \
        --input-dir data/data_leifLudwig2019/mtscite_input \
        --output results/data_analysis/ludwig/samples.csv
"""

import argparse
import os

import pandas as pd


def canonical_samples(input_dir):
    names = sorted(f[:-len("_ac.txt")] for f in os.listdir(input_dir)
                   if f.endswith("_ac.txt"))
    # drop the two G_mix controls (3rd name token == 'mix'); keep subclones + bulk
    return [s for s in names if s.split("_")[2] != "mix"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir",
                    default="data/data_leifLudwig2019/mtscite_input")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    samples = canonical_samples(args.input_dir)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    pd.DataFrame({"sample": samples}).to_csv(args.output, index=False)
    print(f"wrote {len(samples)} samples (mix-excluded, sorted) -> {args.output}")


if __name__ == "__main__":
    main()
