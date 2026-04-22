#!/bin/bash
#$ -N maester-n26-er-sweep
#$ -cwd                  # Run from current working directory
#$ -l h_vmem=10G,h_rt=04:00:00
#$ -m be                 # send mail at beginning, end, or if aborted
#$ -o logs/$JOB_NAME.$TASK_ID.out
#$ -e logs/$JOB_NAME.$TASK_ID.err
#$ -M soseidel@uw.edu
#$ -t 1-20               # one task per error rate (20 mutation prob matrices)

# Array job: runs mt-SCITE once per error rate on the MAESTER 26-variant
# dataset, so plot_purity.py can compute tree purity vs. error rate.

#CONDA_BASE="/net/shendure/vol1/home/soseidel/miniconda3"
#source "$CONDA_BASE/etc/profile.d/conda.sh"

set -euo pipefail

matrix_dir="../../mutation_prob_matrices/maester/n_26_variants_optim"
output_dir="../../tree_results/maester/n_26_optim"

mkdir -p "${output_dir}"

# Deterministic ordering so $SGE_TASK_ID always maps to the same error rate.
mapfile -t matrices < <(ls "${matrix_dir}"/*.csv | sort)

if (( SGE_TASK_ID < 1 || SGE_TASK_ID > ${#matrices[@]} )); then
    echo "SGE_TASK_ID=${SGE_TASK_ID} out of range (1..${#matrices[@]})" >&2
    exit 1
fi

matrix="${matrices[$((SGE_TASK_ID - 1))]}"
matrix_abs=$(realpath "${matrix}")   # mt-SCITE requires an absolute path for -i
er=$(basename "${matrix}" .csv)      # error-rate stem, e.g. 0.008858668

echo "Task ${SGE_TASK_ID}/${#matrices[@]}: error rate ${er}"
echo "  input : ${matrix_abs}"
echo "  output: ${output_dir}/${er}_*"

../mtscite \
    -i "${matrix_abs}" \
    -n 26 \
    -m 1397 \
    -r 3 \
    -l 200000 \
    -fd 0.0001 \
    -ad 0.0001 \
    -cc 0.0 \
    -a \
    -o "${output_dir}/${er}" \
    -seed 42 \
    -max_treelist_size 2
