#!/bin/bash
# Submit the full parameter grid. Run from the repository root.
set -euo pipefail
[[ -f R/ParFilter.R ]] || { echo "Run from the repository root." >&2; exit 1; }
submit=0
if [[ "${1:-}" == "--submit" ]]; then
  submit=1
  shift
fi
mkdir -p logs/lambda_sensitivity
for xmean in {1..3}; do
  for mu in {1..5}; do
    for u_n in {1..8}; do
      for paral in {1..50}; do
        if (( submit )); then
          sbatch --output=logs/lambda_sensitivity/slurm-%j.out scripts/slurm/lambda_sensitivity/simulate_lambda_sensitivity.slurm "$xmean" "$mu" "$u_n" "$paral"
        else
          printf '%q ' sbatch --output=logs/lambda_sensitivity/slurm-%j.out scripts/slurm/lambda_sensitivity/simulate_lambda_sensitivity.slurm "$xmean" "$mu" "$u_n" "$paral"
          printf '\n'
        fi
      done
    done
  done
done
