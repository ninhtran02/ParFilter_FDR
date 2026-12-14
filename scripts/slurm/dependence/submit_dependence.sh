#!/bin/bash
# Submit the full parameter grid. Run from the repository root.
set -euo pipefail
[[ -f R/ParFilter.R ]] || { echo "Run from the repository root." >&2; exit 1; }
submit=0
if [[ "${1:-}" == "--submit" ]]; then
  submit=1
  shift
fi
rho="${1:--0.8}"
mkdir -p logs/dependence
for xmean in {1..3}; do
  for mu in {1..5}; do
    for u_n in {1..8}; do
      for paral in {1..50}; do
        if (( submit )); then
          sbatch --output=logs/dependence/slurm-%j.out scripts/slurm/dependence/simulate_dependence.slurm "$xmean" "$mu" "$u_n" "$paral" "${rho}"
        else
          printf '%q ' sbatch --output=logs/dependence/slurm-%j.out scripts/slurm/dependence/simulate_dependence.slurm "$xmean" "$mu" "$u_n" "$paral" "${rho}"
          printf '\n'
        fi
      done
    done
  done
done
