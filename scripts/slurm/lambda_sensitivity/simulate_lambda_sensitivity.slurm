#!/bin/bash
#SBATCH --job-name=PF_lambda_sensitivity
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=5G
#SBATCH --time=48:00:00
#SBATCH --output=slurm-%j.out

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# Set PARFILTER_LOAD_MODULES=0 on systems where R is already configured.
if [[ "${PARFILTER_LOAD_MODULES:-1}" == "1" ]]; then
  set +u
  source /etc/profile
  module purge
  module load foss/2022a R/4.2.2
  set -u
fi
exec Rscript --vanilla simulations/lambda_sensitivity/simulate_lambda_sensitivity.R "$@"
