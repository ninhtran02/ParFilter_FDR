#!/bin/bash
#SBATCH --job-name=REP
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=5G
#SBATCH --time=48:00:00
#SBATCH --output=logs_Independence_uleqn4_cpch/slurm-%j.out

# Initialise Spartan's module environment
source /etc/profile

xmean="$1"
mu="$2"
u_n="$3"
paral="$4"

module purge
module load foss/2022a
module load R/4.2.2
module load Python/3.10.4

# Prevent cluster Python packages from leaking into the cPCH virtualenv
unset PYTHONPATH
unset EBPYTHONPREFIXES

# Force reticulate to use the cPCH virtual environment
export RETICULATE_PYTHON="$HOME/.virtualenvs/cpch/bin/python"

Rscript --vanilla Repmain_uleqn4_cPCH.R \
    "$xmean" "$mu" "$u_n" "$paral"