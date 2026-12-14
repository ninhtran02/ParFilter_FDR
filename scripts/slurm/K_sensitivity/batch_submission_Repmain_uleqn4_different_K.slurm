#!/bin/bash
#SBATCH --mail-user=$ninht@student.unimelb.edu.au
#SBATCH --time=00-48:00:00
#SBATCH --output=logs_Independence_uleqn4_different_K/slurm-%j.out

for xmean in {1..3}
do

for mu in {1..5}
do

for u_n in {1..8}
do

for paral in {1..50}
do

sbatch Repmain_uleqn4_different_K.slurm $xmean $mu $u_n $paral

done

done

done

done