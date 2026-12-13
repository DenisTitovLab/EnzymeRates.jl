#!/bin/bash
# One trial run. submit.sh submits it and gives the account, the arm, the case and the
# replicate; by hand, from this folder:
#   sbatch --account=<account> --job-name=spike_PGD_1 --export=ALL,ARM=spike,CASE=PGD,REP=1 job.slurm
#SBATCH --job-name=ssa_trial
#SBATCH --partition=savio3
#SBATCH --nodes=24
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%x_%j.out

module purge
cd "$ARM"
"${JULIA:-$HOME/.juliaup/bin/julia}" ../trial.jl "$CASE" "$REP"
