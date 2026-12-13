#!/bin/bash
# Trial runs of one arm, one case after another, all on the job's nodes. From this folder:
#   sbatch --account=<account> job_trial.slurm ARM CASE REP [CASE REP ...]
#   sbatch --account=<account> job_trial.slurm spike A 1 B 1 C 1 D 1
# ARM is main or spike. Add --nodes=12 after sbatch to ask for 12 nodes instead of 24.
#
# Job name:
#SBATCH --job-name=ssa_trial
#
# Partition:
#SBATCH --partition=savio3
#
# Request nodes:
#SBATCH --nodes=24
#
# Processors per task:
#SBATCH --cpus-per-task=1
#
# Wall clock limit:
#SBATCH --time=24:00:00

# Load software
module purge
JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
ARM="$1"
shift

# Install the arm's packages and simulate the rates of cases A to D. Two jobs that start
# together take turns here: they share the Julia depot and the data folder. A job waits at
# most 30 minutes for its turn.
waited=0
until mkdir data/.setup_lock 2>/dev/null || [ $waited -ge 1800 ]; do
    sleep 10
    waited=$((waited + 10))
done
"$JULIA" --project="$ARM" -e 'using Pkg; Pkg.instantiate()'
[ -f data/D_noise3.csv ] || "$JULIA" --project="$ARM" make_data.jl
rmdir data/.setup_lock 2>/dev/null

# Run Julia script, once per case
cd "$ARM"
while [ $# -ge 2 ]; do
    "$JULIA" ../trial.jl "$1" "$2"
    shift 2
done
