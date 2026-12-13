#!/bin/bash
# Submit trial runs, each case in both arms:
#   ACCOUNT=<slurm account> ./submit.sh CASE REP [CASE REP ...]
#   ACCOUNT=<slurm account> ./submit.sh PGD 1 GAPDH 1 A 1 B 1 C 1      (the first batch: 10 jobs)
# Each job asks for 24 nodes; NODES=4 in front asks for 4.
set -e
: "${ACCOUNT:?set ACCOUNT to your Slurm account}"
export JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
# Install each arm's packages once, here, so that jobs starting together do not all do it.
for arm in main spike; do
    [ -f $arm/Manifest.toml ] || "$JULIA" --project=$arm -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
done
# The simulated rates, once.
[ -f data/A_noise1.csv ] || "$JULIA" --project=main make_data.jl
while [ $# -ge 2 ]; do
    for arm in main spike; do
        sbatch --account="$ACCOUNT" --nodes="${NODES:-24}" --job-name="${arm}_$1_$2" --export=ALL,ARM=$arm,CASE=$1,REP=$2 job.slurm
    done
    shift 2
done
