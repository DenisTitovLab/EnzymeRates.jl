# Trial runs: every steady-state assignment in the starting set

These runs compare two versions of EnzymeRates on the same data:

- `main/` installs the `main` branch (0.12.0).
- `spike/` installs the branch `spike/steady-state-assignments`: `main` plus a throwaway
  patch that puts every steady-state assignment of each merged mechanism in the starting
  set. The design is `docs/superpowers/specs/2026-12-12-steady-state-assignments-design.md`
  on the branch `steady-state-assignments`.

The two folders differ only in the `rev` line of `Project.toml`. One script, `trial.jl`,
runs every case in either folder.

## Cases

| Case | Data | `max_param_count` |
|:--|:--|--:|
| `PGD` | the real PGD data, with the reaction and settings of `PGD/identify_pgd.jl` | 20 |
| `GAPDH` | the real GAPDH data, with the reaction and settings of `GAPDH/identify_gapdh.jl` | 20 |
| `A` | simulated: the ordered PGD mechanism with four of five groups at steady state, 8 fitted parameters | 12 |
| `B` | simulated: mechanism A made allosteric, NADP and NADPH binding `:NonequalAI`, 12 fitted parameters | 16 |
| `C` | simulated: the best 9-parameter mechanism of the 0.12.0 PGD run, which today's search reaches | 13 |
| `D` | simulated: a fully steady-state ping-pong mechanism with dead-end complexes, 9 fitted parameters | 13 |

A simulated case uses PGD's reaction, settings and `Keq`. Its rates are the mechanism's
own, with constants fitted to the real PGD data, at the measured PGD conditions in their
groups, times log-normal noise of 8.5%. `truths.jl` holds each mechanism and its
constants, and `make_data.jl` writes the simulated rates. Replicates 1 to 3 of a simulated
case use three different noise draws; replicates of a real case differ only in the random
seed.

## Running

No measured rates are in the repository. On the cluster:

```bash
git clone --depth 1 -b spike/steady-state-assignments \
    https://github.com/DenisTitovLab/EnzymeRates.jl ssa_trial
cd ssa_trial/hpc_trial/steady_state_trial
cp <your runs>/PGD/"Enzyme data"/PGD_data.csv <your runs>/GAPDH/"Enzyme data"/GAPDH_data.csv data/
ACCOUNT=<slurm account> ./submit.sh PGD 1 GAPDH 1 A 1 B 1 C 1
```

`submit.sh` installs the packages of each arm once, simulates the rates once
(`make_data.jl`), then submits each case in both arms with `job.slurm` (24 nodes on
`savio3`, 24 hours). The line above is the first batch, 10 jobs. Further replicates:
`ACCOUNT=<slurm account> ./submit.sh A 2 A 3 B 2 B 3`, and so on. `NODES=4` in front of a
submit line asks for 4 nodes per job instead of 24. Julia is taken from
`~/.juliaup/bin/julia`; set `JULIA` to use another.

Results go to `main/results_<CASE>_rep<REP>/` and `spike/results_<CASE>_rep<REP>/`.

Check that the spike arm really runs the patch: its `progress.log` should start with about
13,000 initial mechanisms for the `PGD` case, against 4,833 on `main`.

If the spike branch changes on GitHub, delete `spike/Manifest.toml` before submitting
again; otherwise the runs keep the commit they first installed.

## Reading the results

```bash
python3 score.py
```

prints one line per run: the number of initial mechanisms, the selected mechanism's
fitted-parameter count, cross-validation score and loss, and for a simulated case whether
the selected rate equation is the true one.
