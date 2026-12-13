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
| `HK1`, `PFKP`, `PKM2`, `PGK`, `LDH` | the real data of each enzyme, with the reaction and settings of its `identify_*.jl` script | 20 |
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
# and, for the other enzymes, each file from its own enzyme's folder:
cp <your runs>/HK1/"Enzyme data"/HK1_data.csv <your runs>/PFKP/"Enzyme data"/PFK_data.csv \
   <your runs>/PKM2/"Enzyme data"/PKM2_data.csv <your runs>/PGK/"Enzyme data"/PGK_data.csv \
   <your runs>/LDH/"Enzyme data"/LDH_data.csv data/
sbatch --account=<slurm account> job_trial.slurm main A 1 B 1 C 1 D 1
sbatch --account=<slurm account> job_trial.slurm spike A 1 B 1 C 1 D 1
```

`job_trial.slurm` takes an arm (`main` or `spike`) and then pairs of case and replicate.
Everything runs on the job's nodes, nothing on the login node: the job installs the arm's
packages, simulates the rates of cases A to D if they are missing (`make_data.jl`), then
runs `trial.jl` once per pair, one after another. A job asks for 24 nodes on `savio3` for
24 hours; `--nodes=12` after `sbatch` asks for 12. Julia is taken from
`~/.juliaup/bin/julia`; set `JULIA` to use another.

A case whose results folder exists already is not run again: remove the folder first.

Switches, set in front of `sbatch`; each is added to the name of the results folder:

- `N_RESTARTS=100`: every fit uses up to 100 restarts instead of 20.
- `RECUR_K=3` (spike arm only): a fit stops once 3 of its solves lie within 1% of its best
  loss, so `N_RESTARTS` becomes a ceiling.
- `PER_PARAM=5` (spike arm only): a fit runs 5 restarts per fitted parameter, whatever
  `N_RESTARTS` says.
- `START_FOLDS=1` (spike arm only): each cross-validation fold's fit also starts at the
  full-data fit.

```bash
RECUR_K=3 N_RESTARTS=100 START_FOLDS=1 sbatch --account=<slurm account> job_trial.slurm spike A 1 B 1
```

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

```bash
python3 score.py spike/results_B_rep1_foldstart
```

prints one run in detail: every cross-validated mechanism with its loss and
cross-validation score, the cutoff of the one-standard-error rule, and the selected
mechanism.

```bash
python3 score.py main/results_PFKP_rep1 spike/results_PFKP_rep1_perparam5_foldstart
```

prints two runs side by side: per fitted-parameter count, the number of fitted rate
equations, the lowest loss and the lowest cross-validation score in each run, and how many
cross-validated rate equations the two runs share.
