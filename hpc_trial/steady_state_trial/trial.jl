# Trial runs for the steady-state-assignments design: one search per call.
# Run from an arm folder (main/ or spike/):  julia ../trial.jl CASE REP
#   CASE: PGD or GAPDH (the real data), or A, B, C, D (rates simulated from a known mechanism
#         at the measured PGD conditions; REP 1 to 3 picks the noise draw)
#   REP:  replicate number; it names the results folder and seeds the random numbers
# An optional third argument replaces max_param_count (for a quick test).
# Environment variables, each added to the results folder's name when set:
#   N_RESTARTS=100   n_restarts (default 20)
#   RECUR_K=3        spike arm only: a fit stops once 3 of its solves lie within 1% of its
#                    best loss, so n_restarts becomes a ceiling
#   PER_PARAM=5      spike arm only: a fit runs 5 restarts per fitted parameter
#   START_FOLDS=1    spike arm only: each cross-validation fold's fit also starts at the
#                    full-data fit
using Pkg
Pkg.activate(".")
Pkg.instantiate()

using Distributed, ClusterManagers, CSV, DataFrames, Random

case, rep = ARGS[1], parse(Int, ARGS[2])
n_restarts = parse(Int, get(ENV, "N_RESTARTS", "20"))
recurrence = parse(Int, get(ENV, "RECUR_K", "0"))
start_folds = get(ENV, "START_FOLDS", "0") == "1"
per_param = parse(Int, get(ENV, "PER_PARAM", "0"))
spike_keywords = (; (recurrence > 0 ? (; recurrence) : (;))...,
                  (per_param > 0 ? (; restarts_per_parameter = per_param) : (;))...,
                  (start_folds ? (; start_folds_at_fit = true) : (;))...)
save_dir = "results_$(case)_rep$(rep)" * (n_restarts == 20 ? "" : "_restarts$(n_restarts)") *
           (recurrence > 0 ? "_k$(recurrence)" : "") *
           (per_param > 0 ? "_perparam$(per_param)" : "") * (start_folds ? "_foldstart" : "")
isdir(save_dir) && error("$save_dir exists already; remove it or pick another replicate")

# On the cluster the workers come from Slurm; anywhere else the search runs in this process.
if haskey(ENV, "SLURM_JOB_CPUS_PER_NODE")
    ENV["JULIA_WORKER_TIMEOUT"] = 600.0
    subs = Dict("x" => "*", "(" => "", ")" => "");
    np = sum(
        eval(Meta.parse(replace(ENV["SLURM_JOB_CPUS_PER_NODE"], r"x|\(|\)" => s -> subs[s]))),
    )
    addprocs(SlurmManager(np); exeflags = ["--project"])
end

@everywhere using EnzymeRates, OptimizationCMAEvolutionStrategy, Random
@everywhere Random.seed!($rep * 100_000 + myid())
println("EnzymeRates ", pkgversion(EnzymeRates), " from ", pkgdir(EnzymeRates))

pgd_rxn = @enzyme_reaction begin
    substrates:PGA[C6H13O10P], NADP[C21H28N7O17P3]
    products:Ru5P[C5H11O8P], NADPH[C21H30N7O17P3], CO2[CO2]
    shared_catalytic_site: (NADP, NADPH), (PGA, Ru5P)
    oligomeric_state:2
end
pgd_columns(raw) = (PGA=Float64.(raw.PGA), NADP=Float64.(raw.NADP), Ru5P=Float64.(raw.Ru5P),
                    NADPH=Float64.(raw.NADPH), CO2=Float64.(raw.CO2))
pgd_optional = [:NADP, :NADPH, :PGA, :Ru5P, :CO2]
data_dir = joinpath(@__DIR__, "data")

if case == "PGD"
    raw = CSV.read(joinpath(data_dir, "PGD_data.csv"), DataFrame)
    filter!(row -> row.Rate != 0.0, raw)
    data = (; group=String.(raw.Article .* "_" .* raw.Fig), Rate=Float64.(raw.Rate),
            pgd_columns(raw)...)
    rxn, Keq, max_params, optional = pgd_rxn, 0.41, 20, pgd_optional
elseif case == "GAPDH"
    raw = CSV.read(joinpath(data_dir, "GAPDH_data.csv"), DataFrame)
    filter!(row -> row.Rate != 0.0, raw)
    data = (; group=String.(raw.Article .* "_" .* raw.Fig), Rate=Float64.(raw.Rate),
            BPG=Float64.(raw.BPG), NAD=Float64.(raw.NAD), GAP=Float64.(raw.GAP),
            NADH=Float64.(raw.NADH), Phosphate=Float64.(raw.Phosphate))
    rxn = @enzyme_reaction begin
        substrates:GAP[C3H7O6P], NAD[C21H27N7O14P2], Phosphate[H3PO4]
        products:BPG[C3H8O10P2], NADH[C21H29N7O14P2]
        competitive_inhibitors: Phosphate
        shared_catalytic_site: (NAD, NADH), (BPG, GAP)
        oligomeric_state: 4
    end
    Keq, max_params, optional = 68.0, 20, [:GAP, :BPG, :Phosphate]
else
    # A truth has 8 (A), 12 (B) or 9 (C, D) fitted parameters; the search goes 4 above.
    truth_params = Dict("A" => 8, "B" => 12, "C" => 9, "D" => 9)
    raw = CSV.read(joinpath(data_dir, "$(case)_noise$(rep).csv"), DataFrame)
    data = (; group=String.(raw.group), Rate=Float64.(raw.Rate), pgd_columns(raw)...)
    rxn, Keq, max_params, optional = pgd_rxn, 0.41, truth_params[case] + 4, pgd_optional
end
length(ARGS) >= 3 && (max_params = parse(Int, ARGS[3]))
println("case $case, replicate $rep: $(length(data.Rate)) rates in ",
        length(unique(data.group)), " groups; max_param_count = $max_params, ",
        "n_restarts = $n_restarts", isempty(spike_keywords) ? "" : ", $spike_keywords")

prob = IdentifyRateEquationProblem(rxn, data, Keq)
seconds = @elapsed results = identify_rate_equation(prob;
    optimizer=CMAEvolutionStrategyOpt(),
    max_param_count=max_params,
    n_restarts=n_restarts,
    spike_keywords...,
    min_beam_width=50,
    loss_rel_threshold=1.3,
    loss_abs_threshold=0.001,
    loss_parsimony_threshold=0.99,
    optional_competitive_inhibitors=optional,
    save_dir=save_dir,
)
println("search took ", round(seconds / 3600; digits=2), " h")

nprocs() > 1 && rmprocs(workers())
