# Trial runs for the steady-state-assignments design: one search per call.
# Run from an arm folder (main/ or spike/):  julia ../trial.jl CASE REP
#   CASE: PGD, GAPDH, HK1, PFKP, PKM2, PGK or LDH (the real data), or a known mechanism
#         of truths.jl: A, B, C, D, T01, T02, … (rates simulated from it at the measured
#         PGD conditions; REP 1 to 3 picks the noise draw)
#   REP:  replicate number; it names the results folder and seeds the random numbers
# An optional third argument replaces max_param_count (for a quick test).
# Environment variables, each added to the results folder's name when set:
#   N_RESTARTS=100   n_restarts (default 20)
#   RECUR_K=3        spike arm only: a fit stops once 3 of its solves lie within 1% of its
#                    best loss, so n_restarts becomes a ceiling
#   PER_PARAM=5      spike arm only: a fit runs 5 restarts per fitted parameter
#   START_FOLDS=1    spike arm only: each cross-validation fold's fit also starts at the
#                    full-data fit
#   REL_THRESHOLD=1.6  loss_rel_threshold (default 1.3)
#   BEAM_WIDTH=200     min_beam_width (default 50)
#   PARSIMONY=1.1      loss_parsimony_threshold (default 0.99)
# Not added to the folder's name:
#   SIMPLIFY=1       after the search, try simpler versions of the cross-validated
#                    mechanisms and select again (simplify_pass.jl); the search's own files
#                    stay as they are
#   SIMPLIFY_ONLY=1  no search: run that pass on the results folder that exists already
using Pkg
Pkg.activate(".")
Pkg.instantiate()

using Distributed, ClusterManagers, CSV, DataFrames, Random

case, rep = ARGS[1], parse(Int, ARGS[2])
n_restarts = parse(Int, get(ENV, "N_RESTARTS", "20"))
recurrence = parse(Int, get(ENV, "RECUR_K", "0"))
start_folds = get(ENV, "START_FOLDS", "0") == "1"
rel_threshold = parse(Float64, get(ENV, "REL_THRESHOLD", "1.3"))
beam_width = parse(Int, get(ENV, "BEAM_WIDTH", "50"))
parsimony = parse(Float64, get(ENV, "PARSIMONY", "0.99"))
per_param = parse(Int, get(ENV, "PER_PARAM", "0"))
spike_keywords = (; (recurrence > 0 ? (; recurrence) : (;))...,
                  (per_param > 0 ? (; restarts_per_parameter = per_param) : (;))...,
                  (start_folds ? (; start_folds_at_fit = true) : (;))...)
save_dir = "results_$(case)_rep$(rep)" * (n_restarts == 20 ? "" : "_restarts$(n_restarts)") *
           (recurrence > 0 ? "_k$(recurrence)" : "") *
           (per_param > 0 ? "_perparam$(per_param)" : "") * (start_folds ? "_foldstart" : "") *
           (rel_threshold == 1.3 ? "" : "_rel$(rel_threshold)") *
           (beam_width == 50 ? "" : "_beam$(beam_width)") *
           (parsimony == 0.99 ? "" : "_parsimony$(parsimony)")
simplify_only = get(ENV, "SIMPLIFY_ONLY", "0") == "1"
simplify = simplify_only || get(ENV, "SIMPLIFY", "0") == "1"
isdir(save_dir) == simplify_only ||
    error(simplify_only ? "$save_dir does not exist: nothing to simplify" :
          "$save_dir exists already; remove it or pick another replicate")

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
@everywhere include($(joinpath(@__DIR__, "simplify_pass.jl")))
include(joinpath(@__DIR__, "truths.jl"))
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

# A real case: its data file in data/, its metabolite columns, Keq, reaction and the
# search keywords of its 0.12.0 run script.
function real_case(case)
    case == "PGD" && return ("PGD_data.csv", [:PGA, :NADP, :Ru5P, :NADPH, :CO2], 0.41,
        pgd_rxn, (; optional_competitive_inhibitors=pgd_optional))
    case == "GAPDH" && return ("GAPDH_data.csv", [:BPG, :NAD, :GAP, :NADH, :Phosphate], 68.0,
        @enzyme_reaction(begin
            substrates:GAP[C3H7O6P], NAD[C21H27N7O14P2], Phosphate[H3PO4]
            products:BPG[C3H8O10P2], NADH[C21H29N7O14P2]
            competitive_inhibitors: Phosphate
            shared_catalytic_site: (NAD, NADH), (BPG, GAP)
            oligomeric_state: 4
        end), (; optional_competitive_inhibitors=[:GAP, :BPG, :Phosphate]))
    case == "HK1" && return ("HK1_data.csv", [:Glucose, :ATP, :G6P, :ADP, :Phosphate], 2700.0,
        @enzyme_reaction(begin
            substrates:Glucose[C6H12O6], ATP[C10H16N5O13P3]
            products:G6P[C6H13O9P], ADP[C10H15N5O10P2]
            competitive_inhibitors: G6P
            allosteric_regulators: G6P::Inhibitor, Phosphate::Activator
            shared_catalytic_site: (ATP, ADP), (Glucose, G6P)
            oligomeric_state:1
        end), (; optional_competitive_inhibitors=[:G6P], optional_allosteric_regulators=[:G6P]))
    case == "PFKP" && return ("PFK_data.csv",
        [:F6P, :ATP, :F16BP, :ADP, :Phosphate, :F26BP, :Citrate], 760.0,
        @enzyme_reaction(begin
            substrates:F6P[C6H13O9P], ATP[C10H16N5O13P3]
            products:F16BP[C6H14O12P2], ADP[C10H15N5O10P2]
            allosteric_regulators: ATP::Inhibitor, ADP::Activator, Phosphate::Activator, F26BP::Activator, Citrate::Inhibitor
            shared_catalytic_site: (ATP, ADP), (F6P, F16BP)
            oligomeric_state:4
        end), (;))
    case == "PKM2" && return ("PKM2_data.csv",
        [:PEP, :ATP, :Pyruvate, :ADP, :F16BP, :Phenylalanine], 20000.0,
        @enzyme_reaction(begin
            substrates:PEP[C3H5O6P], ADP[C10H15N5O10P2]
            products:Pyruvate[C3H4O3], ATP[C10H16N5O13P3]
            allosteric_regulators: F16BP::Activator, Phenylalanine::Inhibitor, ATP::Inhibitor
            shared_catalytic_site: (ATP, ADP), (PEP, Pyruvate)
            oligomeric_state:4
        end), (; optional_allosteric_regulators=[:ATP]))
    case == "PGK" && return ("PGK_data.csv", [:BPG, :ATP, :ThreePG, :ADP], 2000.0,
        @enzyme_reaction(begin
            substrates:BPG[C3H8O10P2], ADP[C10H15N5O10P2]
            products:ThreePG[C3H7O7P], ATP[C10H16N5O13P3]
            competitive_inhibitors: BPG, ADP, ThreePG, ATP
            shared_catalytic_site: (ATP, ADP), (BPG, ThreePG)
            oligomeric_state:2
        end), (; optional_competitive_inhibitors=[:BPG, :ADP, :ThreePG, :ATP]))
    case == "LDH" && return ("LDH_data.csv", [:NADH, :Pyruvate, :Lactate, :NAD], 20000.0,
        @enzyme_reaction(begin
            substrates:NADH[C21H29N7O14P2], Pyruvate[C3H4O3]
            products:Lactate[C3H6O3], NAD[C21H27N7O14P2]
            competitive_inhibitors:NADH, Pyruvate, Lactate, NAD
            shared_catalytic_site: (NADH, NAD), (Pyruvate, Lactate)
            oligomeric_state:4
        end), (; optional_competitive_inhibitors=[:NADH, :NAD, :Lactate, :Pyruvate]))
    error("unknown case $case")
end

if haskey(truths, case)
    # The search goes 4 fitted parameters above the known mechanism's count.
    raw = CSV.read(joinpath(data_dir, "$(case)_noise$(rep).csv"), DataFrame)
    data = (; group=String.(raw.group), Rate=Float64.(raw.Rate), pgd_columns(raw)...)
    rxn, Keq, max_params = pgd_rxn, 0.41, length(truths[case].params) + 4
    case_keywords = (; optional_competitive_inhibitors=pgd_optional)
else
    file, columns, Keq, rxn, case_keywords = real_case(case)
    raw = CSV.read(joinpath(data_dir, file), DataFrame)
    filter!(row -> row.Rate != 0.0, raw)
    data = (; group=String.(raw.Article .* "_" .* raw.Fig), Rate=Float64.(raw.Rate),
            (c => Float64.(raw[!, c]) for c in columns)...)
    max_params = 20
end
length(ARGS) >= 3 && (max_params = parse(Int, ARGS[3]))
println("case $case, replicate $rep: $(length(data.Rate)) rates in ",
        length(unique(data.group)), " groups; max_param_count = $max_params, ",
        "n_restarts = $n_restarts", isempty(spike_keywords) ? "" : ", $spike_keywords")

prob = IdentifyRateEquationProblem(rxn, data, Keq)
# DRY_RUN=1 stops here: the data and the reaction are checked and nothing is fitted.
get(ENV, "DRY_RUN", "0") == "1" && (println("dry run: problem built"); exit())
if !simplify_only
    seconds = @elapsed results = identify_rate_equation(prob;
        optimizer=CMAEvolutionStrategyOpt(),
        max_param_count=max_params,
        n_restarts=n_restarts,
        spike_keywords...,
        min_beam_width=beam_width,
        loss_rel_threshold=rel_threshold,
        loss_abs_threshold=0.001,
        loss_parsimony_threshold=parsimony,
        case_keywords...,
        save_dir=save_dir,
    )
    println("search took ", round(seconds / 3600; digits=2), " h")
end
if simplify
    # A simpler mechanism keeps every allosteric regulator the reaction requires.
    optional = get(case_keywords, :optional_allosteric_regulators, Symbol[])
    required = [String(r.name) for r in rxn.regulators
                if r.kind === :allosteric && !(r.name in optional)]
    seconds = @elapsed simplify_pass(save_dir, data, Keq; required_regulators=required,
                                     n_restarts=n_restarts)
    println("simplifying pass took ", round(seconds / 3600; digits=2), " h")
end

nprocs() > 1 && rmprocs(workers())
