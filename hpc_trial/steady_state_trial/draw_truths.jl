# SPIKE, throwaway: draw the known mechanisms of the recovery benchmark (cases T01, T02, …).
# Run once, on a machine that has data/PGD_data.csv and a finished main-arm run of case A:
#   julia --project=local draw_truths.jl        (local/ installs the spike branch by path)
# Writes truths_drawn.jl (each mechanism with its constants) and truth_keys.tsv.
#
# A known mechanism is drawn at random from one of three sets:
#   control     a starting mechanism of the released code;
#   assignment  a starting mechanism that only the spike branch has: a steady-state
#               assignment of a merged mechanism that the released code must grow to;
#   grown       one expansion move away from a starting mechanism, in neither starting set.
# It gets the constants of its fit to the real PGD data, and its rates are simulated at the
# measured PGD conditions with 8.5% noise. It is kept only when the simulated rates can
# tell it from simpler mechanisms:
#   1. at its constants, the rates determine every combination of the constants within a
#      factor of 2 (one standard deviation), the common scale aside;
#   2. every mechanism one step simpler (`simpler`, simplify_pass.jl) fits the simulated
#      rates with a loss at least 1.2 times the known mechanism's.
using EnzymeRates, OptimizationCMAEvolutionStrategy, CSV, DataFrames, Random, LinearAlgebra,
      Statistics
include(joinpath(@__DIR__, "simplify_pass.jl"))
const EN = EnzymeRates.Enumeration
const NOISE = 0.085
key_of(m) = EnzymeRates.Derivation.rate_equation_dedup_key(m).key
text_of(m) = sprint(show, m)

raw = CSV.read(joinpath(@__DIR__, "data", "PGD_data.csv"), DataFrame)
filter!(row -> row.Rate != 0.0, raw)
mets = [:PGA, :NADP, :Ru5P, :NADPH, :CO2]
real = (; group = String.(raw.Article .* "_" .* raw.Fig), Rate = Float64.(raw.Rate),
        (m => Float64.(raw[!, m]) for m in mets)...)
Keq = 0.41
rxn = @enzyme_reaction begin
    substrates:PGA[C6H13O10P], NADP[C21H28N7O17P3]
    products:Ru5P[C5H11O8P], NADPH[C21H30N7O17P3], CO2[CO2]
    shared_catalytic_site: (NADP, NADPH), (PGA, Ru5P)
    oligomeric_state:2
end
limits = (; max_param_count = 10, eq_complexity_filter = 337)

# Singular values of the sensitivity of the loss residuals (log rate, centred in each
# group) to the log constants, on the data rows. The smallest is the common scale.
function singular_values(m, params, data; h = 1e-4)
    rate = compile_rate_equation(m)
    names = collect(parameters(rate))
    θ = Float64[params[p] for p in names]
    n = length(data.Rate)
    concs = [(; (x => data[x][i] for x in mets)...) for i in 1:n]
    J = zeros(n, length(names))
    for j in eachindex(names), sgn in (1, -1)
        θp = copy(θ)
        θp[j] *= exp(sgn * h)
        p = NamedTuple{Tuple(names)}(Tuple(θp))
        for i in 1:n
            J[i, j] += sgn * log(abs(rate(concs[i], p, Keq))) / (2h)
        end
    end
    for g in unique(data.group)
        rows = findall(==(g), data.group)
        J[rows, :] .-= mean(J[rows, :]; dims = 1)
    end
    all(isfinite, J) ? svdvals(J) : zeros(length(names))
end

"`(; params, key, n, …)` when `m` passes as a known mechanism, else the reason it fails."
function check(m)
    t = text_of(m)
    f = pass_fit(t, real, Keq, 20)
    f === nothing && return "no fit to the real data"
    rate = compile_rate_equation(m)
    clean = [rate((; (x => real[x][i] for x in mets)...), f.params, Keq) for i in eachindex(real.Rate)]
    all(sign.(clean) .== sign.(real.Rate)) || return "a simulated rate has the wrong sign"
    noisy = clean .* exp.(NOISE .* randn(MersenneTwister(101), length(clean)))
    sim = merge(real, (; Rate = noisy))
    sv = singular_values(m, f.params, sim)
    weakest = sort(sv)[2]
    weakest >= NOISE / log(2) ||
        return "a combination of constants is known only within a factor " *
               string(round(exp(NOISE / weakest); sigdigits = 3))
    own = pass_fit(t, sim, Keq, 20)
    n = length(parameters(m))
    closest = Inf
    for (what, s) in simpler(t)
        ms = try EnzymeRates.DSL.parse_mechanism(s) catch; continue end
        length(parameters(ms)) < n || continue
        g = pass_fit(s, sim, Keq, 20)
        g === nothing && continue
        closest = min(closest, g.loss / own.loss)
        closest < 1.2 && return "a simpler mechanism fits within " *
            string(round(closest; digits = 3)) * " × its loss (" * what * ")"
    end
    (; params = f.params, key = key_of(m), n, real_loss = f.loss, own_loss = own.loss,
     weakest = exp(NOISE / weakest), closest)
end

# The draws have their own random numbers, so that the fits do not move them.
rng = MersenneTwister(20261214)
start = [c for c in EN.candidate_mechanisms(rxn; limits...,
                                            optional_competitive_inhibitors = mets)]
released = Set(String.(CSV.read(joinpath(@__DIR__, "main", "results_A_rep1",
                                         "initial_mechanisms.csv"), DataFrame; select = [:key]).key))
start_keys = Set(key_of(c.mechanism) for c in start)
is_released(c) = key_of(c.mechanism) in released
steady_groups(c) = count(l -> occursin("<-->", l), split(text_of(c.mechanism), "\n"))
println(length(start), " starting mechanisms with at most 10 fitted parameters on the spike ",
        "branch; ", count(is_released, start), " of them in the released code's starting set")

# How many known mechanisms each set gives, and where its candidates come from.
function grown(allosteric)
    out = eltype(start)[]
    for parent in shuffle(rng, start)[1:150]
        kids = EN.candidate_mechanisms(rxn, parent; max_param_count = 11, eq_complexity_filter = 337)
        kids = [k for k in kids if !(key_of(k.mechanism) in start_keys) &&
                occursin("oligomeric_state", text_of(k.mechanism)) == allosteric]
        isempty(kids) || push!(out, rand(rng, kids))
    end
    out
end
assignments(k) = shuffle(rng, [c for c in start if !is_released(c) && steady_groups(c) == k &&
                          length(parameters(c.mechanism)) >= 7])
sets = [("control", 2, () -> shuffle(rng, filter(is_released, start))),
                ("assignment, 3 groups at steady state", 4, () -> assignments(3)),
        ("assignment, 4 groups at steady state", 4, () -> assignments(4)),
        ("assignment, 5 groups at steady state", 1, () -> assignments(5)),
        ("grown, not allosteric", 4, () -> grown(false)),
        ("grown, allosteric", 2, () -> grown(true))]

kept = []
for (set, quota, candidates) in sets
    pool = candidates()
    println("\n== $set: $(length(pool)) candidates, $quota wanted")
    got = 0
    for (i, c) in enumerate(pool)
        (got == quota || i > 25) && break
        any(k -> k.key == key_of(c.mechanism), kept) && continue
        r = check(c.mechanism)
        if r isa String
            println("  rejected ($(length(parameters(c.mechanism))) fitted): $r")
        else
            got += 1
            push!(kept, (; r..., set, text = text_of(c.mechanism)))
            println("  kept: $(r.n) fitted, loss on the real data $(round(r.real_loss; sigdigits = 3)), ",
                    "on its own simulated rates $(round(r.own_loss; sigdigits = 3)); weakest ",
                    "combination within a factor $(round(r.weakest; sigdigits = 3)); closest ",
                    "simpler mechanism at $(round(r.closest; sigdigits = 3)) × its loss")
        end
        flush(stdout)
    end
end

name(i) = "T" * lpad(i, 2, "0")
open(joinpath(@__DIR__, "truths_drawn.jl"), "w") do io
    println(io, "# The known mechanisms of the recovery benchmark, written by draw_truths.jl.")
    println(io, "merge!(truths, Dict(")
    for (i, k) in enumerate(kept)
        println(io, "    \"", name(i), "\" => (params = ", k.params, ",\n        mechanism = \"\"\"\n",
                k.text, "\n\"\"\"),")
    end
    println(io, "))")
end
open(joinpath(@__DIR__, "truth_keys.tsv"), "w") do io
    println(io, "case\tkey\tn_params\tset")
    for (i, k) in enumerate(kept)
        println(io, name(i), "\t", k.key, "\t", k.n, "\t", k.set)
    end
end
println("\n", length(kept), " known mechanisms written")
