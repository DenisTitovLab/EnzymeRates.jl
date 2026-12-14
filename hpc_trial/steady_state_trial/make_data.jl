# Simulate the rates of the known mechanisms (truths.jl) at the measured PGD conditions.
# Run once from this folder, after copying PGD_data.csv into data/:
#   julia --project=main make_data.jl
# Writes data/<CASE>_noise1.csv to _noise3.csv for each case: three noise draws per
# mechanism. A case whose three files exist is left alone.
using EnzymeRates, CSV, DataFrames, Random
include(joinpath(@__DIR__, "truths.jl"))
raw = CSV.read(joinpath(@__DIR__, "data", "PGD_data.csv"), DataFrame)
filter!(row -> row.Rate != 0.0, raw)
mets = [:PGA, :NADP, :Ru5P, :NADPH, :CO2]
group = String.(raw.Article .* "_" .* raw.Fig)
concs = [(; (m => Float64(raw[i, m]) for m in mets)...) for i in 1:nrow(raw)]
for name in sort!(collect(keys(truths)))
    truth = truths[name]
    all(d -> isfile(joinpath(@__DIR__, "data", "$(name)_noise$(d).csv")), 1:3) && continue
    m = EnzymeRates.DSL.parse_mechanism(truth.mechanism)
    rate = compile_rate_equation(m)
    clean = [rate(c, truth.params, 0.41) for c in concs]
    # A measured reverse rate is negative, and so must the simulated one be.
    all(sign.(clean) .== sign.(raw.Rate)) || error("truth $name: a rate has the wrong sign")
    for draw in 1:3
        noisy = clean .* exp.(0.085 .* randn(MersenneTwister(100 + draw), length(clean)))
        CSV.write(joinpath(@__DIR__, "data", "$(name)_noise$(draw).csv"),
                  DataFrame(; group, Rate = noisy, clean, (x => Float64.(raw[!, x]) for x in mets)...))
    end
    println("truth $name: ", length(parameters(m)), " fitted parameters, ",
            length(clean), " rates written three times")
end
