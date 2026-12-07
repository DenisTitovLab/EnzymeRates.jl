# ABOUTME: Top-level test entry point that wires up shared fixtures and
# ABOUTME: includes every EnzymeRates test file.
using Test
using EnzymeRates
using LinearAlgebra
using Random

include("testhelpers.jl")

# On Julia 1.13 BigFloat and BigInt arithmetic raises the garbage collector's count of the
# heap without raising the memory the process holds. Under `--heap-size-hint` every file
# after the three that run the BigFloat oracles then collects almost constantly:
# `init_mechanisms` on the ter-ter reaction with shared sites took 35 s after such
# arithmetic and 20 s in a fresh process. So those three files run in a process of their
# own, which this file starts on itself with the argument "oracles".
if ARGS == ["oracles"]
    @testset "EnzymeRates.jl, the oracle files" begin
        include("Derivation/test_rate_equation_correctness_guard.jl")
        include("Derivation/test_allosteric_rate_equation_correctness_guard.jl")
        include("test_oracles.jl")
    end
else
    @testset "EnzymeRates.jl" begin
        include("test_compile_budget.jl")
        # Started while this process is small, so that the two together stay under the
        # memory the suite needs anyway. `Base.julia_cmd` hands on the coverage and
        # bounds-check flags but not the heap size hint.
        @testset "the oracle files pass in a process of their own" begin
            hint = Base.JLOptions().heap_size_hint
            heap_flag = hint > 0 ? `--heap-size-hint=$hint` : ``
            oracles = `$(Base.julia_cmd()) --project=$(Base.active_project()) $heap_flag
                       $(@__FILE__) oracles`
            @test success(pipeline(oracles; stdout, stderr))
        end
        # Every compiled rate equation leaves generated code that Julia never frees, so
        # the heap grows as the suite runs. The three files that allocate most run first,
        # while it is small.
        include("Enumeration/test_expansion_moves.jl")
        include("Enumeration/test_candidate_mechanism_type.jl")
        include("Enumeration/test_starting_mechanisms.jl")
        include("Mechanisms/test_enzyme_reaction_type.jl")
        include("Mechanisms/test_mechanism_type.jl")
        include("DSL/test_enzyme_reaction_macro.jl")
        include("DSL/test_enzyme_mechanism_macro.jl")
        include("Derivation/test_rate_equation_derivation.jl")
        include("Derivation/test_rate_equation_dedup_key.jl")
        include("Derivation/test_thermodynamic_constraints.jl")
        include("Data/test_rate_data_type.jl")
        include("Fitting/test_fit_rate_equation.jl")
        include("test_identify_rate_equation.jl")
        include("Plotting/test_plot_rate_equation_on_data.jl")
        include("ext/test_EnzymeRatesMakieExt.jl")
        if v"1.13.0-" <= VERSION < v"1.14.0-"
            include("test_type_stability.jl")
        else
            @test_skip "zero JET reports is required on Julia 1.13 only"
        end
        include("test_aqua_jet.jl")
        include("test_boundaries.jl")
    end
end
