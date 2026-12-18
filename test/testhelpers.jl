# ABOUTME: Shared test helpers: the mechanism reader, the oracles, the mechanism specs
# ABOUTME: and the fixtures several test files use. runtests.jl includes it first.

using LinearAlgebra
using Random
using Optimization
using OptimizationCMAEvolutionStrategy: CMAEvolutionStrategyOpt

# ── _testhelper_MechanismTestSpec struct ────────────────────────────────────

"""
Data-driven test specification for enzyme mechanisms.
Contains all expected properties for comprehensive testing.
"""
Base.@kwdef struct _testhelper_MechanismTestSpec
    # Core data
    name::String                          # Human-readable name for test labels
    mechanism::Any                        # a Mechanism, plain or allosteric
    metabolite_names::Vector{Symbol}      # metabolites(mechanism) order; for params/concs

    # Structural expectations
    expected_n_states::Int
    expected_n_steps::Int

    # Constraint expectations
    expected_n_haldane_constraints::Int       # RHS references Keq (catalytic-cycle closure)
    expected_n_mirror_constraints::Int = 0    # RHS is a single Symbol: a tie K_a = K_b
    # RHS Expr without Keq (multi-cycle futile-cycle closure)
    expected_n_wegscheider_constraints::Int = 0
    expected_n_independent_params::Int        # 2*n_steps - n_constraints

    # Test configuration (optional)
    run_ode_test::Bool = true
    reference_rtol::Float64 = 1e-8
    ode_rtol::Float64 = 1e-6

    # Optional analytical rate function for extra validation (unicyclic mechanisms)
    # Signature: (all_params::NamedTuple, concs::NamedTuple) -> Float64
    analytical_rate_fn::Union{Function,Nothing} = nothing

    # Factored form validation (optional — for mechanisms with known factored forms):
    # the printed v line's Q (expected_factored_num) and D (expected_factored_denom)
    expected_factored_num::Union{String,Nothing} = nothing
    expected_factored_denom::Union{String,Nothing} = nothing

    # The mechanism as written, the DSL walker's raw value (`raw_mechanism`): its
    # nodes and steps and, for an allosteric mechanism, its regulatory sites in written
    # order, before the constructors canonicalize them. Positional textbook oracles
    # number k1,k2,… (and reg1,reg2,…) by written order; `_testhelper_written_params`
    # reads it to take each written step's constants from its stored step, by role. The
    # reaction-graph tests build each spec's graph from it. Every spec fills it, through
    # `@_testhelper_with_raw`.
    raw::NamedTuple
end

"""
    _testhelper_mechanism_call(call, who) -> raw

The raw value the package's DSL walker reads from the block of `call`, an
`@enzyme_mechanism` call; an error naming the test macro `who` for any other expression.
"""
function _testhelper_mechanism_call(call, who::String)
    head = call isa Expr && call.head === :macrocall ? call.args[1] : nothing
    head === Symbol("@enzyme_mechanism") ||
        error("$who wraps an @enzyme_mechanism call; got $call")
    EnzymeRates.DSL.raw_mechanism(call.args[end])
end

"""
    @_testhelper_with_raw call

`(mechanism, raw)` for `call`, an `@enzyme_mechanism` call: the mechanism the call
builds, and the raw value the package's DSL walker reads from its block, which keeps the
steps and regulatory sites as written. It fills `_testhelper_MechanismTestSpec.raw`.
"""
macro _testhelper_with_raw(call)
    raw = _testhelper_mechanism_call(call, "@_testhelper_with_raw")
    esc(:(($call, $raw)))
end

# Every declared substrate and product appears in some step: some step takes it up or
# gives it off. The constructor rejects a mechanism that declares a reactant no step
# exchanges, so this checks that the test helpers' reader (`_testhelper_graph`) reads
# every exchange.
function _testhelper_assert_mechanism_invariants(m)
    g = _testhelper_graph(m)
    appearing = Set(x for s in g.steps for x in [s.consumed; s.released])
    for x in [g.substrates; g.products]
        x in appearing || error("declared substrate/product $x appears in no step")
    end
    nothing
end

"""One `_StepParameter` per slot of step `k` of `m`'s catalytic graph, in the inactive
conformation when `inactive`."""
function _testhelper_step_parameters(m, k, inactive = false)
    re = m.catalytic.steps[k].rapid_equilibrium
    [EnzymeRates.Derivation._StepParameter(k, slot, inactive) for slot in 1:(re ? 1 : 2)]
end

"""The fitted rate constants of `m`, the constants of steady-state steps, which a common
factor scales: the names of `parameters(m)` that start `k_`, the prefix only a rate
constant's name takes (a rapid-equilibrium step's and a regulator's constants start `K_`,
and the allosteric constant is `L`)."""
_testhelper_steady_state_names(m) =
    Tuple(k for k in parameters(m) if startswith(String(k), "k_"))

"""
The parameter Symbols of each edge's constants in conformation `state` of `m` — `[K]` at
rapid equilibrium, `[kf, kr]` at steady state — as the joint solve names its columns
(`_constant_columns`): `names[k]` for edge `k` of the state's law
(`steps_running_in_allosteric_conformations`; every edge for `:None`), empty for every other
edge. `state` is `:None` for a plain mechanism and `:A` or `:I` for an allosteric one; an
inactive constant reads its own column when its group has one, so an `:EqualAI` group's
constants take their one shared name in both.
"""
function _testhelper_edge_names(m, state::Symbol,
                                cols = EnzymeRates.Derivation._constant_columns(m))
    cm = m.catalytic
    runs = EnzymeRates.Mechanisms.steps_running_in_allosteric_conformations(m)
    mask = state === :I ? runs.inactive : runs.active
    index = Dict(c => i for (i, c) in enumerate(cols.columns))
    P = EnzymeRates.Derivation._StepParameter
    column(k, slot) = get(() -> index[P(k, slot, false)], index, P(k, slot, state === :I))
    [mask[k] ? Symbol[cols.names[column(k, slot)]
                      for slot in 1:(cm.steps[k].rapid_equilibrium ? 1 : 2)] :
               Symbol[]
     for k in eachindex(cm.steps)]
end

"""Whether the mechanism `m` is allosteric: its kinetic groups carry allosteric states."""
_testhelper_is_allosteric(m) = !isempty(m.allosteric.allosteric_states)

"""The plain mechanism of the catalytic scheme `c`, or of the catalytic scheme of the
mechanism `m`."""
_testhelper_plain_of(c::EnzymeRates.Mechanisms.CatalyticScheme) =
    EnzymeRates.Mechanism(c, EnzymeRates.Mechanisms.Allostery(
        Symbol[], 1, EnzymeRates.Mechanisms.RegulatorySite[]))
_testhelper_plain_of(m::EnzymeRates.Mechanism) = _testhelper_plain_of(m.catalytic)

"""The plain mechanism whose catalytic scheme has these fields, built and checked by the
constructors (`CatalyticScheme`, `Mechanism`)."""
_testhelper_plain_mechanism(metabolites, forms, substrates, products, steps) =
    _testhelper_plain_of(
        EnzymeRates.Mechanisms.CatalyticScheme(metabolites, forms, substrates, products,
                                               steps))

"""The canonical catalytic scheme of the declared names, forms and steps of `raw`, the DSL
walker's value (`raw_mechanism`) or `_testhelper_written`'s, built by the constructor; its
steps keep their written kinetic group labels."""
_testhelper_scheme(raw::NamedTuple) =
    EnzymeRates.Mechanisms.CatalyticScheme(
        [raw.substrates; raw.products; raw.modifiers], copy(raw.forms),
        collect(eachindex(raw.substrates)),
        collect(length(raw.substrates) .+ eachindex(raw.products)), copy(raw.steps))

"""
How the written steps of `raw` (the DSL walker's value, `raw_mechanism`, or
`_testhelper_written`'s) land in the catalytic scheme `c` they build: `edge_of[i]`, the
stored step that written step `i` became, and `flipped[i]`, whether it is stored against
its writing. A written step matches the stored step with its forms' and metabolites'
names, read either way round.
"""
function _testhelper_stored_steps(raw::NamedTuple,
                                  c::EnzymeRates.Mechanisms.CatalyticScheme)
    mets = [raw.substrates; raw.products; raw.modifiers]
    stored = [(c.enzyme_forms[e.from], c.enzyme_forms[e.to],
               sort(c.metabolites[e.taken_up]), sort(c.metabolites[e.given_off]))
              for e in c.steps]
    edge_of, flipped = Int[], Bool[]
    for e in raw.steps
        f, t = raw.forms[e.from], raw.forms[e.to]
        up, off = sort(mets[e.taken_up]), sort(mets[e.given_off])
        k = findfirst(==((f, t, up, off)), stored)
        push!(flipped, k === nothing)
        push!(edge_of, something(k, findfirst(==((t, f, off, up)), stored)))
    end
    (; edge_of, flipped)
end

"""`m` written as the DSL walker writes a block (`raw_mechanism`): its substrates,
products, modifiers, forms and steps, each step labelled by its kinetic group, and for an
allosteric mechanism the tag of each group, the multiplicity and the regulatory sites. The
metabolites come in stored order, substrates, then products, then modifiers, as the
walker's index them. Every vector is fresh."""
function _testhelper_written(m::EnzymeRates.Mechanism)
    c, a = m.catalytic, m.allosteric
    reactant = [c.substrates; c.products]
    (; substrates = c.metabolites[c.substrates], products = c.metabolites[c.products],
     modifiers = c.metabolites[[i for i in eachindex(c.metabolites) if !(i in reactant)]],
     forms = copy(c.enzyme_forms), steps = copy(c.steps),
     allosteric_states = copy(a.allosteric_states), oligomeric_state = a.oligomeric_state,
     regulatory_sites = copy(a.regulatory_sites))
end

"""The graph that `raw`, a value of the DSL walker (`raw_mechanism`) or of
`_testhelper_written`, writes, built and checked by the constructors (`_construct`)."""
_testhelper_build(raw::NamedTuple) = EnzymeRates.DSL._construct(raw)

"""Step `e` written the other way round: its ends swapped, and what it takes up and gives
off swapped."""
_testhelper_turned(e::EnzymeRates.Mechanisms.Step) =
    EnzymeRates.Mechanisms.Step(e.to, e.from, e.given_off, e.taken_up,
                                e.rapid_equilibrium, e.kinetic_group)

"""Each kinetic group's steps of the catalytic scheme `c`, in step order, by the steps'
`kinetic_group` labels."""
_testhelper_group_members(c::EnzymeRates.Mechanisms.CatalyticScheme) =
    [findall(e -> e.kinetic_group == g, c.steps)
     for g in 1:maximum(e -> e.kinetic_group, c.steps; init = 0)]

"""The mechanism with the catalytic scheme of the plain mechanism `m`, the allosteric state
`states[g]` for its kinetic group `g` (numbered as `_testhelper_group_members` gives them),
the oligomeric state `oligomeric_state` and no regulatory site. It calls the `Mechanisms`
constructors alone, so a testset can list a move's expected children without the code
under test."""
_testhelper_with_states(m, states; oligomeric_state = 1) =
    EnzymeRates.Mechanism(m.catalytic,
                          EnzymeRates.Mechanisms.Allostery(
                              collect(Symbol, states), oligomeric_state,
                              EnzymeRates.Mechanisms.RegulatorySite[]))

"""The index of the metabolite named `x` among the metabolites of the catalytic scheme
`c`."""
_testhelper_metabolite(c::EnzymeRates.Mechanisms.CatalyticScheme, x::Symbol) =
    only(findall(==(x), c.metabolites))

"""The graph whose Sig (`Derivation._sig_of`) is `sig`, decoded without specializing on
the Sig's type, as a compiled law's generated methods decode it."""
Base.@nospecializeinfer _testhelper_decode(@nospecialize(sig)) =
    EnzymeRates.Derivation._mechanism_from_sig(sig)

"""The rapid-equilibrium flag of each step of the mechanism or catalytic scheme `m`."""
_testhelper_flags(c::EnzymeRates.Mechanisms.CatalyticScheme) =
    BitVector(e.rapid_equilibrium for e in c.steps)
_testhelper_flags(m::EnzymeRates.Mechanism) = _testhelper_flags(m.catalytic)

"""Whether the mechanism `x` reads back from the text `show` prints for it
(`DSL.parse_mechanism`) as itself."""
_testhelper_reads_back(x) = EnzymeRates.DSL.parse_mechanism(sprint(show, x)) == x

"""
    _testhelper_graph(m) -> NamedTuple

`m` as the test helpers read it, a `NamedTuple`: `forms`, each
form's name (`Vector{String}`, stored order); `steps`, one `NamedTuple` per step, group by
group, each group in edge order, in stored direction, with `from` and `to` (form
positions), `consumed` and `released` (metabolite names), `rapid_equilibrium`, `group`,
and `names` and `inactive_names`, the package names of its constants in the active (or
only) and the inactive conformation (empty for a step the inactive law does not keep);
`tags`; `inactive` and `active`, which steps the inactive and the active law keep (every
step of a plain mechanism is active);
`oligomeric_state`; `sites`, each `(; multiplicity, ligands, allosteric_states)`;
`substrates`, `products` and `modifiers`, by name. A plain mechanism has no tags, no
inactive conformation (`inactive` and every `inactive_names` empty), no sites and
`oligomeric_state` `nothing`. Forms come in the stored order: free E first, then by name.
"""
function _testhelper_graph(m)
    allo = _testhelper_is_allosteric(m)
    cm = m.catalytic
    kept = EnzymeRates.Derivation._kept_members(m)
    tags = copy(m.allosteric.allosteric_states)
    # The edges group by group, each group's in edge order, as the derivation reads them.
    edges = EnzymeRates.Derivation._flat_edges(cm)
    _testhelper_names(k, inactive) =
        Symbol[EnzymeRates.Derivation._name(p, m, kept)
               for p in _testhelper_step_parameters(m, k, inactive)]
    # The active law keeps the steps outside :OnlyI groups on forms they join to free E.
    runs = EnzymeRates.Mechanisms.steps_running_in_allosteric_conformations(m)
    in_law, in_active = allo ? (runs.inactive, runs.active) :
                        (falses(length(cm.steps)), trues(length(cm.steps)))
    steps = map(edges) do k
        e = cm.steps[k]
        g = e.kinetic_group
        shared = allo && tags[g] === :EqualAI
        (from = e.from, to = e.to,
         consumed = cm.metabolites[e.taken_up], released = cm.metabolites[e.given_off],
         rapid_equilibrium = e.rapid_equilibrium, group = g,
         names = _testhelper_names(k, false),
         inactive_names = in_law[k] ? _testhelper_names(k, !shared) : Symbol[])
    end
    sites = [(multiplicity = site.multiplicity,
              ligands = copy(site.ligands),
              allosteric_states = copy(site.allosteric_states))
             for site in m.allosteric.regulatory_sites]
    reactant = [cm.substrates; cm.products]
    (forms = String.(cm.enzyme_forms), steps, tags,
     inactive = Int[j for (j, k) in enumerate(edges) if in_law[k]],
     active = Int[j for (j, k) in enumerate(edges) if in_active[k]],
     oligomeric_state = allo ? m.allosteric.oligomeric_state : nothing,
     sites, substrates = cm.metabolites[cm.substrates],
     products = cm.metabolites[cm.products],
     modifiers = cm.metabolites[[i for i in eachindex(cm.metabolites) if !(i in reactant)]])
end

"""The name of every step constant of the plain mechanism `m`, fitted or dependent: each
step's constants as the naming chokepoint renders them."""
_testhelper_step_constant_names(m) =
    Set(x for s in _testhelper_graph(m).steps for x in s.names)

# The names of a mechanism's substrates and products, and of its regulators: the
# modifiers a plain mechanism's steps bind.
_testhelper_substrates(m) = _testhelper_graph(m).substrates
_testhelper_products(m) = _testhelper_graph(m).products
_testhelper_regulators(m::EnzymeRates.Mechanism) = _testhelper_graph(m).modifiers

"""
The `reference` of a relative-mode problem on the rate table `data` (a `NamedTuple` of
columns or a `DataFrame`): one anchor, row `row`'s concentrations — every column but
`group` and `Rate` — `=>` its `Rate`.
"""
function _testhelper_row_reference(data; row = 1)
    names = Tuple(k for k in propertynames(data) if k ∉ (:group, :Rate))
    [NamedTuple{names}(Tuple(Float64(getproperty(data, k)[row]) for k in names)) =>
         Float64(data.Rate[row])]
end

"""Random fitted constants of `m` by name (`parameters(m)`), then a random `Keq`, each
drawn between 0.1 and 10: `(params, Keq)`."""
function _testhelper_random_independent_params(m; rng=Random.default_rng())
    fp = parameters(m)
    params = NamedTuple{fp}(Tuple(0.1 + 9.9 * rand(rng) for _ in fp))
    params, 0.1 + 9.9 * rand(rng)
end

"""
Random fitted constants of `m` and a random `Keq` (`_testhelper_random_independent_params`),
then random concentrations of `met_names`, each between 0.1 and 10, and every constant of
the law, the fitted ones merged with their dependents, for the reference comparisons:
`(params, Keq, concs, all_params)`.
"""
function _testhelper_random_independent_params_concs(
    m, met_names::Vector{Symbol}; rng=Random.default_rng()
)
    params, Keq = _testhelper_random_independent_params(m; rng)
    conc_vals = Tuple(0.1 + 9.9 * rand(rng) for _ in met_names)
    concs = NamedTuple{Tuple(met_names)}(conc_vals)
    all_params = merge(params, dependent_parameter_values(m, params, Keq))
    return params, Keq, concs, all_params
end

"""
Test that `m` stores its steps in the direction the reaction graph gives: `m` written
back as forms and steps (`_testhelper_written`), each step as stored, builds a scheme that
turns no step, and writing every step the other way round, in the reverse order, builds
the same mechanism.
"""
function _testhelper_check_stored_orientation(m)
    raw = _testhelper_written(m)
    @test _testhelper_scheme(raw).steps == m.catalytic.steps
    @test _testhelper_build((; raw..., steps = reverse(_testhelper_turned.(raw.steps)))) ==
          m
end

# ── Exact steady-state oracle ───────────────────────────────────────────────

"""
    _testhelper_dependent_param_exprs(s) -> (dep, indep)

The joint solve `s` as expressions: `dep` maps each dependent constant that is its class's
kept member to `Keq^q · Π independent^e` with rational exponents (`_testhelper_power_expr`;
the empty product is `1.0`); `indep` is `Tuple(s.fitted)`. A kinetic group's other members
equal the kept one and add no entry. Given a mechanism, it renders that mechanism's solve
(`EnzymeRates.Derivation._solve`).
"""
function _testhelper_dependent_param_exprs(s::EnzymeRates.Derivation._Solve)
    dep = Dict{Symbol, Union{Symbol, Expr, Float64}}()
    for d in s.dependents
        d.label === :kinetic_group && continue
        dep[s.names[d.col]] =
            _testhelper_power_expr(d.keq, [(s.names[f], e) for (f, e) in d.factors])
    end
    dep, Tuple(s.fitted)
end
_testhelper_dependent_param_exprs(@nospecialize(m)) =
    _testhelper_dependent_param_exprs(EnzymeRates.Derivation._solve(m))

"""
    _testhelper_power_expr(keq_exp::Rational, factors)

Renders a dependent constant's power product `Keq^keq_exp · Π k_i^exp_i`, from
`factors`, an iterable of `(k_i, exp_i)` pairs, as an expression for
`_testhelper_dependent_param_exprs`. A fractional exponent is an exact `Rational{Int}`
literal. The empty product is the Float64 `1.0`: a constant that thermodynamics pins to 1.
"""
function _testhelper_power_expr(keq_exp::Rational, factors)
    _testhelper_factor(sym, exp) = exp == 1 ? sym : exp == -1 ? :(1 / $sym) :
        !isinteger(exp) ? :($sym ^ $(Rational{Int}(exp))) :
        exp > 0 ? :($sym ^ $(Int(exp))) : :(1 / $sym ^ $(Int(-exp)))
    terms = Any[]
    keq_exp != 0 && push!(terms, _testhelper_factor(:Keq, keq_exp))
    # Sort factors by name so the expression is content-canonical, independent of the
    # order elimination collected them.
    for (sym, exp) in sort(collect(factors); by = x -> string(first(x)))
        exp != 0 && push!(terms, _testhelper_factor(sym, exp))
    end
    isempty(terms) ? 1.0 : length(terms) == 1 ? only(terms) : Expr(:call, :*, terms...)
end

"""
`m` with one catalytic subunit: an allosteric mechanism rebuilt with oligomeric state 1,
whose MWC law is the exact steady state of one protomer; a plain mechanism unchanged.
"""
_testhelper_single_subunit(m::EnzymeRates.Mechanism) =
    !_testhelper_is_allosteric(m) ? m :
    EnzymeRates.Mechanism(m.catalytic,
                          EnzymeRates.Mechanisms.Allostery(
                              copy(m.allosteric.allosteric_states), 1,
                              m.allosteric.regulatory_sites))

"""Whether `s`, a step of `_testhelper_graph`, is a binding: it takes up one metabolite and
gives off none."""
_testhelper_is_binding(s) = length(s.consumed) == 1 && isempty(s.released)

"""Whether `s`, a step of `_testhelper_graph`, is an isomerization: it takes up and gives
off nothing."""
_testhelper_is_iso(s) = isempty(s.consumed) && isempty(s.released)

"""The steps of `g` (`_testhelper_graph`) kinetic group by kinetic group, in group
order."""
_testhelper_groups(g) = [[s for s in g.steps if s.group == k]
                         for k in unique(s.group for s in g.steps)]

"""The first step of each kinetic group of `g` (`_testhelper_graph`), in group order."""
_testhelper_first_steps(g) = first.(_testhelper_groups(g))

"""
    _testhelper_re_segments(g, kept = trues(length(g.steps))) -> (segments, extras)

The rapid-equilibrium segments of `g` (`_testhelper_graph`) over the steps `kept` keeps,
read off its steps alone: `segments`, each segment's forms breadth-first from its first
form (each form's rapid-equilibrium steps in step order), the segments in the order of
their first forms; `extras`, for each form some kept step touches, in form order, how many
more of each metabolite name it carries than the lowest form of its segment, the names it
carries no more of left out. Rapid equilibrium fixes the ratio of two forms of a segment
as a monomial, one factor per metabolite bound or released between them.
"""
function _testhelper_re_segments(g, kept = trues(length(g.steps)))
    nf = length(g.forms)
    present = falses(nf)
    adjacent = [Tuple{Int, Dict{Symbol, Int}}[] for _ in 1:nf]
    for (j, s) in enumerate(g.steps)
        kept[j] || continue
        present[s.from] = present[s.to] = true
        s.rapid_equilibrium || continue
        change = Dict{Symbol, Int}()
        foreach(x -> change[x] = get(change, x, 0) + 1, s.consumed)
        foreach(x -> change[x] = get(change, x, 0) - 1, s.released)
        push!(adjacent[s.from], (s.to, change))
        push!(adjacent[s.to], (s.from, Dict(x => -n for (x, n) in change)))
    end
    exponent = [Dict{Symbol, Int}() for _ in 1:nf]
    reached = falses(nf)
    segments = Vector{Int}[]
    for root in findall(present)
        reached[root] && continue
        reached[root] = true
        segment = [root]
        i = 1
        while i <= length(segment)
            u = segment[i]
            i += 1
            for (v, change) in adjacent[u]
                reached[v] && continue
                reached[v] = true
                exponent[v] = mergewith(+, exponent[u], change)
                push!(segment, v)
            end
        end
        for x in union(Set{Symbol}(), (keys(exponent[f]) for f in segment)...)
            lowest = minimum(get(exponent[f], x, 0) for f in segment)
            foreach(f -> exponent[f][x] = get(exponent[f], x, 0) - lowest, segment)
        end
        push!(segments, segment)
    end
    segments, [filter(p -> p.second > 0, exponent[f]) for f in findall(present)]
end

"""The text of `s`, a step of `g` (`_testhelper_graph`), each side its form's name and its
metabolites' names, a modifier copy by its reactant's name: `"E + S ⇌ ES"`,
`"ES <--> EP"`, `"ES + P ⇌ EPmodS"`."""
_testhelper_step_text(g, s) =
    join([g.forms[s.from]; String.(s.consumed)], " + ") *
    (s.rapid_equilibrium ? " ⇌ " : " <--> ") *
    join([g.forms[s.to]; String.(s.released)], " + ")

"""Edge `k` of the catalytic graph of `m`, a mechanism or a catalytic scheme, as text, in
its stored direction, each side its form's name and the names of the metabolites the edge
takes up or gives off there, in name order: `"E + S ⇌ ES"`, `"EA + B <--> EQ + P"`."""
_testhelper_edge_text(m::EnzymeRates.Mechanism, k::Int) =
    _testhelper_edge_text(m.catalytic, k)
function _testhelper_edge_text(g::EnzymeRates.Mechanisms.CatalyticScheme, k::Int)
    e = g.steps[k]
    side(f, list) = join([String(g.enzyme_forms[f]); sort(String.(g.metabolites[list]))],
                         " + ")
    side(e.from, e.taken_up) * (e.rapid_equilibrium ? " ⇌ " : " <--> ") *
        side(e.to, e.given_off)
end

"""The edge of the catalytic graph of `m`, a mechanism or a catalytic scheme, whose text
(`_testhelper_edge_text`) is `text`."""
_testhelper_edge(m::EnzymeRates.Mechanism, text) = _testhelper_edge(m.catalytic, text)
_testhelper_edge(g::EnzymeRates.Mechanisms.CatalyticScheme, text) =
    only(k for k in eachindex(g.steps) if _testhelper_edge_text(g, k) == text)

"""
    _testhelper_consistent_point(m, rng) -> (; vals, Keq, active, inactive, L, K, kf)

A thermodynamically consistent parameter point of `m`, built from free energies and so
independent of the package's thermodynamic solve. Each enzyme form has a free energy in
each conformation and each metabolite one; a step's association constant is
`exp(g_from + Σ g_consumed − g_to − Σ g_released)`, so every cycle multiplies to `Keq^n`.
The free energies are projected so that the steps of a kinetic group share their
constants (their metabolites cancel) and, in an allosteric mechanism, an `:EqualAI` step
has one constant in both conformations. A steady-state class draws one forward rate.

`vals` maps the name of every step constant of the law (`names`, and `inactive_names` of
the inactive law's steps, in `_testhelper_graph`), every regulator constant and `L` to its
value. `active[j]` for the active law's steps (and `inactive[j]` for the inactive law's)
holds a step of `_testhelper_graph` as `(step, Ka, kf)`, `kf === nothing` for a
rapid-equilibrium step.

`K[k, c]` is edge `k`'s equilibrium constant in its stored direction in conformation `c`
and `kf[k, c]`, for a steady-state edge, its forward rate, for every edge of the
catalytic graph, the ones either conformation's law deletes or prunes included; a plain
mechanism repeats column 1 in column 2. The law's constants are among them.
"""
function _testhelper_consistent_point(m, rng)
    g = _testhelper_graph(m)
    allo = g.oligomeric_state !== nothing
    mets = unique!([g.substrates; g.products; g.modifiers])
    nf, nconf = length(g.forms), allo ? 2 : 1
    mi = Dict(x => nconf * nf + i for (i, x) in enumerate(mets))
    n = nconf * nf + length(mets)
    # The form part of step s's free-energy drop in conformation c (1 or 2).
    function _testhelper_drop(c, s)
        v = zeros(BigFloat, n)
        v[(c - 1) * nf + s.from] += 1
        v[(c - 1) * nf + s.to] -= 1
        v
    end
    tag(k) = allo ? g.tags[k] : :None
    ties = Vector{BigFloat}[]
    for (j, s) in enumerate(g.steps)
        j1 = findfirst(t -> t.group == s.group, g.steps)
        s1 = g.steps[j1]
        # Each conformation's copy of an excluded step is a class of its own: no
        # conformation-1 tie for :OnlyI, no conformation-2 tie for :OnlyA.
        j == j1 || tag(s.group) === :OnlyI ||
            push!(ties, _testhelper_drop(1, s) - _testhelper_drop(1, s1))
        allo || continue
        tag(s.group) in (:NonequalAI, :OnlyI) && j != j1 &&
            push!(ties, _testhelper_drop(2, s) - _testhelper_drop(2, s1))
        tag(s.group) === :EqualAI &&
            push!(ties, _testhelper_drop(2, s) - _testhelper_drop(1, s))
    end
    basis = Vector{BigFloat}[]
    for v in ties
        for b in basis; v = v - (b' * v) * b; end
        nv = sqrt(v' * v)
        nv > big(10)^-30 && push!(basis, v / nv)
    end
    u = BigFloat[4 * big(rand(rng)) - 2 for _ in 1:n]
    for b in basis; u = u - (b' * u) * b; end
    gm(x) = u[mi[x]]
    Keq = exp(sum(gm, g.substrates) - sum(gm, g.products))
    vals = Dict{Symbol, BigFloat}()
    kf_of = Dict{Symbol, BigFloat}()
    function _testhelper_conformation_steps(c, inactive)
        out = []
        for (j, s) in enumerate(g.steps)
            j ∉ (inactive ? g.inactive : g.active) && continue
            Ka = exp(u[(c - 1) * nf + s.from] + sum(gm, s.consumed; init = big(0)) -
                     u[(c - 1) * nf + s.to] - sum(gm, s.released; init = big(0)))
            names = inactive ? s.inactive_names : s.names
            if s.rapid_equilibrium
                vals[only(names)] = _testhelper_is_binding(s) ? 1 / Ka : Ka
                push!(out, (s, Ka, nothing))
            else
                kf = get!(() -> exp(4 * big(rand(rng)) - 2), kf_of, names[1])
                vals[names[1]] = kf
                vals[names[2]] = kf / Ka
                push!(out, (s, Ka, kf))
            end
        end
        out
    end
    active = _testhelper_conformation_steps(1, false)
    inactive = allo ? _testhelper_conformation_steps(2, true) : []
    L = big(0)
    if allo
        L = exp(4 * big(rand(rng)) - 2)
        vals[:L] = L
        for K in [_testhelper_regulator_constants(m, :A);
                  _testhelper_regulator_constants(m, :I)]
            vals[K] = exp(4 * big(rand(rng)) - 2)
        end
    end
    # Every edge's equilibrium constant in both conformations and, for a steady-state
    # edge, its forward rate: the law's own where the law holds the edge, an `:EqualAI`
    # edge's active one, and otherwise one draw per kinetic group and conformation (each
    # member of a group in the conformation that excludes it its own: an `:OnlyA`
    # group's in the inactive conformation, an `:OnlyI` group's in the active one). The
    # well-posedness oracles read these for the edges either conformation's law deletes or
    # prunes.
    # (`forward` holds the forward rates: a local named `kf` would be the one the closure
    # `_testhelper_conformation_steps` assigns.)
    cm = m.catalytic
    flat = EnzymeRates.Derivation._flat_edges(cm)
    K = ones(BigFloat, length(cm.steps), 2)
    forward = ones(BigFloat, length(cm.steps), 2)
    rates = Dict{Tuple{Int, Int}, BigFloat}()
    for c in 1:nconf, s in g.steps
        names = c == 1 || tag(s.group) === :EqualAI ? s.names : s.inactive_names
        s.rapid_equilibrium || isempty(names) || !haskey(vals, names[1]) ||
            (rates[(s.group, c)] = vals[names[1]])
    end
    for c in 1:nconf, (j, s) in enumerate(g.steps)
        k = flat[j]
        K[k, c] = exp(u[(c - 1) * nf + s.from] + sum(gm, s.consumed; init = big(0)) -
                      u[(c - 1) * nf + s.to] - sum(gm, s.released; init = big(0)))
        s.rapid_equilibrium && continue
        key = _testhelper_excludes(m, k, c) ? (-k, c) : (s.group, c)
        forward[k, c] = get!(() -> exp(4 * big(rand(rng)) - 2), rates, key)
    end
    allo || (K[:, 2] .= K[:, 1]; forward[:, 2] .= forward[:, 1])
    (; vals, Keq, active, inactive, L, K, kf = forward)
end

"""
    _testhelper_steady_state_rate(m, point, concs; Λ = big(10)^30, flip = 1, occupancy = 0)

The exact steady-state rate per enzyme of the mass-action network of `m` at the constants
of `point` (`_testhelper_consistent_point`) and the concentrations `concs`, in 256-bit
BigFloat: the net consumption of the first substrate. Each rapid-equilibrium step runs
as a fast pair at rate scale `Λ`, so the steady state approaches the rapid-equilibrium
limit with a relative error of about 1/Λ times the spread of the constants. An allosteric
mechanism (one catalytic subunit) adds the inactive conformation's forms and steps and one
flip between the two copies of form `flip`, free E unless a test asks for another, at
equilibrium ratio `L` times the ratio of the conformations' regulatory-site factors. Errors
when the network is disconnected, since its steady state is then not unique. With
`occupancy`, it returns instead the steady-state fraction of the enzyme in active form
`occupancy`.
"""
function _testhelper_steady_state_rate(m, point, concs::AbstractDict; Λ = big(10)^30,
                                       flip::Int = 1, occupancy::Int = 0)
    setprecision(BigFloat, 256) do
        g = _testhelper_graph(m)
        node = Dict{Tuple{Symbol, Int}, Int}()
        id(c, f) = get!(node, (c, f), length(node) + 1)
        x1 = first(g.substrates)
        edges = Tuple{Int, Int, BigFloat, BigFloat, Int}[]
        for (c, list) in ((:A, point.active), (:I, point.inactive)), (s, Ka, kf) in list
            f, r = kf === nothing ? (Λ, Λ / Ka) : (kf, kf / Ka)
            rf = f * prod((concs[x] for x in s.consumed); init = big(1))
            rr = r * prod((concs[x] for x in s.released); init = big(1))
            ω = count(==(x1), s.consumed) - count(==(x1), s.released)
            push!(edges, (id(c, s.from), id(c, s.to), rf, rr, ω))
        end
        if g.oligomeric_state !== nothing
            push!(edges, (id(:A, flip), id(:I, flip),
                          _testhelper_flip_ratio(m, point, concs), big(1), 0))
        end
        n = length(node)
        reached, frontier = Set([1]), [1]
        while !isempty(frontier)
            u = pop!(frontier)
            for (a, b, _, _, _) in edges, (p, q) in ((a, b), (b, a))
                p == u && q ∉ reached && (push!(reached, q); push!(frontier, q))
            end
        end
        length(reached) == n ||
            error("_testhelper_steady_state_rate: the network of $n enzyme forms is " *
                  "disconnected, so its steady state is not unique")
        M = zeros(BigFloat, n, n)
        for (a, b, rf, rr, _) in edges
            M[b, a] += rf; M[a, a] -= rf; M[a, b] += rr; M[b, b] -= rr
        end
        M[n, :] .= 1
        rhs = zeros(BigFloat, n); rhs[n] = 1
        x = M \ rhs
        occupancy == 0 || return x[node[(:A, occupancy)]]
        sum((ω * (rf * x[a] - rr * x[b]) for (a, b, rf, rr, ω) in edges); init = big(0))
    end
end

"""
The rate law of `m` per enzyme, evaluated in 256-bit BigFloat from its derived law
(`EnzymeRates.Derivation._memo_law`) at the parameter values `params` (by name: the fitted
constants, `Keq` and, for an allosteric mechanism, `L` and the regulator constants) and the
concentrations `concs`. `m` is read as it is, without the guard, so the oracles can
evaluate the law of a mechanism the guard rejects, provided its active conformation runs a
step. A law that is 0/0 on a face gives NaN there.
"""
function _testhelper_law_value(m, params::AbstractDict, concs::AbstractDict)
    setprecision(BigFloat, 256) do
        env = Dict{Symbol, BigFloat}(k => BigFloat(v) for (k, v) in params)
        for (k, v) in concs
            env[k] = BigFloat(v)
        end
        _testhelper_evaluate_law(EnzymeRates.Derivation._memo_law(m), env)
    end
end

"""
    _testhelper_law_inputs(m, fitted, rng) -> (point, concs, params)

What a check of a rate law against an oracle reads, drawn from `rng` in this order: a
consistent point of the concrete mechanism `m` at 256 bits (`_testhelper_consistent_point`),
then each metabolite's concentration, log-uniform between e^-1.5 and e^1.5, in
`metabolites(m)` order. `params` holds the point's values of the fitted constants `fitted`
and its `Keq`, the law's inputs.
"""
function _testhelper_law_inputs(m, fitted, rng)
    point = setprecision(() -> _testhelper_consistent_point(m, rng), BigFloat, 256)
    concs = Dict{Symbol, BigFloat}(x => exp(3 * big(rand(rng)) - big(1.5))
                                   for x in EnzymeRates.metabolites(m))
    params = Dict{Symbol, BigFloat}(k => point.vals[k] for k in fitted)
    params[:Keq] = point.Keq
    point, concs, params
end

"""
    _testhelper_float64_inputs(fitted, params, concs, mets) -> (c64, p64, keq64)

The Float64 arguments of a compiled rate law (`compile_rate_equation`) at a draw of
`_testhelper_law_inputs`, in its order: the concentrations of the metabolites `mets`, the
fitted constants `fitted`, and `Keq`.
"""
function _testhelper_float64_inputs(fitted, params, concs, mets)
    c64 = NamedTuple{Tuple(mets)}(Tuple(Float64(concs[x]) for x in mets))
    p64 = NamedTuple{Tuple(fitted)}(Float64.(getindex.(Ref(params), fitted)))
    c64, p64, Float64(params[:Keq])
end

"""
Check that the rate law of `m` equals the exact steady state of its mass-action network
(`_testhelper_steady_state_rate`) to `rtol` at `n_points` consistent points
(`_testhelper_consistent_point`). The law reads the point's fitted constants and computes
its dependents from them, so a wrong dependent shows as a mismatch. The compiled rate law
(`compile_rate_equation`) is checked too, in Float64 to 1e-8, and with `bigfloat` also with
256-bit BigFloat inputs, to `rtol`. An allosteric mechanism is checked with one catalytic
subunit.
"""
function _testhelper_check_law_against_oracle(m; n_points = 3, seed = 1,
                                              bigfloat = false, rtol = big(10)^-20)
    rng = Random.MersenneTwister(seed)
    one_subunit = _testhelper_single_subunit(m)
    fitted = _testhelper_dependent_param_exprs(one_subunit)[2]
    mets = Tuple(EnzymeRates.metabolites(one_subunit))
    rate = compile_rate_equation(one_subunit)
    for _ in 1:n_points
        point, concs, params = _testhelper_law_inputs(one_subunit, fitted, rng)
        oracle = _testhelper_steady_state_rate(one_subunit, point, concs)
        @test abs(_testhelper_law_value(one_subunit, params, concs) - oracle) <=
              rtol * abs(oracle)
        c64, p64, keq64 = _testhelper_float64_inputs(fitted, params, concs, mets)
        @test isapprox(rate(c64, p64, keq64), Float64(oracle); rtol = 1e-8)
        bigfloat || continue
        pbig = NamedTuple{Tuple(fitted)}(getindex.(Ref(params), fitted))
        cbig = NamedTuple{mets}(Tuple(concs[x] for x in mets))
        @test abs(rate(cbig, pbig, point.Keq) - oracle) <= rtol * abs(oracle)
    end
end

# ── Detailed balance, declared dimension and populations ────────────────────

"""
    _testhelper_detailed_balance(m, rng) -> Vector{BigFloat}

Detailed-balance residuals of `m`'s derived law (`EnzymeRates.Derivation._law`) at a random
parameter point, in 256-bit BigFloat: the law's value at equilibrium concentrations (the
first product scaled so that Π[P]/Π[S] = Keq) over its value with that product ten times
lower, then, for an allosteric mechanism, the same ratio of `H·Q` for each conformation
whose `Q` is not zero. Each is zero in exact arithmetic when the law satisfies every Haldane
and Wegscheider relation. `m` is read without the guard, so a law the guard rejects is
checked too.
"""
function _testhelper_detailed_balance(m, rng)
    setprecision(BigFloat, 256) do
        s = EnzymeRates.Derivation._solve(m)
        L = EnzymeRates.Derivation._law(m, s)
        params = Dict{Symbol, BigFloat}(k => exp(4 * big(rand(rng)) - 2) for k in s.fitted)
        params[:Keq] = exp(4 * big(rand(rng)) - 2)
        g = _testhelper_graph(m)
        subs, prods = g.substrates, g.products
        concs = Dict{Symbol, BigFloat}(x => exp(2 * big(rand(rng)) - 1)
                                       for x in EnzymeRates.metabolites(m))
        p1 = first(prods)
        concs[p1] = params[:Keq] * prod(concs[x] for x in subs) /
                    prod((concs[x] for x in prods if x != p1); init = big(1))
        off = copy(concs)
        off[p1] /= 10
        at, below = merge(params, concs), merge(params, off)
        ratios = BigFloat[abs(_testhelper_evaluate_law(L, at)) /
                          abs(_testhelper_evaluate_law(L, below))]
        L isa EnzymeRates.Derivation._AlloLaw || return ratios
        for C in (L.active, L.inactive)
            iszero(C.Q) && continue
            h(env) = _testhelper_poly_value(C.H, C.vars, env)
            q(env) = _testhelper_poly_value(C.Q, C.vars, env)
            push!(ratios, abs(h(at) * q(at)) / abs(h(below) * q(below)))
        end
        ratios
    end
end

"""The rank of an integer matrix, by exact elimination over the rationals."""
function _testhelper_rank(A::AbstractMatrix{<:Integer})
    R = Rational{BigInt}.(A)
    rank = 0
    for c in axes(R, 2)
        p = findfirst(i -> !iszero(R[i, c]), (rank + 1):size(R, 1))
        p === nothing && continue
        p += rank
        R[rank + 1, :], R[p, :] = R[p, :], R[rank + 1, :]
        for i in (rank + 2):size(R, 1)
            iszero(R[i, c]) || (R[i, :] .-= (R[i, c] / R[rank + 1, c]) .* R[rank + 1, :])
        end
        rank += 1
    end
    rank
end

"""A basis of the cycle space of the step graph of `g` (`_testhelper_graph`): one integer
vector over its steps (each counted in its stored direction) per independent cycle, from
the null space of the form-by-step incidence matrix."""
function _testhelper_cycle_basis(g)
    R = zeros(Rational{BigInt}, length(g.forms), length(g.steps))
    for (j, s) in enumerate(g.steps)
        R[s.from, j] -= 1
        R[s.to, j] += 1
    end
    pivots = Int[]
    for c in axes(R, 2)
        r = length(pivots) + 1
        p = findfirst(i -> !iszero(R[i, c]), r:size(R, 1))
        p === nothing && continue
        p += r - 1
        R[r, :], R[p, :] = R[p, :], R[r, :]
        R[r, :] ./= R[r, c]
        for i in axes(R, 1)
            i != r && !iszero(R[i, c]) && (R[i, :] .-= R[i, c] .* R[r, :])
        end
        push!(pivots, c)
    end
    map(setdiff(axes(R, 2), pivots)) do f
        z = zeros(Rational{BigInt}, size(R, 2))
        z[f] = 1
        for (k, c) in enumerate(pivots); z[c] = -R[k, f]; end
        Int.(z .* lcm(denominator.(z)))
    end
end

"""
The dimension of the model `m` declares, counted without the package's thermodynamic
solve: the classes of constants in its law (a kinetic group's constant, slot by slot, in
each conformation whose law keeps a step of the group; an `:EqualAI` group shares one
class between the two), less the rank the cycle rows of both conformations impose on
them, plus each regulator constant and `L`. A cycle row also reads the classes outside
the law (the copy of a step in the conformation that excludes it, an `:OnlyA` step's
inactive copy or an `:OnlyI` step's active one, each a class of its own, and the classes
on forms a conformation prunes), which absorb what they can: the law keeps
`n_law − (rank(rows) − rank(rows over the classes outside the law))` dimensions.
"""
function _testhelper_declared_dimension(m)
    g = _testhelper_graph(m)
    allo = g.oligomeric_state !== nothing
    tag(k) = allo ? g.tags[k] : :None
    index = Dict{Any, Int}()
    in_law = Bool[]
    function _testhelper_class(key, inlaw)
        i = get!(index, key) do
            push!(in_law, false)
            length(in_law)
        end
        in_law[i] |= inlaw
        i
    end
    function _testhelper_classes(j, inactive)
        s = g.steps[j]
        t = tag(s.group)
        slots = s.rapid_equilibrium ? (1,) : (1, 2)
        t === (inactive ? :OnlyA : :OnlyI) &&
            return [_testhelper_class((:copy, j, k, inactive), false) for k in slots]
        kept = j in (inactive ? g.inactive : g.active)
        key = !inactive || t === :EqualAI ? :A : :I
        [_testhelper_class((key, s.group, k), kept) for k in slots]
    end
    foreach(j -> _testhelper_classes(j, false), eachindex(g.steps))
    allo && foreach(j -> _testhelper_classes(j, true), eachindex(g.steps))
    rows = Vector{Int}[]
    for z in _testhelper_cycle_basis(g), inactive in (allo ? (false, true) : (false,))
        row = zeros(Int, length(in_law))
        for (j, s) in enumerate(g.steps)
            z[j] == 0 && continue
            cs = _testhelper_classes(j, inactive)
            if s.rapid_equilibrium
                row[cs[1]] += _testhelper_is_binding(s) ? -z[j] : z[j]
            else
                row[cs[1]] += z[j]
                row[cs[2]] -= z[j]
            end
        end
        push!(rows, row)
    end
    A = isempty(rows) ? zeros(Int, 0, length(in_law)) : permutedims(reduce(hcat, rows))
    n_law = count(in_law) - (_testhelper_rank(A) - _testhelper_rank(A[:, .!in_law]))
    allo || return n_law
    n_reg = sum((t === :NonequalAI ? 2 : 1 for site in g.sites for t in site.allosteric_states);
                init = 0)
    n_law + n_reg + 1
end

"""Finite-difference rank of ∂v/∂log θ over the fitted parameters (test oracle only). The
law of a mechanism the guard rejects is derived once, unchecked
(`EnzymeRates.Derivation._memo_law`), and evaluated in BigFloat (`_testhelper_evaluate_law`),
as `_testhelper_law_value` reads it."""
function _testhelper_identifiable_rank(m; npts = 60, ndraws = 3, h = 1e-5)
    fitted = _testhelper_dependent_param_exprs(m)[2]
    rate = if _testhelper_is_valid(m)
        compile_rate_equation(m)
    else
        L = EnzymeRates.Derivation._memo_law(m)
        function _testhelper_unchecked_rate(c, p, keq)
            env = Dict{Symbol, BigFloat}(k => BigFloat(v)
                                         for (k, v) in pairs(merge(p, c, (Keq = keq,))))
            Float64(_testhelper_evaluate_law(L, env))
        end
    end
    fp = collect(fitted)
    mets = sort(collect(EnzymeRates.metabolites(m)))
    # A fixed seed reproduces a failure in a later session; a struct hash mixes in
    # objectid and would not.
    rng = MersenneTwister(1)
    best = 0
    for _ in 1:ndraws
        θ = exp.(randn(rng, length(fp)))
        keq = exp(randn(rng))
        concs = [NamedTuple{Tuple(mets)}(Tuple(exp.(2 .* randn(rng, length(mets)))))
                 for _ in 1:npts]
        J = zeros(npts, length(fp))
        for j in eachindex(fp), sgn in (1, -1)
            θp = copy(θ); θp[j] *= exp(sgn * h)
            p = NamedTuple{Tuple(fp)}(Tuple(θp))
            for (i, c) in enumerate(concs)
                J[i, j] += sgn * rate(c, p, keq) / (2h)
            end
        end
        all(isfinite, J) || continue
        sv = svdvals(J)
        best = max(best, count(>(1e-7 * sv[1]), sv))
    end
    best
end

"""
    _testhelper_phantom_map_holds(am; rng) -> Bool

Whether the one-subunit variant `am` reproduces the family of its law at `L = 0` through the
rescaling its certificate names (`EnzymeRates.Derivation._phantom_weights`): at 3 consistent
points (`_testhelper_law_inputs`) for each `L` in {1/10, 10}, the exact steady-state rate of
`am` equals that of its plain mechanism (`_testhelper_plain_of(am)`) with every fitted
constant θ scaled by (1 + L)^w, to 1e-20 relative in 256-bit BigFloat
(`_testhelper_steady_state_rate` on both sides). A dependent constant scales by the power
product the solve gives it, and each step's equilibrium constant and forward rate are
rebuilt from its scaled constants. False when `am` has no certificate. Errors unless the
active conformation keeps every edge, since only then is the law at `L = 0` the law of
the plain mechanism.
"""
function _testhelper_phantom_map_holds(am; rng)
    setprecision(BigFloat, 256) do
        s = EnzymeRates.Derivation._solve(am)
        A = EnzymeRates.Derivation._law(am, s)
        w = EnzymeRates.Derivation._phantom_weights(A)
        isempty(w) && return false
        all(EnzymeRates.Mechanisms.steps_running_in_allosteric_conformations(am).active) ||
            error("_testhelper_phantom_map_holds: " *
                  "the active conformation drops an edge, so the law at L = 0 is not the " *
                  "law of the plain mechanism")
        θ = [A.vars.names[v] for v in eachindex(A.vars.names)
             if !A.vars.conc[v] && !(A.vars.names[v] in (:Keq, :L))]
        μ = Dict{Symbol, Rational{Int}}(zip(θ, w))
        for d in s.dependents
            μ[s.names[d.col]] = sum((e * μ[s.names[f]] for (f, e) in d.factors);
                                    init = 0 // 1)
        end
        holds = true
        for L in (big(1) / 10, big(10)), _ in 1:3
            point, concs, _ = _testhelper_law_inputs(am, s.fitted, rng)
            v = _testhelper_steady_state_rate(am, merge(point, (; L)), concs)
            scaled(x) = point.vals[x] * (1 + L)^BigFloat(μ[x])
            active = map(point.active) do (st, _, kf)
                kf === nothing || return (st, scaled(st.names[1]) / scaled(st.names[2]),
                                          scaled(st.names[1]))
                K = scaled(only(st.names))
                (st, _testhelper_is_binding(st) ? 1 / K : K, nothing)
            end
            v0 = _testhelper_steady_state_rate(_testhelper_plain_of(am),
                                               (; active, inactive = []), concs)
            holds &= abs(v - v0) <= big(10)^-20 * abs(v0)
        end
        holds
    end
end

# The record read from a form's name, by the name, the reactants and the metabolites of its
# mechanism. The suite reads a few thousand names 2.5 million times; a record is never
# changed, so the candidates of one reaction share them.
const _testhelper_form_records =
    Dict{Tuple{Symbol, Vector{Symbol}, Vector{Symbol}},
         EnzymeRates.Enumeration._FormRecord}()

"""
The candidate (`Enumeration.CandidateMechanism`) of the mechanism `m`, plain or
allosteric, written by hand, to hand to `candidate_mechanisms` or a move as a parent. Its
record of each form is read from the form's name under the enumerator's naming rule,
stated here: a name is a conformation label (a capital letter, then any lowercase letters
and digits), then the metabolites the form binds, each by its name, a reactant's modifier
copy as `<name>mod` and any other modifier bare, a copy too; then, when the form holds a
covalent residual, `_res`, `_plus<name>` per substrate it adds and `_minus<name>` per
product it subtracts (`E`, `EAB`, `ESSmod`, `FA`, `EB_res_plusA_minusP`). A name read no
way, or more than one way, is an error. Given a catalytic scheme, the candidate of its
plain mechanism.
"""
function _testhelper_candidate(m::EnzymeRates.Mechanism)
    cm = m.catalytic
    reactants = cm.metabolites[[cm.substrates; cm.products]]
    records = map(cm.enzyme_forms) do form
        get!(_testhelper_form_records, (form, reactants, cm.metabolites)) do
            # What each piece of a name's bound part may be: (text, metabolite, copy).
            pieces = [[(String(x), x, false) for x in reactants];
                      [(String(x) * "mod", x, true) for x in reactants];
                      [(String(x), x, true) for x in cm.metabolites if !(x in reactants)]]
            name = String(form)
            head, residual = occursin("_res", name) ?
                             split(name, "_res"; limit = 2) : (name, "")
            terms = split(residual, '_'; keepempty = false)
            all(t -> startswith(t, "plus") || startswith(t, "minus"), terms) ||
                error("_testhelper_candidate: cannot read the residual of the form $name")
            adds = Symbol[Symbol(chopprefix(t, "plus"))
                          for t in terms if startswith(t, "plus")]
            subtracts = Symbol[Symbol(chopprefix(t, "minus"))
                               for t in terms if startswith(t, "minus")]
            label = match(r"^[A-Z][a-z0-9]*", head)
            label === nothing &&
                error("_testhelper_candidate: the form $name has no label")
            readings = [(head[1:i], bound) for i in 1:ncodeunits(label.match)
                        for bound in _testhelper_bound_readings(head[(i + 1):end], pieces)]
            length(readings) == 1 ||
                error("_testhelper_candidate: the form name $name reads " *
                      "$(length(readings)) ways under the naming rule, not one")
            text, bound = only(readings)
            EnzymeRates.Enumeration._FormRecord(
                Symbol(text), sort!(Symbol[x for (x, copy) in bound if !copy]),
                sort!(Symbol[x for (x, copy) in bound if copy]), sort!(adds),
                sort!(subtracts))
        end
    end
    EnzymeRates.Enumeration.CandidateMechanism(m, records)
end
_testhelper_candidate(c::EnzymeRates.Mechanisms.CatalyticScheme) =
    _testhelper_candidate(_testhelper_plain_of(c))

"""Every way to read `rest` as a run of `pieces`, each `(text, metabolite, copy)`: a list
of `(metabolite, copy)` per reading."""
function _testhelper_bound_readings(rest::AbstractString, pieces)
    isempty(rest) && return [Tuple{Symbol, Bool}[]]
    out = Vector{Tuple{Symbol, Bool}}[]
    for (text, x, copy) in pieces
        startswith(rest, text) || continue
        for tail in _testhelper_bound_readings(rest[(ncodeunits(text) + 1):end], pieces)
            push!(out, [(x, copy); tail])
        end
    end
    out
end

"""The mechanism of each candidate of `cs`, in order."""
_testhelper_mechanisms(cs) = [c.mechanism for c in cs]

"""The mechanisms of the candidates that `move`, an internal function of `Enumeration`,
returns for the candidate of the written parent `parent` (`_testhelper_candidate`) and the
arguments `args`."""
_testhelper_move(move, parent, args...) =
    _testhelper_mechanisms(move(_testhelper_candidate(parent), args...))

"""The mechanisms of the children (`candidate_mechanisms`) of each mechanism of `parents`
by every expansion move, parent by parent."""
_testhelper_children(rxn, parents) =
    EnzymeRates.Mechanism[
        c.mechanism for m in parents
        for c in EnzymeRates.Enumeration.candidate_mechanisms(rxn, _testhelper_candidate(m))]

"""The mechanisms `init_mechanisms(rxn)` seeds and `rounds` rounds of expansion
(`_testhelper_children`) reach, without duplicates."""
function _testhelper_population(rxn, rounds)
    level = EnzymeRates.Mechanism[
        m for m in _testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(rxn))]
    mechs = copy(level)
    for _ in 1:rounds
        level = unique!(_testhelper_children(rxn, level))
        append!(mechs, level)
    end
    unique!(mechs)
end

# ── Well-posedness oracles ──────────────────────────────────────────────────
#
# The well-posedness guard's oracles: mass-action networks of one catalytic subunit, read
# from the graph read API and never from the guard's code, whose conformations flip at free
# E (form 1); the RE-speed oracle on the guard's faces; the ε-path oracle of admission,
# along integer potentials or the corners of the admissible cone and five orders of the two
# limits; the exact LP of admission's existence test; and the concerted n-protomer oracle.

"""Whether the guard accepts `m` (`check_valid_rate_equation(Bool, m)`)."""
_testhelper_is_valid(m) = EnzymeRates.Derivation.check_valid_rate_equation(Bool, m)

"""
    @_testhelper_unguarded call

The concrete mechanism that `call`, an `@enzyme_mechanism` call, writes: the constructors
on the DSL walker's raw value (`_construct`), without the well-posedness check the macros
run, so a test can hold a mechanism the macros refuse.
"""
macro _testhelper_unguarded(call)
    raw = _testhelper_mechanism_call(call, "@_testhelper_unguarded")
    esc(:(EnzymeRates.DSL._construct($raw)))
end

"""
The faces of `m` that the guard checks, each as the set of names it zeroes, in the guard's
order: the interior, every product zero, every substrate zero, each substrate and then each
product alone on a side of two or more; then each of these with every modifier zero too. A
regulatory-site ligand is zeroed only when it also binds the catalytic site.
"""
_testhelper_faces(m::EnzymeRates.Mechanism) = _testhelper_faces(m.catalytic)
function _testhelper_faces(cm::EnzymeRates.Mechanisms.CatalyticScheme)
    substrates, products = cm.metabolites[cm.substrates], cm.metabolites[cm.products]
    mods = Set(x for x in cm.metabolites if !(x in substrates || x in products))
    base = [Set{Symbol}(), Set(products), Set(substrates)]
    length(substrates) >= 2 && append!(base, [Set([x]) for x in substrates])
    length(products) >= 2 && append!(base, [Set([x]) for x in products])
    isempty(mods) ? base : [base; [union(z, mods) for z in base]]
end

"""The regulator constants of `am` listed with conformation `state` (`:A` or `:I`), site
by site (`_regulator_constant`): for `:A` those of every ligand the active conformation
binds; for `:I` those of every `:OnlyI` or `:NonequalAI` ligand, an `:EqualAI` ligand's
one name being listed with the active ones."""
function _testhelper_regulator_constants(am, state::Symbol)
    D = EnzymeRates.Derivation
    inactive = state === :I
    Symbol[K for site in am.allosteric.regulatory_sites
           for (lig, tag) in zip(site.ligands, site.allosteric_states)
           if !(inactive && tag === :EqualAI)
           for K in (D._regulator_constant(am, lig, tag, inactive),) if K !== nothing]
end

"""Whether conformation `c` (1 active, 2 inactive) of `m` excludes edge `k` of its
catalytic graph: an `:OnlyA` group's edge in the inactive conformation, an `:OnlyI`
group's in the active one. A plain mechanism excludes nothing."""
function _testhelper_excludes(m, k::Int, c::Int)
    _testhelper_is_allosteric(m) || return false
    tag = m.allosteric.allosteric_states[m.catalytic.steps[k].kinetic_group]
    (c == 2 && tag === :OnlyA) || (c == 1 && tag === :OnlyI)
end

"""Each form's component under the edges that conformation `c` of `am` keeps
(`_testhelper_excludes`), numbered by first form, so free E's is 1."""
function _testhelper_kept_components(am, c::Int)
    cm = am.catalytic
    parent = collect(eachindex(cm.enzyme_forms))
    root(i) = parent[i] == i ? i : root(parent[i])
    for (k, e) in enumerate(cm.steps)
        _testhelper_excludes(am, k, c) || (parent[root(e.from)] = root(e.to))
    end
    roots = [root(f) for f in eachindex(cm.enzyme_forms)]
    label = Dict(r => q for (q, r) in enumerate(unique(roots)))
    [label[r] for r in roots]
end

"""The guard's built readings of the excluded steady-state uptakes into cut-off forms
(`_SlowUptakeReading`), in the order it tries them, each under the name the tests' own rule
gives it (`_testhelper_reading`)."""
const _testhelper_guard_readings =
    (all_lose_affinity = EnzymeRates.Derivation._ALL_LOSE_AFFINITY,
     outward_lose_affinity = EnzymeRates.Derivation._OUTWARD_LOSE_AFFINITY,
     all_stopped = EnzymeRates.Derivation._ALL_STOPPED)

"""The tests' name of each way the package's reading switches off a step
(`EnzymeRates.Derivation._SwitchOff`)."""
const _testhelper_switch_off_names = Dict(
    EnzymeRates.Derivation._RUNS => :runs,
    EnzymeRates.Derivation._LOSES_FORWARD => :loses_forward,
    EnzymeRates.Derivation._LOSES_REVERSE => :loses_reverse,
    EnzymeRates.Derivation._STOPPED => :stopped,
    EnzymeRates.Derivation._CANNOT_SWITCH_OFF => :cannot_switch_off)

"""
    _testhelper_reading(am, name::Symbol) -> Matrix{Symbol}
    _testhelper_reading(am, reading::Matrix{Symbol}) -> Matrix{Symbol}
    _testhelper_reading(reading::EnzymeRates.Derivation._Reading) -> Matrix{Symbol}

How each conformation `c` (1 active, 2 inactive) of `am` switches off each edge `k` of its
catalytic graph, entry `[k, c]`, in the guard's built reading `name` (one of
`_testhelper_guard_readings`; an unknown one is an error), read from the graph alone:
`:runs` when `c` does not exclude the edge. A plain mechanism has one conformation, which
runs every edge. An excluded edge that takes up one metabolite
and gives off none into a cut-off form, the edges `c` keeps
(`_testhelper_kept_components`) joining neither its two sides nor its bound side to free
E, is an uptake: it loses its stored direction (`:loses_forward`) at rapid equilibrium,
and at steady state as `name` says. Under `:all_lose_affinity` it is `:loses_forward`,
under `:all_stopped` it is `:stopped`, and under `:outward_lose_affinity` it is
`:loses_forward` only when its bound side's component is farther from free E's than its
unbound side's: a component's distance is the fewest uptakes, each followed from its
unbound side to its bound side, that lead to it from free E's component, and infinite when
none do. Any other excluded edge keeps its kind in both conformations:
`:cannot_switch_off` at rapid equilibrium and `:stopped` at steady state. No built reading
loses an edge in reverse (`:loses_reverse`).

A reading given as a matrix is returned as it is, so a helper whose `reading` may be
either starts with this call. The package's reading is renamed entry by entry
(`_testhelper_switch_off_names`).
"""
function _testhelper_reading(am, name::Symbol)
    haskey(_testhelper_guard_readings, name) ||
        throw(ArgumentError("no built reading :$name"))
    steps = am.catalytic.steps
    nc = _testhelper_is_allosteric(am) ? 2 : 1
    reading = fill(:runs, length(steps), nc)
    for c in 1:nc
        component = _testhelper_kept_components(am, c)
        uptake = [_testhelper_excludes(am, j, c) && length(s.taken_up) == 1 &&
                  isempty(s.given_off) && component[s.from] != component[s.to] &&
                  component[s.to] != component[1] for (j, s) in enumerate(steps)]
        # Each component's distance, lowered along the uptakes until none changes.
        distance = Dict(component[1] => 0)
        lowered = true
        while lowered
            lowered = false
            for (j, s) in enumerate(steps)
                uptake[j] && haskey(distance, component[s.from]) || continue
                d = distance[component[s.from]] + 1
                d < get(distance, component[s.to], typemax(Int)) || continue
                distance[component[s.to]] = d
                lowered = true
            end
        end
        far(x) = get(distance, x, typemax(Int))
        for (k, e) in enumerate(steps)
            _testhelper_excludes(am, k, c) || continue
            reading[k, c] =
                !uptake[k] ? (e.rapid_equilibrium ? :cannot_switch_off : :stopped) :
                e.rapid_equilibrium || name === :all_lose_affinity ? :loses_forward :
                name === :all_stopped ? :stopped :
                far(component[e.to]) > far(component[e.from]) ? :loses_forward : :stopped
        end
    end
    reading
end
_testhelper_reading(am, reading::Matrix{Symbol}) = reading
_testhelper_reading(reading::EnzymeRates.Derivation._Reading) =
    map(o -> _testhelper_switch_off_names[o], reading)

"""
    _testhelper_reading_is_consistent(am, reading::Matrix{Symbol}) -> Bool

Whether `reading` (in the names of `_testhelper_reading`) is a consistent reading of the
allosteric mechanism `am` under the energy-level rule, by the tests' own statement of it.
In each conformation `c` the edges it keeps (`_testhelper_kept_components`) join the forms
into groups. An edge `c` keeps runs. An excluded edge inside one group is stopped at
steady state, and at rapid equilibrium no reading switches it off. An excluded edge
between two groups loses one direction, its stored one (`:loses_forward`) or its reverse
(`:loses_reverse`), toward the side that lies higher, or, at steady state, is stopped. The
edges that lose a direction, each pointing uphill, must close no cycle, never point into
free E's group and lead from free E's group to every group (`_testhelper_exclusion`).
"""
function _testhelper_reading_is_consistent(am, reading::Matrix{Symbol})
    steps = am.catalytic.steps
    for c in 1:2
        group = _testhelper_kept_components(am, c)
        for (k, e) in enumerate(steps)
            r = reading[k, c]
            stopped = r === :stopped && !e.rapid_equilibrium
            if !_testhelper_excludes(am, k, c)
                r === :runs || return false
            elseif group[e.from] == group[e.to]
                stopped || return false
            else
                stopped || r in (:loses_forward, :loses_reverse) || return false
            end
        end
        ex = _testhelper_exclusion(am, c; reading)
        ex.failure === :none && isempty(ex.lost) || return false
    end
    true
end

"""Every reading of the excluded steps of the allosteric mechanism `am`, in the names of
`_testhelper_reading`, that the tests' own rule finds consistent
(`_testhelper_reading_is_consistent`), out of every way of letting each excluded step lose
its stored direction, lose its reverse or stop."""
function _testhelper_consistent_readings(am)
    n = length(am.catalytic.steps)
    excluded = [(k, c) for c in 1:2 for k in 1:n if _testhelper_excludes(am, k, c)]
    found = Matrix{Symbol}[]
    for choice in Iterators.product(
            fill((:loses_forward, :loses_reverse, :stopped), length(excluded))...)
        r = fill(:runs, n, 2)
        for ((k, c), o) in zip(excluded, choice)
            r[k, c] = o
        end
        _testhelper_reading_is_consistent(am, r) && push!(found, r)
    end
    found
end

"""The mirror image of the allosteric mechanism `am`, built without the guard: the same
catalytic graph, multiplicity and sites, with every `:OnlyA` and `:OnlyI` group state
swapped."""
function _testhelper_mirror(am)
    swapped = [t === :OnlyA ? :OnlyI : t === :OnlyI ? :OnlyA : t
               for t in am.allosteric.allosteric_states]
    EnzymeRates.Mechanism(am.catalytic,
                          EnzymeRates.Mechanisms.Allostery(swapped,
                                                           am.allosteric.oligomeric_state,
                                                           am.allosteric.regulatory_sites))
end

"""One reversible step of an oracle network between nodes `i` and `j`: forward rate `f`
and reverse rate `r`, concentrations included, `w` copies of the first substrate taken up
from `i` to `j`; a `fast` link runs at Λ times its rates."""
struct _testhelper_Link
    i::Int
    j::Int
    f::BigFloat
    r::BigFloat
    w::Int
    fast::Bool
end

"""A mass-action network of the oracles: its nodes, each `(form, conformation)` (`(state,
conformation)` for the n-protomer oracle's product states), and its links."""
struct _testhelper_Network
    nodes::Vector{Tuple{Int, Int}}
    links::Vector{_testhelper_Link}
end

"""The equilibrium ratio of the flip at free E, inactive over active, of the allosteric
mechanism `mech` at `concs`: `L` times the ratio of the two conformations'
regulatory-site factors. Regulators bind each conformation at rapid equilibrium whatever
its catalytic form, so summed over regulator occupancy the flip takes this ratio."""
function _testhelper_flip_ratio(mech, point, concs::AbstractDict)
    function _testhelper_site_factor(inactive)
        prod((1 + sum((concs[lig] / point.vals[K]
                       for (lig, tag) in zip(site.ligands, site.allosteric_states)
                       for K in (EnzymeRates.Derivation._regulator_constant(mech, lig, tag,
                                                                          inactive),)
                       if K !== nothing); init = big(0)))^site.multiplicity
             for site in mech.allosteric.regulatory_sites; init = big(1))
    end
    point.L * _testhelper_site_factor(true) / _testhelper_site_factor(false)
end

"""Speed factors of the rapid-equilibrium edges, one per edge of `m`'s catalytic graph and
conformation, log-uniform over `10^±3`: a speed pattern of the RE-speed oracle."""
_testhelper_draw_speeds(m, rng) =
    BigFloat[big(10)^(3 * (2 * big(rand(rng)) - 1))
             for _ in m.catalytic.steps, _ in 1:2]

"""
    _testhelper_network(m, point, concs; speeds, mode = :law, ε = 1, potentials, sigma,
                        theta, reading = :all_lose_affinity) -> _testhelper_Network

The mass-action network of `m`'s catalytic graph, one catalytic subunit, at the constants
of `point` (`_testhelper_consistent_point`) and the concentrations `concs`: one copy of
the forms for a plain mechanism, two for an allosteric one, joined by a fast flip between
the copies of free E at `_testhelper_flip_ratio`. A rapid-equilibrium edge of
conformation `c` runs fast at speed `speeds[k, c]`, a steady-state one at
`point.kf[k, c]`.

`mode = :law` is the law's network: each conformation keeps the edges it does not
exclude, on the forms they join to free E (deletion and pruning). `mode = :vanish` is the
ε-network: every form and edge, each excluded edge vanishing as ε → 0 along a direction,
with `potentials[c][f]` the potential of form `f`'s component in conformation `c` and
`d = potentials[c][to] - potentials[c][from]` the rise along the edge's stored direction.
The equilibrium constant of an edge that loses a direction (`:loses_forward` or
`:loses_reverse` in `reading`, a matrix or a built name, `_testhelper_reading`) scales by
`ε^d`: a rapid-equilibrium one stays fast, its forward rate scaled by `ε^(θ d)` and its
reverse rate by `ε^(-(1 - θ) d)`; a steady-state one keeps the rate out of its higher
side, its forward rate scaled by `ε^d` when `d >= 0` and its reverse rate by `ε^-d` when
`d < 0`. Any other excluded edge is slow, its rates scaled by `ε^(σ + max(±d, 0))`.
`sigma` (σ) and `theta` (θ) hold one value per edge.
"""
function _testhelper_network(m, point, concs::AbstractDict; speeds::Matrix{BigFloat},
                             mode::Symbol = :law, ε::BigFloat = big(1.0),
                             potentials::Vector{Vector{BigFloat}} = Vector{BigFloat}[],
                             sigma::Vector{BigFloat} = BigFloat[],
                             theta::Vector{BigFloat} = BigFloat[],
                             reading::Union{Symbol, Matrix{Symbol}} = :all_lose_affinity)
    cm = m.catalytic
    nf = length(cm.enzyme_forms)
    nc = _testhelper_is_allosteric(m) ? 2 : 1
    # Only the ε-network reads the excluded edges, so only it needs the reading.
    switch_off = mode === :vanish ? _testhelper_reading(m, reading) : nothing
    x1 = cm.metabolites[first(cm.substrates)]
    met_names(list) = cm.metabolites[list]
    # The law keeps the forms in free E's component (`_testhelper_kept_components`,
    # numbered by first form); the ε-network keeps every form.
    keep = [mode === :law ? _testhelper_kept_components(m, c) .== 1 : trues(nf)
            for c in 1:nc]
    nodes = [(f, c) for c in 1:nc for f in 1:nf if keep[c][f]]
    id = Dict(node => n for (n, node) in enumerate(nodes))
    links = _testhelper_Link[]
    for c in 1:nc, (k, e) in enumerate(cm.steps)
        keep[c][e.from] && keep[c][e.to] || continue
        excluded = _testhelper_excludes(m, k, c)
        mode === :law && excluded && continue
        K, kf = point.K[k, c], point.kf[k, c]
        fast = e.rapid_equilibrium
        f, r = fast ? (speeds[k, c] * sqrt(K), speeds[k, c] / sqrt(K)) : (kf, kf / K)
        if excluded
            d = potentials[c][e.to] - potentials[c][e.from]
            if switch_off[k, c] in (:loses_forward, :loses_reverse)
                f, r = fast ? (f * ε^(theta[k] * d), r * ε^(-(1 - theta[k]) * d)) :
                       d >= 0 ? (f * ε^d, r) : (f, r * ε^(-d))
            else
                f, r, fast = f * ε^(sigma[k] + max(d, 0)), r * ε^(sigma[k] + max(-d, 0)),
                             false
            end
        end
        w = count(==(x1), met_names(e.taken_up)) - count(==(x1), met_names(e.given_off))
        conc_in = prod((concs[x] for x in met_names(e.taken_up)); init = big(1))
        conc_out = prod((concs[x] for x in met_names(e.given_off)); init = big(1))
        push!(links, _testhelper_Link(id[(e.from, c)], id[(e.to, c)], f * conc_in,
                                      r * conc_out, w, fast))
    end
    if nc == 2
        ratio = _testhelper_flip_ratio(m, point, concs)
        push!(links, _testhelper_Link(id[(1, 1)], id[(1, 2)], sqrt(ratio),
                                      1 / sqrt(ratio), 0, true))
    end
    _testhelper_Network(nodes, links)
end

"""The closed classes (strongly connected, no transition leaving) of the digraph on nodes
`1:n` with transitions `arcs`, by Tarjan's algorithm, each as its sorted nodes."""
function _testhelper_closed_classes(n::Int, arcs::Vector{Tuple{Int, Int}})
    next = [Int[] for _ in 1:n]
    foreach(((a, b),) -> push!(next[a], b), arcs)
    index, low, comp = zeros(Int, n), zeros(Int, n), zeros(Int, n)
    onstack, stack = falses(n), Int[]
    counter, ncomp = 0, 0
    for s in 1:n
        index[s] == 0 || continue
        counter += 1
        index[s] = low[s] = counter
        push!(stack, s)
        onstack[s] = true
        work = [(s, 1)]
        while !isempty(work)
            u, i = work[end]
            if i <= length(next[u])
                work[end] = (u, i + 1)
                v = next[u][i]
                if index[v] == 0
                    counter += 1
                    index[v] = low[v] = counter
                    push!(stack, v)
                    onstack[v] = true
                    push!(work, (v, 1))
                elseif onstack[v]
                    low[u] = min(low[u], index[v])
                end
            else
                pop!(work)
                isempty(work) || (low[work[end][1]] = min(low[work[end][1]], low[u]))
                if low[u] == index[u]
                    ncomp += 1
                    while true
                        v = pop!(stack)
                        onstack[v] = false
                        comp[v] = ncomp
                        v == u && break
                    end
                end
            end
        end
    end
    leaves = falses(ncomp)
    for (a, b) in arcs
        comp[a] != comp[b] && (leaves[comp[a]] = true)
    end
    [findall(==(k), comp) for k in 1:ncomp if !leaves[k]]
end

"""The stationary distribution of the irreducible chain with off-diagonal rates `R[i, j]`
(`i → j`), by Grassmann–Taksar–Heyman state reduction: sums of non-negative terms only, so
every entry keeps its relative precision whatever the spread of the rates."""
function _testhelper_gth(R::Matrix{BigFloat})
    n = size(R, 1)
    A = copy(R)
    for k in n:-1:2
        s = sum(A[k, j] for j in 1:(k - 1))
        iszero(s) && error("_testhelper_gth: state $k has no exit to states 1:$(k - 1)")
        for i in 1:(k - 1)
            iszero(A[i, k]) && continue
            A[i, k] /= s
            for j in 1:(k - 1)
                i == j || iszero(A[k, j]) || (A[i, j] += A[i, k] * A[k, j])
            end
        end
    end
    p = zeros(BigFloat, n)
    p[1] = 1
    for j in 2:n
        p[j] = sum((p[i] * A[i, j] for i in 1:(j - 1) if !iszero(A[i, j])); init = big(0))
    end
    p ./ sum(p)
end

"""Each node's potential of the first substrate along `links` (node `j`'s is node `i`'s
plus the link's uptake `w`), component by component on nodes `1:n`; `nothing` when a
cycle of the links takes the substrate up."""
function _testhelper_offsets(n::Int, links)
    h = fill(typemin(Int), n)
    adjacent = [Tuple{Int, Int}[] for _ in 1:n]
    for l in links
        push!(adjacent[l.i], (l.j, l.w))
        push!(adjacent[l.j], (l.i, -l.w))
    end
    for s in 1:n
        h[s] == typemin(Int) || continue
        h[s] = 0
        todo = [s]
        while !isempty(todo)
            u = pop!(todo)
            for (v, w) in adjacent[u]
                if h[v] == typemin(Int)
                    h[v] = h[u] + w
                    push!(todo, v)
                elseif h[v] != h[u] + w
                    return nothing
                end
            end
        end
    end
    h
end

"""
    _testhelper_steady_rate(nw; Λ) -> (; v, nclasses)

The steady-state turnover per enzyme of `nw` (net uptake of the first substrate) with
every fast link at `Λ` times its rates, in the current BigFloat precision; `v` is NaN when
the chain has more than one closed class (`nclasses` of them). It weights each link's flux
by its uptake plus the fall of the first substrate's potential along the fast links that
run both ways, so those links, whose fluxes nearly cancel at large Λ, drop out; when they
close a cycle that takes the substrate up, every link counts with its own uptake.
"""
function _testhelper_steady_rate(nw::_testhelper_Network; Λ::BigFloat)
    n = length(nw.nodes)
    rates(l) = l.fast ? (Λ * l.f, Λ * l.r) : (l.f, l.r)
    arcs = Tuple{Int, Int}[]
    for l in nw.links
        l.f > 0 && push!(arcs, (l.i, l.j))
        l.r > 0 && push!(arcs, (l.j, l.i))
    end
    classes = _testhelper_closed_classes(n, arcs)
    length(classes) == 1 || return (v = big(NaN), nclasses = length(classes))
    C = only(classes)
    at = zeros(Int, n)
    at[C] .= eachindex(C)
    inside = [l for l in nw.links if at[l.i] > 0 && at[l.j] > 0]
    R = zeros(BigFloat, length(C), length(C))
    for l in inside
        rf, rr = rates(l)
        R[at[l.i], at[l.j]] += rf
        R[at[l.j], at[l.i]] += rr
    end
    p = length(C) == 1 ? BigFloat[1] : _testhelper_gth(R)
    two_way(l) = l.fast && l.f > 0 && l.r > 0
    h = _testhelper_offsets(n, filter(two_way, inside))
    v = big(0.0)
    for l in inside
        rf, rr = rates(l)
        k = h === nothing ? l.w : two_way(l) ? 0 : l.w + h[l.i] - h[l.j]
        k == 0 || (v += k * (rf * p[at[l.i]] - rr * p[at[l.j]]))
    end
    (v = v, nclasses = 1)
end

"""
The rapid-equilibrium limit (Λ = ∞) of `nw`, exactly, at an interior point: the forms of
each segment of fast links take their equilibrium weights, the segments form the chain of
the slow links, and the turnover sums the slow links as `_testhelper_steady_rate` does.
`Inf` when the fast links close a cycle that takes the first substrate up, NaN when the
slow chain has more than one closed class.
"""
function _testhelper_re_limit(nw::_testhelper_Network)
    n = length(nw.nodes)
    fast = [l for l in nw.links if l.fast]
    all(l -> l.f > 0 && l.r > 0, fast) ||
        error("_testhelper_re_limit: a fast link has a zero rate; the limit is taken at " *
              "interior points")
    h = _testhelper_offsets(n, fast)
    h === nothing && return big(Inf)
    segment, weight = zeros(Int, n), zeros(BigFloat, n)
    adjacent = [Tuple{Int, BigFloat}[] for _ in 1:n]
    for l in fast
        push!(adjacent[l.i], (l.j, l.f / l.r))
        push!(adjacent[l.j], (l.i, l.r / l.f))
    end
    ns = 0
    for s in 1:n
        segment[s] == 0 || continue
        ns += 1
        segment[s], weight[s] = ns, big(1)
        todo = [s]
        while !isempty(todo)
            u = pop!(todo)
            for (v, q) in adjacent[u]
                segment[v] == 0 || continue
                segment[v], weight[v] = ns, weight[u] * q
                push!(todo, v)
            end
        end
    end
    W = zeros(BigFloat, ns)
    foreach(i -> W[segment[i]] += weight[i], 1:n)
    R, arcs = zeros(BigFloat, ns, ns), Tuple{Int, Int}[]
    for l in nw.links
        l.fast && continue
        a, b = segment[l.i], segment[l.j]
        a == b && continue
        rf, rr = l.f * weight[l.i] / W[a], l.r * weight[l.j] / W[b]
        rf > 0 && (R[a, b] += rf; push!(arcs, (a, b)))
        rr > 0 && (R[b, a] += rr; push!(arcs, (b, a)))
    end
    classes = _testhelper_closed_classes(ns, arcs)
    length(classes) == 1 || return big(NaN)
    C = only(classes)
    P = zeros(BigFloat, ns)
    P[C] .= length(C) == 1 ? BigFloat[1] : _testhelper_gth(R[C, C])
    p = [P[segment[i]] * weight[i] / W[segment[i]] for i in 1:n]
    v = big(0.0)
    for l in nw.links
        l.fast && continue
        k = l.w + h[l.i] - h[l.j]
        k == 0 || (v += k * (l.f * p[l.i] - l.r * p[l.j]))
    end
    v
end

"""The relative gap between `x` and `y`, with an absolute floor `least`."""
_testhelper_relgap(x, y; least = big(10)^-14) = abs(x - y) / max(abs(x), abs(y), least)

"""The package's rate law of the concrete mechanism `mech` at the constants of `point`
(its fitted values and `Keq`) and the concentrations `concs`, read without the boundary
check (`_testhelper_law_value`); NaN where it has no value."""
function _testhelper_package_law(mech, point, concs::AbstractDict)
    params = Dict{Symbol, BigFloat}(k => point.vals[k]
                                    for k in _testhelper_dependent_param_exprs(mech)[2])
    params[:Keq] = point.Keq
    _testhelper_law_value(mech, params, concs)
end

"""
The law's value on the face of `mech` where the names `face` vanish, computed without the
package: the rapid-equilibrium limit of the law's own network (`_testhelper_re_limit`) at
the interior points `face = δ·u`, δ = 1e-40, 1e-80, 1e-160, along two random directions
`u`; NaN when it grows without bound, has not settled by δ = 1e-160 or depends on `u` (the
law's 0/0 does not cancel). With `face` empty, the limit at `concs`.
"""
function _testhelper_limit_law(mech, point, concs::AbstractDict, face::Set{Symbol}; rng)
    speeds = _testhelper_draw_speeds(mech, rng)
    value(c) = _testhelper_re_limit(_testhelper_network(mech, point, c; speeds))
    inner = value(concs)
    isempty(face) && return inner
    tiny = big(10)^-30 * max(abs(inner), big(10)^-40)
    limits = BigFloat[]
    for _ in 1:2
        u = Dict(z => big(10)^(2 * big(rand(rng)) - 1) for z in face)
        vals = [value(merge(concs, Dict(z => δ * u[z] for z in face)))
                for δ in (big(10)^-40, big(10)^-80, big(10)^-160)]
        all(isfinite, vals) || return big(NaN)
        abs(vals[3]) > 1e10 * max(abs(vals[2]), tiny) && return big(NaN)
        _testhelper_relgap(vals[2], vals[3]; least = tiny) > big(10)^-25 && return big(NaN)
        push!(limits, vals[3])
    end
    _testhelper_relgap(limits[1], limits[2]; least = tiny) > big(10)^-20 ? big(NaN) :
        limits[1]
end

"""
    _testhelper_respeed(m, point, concs, face; rng, law = :package) -> Symbol

The RE-speed oracle on the face of `m` where the names `face` vanish: the law's network
(`_testhelper_network`, one subunit) solved at Λ = 1e10 and 1e20 under two speed patterns of
10^±3, its rapid-equilibrium edges at Λ times their pattern's factor. An allosteric `m` is
judged at one catalytic subunit (`_testhelper_single_subunit`). The first verdict that
applies:
- `:nonunique`: the face chain has more than one closed class;
- `:diverges`: |v| grows more than 1e3-fold from the first Λ to the last (RE turnover);
- `:unconverged`: the change from the first Λ to the last, scaled by their ratio, exceeds
  1e-10 relative, so the last Λ is too small to judge 1e-8;
- `:pattern`: the values at the last Λ differ between patterns by more than 1e-8;
- `:law_nan`: the law has no value on the face;
- `:mismatch`: the limit differs from the law by more than 1e-8 relative;
- `:agree`.
The law is the package's (`law = :package`, read unchecked) or the oracle's own
(`law = :limit`, `_testhelper_limit_law`).
"""
function _testhelper_respeed(m, point, concs::AbstractDict, face::Set{Symbol}; rng,
                             law::Symbol = :package)
    mech = _testhelper_single_subunit(m)
    Λs = (big(10.0)^10, big(10.0)^20)
    c0 = merge(concs, Dict(z => big(0) for z in face))
    patterns = [_testhelper_draw_speeds(mech, rng) for _ in 1:2]
    solved = [_testhelper_steady_rate(_testhelper_network(mech, point, c0; speeds); Λ)
              for speeds in patterns, Λ in Λs]
    any(x -> x.nclasses > 1, solved) && return :nonunique
    v = [x.v for x in solved]
    top = size(v, 2)
    any(i -> abs(v[i, top]) > 1e3 * max(abs(v[i, 1]), big(10)^-30), axes(v, 1)) &&
        return :diverges
    any(i -> abs(v[i, 1] - v[i, top]) * Λs[1] / Λs[end] >
             1e-10 * max(abs(v[i, top]), big(10)^-14), axes(v, 1)) && return :unconverged
    any(i -> _testhelper_relgap(v[i, top], v[1, top]) > 1e-8, axes(v, 1)) &&
        return :pattern
    vlaw = law === :package ? _testhelper_package_law(mech, point, c0) :
           _testhelper_limit_law(mech, point, concs, face; rng)
    isfinite(vlaw) || return :law_nan
    _testhelper_relgap(v[1, top], vlaw) > 1e-8 ? :mismatch : :agree
end

"""
The RE-speed oracle's verdict on each face of `m` (`_testhelper_faces`) at one point
(`_testhelper_consistent_point`, concentrations log-uniform over 10^±1). An allosteric
mechanism is judged at one catalytic subunit (`_testhelper_single_subunit`).
"""
function _testhelper_respeed_verdicts(m; rng, law::Symbol = :package)
    mech = _testhelper_single_subunit(m)
    setprecision(BigFloat, 256) do
        point = _testhelper_consistent_point(mech, rng)
        concs = Dict{Symbol, BigFloat}(x => big(10)^(2 * big(rand(rng)) - 1)
                                       for x in EnzymeRates.metabolites(mech))
        [_testhelper_respeed(mech, point, concs, face; rng, law)
         for face in _testhelper_faces(mech)]
    end
end

"""
    _testhelper_exclusion(am, c; reading = :all_lose_affinity)
        -> (; component, arcs, failure, lost)

The exclusion structure of conformation `c` of `am`, its edges switched off as `reading`
says (a matrix or a built name, `_testhelper_reading`): `component[f]`, the component of
form `f` under the edges `c` keeps (`_testhelper_kept_components`); `arcs`, `(lower side's
component, higher side's, edge)` for each edge that loses a direction, so that it points
uphill; `failure`, `:fast` when `c` excludes a rapid-equilibrium edge the reading cannot
switch off or stops (a step keeps its kind, so a fast one never turns slow), `:cycle` when
the arcs close a directed cycle or one points into free E's component, below which nothing
lies, else `:none` (a path to the limit exists); `lost`, the components free E's does not
reach along the arcs (islands).
"""
function _testhelper_exclusion(am, c::Int;
                               reading::Union{Symbol, Matrix{Symbol}} = :all_lose_affinity)
    cm = am.catalytic
    component = _testhelper_kept_components(am, c)
    n = maximum(component)
    off = _testhelper_reading(am, reading)[:, c]
    arcs = Tuple{Int, Int, Int}[
        off[k] === :loses_forward ? (component[e.from], component[e.to], k) :
        (component[e.to], component[e.from], k)
        for (k, e) in enumerate(cm.steps) if off[k] in (:loses_forward, :loses_reverse)]
    fast_off = any(k -> off[k] === :cannot_switch_off ||
                        off[k] === :stopped && cm.steps[k].rapid_equilibrium,
                   eachindex(off))
    failure = fast_off ? :fast : any(a -> a[2] == component[1], arcs) ? :cycle : :none
    if failure === :none
        indegree = zeros(Int, n)
        foreach(a -> indegree[a[2]] += 1, arcs)
        todo = findall(iszero, indegree)
        while !isempty(todo)
            u = pop!(todo)
            for a in arcs
                a[1] == u && (indegree[a[2]] -= 1) == 0 && push!(todo, a[2])
            end
        end
        any(>(0), indegree) && (failure = :cycle)
    end
    reached = falses(n)
    reached[component[1]] = true
    grew = true
    while grew
        grew = false
        for a in arcs
            reached[a[1]] && !reached[a[2]] && (reached[a[2]] = true; grew = true)
        end
    end
    (; component, arcs, failure, lost = findall(!, reached))
end

"""The excluding conformations of `am` with their exclusion structures, `[(c, ex)]`, the
edges switched off as `reading` says (`_testhelper_exclusion`)."""
function _testhelper_excluding(am;
                               reading::Union{Symbol, Matrix{Symbol}} = :all_lose_affinity)
    edges = eachindex(am.catalytic.steps)
    reading = _testhelper_reading(am, reading)
    [(c, _testhelper_exclusion(am, c; reading)) for c in 1:2
     if any(k -> _testhelper_excludes(am, k, c), edges)]
end

"""Potentials of the components of `ex` (`_testhelper_exclusion` with no failure): each
starts at `start[x]`, each arc raises its higher side to at least its lower side's plus
`rise[q]`, and free E's component is shifted back to 0."""
function _testhelper_component_potentials(ex, start::Vector{BigFloat},
                                          rise::Vector{BigFloat})
    φ = copy(start)
    for _ in eachindex(φ), (q, a) in enumerate(ex.arcs)
        φ[a[2]] = max(φ[a[2]], φ[a[1]] + rise[q])
    end
    φ .- φ[ex.component[1]]
end

"""
The ε-path's six standard directions for `am`: integer potentials, arcs rising by 1 and
every component other than free E's starting at +1 or at -1, each with one speed exponent
σ ∈ {½, 1, 2} for every blocked edge and the even split θ = ½ of each rapid-equilibrium
edge that loses a direction. Each is `(; potentials, sigma, theta)`, `potentials[c][f]` the
potential of form `f` in conformation `c` (empty where `c` excludes nothing). The arcs are
those of `_testhelper_excluding`, the edges switched off as `reading` says.
"""
function _testhelper_standard_directions(am;
                                         reading::Union{Symbol, Matrix{Symbol}} =
                                             :all_lose_affinity)
    ne = length(am.catalytic.steps)
    directions = []
    for offset in (1, -1), σ in (big(0.5), big(1.0), big(2.0))
        potentials = [BigFloat[] for _ in 1:2]
        for (c, ex) in _testhelper_excluding(am; reading)
            start = [x == ex.component[1] ? big(0.0) : BigFloat(offset)
                     for x in 1:maximum(ex.component)]
            φ = _testhelper_component_potentials(ex, start, ones(BigFloat, length(ex.arcs)))
            potentials[c] = [φ[x] for x in ex.component]
        end
        push!(directions, (; potentials, sigma = fill(σ, ne), theta = fill(big(0.5), ne)))
    end
    directions
end

"""The corners of a box of `k` binary choices, each a vector of `k` zeros and ones: all
`2^k` when there are at most 128, else 128 distinct ones drawn from `rng`."""
function _testhelper_corners(k::Int, rng)
    k == 0 && return [Int[]]
    k <= 7 && return [digits(x; base = 2, pad = k) for x in 0:(2^k - 1)]
    drawn = Set{Vector{Int}}()
    while length(drawn) < 128
        push!(drawn, rand(rng, 0:1, k))
    end
    sort!(collect(drawn))
end

"""
The ε-path's corner directions for `am`: the corners of the admissible cone, every binary
choice made one way or the other. Every arc rises by 1 or 20, every component other than
free E's that no arc enters starts at -5 or 5, every blocked edge's σ is 1/8 or 16 and
the θ of every rapid-equilibrium edge that loses a direction is 0 or 1; all corners when
there are at most 128, else 128 of them (`_testhelper_corners`). The edges are switched
off as `reading` says (a matrix or a built name, `_testhelper_reading`).
"""
function _testhelper_corner_directions(am, rng;
                                       reading::Union{Symbol, Matrix{Symbol}} =
                                           :all_lose_affinity)
    cm = am.catalytic
    reading = _testhelper_reading(am, reading)
    excluding = _testhelper_excluding(am; reading)
    slots = Tuple{Symbol, Int, Int}[]
    for (c, ex) in excluding
        append!(slots, [(:rise, c, q) for q in eachindex(ex.arcs)])
        entered = Set(a[2] for a in ex.arcs)
        append!(slots, [(:start, c, x) for x in 1:maximum(ex.component)
                        if x != ex.component[1] && !(x in entered)])
    end
    # A step is excluded in one conformation at most, so it gets one slot at most.
    for (k, e) in enumerate(cm.steps), c in 1:2
        _testhelper_excludes(am, k, c) || continue
        if !(reading[k, c] in (:loses_forward, :loses_reverse))
            push!(slots, (:sigma, k, 0))
        elseif e.rapid_equilibrium
            push!(slots, (:theta, k, 0))
        end
    end
    map(_testhelper_corners(length(slots), rng)) do bits
        high(slot) = (q = findfirst(==(slot), slots); q !== nothing && bits[q] == 1)
        potentials = [BigFloat[] for _ in 1:2]
        for (c, ex) in excluding
            entered = Set(a[2] for a in ex.arcs)
            start = [x == ex.component[1] ? big(0.0) : x in entered ? big(-Inf) :
                     high((:start, c, x)) ? big(5.0) : big(-5.0)
                     for x in 1:maximum(ex.component)]
            rise = [high((:rise, c, q)) ? big(20.0) : big(1.0) for q in eachindex(ex.arcs)]
            φ = _testhelper_component_potentials(ex, start, rise)
            potentials[c] = [φ[x] for x in ex.component]
        end
        edges = eachindex(cm.steps)
        (; potentials,
         sigma = [high((:sigma, k, 0)) ? big(16.0) : big(0.125) for k in edges],
         theta = [high((:theta, k, 0)) ? big(1.0) : big(0.0) for k in edges])
    end
end

"""How far the ε-network of `am` along direction `d` spreads its rates' ε-exponents
(`_testhelper_network`): the sum over the excluded edges of the magnitudes of each edge's
two rate exponents. With δ the potential's rise across the edge and σ its speed exponent,
that is |δ| for an edge that loses a direction (`reading`, a matrix or a built name,
`_testhelper_reading`) and 2σ + |δ| for any other edge, whose exponents are
σ + max(δ, 0) and σ + max(-δ, 0). The RE-first order lets Λ outgrow it."""
function _testhelper_epsilon_span(am, d;
                                  reading::Union{Symbol, Matrix{Symbol}} =
                                      :all_lose_affinity)
    cm = am.catalytic
    reading = _testhelper_reading(am, reading)
    span = big(0.0)
    for c in 1:2, (k, e) in enumerate(cm.steps)
        _testhelper_excludes(am, k, c) || continue
        rise = abs(d.potentials[c][e.to] - d.potentials[c][e.from])
        span += reading[k, c] in (:loses_forward, :loses_reverse) ? rise :
                2 * d.sigma[k] + rise
    end
    span
end

"""
The limit of the turnover of the ε-network `network(ε)` along Λ = ε^-κ as ε → 0, ε =
10^-E with E doubling: `(; v, converged)`. κ is `:re_first` (Λ outgrows every ε-scale,
`2 span + 10`), `:eps_first` (Λ grows slower than any rate vanishes, `1/(8(nodes + 1))`)
or a number. Converged once Λ ≥ 1e40 and the last two steps move by less than 1e-12 and
1e-6 of `scale`; infinite when the rate keeps growing by orders of magnitude.
"""
function _testhelper_path_limit(network, κ, span::BigFloat, nnodes::Int, scale::BigFloat)
    k = κ === :re_first ? 2 * span + 10 :
        κ === :eps_first ? big(1) / (8 * (nnodes + 1)) : BigFloat(κ)
    E, Emax = κ === :eps_first ? (4, 2^18) : (2, 2^14)
    vals = BigFloat[]
    while E <= Emax
        ε = big(10.0)^(-E)
        push!(vals, _testhelper_steady_rate(network(ε); Λ = ε^(-k)).v)
        n = length(vals)
        if n >= 3
            d1, d2 = abs(vals[n] - vals[n - 1]), abs(vals[n - 1] - vals[n - 2])
            k * E >= 40 && d1 <= big(10)^-12 * scale && d2 <= big(10)^-6 * scale &&
                return (v = vals[n], converged = true)
            abs(vals[n]) > 1e6 * max(abs(vals[n - 1]), scale) &&
                abs(vals[n - 1]) > 1e3 * max(abs(vals[n - 2]), scale) &&
                return (v = big(Inf), converged = true)
        end
        E *= 2
    end
    (v = vals[end], converged = false)
end

"""
    _testhelper_epath_verdict(m; rng, face = Set{Symbol}(), corners = false,
                              precision = 256, reading = :all_lose_affinity) -> Symbol

The ε-path oracle on the face of `m` where the names `face` vanish, one catalytic subunit:
along each direction (the six standard ones, or the corners with `corners`) and each order κ
∈ (RE first, 8, 2, ½, ε first) of the two limits, the turnover of the ε-network against the
deletion law's value there (`_testhelper_limit_law`), each excluded edge switched off as
`reading` says (a matrix or a built name, `_testhelper_reading`). The first verdict that
applies:
- `:no_path`: an excluding conformation has no path to the limit (`_testhelper_exclusion`);
- `:nonunique`: an ε-network has more than one closed class on the face;
- `:diverges`: some path's turnover grows without bound (a fast cycle of the ε-network
  turns over);
- `:del_nonunique`: the deletion law has no value on the face;
- `:converges`: every path tends to it, to 1e-8 of the rate's scale;
- `:wrong_limit`: every path settles, none on it, all on one other value;
- `:direction_dependent`: otherwise (some paths tend to it and some do not, or some never
  settle).
"""
function _testhelper_epath_verdict(m; rng, face::Set{Symbol} = Set{Symbol}(),
                                   corners::Bool = false, precision::Int = 256,
                                   reading::Union{Symbol, Matrix{Symbol}} =
                                       :all_lose_affinity)
    setprecision(BigFloat, precision) do
        am = _testhelper_single_subunit(m)
        switch_off = _testhelper_reading(am, reading)
        any(((_, ex),) -> ex.failure !== :none,
            _testhelper_excluding(am; reading = switch_off)) && return :no_path
        point = _testhelper_consistent_point(am, rng)
        concs = Dict{Symbol, BigFloat}(x => big(10)^(2 * big(rand(rng)) - 1)
                                       for x in EnzymeRates.metabolites(am))
        c0 = merge(concs, Dict(z => big(0) for z in face))
        vdel = _testhelper_limit_law(am, point, concs, face; rng)
        vin = _testhelper_limit_law(am, point, concs, Set{Symbol}(); rng)
        scale = max(isfinite(vdel) ? abs(vdel) : big(0), isfinite(vin) ? abs(vin) : big(1),
                    big(10)^-30)
        directions = corners ?
                     _testhelper_corner_directions(am, rng; reading = switch_off) :
                     _testhelper_standard_directions(am; reading = switch_off)
        speeds = _testhelper_draw_speeds(am, rng)
        outcomes, ends = Symbol[], BigFloat[]
        for d in directions
            # The five orders of the limits ask for the network at the same values of ε.
            built = Dict{BigFloat, _testhelper_Network}()
            function _testhelper_eps_network(ε)
                get!(built, ε) do
                    _testhelper_network(am, point, c0; speeds, mode = :vanish, ε,
                                        potentials = d.potentials, sigma = d.sigma,
                                        theta = d.theta, reading = switch_off)
                end
            end
            nw = _testhelper_eps_network(big(10)^-2)
            _testhelper_steady_rate(nw; Λ = big(1.0)).nclasses > 1 && return :nonunique
            span = _testhelper_epsilon_span(am, d; reading = switch_off)
            for κ in (:re_first, 8, 2, 1 // 2, :eps_first)
                r = _testhelper_path_limit(_testhelper_eps_network, κ, span,
                                           length(nw.nodes), scale)
                if !r.converged
                    push!(outcomes, :unsettled)
                elseif !isfinite(r.v)
                    push!(outcomes, :infinite)
                elseif abs(r.v - vdel) <= big(10)^-8 * scale
                    push!(outcomes, :tends)
                else
                    push!(outcomes, :elsewhere)
                    push!(ends, r.v)
                end
            end
        end
        :infinite in outcomes && return :diverges
        isfinite(vdel) || return :del_nonunique
        all(==(:tends), outcomes) && return :converges
        all(==(:elsewhere), outcomes) &&
            all(x -> abs(x - ends[1]) <= big(10)^-6 * scale, ends) && return :wrong_limit
        :direction_dependent
    end
end

"""
Whether every standard direction (`_testhelper_standard_directions`) with speed exponent
σ = 1 of `m`'s ε-path at an interior point approaches the deletion law at a power of ε:
over ε = 1e-9 … 1e-18 the error relative to the rate is `C·ε^p` within 10% at every
decade, `p` a positive multiple of ½, with exact rapid-equilibrium limits
(`_testhelper_re_limit`) in 512-bit BigFloat; an error below 1e-60 throughout passes. Only
σ = 1: at σ = ½ the error runs in powers of ε^½, and a correction whose size depends on the
point can delay the onset past ε = 1e-9; σ = 2 is left out because the window was measured
only at σ = 1. Each excluded edge is switched off as `reading` says (a matrix or a built
name, `_testhelper_reading`).
"""
function _testhelper_in_epath_window(m; rng,
                                     reading::Union{Symbol, Matrix{Symbol}} =
                                         :all_lose_affinity)
    setprecision(BigFloat, 512) do
        am = _testhelper_single_subunit(m)
        point = _testhelper_consistent_point(am, rng)
        concs = Dict{Symbol, BigFloat}(x => big(10)^(2 * big(rand(rng)) - 1)
                                       for x in EnzymeRates.metabolites(am))
        speeds = _testhelper_draw_speeds(am, rng)
        vdel = _testhelper_re_limit(_testhelper_network(am, point, concs; speeds))
        scale = max(abs(vdel), big(10)^-30)
        eps = [big(10.0)^-j for j in 9:18]
        directions = _testhelper_standard_directions(am; reading)
        all(filter(d -> all(isone, d.sigma), directions)) do d
            errors = [abs(_testhelper_re_limit(_testhelper_network(
                          am, point, concs; speeds, mode = :vanish, ε,
                          potentials = d.potentials, sigma = d.sigma,
                          theta = d.theta, reading)) - vdel) / scale for ε in eps]
            all(<(big(10)^-60), errors) && return true
            any(iszero, errors) && return false
            slopes = sort([log10(errors[j] / errors[j + 1]) for j in 1:(length(eps) - 1)])
            p = slopes[(length(slopes) + 1) ÷ 2]
            q = round(2 * p) / 2
            q >= 1 // 2 && abs(p - q) < 0.05 || return false
            C = errors[end] / eps[end]^q
            all(j -> abs(errors[j] / (C * eps[j]^q) - 1) < 0.1, eachindex(eps))
        end
    end
end

"""Whether `{x ≥ 0 : M x = b}` is nonempty: phase 1 of the simplex method with Bland's
rule, in exact rational arithmetic."""
function _testhelper_feasible(M::Matrix{Rational{BigInt}}, b::Vector{Rational{BigInt}})
    m, n = size(M)
    flip = [x < 0 ? -1 : 1 for x in b]
    T = hcat(flip .* M, Matrix{Rational{BigInt}}(LinearAlgebra.I, m, m), flip .* b)
    basis = collect((n + 1):(n + m))
    cost = [zeros(Rational{BigInt}, n); ones(Rational{BigInt}, m)]
    while true
        reduced(j) = cost[j] - sum(cost[basis[i]] * T[i, j] for i in 1:m)
        j = findfirst(j -> reduced(j) < 0, 1:(n + m))
        j === nothing && break
        rows = [i for i in 1:m if T[i, j] > 0]
        ratio = minimum(i -> T[i, end] / T[i, j], rows)
        i = argmin(i -> basis[i], [i for i in rows if T[i, end] / T[i, j] == ratio])
        T[i, :] ./= T[i, j]
        for k in 1:m
            k == i || iszero(T[k, j]) || (T[k, :] .-= T[k, j] .* T[i, :])
        end
        basis[i] = j
    end
    iszero(sum(cost[basis[i]] * T[i, end] for i in 1:m))
end

"""
Admission's existence test as an exact LP: whether conformation `c` of `am`, its excluded
edges switched off as `reading` says (a matrix or a built name, `_testhelper_reading`), has
a direction of vanishing exponents for its excluded constants that keeps every cycle row of
the catalytic graph (`_testhelper_cycle_basis`) with every other constant fixed. Each
excluded edge's exponent is the rise in energy along its stored direction, after scaling:
at least 1 for an edge that loses its stored direction, at most -1 for one that loses its
reverse, and free for any other. Every component that the edges `c` keeps
(`_testhelper_kept_components`) cut off from free E lies higher than free E's: along a
path from free E to its first form the exponents sum to at least 1, since a cut-off form
holds no enzyme, and a form lower than free E would hold it all.
"""
function _testhelper_lp_existence(am, c::Int;
                                  reading::Union{Symbol, Matrix{Symbol}} =
                                      :all_lose_affinity)
    cm = am.catalytic
    n = length(cm.steps)
    excluded = [k for k in 1:n if _testhelper_excludes(am, k, c)]
    off = _testhelper_reading(am, reading)[:, c]
    rise = Dict(:loses_forward => 1, :loses_reverse => -1)
    # Each form's path from free E over every edge, breadth-first: `path[f][k]` is +1 or -1
    # where the path runs edge `k` along or against its stored direction.
    path = Dict(1 => zeros(Int, n))
    todo = [1]
    while !isempty(todo)
        u = popfirst!(todo)
        for (k, e) in enumerate(cm.steps),
            (a, b, s) in ((e.from, e.to, 1), (e.to, e.from, -1))
            a == u && !haskey(path, b) || continue
            path[b] = copy(path[u])
            path[b][k] += s
            push!(todo, b)
        end
    end
    component = _testhelper_kept_components(am, c)
    # The inequalities, each `row ⋅ a >= 1` over every edge's exponent `a`.
    rows = Vector{Int}[]
    for k in excluded
        haskey(rise, off[k]) || continue
        row = zeros(Int, n)
        row[k] = rise[off[k]]
        push!(rows, row)
    end
    for x in unique(component)
        x == component[1] && continue
        push!(rows, path[findfirst(==(x), component)])
    end
    cycles = _testhelper_cycle_basis((forms = cm.enzyme_forms, steps = cm.steps))
    # Unknowns: each excluded edge's exponent as a difference of two nonnegative parts, then
    # one surplus per inequality. A kept edge's exponent is 0.
    m = length(rows)
    G = Rational{BigInt}[r[k] for r in rows, k in excluded]
    Z = Rational{BigInt}[z[k] for z in cycles, k in excluded]
    M = [Z -Z zeros(Rational{BigInt}, length(cycles), m);
         G -G -Matrix{Rational{BigInt}}(LinearAlgebra.I, m, m)]
    size(M, 1) == 0 && return true
    _testhelper_feasible(M, [zeros(Rational{BigInt}, length(cycles));
                             ones(Rational{BigInt}, m)])
end

"""
Whether the test's own certified direction for conformation `c` of `am` exists and keeps
every cycle row: the component potentials of `_testhelper_exclusion` (free E's at 0, every
other source at 1, arcs rising by 1) give each excluded edge the exponent of its `to`
side over its `from` side; each arc must rise by at least 1 and every row of
`_testhelper_cycle_basis` must sum to 0.
"""
function _testhelper_certified(am, c::Int)
    ex = _testhelper_exclusion(am, c)
    ex.failure === :none || return false
    cm = am.catalytic
    start = [x == ex.component[1] ? big(0.0) : big(1.0) for x in 1:maximum(ex.component)]
    φ = _testhelper_component_potentials(ex, start, ones(BigFloat, length(ex.arcs)))
    a = [_testhelper_excludes(am, k, c) ? φ[ex.component[e.to]] - φ[ex.component[e.from]] :
         big(0.0) for (k, e) in enumerate(cm.steps)]
    rows = _testhelper_cycle_basis((forms = cm.enzyme_forms, steps = cm.steps))
    all(arc -> φ[arc[2]] - φ[arc[1]] >= 1, ex.arcs) && all(z -> iszero(sum(z .* a)), rows)
end

"""The uni-uni grid of admission's existence test: `E + S ⇌ ES` or `<-->`,
`ES <--> EP` and `E + P ⇌ EP` or `<-->`, each step with each of `:OnlyA`,
`:EqualAI` and `:NonequalAI`, 4 × 27 = 108 allosteric mechanisms, built unguarded."""
function _testhelper_uniuni_grid()
    tags = (:OnlyA, :EqualAI, :NonequalAI)
    [EnzymeRates.DSL._construct(EnzymeRates.DSL.raw_mechanism(Meta.parse("""
         begin
             substrates: S
             products: P
             steps: begin
                 E + S $s ES :: $tS
                 ES <--> EP :: $tC
                 E + P $p EP :: $tP
             end
         end""")))
     for s in ("⇌", "<-->") for p in ("⇌", "<-->")
     for tS in tags for tC in tags for tP in tags]
end

"""
The concerted network of `n` catalytic subunits: each subunit moves through its
conformation's law network (`_testhelper_network`) on its own, and the oligomer flips only
with every subunit at free E, at the single-subunit flip ratio. Its nodes are
`(state, conformation)`, a state numbering one assignment of the law network's nodes to
the subunits.
"""
function _testhelper_protomer_network(m, point, concs::AbstractDict; n::Int,
                                      speeds::Matrix{BigFloat})
    single = _testhelper_network(m, point, concs; speeds)
    conformation(u) = single.nodes[u][2]
    states = Vector{Int}[]
    for c in sort!(unique(last.(single.nodes)))
        members = [u for u in eachindex(single.nodes) if conformation(u) == c]
        append!(states, [collect(t) for t in Iterators.product(ntuple(_ -> members, n)...)])
    end
    index = Dict(s => q for (q, s) in enumerate(states))
    links = _testhelper_Link[]
    for (q, s) in enumerate(states), p in 1:n, l in single.links
        conformation(l.i) == conformation(l.j) && l.i == s[p] || continue
        t = copy(s)
        t[p] = l.j
        push!(links, _testhelper_Link(q, index[t], l.f, l.r, l.w, l.fast))
    end
    for l in single.links
        conformation(l.i) == conformation(l.j) && continue
        push!(links, _testhelper_Link(index[fill(l.i, n)], index[fill(l.j, n)], l.f, l.r,
                                      0, true))
    end
    _testhelper_Network([(q, conformation(s[1])) for (q, s) in enumerate(states)], links)
end

"""The steady-state turnover per active site of the concerted `n`-subunit network of `m`
(`_testhelper_protomer_network`), its rapid-equilibrium edges at `Λ` times `speeds`."""
function _testhelper_protomer_rate(m, point, concs::AbstractDict; n::Int,
                                   speeds::Matrix{BigFloat} = fill(big(1.0), size(point.K)),
                                   Λ::BigFloat = big(10.0)^30)
    network = _testhelper_protomer_network(m, point, concs; n, speeds)
    _testhelper_steady_rate(network; Λ).v / n
end

"""The guard's class-3 verdict (`_check_face`) on each face of `m`, in `_faces` order."""
function _testhelper_face_verdicts(m)
    net = EnzymeRates.Derivation._law_network(m)
    faces = EnzymeRates.Derivation._faces(m.catalytic)
    [EnzymeRates.Derivation._check_face(m, net, faces, i) for i in eachindex(faces)]
end

"""The guard's class-3 fault on each face of `m` (`_testhelper_face_verdicts`)."""
_testhelper_face_faults(m) = [v.fault for v in _testhelper_face_verdicts(m)]

"""Whether the guard's fault on a face agrees with the RE-speed oracle's verdict there: an
accepted face exactly when the oracle agrees, a rejected one exactly when it reads a speed
pattern, a second closed class, divergence, no law value or a mismatch."""
_testhelper_agrees(fault::EnzymeRates.Derivation._Fault, verdict::Symbol) =
    fault === EnzymeRates.Derivation._NO_FAULT ? verdict === :agree :
        verdict in (:pattern, :nonunique, :diverges, :law_nan, :mismatch)

"""Whether class 3's message for its verdict `v` on `m` (`_face_message`) names the face
and, when `v` leads with an edge, that edge's step line."""
function _testhelper_names_its_step(m, v::EnzymeRates.Derivation._Verdict)
    msg = EnzymeRates.Derivation._face_message(m, v)
    line = v.edge == 0 ? "" : EnzymeRates.Mechanisms.step_text(
        m.catalytic, v.edge)
    occursin(": at zero ", msg) && occursin(line, msg)
end

"""The concentrations at which `_testhelper_finite_on_every_face` reads the law of `mech`:
one `NamedTuple` per face of its catalytic graph
(`EnzymeRates.Derivation._faces`), with that face's metabolites at 0 and the others drawn
from (0.1, 10)."""
function _testhelper_face_concentrations(mech; rng = Random.default_rng())
    g = mech.catalytic
    mets = Tuple(EnzymeRates.metabolites(mech))
    map(EnzymeRates.Derivation._faces(g)) do face
        zeroed = EnzymeRates.Derivation._face_names(g, face)
        NamedTuple{mets}(Tuple(n in zeroed ? 0.0 : 0.1 + 9.9 * rand(rng) for n in mets))
    end
end

"""Whether the compiled rate law of `mech` (`compile_rate_equation`) is finite at random
positive parameters (`_testhelper_random_independent_params`) at the concentrations of
every face (`_testhelper_face_concentrations`)."""
function _testhelper_finite_on_every_face(mech; rng = Random.default_rng())
    params, Keq = _testhelper_random_independent_params(mech; rng)
    rate = compile_rate_equation(mech)
    all(concs -> isfinite(rate(concs, params, Keq)),
        _testhelper_face_concentrations(mech; rng))
end

"""The faults class 3 reports on a face (`_check_face`): the faces the RE-speed oracle
judges."""
const _testhelper_class3_faults =
    (EnzymeRates.Derivation._NONUNIQUE, EnzymeRates.Derivation._BOTTOMLESS,
     EnzymeRates.Derivation._TRAP, EnzymeRates.Derivation._SPLIT,
     EnzymeRates.Derivation._LAW_MULTI, EnzymeRates.Derivation._MULTILEVEL)

"""
The guard's fault on each face of the allosteric mechanism `am`, in the order of `_faces`
(and `_testhelper_faces`), after its interior checks pass: class 3's where `_check_face`
rejects the face, else that of admission's face condition (`_admission_face`), each
excluded edge switched off as `reading` says: a matrix of the tests' names
(`_testhelper_reading`), or the name of one of the guard's built readings
(`_testhelper_guard_readings`; an unknown one is an error), read as the package reads it.
"""
function _testhelper_admission_faults(am;
                                      reading::Union{Symbol, Matrix{Symbol}} =
                                          :all_lose_affinity)
    D = EnzymeRates.Derivation
    switch_off = Dict(name => o for (o, name) in _testhelper_switch_off_names)
    package_reading = reading isa Symbol ?
                      D._built_reading(am, _testhelper_guard_readings[reading]) :
                      map(name -> switch_off[name], reading)
    eps = D._eps_network(am, D._re_flags(am.catalytic), package_reading)
    law = D._law_network(am)
    faces = D._faces(am.catalytic)
    map(eachindex(faces)) do i
        v = D._check_face(am, law, faces, i)
        v.fault === D._NO_FAULT ? D._admission_face(am, eps, law, faces, i).fault : v.fault
    end
end

"""Whether admission's `fault` on a face agrees with the ε-path oracle's `verdict` there:
an accepted face converges, a rejected one does not."""
_testhelper_admission_agrees(fault::EnzymeRates.Derivation._Fault, verdict::Symbol) =
    fault === EnzymeRates.Derivation._NO_FAULT ? verdict === :converges :
    verdict in (:no_path, :del_nonunique, :nonunique, :direction_dependent, :wrong_limit)

"""
Whether the guard's fault on each face of the allosteric mechanism `am`
(`_testhelper_admission_faults`) agrees with the oracle that judges it: a class-3 fault
with the RE-speed oracle (`_testhelper_agrees`), an admission fault with the ε-path oracle
(`_testhelper_admission_agrees`, along the corner directions when `corners`), and an
accepted face with both. The RE-speed oracle compares with its own deletion limit (`law =
:limit`): the package cannot derive the law of a mechanism the guard rejects, so on a
rejected mechanism a face class 3 refuses as `_BOTTOMLESS` reads as a disagreement when its
0/0 is removable, as the oracle's own limit exists there. Both the faults and the ε-path
oracle read the excluded steps as the guard admitted `am` with (`_guard_with_reading`),
once the tests' own rule finds that reading consistent (`_testhelper_reading_is_consistent`,
asserted) and every check of the guard passes under it (`_verdict_under`, asserted); as the
guard's first built reading when it rejects `am`. One `Bool` per face.
"""
function _testhelper_admission_agreement(am; rng, corners::Bool = false)
    D = EnzymeRates.Derivation
    g = D._guard_with_reading(am)
    admitting = g.verdict === D._WELL_POSED ? g.reading : nothing
    admitting === nothing || @test D._verdict_under(am, admitting) === D._WELL_POSED
    reading = admitting === nothing ? :all_lose_affinity : _testhelper_reading(admitting)
    reading isa Matrix && @test _testhelper_reading_is_consistent(am, reading)
    faults = _testhelper_admission_faults(am; reading)
    faces = _testhelper_faces(am)
    respeed = _testhelper_respeed_verdicts(am; rng, law = :limit)
    map(eachindex(faults)) do i
        f = faults[i]
        f in _testhelper_class3_faults && return _testhelper_agrees(f, respeed[i])
        epath = _testhelper_admission_agrees(
            f, _testhelper_epath_verdict(am; rng, face = faces[i], corners, reading))
        f === D._NO_FAULT ? epath && respeed[i] === :agree : epath
    end
end

"""The cause the guard's message gives when conformation `c` (1 active, 2 inactive) of the
allosteric mechanism `am` excludes its rapid-equilibrium edge `k` while the edges it keeps
join the edge's two sides (`_FAST_STEP_PINNED`), before any fix."""
function _testhelper_pinned_cause(am, k::Int, c::Int)
    conf, tag = c == 1 ? ("active", ":OnlyI") : ("inactive", ":OnlyA")
    "Mechanism: in the $conf conformation the rapid-equilibrium step " *
    "$(EnzymeRates.Mechanisms.step_text(am.catalytic, k)) is tagged $tag, but the steps " *
    "that conformation keeps still join its two sides. Thermodynamics then fixes its " *
    "equilibrium constant, and a step keeps its kind in both conformations, so it cannot " *
    "be switched off."
end

"""
Check that the rate law of `m`, with one catalytic subunit, equals to 1e-20 the exact
rapid-equilibrium limit of the oracle's own law network (`_testhelper_network`,
`_testhelper_re_limit`), which deletes each conformation's excluded steps and prunes from
free E by itself, at `n_points` consistent points (`_testhelper_consistent_point`). `m`
is read without the guard (`_testhelper_law_value`).
"""
function _testhelper_check_law_against_limit(m; n_points::Int = 3, seed::Int = 1)
    sub = _testhelper_single_subunit(m)
    fitted = _testhelper_dependent_param_exprs(sub)[2]
    rng = Random.MersenneTwister(seed)
    setprecision(BigFloat, 256) do
        for _ in 1:n_points
            point, concs, params = _testhelper_law_inputs(sub, fitted, rng)
            speeds = _testhelper_draw_speeds(sub, rng)
            exact = _testhelper_re_limit(_testhelper_network(sub, point, concs; speeds))
            @test abs(_testhelper_law_value(sub, params, concs) - exact) <=
                  big(10)^-20 * abs(exact)
        end
    end
end

"""
Thirteen mechanisms whose `:OnlyI` groups bind modifiers alone, by name, built without
the guard (`@_testhelper_unguarded`): a competitive and an uncompetitive inhibitor, each
with rapid-equilibrium and with steady-state steps; a substrate's and a product's modifier
copy (the product's twice); a copy group; an inhibitor that bridges it; an essential and
a nonessential activator; an `:OnlyI` binding beside an `:OnlyA` one; and an ordered bi-bi
with a regulator. The guard rejects `copy_group_bridge` (`_BRIDGE`), whose law still
exists, and `essential_activator` (`_NO_ACTIVE_TURNOVER`), whose active conformation runs
no step, so the package derives no law for it.
"""
function _testhelper_onlyi_fixtures()
    competitive_RE = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S ⇌ ES            :: EqualAI
            ES <--> E + P         :: EqualAI
            E + I ⇌ EI            :: OnlyI
        end
    end
    competitive_SS = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S ⇌ ES            :: EqualAI
            ES <--> E + P         :: NonequalAI
            E + I <--> EI         :: OnlyI
        end
    end
    uncompetitive_RE = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S ⇌ ES            :: EqualAI
            ES <--> E + P         :: EqualAI
            ES + I ⇌ EIS      :: OnlyI
        end
    end
    uncompetitive_SS = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S <--> ES         :: EqualAI
            ES <--> E + P         :: EqualAI
            ES + I <--> EIS   :: OnlyI
        end
    end
    mod_copy_substrate = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ES                    :: EqualAI
            ES <--> E + P                 :: EqualAI
            ES + S ⇌ ESSmod    :: OnlyI
        end
    end
    mod_copy_product_twin = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ES            :: EqualAI
            ES <--> EP          :: EqualAI
            E + P ⇌ EP            :: EqualAI
            E + P ⇌ EPmod  :: OnlyI
        end
    end
    mod_copy_product_twin_nonequal = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ES            :: EqualAI
            ES <--> EP          :: EqualAI
            E + P ⇌ EP            :: NonequalAI
            E + P ⇌ EPmod  :: OnlyI
        end
    end
    copy_group_mixed = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S ⇌ ES                          :: EqualAI
            ES <--> E + P                       :: EqualAI
            (E + I ⇌ EI, ES + I ⇌ EIS)    :: OnlyI
        end
    end
    copy_group_bridge = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S <--> ES                       :: EqualAI
            ES <--> E + P                       :: EqualAI
            (E + I ⇌ EI, ES + I ⇌ EIS)    :: OnlyI
            EI + S ⇌ EIS                    :: EqualAI
        end
    end
    essential_activator = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: X
        steps: begin
            E + X ⇌ EX            :: OnlyI
            EX + S ⇌ ESX      :: EqualAI
            ESX <--> EX + P   :: EqualAI
        end
    end
    nonessential_activator = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: X
        steps: begin
            E + S ⇌ ES            :: EqualAI
            ES <--> E + P         :: EqualAI
            E + X ⇌ EX            :: OnlyI
            EX + S ⇌ ESX      :: EqualAI
            ESX <--> EX + P   :: NonequalAI
        end
    end
    with_OnlyA = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I, J
        steps: begin
            E + S ⇌ ES            :: EqualAI
            ES <--> E + P         :: NonequalAI
            E + I ⇌ EI            :: OnlyI
            ES + J ⇌ EJS      :: OnlyA
        end
    end
    bibi_regulator = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        modifiers: I
        steps: begin
            E + A ⇌ EA            :: EqualAI
            EA + B ⇌ EAB      :: EqualAI
            EAB <--> EPQ    :: NonequalAI
            EQ + P ⇌ EPQ      :: EqualAI
            E + Q <--> EQ         :: EqualAI
            EA + I ⇌ EAI      :: OnlyI
        end
        regulatory_site(1): R::NonequalAI
    end
    (; competitive_RE, competitive_SS, uncompetitive_RE, uncompetitive_SS,
     mod_copy_substrate, mod_copy_product_twin, mod_copy_product_twin_nonequal,
     copy_group_mixed, copy_group_bridge, essential_activator, nonessential_activator,
     with_OnlyA, bibi_regulator)
end

# The children of the four moves `candidate_mechanisms` runs on a plain `Mechanism` `m`,
# in its order, before its regulator-type filter and before it drops the children the
# guard rejects.
_testhelper_plain_moves(m, rxn) =
    append!(EnzymeRates.Mechanism[],
            _testhelper_move(EnzymeRates.Enumeration._expand_re_to_ss, m),
            _testhelper_move(EnzymeRates.Enumeration._expand_split_kinetic_group, m),
            _testhelper_move(EnzymeRates.Enumeration._expand_add_dead_end_regulator, m,
                             rxn),
            _testhelper_move(EnzymeRates.Enumeration._expand_to_allosteric, m, rxn))

"""
Whether admission's existence test in the inactive conformation (`_admission_interior`:
no excluded rapid-equilibrium step that cannot be switched off; steps that lose a
direction, each pointing uphill, that close no cycle and never point into free E's
component) agrees with the test's own rule on `am`, a mechanism with no `:OnlyI` group, on
which admission's active-conformation and turnover checks do not run, its excluded steps
switched off as `reading` says (a matrix or a built name, `_testhelper_reading`): its fault
with the test's exclusion structure (`_testhelper_exclusion`: a step it cannot switch off,
a cycle, an island, or none), and a limit exists exactly when no step is pinned and the
exact LP (`_testhelper_lp_existence`) is feasible.
"""
function _testhelper_existence_agrees(am;
                                      reading::Union{Symbol, Matrix{Symbol}} =
                                          :all_lose_affinity)
    D = EnzymeRates.Derivation
    names = _testhelper_reading(am, reading)
    switch_off = Dict(name => o for (o, name) in _testhelper_switch_off_names)
    v = D._admission_interior(am, map(name -> switch_off[name], names))
    ex = _testhelper_exclusion(am, 2; reading = names)
    fault = ex.failure === :fast ? D._FAST_STEP_PINNED :
            ex.failure === :cycle ? D._ARC_CYCLE :
            isempty(ex.lost) ? D._NO_FAULT : D._ISLAND
    exists = v.fault ∉ (D._FAST_STEP_PINNED, D._ARC_CYCLE)
    exists == (ex.failure !== :fast && _testhelper_lp_existence(am, 2; reading = names)) &&
        v.fault === fault
end

# ── Rate-law oracles ────────────────────────────────────────────────────────

"""The value of `p`, a polynomial over the variables `vars`, at the values `env` (by name),
in 256-bit BigFloat; each power is computed at that precision, a fractional exponent rounded
to it first."""
function _testhelper_poly_value(p::EnzymeRates.Derivation._Poly,
                                vars::EnzymeRates.Derivation._Vars,
                                env::AbstractDict{Symbol})
    setprecision(BigFloat, 256) do
        pow(x, e) = x^(BigFloat(numerator(e)) / denominator(e))
        sum((c * prod((pow(BigFloat(env[vars.names[v]]), e) for (v, e) in mo);
                      init = one(BigFloat))
             for (mo, c) in p.terms); init = zero(BigFloat))
    end
end

"""The rate per enzyme of the law `L` (`EnzymeRates.Derivation._law`), `H·Q/D`, at the
values `env` (by name: the concentrations, the independent constants and `Keq`), in 256-bit
BigFloat."""
_testhelper_evaluate_law(L::EnzymeRates.Derivation._Law, env::AbstractDict{Symbol}) =
    setprecision(BigFloat, 256) do
        _testhelper_poly_value(L.H, L.vars, env) *
            _testhelper_poly_value(L.Q, L.vars, env) /
            _testhelper_poly_value(L.D, L.vars, env)
    end

"""
The MWC law `A` per enzyme at the values `env` (by name: the concentrations, the
independents, `Keq`, the regulator constants and `L`), in 256-bit BigFloat:
`H·(fI^n·QA·DA^(n−1)·WA + L·fA^n·QI·DI^(n−1)·WI) / (fI^n·DA^n·WA + L·fA^n·DI^n·WI)`, each
site's binding polynomial raised to its multiplicity in `WA` and `WI`.
"""
function _testhelper_evaluate_law(A::EnzymeRates.Derivation._AlloLaw,
                                  env::AbstractDict{Symbol})
    setprecision(BigFloat, 256) do
        value(p) = _testhelper_poly_value(p, A.vars, env)
        n, L = A.n, BigFloat(env[:L])
        WA = prod((value(w)^k for (w, _, k) in A.sites); init = big(1))
        WI = prod((value(w)^k for (_, w, k) in A.sites); init = big(1))
        fA, fI = value(A.fA), value(A.fI)
        QA, DA = value(A.active.Q), value(A.active.D)
        QI, DI = value(A.inactive.Q), value(A.inactive.D)
        value(A.H) * (fI^n * QA * DA^(n - 1) * WA + L * fA^n * QI * DI^(n - 1) * WI) /
            (fI^n * DA^n * WA + L * fA^n * DI^n * WI)
    end
end

"""
    _testhelper_denominator_terms(m, metabolite_order) -> Set{String}

The monomials of the denominator of the rate law of the plain mechanism `m`, each written
over `metabolite_order` (every metabolite of `m`, in the order a monomial names them) like
`"A·P^2·Q"`, the constant term as `""`. They are read from the law's values, not from the
package's printed law: at random constants, `(∏ substrates − ∏ products / Keq) / v` is
interpolated on the grid `1:3` of each concentration by a polynomial of degree at most 2 in
each, in 256-bit BigFloat, the precision of `_testhelper_evaluate_law`. Errors when the
interpolant misses it off the grid, as it does when the denominator is no such polynomial
or the numerator holds more than the mass-action factor.
"""
function _testhelper_denominator_terms(m, metabolite_order)
    setprecision(BigFloat, 256) do
        rng = Random.MersenneTwister(1)
        params, Keq = _testhelper_random_independent_params(m; rng)
        law = EnzymeRates.Derivation._memo_law(m)
        g = _testhelper_graph(m)
        function _testhelper_denominator(x)
            env = Dict{Symbol, BigFloat}(k => v for (k, v) in pairs(params))
            env[:Keq] = Keq
            merge!(env, Dict(zip(metabolite_order, x)))
            (prod(env[s] for s in g.substrates) - prod(env[p] for p in g.products) / Keq) /
                _testhelper_evaluate_law(law, env)
        end
        n = length(metabolite_order)
        exponents = vec(collect(Iterators.product(ntuple(_ -> 0:2, n)...)))
        monomials(x) = [prod(x .^ e) for e in exponents]
        grid = [BigFloat.(1 .+ collect(e)) for e in exponents]
        coefficients = permutedims(reduce(hcat, monomials.(grid))) \
                       _testhelper_denominator.(grid)
        tol = big(10)^-60 * maximum(abs, coefficients)
        x = [big(3) / 2 + big(i) / 7 for i in 1:n]
        abs(monomials(x)' * coefficients - _testhelper_denominator(x)) <= tol ||
            error("the denominator of $m is no polynomial of degree at most 2 in each " *
                  "metabolite, or its numerator holds more than the mass-action factor")
        Set(join((e == 1 ? "$s" : "$s^$e" for (s, e) in zip(metabolite_order, ex) if e > 0),
                 "·")
            for (ex, c) in zip(exponents, coefficients) if abs(c) > tol)
    end
end

"""
    _testhelper_name_units(m) -> Dict{Symbol, Tuple{Rational{Int}, Rational{Int}}}

The units, as (concentration, time) exponents, of every name a rate law of `m` reads,
from the graph alone (`_testhelper_graph`), never from the law: each
concentration (1, 0); `Keq` (product copies − substrate copies, 0); a
steady-state rate constant (−copies its step takes up in its direction, −1); a
rapid-equilibrium binding's dissociation constant (1, 0); any other rapid-equilibrium
constant (copies released − copies consumed, 0); a regulator's dissociation constant
(1, 0); `L` (0, 0).
"""
function _testhelper_name_units(m)
    g = _testhelper_graph(m)
    u = Dict{Symbol, Tuple{Rational{Int}, Rational{Int}}}(
        x => (1 // 1, 0 // 1) for x in EnzymeRates.metabolites(m))
    u[:Keq] = (length(g.products) - length(g.substrates), 0 // 1)
    for st in g.steps, names in (st.names, st.inactive_names), (slot, x) in enumerate(names)
        u[x] = !st.rapid_equilibrium ?
                   (-(slot == 1 ? length(st.consumed) : length(st.released)), -1 // 1) :
               _testhelper_is_binding(st) ? (1 // 1, 0 // 1) :
                   (length(st.released) - length(st.consumed), 0 // 1)
    end
    if _testhelper_is_allosteric(m)
        for state in (:A, :I), K in _testhelper_regulator_constants(m, state)
            u[K] = (1 // 1, 0 // 1)
        end
        u[:L] = (0 // 1, 0 // 1)
    end
    u
end

"""The units of the monomial `mo` over `vars`, from the name units `units`
(`_testhelper_name_units`): the sum of each variable's units times its exponent."""
_testhelper_term_units(units::AbstractDict, vars::EnzymeRates.Derivation._Vars,
                       mo::EnzymeRates.Derivation._Mono) =
    foldl(((c, t), (v, e)) -> (c + e * units[vars.names[v]][1],
                               t + e * units[vars.names[v]][2]), mo;
          init = (0 // 1, 0 // 1))

"""
    _testhelper_check_units(m, L)

Test the units of `L`, the derived law of the concrete mechanism `m` (a `_Law`, or an
`_AlloLaw` for an allosteric `m`), against the graph's units (`_testhelper_name_units`).
In each conformation every term of `D` has one unit, and a numerator that is not zero
makes `H·Q/D` a rate per time. The unit rule's normalizer
(`EnzymeRates.Derivation._normalizer`) has `D`'s unit, so each denominator term over `N` is
dimensionless, unless its rule is `:none`, which takes no weights (`N = 1`) because the
units equation has no solution. The constant rule puts one weight of 1 on the constant term;
Cleland's and graded weights solve the units equation per concentration: they sum to 1 and
weigh each concentration's exponents to 0. In an MWC law each regulatory site's binding
polynomials are dimensionless and `fI·D_A` and `fA·D_I` share a unit, so the two
conformations' terms add.
"""
function _testhelper_check_units(m, L)
    units = _testhelper_name_units(m)
    vars = L isa EnzymeRates.Derivation._Law ? L.vars : L.active.vars
    subs = EnzymeRates.Derivation._substrate_vars(m, vars)
    _testhelper_unit(p, vs = vars) =
        only(unique(_testhelper_term_units(units, vs, mo) for mo in keys(p.terms)))
    plus(a, b) = (a[1] + b[1], a[2] + b[2])
    expo(mo) = EnzymeRates.Derivation._Exp[EnzymeRates.Derivation._mexp(mo, v)
                                           for v in findall(vars.conc)]
    for C in (L isa EnzymeRates.Derivation._Law ? (L,) : (L.active, L.inactive))
        uD = _testhelper_unit(C.D)
        nz = EnzymeRates.Derivation._normalizer(C.D, vars, subs)
        Dc = EnzymeRates.Derivation._split_conc(C.D, vars)
        uN = foldl((acc, (mo, λ)) -> plus(acc, λ .* _testhelper_unit(Dc[mo])), nz;
                   init = (0 // 1, 0 // 1))
        # A constant term is the normalizer whenever `D` has one.
        haskey(Dc, EnzymeRates.Derivation._Mono()) &&
            @test nz == [EnzymeRates.Derivation._Mono() => 1 // 1]
        if isempty(nz)
            # No weights solve the units equation: [1; 0] is outside the span of [1; a_m].
            M = reduce(hcat, [EnzymeRates.Derivation._Exp[1; expo(mo)] for mo in keys(Dc)])
            @test rank(Float64.(M)) < rank(Float64.([M [1; zeros(Int, size(M, 1) - 1)]]))
        else
            @test uN == uD
            @test sum(last, nz) == 1
            @test iszero(sum(λ * expo(mo) for (mo, λ) in nz))
        end
        iszero(C.Q) ||
            @test plus(_testhelper_unit(L.H), _testhelper_unit(C.Q)) ==
                  plus(uD, (0 // 1, -1 // 1))
    end
    if L isa EnzymeRates.Derivation._AlloLaw
        @test plus(_testhelper_unit(L.fI), _testhelper_unit(L.active.D)) ==
              plus(_testhelper_unit(L.fA), _testhelper_unit(L.inactive.D))
        for (WA, WI, _) in L.sites
            @test _testhelper_unit(WA, L.vars) == _testhelper_unit(WI, L.vars) ==
                  (0 // 1, 0 // 1)
        end
    end
    nothing
end

"""The value at `env` (by name), in BigFloat, of the normalizer `nz` of the denominator
`D` over `vars`: Π c(m)^λ_m over the pairs `m => λ_m` of `nz`, `c(m)` the coefficient of
the concentration monomial `m` in `D`, and 1 when `nz` is empty."""
function _testhelper_norm_value(nz, D, vars, env)
    Dc = EnzymeRates.Derivation._split_conc(D, vars)
    prod((_testhelper_poly_value(Dc[mo], vars, env)^BigFloat(λ) for (mo, λ) in nz);
         init = big(1))
end

"""
V×τ of the edges of the plain mechanism `m` that `mask` keeps, counted by the test from its
own reading of the graph (`_testhelper_re_segments`): the segments times the spanning
trees of the multigraph whose edges are the kept steady-state steps between segments,
parallel steps counted apart, by the matrix-tree theorem in `BigInt`. One segment counts
1, an empty mask 0.
"""
_testhelper_laplacian_tree_count(c::EnzymeRates.Mechanisms.CatalyticScheme,
                                 mask::BitVector) =
    _testhelper_laplacian_tree_count(_testhelper_plain_of(c), mask)
function _testhelper_laplacian_tree_count(m::EnzymeRates.Mechanism, mask::BitVector)
    g = _testhelper_graph(m)
    kept = BitVector([mask[k] for k in EnzymeRates.Derivation._flat_edges(m.catalytic)])
    segments, _ = _testhelper_re_segments(g, kept)
    V = length(segments)
    V <= 1 && return big(V)
    seg = zeros(Int, length(g.forms))
    for (i, s) in enumerate(segments), f in s
        seg[f] = i
    end
    lap = zeros(BigInt, V, V)
    for (j, s) in enumerate(g.steps)
        kept[j] && !s.rapid_equilibrium || continue
        a, b = seg[s.from], seg[s.to]
        a == b && continue
        lap[a, a] += 1; lap[b, b] += 1; lap[a, b] -= 1; lap[b, a] -= 1
    end
    V * det(lap[2:end, 2:end])
end

# A random-order ter-ter (all binding/release orders, all SS): V×τ ≈ 5.9M, far
# above any complexity threshold. Shared by the enumerator's term-limit test and
# identify's derivation-guard test.
_testhelper_random_terter() = @enzyme_mechanism begin
    substrates: S1, S2, S3
    products:   P1, P2, P3
    steps: begin
        E + S1 <--> ES1; E + S2 <--> ES2; E + S3 <--> ES3
        ES1 + S2 <--> ES1S2; ES1 + S3 <--> ES1S3; ES2 + S1 <--> ES1S2
        ES2 + S3 <--> ES2S3; ES3 + S1 <--> ES1S3; ES3 + S2 <--> ES2S3
        ES1S2 + S3 <--> ES1S2S3; ES1S3 + S2 <--> ES1S2S3
        ES2S3 + S1 <--> ES1S2S3; ES1S2S3 <--> EP1P2P3
        EP1P2P3 <--> EP1P2 + P3; EP1P2P3 <--> EP1P3 + P2
        EP1P2P3 <--> EP2P3 + P1; EP1P2 <--> EP1 + P2
        EP1P2 <--> EP2 + P1; EP1P3 <--> EP1 + P3
        EP1P3 <--> EP3 + P1; EP2P3 <--> EP2 + P3
        EP2P3 <--> EP3 + P2; EP1 <--> E + P1
        EP2 <--> E + P2; EP3 <--> E + P3
    end
end

"""The rate-law key and canonical order PASS1 (`_pass1_record`) gives the concrete
mechanism `m`."""
_testhelper_pass1_canonical(m) = EnzymeRates._pass1_record(_testhelper_candidate(m)).canon

# ── Printed-law oracles ─────────────────────────────────────────────────────

"""The exact value of an exponent: an integer or a ratio `(3/2)` in a printed law, or a
`Rational` literal in a rendered dependent (`_testhelper_power_expr`)."""
_testhelper_exponent(x::Integer) = x // 1
_testhelper_exponent(x::Rational) = x
function _testhelper_exponent(ex::Expr)
    ex.head === :call && ex.args[1] === :/ && length(ex.args) == 3 ||
        error("unexpected exponent $ex in a printed law")
    _testhelper_exponent(ex.args[2]) // _testhelper_exponent(ex.args[3])
end

"""The value of the expression `ex` of a printed law or a rendered dependent at the names
`env`, in the current BigFloat precision: `+`, `-`, `*`, `/`, `sqrt` and `^` with an exact
exponent."""
function _testhelper_printed_value(ex, env::AbstractDict{Symbol, BigFloat})
    ex isa Symbol && return env[ex]
    ex isa Number && return BigFloat(ex)
    ex isa Expr && ex.head === :call || error("unexpected $ex in a printed law")
    op, args = ex.args[1], ex.args[2:end]
    op === :^ && return _testhelper_printed_value(args[1], env)^
                        BigFloat(_testhelper_exponent(args[2]))
    a = [_testhelper_printed_value(x, env) for x in args]
    op === :+ ? sum(a) : op === :* ? prod(a) : op === :/ ? a[1] / a[2] :
    op === :- ? (length(a) == 1 ? -a[1] : a[1] - a[2]) : op === :sqrt ? sqrt(a[1]) :
    error("unexpected operator $op in a printed law")
end

"""Every name the expression `ex` binds or reads: each symbol except a called
function's."""
function _testhelper_names_read(ex)
    ex isa Symbol && return Set([ex])
    ex isa Expr || return Set{Symbol}()
    union(Set{Symbol}(),
          (_testhelper_names_read(a) for a in (ex.head === :call ? ex.args[2:end] :
                                                ex.args))...)
end

"""
    _testhelper_eval_rate_lines(s, params, concs, Keq) -> Dict{Symbol, BigFloat}

Every name a printed law `s` (`rate_equation_string`, in full or in coefficients) binds,
evaluated in 256-bit BigFloat without `eval`, at `params` and `concs` (NamedTuples or
dictionaries by name) and the equilibrium constant `Keq`. The law runs as Julia runs it,
top to bottom, with `Keq` bound before its first line: its destructuring lines bind their
names from `params` and `concs`, and a line that reads a name no earlier line binds is an
error. Comment lines are skipped.
"""
function _testhelper_eval_rate_lines(s::AbstractString, params, concs, Keq)
    setprecision(BigFloat, 256) do
        given = Dict{Symbol, BigFloat}(k => BigFloat(x) for (k, x) in pairs(params))
        for (k, x) in pairs(concs)
            given[k] = BigFloat(x)
        end
        env = Dict{Symbol, BigFloat}(:Keq => BigFloat(Keq))
        for l in split(s, '\n')
            (isempty(strip(l)) || startswith(lstrip(l), "#")) && continue
            ex = Meta.parse(l)
            lhs, rhs = ex.args
            if lhs isa Expr
                foreach(x -> env[x] = given[x], lhs.args[1].args)
            elseif all(x -> haskey(env, x), _testhelper_names_read(rhs))
                env[lhs] = _testhelper_printed_value(rhs, env)
            else
                error("a printed law reads a name before it binds it: $ex")
            end
        end
        env
    end
end

"""The rate `v` a printed law `s` gives at `params`, `concs` and `Keq`, in 256-bit
BigFloat (`_testhelper_eval_rate_lines`)."""
_testhelper_eval_rate_string(s::AbstractString, params, concs, Keq) =
    _testhelper_eval_rate_lines(s, params, concs, Keq)[:v]

const _testhelper_artifact_patterns = (r"\^1(?![\d/.)])", r"(?<![\w.)])1 \^",
                                       r"\* 1(?![\d./])", r"L \* 1(?!\d)", r"\(1\)",
                                       r"\^\(1/1\)")

"""The printing artifacts in the printed law `s`: an exponent 1 (`^1`, `^(1/1)`), 1 raised
to a power (`1 ^`), a factor 1 (`* 1`, `L * 1`) or a parenthesized 1."""
_testhelper_print_artifacts(s::AbstractString) =
    String[m.match for r in _testhelper_artifact_patterns for m in eachmatch(r, s)]

"""
The worst relative error, over `points` consistent points (`_testhelper_law_inputs`, seed
`seed`), of `m`'s printed law and its coefficient form (`rate_equation_string`), read back
in 256-bit BigFloat (`_testhelper_eval_rate_string`), against its derived law
(`EnzymeRates.Derivation._memo_law`). `m` passes the guard; an
allosteric mechanism's point is drawn at one catalytic subunit, and the law is read at its
own multiplicity.
"""
function _testhelper_printed_law_error(m; points::Int = 2, seed::Int = 31)
    L = EnzymeRates.Derivation._memo_law(m)
    fitted = collect(EnzymeRates.Derivation._solve(m).fitted)
    texts = (rate_equation_string(m), rate_equation_string(m; coefficients = true))
    rng = Random.MersenneTwister(seed)
    worst = big(0.0)
    for _ in 1:points
        _, concs, params = _testhelper_law_inputs(_testhelper_single_subunit(m), fitted,
                                                  rng)
        law = _testhelper_evaluate_law(L, merge(params, concs))
        for text in texts
            v = _testhelper_eval_rate_string(text, params, concs, params[:Keq])
            worst = max(worst, abs(v - law) / abs(law))
        end
    end
    worst
end

# ── Mechanism test specifications ───────────────────────────────────────────

const MECHANISM_TEST_SPECS = _testhelper_MechanismTestSpec[]

# 1. Uni-Uni (simplest): E + S ⇌ ES ⇌ E + P
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> ES
            ES <--> E + P
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Uni-Uni",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P],
        expected_n_states=2,
        expected_n_steps=2,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=3,
        analytical_rate_fn=(p, c) -> begin
            num = p.k1f * p.k2f * c.S - p.k1r * p.k2r * c.P
            denom = p.k1r + p.k2f + p.k1f * c.S + p.k2r * c.P
            p.Et * num / denom
        end
    ))
end

# 2. Segel Uni Uni (replaces Three-Step Iso): E + A ⇌ EA ⇌ EP ⇌ E + P
#    Reference: Segel, Enzyme Kinetics, Eq. IX-8
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A
        products: P
        steps: begin
            E + A <--> EA
            EA <--> EP
            EP <--> E + P
        end
    end

    # Segel Eq. IX-8: Uni Uni steady-state rate
    function _testhelper_rate_uni_uni(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, Etotal) = params
        (; A, P) = concs
        num = k1f * k2f * k3f * A - k1r * k2r * k3r * P
        denom = (k1r * k2r + k1r * k3f + k2f * k3f) +
                k1f * (k2r + k2f + k3f) * A +
                k3r * (k1r + k2r + k2f) * P
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Uni Uni",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :P],
        expected_n_states=3,
        expected_n_steps=3,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) -> _testhelper_rate_uni_uni(merge(p, (Etotal=p.Et,)), c)
    ))
end

# 3. Segel Iso Uni Uni (new): E + A ⇌ EA ⇌ EP ⇌ F + P, F ⇌ E
#    Reference: Segel, Enzyme Kinetics, Eq. IX-45
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A
        products: P
        steps: begin
            E + A <--> EA
            EA <--> EP
            EP <--> F + P
            F <--> E
        end
    end

    # Segel Eq. IX-45: Iso Uni Uni steady-state rate
    function _testhelper_rate_iso_uni_uni(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, Etotal) = params
        (; A, P) = concs
        num = k1f * k2f * k3f * k4f * A - k1r * k2r * k3r * k4r * P
        denom = (k4f + k4r) * (k1r * k3f + k1r * k2r + k2f * k3f) +
                k1f * (k2f * k3f + k2f * k4f + k2r * k4f + k3f * k4f) * A +
                k3r * (k1r * k2r + k1r * k4r + k2f * k4r + k2r * k4r) * P +
                k1f * k3r * (k2f + k2r) * A * P
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Iso Uni Uni",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :P],
        expected_n_states=4,
        expected_n_steps=4,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=7,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_iso_uni_uni(merge(p, (Etotal=p.Et,)), c)
    ))
end

# 4. Segel Ordered Uni Bi (replaces Seq Uni-Bi): E + A ⇌ (EA≡EPQ) ⇌ EQ + P ⇌ E + Q
#    Reference: Segel, Enzyme Kinetics, Eq. IX-60
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A
        products: P, Q
        steps: begin
            E + A <--> EA
            EA <--> EQ + P
            EQ <--> E + Q
        end
    end

    # Segel Eq. IX-60: Ordered Uni Bi steady-state rate
    function _testhelper_rate_ordered_uni_bi(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, Etotal) = params
        (; A, P, Q) = concs
        num = k1f * k2f * k3f * A - k1r * k2r * k3r * P * Q
        denom = k3f * (k2f + k1r) +
                k1f * (k2f + k3f) * A +
                k1r * k2r * P +
                k3r * (k2f + k1r) * Q +
                k1f * k2r * A * P +
                k2r * k3r * P * Q
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Ordered Uni Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :P, :Q],
        expected_n_states=3,
        expected_n_steps=3,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_ordered_uni_bi(merge(p, (Etotal=p.Et,)), c)
    ))
end

# 5. Segel Ordered Bi Bi (replaces Seq Bi-Bi):
#    E + A ⇌ EA + B ⇌ (EAB≡EPQ) ⇌ EQ + P ⇌ E + Q
#    Reference: Segel, Enzyme Kinetics, Eq. IX-87
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A <--> EA
            EA + B <--> EAB
            EAB <--> EQ + P
            EQ <--> E + Q
        end
    end

    # Segel Eq. IX-87: Ordered Bi Bi steady-state rate
    function _testhelper_rate_ordered_bi_bi(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, Etotal) = params
        (; A, B, P, Q) = concs
        num = k1f * k2f * k3f * k4f * A * B - k1r * k2r * k3r * k4r * P * Q
        denom = k1r * k4f * (k2r + k3f) +
                k1f * k4f * (k2r + k3f) * A +
                k2f * k3f * k4f * B +
                k1r * k2r * k3r * P +
                k1r * k4r * (k2r + k3f) * Q +
                k1f * k2f * (k3f + k4f) * A * B +
                k1f * k2r * k3r * A * P +
                k2f * k3f * k4r * B * Q +
                k3r * k4r * (k1r + k2r) * P * Q +
                k1f * k2f * k3r * A * B * P +
                k2f * k3r * k4r * B * P * Q
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Ordered Bi Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :P, :Q],
        expected_n_states=4,
        expected_n_steps=4,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=7,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_ordered_bi_bi(merge(p, (Etotal=p.Et,)), c),
    ))
end

# 6. Segel Theorell-Chance Bi Bi: E + A ⇌ EA, EA + B ⇌ EQ + P, EQ ⇌ E + Q
#    B binds and P leaves in one step, which carries metabolites on both sides.
#    Reference: Segel, Enzyme Kinetics, Eq. IX-122
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A <--> EA
            EA + B <--> EQ + P
            EQ <--> E + Q
        end
    end

    # Segel Eq. IX-122: Theorell-Chance Bi Bi steady-state rate
    function _testhelper_rate_theorell_chance_bi_bi(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, Etotal) = params
        (; A, B, P, Q) = concs
        num = k1f * k2f * k3f * A * B - k1r * k2r * k3r * P * Q
        denom = k1r * k3f +
                k1f * k3f * A +
                k2f * k3f * B +
                k1r * k2r * P +
                k1r * k3r * Q +
                k1f * k2f * A * B +
                k1f * k2r * A * P +
                k2f * k3r * B * Q +
                k2r * k3r * P * Q
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Theorell-Chance Bi Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :P, :Q],
        expected_n_states=3,
        expected_n_steps=3,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_theorell_chance_bi_bi(merge(p, (Etotal=p.Et,)), c),
    ))
end

# 7. Segel Ping Pong Bi Bi (replaces Ping-Pong Bi-Bi):
#    E + A ⇌ (EA≡FP) ⇌ F + P, F + B ⇌ (FB≡EQ) ⇌ E + Q
#    Reference: Segel, Enzyme Kinetics, Eq. IX-140
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A <--> EA
            EA <--> F + P
            F + B <--> FB
            FB <--> E + Q
        end
    end

    # Segel Eq. IX-140: Ping Pong Bi Bi steady-state rate
    function _testhelper_rate_ping_pong_bi_bi(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, Etotal) = params
        (; A, B, P, Q) = concs
        num = k1f * k2f * k3f * k4f * A * B - k1r * k2r * k3r * k4r * P * Q
        denom = k1f * k2f * (k3r + k4f) * A +
                k3f * k4f * (k1r + k2f) * B +
                k1r * k2r * (k3r + k4f) * P +
                k3r * k4r * (k1r + k2f) * Q +
                k1f * k3f * (k2f + k4f) * A * B +
                k1f * k2r * (k3r + k4f) * A * P +
                k3f * k4r * (k1r + k2f) * B * Q +
                k2r * k4r * (k1r + k3r) * P * Q
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Ping Pong Bi Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :P, :Q],
        expected_n_states=4,
        expected_n_steps=4,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=7,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_ping_pong_bi_bi(
                merge(p, (Etotal=p.Et,)), c),
    ))
end

# 8. Segel Ordered Ter Bi (replaces Seq Ter-Bi):
#     E + A ⇌ EA + B ⇌ EAB + C ⇌ (EABC≡EPQ) ⇌ EQ + P ⇌ E + Q
#     Reference: Segel, Enzyme Kinetics, Eq. IX-195
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B, C
        products: P, Q
        steps: begin
            E + A <--> EA
            EA + B <--> EAB
            EAB + C <--> EABC
            EABC <--> EQ + P
            EQ <--> E + Q
        end
    end

    # Segel Eq. IX-195: Ordered Ter Bi steady-state rate
    function _testhelper_rate_ordered_ter_bi(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, k5f, k5r, Etotal) = params
        (; A, B, C, P, Q) = concs
        num = k1f * k2f * k3f * k4f * k5f * A * B * C -
              k1r * k2r * k3r * k4r * k5r * P * Q
        denom = # constant
            k1r * k2r * k5f * (k3r + k4f) +
            # single substrate/product
            k1f * k2r * k5f * (k3r + k4f) * A +
            k1r * k3f * k4f * k5f * C +
            k1r * k2r * k3r * k4r * P +
            k1r * k2r * k5r * (k3r + k4f) * Q +
            # two substrates/products
            k1f * k2f * k5f * (k3r + k4f) * A * B +
            k1f * k3f * k4f * k5f * A * C +
            k2f * k3f * k4f * k5f * B * C +
            k1f * k2r * k3r * k4r * A * P +
            k1r * k3f * k4f * k5r * C * Q +
            k4r * k5r * (k1r * k2r + k1r * k3r + k2r * k3r) * P * Q +
            # three substrates/products
            k1f * k2f * k3f * (k4f + k5f) * A * B * C +
            k1f * k2f * k3r * k4r * A * B * P +
            k2f * k3f * k4f * k5r * B * C * Q +
            k1r * k3f * k4r * k5r * C * P * Q +
            k2f * k3r * k4r * k5r * B * P * Q +
            # four substrates/products
            k1f * k2f * k3f * k4r * A * B * C * P +
            k2f * k3f * k4r * k5r * B * C * P * Q
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Ordered Ter Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :C, :P, :Q],
        expected_n_states=5,
        expected_n_steps=5,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=9,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_ordered_ter_bi(merge(p, (Etotal=p.Et,)), c)
    ))
end

# 9. Segel Ordered Ter Ter (replaces Seq Ter-Ter):
#     E + A ⇌ EA + B ⇌ EAB + C ⇌ (EABC≡EPQR) ⇌ EQR + P ⇌ ER + Q ⇌ E + R
#     Reference: Segel, Enzyme Kinetics, Eq. IX-261
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B, C
        products: P, Q, R
        steps: begin
            E + A <--> EA
            EA + B <--> EAB
            EAB + C <--> EABC
            EABC <--> EQR + P
            EQR <--> ER + Q
            ER <--> E + R
        end
    end

    # Segel Eq. IX-261: Ordered Ter Ter steady-state rate
    function _testhelper_rate_ordered_ter_ter(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, k5f, k5r, k6f, k6r, Etotal) = params
        (; A, B, C, P, Q, R) = concs
        num = k1f * k2f * k3f * k4f * k5f * k6f * A * B * C -
              k1r * k2r * k3r * k4r * k5r * k6r * P * Q * R
        denom = # constant
            k1r * k2r * k5f * k6f * (k3r + k4f) +
            # single substrate/product
            k1f * k2r * k5f * k6f * (k3r + k4f) * A +
            k1r * k3f * k4f * k5f * k6f * C +
            k1r * k2r * k3r * k4r * k6f * P +
            k1r * k2r * k5f * k6r * (k3r + k4f) * R +
            # two substrates/products
            k1f * k2f * k5f * k6f * (k3r + k4f) * A * B +
            k1f * k3f * k4f * k5f * k6f * A * C +
            k1f * k2r * k3r * k4r * k6f * A * P +
            k2f * k3f * k4f * k5f * k6f * B * C +
            k1r * k3f * k4f * k5f * k6r * C * R +
            k1r * k2r * k3r * k4r * k5r * P * Q +
            k1r * k2r * k3r * k4r * k6r * P * R +
            k1r * k2r * k5r * k6r * (k3r + k4f) * Q * R +
            # three substrates/products
            k1f * k2f * k3f * (k4f * k5f + k4f * k6f + k5f * k6f) * A * B * C +
            k1f * k2f * k3r * k4r * k6f * A * B * P +
            k1f * k2r * k3r * k4r * k5r * A * P * Q +
            k2f * k3f * k4f * k5f * k6r * B * C * R +
            k1r * k3f * k4f * k5r * k6r * C * Q * R +
            k4r * k5r * k6r * (k1r * k2r + k1r * k3r + k2r * k3r) * P * Q * R +
            # four substrates/products
            k1f * k2f * k3f * k4r * k6f * A * B * C * P +
            k1f * k2f * k3f * k4f * k5r * A * B * C * Q +
            k1f * k2f * k3r * k4r * k5r * A * B * P * Q +
            k2f * k3f * k4f * k5r * k6r * B * C * Q * R +
            k2f * k3r * k4r * k5r * k6r * B * P * Q * R +
            k1r * k3f * k4r * k5r * k6r * C * P * Q * R +
            # five substrates/products
            k1f * k2f * k3f * k4r * k5r * A * B * C * P * Q +
            k2f * k3f * k4r * k5r * k6r * B * C * P * Q * R
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Ordered Ter Ter",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :C, :P, :Q, :R],
        expected_n_states=6,
        expected_n_steps=6,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=11,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_ordered_ter_ter(
                merge(p, (Etotal=p.Et,)), c)
    ))
end

# 10. Segel Bi Uni Uni Uni Ping Pong Ter Bi (new):
#     E + A ⇌ EA + B ⇌ (EAB≡FP) ⇌ F + P, F + C ⇌ (FC≡EQ) ⇌ E + Q
#     Reference: Segel, Enzyme Kinetics, Eq. IX-228
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B, C
        products: P, Q
        steps: begin
            E + A <--> EA
            EA + B <--> EAB
            EAB <--> F + P
            F + C <--> FC
            FC <--> E + Q
        end
    end

    # Segel Eq. IX-228: Bi Uni Uni Uni Ping Pong Ter Bi steady-state rate
    function _testhelper_rate_bi_uni_uni_uni_ping_pong_ter_bi(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, k5f, k5r, Etotal) = params
        (; A, B, C, P, Q) = concs
        num = k1f * k2f * k3f * k4f * k5f * A * B * C -
              k1r * k2r * k3r * k4r * k5r * P * Q
        denom = # single substrate/product
            k1r * k4f * k5f * (k2r + k3f) * C +
            k1r * k2r * k3r * (k4r + k5f) * P +
            k1r * k4r * k5r * (k2r + k3f) * Q +
            # two substrates/products
            k1f * k2f * k3f * (k4r + k5f) * A * B +
            k1f * k4f * k5f * (k2r + k3f) * A * C +
            k1f * k2r * k3r * (k4r + k5f) * A * P +
            k2f * k3f * k4f * k5f * B * C +
            k2f * k3f * k4r * k5r * B * Q +
            k1r * k4f * k5r * (k2r + k3f) * C * Q +
            k3r * k5r * (k1r * k2r + k1r * k4r + k2r * k4r) * P * Q +
            # three substrates/products
            k1f * k2f * k4f * (k3f + k5f) * A * B * C +
            k1f * k2f * k3r * (k4r + k5f) * A * B * P +
            k2f * k3f * k4f * k5r * B * C * Q +
            k2f * k3r * k4r * k5r * B * P * Q
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Bi Uni Uni Uni PP Ter Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :C, :P, :Q],
        expected_n_states=5,
        expected_n_steps=5,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=9,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_bi_uni_uni_uni_ping_pong_ter_bi(
                merge(p, (Etotal=p.Et,)), c)
    ))
end

# 11. Random-order Bi-Bi (branched): Two substrate binding orders converge
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A <--> EA
            E + B <--> EB
            EA + B <--> EAB
            EB + A <--> EAB
            EAB <--> EPQ
            EPQ <--> EQ + P
            EQ <--> E + Q
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Random-order Bi-Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :P, :Q],
        expected_n_states=6,
        expected_n_steps=7,
        expected_n_haldane_constraints=1,
        expected_n_wegscheider_constraints=1,
        expected_n_independent_params=12,
    ))
end

# 11b. Random-order, chemistry-SS Bi-Bi: two substrate binding orders,
#      a steady-state chemistry step, single product. ODE is ground truth.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S1, S2
        products: P
        steps: begin
            E + S1 ⇌ ES1
            E + S2 ⇌ ES2
            ES1 + S2 <--> ES1S2
            ES2 + S1 <--> ES1S2
            ES1S2 <--> EP
            EP ⇌ E + P
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Numerator: random chem-SS (RE/SS)",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S1, :S2, :P],
        expected_n_states=5,
        expected_n_steps=6,
        expected_n_haldane_constraints=1,
        expected_n_wegscheider_constraints=1,
        expected_n_independent_params=7,
    ))
end

# 11c. Catalytic isomerization RE, binding+release SS: random-order binding
#      and product release around a rapid-equilibrium chemistry step.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S1, S2
        products: P1, P2
        steps: begin
            E + S1 ⇌ ES1
            E + S2 ⇌ ES2
            ES1 + S2 <--> ES1S2
            ES2 + S1 <--> ES1S2
            ES1S2 ⇌ EP1P2
            EP1P2 <--> EP1 + P2
            EP1P2 <--> EP2 + P1
            EP1 ⇌ E + P1
            EP2 ⇌ E + P2
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Numerator: RE-chemistry",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S1, :S2, :P1, :P2],
        expected_n_states=7,
        expected_n_steps=9,
        expected_n_haldane_constraints=1,
        expected_n_wegscheider_constraints=2,
        expected_n_independent_params=10,
    ))
end

# 11d. Single-RE-segment with a redundant SS binding branch (one branch
#      RE, one SS). ODE is ground truth.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S1, S2
        products: P
        steps: begin
            E + S1 ⇌ ES1
            E + S2 ⇌ ES2
            ES1 + S2 ⇌ ES1S2
            ES2 + S1 <--> ES1S2
            ES1S2 <--> EP
            EP ⇌ E + P
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Numerator: redundant SS-bind",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S1, :S2, :P],
        expected_n_states=5,
        expected_n_steps=6,
        expected_n_haldane_constraints=1,
        expected_n_wegscheider_constraints=1,
        expected_n_independent_params=6,
    ))
end

# 12. Segel Bi Uni Uni Bi Ping Pong Ter Ter (new):
#     E + A ⇌ EA + B ⇌ (EAB≡FP) ⇌ F + P, F + C ⇌ (FC≡EQR) ⇌ ER + Q ⇌ E + R
#     Reference: Segel, Enzyme Kinetics, Eq. IX-278
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B, C
        products: P, Q, R
        steps: begin
            E + A <--> EA
            EA + B <--> EAB
            EAB <--> F + P
            F + C <--> FC
            FC <--> ER + Q
            ER <--> E + R
        end
    end

    # Segel Eq. IX-278: Bi Uni Uni Bi Ping Pong Ter Ter steady-state rate
    function _testhelper_rate_bi_uni_uni_bi_ping_pong_ter_ter(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, k5f, k5r, k6f, k6r, Etotal) = params
        (; A, B, C, P, Q, R) = concs
        num = k1f * k2f * k3f * k4f * k5f * k6f * A * B * C -
              k1r * k2r * k3r * k4r * k5r * k6r * P * Q * R
        denom = # single substrate/product
            k1r * k4f * k5f * k6f * (k2r + k3f) * C +
            k1r * k2r * k3r * k6f * (k4r + k5f) * P +
            # two substrates/products
            k1f * k2f * k3f * k6f * (k4r + k5f) * A * B +
            k1f * k4f * k5f * k6f * (k2r + k3f) * A * C +
            k1f * k2r * k3r * k6f * (k4r + k5f) * A * P +
            k2f * k3f * k4f * k5f * k6f * B * C +
            k1r * k4f * k5f * k6r * (k2r + k3f) * C * R +
            k1r * k2r * k3r * k4r * k5r * P * Q +
            k1r * k2r * k3r * k6r * (k4r + k5f) * P * R +
            k1r * k4r * k5r * k6r * (k2r + k3f) * Q * R +
            # three substrates/products
            k1f * k2f * k4f * (k3f * k5f + k3f * k6f + k5f * k6f) * A * B * C +
            k1f * k2f * k3r * k6f * (k4r + k5f) * A * B * P +
            k1f * k2f * k3f * k4r * k5r * A * B * Q +
            k1f * k2r * k3r * k4r * k5r * A * P * Q +
            k2f * k3f * k4f * k5f * k6r * B * C * R +
            k2f * k3f * k4r * k5r * k6r * B * Q * R +
            k1r * k4f * k5r * k6r * (k2r + k3f) * C * Q * R +
            k3r * k5r * k6r * (k1r * k2r + k1r * k4r + k2r * k4r) * P * Q * R +
            # four substrates/products
            k1f * k2f * k3f * k4f * k5r * A * B * C * Q +
            k1f * k2f * k3r * k4r * k5r * A * B * P * Q +
            k2f * k3f * k4f * k5r * k6r * B * C * Q * R +
            k2f * k3r * k4r * k5r * k6r * B * P * Q * R
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Bi Uni Uni Bi PP Ter Ter",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :C, :P, :Q, :R],
        expected_n_states=6,
        expected_n_steps=6,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=11,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_bi_uni_uni_bi_ping_pong_ter_ter(
                merge(p, (Etotal=p.Et,)), c)
    ))
end

# 13. Segel Bi Bi Uni Uni Ping Pong Ter Ter (new):
#     E + A ⇌ EA + B ⇌ (EAB≡FPQ) ⇌ FQ + P, FQ ⇌ F + Q, F + C ⇌ (FC≡ER) ⇌ E + R
#     Reference: Segel, Enzyme Kinetics, Eq. IX-288
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B, C
        products: P, Q, R
        steps: begin
            E + A <--> EA
            EA + B <--> EAB
            EAB <--> FQ + P
            FQ <--> F + Q
            F + C <--> FC
            FC <--> E + R
        end
    end

    # Segel Eq. IX-288: Bi Bi Uni Uni Ping Pong Ter Ter steady-state rate
    function _testhelper_rate_bi_bi_uni_uni_ping_pong_ter_ter(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, k5f, k5r, k6f, k6r, Etotal) = params
        (; A, B, C, P, Q, R) = concs
        num = k1f * k2f * k3f * k4f * k5f * k6f * A * B * C -
              k1r * k2r * k3r * k4r * k5r * k6r * P * Q * R
        denom = # single substrate/product
            k1r * k4f * k5f * k6f * (k2r + k3f) * C +
            k1r * k4f * k5r * k6r * (k2r + k3f) * R +
            # two substrates/products
            k1f * k2f * k3f * k4f * (k5r + k6f) * A * B +
            k1f * k4f * k5f * k6f * (k2r + k3f) * A * C +
            k2f * k3f * k4f * k5f * k6f * B * C +
            k2f * k3f * k4f * k5r * k6r * B * R +
            k1r * k2r * k3r * k5f * k6f * C * P +
            k1r * k4f * k5f * k6r * (k2r + k3f) * C * R +
            k1r * k2r * k3r * k4r * (k5r + k6f) * P * Q +
            k1r * k2r * k3r * k5r * k6r * P * R +
            k1r * k4r * k5r * k6r * (k2r + k3f) * Q * R +
            # three substrates/products
            k1f * k2f * k5f * (k3f * k4f + k3f * k6f + k4f * k6f) * A * B * C +
            k1f * k2f * k3f * k4r * (k5r + k6f) * A * B * Q +
            k1f * k2r * k3r * k5f * k6f * A * C * P +
            k1f * k2r * k3r * k4r * (k5r + k6f) * A * P * Q +
            k2f * k3f * k4f * k5f * k6r * B * C * R +
            k2f * k3f * k4r * k5r * k6r * B * Q * R +
            k1r * k2r * k3r * k5f * k6r * C * P * R +
            k3r * k4r * k6r * (k1r * k2r + k1r * k5r + k2r * k5r) * P * Q * R +
            # four substrates/products
            k1f * k2f * k3r * k5f * k6f * A * B * C * P +
            k1f * k2f * k3r * k4r * (k5r + k6f) * A * B * P * Q +
            k2f * k3r * k4r * k5r * k6r * B * P * Q * R
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Bi Bi Uni Uni PP Ter Ter",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :C, :P, :Q, :R],
        expected_n_states=6,
        expected_n_steps=6,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=11,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_bi_bi_uni_uni_ping_pong_ter_ter(
                merge(p, (Etotal=p.Et,)), c)
    ))
end

# 14. Segel Hexa Uni Ping Pong (new):
#     E + A ⇌ (EA≡FP) ⇌ F + P, F + B ⇌ (FB≡GQ) ⇌ G + Q, G + C ⇌ (GC≡ER) ⇌ E + R
#     Reference: Segel, Enzyme Kinetics, Eq. IX-308
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B, C
        products: P, Q, R
        steps: begin
            E + A <--> EA
            EA <--> F + P
            F + B <--> FB
            FB <--> G + Q
            G + C <--> GC
            GC <--> E + R
        end
    end

    # Segel Eq. IX-308: Hexa Uni Ping Pong steady-state rate
    function _testhelper_rate_hexa_uni_ping_pong(params, concs)
        (; k1f, k1r, k2f, k2r, k3f, k3r, k4f, k4r, k5f, k5r, k6f, k6r, Etotal) = params
        (; A, B, C, P, Q, R) = concs
        num = k1f * k2f * k3f * k4f * k5f * k6f * A * B * C -
              k1r * k2r * k3r * k4r * k5r * k6r * P * Q * R
        denom = # two substrates/products (9 classes, each with 2 terms → factored)
            k1f * k2f * k3f * k4f * (k5r + k6f) * A * B +
            k1f * k2f * k5f * k6f * (k3r + k4f) * A * C +
            k1f * k2f * k3r * k4r * (k5r + k6f) * A * Q +
            k3f * k4f * k5f * k6f * (k1r + k2f) * B * C +
            k3f * k4f * k5r * k6r * (k1r + k2f) * B * R +
            k1r * k2r * k5f * k6f * (k3r + k4f) * C * P +
            k1r * k2r * k3r * k4r * (k5r + k6f) * P * Q +
            k1r * k2r * k5r * k6r * (k3r + k4f) * P * R +
            k3r * k4r * k5r * k6r * (k1r + k2f) * Q * R +
            # three substrates/products (8 classes)
            k1f * k3f * k5f * (k2f * k4f + k2f * k6f + k4f * k6f) * A * B * C +
            k1f * k2f * k3f * k4r * (k5r + k6f) * A * B * Q +
            k1f * k2r * k5f * k6f * (k3r + k4f) * A * C * P +
            k1f * k2r * k3r * k4r * (k5r + k6f) * A * P * Q +
            k3f * k4f * k5f * k6r * (k1r + k2f) * B * C * R +
            k3f * k4r * k5r * k6r * (k1r + k2f) * B * Q * R +
            k1r * k2r * k5f * k6r * (k3r + k4f) * C * P * R +
            k2r * k4r * k6r * (k1r * k3r + k1r * k5r + k3r * k5r) * P * Q * R
        return Etotal * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Segel Hexa Uni Ping Pong",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :C, :P, :Q, :R],
        expected_n_states=6,
        expected_n_steps=6,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=11,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_hexa_uni_ping_pong(
                merge(p, (Etotal=p.Et,)), c)
    ))
end

# ── Rapid-Equilibrium (RE) Mechanisms ──────────────────────────────────────

# 15. RE Uni-Uni: E + A ⇌_RE EA <-->_SS E + P
#     Rapid-equilibrium substrate binding, steady-state catalysis
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A
        products: P
        steps: begin
            E + A ⇌ EA
            EA <--> E + P
        end
    end

    # Rapid-equilibrium Michaelis-Menten (K1 = Kd = [E][A]/[EA]):
    # rate = E_t * (k2f * A/K1 - k2r * P) / (1 + A/K1)
    function _testhelper_rate_re_uni_uni(params, concs)
        (; K1, k2f, k2r, Et) = params
        (; A, P) = concs
        num = k2f * A / K1 - k2r * P
        denom = 1.0 + A / K1
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="RE Uni-Uni",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :P],
        expected_n_states=2,
        expected_n_steps=2,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=2,
        analytical_rate_fn=(p, c) -> _testhelper_rate_re_uni_uni(merge(p, (Et=p.Et,)), c),
    ))
end

# 16. RE Ordered Bi-Bi: substrate binding is RE, catalysis and product release are SS
#     E + A ⇌_RE EA, EA + B ⇌_RE EAB, (EAB≡EPQ) <-->_SS EQ + P, EQ <-->_SS E + Q
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EQ + P
            EQ <--> E + Q
        end
    end

    # Groups: {E, EA, EAB} (RE group) and {EQ} (singleton)
    # K1, K2 are Kd (dissociation constants):
    #   σ = 1 + A/K1 + A*B/(K1*K2)
    # num = k3f*k4f*A*B/(K1*K2) - k3r*k4r*P*Q
    # denom = (1+A/K1+A*B/(K1*K2))*(k3r*P+k4f) + k3f*A*B/(K1*K2) + k4r*Q
    function _testhelper_rate_re_ordered_bi_bi(params, concs)
        (; K1, K2, k3f, k3r, k4f, k4r, Et) = params
        (; A, B, P, Q) = concs
        num = k3f * k4f * A * B / (K1 * K2) - k3r * k4r * P * Q
        sigma1 = 1.0 + A / K1 + A * B / (K1 * K2)
        R12 = k3f * A * B / (K1 * K2) + k4r * Q
        R21 = k3r * P + k4f
        denom = sigma1 * R21 + R12
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="RE Ordered Bi-Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :P, :Q],
        expected_n_states=4,
        expected_n_steps=4,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_re_ordered_bi_bi(merge(p, (Et=p.Et,)), c)
    ))
end

# 17. RE Random Bi-Bi: binding to free enzyme is RE, other steps are SS
#     E + A ⇌_RE EA, E + B ⇌_RE EB, EA + B <-->_SS EAB, EB + A <-->_SS EAB,
#     EAB <-->_SS EPQ, EPQ <-->_SS EQ + P, EQ <-->_SS E + Q
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            E + B ⇌ EB
            EA + B <--> EAB
            EB + A <--> EAB
            EAB <--> EPQ
            EPQ <--> EQ + P
            EQ <--> E + Q
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="RE Random Bi-Bi",
        mechanism=m,
        raw=raw,
        metabolite_names=[:A, :B, :P, :Q],
        expected_n_states=6,
        expected_n_steps=7,
        expected_n_haldane_constraints=1,
        expected_n_wegscheider_constraints=1,
        expected_n_independent_params=10,
    ))
end

# ── Classical Inhibitor/Activator Mechanisms (factored form tests) ────────

# 18. Competitive inhibitor: E + S ⇌ ES, ES ⇌ EP (SS), EP ⇌ E + P, E + R ⇌ ER
#     Dead-end inhibitor R binds free enzyme only.
#     No Cartesian product structure → flat sum denominator.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: R
        steps: begin
            E + S ⇌ ES      # K1
            ES <--> EP    # k2f, k2r (SS)
            EP ⇌ E + P      # K3
            E + R ⇌ ER      # K4
        end
    end

    # v = Et * (k2f*S/K1 - k2r*P/K3) / (1 + S/K1 + P/K3 + R/K4)
    function _testhelper_rate_competitive_inh(params, concs)
        (; K1, k2f, k2r, K3, K4, Et) = params
        (; S, P, R) = concs
        num = k2f * S / K1 - k2r * P / K3
        denom = 1.0 + S / K1 + P / K3 + R / K4
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Competitive Inhibitor",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :R],
        expected_n_states=4,
        expected_n_steps=4,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=4,
        analytical_rate_fn=(p, c) -> _testhelper_rate_competitive_inh(
            merge(p, (Et=p.Et,)), c),
        # Textbook: flat sum denominator (no Cartesian product structure)
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + R / K_ER_to_E_R",
    ))
end

# 19. Non-competitive inhibitor: R binds both free E and ES with same K
#     Forms: E, E_S, E_P, E_R, E_S_R; SS: E_S↔E_P; K5=K4
#     Denom factors as (1+R/K4)*(1+S/K1) + P/K3
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: R
        steps: begin
            E + S ⇌ ES        # K1
            ES <--> EP      # k2f, k2r (SS)
            E + P ⇌ EP        # K3
            (E + R ⇌ ER, ES + R ⇌ ERS)  # K4 = K5 (R binding shared)
            ER + S ⇌ ERS  # K6
        end
    end

    # v = Et * (k2f*S/K1 - k2r*P/K3) / ((1+R/K4)*(1+S/K1) + P/K3)
    function _testhelper_rate_noncompetitive_inh(params, concs)
        (; K1, k2f, k2r, K3, K4, Et) = params
        (; S, P, R) = concs
        num = k2f * S / K1 - k2r * P / K3
        denom = (1.0 + R / K4) * (1.0 + S / K1) + P / K3
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Non-competitive Inhibitor",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :R],
        expected_n_states=5,
        expected_n_steps=6,
        expected_n_haldane_constraints=1,
        expected_n_mirror_constraints=1,
        expected_n_independent_params=4,
        analytical_rate_fn=(p, c) -> _testhelper_rate_noncompetitive_inh(
            merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + R / K_ER_to_E_R" *
        " + S * R / (K_ER_to_E_R * K_ES_to_E_S)",
    ))
end

# 20. Uncompetitive inhibitor: R binds ES only (not free E)
#     Forms: E, E_S, E_P, E_S_R; SS: E_S↔E_P; No extra constraints
#     Denom: 1 + P/K3 + S/K1*(1+R/K4)
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: R
        steps: begin
            E + S ⇌ ES        # K1
            ES <--> EP      # k2f, k2r (SS)
            E + P ⇌ EP        # K3
            ES + R ⇌ ERS  # K4
        end
    end

    # v = Et * (k2f*S/K1 - k2r*P/K3) / (1 + P/K3 + S/K1*(1+R/K4))
    function _testhelper_rate_uncompetitive_inh(params, concs)
        (; K1, k2f, k2r, K3, K4, Et) = params
        (; S, P, R) = concs
        num = k2f * S / K1 - k2r * P / K3
        denom = 1.0 + P / K3 + (S / K1) * (1.0 + R / K4)
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Uncompetitive Inhibitor",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :R],
        expected_n_states=4,
        expected_n_steps=4,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=4,
        analytical_rate_fn=(p, c) -> _testhelper_rate_uncompetitive_inh(
            merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + S * R / (K_ERS_to_ES_R * K_ES_to_E_S)",
    ))
end

# 21. Essential activator: R must bind before S can bind
#     Forms: E, E_R, E_S_R, E_P_R; SS: E_S_R↔E_P_R
#     Num: R/K4 * (k2f*S/K1 - k2r*P/K3)
#     Denom: 1 + R/K4*(1+S/K1+P/K3)
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: R
        steps: begin
            ER + S ⇌ ERS    # K1
            ERS <--> EPR  # k2f, k2r (SS)
            ER + P ⇌ EPR    # K3
            E + R ⇌ ER          # K4
        end
    end

    # v = Et * R/K4 * (k2f*S/K1 - k2r*P/K3) / (1 + R/K4*(1+S/K1+P/K3))
    function _testhelper_rate_essential_activator(params, concs)
        (; K1, k2f, k2r, K3, K4, Et) = params
        (; S, P, R) = concs
        num = (R / K4) * (k2f * S / K1 - k2r * P / K3)
        denom = 1.0 + (R / K4) * (1.0 + S / K1 + P / K3)
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Essential Activator",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :R],
        expected_n_states=4,
        expected_n_steps=4,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=4,
        analytical_rate_fn=(p, c) -> _testhelper_rate_essential_activator(
            merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "R * k_ERS_to_EPR / (K_ERS_to_ER_S * K_ER_to_E_R)",
        expected_factored_denom=
        "1 + R / K_ER_to_E_R + S * R / (K_ERS_to_ER_S * K_ER_to_E_R)" *
        " + P * R / (K_EPR_to_ER_P * K_ER_to_E_R)",
    ))
end

# 22. Non-essential activator (general modifier):
#     R modifies catalysis but isn't required. Two parallel SS cycles.
#     Forms: E, E_S, E_P, E_R, E_S_R, E_P_R; SS: E_S↔E_P, E_S_R↔E_P_R
#     K8=K7, K9=K7 (R binding independent of S/P)
#     K4=K1 and K6=K3 are implied by Wegscheider relations
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: R
        steps: begin
            E + S ⇌ ES            # K1
            ES <--> EP          # k2f, k2r (SS)
            E + P ⇌ EP            # K3
            ER + S ⇌ ERS      # K4
            ERS <--> EPR    # k5f, k5r (SS)
            ER + P ⇌ EPR      # K6
            (E + R ⇌ ER,          # K7 = K8 = K9 (R binding shared)
             ES + R ⇌ ERS,
             EP + R ⇌ EPR)
        end
    end

    # v = Et * ((k2f*S/K1-k2r*P/K3) + R/K7*(k5f*S/K1-k5r*P/K3))
    #         / ((1+S/K1+P/K3)*(1+R/K7))
    function _testhelper_rate_nonessential_activator(params, concs)
        (; K1, k2f, k2r, K3, k5f, k5r, K7, Et) = params
        (; S, P, R) = concs
        num = (k2f * S / K1 - k2r * P / K3) +
              (R / K7) * (k5f * S / K1 - k5r * P / K3)
        denom = (1.0 + S / K1 + P / K3) * (1.0 + R / K7)
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Non-essential Activator",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :R],
        expected_n_states=6,
        expected_n_steps=9,
        expected_n_haldane_constraints=2,
        expected_n_mirror_constraints=2,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) -> _testhelper_rate_nonessential_activator(
            merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S + R * k_ERS_to_EPR / (K_ER_to_E_R * K_ES_to_E_S)",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + R / K_ER_to_E_R" *
        " + S * R / (K_ER_to_E_R * K_ES_to_E_S) + P * R / (K_EP_to_E_P * K_ER_to_E_R)",
    ))
end

# 23. Non-essential activator + competitive inhibitor:
#     Combines non-essential activation with competitive inhibition.
#     A modifies catalysis but isn't required (binds E, E_S, E_P with same K).
#     I binds only free E (competitive dead-end).
#     Forms: E, E_S, E_P, E_A, E_S_A, E_P_A, E_I
#     SS: E_S↔E_P, E_S_A↔E_P_A
#     Constraints: K8=K7, K9=K7 (A binding K independent of S/P)
#     Wegscheider gives K4=K1, K6=K3
#     Denom: (1+S/K1+P/K3)*(1+A/K7) + I/K10
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: A, I
        steps: begin
            E + S ⇌ ES            # K1
            ES <--> EP          # k2f, k2r (SS)
            E + P ⇌ EP            # K3
            EA + S ⇌ EAS      # K4
            EAS <--> EAP    # k5f, k5r (SS)
            EA + P ⇌ EAP      # K6
            (E + A ⇌ EA,          # K7 = K8 = K9 (A binding shared)
             ES + A ⇌ EAS,
             EP + A ⇌ EAP)
            E + I ⇌ EI            # K10
        end
    end

    # v = Et * [(k2f*S/K1 - k2r*P/K3) + (A/K7)*(k5f*S/K1 - k5r*P/K3)]
    #         / [(1+S/K1+P/K3)*(1+A/K7) + I/K10]
    function _testhelper_rate_activator_inhibitor(params, concs)
        (; K1, k2f, k2r, K3, k5f, k5r, K7, K10, Et) = params
        (; S, P, A, I) = concs
        num = (k2f * S / K1 - k2r * P / K3) +
              (A / K7) * (k5f * S / K1 - k5r * P / K3)
        denom = (1.0 + S / K1 + P / K3) * (1.0 + A / K7) +
                I / K10
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Activator + Competitive Inhibitor",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :A, :I],
        expected_n_states=7,
        expected_n_steps=10,
        expected_n_haldane_constraints=2,
        expected_n_mirror_constraints=2,
        expected_n_independent_params=6,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_activator_inhibitor(
                merge(p, (Et=p.Et,)), c),
        # Denom has both multiplicative (activator) and additive
        # (inhibitor) structure
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S + A * k_EAS_to_EAP / (K_EA_to_E_A * K_ES_to_E_S)",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + A / K_EA_to_E_A + I / K_EI_to_E_I" *
        " + S * A / (K_EA_to_E_A * K_ES_to_E_S) + P * A / (K_EA_to_E_A * K_EP_to_E_P)",
    ))
end

# 24. MWC (Monod-Wyman-Changeux) dimer with R/T conformational states
#     Two conformational states: R (relaxed, active) and T (tense, inactive).
#     Two identical substrate binding sites per state. Only R state is
#     catalytically active (SS isomerization S→P at each site).
#     R ⇌ T isomerization at base form only (classical MWC).
#     R forms: R_00, R_S0, R_0S, R_SS, R_P0, R_0P, R_SP, R_PS, R_PP (9)
#     T forms: T_00, T_S0, T_0S, T_SS, T_P0, T_0P, T_SP, T_PS, T_PP (9)
#     Total: 18 forms, 23 steps
#     Denominator: (1 + S/Ks_R + P/Kp_R)^2 + L*(1 + S/Ks_T + P/Kp_T)^2
#     Numerator: (
#                   (k_cat_R*S/Ks_R - k_rev_R*P/Kp_R)*(1 + S/Ks_R + P/Kp_R) +
#                   L*(k_cat_T*S/Ks_T - k_rev_T*P/Kp_T)*(1 + S/Ks_T + P/Kp_T)
#                 )
# The explicit flat homodimer fixture is intentionally omitted; the
# allosteric form below is the canonical representation.

# 24B. Allosteric MWC Dimer
#      2 catalytic sites × 2 conformations (R/T). No explicit equality constraints
#      needed — symmetric subunits are captured by the site multiplicity.
#      Conformational equilibrium: L.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 2
        steps: begin
            E + S ⇌ ES    :: NonequalAI
            E + P ⇌ EP    :: NonequalAI
            ES <--> EP  :: NonequalAI
        end
    end

    function _testhelper_rate_mwc_dimer_oligo(params, concs)
        (; K1, K2, k3f, k3r, K1_T, K2_T, k3f_T, k3r_T, L, Et) = params
        (; S, P) = concs
        r_flux   = k3f * S / K1 - k3r * P / K2
        t_flux   = k3f_T * S / K1_T - k3r_T * P / K2_T
        r_factor = 1.0 + S / K1 + P / K2
        t_factor = 1.0 + S / K1_T + P / K2_T
        return Et * (r_flux * r_factor + L * t_flux * t_factor) /
                   (r_factor^2 + L * t_factor^2)
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="MWC Dimer",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P],
        expected_n_states=3,          # catalytic subunit: E, ES, EP
        expected_n_steps=3,           # 2 RE + 1 SS per subunit
        expected_n_haldane_constraints=2,         # k3r per conformation × 2
        expected_n_independent_params=7,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_rate_mwc_dimer_oligo,
    ))
end

# ── Edge-case factoring tests ─────────────────────────────────────────────
# These mechanisms test factoring patterns not covered by the classical
# inhibitor/activator mechanisms above.

# The explicit flat homodimer inhibitor fixture is intentionally omitted;
# the allosteric form below is canonical.

# 25B. Allosteric Homodimer + Non-competitive Inhibitor
#      I binds all enzyme forms independently with the same Ki (enzyme-level).
#      sigma = Q_cat^2 * (1 + I/K_I_reg1)  (multiplicative factor).
#      The Wegscheider closure of the R_00I ⇌ T_00I cycle is automatic in the
#      conformational assembly formula; the DSL needs no explicit constraint.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 2
        steps: begin
            E + S ⇌ ES    :: NonequalAI
            E + P ⇌ EP    :: NonequalAI
            ES <--> EP  :: NonequalAI
        end
        regulatory_site(1): I::NonequalAI
    end

    function _testhelper_rate_homodimer_noncomp_inh_oligo(params, concs)
        (; K1, K2, k3f, k3r, K1_T, K2_T, k3f_T, k3r_T,
           L, K_I_reg1, K_I_T_reg1, Et) = params
        (; S, P, I) = concs
        r_flux   = k3f * S / K1 - k3r * P / K2
        t_flux   = k3f_T * S / K1_T - k3r_T * P / K2_T
        r_factor = 1.0 + S / K1 + P / K2
        t_factor = 1.0 + S / K1_T + P / K2_T
        num   = r_flux * r_factor * (1.0 + I / K_I_reg1) +
                L * t_flux * t_factor * (1.0 + I / K_I_T_reg1)
        denom = r_factor^2 * (1.0 + I / K_I_reg1) +
                L * t_factor^2 * (1.0 + I / K_I_T_reg1)
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="MWC Homodimer + Non-competitive Inhibitor",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :I],
        expected_n_states=3,
        expected_n_steps=3,
        expected_n_haldane_constraints=2,
        expected_n_independent_params=9,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_rate_homodimer_noncomp_inh_oligo,
    ))
end

# 27. Two Competitive Inhibitors (monomer)
#     Tests: multiple additive dead-end terms (flat sum denominator).
#     I1 and I2 both bind only free E (competitive with S/P and each other).
#     Denom: 1 + S/K1 + P/K3 + I1/K4 + I2/K5
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I1, I2
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            E + P ⇌ EP
            E + I1 ⇌ EI1
            E + I2 ⇌ EI2
        end
    end

    function _testhelper_rate_two_comp_inh(p, c)
        (; K1, k2f, k2r, K3, K4, K5, Et) = p
        (; S, P, I1, I2) = c
        num = k2f * S / K1 - k2r * P / K3
        denom = 1.0 + S / K1 + P / K3 + I1 / K4 + I2 / K5
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Two Competitive Inhibitors",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :I1, :I2],
        expected_n_states=5,
        expected_n_steps=5,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_two_comp_inh(merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + I1 / K_EI1_to_E_I1 + I2 / K_EI2_to_E_I2",
    ))
end

# 28. Two Non-competitive Inhibitors (monomer)
#     Tests: triple multiplicative product factoring.
#     I1 and I2 bind independently to all forms (E, ES, EP) at separate sites.
#     Denom: (1+S/K1+P/K3) * (1+I1/K4) * (1+I2/K7)
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I1, I2
        steps: begin
            # S binding (shared K1)
            (E + S ⇌ ES,
             EI1 + S ⇌ EI1S,
             EI2 + S ⇌ EI2S,
             EI1I2 + S ⇌ EI1I2S)
            ES <--> EP
            # P binding (shared K3)
            (E + P ⇌ EP,
             EI1 + P ⇌ EI1P,
             EI2 + P ⇌ EI2P,
             EI1I2 + P ⇌ EI1I2P)
            # I1 binding (shared K4)
            (E + I1 ⇌ EI1,
             ES + I1 ⇌ EI1S,
             EP + I1 ⇌ EI1P,
             EI2 + I1 ⇌ EI1I2,
             EI2S + I1 ⇌ EI1I2S,
             EI2P + I1 ⇌ EI1I2P)
            # I2 binding (shared K7)
            (E + I2 ⇌ EI2,
             ES + I2 ⇌ EI2S,
             EP + I2 ⇌ EI2P,
             EI1 + I2 ⇌ EI1I2,
             EI1S + I2 ⇌ EI1I2S,
             EI1P + I2 ⇌ EI1I2P)
        end
    end

    # Each written step i gives K{i} or k{i}f/k{i}r; the law reads:
    # K1=S-binding, k5f=iso, K6=P-binding, K10=I1-binding, K16=I2-binding.
    function _testhelper_rate_two_noncomp_inh(p, c)
        (; K1, k5f, k5r, K6, K10, K16, Et) = p
        (; S, P, I1, I2) = c
        num = k5f * S / K1 - k5r * P / K6
        denom = (1.0 + S / K1 + P / K6) *
                (1.0 + I1 / K10) * (1.0 + I2 / K16)
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Two Non-competitive Inhibitors",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :I1, :I2],
        expected_n_states=12,
        expected_n_steps=21,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_two_noncomp_inh(merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + I1 / K_EI1_to_E_I1 + I2 / K_EI2_to_E_I2" *
        " + S * I1 / (K_EI1_to_E_I1 * K_ES_to_E_S)" *
        " + S * I2 / (K_EI2_to_E_I2 * K_ES_to_E_S)" *
        " + P * I1 / (K_EI1_to_E_I1 * K_EP_to_E_P)" *
        " + P * I2 / (K_EI2_to_E_I2 * K_EP_to_E_P)" *
        " + I1 * I2 / (K_EI1_to_E_I1 * K_EI2_to_E_I2)" *
        " + S * I1 * I2 / (K_EI1_to_E_I1 * K_EI2_to_E_I2 * K_ES_to_E_S)" *
        " + P * I1 * I2 / (K_EI1_to_E_I1 * K_EI2_to_E_I2 * K_EP_to_E_P)",
    ))
end

# 29. Non-competitive + Competitive Inhibitor (monomer)
#     Tests: multiplicative product + additive dead-end term.
#     I1 binds all forms independently (non-competitive).
#     I2 binds only free E (competitive).
#     Denom: (1+S/K1+P/K3)*(1+I1/K4) + I2/K9
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I1, I2
        steps: begin
            # S binding (shared K1)
            (E + S ⇌ ES, EI1 + S ⇌ EI1S)
            ES <--> EP
            # P binding (shared K3)
            (E + P ⇌ EP, EI1 + P ⇌ EI1P)
            # I1 binding (shared K4)
            (E + I1 ⇌ EI1,
             ES + I1 ⇌ EI1S,
             EP + I1 ⇌ EI1P)
            E + I2 ⇌ EI2
        end
    end

    # Each written step i gives K{i} or k{i}f/k{i}r; the law reads:
    # K1=S, k3f=iso, K4=P, K6=I1-binding, K9=I2-dead-end.
    function _testhelper_rate_noncomp_comp_inh(p, c)
        (; K1, k3f, k3r, K4, K6, K9, Et) = p
        (; S, P, I1, I2) = c
        num = k3f * S / K1 - k3r * P / K4
        denom = (1.0 + S / K1 + P / K4) *
                (1.0 + I1 / K6) + I2 / K9
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Non-competitive + Competitive Inhibitor",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :I1, :I2],
        expected_n_states=7,
        expected_n_steps=9,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_noncomp_comp_inh(merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + I1 / K_EI1_to_E_I1 + I2 / K_EI2_to_E_I2" *
        " + S * I1 / (K_EI1_to_E_I1 * K_ES_to_E_S)" *
        " + P * I1 / (K_EI1_to_E_I1 * K_EP_to_E_P)",
    ))
end

# 30. Uncompetitive + Competitive Inhibitor (monomer)
#     Tests: mixed additive structure with nested multiplicative term.
#     I1 binds only ES (uncompetitive). I2 binds only free E (competitive).
#     Denom: 1 + I2/K5 + P/K3 + (S/K1)*(1+I1/K4)
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I1, I2
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            E + P ⇌ EP
            ES + I1 ⇌ EI1S
            E + I2 ⇌ EI2
        end
    end

    function _testhelper_rate_uncomp_comp_inh(p, c)
        (; K1, k2f, k2r, K3, K4, K5, Et) = p
        (; S, P, I1, I2) = c
        num = k2f * S / K1 - k2r * P / K3
        denom = 1.0 + I2 / K5 + P / K3 +
                (S / K1) * (1.0 + I1 / K4)
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Uncompetitive + Competitive Inhibitor",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :I1, :I2],
        expected_n_states=5,
        expected_n_steps=5,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_uncomp_comp_inh(merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + I2 / K_EI2_to_E_I2" *
        " + S * I1 / (K_EI1S_to_ES_I1 * K_ES_to_E_S)",
    ))
end

# 31. Two Same-site (Competing) Non-competitive Inhibitors (monomer)
#     Tests: multiplicative product with flat-sum allosteric factor.
#     I1 and I2 compete for the same allosteric site X (mutually exclusive).
#     Both bind independently of S/P (non-competitive).
#     Denom: (1+S/K1+P/K3) * (1+I1/K4+I2/K9)
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I1, I2
        steps: begin
            # S binding (shared K1)
            (E + S ⇌ ES,
             EI1 + S ⇌ EI1S,
             EI2 + S ⇌ EI2S)
            ES <--> EP
            # P binding (shared K3)
            (E + P ⇌ EP,
             EI1 + P ⇌ EI1P,
             EI2 + P ⇌ EI2P)
            # I1 binding (shared K4)
            (E + I1 ⇌ EI1,
             ES + I1 ⇌ EI1S,
             EP + I1 ⇌ EI1P)
            # I2 binding (shared K9)
            (E + I2 ⇌ EI2,
             ES + I2 ⇌ EI2S,
             EP + I2 ⇌ EI2P)
        end
    end

    # Each written step i gives K{i} or k{i}f/k{i}r; the law reads:
    # K1=S, k4f=iso, K5=P, K8=I1, K11=I2.
    function _testhelper_rate_two_samesite_inh(p, c)
        (; K1, k4f, k4r, K5, K8, K11, Et) = p
        (; S, P, I1, I2) = c
        num = k4f * S / K1 - k4r * P / K5
        denom = (1.0 + S / K1 + P / K5) *
                (1.0 + I1 / K8 + I2 / K11)
        return Et * num / denom
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="Two Same-site Inhibitors",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P, :I1, :I2],
        expected_n_states=9,
        expected_n_steps=13,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=5,
        analytical_rate_fn=(p, c) ->
            _testhelper_rate_two_samesite_inh(merge(p, (Et=p.Et,)), c),
        expected_factored_num=
        "k_ES_to_EP / K_ES_to_E_S",
        expected_factored_denom=
        "1 + S / K_ES_to_E_S + P / K_EP_to_E_P + I1 / K_EI1_to_E_I1 + I2 / K_EI2_to_E_I2" *
        " + S * I1 / (K_EI1_to_E_I1 * K_ES_to_E_S)" *
        " + S * I2 / (K_EI2_to_E_I2 * K_ES_to_E_S)" *
        " + P * I1 / (K_EI1_to_E_I1 * K_EP_to_E_P)" *
        " + P * I2 / (K_EI2_to_E_I2 * K_EP_to_E_P)",
    ))
end

# 32. MWC Tetramer — Random-Order Bi-Bi RE + Two Allosteric Sites
#
# Reaction: S1 + S2 ⇌ P1 + P2  (Bi-Bi)
#
# Catalytic site (×4 subunits, 2 conformations):
#   Site A: S1 and P1 bind competitively (Kd = K1, K2 in R state)
#   Site B: S2 and P2 bind competitively (Kd = K3, K4 in R state)
#   Sites A and B are independent — cross-occupancy (S1+P2, P1+S2) is allowed.
#   All binding steps are RE; only the ternary complex interconversion is SS:
#     E_S1S2 <--> E_P1P2  (k13f, k13r; k13r derived from shared Keq via Haldane)
#   Wegscheider constraints enforce site independence:
#     K5=K3, K6=K1  (two routes to E_S1S2)
#     K7=K4, K8=K1  (two routes to E_S1P2)
#     K9=K3, K10=K2 (two routes to E_P1S2)
#     K11=K4, K12=K2 (two routes to E_P1P2)
#
# Reg site type 1 (×4 per tetramer): R1 and R2 bind competitively
# Reg site type 2 (×4 per tetramer): R3 binds exclusively
#
# Analytical rate equation (all Kd = dissociation constants):
#
#   R-state catalytic site:
#     Q_A_R   = 1 + S1/K1 + P1/K2
#     Q_B_R   = 1 + S2/K3 + P2/K4
#     Q_cat_R = Q_A_R * Q_B_R          (site A ⊗ site B independence)
#     N_cat_R = k13f*S1*S2/(K1*K3) - k13r*P1*P2/(K2*K4)
#
#   T-state: same with _T suffix on every K and k parameter.
#
#   Regulatory partition functions (star topology → direct sum):
#     Q_reg1_R = 1 + R1/K_R1_reg1 + R2/K_R2_reg1
#     Q_reg2_R = 1 + R3/K_R3_reg2
#     (T-state: K_R1_T_reg1, K_R2_T_reg1, K_R3_T_reg2)
#
#   MWC assembly (n_cat=4, n_reg1=4, n_reg2=4):
#     Q_R = Q_cat_R^4 * Q_reg1_R^4 * Q_reg2_R^4
#     Q_T = Q_cat_T^4 * Q_reg1_T^4 * Q_reg2_T^4
#     Z   = Q_R + L * Q_T
#     Rate = Et * (N_cat_R * Q_cat_R^3 * Q_reg1_R^4 * Q_reg2_R^4
#                + L * N_cat_T * Q_cat_T^3 * Q_reg1_T^4 * Q_reg2_T^4) / Z
#
# Independent parameters (17, excluding Keq and Et):
#   R-state catalytic: K1, K2, K3, K4, k13f
#   T-state catalytic: K1_T, K2_T, K3_T, K4_T, k13f_T
#   Reg site 1 R: K_R1_reg1, K_R2_reg1
#   Reg site 1 T: K_R1_T_reg1, K_R2_T_reg1
#   Reg site 2 R: K_R3_reg2
#   Reg site 2 T: K_R3_T_reg2
#   Conformational equilibrium: L
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S1, S2
        products: P1, P2
        oligomeric_state: 4
        steps: begin
            # S1 binding (shared K)
            (E + S1 ⇌ ES1,
             ES2 + S1 ⇌ ES1S2,
             EP2 + S1 ⇌ EP2S1) :: NonequalAI
            # P1 binding (shared K)
            (E + P1 ⇌ EP1,
             ES2 + P1 ⇌ EP1S2,
             EP2 + P1 ⇌ EP1P2) :: NonequalAI
            # S2 binding (shared K)
            (E + S2 ⇌ ES2,
             ES1 + S2 ⇌ ES1S2,
             EP1 + S2 ⇌ EP1S2) :: NonequalAI
            # P2 binding (shared K)
            (E + P2 ⇌ EP2,
             ES1 + P2 ⇌ EP2S1,
             EP1 + P2 ⇌ EP1P2) :: NonequalAI
            ES1S2 <--> EP1P2 :: NonequalAI
        end
        regulatory_site(4): R1::NonequalAI, R2::NonequalAI
        regulatory_site(4): R3::NonequalAI
    end

    # Parameter naming convention:
    #   R-state catalytic Kd: K1=Kd(S1), K4=Kd(P1), K7=Kd(S2), K10=Kd(P2)
    #   R-state SS rate:      k13f (k13r is Haldane-derived)
    #   T-state catalytic:    K1_T, K4_T, K7_T, K10_T, k13f_T, k13r_T
    #   Reg site 1, R state:  K_R1_reg1, K_R2_reg1
    #   Reg site 1, T state:  K_R1_T_reg1, K_R2_T_reg1
    #   Reg site 2, R state:  K_R3_reg2
    #   Reg site 2, T state:  K_R3_T_reg2
    #   Shared: L (= [E_T]/[E_R] for bare enzyme), Keq, Et
    #
    # Each written step i gives K{i} or k{i}f/k{i}r; the law reads the first step of
    # each group: K1 = S1 binding (step 1), K4 = P1 binding (step 4), K7 = S2 binding
    # (step 7), K10 = P2 binding (step 10), k13f/k13r = catalysis (step 13).
    function _testhelper_rate_mwc_tetramer_bi_bi(params, concs)
        (; K1, K4, K7, K10, k13f, k13r,
           K1_T, K4_T, K7_T, K10_T, k13f_T, k13r_T,
           K_R1_reg1, K_R2_reg1, K_R1_T_reg1, K_R2_T_reg1,
           K_R3_reg2, K_R3_T_reg2,
           L, Et) = params
        (; S1, S2, P1, P2, R1, R2, R3) = concs

        # R-state: catalytic site factors by site-A ⊗ site-B independence
        Q_A_R   = 1.0 + S1 / K1 + P1 / K4
        Q_B_R   = 1.0 + S2 / K7 + P2 / K10
        Q_cat_R = Q_A_R * Q_B_R
        N_cat_R = k13f * S1 * S2 / (K1 * K7) - k13r * P1 * P2 / (K4 * K10)

        # R-state: regulatory site partition functions (star topology → direct sum)
        Q_reg1_R = 1.0 + R1 / K_R1_reg1 + R2 / K_R2_reg1
        Q_reg2_R = 1.0 + R3 / K_R3_reg2

        # T-state: same structure with _T parameters
        Q_A_T   = 1.0 + S1 / K1_T + P1 / K4_T
        Q_B_T   = 1.0 + S2 / K7_T + P2 / K10_T
        Q_cat_T = Q_A_T * Q_B_T
        N_cat_T = k13f_T * S1 * S2 / (K1_T * K7_T) - k13r_T * P1 * P2 / (K4_T * K10_T)

        Q_reg1_T = 1.0 + R1 / K_R1_T_reg1 + R2 / K_R2_T_reg1
        Q_reg2_T = 1.0 + R3 / K_R3_T_reg2

        # MWC assembly (n_cat=4, n_reg1=4, n_reg2=4)
        Q_R = Q_cat_R^4 * Q_reg1_R^4 * Q_reg2_R^4
        Q_T = Q_cat_T^4 * Q_reg1_T^4 * Q_reg2_T^4
        Z   = Q_R + L * Q_T

        num = N_cat_R * Q_cat_R^3 * Q_reg1_R^4 * Q_reg2_R^4 +
              L * N_cat_T * Q_cat_T^3 * Q_reg1_T^4 * Q_reg2_T^4

        return Et * num / Z
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="MWC Tetramer Random Bi-Bi RE + Two Allosteric Sites",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S1, :S2, :P1, :P2, :R1, :R2, :R3],
        expected_n_states=9,           # catalytic subunit states
        expected_n_steps=13,           # catalytic subunit steps
        expected_n_haldane_constraints=2,          # one k13r per conformation (R and T)
        expected_n_independent_params=17,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_rate_mwc_tetramer_bi_bi,
    ))
end

# ── PFK-1 hand-verified mechanism ───────────────────────────────────────
# Reaction: F6P + ATP ⇌ F16BP + ADP, 4 catalytic subunits, 2 conformations.
# F6P binding is :OnlyA — T-state can't bind F6P, so the T-state cycle is
# broken in both directions and N_cat_T = 0. ATP appears as both
# substrate and allosteric regulator (different tags per context).
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: F6P, ATP
        products:   F16BP, ADP

        oligomeric_state: 4
        steps: begin
            (E + F6P ⇌ EF6P, EATP + F6P ⇌ EATPF6P)           :: OnlyA
            (E + ATP ⇌ EATP, EF6P + ATP ⇌ EATPF6P)           :: EqualAI
            EATPF6P <--> EADPF16BP                            :: OnlyA
            (EADPF16BP ⇌ EADP + F16BP, EF16BP ⇌ E + F16BP)   :: EqualAI
            (EADPF16BP ⇌ EF16BP + ADP, EADP ⇌ E + ADP)       :: EqualAI
        end

        regulatory_site(4): Pi::EqualAI, ATP::OnlyI
        regulatory_site(4): ADP::OnlyA
        regulatory_site(4): Citrate::OnlyI
        regulatory_site(4): F26BP::NonequalAI
    end

    function _testhelper_pfk_rate_analytical(params, concs)
        (; K1, K3, k5f, K6, K8,
           K_Pi_reg1, K_ATP_T_reg1,
           K_ADP_reg2, K_Citrate_T_reg3,
           K_F26BP_reg4, K_F26BP_T_reg4,
           L, Keq, Et) = params
        (; F6P, ATP, F16BP, ADP, Pi, Citrate, F26BP) = concs
        k5r = k5f * K6 * K8 / (Keq * K1 * K3)

        Q_cat_R = 1 + F6P/K1 + ATP/K3 + F6P*ATP/(K1*K3) +
                  F16BP/K6 + ADP/K8 + F16BP*ADP/(K6*K8)
        Q_cat_T = 1 + ATP/K3 + F16BP/K6 + ADP/K8 + F16BP*ADP/(K6*K8)

        # N_cat_T = 0: T-state cycle is broken (F6P binding :OnlyA), so
        # the Cha-nominal reverse term -k5r*F16BP*ADP/(K6*K8) is
        # non-physical at steady state.
        N_cat_R = k5f * F6P * ATP / (K1 * K3) - k5r * F16BP * ADP / (K6 * K8)
        N_cat_T = 0.0

        Q_reg1_R = 1 + Pi / K_Pi_reg1
        Q_reg1_T = 1 + Pi / K_Pi_reg1 + ATP / K_ATP_T_reg1
        Q_reg2_R = 1 + ADP / K_ADP_reg2
        Q_reg2_T = 1
        Q_reg3_R = 1
        Q_reg3_T = 1 + Citrate / K_Citrate_T_reg3
        Q_reg4_R = 1 + F26BP / K_F26BP_reg4
        Q_reg4_T = 1 + F26BP / K_F26BP_T_reg4

        Q_R = Q_cat_R^4 * Q_reg1_R^4 * Q_reg2_R^4 * Q_reg3_R^4 * Q_reg4_R^4
        Q_T = Q_cat_T^4 * Q_reg1_T^4 * Q_reg2_T^4 * Q_reg3_T^4 * Q_reg4_T^4
        num = N_cat_R * Q_cat_R^3 * Q_reg1_R^4 * Q_reg2_R^4 * Q_reg3_R^4 * Q_reg4_R^4 +
              L * N_cat_T * Q_cat_T^3 * Q_reg1_T^4 * Q_reg2_T^4 * Q_reg3_T^4 * Q_reg4_T^4
        return Et * num / (Q_R + L * Q_T)
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="PFK-1",
        mechanism=m,
        raw=raw,
        metabolite_names=[:ATP, :F6P, :ADP, :F16BP, :Pi, :Citrate, :F26BP],
        expected_n_states=7,
        expected_n_steps=9,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=12,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_pfk_rate_analytical,
    ))
end

# ── Hexokinase hand-verified mechanism ──────────────────────────────────
#
# G6P has THREE distinct binding sites on HK:
#
#   1. Catalytic site (glucose pocket): G6P competes with Glucose, but
#      binds together with ATP at the nucleotide pocket. This is the
#      product-release equilibrium — group 4 (K7).
#
#   2. Inhibitory site (= nucleotide pocket): G6P competes with ATP/ADP
#      at the same pocket, but can co-bind with Glucose or with G6P at
#      the catalytic site — group 6 (K12). G6P here EXCLUDES ATP/ADP at
#      the same site, so there are no E_ATP_G6Pi or E_ADP_G6Pi forms.
#
#   3. Allosteric site: G6P competes with Pi at a separate regulatory
#      site — regulatory_site(2) with G6P::OnlyI and Pi::EqualAI.
#
# ATP binding (group 2) is :OnlyA — T-state can't bind ATP, so the
# catalytic cycle is broken and N_cat_T = 0.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: Glucose, ATP
        products:   G6P, ADP

        oligomeric_state: 2
        steps: begin
            # Group 1 (Glucose binding at catalytic site, EqualAI)
            (E + Glucose ⇌ EGlucose,
             EATP + Glucose ⇌ EATPGlucose,
             EG6Pmod + Glucose ⇌ EG6PmodGlucose)    :: EqualAI
            # Group 2 (ATP binding at nucleotide pocket, OnlyA —
            # T-state can't bind ATP)
            (E + ATP ⇌ EATP,
             EGlucose + ATP ⇌ EATPGlucose)              :: OnlyA
            # Group 3 (catalysis SS, OnlyA)
            EATPGlucose <--> EADPG6P                  :: OnlyA
            # Group 4 (G6P binding/release at catalytic site, EqualAI)
            (EADPG6P ⇌ EADP + G6P,
             EG6P ⇌ E + G6P,
             EG6PG6Pmod ⇌ EG6Pmod + G6P)            :: EqualAI
            # Group 5 (ADP release, EqualAI)
            (EADPG6P ⇌ EG6P + ADP,
             EADP ⇌ E + ADP)                                :: EqualAI
            # Group 6 (G6P binding at INHIBITORY site, EqualAI) —
            # G6P at site 2 competes with ATP/ADP, can co-bind with
            # Glucose at site 1 or G6P at site 1.
            (E + G6P ⇌ EG6Pmod,
             EGlucose + G6P ⇌ EG6PmodGlucose,
             EG6P + G6P ⇌ EG6PG6Pmod)            :: EqualAI
        end

        regulatory_site(2): G6P::OnlyI, Pi::EqualAI
    end

    # Each written step i gives K{i} or k{i}f/k{i}r; the law reads:
    #   K1  (Glucose binding, group 1, step 1)
    #   K4  (ATP binding, group 2, step 4)
    #   k6f (catalysis, group 3, step 6)
    #   K7  (G6P at catalytic site, group 4, step 7)
    #   K10 (ADP release, group 5, step 10)
    #   K12 (G6P at inhibitory site, group 6, step 12) — single K
    #        for all three E_G6Pi-form bindings.
    function _testhelper_hk_rate_analytical(params, concs)
        (; K1, K4, k6f, K7, K10, K12,
           K_Pi_reg1, K_G6P_T_reg1,
           L, Keq, Et) = params
        (; Glucose, ATP, G6P, ADP, Pi) = concs
        k6r = k6f * K7 * K10 / (Keq * K1 * K4)

        # R-state catalytic partition function (10 enzyme forms).
        Q_cat_R = 1 +
                  Glucose / K1 +
                  ATP / K4 +
                  Glucose * ATP / (K1 * K4) +
                  G6P * ADP / (K7 * K10) +
                  G6P / K7 +
                  ADP / K10 +
                  G6P / K12 +
                  Glucose * G6P / (K1 * K12) +
                  G6P^2 / (K7 * K12)
        # T-state: ATP group :OnlyA → zero ATP terms.
        Q_cat_T = 1 +
                  Glucose / K1 +
                  G6P * ADP / (K7 * K10) +
                  G6P / K7 +
                  ADP / K10 +
                  G6P / K12 +
                  Glucose * G6P / (K1 * K12) +
                  G6P^2 / (K7 * K12)

        # N_cat_T = 0: T-state cycle is broken (ATP binding :OnlyA).
        N_cat_R = k6f * Glucose * ATP / (K1 * K4) -
                  k6r * G6P * ADP / (K7 * K10)
        N_cat_T = 0.0

        Q_reg1_R = 1 + Pi / K_Pi_reg1
        Q_reg1_T = 1 + Pi / K_Pi_reg1 + G6P / K_G6P_T_reg1

        Q_R = Q_cat_R^2 * Q_reg1_R^2
        Q_T = Q_cat_T^2 * Q_reg1_T^2
        num = N_cat_R * Q_cat_R * Q_reg1_R^2 +
              L * N_cat_T * Q_cat_T * Q_reg1_T^2
        return Et * num / (Q_R + L * Q_T)
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="HK",
        mechanism=m,
        raw=raw,
        metabolite_names=[:ATP, :Glucose, :ADP, :G6P, :Pi],
        expected_n_states=10,    # 7 catalytic-cycle + 3 G6Pi dead-end
        expected_n_steps=14,     # 3+2+1+3+2+3
        expected_n_haldane_constraints=1,
        expected_n_independent_params=9,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_hk_rate_analytical,
    ))
end

# ── Pyruvate kinase (PK) hand-verified mechanism ──────────────────────────
# Reaction: PEP + ADP ⇌ Pyruvate + ATP, 4 catalytic subunits.
# PEP binding and catalysis are :OnlyA, so the T-state cycle is dead; the
# ADP binding and both releases are :EqualAI. Reg sites have MISMATCHED
# multiplicities:
#   ATP::OnlyI at mult 2
#   F16BP::OnlyA at mult 4 (matches catalytic mult)
# This exercises the symmetric all-reg-sites contribution to both numerator
# and denominator.
# Independent parameters (8): K1, K3, k5f, K6, K8, K_ATP_T_reg1, K_F16BP_reg2, L
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: PEP, ADP
        products:   Pyruvate, ATP

        oligomeric_state: 4
        steps: begin
            (E + PEP ⇌ EPEP,
             EADP + PEP ⇌ EADPPEP)                          :: OnlyA
            (E + ADP ⇌ EADP,
             EPEP + ADP ⇌ EADPPEP)                          :: EqualAI
            EADPPEP <--> EATPPyruvate                     :: OnlyA
            (EATPPyruvate ⇌ EATP + Pyruvate,
             EPyruvate ⇌ E + Pyruvate)                          :: EqualAI
            (EATPPyruvate ⇌ EPyruvate + ATP,
             EATP ⇌ E + ATP)                                    :: EqualAI
        end

        regulatory_site(2): ATP::OnlyI
        regulatory_site(4): F16BP::OnlyA
    end

    # Param mapping:
    #   K1  : PEP binding (group 1, :OnlyA — R-state only)
    #   K3  : ADP binding (group 2, :EqualAI)
    #   k5f : catalysis SS forward rate (group 3, :OnlyA)
    #   K6  : Pyruvate release (group 4, :EqualAI)
    #   K8  : ATP release (group 5, :EqualAI)
    #
    # PEP binding AND catalysis are :OnlyA (the exclusive-binding K-system):
    # the T-state cannot bind PEP, so it cannot catalyze — the T-catalytic
    # cycle is dead (N_T = 0) and the T-state is a clean binding partition with
    # no PEP term. k5r derives via the R-state Haldane k5r = k5f·K6·K8/(Keq·K1·K3).
    # At saturation the R-state dominates, so forward kcat = k5f.
    function _testhelper_pk_rate_analytical(params, concs)
        (; K1, K3, k5f, K6, K8,
           K_ATP_T_reg1, K_F16BP_reg2,
           L, Keq, Et) = params
        (; PEP, ADP, Pyruvate, ATP, F16BP) = concs

        k5r = k5f * K6 * K8 / (Keq * K1 * K3)

        Q_cat_R = 1 + PEP/K1 + ADP/K3 + PEP*ADP/(K1 * K3) +
                  Pyruvate/K6 + ATP/K8 + Pyruvate*ATP/(K6 * K8)
        Q_cat_T = 1 + ADP/K3 + Pyruvate/K6 + ATP/K8 +
                  Pyruvate*ATP/(K6 * K8)                    # no PEP (:OnlyA)

        N_R = k5f * PEP * ADP / (K1 * K3) - k5r * Pyruvate * ATP / (K6 * K8)
        # N_T = 0: catalysis :OnlyA — the dead T-state contributes no flux.

        Q_reg1_R = 1                                     # ATP::OnlyI, no R term
        Q_reg1_T = 1 + ATP / K_ATP_T_reg1
        Q_reg2_R = 1 + F16BP / K_F16BP_reg2               # F16BP::OnlyA, no T term
        Q_reg2_T = 1

        num = N_R * Q_cat_R^3 * Q_reg1_R^2 * Q_reg2_R^4
        den = Q_cat_R^4 * Q_reg1_R^2 * Q_reg2_R^4 +
              L * Q_cat_T^4 * Q_reg1_T^2 * Q_reg2_T^4
        return Et * num / den
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="PK",
        mechanism=m,
        raw=raw,
        metabolite_names=[:ADP, :PEP, :ATP, :Pyruvate, :F16BP],
        expected_n_states=7,           # E, E_PEP, E_ADP, E_PEP_ADP, E_Pyr_ATP, E_Pyr, E_ATP
        expected_n_steps=9,
        expected_n_haldane_constraints=1,
        # PEP binding and catalysis are :OnlyA (the T-state is pruned), so
        # there is no mirror/collapse — the T-catalytic cycle is simply dead
        # (N_T = 0). One R-state Haldane derives k5r; no Wegscheider tie.
        expected_n_independent_params=8,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_pk_rate_analytical,
    ))
end

# ── m_all: NonequalAI coverage on substrate + catalysis + product ───────
# Two-substrate two-product reaction with explicit :NonequalAI on
# S1 binding (group 1), catalysis (group 3), and P1 release (group 4),
# and a 2-ligand mixed-state reg site (R1::NonequalAI + R2::EqualAI).
# Catalysis :NonequalAI combined with :NonequalAI substrate yields
# independent R-state and T-state Haldanes (one per state).
# Independent parameters (12): K1, K1_T, K3, k5f, k5f_T, K6, K6_T, K8,
# K_R1_reg1, K_R1_T_reg1, K_R2_reg1, L
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S1, S2
        products:   P1, P2

        oligomeric_state: 2
        steps: begin
            (E + S1 ⇌ ES1,
             ES2 + S1 ⇌ ES1S2)    :: NonequalAI
            (E + S2 ⇌ ES2,
             ES1 + S2 ⇌ ES1S2)    :: EqualAI
            ES1S2 <--> EP1P2    :: NonequalAI
            (EP1P2 ⇌ EP2 + P1,
             EP1 ⇌ E + P1)            :: NonequalAI
            (EP1P2 ⇌ EP1 + P2,
             EP2 ⇌ E + P2)            :: EqualAI
        end

        regulatory_site(2): R1::NonequalAI, R2::EqualAI
    end

    # Each written step i gives K{i} or k{i}f/k{i}r; the law reads:
    #   K1, K1_T : S1 binding (group 1, NonequalAI)
    #   K3       : S2 binding (group 2, EqualAI)
    #   k5f, k5f_T : catalysis SS (group 3, NonequalAI)
    #   K6, K6_T : P1 release (group 4, NonequalAI)
    #   K8       : P2 release (group 5, EqualAI)
    function _testhelper_m_all_rate_analytical(params, concs)
        (; K1, K1_T, K3, k5f, k5f_T, K6, K6_T, K8,
           K_R1_reg1, K_R1_T_reg1, K_R2_reg1,
           L, Keq, Et) = params
        (; S1, S2, P1, P2, R1, R2) = concs

        k5r   = k5f   * K6   * K8 / (Keq * K1   * K3)
        k5r_T = k5f_T * K6_T * K8 / (Keq * K1_T * K3)

        Q_cat_R = 1 + S1/K1   + S2/K3 + S1*S2/(K1   * K3) +
                  P1/K6   + P2/K8 + P1*P2/(K6   * K8)
        Q_cat_T = 1 + S1/K1_T + S2/K3 + S1*S2/(K1_T * K3) +
                  P1/K6_T + P2/K8 + P1*P2/(K6_T * K8)

        N_R = k5f   * S1 * S2 / (K1   * K3) - k5r   * P1 * P2 / (K6   * K8)
        N_T = k5f_T * S1 * S2 / (K1_T * K3) - k5r_T * P1 * P2 / (K6_T * K8)

        Q_reg1_R = 1 + R1/K_R1_reg1   + R2/K_R2_reg1
        Q_reg1_T = 1 + R1/K_R1_T_reg1 + R2/K_R2_reg1

        num = N_R * Q_cat_R   * Q_reg1_R^2 + L * N_T * Q_cat_T   * Q_reg1_T^2
        den = Q_cat_R^2 * Q_reg1_R^2       + L *      Q_cat_T^2 * Q_reg1_T^2

        return Et * num / den
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="m_all",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S1, :S2, :P1, :P2, :R1, :R2],
        expected_n_states=7,
        expected_n_steps=9,
        expected_n_haldane_constraints=2,
        # :EqualAI catalytic groups and regulator ligands each take one bare name: no mirror
        expected_n_independent_params=12,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_m_all_rate_analytical,
    ))
end

# ── m_OnlyA_prod: catalysis :OnlyA → T-state truly inactive ─────────────
# Exercises the zero I-state numerator when the catalytic conversion is
# :OnlyA: the T-state cannot run the reaction (forward or reverse), so its
# cycle is dead — N_T is 0 and the L*num_T branch is dropped. Analytical
# kcat = k2f/(1+L) — L-dependent because the saturating R-state
# pattern (S only) IS reachable in T-state (Q_cat_T at sat S = S/K1,
# same as Q_cat_R), so B_T ≠ 0 and the 1/(1+L) factor appears.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: S
        products:   P

        oligomeric_state: 2
        steps: begin
            E + S ⇌ ES    :: EqualAI      # group 1, K1
            ES <--> EP  :: OnlyA        # group 2, k2f catalysis :OnlyA
            E + P ⇌ EP    :: OnlyA        # group 3, K3 (P binding)
        end
    end

    # Param mapping:
    #   K1   : S binding (group 1, EqualAI)
    #   k2f  : catalysis SS (group 2, OnlyA, k2r derived via Haldane)
    #   K3   : P release (group 3, OnlyA)
    function _testhelper_m_OnlyA_prod_rate_analytical(params, concs)
        (; K1, k2f, K3, L, Keq, Et) = params
        (; S, P) = concs

        k2r = k2f * K3 / (Keq * K1)

        Q_cat_R = 1 + S/K1 + P/K3
        # EP unreachable in T-state (catalysis + P-binding :OnlyA)
        Q_cat_T = 1 + S/K1

        N_R = k2f * S/K1 - k2r * P/K3
        # N_T = 0: the T-state cycle is dead (catalysis group 2 is :OnlyA)

        num = N_R * Q_cat_R                   # L*N_T*Q_cat_T term elided
        den = Q_cat_R^2 + L * Q_cat_T^2

        return Et * num / den
    end

    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="m_OnlyA_prod",
        mechanism=m,
        raw=raw,
        metabolite_names=[:S, :P],
        expected_n_states=3,                  # E, E_S, E_P
        expected_n_steps=3,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=4,
        run_ode_test=false,
        analytical_rate_fn=_testhelper_m_OnlyA_prod_rate_analytical,
    ))
end

# Three LDH i-state mechanisms whose Haldane-dependent reverse rate must stay
# out of the fitted set. Written as @enzyme_mechanism for readability; RE-containing
# with a products=0 boundary, so the ODE cross-check is skipped. The parameter
# headers of their golden RATE_EQUATION_STRING lines confirm the dependent reverse
# rate is excluded.
let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: NADH, Pyruvate
        products: Lactate, NAD
        oligomeric_state: 4
        steps: begin
            (E + Lactate <--> ELactate,
             ENADH + Lactate <--> ELactateNADH) :: NonequalAI
            (E + NAD <--> ENAD,
             ELactate + NAD <--> ELactateNAD,
             EPyruvate + NAD <--> ENADPyruvate) :: EqualAI
            (E + NADH <--> ENADH,
             ELactate + NADH <--> ELactateNADH,
             EPyruvate + NADH <--> ENADHPyruvate) :: OnlyA
            (E + Pyruvate ⇌ EPyruvate,
             ENAD + Pyruvate ⇌ ENADPyruvate,
             ENADH + Pyruvate ⇌ ENADHPyruvate) :: EqualAI
            ENAD + Lactate ⇌ ELactateNAD :: EqualAI
            ENADHPyruvate <--> ELactateNAD :: OnlyA
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="LDH i-state NonequalAI 6-group, steady-state NAD group",
        mechanism=m,
        raw=raw,
        metabolite_names=[:NADH, :Pyruvate, :Lactate, :NAD],
        expected_n_states=9, expected_n_steps=13,
        expected_n_haldane_constraints=1,
        expected_n_wegscheider_constraints=2, expected_n_independent_params=10,
        run_ode_test=false))
end

let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: NADH, Pyruvate
        products: Lactate, NAD
        oligomeric_state: 4
        steps: begin
            (E + Lactate ⇌ ELactate,
             ENAD + Lactate ⇌ ELactateNAD,
             ENADH + Lactate ⇌ ELactateNADH) :: NonequalAI
            (E + NAD ⇌ ENAD,
             ELactate + NAD ⇌ ELactateNAD) :: EqualAI
            (E + NADH <--> ENADH,
             ELactate + NADH <--> ELactateNADH) :: OnlyA
            ENADH + Pyruvate ⇌ ENADHPyruvate :: EqualAI
            ENADHPyruvate <--> ELactateNAD :: OnlyA
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="LDH i-state NonequalAI 5-group",
        mechanism=m,
        raw=raw,
        metabolite_names=[:NADH, :Pyruvate, :Lactate, :NAD],
        expected_n_states=7, expected_n_steps=9,
        expected_n_haldane_constraints=1,
        expected_n_independent_params=8,
        run_ode_test=false))
end

let
    m, raw = @_testhelper_with_raw @enzyme_mechanism begin
        substrates: NADH, Pyruvate
        products: Lactate, NAD
        oligomeric_state: 4
        steps: begin
            E + NAD ⇌ ENAD :: EqualAI
            (E + NADH ⇌ ENADH,
             EPyruvate + NADH ⇌ ENADHPyruvate) :: EqualAI
            (E + Pyruvate ⇌ EPyruvate,
             ENAD + Pyruvate ⇌ ENADPyruvate,
             ENADH + Pyruvate ⇌ ENADHPyruvate) :: EqualAI
            (ENAD + Lactate ⇌ ELactateNAD,
             ENADH + Lactate ⇌ ELactateNADH) :: EqualAI
            ENADHPyruvate <--> ELactateNAD :: EqualAI
            EPyruvate + NAD <--> ENADPyruvate :: NonequalAI
        end
    end
    push!(MECHANISM_TEST_SPECS, _testhelper_MechanismTestSpec(
        name="LDH i-state EqualAI-NonequalAI 6-group",
        mechanism=m,
        raw=raw,
        metabolite_names=[:NADH, :Pyruvate, :Lactate, :NAD],
        expected_n_states=8, expected_n_steps=10,
        expected_n_haldane_constraints=1,
        expected_n_wegscheider_constraints=2, expected_n_independent_params=8,
        run_ode_test=false))
end

# The PFK-1, HK and PK specs above pair one :OnlyA binding with :OnlyA catalysis. A
# mechanism that binds both substrates :OnlyA has no spec here; its derivation is
# checked against the n=1 mass-action ground truth in test_rate_equation_derivation.jl
# (testset "multi-OnlyA MWC derivation matches mass-action ground truth").
# `_expand_to_allosteric` reaches it by tagging the two substrate binding groups
# :OnlyA with the chemistry.

# The three largest rate laws among the children of one expansion round over
# 60 bi-bi seeds: random-order merged complexes with dead-end bindings, every step steady
# state, 396 denominator terms each.
const _testhelper_largest_enumerated_mechanisms = [
    @enzyme_mechanism(begin substrates: A, B; products: P, Q; steps: begin
        (E + A <--> EA, EB + A <--> EPQ)
        (E + B <--> EB, EA + B <--> EPQ, EQ + B <--> EBQ)
        (E + P <--> EP, EQ + P <--> EPQ)
        (E + Q <--> EQ, EB + Q <--> EBQ, EP + Q <--> EPQ) end end),
    @enzyme_mechanism(begin substrates: A, B; products: P, Q; steps: begin
        (E + A <--> EA, EB + A <--> EPQ, EQ + A <--> EAQ)
        (E + B <--> EB, EA + B <--> EPQ)
        (E + P <--> EP, EQ + P <--> EPQ)
        (E + Q <--> EQ, EA + Q <--> EAQ, EP + Q <--> EPQ) end end),
    @enzyme_mechanism(begin substrates: A, B; products: P, Q; steps: begin
        (E + A <--> EA, EB + A <--> EPQ, EP + A <--> EAP)
        (E + B <--> EB, EA + B <--> EPQ)
        (E + P <--> EP, EA + P <--> EAP, EQ + P <--> EPQ)
        (E + Q <--> EQ, EP + Q <--> EPQ) end end),
]

# Three random-order seeds of A + B + C ⇌ P + Q, larger than the bi-bi laws above: 589,
# 799 and 858 denominator terms.
const _testhelper_large_ter_bi_mechanisms = [
    @enzyme_mechanism(begin substrates: A, B, C; products: P, Q; steps: begin
        (E + A <--> EA, EB + A <--> EAB, EBC + A <--> EPQ,
         EC + A <--> EAC, EP + A <--> EAP)
        (E + B ⇌ EB, EA + B ⇌ EAB, EAC + B ⇌ EPQ, EC + B ⇌ EBC,
         ECQ + B ⇌ EBCQ, EQ + B ⇌ EBQ)
        (E + C ⇌ EC, EA + C ⇌ EAC, EAB + C ⇌ EPQ, EB + C ⇌ EBC,
         EBQ + C ⇌ EBCQ, EQ + C ⇌ ECQ)
        (E + P <--> EP, EA + P <--> EAP, EQ + P <--> EPQ)
        (E + Q <--> EQ, EB + Q <--> EBQ, EBC + Q <--> EBCQ,
         EC + Q <--> ECQ, EP + Q <--> EPQ) end end),
    @enzyme_mechanism(begin substrates: A, B, C; products: P, Q; steps: begin
        (E + A ⇌ EA, EB + A ⇌ EAB, EBC + A ⇌ EPQ, EC + A ⇌ EAC,
         EP + A ⇌ EAP)
        (E + B <--> EB, EA + B <--> EAB, EAC + B <--> EPQ,
         EC + B <--> EBC, ECQ + B <--> EBCQ, EQ + B <--> EBQ)
        (E + C ⇌ EC, EA + C ⇌ EAC, EAB + C ⇌ EPQ, EB + C ⇌ EBC,
         EBQ + C ⇌ EBCQ, EQ + C ⇌ ECQ)
        (E + P <--> EP, EA + P <--> EAP, EQ + P <--> EPQ)
        (E + Q <--> EQ, EB + Q <--> EBQ, EBC + Q <--> EBCQ,
         EC + Q <--> ECQ, EP + Q <--> EPQ) end end),
    @enzyme_mechanism(begin substrates: A, B, C; products: P, Q; steps: begin
        (E + A <--> EA, EC + A <--> EQ_res_plusA_plusC_minusQ,
         ECP + A <--> EACP, EP + A <--> EAP)
        (E + C <--> EC, EA + C <--> EQ_res_plusA_plusC_minusQ,
         EAP + C <--> EACP, EP + C <--> ECP)
        (E + P <--> EP, EA + P <--> EAP, EC + P <--> ECP,
         EQ_res_plusA_plusC_minusQ + P <--> EACP)
        (EP + Q ⇌ EBQ_res_plusA_plusC_minusQ,
         E_res_plusA_plusC_minusQ + Q ⇌ EQ_res_plusA_plusC_minusQ)
        (EQ_res_plusA_plusC_minusQ + B ⇌ EBQ_res_plusA_plusC_minusQ,
         E_res_plusA_plusC_minusQ + B ⇌ EP) end end),
]

"""
    _testhelper_same_law_under_map(L1, L2, order1, order2; rng, swap = false) -> Bool

Whether the laws `L1` and `L2` (`_Law` or `_AlloLaw`) agree to 1e-20 relative at 3
random points when constant `order2[i]` of `L2` takes the value of `order1[i]` of `L1`, the
canonical positions of `_canonical`, and each concentration, `Keq` and `L` take one value
in both. With `swap`, `order2`'s first two constants trade places, a map that must fail
when the law tells them apart.
"""
function _testhelper_same_law_under_map(L1, L2, order1::Vector{Symbol},
                                        order2::Vector{Symbol}; rng, swap::Bool = false)
    length(order1) == length(order2) || return false
    o2 = copy(order2)
    swap && length(o2) >= 2 && ((o2[1], o2[2]) = (o2[2], o2[1]))
    concs = union(L1.vars.names[L1.vars.conc], L2.vars.names[L2.vars.conc])
    setprecision(BigFloat, 256) do
        all(1:3) do _
            env1 = Dict{Symbol, BigFloat}(x => exp(4 * big(rand(rng)) - 2) for x in order1)
            env2 = Dict{Symbol, BigFloat}(o2[i] => env1[order1[i]] for i in eachindex(o2))
            for x in [concs; :Keq; :L]
                env1[x] = env2[x] = exp(3 * big(rand(rng)) - big(1.5))
            end
            v1 = _testhelper_evaluate_law(L1, env1)
            v2 = _testhelper_evaluate_law(L2, env2)
            abs(v1 - v2) <= big(10)^-20 * abs(v1)
        end
    end
end

"""The variable table `vars` with each name `x` renamed `get(rename, x, x)`."""
function _testhelper_renamed_vars(vars::EnzymeRates.Derivation._Vars,
                                  rename::Dict{Symbol, Symbol})
    names = Symbol[get(rename, x, x) for x in vars.names]
    EnzymeRates.Derivation._Vars(names, copy(vars.conc),
                                 Dict(x => i for (i, x) in enumerate(names)))
end

"""The law `L` with its variables renamed by `rename` (`_testhelper_renamed_vars`) and its
polynomials unchanged: a renaming of its constants when `rename` permutes them."""
_testhelper_renamed_law(L::EnzymeRates.Derivation._Law, rename::Dict{Symbol, Symbol}) =
    EnzymeRates.Derivation._Law(_testhelper_renamed_vars(L.vars, rename), L.H, L.Q, L.D,
                                L.sigma, L.trees, L.shift)
_testhelper_renamed_law(A::EnzymeRates.Derivation._AlloLaw, rename::Dict{Symbol, Symbol}) =
    EnzymeRates.Derivation._AlloLaw(_testhelper_renamed_vars(A.vars, rename), A.H,
                                    _testhelper_renamed_law(A.active, rename),
                                    _testhelper_renamed_law(A.inactive, rename), A.fA, A.fI,
                                    A.sites, A.n)

# A table of `rows` data rows in four groups, one column per metabolite name in `mets`.
function _testhelper_loss_table(mets; rows = 64)
    rng = Random.MersenneTwister(11)
    merge((group = [string("g", i % 4) for i in 1:rows], Rate = 0.5 .+ rand(rng, rows)),
          NamedTuple{Tuple(mets)}(Tuple(0.1 .+ rand(rng, rows) for _ in mets)))
end

_testhelper_loss_problem(m; absolute = false) =
    FittingProblem(m, _testhelper_loss_table(metabolites(m)), 2.0; absolute)

# Measured inside a function so the count excludes boxing the Float64 return of a
# dynamically dispatched call (Julia < 1.12 `@allocated` counts it).
_testhelper_loss_allocated(x, fp) = @allocated EnzymeRates.Fitting.loss!(x, fp)

"""Allocations of one `loss!` call on `fp` at random parameters."""
function _testhelper_loss_allocations(fp)
    x = 0.1 .* randn(length(parameters(fp.mechanism)))
    _testhelper_loss_allocated(x, fp)  # warmup
    _testhelper_loss_allocated(x, fp)
end

# The printed law of `m` in named coefficients without their values.
_testhelper_short_law(m) =
    rate_equation_string(m; coefficients = true, coefficient_values = false)

# ── Rate equation plot fixtures ───────────────────────────────────────────

const _testhelper_plot_m = @enzyme_mechanism begin
    substrates: A, B
    products: P, Q
    steps: begin
        E + A <--> EA
        E + B <--> EB
        EA + B <--> EAB
        EB + A <--> EAB
        EAB <--> EPQ
        EPQ <--> EQ + P
        EQ <--> E + Q
    end
end

const _testhelper_plot_params = let
    fitted = parameters(_testhelper_plot_m)
    rng = MersenneTwister(7)
    NamedTuple{fitted}(Tuple(1e5 * (0.1 + 9.9 * rand(rng)) for _ in fitted))
end

const _testhelper_plot_Keq = 4.0

const _testhelper_plot_compiled = compile_rate_equation(_testhelper_plot_m)

# The rate equation per unit enzyme, the quantity the plot's curves show.
_testhelper_plot_rate(concs) =
    _testhelper_plot_compiled(concs, _testhelper_plot_params, _testhelper_plot_Keq)

# A table of rows (A, B, P, Q) per group whose Rate is `factor` times the rate equation.
function _testhelper_plot_table(groups, rows; factor = 1.0, rates = nothing)
    concs = [(A = r[1], B = r[2], P = r[3], Q = r[4]) for r in rows]
    rates === nothing && (rates = [factor * _testhelper_plot_rate(c) for c in concs])
    (group = collect(groups), A = [r[1] for r in rows], B = [r[2] for r in rows],
     P = [r[3] for r in rows], Q = [r[4] for r in rows],
     Rate = rates)
end

# ── Typical starting values ───────────────────────────────────────────────

"""A one-row table of `m` at the typical rate 3 and, for its `j`-th metabolite, the
typical concentration `10.0^-j`: the geometric means a fit starts from."""
_testhelper_typical_table(m) =
    (; group = ["g"], Rate = [3.0],
     (x => [10.0^-j] for (j, x) in enumerate(metabolites(m)))...)

"""
    _testhelper_units_from_name(name, metabolites) -> (rate, concentrations)

The units of the fitted constant `name`, read from the name alone: the power of the rate,
and the power of each concentration in a vector in the order of `metabolites`. `L` has
none. A regulator's constant, `K_` with an optional `A_` or `I_` and then its ligand and
`reg`, has its ligand's concentration. Any other constant names the two sides of its step
in its named direction, `<from>_to_<to>`, each a form's name and then the names of the
metabolites free on that side; a side's metabolites are the longest run of its
`_`-separated words, at its end, that name metabolites. A steady-state rate constant (`k_`)
is the rate over the concentration of each metabolite it takes up, those of its `from`
side; a rapid-equilibrium constant (`K_`) is the concentrations of what its named
direction gives off over those of what it takes up.
"""
function _testhelper_units_from_name(name::Symbol, metabolites)
    column = Dict(String(x) => j for (j, x) in enumerate(metabolites))
    concentrations = zeros(Int, length(metabolites))
    s = String(name)
    s == "L" && return (0, concentrations)
    if !occursin("_to_", s)
        concentrations[column[chopsuffix(last(split(s, '_')), "reg")]] = 1
        return (0, concentrations)
    end
    from, to = split(s[3:end], "_to_")
    free_on(side) = Iterators.takewhile(in(keys(column)), reverse(split(side, '_')))
    foreach(x -> concentrations[column[x]] -= 1, free_on(from))
    startswith(s, "k_") && return (1, concentrations)
    foreach(x -> concentrations[column[x]] += 1, free_on(to))
    (0, concentrations)
end

# ── Helpers that several test files use ───────────────────────────────────────────────

const ER = EnzymeRates

include("reference/allosteric_undefvar_reproducers.jl")

"""The call the gate times: the compiled rate law `rate` behind a function boundary the
compiler may not inline, so it cannot hoist the call out of the timing loop."""
@noinline _testhelper_rate_barrier(rate, concs, params, Keq) = rate(concs, params, Keq)

"""`f()`, called `n` levels of this function below the caller. Each level adds `0.0` to
what the level below returns, so no call is a tail call and each level keeps its frame."""
@noinline _testhelper_at_depth(f, n::Int) =
    n == 0 ? f() : _testhelper_at_depth(f, n - 1) + 0.0

"""
`(allocs, seconds)`: the allocations of one call of the compiled rate law `rate`, and its
best time per call over five batches of 10,000 calls, each batch 50 stack frames deeper
than the last and with its own copy of `concs` and `params`. It takes the law, not its
mechanism, so it compiles for the law's type, which carries the mechanism: a law compiled
inside it has an abstract type there, and each timed call would be dispatched at run time,
which costs more than a small law on CI runners. Each call goes through
`_testhelper_rate_barrier`, so every one of the 10,000 calls per batch runs.
"""
function _testhelper_test_rate_equation_performance(rate, params, Keq, concs)
    _testhelper_rate_barrier(rate, concs, params, Keq) # warmup/compile
    allocs = @allocated _testhelper_rate_barrier(rate, concs, params, Keq)
    # Minimum over several batches defeats the GC/scheduling inflation a
    # single mean suffers; accumulating into `acc` (and observing it via the
    # finite-result check) prevents the optimizer from eliding the calls.
    # Where the law's frame and its inputs fall in a 4 KB page can slow every call of a
    # process: an input that straddles a page boundary, or a frame at one of a few offsets.
    # So each batch runs 50 levels (800 bytes on aarch64) deeper than the last, and reads
    # the inputs through a `Ref`, which puts a copy of them in the batch's own frame.
    # Captured directly, they would stay in this frame for all five batches.
    best = Inf
    inputs = Ref((concs, params))
    for batch in 1:5
        t = _testhelper_at_depth(50 * batch) do
            c, p = inputs[]
            acc = 0.0
            seconds = @elapsed for _ in 1:10_000
                acc += _testhelper_rate_barrier(rate, c, p, Keq)
            end
            isfinite(acc) || error("the rate law produced a non-finite result")
            seconds
        end
        best = min(best, t / 10_000)
    end
    return allocs, best
end

@noinline function _testhelper_rate_rows(rate, rows, params, Keq)
    acc = 0.0
    for concs in rows
        acc += rate(concs, params, Keq)
    end
    acc
end

@noinline function _testhelper_log_rows(rates)
    acc = 0.0
    for r in rates
        acc += log(abs(r))
    end
    acc
end

"""Seconds per data row of `Fitting.loss!` on a 64-row table of `m`, and the most it may
take: 1.25 times the cost of the compiled rate law on each row, at the parameters `loss!`
uses, plus eight `log` calls. The bound holds if any of 20 batches meets it, and a real
slowdown fails every batch. Each batch times `loss!` on a fresh `FittingProblem`, which
varies the heap, and one level of `_testhelper_at_depth` deeper on the stack than the
last, which varies where its frame falls within a 4 KB page. A law that reads each row
from the stack costs 20-30 ns more per row when one of those loads straddles a page
boundary; `loss!` inlines the law and puts no row there. Where a problem's arrays fall on
the heap can still slow `loss!` up to about 2× on aarch64; x86 and 16 KB pages are not
measured. On aarch64 a level takes 576-752 bytes, so the 20 batches fall at 20 offsets
within the page, at most four in any 430 bytes, the widest slow window seen there. Each
batch then times the law and the `log` calls, at the gate's own depth. The factor of 1.25
leaves room for a slowdown once seen on three large laws in one process, 15-25% over the
law's cost; whether the frame's place on the stack caused it was not tested. The eight
`log` calls are room the gate does not use where it runs, in the speed child without
coverage counters (`_testhelper_speed_readings`): over ten such processes on aarch64,
`loss!` took 0.11-0.30 of the most it may take. Returns the batch with the smallest
`per_row / allowed`."""
function _testhelper_loss_time_per_row(m)
    table = _testhelper_loss_table(metabolites(m))
    rows = [NamedTuple{Tuple(metabolites(m))}(Tuple(table[k][i] for k in metabolites(m)))
            for i in eachindex(table.Rate)]
    names = parameters(m)
    x = 0.1 .* randn(Random.MersenneTwister(42), length(names))
    # `_testhelper_loss_problem` fits at Keq = 2.
    params = NamedTuple{names}(Tuple(exp.(x)))
    nrows = length(rows)
    rate = compile_rate_equation(m)
    first_problem = _testhelper_loss_problem(m)
    problems = [first_problem]
    EnzymeRates.Fitting.loss!(x, first_problem)
    _testhelper_rate_rows(rate, rows, params, 2.0)
    _testhelper_log_rows(table.Rate)
    best(f) = minimum(@elapsed(f()) for _ in 1:10) / nrows
    out = (; per_row = Inf, allowed = 1.0)
    for depth in 1:20
        # Each problem stays alive, so the next one gets new addresses.
        fresh = _testhelper_loss_problem(m)
        push!(problems, fresh)
        per_row = _testhelper_at_depth(depth) do
            best(() -> EnzymeRates.Fitting.loss!(x, fresh))
        end
        t_rate = best(() -> _testhelper_rate_rows(rate, rows, params, 2.0))
        t_log = best(() -> _testhelper_log_rows(table.Rate))
        allowed = 1.25 * t_rate + 8 * t_log
        per_row / allowed < out.per_row / out.allowed && (out = (; per_row, allowed))
    end
    out
end

# Parses the `<label>:<float>` lines a subprocess printed. Returns a Vector{Float64}
# parallel to `labels` (NaN for any label not found).
function _testhelper_parse_labeled(out::String, labels::Vector{String})
    map(labels) do label
        m = match(Regex("$(label):([0-9.eE+-]+)"), out)
        m === nothing ? NaN : parse(Float64, m.captures[1])
    end
end

# Runs `script` in a fresh Julia subprocess on the test environment, so the script can
# load test dependencies, and returns what it printed, or "" when it fails, warning with
# what it wrote to stderr.
function _testhelper_subprocess_output(script::String)
    julia_exe = Base.julia_cmd().exec[1]
    out_buf, err_buf = IOBuffer(), IOBuffer()
    try
        run(pipeline(Cmd([julia_exe, "--project=$(Base.active_project())", "-e", script]);
                     stdout=out_buf, stderr=err_buf); wait=true)
    catch e
        @warn "subprocess failed: $e\n$(String(take!(err_buf)))"
        return ""
    end
    String(take!(out_buf))
end

# Runs `script` as `_testhelper_subprocess_output` does; the script is expected to print
# `<label>:<float>` for each label in `labels`. Returns a Vector{Float64} parallel to
# `labels` (NaN for any label not found or on subprocess failure).
_testhelper_measure_labeled_subprocess(script::String, labels::Vector{String}) =
    _testhelper_parse_labeled(_testhelper_subprocess_output(script), labels)

# ── The speed gate's readings, taken without coverage ─────────────────────────────────

"""The laws the speed gate times, each with the names of the concentrations it is timed
at: every spec of `MECHANISM_TEST_SPECS`, then the three largest enumerated bi-bi laws and
the three large ter-bi laws."""
const _testhelper_gated_laws = [
    [(s.mechanism, s.metabolite_names) for s in MECHANISM_TEST_SPECS];
    [(m, collect(metabolites(m))) for m in [_testhelper_largest_enumerated_mechanisms;
                                           _testhelper_large_ter_bi_mechanisms]]]

"""The laws whose `loss!` the speed child reads in optimized IR: a plain bi-bi law of 16
terms, an allosteric law of seven metabolites and a plain bi-bi law of 96 terms. Uni-uni
would not do: Julia inlines its law without `@inline`, and its loop vectorizes without the
inner `@inbounds`."""
const _testhelper_loss_ir_mechanisms = [
    only(s for s in MECHANISM_TEST_SPECS if s.name == name).mechanism
    for name in ("Segel Ordered Bi Bi", "PFK-1", "Random-order Bi-Bi")]

"""The lines of the basic blocks of the LLVM IR `ir` whose label starts `vector.body`: the
body of a loop that LLVM's loop vectorizer vectorized. The SLP vectorizer also packs
`loss!`'s straight-line code into vector instructions, `fdiv <2 x double>` among them, but,
in `loss!` on the laws of `_testhelper_loss_ir_mechanisms`, not into such a block."""
function _testhelper_vector_loop_lines(ir)
    lines, inside = String[], false
    for line in eachline(IOBuffer(ir))
        label = match(r"^([^\s:;]+):", line)
        label === nothing || (inside = startswith(label[1], "vector.body"))
        inside && push!(lines, line)
    end
    lines
end

"""`Fitting.loss!`'s time per data row on a 64-row table of `m` over its compiled law's
time per call, on the same rows and parameters. Each of 20 batches times `loss!` on a fresh
`FittingProblem` and the law on its own copy of the rows, both one level of
`_testhelper_at_depth` deeper than the last batch, each the best of 10 calls. The ratio
divides `loss!`'s best batch by the law's, so a slow placement of either in some batches
does not move it. The best batch's own ratio with the law timed at one depth, as
`_testhelper_loss_time_per_row` takes it, let slower variants of `loss!` pass a bound of
0.75 times the law plus two `log` calls on aarch64."""
function _testhelper_loss_over_law(m)
    table = _testhelper_loss_table(metabolites(m))
    rows = [NamedTuple{Tuple(metabolites(m))}(Tuple(table[k][i] for k in metabolites(m)))
            for i in eachindex(table.Rate)]
    names = parameters(m)
    x = 0.1 .* randn(Random.MersenneTwister(42), length(names))
    # `_testhelper_loss_problem` fits at Keq = 2.
    params = NamedTuple{names}(Tuple(exp.(x)))
    rate = compile_rate_equation(m)
    EnzymeRates.Fitting.loss!(x, _testhelper_loss_problem(m))
    _testhelper_rate_rows(rate, rows, params, 2.0)
    best(f) = minimum(@elapsed(f()) for _ in 1:10) / length(rows)
    t_loss, t_law, kept = Inf, Inf, Any[]
    for depth in 1:20
        # Each problem and copy stays alive, so the next batch's problem and copy get new
        # addresses.
        fresh, inputs = _testhelper_loss_problem(m), Ref((copy(rows), params))
        push!(kept, (fresh, inputs))
        t_loss = min(t_loss, _testhelper_at_depth(depth) do
            best(() -> EnzymeRates.Fitting.loss!(x, fresh))
        end)
        t_law = min(t_law, _testhelper_at_depth(depth) do
            r, p = inputs[]
            best(() -> _testhelper_rate_rows(rate, r, p, 2.0))
        end)
    end
    t_loss / t_law
end

"""CMA-ES's own time per evaluation, in seconds, on a problem of `n_parameters` parameters:
the best of ten solves through `Optimization.solve` of a sum of squares in a box 15 either
side of zero, as wide as the box a fit searches, from one starting point and one seed. The
objective takes a few nanoseconds, so the time is the solver's and its Optimization
wrapper's. It does not depend on the objective. On aarch64 it is 0.9 µs at 9 parameters
and 1.1 µs at 11, and CMA-ES takes the same in a fit of a law with as many parameters,
read either by subtracting the fit's `loss!` calls or by handing the solver the fit's
recorded losses in place of `loss!`."""
function _testhelper_cmaes_time_per_evaluation(n_parameters)
    evaluations = Ref(0)
    sum_of_squares = Optimization.OptimizationProblem(
        Optimization.OptimizationFunction((x, count) -> (count[] += 1; sum(abs2, x))),
        2.0 .* randn(Random.MersenneTwister(3), n_parameters), evaluations;
        lb = fill(-15.0, n_parameters), ub = fill(15.0, n_parameters))
    minimum(1:10) do _
        evaluations[] = 0
        Random.seed!(11)
        t = @elapsed Optimization.solve(sum_of_squares, CMAEvolutionStrategyOpt();
                                        maxtime = 60.0, maxiters = 10_000_000)
        t / evaluations[]
    end
end

"""Prints the speed readings for `_testhelper_speed_readings`, one `<label>:<value>` line
each. For gated law `i` (`_testhelper_gated_laws`), in seconds: `LAW_i`, the compiled
law's time per call (`_testhelper_test_rate_equation_performance`, at the constants and
concentrations `_testhelper_random_independent_params_concs` draws from seed 42), and
`LOSS_i` and `ALLOWED_i`, `loss!`'s time per row and the most it may take
(`_testhelper_loss_time_per_row`). For law `k` of `_testhelper_loss_ir_mechanisms`, read in
`loss!`'s optimized IR on its `_testhelper_loss_problem`: `VECTOR_DIVISIONS_k`, the
divisions of vectors of `Float64` in vectorized loops, and `LAW_CALLS_k`, the calls to the
compiled law. `LOSS_OVER_LAW`, `_testhelper_loss_over_law` on the 858-term law. And
`CMAES_PER_EVALUATION`, `_testhelper_cmaes_time_per_evaluation` at 11 parameters, in
seconds. Needs `code_llvm` from InteractiveUtils."""
function _testhelper_print_speed_readings()
    for (i, (m, names)) in enumerate(_testhelper_gated_laws)
        params, Keq, concs, _ = _testhelper_random_independent_params_concs(
            m, names; rng = Random.MersenneTwister(42))
        _, law = _testhelper_test_rate_equation_performance(compile_rate_equation(m),
                                                            params, Keq, concs)
        (; per_row, allowed) = _testhelper_loss_time_per_row(m)
        println("LAW_$i:", law, "\nLOSS_$i:", per_row, "\nALLOWED_$i:", allowed)
    end
    for (k, m) in enumerate(_testhelper_loss_ir_mechanisms)
        fp = _testhelper_loss_problem(m)
        ir = sprint(io -> code_llvm(io, EnzymeRates.Fitting.loss!,
                                    (Vector{Float64}, typeof(fp)); debuginfo = :none))
        divisions = count(l -> occursin(r"= fdiv [a-z ]*<(vscale x )?\d+ x double>", l),
                          _testhelper_vector_loop_lines(ir))
        law = string(nameof(typeof(fp.rate)))
        calls = count(l -> occursin(r"\bcall\b", l) && occursin(law, l),
                      eachline(IOBuffer(ir)))
        println("VECTOR_DIVISIONS_$k:", divisions, "\nLAW_CALLS_$k:", calls)
    end
    ratio = _testhelper_loss_over_law(_testhelper_large_ter_bi_mechanisms[3])
    println("LOSS_OVER_LAW:", ratio)
    println("CMAES_PER_EVALUATION:", _testhelper_cmaes_time_per_evaluation(11))
end

# What the speed child printed, once `_testhelper_speed_readings` has run it.
const _testhelper_speed_output = Ref{Union{Nothing, String}}(nothing)

"""
The speed readings named `labels` (`_testhelper_print_speed_readings`), NaN for any the
child did not print. The first call runs the child, a fresh Julia process
started from the bare executable, which includes this file and prints every reading; later
calls read what it printed. CI runs the suite with coverage counters on every line of the
package and with `--check-bounds=yes`, under which no `@inbounds` holds; the child runs
without either, as users do. A child that fails warns with what it wrote to stderr
(`_testhelper_subprocess_output`), and its readings are NaN, which fails every bound.
"""
function _testhelper_speed_readings(labels::Vector{String})
    if _testhelper_speed_output[] === nothing
        # Under `Pkg.test` the load path holds the test environment alone, which does not
        # list InteractiveUtils.
        _testhelper_speed_output[] = _testhelper_subprocess_output("""
            using Test, EnzymeRates, LinearAlgebra, Random
            push!(LOAD_PATH, "@stdlib")
            using InteractiveUtils
            include($(repr(joinpath(@__DIR__, "testhelpers.jl"))))
            _testhelper_print_speed_readings()
            """)
    end
    _testhelper_parse_labeled(_testhelper_speed_output[], labels)
end

"""`(; law, per_row, allowed)` of the gated law `m` (`_testhelper_gated_laws`), in seconds:
the compiled law's time per call, and `loss!`'s time per row and the most it may take, as
the speed child read them (`_testhelper_speed_readings`)."""
function _testhelper_gate_readings(m)
    i = findfirst(gated -> first(gated) === m, _testhelper_gated_laws)
    i === nothing && error("the speed child times only the laws of " *
                           "`_testhelper_gated_laws`; this mechanism is not one of them")
    law, per_row, allowed = _testhelper_speed_readings(["LAW_$i", "LOSS_$i", "ALLOWED_$i"])
    (; law, per_row, allowed)
end

"""`(; divisions, calls, ratio)` of the `loss!` guard, as the speed child read them
(`_testhelper_speed_readings`): for each law of `_testhelper_loss_ir_mechanisms`, the
divisions of vectors of `Float64` in vectorized loops of `loss!`'s optimized IR and the
calls to the compiled law there, and `_testhelper_loss_over_law` on the 858-term law."""
function _testhelper_loss_guard_readings()
    k = eachindex(_testhelper_loss_ir_mechanisms)
    vals = _testhelper_speed_readings([["VECTOR_DIVISIONS_$i" for i in k];
                                       ["LAW_CALLS_$i" for i in k]; "LOSS_OVER_LAW"])
    (; divisions = vals[k], calls = vals[k .+ length(k)], ratio = vals[end])
end

# Fixture rules for this file are in CLAUDE.md, "Enumeration-engine tests":
# every mechanism inline via the macro, every move test asserts the exact
# child set.

# The names a form's record (`Enumeration._FormRecord`) binds, productively or as copies.
_testhelper_bound(f) = [f.productive; f.copies]

"""Numeric degeneracy probe (test oracle only): true when the rate at zero products does not
need some substrate (ratio of the rate at 10⁻⁸ of it to the rate at 1 stays above 10⁻³), or
grows without bound as the substrates scale (10⁹ against 10⁶), or the mirror for
products."""
function _testhelper_degenerate(m; ndraws = 2)
    fp = collect(parameters(m))
    g = _testhelper_graph(m)
    subs, prods = g.substrates, g.products
    mets = sort(collect(EnzymeRates.metabolites(m)))
    rate = compile_rate_equation(m)
    rng = MersenneTwister(7)
    for _ in 1:ndraws
        θ = exp.(randn(rng, length(fp)))
        p = NamedTuple{Tuple(fp)}(Tuple(θ))
        keq = exp(randn(rng))
        _testhelper_v(d) =
            rate(NamedTuple{Tuple(mets)}(Tuple(get(d, x, 0.0) for x in mets)), p, keq)
        for side in (subs, prods)
            base = _testhelper_v(Dict(x => 1.0 for x in side))
            for x in side
                r = _testhelper_v(Dict(y => (y == x ? 1e-8 : 1.0) for y in side)) / base
                (isfinite(r) && abs(r) < 1e-3) || return true
            end
            big = _testhelper_v(Dict(x => 1e9 for x in side)) /
                  _testhelper_v(Dict(x => 1e6 for x in side))
            big > 10 && return true
        end
    end
    false
end

# Ground truth for the parameter counts the enumeration moves report: the number of
# fitted parameters of the compiled rate equation.
_testhelper_fitted(x) = length(parameters(x))

# Whether step `k` of candidate `c` binds a modifier copy: a binding into a form whose
# record holds one copy more than its source's.
_testhelper_binds_copy(c, k) =
    (e = c.mechanism.catalytic.steps[k];
     EnzymeRates.Enumeration._is_binding(e) &&
         length(c.forms[e.to].copies) == length(c.forms[e.from].copies) + 1)

# Whether step `e` of candidate `c` is a fused binding: it takes up one metabolite and
# gives off none, but its target's record is not its source's with that metabolite bound
# and the residual unchanged.
function _testhelper_is_fused(c, e)
    EnzymeRates.Enumeration._is_binding(e) || return false
    f, t = c.forms[e.from], c.forms[e.to]
    x = c.mechanism.catalytic.metabolites[only(e.taken_up)]
    !((f.adds, f.subtracts) == (t.adds, t.subtracts) &&
      sort!([_testhelper_bound(f); x]) == sort!(_testhelper_bound(t)))
end

# Whether the mechanism `m`, or that of the candidate `c`, is an iso mechanism: some form
# of it is on the second conformation, Eprime.
_testhelper_iso(m::EnzymeRates.Mechanism) =
    any(f -> startswith(String(f), "Eprime"), m.catalytic.enzyme_forms)
_testhelper_iso(c::EnzymeRates.Enumeration.CandidateMechanism) =
    _testhelper_iso(c.mechanism)

# Whether the candidate `c`, or the candidate of the mechanism `m`
# (`_testhelper_candidate`), holds a chemistry isomerization, as a seed does: an
# isomerization that is not an iso step.
_testhelper_holds_chemistry(c::EnzymeRates.Enumeration.CandidateMechanism) =
    any(s -> EnzymeRates.Enumeration._is_isomerization(s) &&
             !EnzymeRates.Enumeration._is_iso_step(c.forms, s), c.mechanism.catalytic.steps)
_testhelper_holds_chemistry(m::EnzymeRates.Mechanism) =
    _testhelper_holds_chemistry(_testhelper_candidate(m))

# The number of iso steps (`_is_iso_step`) of the candidate `c`, or of the candidate of the
# mechanism `m` (`_testhelper_candidate`).
_testhelper_iso_steps(c::EnzymeRates.Enumeration.CandidateMechanism) =
    count(s -> EnzymeRates.Enumeration._is_iso_step(c.forms, s),
          c.mechanism.catalytic.steps)
_testhelper_iso_steps(m::EnzymeRates.Mechanism) =
    _testhelper_iso_steps(_testhelper_candidate(m))

# The rapid-equilibrium flags of each kinetic group's edges of `m`, group by group.
_testhelper_group_flags(m) = (cm = m.catalytic;
                              [[cm.steps[k].rapid_equilibrium for k in ks]
                               for ks in _testhelper_group_members(cm)])

# Whether a step of graph `m` binds a metabolite named in `xs`.
_testhelper_binds(m, xs...) = e -> EnzymeRates.Enumeration._is_binding(e) &&
    m.catalytic.metabolites[only(e.taken_up)] in xs

# Whether a step is a Theorell–Chance step: it takes up one metabolite and gives off
# another.
_testhelper_is_tc(e) = !isempty(e.taken_up) && !isempty(e.given_off)

# The flags of graph `m` with every kinetic group that holds an edge satisfying one of
# `preds` turned steady state.
function _testhelper_flip_flags(m, preds...)
    re = _testhelper_flags(m)
    hit = EnzymeRates.Enumeration._groups_with(
        k -> any(p -> p(m.catalytic.steps[k]), preds), m.catalytic)
    re[hit[[e.kinetic_group for e in m.catalytic.steps]]] .= false
    re
end

const uni_uni_rxn = @enzyme_reaction begin
    substrates: S[C]
    products: P[C]
end

const bi_bi_rxn = @enzyme_reaction begin
    substrates: A[C], B[N]
    products: P[C], Q[N]
end

const bi_bi_pp_rxn = @enzyme_reaction begin
    substrates: A[CX], B[N]
    products: P[C], Q[NX]
end

const uni_uni_allo_reg = @enzyme_reaction begin
    substrates: S[C]
    products: P[C]
    allosteric_regulators: R
    oligomeric_state: 2
end

const ter_bi_rxn = @enzyme_reaction begin
    substrates: A[C], B[N], D[X]
    products: P[CN], Q[X]
end

# The seed of that reaction: rapid-equilibrium bindings around a steady-state
# isomerization.
const _testhelper_uni_seed = @enzyme_mechanism begin
    substrates: S
    products: P
    steps: begin
        E + S ⇌ ES
        ES <--> EP
        EP ⇌ E + P
    end
end
