# ABOUTME: Tests of src/Enumeration/starting_mechanisms.jl: topologies, decorations, seed
# ABOUTME: variants, init_mechanisms, seed_mechanisms and candidate_mechanisms(reaction).

# Orients the isomerization `s` of the written graph `t` (a topology) substrate-rich side
# → product-rich side, counting the names in `subs` as substrates (ties by content), and
# returns the records of its (source, destination) forms. A topology step keeps the
# direction it was written in; the mechanism constructors orient isomerizations
# (`_orientation`).
function _testhelper_iso_orient(t, s::EnzymeRates.Mechanisms.Step, subs)
    from, to = t.forms[s.from], t.forms[s.to]
    nf, nt = (count(in(subs), _testhelper_bound(f)) for f in (from, to))
    key(f) = (f.label, _testhelper_bound(f), f.adds, f.subtracts)
    nf > nt || (nf == nt && !isless(key(to), key(from))) ? (from, to) : (to, from)
end

# Whether the record of a form shows a covalent residual.
_testhelper_has_residual(f::EnzymeRates.Enumeration._FormRecord) =
    !isempty(f.adds) || !isempty(f.subtracts)

# Build a Mechanism over `rxn`'s names from a topology, a written graph (`_trimmed`) whose
# steps index the reactants in the reaction's order, each step its own kinetic group.
function _testhelper_topo_mech(rxn, t)
    subs, prods = [s.name for s in rxn.substrates], [p.name for p in rxn.products]
    EnzymeRates.Enumeration._candidate(
        [subs; prods], t.forms, collect(eachindex(subs)),
        collect(length(subs) .+ eachindex(prods)),
        [EnzymeRates.Mechanisms.Step(e.from, e.to, e.taken_up, e.given_off,
                                     e.rapid_equilibrium, k)
         for (k, e) in enumerate(t.steps)]).mechanism
end

# The names of the forms of the written graph `t` of a topology or a seed, over `rxn`'s
# names.
_testhelper_form_names(rxn, t) = Set(_testhelper_topo_mech(rxn, t).catalytic.enzyme_forms)

# The texts of the steps of the written graph `t` of a topology or a seed, over `rxn`'s
# names.
function _testhelper_step_texts(rxn, t)
    m = _testhelper_topo_mech(rxn, t)
    Set(EnzymeRates.Mechanisms.step_text(m.catalytic, k)
        for k in eachindex(m.catalytic.steps))
end

# A mechanism as a written graph of the records of its forms (`_testhelper_candidate`) and
# its steps in their stored direction, each in group 0: the shape a topology of
# `_catalytic_topologies` takes, every binding taking its metabolite up. Its steps index
# the metabolites in stored order, the reaction's order for a reaction whose substrates
# and products are each written in name order.
_testhelper_flat_topo(m) =
    (; forms = _testhelper_candidate(m).forms,
     steps = [EnzymeRates.Mechanisms.Step(e.from, e.to, e.taken_up, e.given_off,
                                          e.rapid_equilibrium, 0)
              for e in m.catalytic.steps])

# Connectivity invariant: two enzyme forms identical in conformation+residual
# whose bound-metabolite sets differ by exactly one metabolite MUST be joined by
# a binding step. Returns the list of (formA, formB) pairs that violate it among the
# forms (their records) and steps of `t`: a topology or a seed (a written graph), or a
# mechanism.
_testhelper_connectivity_violations(m::EnzymeRates.Mechanism) =
    _testhelper_connectivity_violations(
        (; forms = _testhelper_candidate(m).forms, steps = m.catalytic.steps))
function _testhelper_connectivity_violations(t)
    _bset(f) = Set(_testhelper_bound(f))
    _testhelper_key(f) = (f.label, f.adds, f.subtracts, Tuple(sort(collect(_bset(f)))))
    forms = Dict{Any,Any}()
    edges = Set{Tuple{Any,Any}}()
    for s in t.steps
        a, b = t.forms[s.from], t.forms[s.to]
        forms[_testhelper_key(a)] = a; forms[_testhelper_key(b)] = b
        push!(edges, (_testhelper_key(a), _testhelper_key(b)))
        push!(edges, (_testhelper_key(b), _testhelper_key(a)))
    end
    viol = Tuple{EnzymeRates.Enumeration._FormRecord, EnzymeRates.Enumeration._FormRecord}[]
    fv = collect(values(forms))
    for s1 in fv, s2 in fv
        (s1.label == s2.label && (s1.adds, s1.subtracts) == (s2.adds, s2.subtracts)) ||
            continue
        b1, b2 = _bset(s1), _bset(s2)
        if length(b2) == length(b1) + 1 && issubset(b1, b2) &&
           !((_testhelper_key(s1), _testhelper_key(s2)) in edges)
            push!(viol, (s1, s2))
        end
    end
    viol
end

# Graph `m` with every kinetic group that holds an edge satisfying one of `preds` turned
# steady state (`_testhelper_flip_flags`), built through the checked constructor.
_testhelper_flip_matching(m, preds...) =
    EnzymeRates.Enumeration._with_flags(_testhelper_candidate(m),
                                        _testhelper_flip_flags(m, preds...)).mechanism

# The graph that `steps`, between the forms of the seed `m`, write, built through the
# checked constructor as a seed variant builds its base: the forms no step joins left out
# (`_trimmed`, on the records of `m`'s forms), the group labels numbered
# (`_numbered_groups`).
function _testhelper_base(m, steps)
    g = EnzymeRates.Enumeration._trimmed(_testhelper_candidate(m).forms,
                                         EnzymeRates.Enumeration._numbered_groups(steps))
    cm = m.catalytic
    EnzymeRates.Enumeration._candidate(cm.metabolites, g.forms, cm.substrates, cm.products,
                                       g.steps).mechanism
end

# The bases of the seed `m` (`_seed_bases`), each built through the checked constructor as
# a seed variant builds it.
_testhelper_bases(m) =
    [EnzymeRates.Enumeration._candidate(m.catalytic.metabolites, b.forms,
                                        m.catalytic.substrates, m.catalytic.products,
                                        b.steps).mechanism
     for b in EnzymeRates.Enumeration._seed_bases(_testhelper_candidate(m))]

# The seed candidate that `init_mechanisms` builds over `rxn`'s names from the written
# graph `s` of a topology or an iso version with a set of dead-end complexes: its steps
# grouped by `_seed_groups`.
function _testhelper_seed(rxn, s)
    reactants = Symbol[[x.name for x in rxn.substrates]; [x.name for x in rxn.products]]
    ns = length(rxn.substrates)
    EnzymeRates.Enumeration._candidate(
        reactants, s.forms, collect(1:ns), collect((ns + 1):length(reactants)),
        EnzymeRates.Mechanisms.Step[
            EnzymeRates.Mechanisms.Step(e.from, e.to, e.taken_up, e.given_off,
                                        e.rapid_equilibrium, g)
            for (e, g) in zip(s.steps, EnzymeRates.Enumeration._seed_groups(s.steps))])
end

# The ordinary starting mechanisms of `rxn`, built as `init_mechanisms` builds its
# candidates from the catalytic topologies alone: the seeds of each topology with each set
# of dead-end complexes that the enumerator keeps, then the variants of every seed
# (`_seed_variants`), each once.
function _testhelper_ordinary_init(rxn)
    EN = EnzymeRates.Enumeration
    seeds = [_testhelper_seed(rxn, s) for s in EN._expand_substrate_product_dead_ends(
                 EN._catalytic_topologies(rxn), rxn)]
    seen = Set(seeds)
    out = filter(c -> EN._enumerator_keeps(c.mechanism), seeds)
    for c in unique(seeds), v in EN._seed_variants(c, rxn)
        v in seen && continue
        push!(seen, v)
        push!(out, v)
    end
    out
end

const uni_bi_rxn = @enzyme_reaction begin
    substrates: S[AB]
    products: P[A], Q[B]
end

const uni_uni_with_reg = @enzyme_reaction begin
    substrates: S[C]
    products: P[C]
    competitive_inhibitors: I
end

const ter_ter_rxn = @enzyme_reaction begin
    substrates: A[C], B[N], D[X]
    products: P[C], Q[N], R[X]
end

# Pyruvate carboxylase: Pyr + HCO3 + ATP = OAA + ADP + Pi
# Mechanism: ATP+HCO3 → ADP+Pi+CO2_residual,
#            then Pyr+CO2 → OAA
const pyruvate_carboxylase_rxn = @enzyme_reaction begin
    substrates: Pyr[C3H3O3], HCO3[HCO3], ATP[C10H16N5O13P3]
    products: OAA[C4H3O5], ADP[C10H15N5O10P2], Pi[H2PO4]
end

# Pyruvate dehydrogenase: Pyr + NAD + CoA = AcCoA + NADH + CO2
# Mechanism: Pyr → CO2+residual, CoA+residual → AcCoA+residual,
#            NAD+residual → NADH
const pyruvate_dehydrogenase_rxn = @enzyme_reaction begin
    substrates: Pyr[C3H3O3], NAD[C21H28N7O14P2], CoA[C21H36N7O16P3S]
    products: AcCoA[C23H38N7O17P3S], NADH[C21H29N7O14P2], CO2[CO2]
end

# ─── _catalytic_topologies ──────────────────────────────────────────────
@testset "_catalytic_topologies" begin

ter_ter_topos = EnzymeRates.Enumeration._catalytic_topologies(ter_ter_rxn)
uni_bi_topos = EnzymeRates.Enumeration._catalytic_topologies(uni_bi_rxn)

@testset "topology counts" begin
    for (topos, n) in [
        (EnzymeRates.Enumeration._catalytic_topologies(uni_uni_rxn), 1),
        (uni_bi_topos, 3),
        # 9 sequential topologies. A[C]→P[C] and B[N]→Q[N] each leave no
        # covalent residue, so the only ping-pong is degenerate
        # (empty-residue) and is rejected by the admissible-residual rule.
        (EnzymeRates.Enumeration._catalytic_topologies(bi_bi_rxn), 9),
        (EnzymeRates.Enumeration._catalytic_topologies(bi_bi_pp_rxn), 10),
        (ter_ter_topos, 223),
        # 45 = 39 sequential + 6 genuine-residual ping-pong. P[CN] combines
        # A+B, so ping-pong covalent residuals persist on :E; the degenerate
        # empty-residue variants are rejected by the admissible-residual rule.
        (EnzymeRates.Enumeration._catalytic_topologies(ter_bi_rxn), 45),
    ]
        @test length(topos) == n
        @test all(isempty(_testhelper_connectivity_violations(t)) for t in topos)
        # Every topology has exactly one SS step.
        @test all(count(!s.rapid_equilibrium for s in t.steps) == 1 for t in topos)
    end
    @test !any(_testhelper_is_allosteric(_testhelper_topo_mech(uni_bi_rxn, t))
               for t in uni_bi_topos)
end

@testset "a topology writes each release as the binding it reverses" begin
    ER = EnzymeRates
    form(xs...) =
        ER.Enumeration._FormRecord(:E, Symbol[xs...], Symbol[], Symbol[], Symbol[])
    # Uni-uni: the route binds S at E, isomerizes ES to EP and gives P off from EP.
    # The topology holds the forms in the order the route meets them and writes that
    # release as the binding E + P → EP, which takes P up; it lists its bindings first,
    # by their forms in content order, then its steady-state isomerization.
    # The steps index the reactants S and P, 1 and 2.
    none, S, P = Int[], [1], [2]
    @test ER.Enumeration._catalytic_topologies(uni_uni_rxn) ==
          [(; forms = [form(), form(:S), form(:P)],
            steps = [ER.Mechanisms.Step(1, 3, P, none, true, 0),
                     ER.Mechanisms.Step(1, 2, S, none, true, 0),
                     ER.Mechanisms.Step(2, 3, none, none, false, 0)])]
end

@testset "isomerization patterns come in content order" begin
    # Ter-bi's ping-pongs run their first half-reaction on A and D or on B and D. The
    # patterns sort by their isomerizations' forms in content order, so the one with
    # EA_res_plusB_plusD_minusQ comes before the one with EAD: that residual form binds
    # fewer metabolites, though its name sorts after EAD.
    # Each topology's first isomerization in that order is its steady-state step.
    function _testhelper_iso_texts(t)
        m = _testhelper_topo_mech(ter_bi_rxn, t)
        sort([EnzymeRates.Mechanisms.step_text(m.catalytic, k)
              for (k, e) in enumerate(m.catalytic.steps)
              if EnzymeRates.Mechanisms._is_iso(e)])
    end
    @test unique(_testhelper_iso_texts.(
        EnzymeRates.Enumeration._catalytic_topologies(ter_bi_rxn))) ==
          [["EABD <--> EPQ"],
           ["EA_res_plusB_plusD_minusQ <--> EP", "EBD ⇌ EQ_res_plusB_plusD_minusQ"],
           ["EAD <--> EQ_res_plusA_plusD_minusQ", "EB_res_plusA_plusD_minusQ ⇌ EP"]]
end

@testset "admissible-residual ping-pong" begin
    # The admissible-residual rule rejects degenerate empty-residue
    # ping-pong (which would return the enzyme to apo E mid-cycle,
    # splitting the reaction into disconnected half-cycles). A genuine
    # ping-pong intermediate carries a non-empty covalent residual,
    # always on conformation :E (never a separate conformation). For
    # ter-ter, residues form by combining substrates (e.g. bind A+B,
    # release P[C] leaving an N residue), so ping-pong topologies survive.
    topos = ter_ter_topos
    # Every enzyme form lives on conformation :E.
    @test all(f.label === :E for t in topos for f in t.forms)
    # Surviving ping-pong topologies each carry a genuine (non-empty)
    # covalent intermediate — no empty-residue ping-pong remains.
    pingpong = filter(t -> count(EnzymeRates.Enumeration._is_isomerization, t.steps) >= 2,
                      topos)
    @test !isempty(pingpong)
    @test all(any(_testhelper_has_residual, t.forms) for t in pingpong)
end

@testset "isomerization constraints" begin
    topos = ter_ter_topos
    sub_names_set = Set([:A, :B, :D])

    # C5: at most max(n_subs, n_prods) = 3 metabolites bound on any form.
    @test all(length(_testhelper_bound(f)) <= 3 for t in topos for f in t.forms)

    # C7: every iso source must contain at
    # least one substrate. Use bound list directly (name-parsing is
    # ambiguous with the concat form naming convention).
    @test all(any(b -> b ∈ sub_names_set,
                  _testhelper_bound(_testhelper_iso_orient(t, s, sub_names_set)[1]))
              for t in topos for s in t.steps
              if EnzymeRates.Enumeration._is_isomerization(s))

    # C8: an iso's product-side (destination) form is built with only
    # products bound, never substrates.
    @test all(b ∉ sub_names_set
              for t in topos for s in t.steps
              if EnzymeRates.Enumeration._is_isomerization(s)
              for b in _testhelper_bound(_testhelper_iso_orient(t, s, sub_names_set)[2]))
end

_testhelper_bound_names(f) = Set(_testhelper_bound(f))
# The record of an enzyme form binding exactly the metabolites `names`, with or without a
# covalent residual.
_testhelper_form(names, residual) = f ->
    _testhelper_bound_names(f) == Set(names) && _testhelper_has_residual(f) == residual
# Whether the written graph `spec` holds an isomerization with one end satisfying `p` and
# the other `q`, whichever way the step is oriented.
_testhelper_iso_between(spec, p, q) = any(spec.steps) do s
    EnzymeRates.Enumeration._is_isomerization(s) || return false
    f, t = spec.forms[s.from], spec.forms[s.to]
    (p(f) && q(t)) || (p(t) && q(f))
end

@testset "pyruvate carboxylase mechanism" begin
    topos = EnzymeRates.Enumeration._catalytic_topologies(
        pyruvate_carboxylase_rxn)
    @test all(isempty(_testhelper_connectivity_violations(t)) for t in topos)

    # Known mechanism: ATP+HCO3 → ADP+Pi leaving a CO2 covalent
    # residual on :E, then Pyr+CO2 → OAA. The carboxylation iso converts
    # the {ATP,HCO3}-bound form into a residual-bearing form; the
    # carboxyl-transfer iso converts a residual-bearing Pyr form into the
    # bare EOAA.
    @test any(topos) do spec
        _testhelper_iso_between(spec, _testhelper_form([:ATP, :HCO3], false),
                                _testhelper_has_residual) &&
        _testhelper_iso_between(spec, _testhelper_form([:OAA], false),
            t -> :Pyr in _testhelper_bound_names(t) && _testhelper_has_residual(t))
    end

    # 312 = 169 seq + 143 pp, classified by isomerization count: sequential topologies
    # have one isomerization, ping-pong ≥2. Every topology (seq or pp) has exactly one SS
    # step — for ping-pong only one of the isomerizations is steady-state, the rest are
    # rapid-equilibrium.
    @test length(topos) == 312
    seq_count = count(t -> count(EnzymeRates.Enumeration._is_isomerization, t.steps) == 1,
                      topos)
    pp_count = length(topos) - seq_count
    @test seq_count == 169
    @test pp_count == 143
end

@testset "pyruvate dehydrogenase mechanism" begin
    topos = EnzymeRates.Enumeration._catalytic_topologies(
        pyruvate_dehydrogenase_rxn)
    @test all(isempty(_testhelper_connectivity_violations(t)) for t in topos)

    # Known mechanism, with covalent residuals on :E:
    # Pyr→CO2 (leaves an acetyl residual),
    # CoA+acetyl→AcCoA (leaves a hydride residual),
    # NAD+hydride→NADH (residual cancels → bare ENADH).
    @test any(topos) do spec
        _testhelper_iso_between(spec, _testhelper_form([:Pyr], false),
                                _testhelper_form([:CO2], true)) &&
        _testhelper_iso_between(spec, _testhelper_form([:CoA], true),
                                _testhelper_form([:AcCoA], true)) &&
        _testhelper_iso_between(spec, _testhelper_form([:NAD], true),
                                _testhelper_form([:NADH], false))
    end

    # 334 = 169 seq + 165 pp, classified by isomerization count: sequential topologies
    # have one isomerization, ping-pong ≥2. Every topology (seq or pp) has exactly one SS
    # step — for ping-pong only one of the isomerizations is steady-state, the rest are
    # rapid-equilibrium.
    @test length(topos) == 334
    seq_count = count(t -> count(EnzymeRates.Enumeration._is_isomerization, t.steps) == 1,
                      topos)
    pp_count = length(topos) - seq_count
    @test seq_count == 169
    @test pp_count == 165
end

@testset "quad-quad: C6 forces ping-pong" begin
    # Quad-quad reaction: 4 subs, 4 prods
    # With C6 (isomerization ≤ 3×3), a 4→4 sequential isomerization is blocked
    # All topologies must use ping-pong (at least 2 isomerizations)
    quad_rxn = @enzyme_reaction begin
        substrates: A[C], B[N], D[X], F[Y]
        products: P[C], Q[N], R[X], S[Y]
    end
    topos = EnzymeRates.Enumeration._catalytic_topologies(quad_rxn)
    @test all(isempty(_testhelper_connectivity_violations(t)) for t in topos)
    @test length(topos) > 0
    # Every topology must have ≥ 2 isomerizations (no 4→4)
    @test all(count(EnzymeRates.Enumeration._is_isomerization, t.steps) >= 2 for t in topos)
end

@testset "no admissible catalytic cycle throws" begin
    # Uni-quad: one isomerization would have to give off all four products (C6), and
    # one that gives off fewer leaves a covalent residue after the last substrate has
    # bound.
    uni_quad_rxn = @enzyme_reaction begin
        substrates: S[CNOX]
        products: P[C], Q[N], R[O], T[X]
    end
    @test_throws(ErrorException(
        "no catalytic cycle for S ⇌ P + Q + R + T: every route needs an isomerization " *
        "converting more than three substrates, or more than three products counting a " *
        "covalent residue as one"), _testhelper_mechanisms(
            EnzymeRates.Enumeration.init_mechanisms(uni_quad_rxn)))
end

end

# ─── _iso_versions ──────────────────────────────────────────────────────
@testset "_iso_versions" begin
    EN = EnzymeRates.Enumeration
    # Ordered bi-bi, A then B, P released before Q: one chemistry step, one version.
    topos = EN._catalytic_topologies(bi_bi_rxn)
    ordered = only(t for t in topos if _testhelper_step_texts(bi_bi_rxn, t) ==
        Set(["E + A ⇌ EA", "EA + B ⇌ EAB", "EAB <--> EPQ", "EQ + P ⇌ EPQ", "E + Q ⇌ EQ"]))
    @test [_testhelper_step_texts(bi_bi_rxn, v) for v in EN._iso_versions([ordered])] ==
          [Set(["E + A ⇌ EA", "EA + B ⇌ EAB", "EAB <--> EprimePQ", "EprimeQ + P ⇌ EprimePQ",
                "Eprime + Q ⇌ EprimeQ", "Eprime <--> E"])]
    # A then B, P and Q released in either order: both release routes move onto Eprime
    # and meet at the one bare form Eprime.
    random_release = only(t for t in topos if _testhelper_step_texts(bi_bi_rxn, t) ==
        Set(["E + A ⇌ EA", "EA + B ⇌ EAB", "EAB <--> EPQ", "EQ + P ⇌ EPQ", "EP + Q ⇌ EPQ",
             "E + Q ⇌ EQ", "E + P ⇌ EP"]))
    @test [_testhelper_step_texts(bi_bi_rxn, v)
           for v in EN._iso_versions([random_release])] ==
          [Set(["E + A ⇌ EA", "EA + B ⇌ EAB", "EAB <--> EprimePQ", "EprimeQ + P ⇌ EprimePQ",
                "EprimeP + Q ⇌ EprimePQ", "Eprime + Q ⇌ EprimeQ", "Eprime + P ⇌ EprimeP",
                "Eprime <--> E"])]

    # The bi-bi ping-pong: two chemistry steps, so a version with the iso step at the
    # covalent form after the first half-reaction, one with it at E, and one with both.
    pingpong = only(t for t in EN._catalytic_topologies(bi_bi_pp_rxn)
                    if count(EN._is_isomerization, t.steps) == 2)
    @test [_testhelper_step_texts(bi_bi_pp_rxn, v) for v in EN._iso_versions([pingpong])] ==
          [Set(["E + A ⇌ EA",
                "EA <--> EprimeP_res_plusA_minusP",
                "Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP",
                "Eprime_res_plusA_minusP <--> E_res_plusA_minusP",
                "E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP",
                "EB_res_plusA_minusP ⇌ EQ",
                "E + Q ⇌ EQ"]),
           Set(["E + A ⇌ EA",
                "EA <--> EP_res_plusA_minusP",
                "E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP",
                "E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP",
                "EB_res_plusA_minusP ⇌ EprimeQ",
                "Eprime + Q ⇌ EprimeQ",
                "Eprime <--> E"]),
           Set(["E + A ⇌ EA",
                "EA <--> EprimeP_res_plusA_minusP",
                "Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP",
                "Eprime_res_plusA_minusP <--> E_res_plusA_minusP",
                "E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP",
                "EB_res_plusA_minusP ⇌ EprimeQ",
                "Eprime + Q ⇌ EprimeQ",
                "Eprime <--> E"])]

    # Aggregate checks over every topology of a reaction of three half-reactions.
    three_halves = @enzyme_reaction begin
        substrates: A[XGH], B[Y], C[Z]
        products: P[X], Q[YG], R[ZH]
    end
    t3 = EN._catalytic_topologies(three_halves)
    @test length(t3) == 234
    versions = EN._iso_versions(t3)
    @test length(versions) == 372    # 169 + 63 × 3 + 2 × 7
    @test length(EN._iso_versions(EN._catalytic_topologies(uni_uni_rxn))) == 1
    # Each version keeps its topology's flags and adds steady-state iso steps only.
    @test all(count(!s.rapid_equilibrium for s in v.steps) ==
              1 + count(s -> EN._is_iso_step(v.forms, s), v.steps)
              for v in versions)
    @test all(s.kinetic_group == 0 for v in versions for s in v.steps)
end

# ─── _competition_patterns ──────────────────────────────────────────────
@testset "_competition_patterns" begin
# Uni-uni: 1×1, only 1 pattern (single edge)
pats_11 = EnzymeRates.Enumeration._competition_patterns(
    Set([:S]), Set([:P]))
@test length(pats_11) == 1
@test pats_11[1] == Set([(:S, :P)])

# Uni-bi: 1×2, S competes with both P and Q
pats_12 = EnzymeRates.Enumeration._competition_patterns(
    Set([:S]), Set([:P, :Q]))
@test length(pats_12) == 1
@test pats_12[1] == Set([(:S, :P), (:S, :Q)])

# Bi-uni: symmetric
pats_21 = EnzymeRates.Enumeration._competition_patterns(
    Set([:A, :B]), Set([:P]))
@test length(pats_21) == 1
@test pats_21[1] == Set([(:A, :P), (:B, :P)])

# Invalid: {A↔P, B↔P} leaves Q uncovered
@test Set([(:A, :P), (:B, :P)]) ∉ EnzymeRates.Enumeration._competition_patterns(
    Set([:A, :B]), Set([:P, :Q]))

# Every pattern covers all vertices
_testhelper_covers(pat, S, P) = all(any(p -> (s, p) in pat, P) for s in S) &&
                                all(any(s -> (s, p) in pat, S) for p in P)
for (S, P, n) in [
    ([:A, :B], [:P, :Q], 7),              # bi-bi
    ([:A, :B, :C], [:P, :Q, :R], 265),    # ter-ter
    # 2 substrates × 3 products. Bipartite-cover count on K(2,3)
    # by inclusion-exclusion = 25; by symmetry 3 × 2 is also 25.
    ([:A, :B], [:P, :Q, :R], 25),
    ([:A, :B, :D], [:P, :Q], 25),
]
    pats = EnzymeRates.Enumeration._competition_patterns(Set(S), Set(P))
    @test length(pats) == n
    @test all(pat -> _testhelper_covers(pat, S, P), pats)
end
end

# ─── _expand_substrate_product_dead_ends ────────────────────────────────
@testset "_expand_substrate_product_dead_ends" begin
@testset "_expand_substrate_product_dead_ends" begin

@testset "Uni-Uni: no dead-end forms" begin
    # 3 forms: E, E_S[C], E_P[C]. E_S has all subs,
    # E_P has all prods. No mixed dead-end possible.
    # → 0 dead-end forms, 1 variant (bare topology)
    m = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + P ⇌ EP
            E + S ⇌ ES
            ES <--> EP
        end
    end
    topo = _testhelper_flat_topo(m)
    result =
        EnzymeRates.Enumeration._expand_substrate_product_dead_ends(
            [topo],uni_uni_rxn)
    @test all(isempty(_testhelper_connectivity_violations(seed)) for seed in result)
    @test length(result) == 1
end

@testset "Bi-Bi random: 4 dead-end forms" begin
    # 7 forms: E, E_A, E_B, E_A_B, E_P, E_Q, E_P_Q
    # Eligible dead-end forms (mixed sub+prod binding):
    #   E_A: +P→E_A_P(mixed✓), +Q→E_A_Q(mixed✓)
    #   E_B: +P→E_B_P(mixed✓), +Q→E_B_Q(mixed✓)
    #   E_P: +A→E_A_P(same), +B→E_B_P(same)
    #   E_Q: +A→E_A_Q(same), +B→E_B_Q(same)
    # 4 unique mixed-substrate-product forms across competition patterns.
    # Competition patterns for bi-bi (2 subs × 2 prods): 7 patterns
    # (the count from _competition_patterns(2, 2)). Each pattern produces
    # a distinct dead-end-form set:
    #   {A↔P, B↔Q}: forbids E_A_P, E_B_Q → emits {E_A_Q, E_B_P}
    #   {A↔Q, B↔P}: forbids E_A_Q, E_B_P → emits {E_A_P, E_B_Q}
    #   ... (one set per pattern, all distinct)
    #   {A↔P, A↔Q, B↔P, B↔Q}: forbids all → emits {} (bare topology)
    # All 7 sets are distinct → 7 variants after dedup.
    m = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            EB + A ⇌ EAB
            E + B ⇌ EB
            EA + B ⇌ EAB
            E + P ⇌ EP
            EP + Q ⇌ EPQ
            E + Q ⇌ EQ
            EQ + P ⇌ EPQ
            EAB <--> EPQ
        end
    end
    topo = _testhelper_flat_topo(m)
    result =
        EnzymeRates.Enumeration._expand_substrate_product_dead_ends(
            [topo],bi_bi_rxn)
    @test all(isempty(_testhelper_connectivity_violations(seed)) for seed in result)
    # 4 unique dead-end forms, 7 competition patterns,
    # all 7 produce distinct dead-end sets → 7 variants
    @test length(result) == 7

    # Each variant adds exactly the dead-end forms whose (substrate, product)
    # pair its competition pattern leaves unforbidden.
    seed_forms = _testhelper_form_names(bi_bi_rxn, topo)
    @test Set(setdiff(_testhelper_form_names(bi_bi_rxn, r), seed_forms)
              for r in result) == Set([
        Set([:EAQ, :EBP]),     # forbids A↔P, B↔Q
        Set([:EAP, :EBQ]),     # forbids A↔Q, B↔P
        Set([:EBQ]),           # forbids all but B↔Q
        Set([:EBP]),           # forbids all but B↔P
        Set([:EAQ]),           # forbids all but A↔Q
        Set([:EAP]),           # forbids all but A↔P
        Set{Symbol}(),         # forbids all four pairs
    ])
end

@testset "Uni-Bi ordered: no dead-end forms" begin
    # 4 forms: E, E_S, E_P_Q, E_Q
    # E+P→E_P: single-product → rejected (need mixed)
    # E_Q+S→E_S_Q: has all subs → rejected
    # → 0 dead-end forms, 1 variant
    m = @enzyme_mechanism begin
        substrates: S
        products: P, Q
        steps: begin
            E + Q ⇌ EQ
            EQ + P ⇌ EPQ
            E + S ⇌ ES
            ES <--> EPQ
        end
    end
    topo = _testhelper_flat_topo(m)
    result =
        EnzymeRates.Enumeration._expand_substrate_product_dead_ends(
            [topo],uni_bi_rxn)
    @test all(isempty(_testhelper_connectivity_violations(seed)) for seed in result)
    @test length(result) == 1
end

@testset "Bi-Bi Ping-Pong: 6 dead-end forms → 7 variants" begin
    # The ping-pong topology: A binds E, P leaves the covalent form E_res_plusA_minusP,
    # B binds it and Q leaves E. Every form is on the one conformation E, which binds all
    # four metabolites, so each of them extends a form. 6 dead-end forms, each binding
    # one substrate and one product: EAP, EAQ and EBQ without the residual, and
    # EAP_res_plusA_minusP, EBP_res_plusA_minusP and EBQ_res_plusA_minusP with it. 7
    # competition patterns; every (substrate, product) pair names at least one dead-end
    # form, so each pattern yields a distinct dead-end-form set after dedup → 7 variants.
    m = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            E + Q ⇌ EQ
        end
    end
    topo = _testhelper_flat_topo(m)
    result =
        EnzymeRates.Enumeration._expand_substrate_product_dead_ends(
            [topo],bi_bi_pp_rxn)
    @test all(isempty(_testhelper_connectivity_violations(seed)) for seed in result)
    @test length(result) == 7

    # Each variant adds exactly the dead-end forms whose (substrate, product)
    # pair its competition pattern leaves unforbidden.
    seed_forms = _testhelper_form_names(bi_bi_pp_rxn, topo)
    @test Set(setdiff(_testhelper_form_names(bi_bi_pp_rxn, r), seed_forms)
              for r in result) == Set([
        Set([:EAQ, :EBP_res_plusA_minusP]),          # forbids A↔P, B↔Q
        Set([:EAP, :EBQ, :EAP_res_plusA_minusP,
             :EBQ_res_plusA_minusP]),                 # forbids A↔Q, B↔P
        Set([:EBQ, :EBQ_res_plusA_minusP]),          # forbids all but B↔Q
        Set([:EBP_res_plusA_minusP]),                # forbids all but B↔P
        Set([:EAQ]),                                 # forbids all but A↔Q
        Set([:EAP, :EAP_res_plusA_minusP]),          # forbids all but A↔P
        Set{Symbol}(),                               # forbids all four pairs
    ])

    # Some dead-end forms carry the covalent residual of the form they extend.
    residual_forms = Set{Symbol}()
    for r in result
        new_forms = setdiff(_testhelper_form_names(bi_bi_pp_rxn, r), seed_forms)
        for f in new_forms
            endswith(string(f), "_res_plusA_minusP") && push!(residual_forms, f)
        end
    end
    @test !isempty(residual_forms)
end

@testset "_expand_substrate_product_dead_ends on an iso version" begin
    # A metabolite extends a form only on a conformation (the form's label) where some step
    # of the cycle takes it up or gives it off. The iso version of the ordered bi-bi
    # topology binds A and B on E forms and P and Q on Eprime forms. One more metabolite
    # gives a form with a substrate and a product, and neither every substrate nor every
    # product, only on EA (+P, +Q) and on EprimeQ (+A, +B), and none of the four binds
    # there. So no dead-end form exists, and the seven competition patterns all keep the
    # topology alone.
    m = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    topo = _testhelper_flat_topo(m)
    result = EnzymeRates.Enumeration._expand_substrate_product_dead_ends([topo], bi_bi_rxn)
    cycle = [:E, :EA, :EAB, :EprimePQ, :EprimeQ, :Eprime]
    topo_steps = ["E + A ⇌ EA", "EA + B ⇌ EAB", "EAB <--> EprimePQ",
                  "EprimeQ + P ⇌ EprimePQ", "Eprime + Q ⇌ EprimeQ", "Eprime <--> E"]
    @test length(result) == 1
    @test _testhelper_form_names(bi_bi_rxn, only(result)) == Set(cycle)
    @test _testhelper_step_texts(bi_bi_rxn, only(result)) == Set(topo_steps)

    # The iso version of the ping-pong bi-bi topology with its iso step at the covalent
    # form. Its E forms bind A, B and Q; its Eprime forms bind P alone. One more metabolite
    # gives a form with a substrate and a product, and neither every substrate nor every
    # product, on EA (+P, +Q), EprimeP_res_plusA_minusP (+A, +B), EB_res_plusA_minusP
    # (+P, +Q) and EQ (+A, +B). On the E forms Q, A and B bind and P does not; on the
    # Eprime form neither A nor B binds. Three dead-end forms follow: EAQ (from EA and from
    # EQ), EBQ and EBQ_res_plusA_minusP. The seven competition patterns keep three
    # distinct sets of them:
    #   {A↔P, B↔Q} and {A↔P, B↔P, B↔Q}: EAQ
    #   {A↔Q, B↔P} and {A↔P, A↔Q, B↔P}: EBQ, EBQ_res_plusA_minusP
    #   {A↔P, A↔Q, B↔Q}, {A↔Q, B↔P, B↔Q} and all four: none
    # Each binding into a dead-end form stays within the form's conformation and residual.
    pp = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            E + Q ⇌ EQ
        end
    end
    pp_result = EnzymeRates.Enumeration._expand_substrate_product_dead_ends(
        [_testhelper_flat_topo(pp)], bi_bi_pp_rxn)
    pp_cycle = [:E, :EA, :EprimeP_res_plusA_minusP, :Eprime_res_plusA_minusP,
                :E_res_plusA_minusP, :EB_res_plusA_minusP, :EQ]
    pp_steps = ["E + A ⇌ EA", "EA <--> EprimeP_res_plusA_minusP",
                "Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP",
                "Eprime_res_plusA_minusP <--> E_res_plusA_minusP",
                "E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP", "EB_res_plusA_minusP ⇌ EQ",
                "E + Q ⇌ EQ"]
    @test length(pp_result) == 3
    @test Set(_testhelper_form_names(bi_bi_pp_rxn, r) for r in pp_result) ==
          Set([Set(pp_cycle), Set([pp_cycle; :EAQ]),
               Set([pp_cycle; :EBQ; :EBQ_res_plusA_minusP])])
    @test Set(_testhelper_step_texts(bi_bi_pp_rxn, r) for r in pp_result) ==
          Set([Set(pp_steps), Set([pp_steps; "EA + Q ⇌ EAQ"; "EQ + A ⇌ EAQ"]),
               Set([pp_steps; "EQ + B ⇌ EBQ";
                    "EB_res_plusA_minusP + Q ⇌ EBQ_res_plusA_minusP"])])
end

@testset "Ter-ter per-topology (OOM on full init)" begin
    # Test that competition filtering works
    # on representative ter-ter topologies.
    topos = EnzymeRates.Enumeration._catalytic_topologies(
        ter_ter_rxn)
    @test length(topos) == 223
    # Test first (random, most forms) and last topology
    for topo in [topos[1], topos[end]]
        result =
            EnzymeRates.Enumeration._expand_substrate_product_dead_ends(
                [topo], ter_ter_rxn)
        @test all(isempty(_testhelper_connectivity_violations(seed)) for seed in result)
        # Competition patterns reduce 2^27 to
        # ≤265 variants per topology
        @test length(result) > 0
        @test length(result) <= 265
    end
end

@testset "Ter-ter random: 27 dead-end forms, 12 on the diagonal pattern" begin
    # The random ter-ter topology (the one with most forms) has 27 dead-end forms.
    # The diagonal competition pattern {A↔P, B↔Q, D↔R} keeps 12 of them:
    #   1S+1P: 6 (the diagonal pairs A-P, B-Q, D-R are forbidden)
    #   2S+1P: 3 (EABR, EADQ, EBDP)
    #   1S+2P: 3 (EAQR, EBPR, EDPQ)
    topos = EnzymeRates.Enumeration._catalytic_topologies(ter_ter_rxn)
    _, idx = findmax(length(_testhelper_form_names(ter_ter_rxn, t)) for t in topos)
    result = EnzymeRates.Enumeration._expand_substrate_product_dead_ends([topos[idx]],
                                                                         ter_ter_rxn)
    added = [setdiff(_testhelper_form_names(ter_ter_rxn, seed),
                     _testhelper_form_names(ter_ter_rxn, topos[idx]))
             for seed in result]
    @test length(union(added...)) == 27
    @test Set([:EAQ, :EAR, :EBP, :EBR, :EDP, :EDQ, :EABR, :EADQ, :EBDP, :EAQR, :EBPR,
               :EDPQ]) in added
end

end

@testset "shared_catalytic_site prunes catalytic-site co-occupancy" begin
rxn = @enzyme_reaction begin
    substrates: A[C], B[C]
    products:   P[C], Q[C]
    shared_catalytic_site: (A, P)
end
# Whether the form whose record is `f` holds both A and P as reactants, not as modifier
# copies.
_testhelper_binds_both(f) = :A in f.productive && :P in f.productive
@test !any(_testhelper_binds_both(f)
           for m in _testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(rxn))
           for f in _testhelper_candidate(m).forms)
end

@testset "shared_catalytic_site strictly reduces mechanism count" begin
base = @enzyme_reaction begin
    substrates: A[C], B[C]
    products:   P[C], Q[C]
end
constrained = @enzyme_reaction begin
    substrates: A[C], B[C]
    products:   P[C], Q[C]
    shared_catalytic_site: (A, P)
end
n_base = length(
    unique!(collect(_testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(base)))))
n_con  = length(unique!(
    collect(_testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(constrained)))))
@test n_con < n_base
end
end

# ─── init_mechanisms ───────────────────────────────────────────────────
@testset "init_mechanisms" begin

# The init mechanisms of uni_uni_rxn, uni_bi_rxn, bi_bi_rxn and bi_bi_pp_rxn.
uu, ub, bb, pp = (_testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(rxn))
                  for rxn in [uni_uni_rxn, uni_bi_rxn, bi_bi_rxn, bi_bi_pp_rxn])

@testset "init mechanisms are connected, with one SS step per seed" begin
    # Uni-uni topology: 1 catalytic topology × 1 dead-end variant
    # (none possible — see test_expand_substrate_product_dead_ends
    # uni-uni case) gives one seed. The seed of its iso version holds one step in
    # every kinetic group and is left out, and that seed's two merged variants stay.
    # Hence init produces exactly 3 mechanisms.
    @test length(uu) == 3
    # A seed holds its chemistry as an isomerization, and exactly one step,
    # a chemistry isomerization, is SS by construction, besides its iso steps, which are
    # SS too. Subsequent RE→SS expansions add more SS steps. The merged and
    # Theorell–Chance variants that follow the seeds hold no chemistry isomerization. An
    # ordinary one has two or three SS groups. An iso one has one SS group per iso step
    # and one or two more: its steady-state iso steps already stop every turnover cycle at
    # rapid equilibrium.
    for specs in (uu, ub, bb, pp)
        @test all(isempty(_testhelper_connectivity_violations(m)) for m in specs)
        for s in specs
            c = _testhelper_candidate(s)
            n = _testhelper_iso_steps(c)
            if _testhelper_holds_chemistry(c)
                @test count(e -> !e.rapid_equilibrium, s.catalytic.steps) == 1 + n
            else
                @test count(fs -> !first(fs), _testhelper_group_flags(s)) - n in
                      (n == 0 ? (2, 3) : (1, 2))
            end
        end
    end
end

@testset "_seed_groups labels one metabolite's bindings at one flag as one group" begin
    ER = EnzymeRates
    # A step from form `f` to form `t` of E, EA, EB, EAB, EPQ, EP and EQ,
    # numbered 1 to 7, taking up `xs`.
    # The metabolites A and B are 1 and 2.
    index = Dict(:A => 1, :B => 2)
    step(f, t, xs, r) = ER.Mechanisms.Step(f, t, Int[index[x] for x in xs], Int[], r, 0)
    # The A bindings at rapid equilibrium share label 1; B's rapid-equilibrium and
    # steady-state bindings take labels 2 and 3; each isomerization has a label of its
    # own though both take up and give off nothing. Labels run in order of first use.
    steps = [step(1, 2, [:A], true), step(1, 3, [:B], true), step(3, 4, [:A], true),
             step(2, 4, [:B], false), step(4, 5, [], false), step(6, 7, [], false)]
    @test ER.Enumeration._seed_groups(steps) == [1, 2, 1, 3, 4, 5]
end

@testset "Same-metabolite RE bindings share kinetic_group" begin
    # _seed_groups collapses all RE binding steps for
    # the same metabolite into one kinetic group (one shared K).
    # For bi-bi, metabolites like :B appear in multiple binding steps
    # (e.g. E+B⇌E_B and E_A+B⇌E_A_B) — these must share one kinetic_group.
    @test !isempty(bb)
    n_assertions_fired = 0
    for spec in bb
        # Map each metabolite to the kinetic-group index (inner-vector
        # position) of every RE binding step that binds it. Same-group
        # sharing is structural: same inner vector == same kinetic group.
        by_metabolite = Dict{Symbol, Vector{Int}}()
        for step in _testhelper_graph(spec).steps
            step.rapid_equilibrium && _testhelper_is_binding(step) || continue
            push!(get!(by_metabolite, only(step.consumed), Int[]), step.group)
        end
        for (_met, gis) in by_metabolite
            length(gis) >= 2 || continue
            @test length(Set(gis)) == 1
            n_assertions_fired += 1
        end
    end
    @test n_assertions_fired >= 1   # at least one multi-binding case existed
end

@testset "init_mechanisms: the seeds, then their merged and Theorell–Chance variants" begin
    ER = EnzymeRates
    function _testhelper_kind(m)
        tc = any(_testhelper_is_tc, m.catalytic.steps)
        c = _testhelper_candidate(m)
        fused = any(e -> _testhelper_is_fused(c, e), m.catalytic.steps)
        (tc ? (fused ? :half_tc : :tc) : :merged,
         count(fs -> !first(fs), _testhelper_group_flags(m)))
    end
    _testhelper_tally(ms) = Dict(k => count(m -> _testhelper_kind(m) == k, ms)
                                 for k in unique(_testhelper_kind.(ms)))
    # Each iso candidate of `ms` as a seed, a merged or a Theorell–Chance variant, with its
    # number of iso steps, and how many of `ms` are of each.
    function _testhelper_iso_tally(ms)
        kinds = map(filter(_testhelper_iso, ms)) do m
            c = _testhelper_candidate(m)
            (_testhelper_holds_chemistry(c) ? :seed :
             any(_testhelper_is_tc, m.catalytic.steps) ? :tc : :merged,
             _testhelper_iso_steps(c))
        end
        Dict(k => count(==(k), kinds) for k in unique(kinds))
    end
    # Aggregate pins over the whole seed sets. bi_bi_pp_rxn: 62 ordinary seeds (55
    # sequential, 7 ping-pong), then 9 iso seeds, each holding its chemistry
    # isomerization, then 202 ordinary variants and 66 iso variants, none holding one.
    # Ordinary two-group merged: 52 from the 20 ordered/ordered seeds (3 each, less the 8
    # lumping twins), 56 from the 28 ordered/random and random/ordered seeds (2 each), 14
    # from the 7 ping-pong seeds (PP-AQ and PP-BP each). Three-group merged: 28 from the
    # ordered/random and random/ordered seeds (1 each) and 28 from the 7 random/random
    # seeds (4 each). Theorell–Chance: 20, one per ordered/ordered seed. Half
    # Theorell–Chance: 4, both halves of the undecorated ping-pong seed and one half of
    # each of two decorated ones.
    # The iso seeds. A dead-end form needs a metabolite that binds its conformation, and
    # the iso version of a sequential topology binds the substrates on E forms and the
    # products on Eprime forms, so each of the 9 sequential topologies gives one iso seed
    # without a dead-end complex. Of the three versions of the ping-pong topology, the one
    # with its iso step at the covalent form gives 3 seeds (no dead-end complex, EAQ, or
    # EBQ and EBQ_res_plusA_minusP), the one with it at E 3 (none, EBP_res_plusA_minusP,
    # or EAP and EAP_res_plusA_minusP), and the one with both, which binds the substrates
    # on E forms and the products on Eprime forms, 1. `init_mechanisms` leaves out those
    # with one step in every kinetic group: the 4 ordered/ordered seeds and the 3 ping-pong
    # seeds without a dead-end complex. So 5 + 4 seeds with one iso step remain, and none
    # with two. The 7 ordinary ping-pong seeds are degenerate, and so are the 4 iso
    # ping-pong seeds; no variant is. The 66 iso variants: 2 merged ones of each of the 5
    # sequential seeds kept and 2 merged and 1 Theorell–Chance of each of the 4 left out;
    # 8, 4 and 6 of the three ping-pong seeds of each version with one iso step, in the
    # order above; and 8 of the seed with both, 4 merged and 4 Theorell–Chance.
    @test length(pp) == 339 && allunique(pp)
    @test _testhelper_iso.(pp) == [falses(62); trues(9); falses(202); trues(66)]
    @test all(_testhelper_holds_chemistry, pp[1:71]) &&
          !any(_testhelper_holds_chemistry, pp[72:end])
    @test _testhelper_tally(pp[72:273]) == Dict((:merged, 2) => 122, (:merged, 3) => 56,
                                                (:tc, 3) => 20, (:half_tc, 3) => 4)
    @test _testhelper_iso_tally(pp) == Dict((:seed, 1) => 9, (:merged, 1) => 42,
                                            (:tc, 1) => 16, (:merged, 2) => 4,
                                            (:tc, 2) => 4)
    @test count(ER.Enumeration._degenerate, _testhelper_candidate.(pp[1:62])) == 7 &&
          count(ER.Enumeration._degenerate, _testhelper_candidate.(pp[63:71])) == 4 &&
          !any(ER.Enumeration._degenerate, _testhelper_candidate.(pp[72:end]))
    @test all(m -> ER.Enumeration._assert_emission_rules(
        _testhelper_candidate(m)) === nothing, pp)
    # bi_bi_rxn's atoms admit no ping-pong: the 55 sequential seeds, the 5 iso seeds that
    # remain of 9 (the 4 ordered/ordered ones hold one step in every kinetic group and are
    # left out), the 184 ordinary variants and the 22 iso variants: 2 merged ones of each
    # of the 5 seeds kept and 2 merged and 1 Theorell–Chance of each of the 4 left out.
    @test length(bb) == 266 && allunique(bb)
    @test _testhelper_iso.(bb) == [falses(55); trues(5); falses(184); trues(22)]
    @test all(_testhelper_holds_chemistry, bb[1:60]) &&
          !any(_testhelper_holds_chemistry, bb[61:end])
    @test _testhelper_tally(bb[61:244]) ==
          Dict((:merged, 2) => 108, (:merged, 3) => 56, (:tc, 3) => 20)
    @test _testhelper_iso_tally(bb) ==
          Dict((:seed, 1) => 5, (:merged, 1) => 18, (:tc, 1) => 4)
    @test !any(ER.Enumeration._degenerate, _testhelper_candidate.(bb))
    # The uni-uni reaction: its seed, then the two merged variants of its iso version.
    @test allunique(uu) && _testhelper_iso.(uu) == [false, true, true]
    @test _testhelper_iso_tally(uu) == Dict((:merged, 1) => 2)
end

@testset "init_mechanisms: the ordinary candidates in their order" begin
    # Aggregate pin over three whole starting sets: without its iso candidates
    # `init_mechanisms` gives the seeds of the catalytic topologies alone and their
    # variants, in their order (`_testhelper_ordinary_init`).
    for (ms, rxn) in ((uu, uni_uni_rxn), (bb, bi_bi_rxn), (pp, bi_bi_pp_rxn))
        @test filter(!_testhelper_iso, ms) ==
              _testhelper_mechanisms(_testhelper_ordinary_init(rxn))
    end
end

@testset "init_mechanisms: uni-uni iso candidates" begin
    ER = EnzymeRates.Enumeration
    # The iso version of the uni-uni topology. Its seed holds one step in every kinetic
    # group, so it fits a constant the data cannot determine and `init_mechanisms` leaves
    # it out. Its merged base holds S (E + S → EprimeP), P (Eprime + P ⇌ EprimeP) and the
    # iso step, steady state, which stops the turnover cycle: C fails exactly when S and P,
    # the exits of the merged complex EprimeP, both stay RE, so {S} and {P} are the
    # variants. {S, P} passes too, but a variant flips an inclusion-minimal set of groups
    # (`_minimal_flips`), and {S, P} holds {S}. Its Theorell–Chance base holds
    # E + S → Eprime + P, whose variant joins E and Eprime, the two forms of the iso step:
    # it gives the rate equation of the ordinary seed, and `init_mechanisms` leaves it out.
    seed = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S ⇌ ES
            ES <--> EprimeP
            Eprime + P ⇌ EprimeP
            Eprime <--> E
        end
    end
    s_slow = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S <--> EprimeP
            Eprime + P ⇌ EprimeP
            Eprime <--> E
        end
    end
    p_slow = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S ⇌ EprimeP
            Eprime + P <--> EprimeP
            Eprime <--> E
        end
    end
    tc = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S <--> Eprime + P
            Eprime <--> E
        end
    end
    iso = filter(_testhelper_iso, uu)
    @test length(iso) == 2
    @test Set(iso) == Set([s_slow, p_slow])
    variants = _testhelper_move(ER._seed_variants, seed, uni_uni_rxn)
    @test length(variants) == 3
    @test Set(variants) == Set([s_slow, p_slow, tc])
    @test seed ∉ uu && tc ∉ uu
    # The left-out variant gives the ordinary seed's rate equation. By mass action its rate
    # is (k1·k2·S − km1·km2·P) / (k2 + km2 + k1·S + km1·P), with k1 and km1 the constants
    # of E + S <--> Eprime + P and k2 and km2 those of Eprime <--> E: reversible
    # Michaelis–Menten with kcat = k2, K_S = (k2 + km2)/k1 and K_P = (k2 + km2)/km1. So the
    # seed's law with those constants gives the variant's rates; km2 follows from the
    # Haldane relation k1·k2 = km1·km2·Keq.
    @test _testhelper_fitted(tc) == _testhelper_fitted(_testhelper_uni_seed) == 3
    rate_tc = compile_rate_equation(tc)
    rate_seed = compile_rate_equation(_testhelper_uni_seed)
    rng = Random.MersenneTwister(938)
    for _ in 1:20
        k1, km1, k2, Keq, S, P = exp.(2 .* randn(rng, 6))
        km2 = k1 * k2 / (km1 * Keq)
        p_tc = (k_E_S_to_Eprime_P = k1, k_Eprime_P_to_E_S = km1, k_Eprime_to_E = k2)
        p_seed = (K_ES_to_E_S = (k2 + km2) / k1, K_EP_to_E_P = (k2 + km2) / km1,
                  k_ES_to_EP = k2)
        by_hand = (k1 * k2 * S - km1 * km2 * P) / (k2 + km2 + k1 * S + km1 * P)
        @test rate_tc((; S, P), p_tc, Keq) ≈ by_hand
        @test rate_seed((; S, P), p_seed, Keq) ≈ by_hand
    end
end

@testset "init_mechanisms leaves out an iso seed with one step in every kinetic group" begin
    ER = EnzymeRates.Enumeration
    # The iso ordered bi-bi seed, which has no dead-end complex, since A and B bind only E
    # forms and P and Q only Eprime forms: each metabolite binds once, so each kinetic
    # group holds one step. It fits 7 constants and the data determine 6.
    # `init_mechanisms` leaves it out and keeps its variants (`_seed_variants`), its two
    # merged variants and its Theorell–Chance variant.
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    b = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B <--> EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    p = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EprimePQ
            EprimeQ + P <--> EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    tc = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B <--> EprimeQ + P
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    @test (_testhelper_fitted(seed), _testhelper_identifiable_rank(seed)) == (7, 6)
    @test seed ∉ bb
    @test b ∈ bb && p ∈ bb && tc ∈ bb
end

@testset "init_mechanisms: iso candidates keep the reaction's rules" begin
    ER = EnzymeRates.Enumeration
    # A declared shared catalytic site keeps A and P off one form of an iso candidate too.
    shared = @enzyme_reaction begin
        substrates: A[CX], B[N]
        products: P[C], Q[NX]
        shared_catalytic_site: (A, P)
    end
    iso_shared = filter(_testhelper_iso, ER.init_mechanisms(shared))
    @test !isempty(iso_shared)
    @test !any(:A in f.productive && :P in f.productive
               for c in iso_shared for f in c.forms)
    # The iso candidates of a reaction with one substrate or one product are connected
    # and conserve atoms. Aggregate check over the two starting sets.
    bi_uni_rxn = @enzyme_reaction begin
        substrates: A[C], B[N]
        products: P[CN]
    end
    for (rxn, n) in ((uni_bi_rxn, 9), (bi_uni_rxn, 9))
        iso = filter(_testhelper_iso, ER.init_mechanisms(rxn))
        @test length(iso) == n
        @test all(c -> isempty(_testhelper_connectivity_violations(c.mechanism)), iso)
        @test all(c -> ER._assert_atom_conserving(c, rxn) === nothing, iso)
    end
    # The enumerator's record of each form of an iso candidate is the one its name reads.
    @test all(c -> _testhelper_candidate(c.mechanism).forms == c.forms,
              filter(_testhelper_iso, ER.init_mechanisms(bi_bi_pp_rxn)))
end

@testset "init_mechanisms on uni-bi: one merged variant per ordered seed" begin
    ER = EnzymeRates.Enumeration
    # Aggregate pin over the uni-bi seed set: the two ordered seeds (P or Q released first)
    # and the random-release seed. An ordered seed's merged base holds S (E + S → EPQ),
    # the inner product's group (into EPQ) and the outer product's group. Singletons
    # fail V; {S, inner} is the lumping twin; {inner, outer} has no reverse maximal rate;
    # {S, outer} is the one variant (n + m − 2 = 1). Its Theorell–Chance base gives none:
    # each single group leaves the TC step RE or closes the cycle, and {TC, outer} turned
    # RE for products closes it as well. The random-release base holds S, Pˣ and Qˣ, each
    # product group with a step into EPQ; {S, Pˣ} and {S, Qˣ} pass and are no twins
    # (EPQ has three steps), {Pˣ, Qˣ} has no reverse maximal rate, and ELIM refuses the
    # three-step complex. Each variant fits 2 + 1 + 2 − 1 = 4 (2 + 2 + 1 − 1 = 4 for the
    # random seed's), the seeds' count.
    ordered_p = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EPQ
            EQ + P ⇌ EPQ
            E + Q <--> EQ
        end
    end
    ordered_q = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EPQ
            EP + Q ⇌ EPQ
            E + P <--> EP
        end
    end
    random_p = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EPQ
            (EQ + P <--> EPQ, E + P <--> EP)
            (EP + Q ⇌ EPQ, E + Q ⇌ EQ)
        end
    end
    random_q = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EPQ
            (EQ + P ⇌ EPQ, E + P ⇌ EP)
            (EP + Q <--> EPQ, E + Q <--> EQ)
        end
    end
    # The iso versions of the three seeds. The two ordered ones hold one step in every
    # kinetic group and are left out; the random-release one stays. In an iso merged base
    # the steady-state iso step stops every turnover cycle, so no set fails V, and C fails
    # exactly when S and a product group leaving the merged complex EprimePQ both stay RE.
    # An ordered base gives {S} and {inner}, and its Theorell–Chance base {TC}: 3 variants
    # each. The random-release base gives {S} and {Pˣ, Qˣ}, and ELIM refuses its
    # three-step complex. The merged variants fit 5 (6 for {Pˣ, Qˣ}), the Theorell–Chance
    # ones 4, the seed 6, each at rank.
    iso_seed = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S ⇌ ES
            ES <--> EprimePQ
            (EprimeQ + P ⇌ EprimePQ, Eprime + P ⇌ EprimeP)
            (EprimeP + Q ⇌ EprimePQ, Eprime + Q ⇌ EprimeQ)
            Eprime <--> E
        end
    end
    iso_ordered_p_s = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    iso_ordered_p_p = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S ⇌ EprimePQ
            EprimeQ + P <--> EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    iso_ordered_p_tc = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EprimeQ + P
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    iso_ordered_q_s = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EprimePQ
            EprimeP + Q ⇌ EprimePQ
            Eprime + P ⇌ EprimeP
            Eprime <--> E
        end
    end
    iso_ordered_q_q = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S ⇌ EprimePQ
            EprimeP + Q <--> EprimePQ
            Eprime + P ⇌ EprimeP
            Eprime <--> E
        end
    end
    iso_ordered_q_tc = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EprimeP + Q
            Eprime + P ⇌ EprimeP
            Eprime <--> E
        end
    end
    iso_random_s = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S <--> EprimePQ
            (EprimeQ + P ⇌ EprimePQ, Eprime + P ⇌ EprimeP)
            (EprimeP + Q ⇌ EprimePQ, Eprime + Q ⇌ EprimeQ)
            Eprime <--> E
        end
    end
    iso_random_pq = @enzyme_mechanism begin
        substrates: S; products: P, Q
        steps: begin
            E + S ⇌ EprimePQ
            (EprimeQ + P <--> EprimePQ, Eprime + P <--> EprimeP)
            (EprimeP + Q <--> EprimePQ, Eprime + Q <--> EprimeQ)
            Eprime <--> E
        end
    end
    @test length(ub) == 16
    @test all(_testhelper_holds_chemistry, ub[1:3]) && ub[4] == iso_seed
    @test Set(ub[5:8]) == Set([ordered_p, ordered_q, random_p, random_q])
    @test Set(ub[9:16]) == Set([iso_ordered_p_s, iso_ordered_p_p, iso_ordered_p_tc,
                                iso_ordered_q_s, iso_ordered_q_q, iso_ordered_q_tc,
                                iso_random_s, iso_random_pq])
    for seed in ub[1:3]
        @test length(_testhelper_move(ER._seed_variants, seed, uni_bi_rxn)) ==
              (length(seed.catalytic.steps) == 4 ? 1 : 2)
    end
    for v in ub[5:8]
        fitted = _testhelper_fitted(v)
        @test (fitted, _testhelper_identifiable_rank(v)) == (4, 4)
    end
    for (v, n) in ((iso_seed, 6), (iso_ordered_p_s, 5), (iso_ordered_p_p, 5),
                   (iso_ordered_p_tc, 4), (iso_ordered_q_s, 5), (iso_ordered_q_q, 5),
                   (iso_ordered_q_tc, 4), (iso_random_s, 5), (iso_random_pq, 6))
        @test (_testhelper_fitted(v), _testhelper_identifiable_rank(v)) == (n, n)
    end
end

"""The value of one call of `f()` and the bytes the call allocates, after a warm-up call
that compiles it."""
function _testhelper_value_and_bytes(f)
    f()
    run = @timed f()
    run.value, run.bytes
end

@testset "the enumeration holds and allocates a bounded number of bytes" begin
    # Aggregate check over the whole bi-bi starting set. It bounds the bytes a candidate
    # holds and the bytes the enumeration allocates; each number below names the Julia
    # version it was measured on.
    # On one Julia version the bytes held are the same in every process: in one CI run
    # each ordinary candidate held the same number of bytes on all three runners, and the
    # bytes allocated agreed within 2.5%. Time and peak memory depend on the machine. On
    # the macOS CI runner the next testset's ter-ter `init_mechanisms` call spent
    # 13.9-116.1 s in garbage collection in three runs of nearly the same code; ROADMAP's
    # known issue on the slow macOS tests says their cause is not known.
    rxn = @enzyme_reaction begin
        substrates: A[C], B[N]
        products: P[C], Q[N]
    end
    parent = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            (E + A ⇌ EA, EB + A ⇌ EAB)
            (E + B ⇌ EB, EA + B ⇌ EAB)
            (E + P ⇌ EP, EQ + P ⇌ EPQ)
            (E + Q ⇌ EQ, EP + Q ⇌ EPQ)
            EAB <--> EPQ
        end
    end
    start, start_bytes = _testhelper_value_and_bytes(
        () -> EnzymeRates.Enumeration.candidate_mechanisms(rxn))
    # The bytes a candidate of `cs` holds on average.
    held(cs) = Base.summarysize(cs) / length(cs)
    held_ordinary = held(filter(!_testhelper_iso, start))
    held_iso = held(filter(_testhelper_iso, start))
    candidate = _testhelper_candidate(parent)
    children, expand_bytes = _testhelper_value_and_bytes(
        () -> EnzymeRates.Enumeration.candidate_mechanisms(rxn, candidate))
    @info "bi-bi enumeration: $(round(Int, held_ordinary)) bytes held per ordinary " *
          "candidate, $(round(Int, held_iso)) per iso one; $start_bytes bytes allocated " *
          "by the starting set, $expand_bytes by one expansion"
    # The bounds hold for a known amount of work: fewer candidates or children would
    # allocate less and pass. The 266 starting mechanisms are the 239 ordinary ones and
    # 27 iso ones, none degenerate. The 33 children are the 6 of the flip and split
    # moves, the 25 sets of the parent's five groups tagged :OnlyA that the enumerator
    # returns, and the pairs of substrate bindings and of product bindings tagged
    # :NonequalAI, which it refuses tagged :OnlyA.
    @test length(start) == 266 && count(_testhelper_iso, start) == 27
    @test length(children) == 33
    # The bytes held per candidate, the ordinary and the iso ones apart, so that each bound
    # is as sharp as one over a single kind. An ordinary candidate holds 1,601.7 bytes and
    # an iso one, which holds no dead-end complex on this reaction, 1,471.4, the same in
    # every process on Julia 1.11.9 and 1.13.4. The ordinary bound sits 3.0% above its
    # mean and the iso bound 3.5% above its mean, margins that only allow for an untested
    # Julia version. A field derived from the steps and stored on `Mechanism`, `Step` or
    # the candidate's record of a form raises both: one `Int` vector on `Mechanism` takes
    # the ordinary mean to about 1,700.
    @test held_ordinary < 1_650
    @test held_iso < 1_523
    # More work per candidate raises the bytes allocated. The starting set: 47,479,680
    # bytes on Julia 1.11.9, 43,280,032 on 1.13.4; its bound sits 11.6% above the larger.
    @test start_bytes < 53_000_000
    # One expansion: 28,497,632 bytes on 1.11.9, 30,854,032 on 1.13.4; the bound sits 25%
    # above the larger.
    @test expand_bytes < 38_500_000
end

@testset "init_mechanisms on ter-ter within its time and allocation budgets" begin
    # Aggregate pin over the whole ter-ter seed set: the 251,107 ordinary seeds and merged
    # and Theorell–Chance variants that the guard admits, and the 18,810 iso ones.
    # Garbage collection varies with the heap, so the time budget excludes it. Without it
    # the call took 40 s on a local machine on Julia 1.13.4, in a run of this file, and
    # 43 s on 1.11.9 in a process of its own; before the iso mechanisms it took 59-109 s on
    # a CI runner, and a macOS runner that took 430 s in all would have been near 330 s.
    # The bytes the call allocates do not depend on garbage collection; peak resident
    # memory depends on how the collector sizes the heap, so it is logged and not bounded.
    run = @timed EnzymeRates.Enumeration.init_mechanisms(ter_ter_rxn)
    @info "init_mechanisms on ter-ter: $(round(run.time; digits = 1)) s, " *
          "$(round(run.gctime; digits = 1)) s of it in garbage collection; " *
          "$(round(run.bytes / 2^30; digits = 2)) GiB allocated; " *
          "the process's peak resident memory $(round(Sys.maxrss() / 2^30; digits = 2)) GiB"
    @test length(run.value) == 269917
    @test count(_testhelper_iso, run.value) == 18810
    @test run.time - run.gctime < 400
    # 95.6 GiB on Julia 1.11.9 and 86.9 GiB on 1.13.4; the bound sits 17% above the larger.
    # More work per candidate raises it.
    @test run.bytes < 112 * 2^30
end

@testset "init_mechanisms on ter-ter with shared sites: counts" begin
    # Aggregate pin over the whole seed set of a ter-ter reaction in which each substrate
    # shares its catalytic site with one product, as a user who knows the chemistry declares
    # it: 8,827 seeds of the 223 topologies, 1,135 of their 331 iso versions (108 more hold
    # one step in every kinetic group and are left out), and their 60,335 merged and
    # Theorell–Chance variants that the guard admits; 7,374 of the 70,297 hold an iso
    # step.
    rxn = @enzyme_reaction begin
        substrates: A[C], B[N], D[X]
        products: P[C], Q[N], R[X]
        shared_catalytic_site: (A, P), (B, Q), (D, R)
    end
    start = EnzymeRates.Enumeration.init_mechanisms(rxn)
    @test length(start) == 70297
    @test count(_testhelper_iso, start) == 7374
end

@testset "Drops unbound regulators from init Mechanism" begin
    # init_mechanisms produces Mechanisms without dead-end regulators
    # bound. In a built Mechanism, the regulator must NOT
    # appear among the modifiers its steps bind (`_testhelper_regulators`)
    # — only the catalytic mechanism is built. After an expansion
    # adds the dead-end regulator, it should appear.
    init_mechs = _testhelper_mechanisms(
        EnzymeRates.Enumeration.init_mechanisms(uni_uni_with_reg))
    @test all(isempty(_testhelper_connectivity_violations(m)) for m in init_mechs)
    @test !isempty(init_mechs)
    for m in init_mechs
        @test :I ∉ _testhelper_regulators(m)
    end

    expanded = _testhelper_children(uni_uni_with_reg, init_mechs)
    found_with_reg = false
    for mm in expanded
        if :I in _testhelper_regulators(mm)
            found_with_reg = true
            break
        end
    end
    @test found_with_reg
end

@testset "Substrate-as-product overlap (racemase shape)" begin
    # A substrate racemase has differently-named substrate/product
    # (e.g., L-Ala → D-Ala) but the same atomic composition. Init
    # mechanisms must compile correctly.
    rxn = @enzyme_reaction begin
        substrates: LAla[CHN]
        products: DAla[CHN]
    end
    specs = _testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(rxn))
    @test all(isempty(_testhelper_connectivity_violations(m)) for m in specs)
    @test !isempty(specs)
    @test !any(_testhelper_is_allosteric, specs)
end

end

# ─── candidate_mechanisms ──────────────────────────────────────────────
@testset "candidate_mechanisms: the starting set" begin
    # The uni-uni reaction has one seed, which is not degenerate, and the two merged
    # variants of its iso version ("init_mechanisms: uni-uni iso candidates"), so the
    # starting set is these three, the seed first: rapid-equilibrium bindings around a
    # steady-state chemistry.
    seed = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            EP ⇌ E + P
        end
    end
    flipped = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> ES
            ES <--> EP
            EP ⇌ E + P
        end
    end
    s_slow = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> EprimeP
            Eprime + P ⇌ EprimeP
            Eprime <--> E
        end
    end
    p_slow = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ EprimeP
            Eprime + P <--> EprimeP
            Eprime <--> E
        end
    end
    start = EnzymeRates.Enumeration.candidate_mechanisms(uni_uni_rxn)
    @test start isa Vector{EnzymeRates.Enumeration.CandidateMechanism}
    @test length(start) == 3
    @test Set(c.mechanism for c in start) == Set([seed, s_slow, p_slow])
    # A candidate is its mechanism to `==` and `hash`.
    @test first(start) == _testhelper_candidate(seed) != _testhelper_candidate(flipped)
    @test hash(first(start)) == hash(seed)
end

@testset "candidate_mechanisms: an undecodable reaction" begin
    # E with Ac and CoA bound and E with AcCoA bound would both be named EAcCoA, and the
    # seeds of Ac + CoA ⇌ AcCoA hold both. The reaction is a valid reaction; the
    # enumerator, which names the forms it builds, refuses it.
    rxn = @enzyme_reaction begin
        substrates: Ac[C], CoA[S]
        products: AcCoA[CS]
    end
    @test rxn isa EnzymeReaction
    @test_throws(ErrorException(
        "candidate_mechanisms: Ac + CoA and AcCoA both spell AcCoA: enzyme forms and " *
        "their constants join the names of the metabolites they bind without a " *
        "separator, so two forms would share a name; rename a metabolite"),
        EnzymeRates.Enumeration.candidate_mechanisms(rxn))
end

@testset "_required_regulators" begin
    rxn = @enzyme_reaction begin
        substrates: S[C]
        products: P[C]
        allosteric_regulators: A, B
        competitive_inhibitors: I, J
        oligomeric_state: 2
    end
    # Empty optional lists: every declared regulator is required, split by kind.
    ra, rc = EnzymeRates.Enumeration._required_regulators(rxn, Symbol[], Symbol[])
    @test ra == Set([:A, :B])
    @test rc == Set([:I, :J])
    # All regulators optional: both required sets empty (so the search starts from the
    # unregulated seeds).
    ra_opt, rc_opt =
        EnzymeRates.Enumeration._required_regulators(rxn, [:A, :B], [:I, :J])
    @test isempty(ra_opt)
    @test isempty(rc_opt)
    # Mixed: one of each kind optional, the other required.
    ra_mix, rc_mix = EnzymeRates.Enumeration._required_regulators(rxn, [:A], [:J])
    @test ra_mix == Set([:B])
    @test rc_mix == Set([:I])

    # A dual-role name (ATP declared as BOTH allosteric regulator and
    # competitive inhibitor) is required/optional per role, independently:
    # marking ATP optional as a competitive inhibitor leaves it required as an
    # allosteric regulator.
    dual_rxn = @enzyme_reaction begin
        substrates: S[C]
        products: P[C]
        allosteric_regulators: ATP
        competitive_inhibitors: ATP
        oligomeric_state: 2
    end
    ra_dual, rc_dual =
        EnzymeRates.Enumeration._required_regulators(dual_rxn, Symbol[], [:ATP])
    @test :ATP in ra_dual        # still required as an allosteric regulator
    @test !(:ATP in rc_dual)     # optional as a competitive inhibitor
end

@testset "_check_decodable_names: a reaction's names spell each name one way" begin
    # The enumerator names a form by joining the names of the metabolites it binds, so
    # `candidate_mechanisms` refuses a reaction whose names spell one string two ways; a
    # reactant also declared a competitive inhibitor binds as its copy, named Xmod.
    _testhelper_two_ways(a, b, x) = ErrorException(
        "candidate_mechanisms: $a and $b both spell $x: enzyme forms and their " *
        "constants join the names of the metabolites they bind without a separator, so " *
        "two forms would share a name; rename a metabolite")
    check(rxn) = EnzymeRates.Enumeration._check_decodable_names(rxn)
    @test_throws _testhelper_two_ways("Ac + CoA", "AcCoA", "AcCoA") check(
        @enzyme_reaction begin
            substrates: Ac[C], CoA[S]
            products:   AcCoA[CS]
        end)
    @test_throws _testhelper_two_ways("A + I", "AI", "AI") check(@enzyme_reaction begin
        substrates: A[C], AI[N]
        products:   P[CN]
        competitive_inhibitors: I
    end)
    # The split can take several steps to find: XY + Z and X + YZ both spell XYZ.
    @test_throws _testhelper_two_ways("XY + Z", "X + YZ", "XYZ") check(
        @enzyme_reaction begin
            substrates: X[C], YZ[N]
            products:   XY[C], Z[N]
        end)
    # A reactant's modifier copy is named Xmod, and the error says which name is the copy.
    @test_throws _testhelper_two_ways("Pmod (P's modifier copy)", "Pmod", "Pmod") check(
        @enzyme_reaction begin
            substrates: S[C]
            products:   P[C]
            competitive_inhibitors: P, Pmod
        end)
    @test_throws _testhelper_two_ways("X + mod", "Xmod (X's modifier copy)", "Xmod") check(
        @enzyme_reaction begin
            substrates: X[C]
            products:   mod[C]
            competitive_inhibitors: X
        end)
    # NAD and NADH spell no name two ways; with H, NAD + H spells NADH.
    @test check(@enzyme_reaction begin
        substrates: NAD[C]
        products:   NADH[C]
    end) === nothing
    @test_throws _testhelper_two_ways("NAD + H", "NADH", "NADH") check(
        @enzyme_reaction begin
            substrates: NAD[C], H[N]
            products:   NADH[CN]
        end)
    # An allosteric regulator binds no enzyme form, so its name takes no part.
    @test check(@enzyme_reaction begin
        substrates: A[C]
        products:   P[C]
        competitive_inhibitors: I
        allosteric_regulators: AI
    end) === nothing
end

@testset "a metabolite name that collides with prime is refused" begin
    # A form on the second conformation is named Eprime and then the metabolites it binds.
    # With a metabolite named prime, Eprime would name both the bare second conformation
    # and E holding prime; with primeA beside A, EprimeA would name both Eprime holding A
    # and E holding primeA.
    tail = ": enzyme forms and their constants join the names of the metabolites they " *
           "bind without a separator, so two forms would share a name; rename a metabolite"
    @test_throws(ErrorException("candidate_mechanisms: prime and prime (the label of the " *
                                "second conformation) both spell prime" * tail),
                 EnzymeRates.Enumeration.candidate_mechanisms(@enzyme_reaction begin
                     substrates: prime[C]
                     products: P[C]
                 end))
    @test_throws(ErrorException("candidate_mechanisms: prime (the label of the second " *
                                "conformation) + A and primeA both spell primeA" * tail),
                 EnzymeRates.Enumeration.candidate_mechanisms(@enzyme_reaction begin
                     substrates: A[C], primeA[N]
                     products: P[C], Q[N]
                 end))
end

@testset "MERGE, ELIM and the seed tests on the ordered bi-bi seed" begin
    ER = EnzymeRates
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EPQ
            EQ + P ⇌ EPQ
            E + Q ⇌ EQ
        end
    end
    # Each name's uptake sign: the names are A, B, P, Q.
    @test ER.Enumeration._name_signs(seed.catalytic) == [1, 1, -1, -1]
    iso = only(filter(EnzymeRates.Enumeration._is_isomerization, seed.catalytic.steps))
    merged = ER.Enumeration._merge_isomerization(seed.catalytic.steps, iso)
    # The isomerization's product side EPQ takes over EAB's steps.
    base = _testhelper_base(seed, merged)
    # The expected groups turn the reaction over at rapid equilibrium, which the guard
    # rejects; the constructor builds them unchecked.
    @test base == @_testhelper_unguarded(@enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EPQ
            EQ + P ⇌ EPQ
            E + Q ⇌ EQ
        end
    end)
    # The merged cycle E → EA → EPQ → EQ → E takes up A and B and gives off P and
    # Q, weight 1 + 1 + 1 + 1 = 4, all at rapid equilibrium. The seed's cycle runs
    # through its steady-state isomerization, and its RE steps form a tree.
    # every step RE: infinite rate
    @test ER.Mechanisms.has_turnover_cycle(base.catalytic,
                                           _testhelper_flags(base))
    @test !ER.Mechanisms.has_turnover_cycle(seed.catalytic,
                                            _testhelper_flags(seed))
    _testhelper_variant(ss) = .!BitVector([_testhelper_binds(base, ss...)(e)
                                           for e in base.catalytic.steps])
    _testhelper_clean(m, re) = !ER.Mechanisms.has_turnover_cycle(m.catalytic, re) &&
        ER.Enumeration._has_vmax(m.catalytic, re, m.catalytic.substrates) &&
        ER.Enumeration._has_vmax(m.catalytic, re, m.catalytic.products) &&
        !ER.Enumeration._chemistry_equilibrates_both_sides(_testhelper_candidate(m), re)
    # Track 4 table 4.3: {A, Pˣ}, {Bˣ, Q}, {Bˣ, Pˣ} clean; {A, Q} fails C (B is not
    # needed); {A, Bˣ} has no forward Vmax; {Pˣ, Q} no reverse Vmax; singletons none.
    # The merged groups are A (E + A ⇌ EA), Bˣ (EA + B → EPQ), Pˣ
    # (EQ + P → EPQ) and Q (E + Q ⇌ EQ); ˣ marks a step at the merged complex
    # EPQ, the one chemistry node. V for substrates turns A and Bˣ RE and fails
    # exactly when Pˣ and Q are RE too, closing the cycle: the steady-state set lies in
    # {A, Bˣ}. V for products fails exactly when it lies in {Pˣ, Q}. Every singleton
    # lies in one of the two. C fails exactly when Bˣ (giving B off from EPQ) and Pˣ
    # (giving P off) both stay RE: among the pairs, {A, Q} only.
    @test _testhelper_clean(base, _testhelper_variant([:A, :P])) &&
          _testhelper_clean(base, _testhelper_variant([:B, :Q])) &&
          _testhelper_clean(base, _testhelper_variant([:B, :P]))
    @test ER.Enumeration._chemistry_equilibrates_both_sides(_testhelper_candidate(base),
                                                            _testhelper_variant([:A, :Q]))
    @test !ER.Enumeration._has_vmax(base.catalytic, _testhelper_variant([:A, :B]),
                                    base.catalytic.substrates)
    @test !ER.Enumeration._has_vmax(base.catalytic, _testhelper_variant([:P, :Q]),
                                    base.catalytic.products)
    @test all(x -> !_testhelper_clean(base, _testhelper_variant([x])), (:A, :B, :P, :Q))
    # ELIM of the merged complex: one step EA + B → EQ + P, written from the binding
    # of a substrate, in a group of its own after the others; all three SS is clean.
    # The seed's form holding `xs`, by its record; the metabolite named `x`.
    at(xs...) = only(findall(f -> _testhelper_bound(f) == [xs...],
                             _testhelper_candidate(seed).forms))
    metabolite(x) = _testhelper_metabolite(seed.catalytic, x)
    tc_steps = ER.Enumeration._eliminate_form(merged, iso.to, seed.catalytic.substrates)
    # Labelled 6, after the merged groups 1, 2, 3 and 5 (the isomerization's group 4
    # went with it).
    @test last(tc_steps) ==
          ER.Mechanisms.Step(at(:A), at(:Q), [metabolite(:B)], [metabolite(:P)], true, 6)
    @test [e.kinetic_group for e in tc_steps] == [1, 2, 6]
    tc = _testhelper_base(seed, tc_steps)
    @test tc == @_testhelper_unguarded(@enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EQ + P
            E + Q ⇌ EQ
        end
    end)
    group_of(pred) =
        tc.catalytic.steps[only(findall(pred, tc.catalytic.steps))].kinetic_group
    gA, gQ = group_of(_testhelper_binds(tc, :A)), group_of(_testhelper_binds(tc, :Q))
    gTC = group_of(_testhelper_is_tc)
    # E → EA → EQ → E, all RE
    @test ER.Mechanisms.has_turnover_cycle(tc.catalytic, _testhelper_flags(tc))
    _testhelper_ss(which) =
        BitVector([!(e.kinetic_group in which) for e in tc.catalytic.steps])
    # The Theorell–Chance step takes up B and gives off P, so V turns it RE for either
    # side. {A, Q, TC}: V for substrates leaves Q steady state, V for products leaves A,
    # and no RE step is left for C. {A, Q}: the RE Theorell–Chance step gives B off one
    # way and P the other, so C fails. {A, TC}: V for substrates closes the cycle with
    # the RE Q step, no forward Vmax; {Q, TC} is the mirror.
    @test _testhelper_clean(tc, _testhelper_ss([gA, gQ, gTC]))
    @test !_testhelper_clean(tc, _testhelper_ss([gA, gQ])) &&
          !_testhelper_clean(tc, _testhelper_ss([gA, gTC])) &&
          !_testhelper_clean(tc, _testhelper_ss([gQ, gTC]))
    @test ER.Enumeration._chemistry_equilibrates_both_sides(_testhelper_candidate(tc),
                                                            _testhelper_ss([gA, gQ]))
    @test !ER.Enumeration._has_vmax(tc.catalytic, _testhelper_ss([gA, gTC]),
                                    tc.catalytic.substrates)
    @test !ER.Enumeration._has_vmax(tc.catalytic, _testhelper_ss([gQ, gTC]),
                                    tc.catalytic.products)
    # ELIM needs two bindings into the form: EA's second step binds B out of it.
    @test ER.Enumeration._eliminate_form(merged, at(:A),
                                         seed.catalytic.substrates) === nothing
    # The seed itself is not degenerate; the probe agrees on every verdict above.
    @test !ER.Enumeration._degenerate(_testhelper_candidate(seed))
    @test !_testhelper_degenerate(seed)
    pairs = [(:A, :B), (:A, :P), (:A, :Q), (:B, :P), (:B, :Q), (:P, :Q)]
    candidates = vcat(
        [(string(x), base, _testhelper_variant([x])) for x in (:A, :B, :P, :Q)],
        [(string(x, y), base, _testhelper_variant([x, y])) for (x, y) in pairs],
        [("TC: A Q TC", tc, _testhelper_ss([gA, gQ, gTC])),
         ("TC: A Q", tc, _testhelper_ss([gA, gQ])),
         ("TC: A TC", tc, _testhelper_ss([gA, gTC])),
         ("TC: Q TC", tc, _testhelper_ss([gQ, gTC]))])
    for (label, g, re) in candidates
        m = ER.Enumeration._with_flags(_testhelper_candidate(g), re).mechanism
        @test (label, ER.Enumeration._degenerate(_testhelper_candidate(m))) == (
            label, !_testhelper_clean(g, re))
        @test (label, _testhelper_degenerate(m)) == (label, !_testhelper_clean(g, re))
    end
end

@testset "ELIM refuses the uni-uni merged complex" begin
    ER = EnzymeRates
    seed = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            E + P ⇌ EP
        end
    end
    iso = only(filter(EnzymeRates.Enumeration._is_isomerization, seed.catalytic.steps))
    merged = ER.Enumeration._merge_isomerization(seed.catalytic.steps, iso)
    # S binds E into the merged complex EP, and P binds E into it as well.
    # The expected groups turn the reaction over at rapid equilibrium, which the guard
    # rejects; the constructor builds them unchecked.
    @test _testhelper_base(seed, merged) == @_testhelper_unguarded(@enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S ⇌ EP
            E + P ⇌ EP
        end
    end)
    # Both of EP's steps start at E, so a Theorell–Chance step E + S → E + P would join
    # E to itself.
    @test ER.Enumeration._eliminate_form(merged, iso.to,
                                         seed.catalytic.substrates) === nothing
end

@testset "_seed_variants: the uni-uni seed has none" begin
    ER = EnzymeRates
    seed = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            E + P ⇌ EP
        end
    end
    # The ordinary uni-uni seed. The merged base holds S (E + S → EP, fused) and P
    # (E + P ⇌ EP), both units.
    # Either group alone at steady state has no maximal rate one way: V turns it rapid
    # equilibrium and closes the turnover cycle E → EP → E with the other. {S, P} passes
    # every test but is the lumping twin of the seed (both steps at EP steady state, each
    # alone in its group), so it is skipped. Both steps at EP start at E, so ELIM gives no
    # Theorell–Chance base. The seed of its iso version has three variants
    # ("init_mechanisms: uni-uni iso candidates").
    @test isempty(_testhelper_move(ER.Enumeration._seed_variants, seed, uni_uni_rxn))
    only_s = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S <--> EP
            E + P ⇌ EP
        end
    end
    only_p = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S ⇌ EP
            E + P <--> EP
        end
    end
    twin = @enzyme_mechanism begin
        substrates: S; products: P
        steps: begin
            E + S <--> EP
            E + P <--> EP
        end
    end
    @test !ER.Enumeration._has_vmax(only_s.catalytic, _testhelper_flags(only_s),
                                    only_s.catalytic.substrates)
    @test !ER.Enumeration._has_vmax(only_p.catalytic, _testhelper_flags(only_p),
                                    only_p.catalytic.products)
    @test _testhelper_degenerate(only_s) && _testhelper_degenerate(only_p)
    # The twin is skipped as the seed's twin, not as degenerate.
    @test !ER.Enumeration._degenerate(
        _testhelper_candidate(twin)) && !_testhelper_degenerate(twin)
end

@testset "_seed_variants: the undecorated ordered seed" begin
    ER = EnzymeRates.Enumeration
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EPQ
            EQ + P ⇌ EPQ
            E + Q ⇌ EQ
        end
    end
    # The merged base holds A (E + A ⇌ EA), Bˣ (EA + B → EPQ), Pˣ
    # (EQ + P → EPQ) and Q (E + Q ⇌ EQ), every group a unit. Every singleton has no
    # maximal rate one way; among the pairs {A, Q} fails C, {A, Bˣ} has no forward and
    # {Pˣ, Q} no reverse maximal rate (verdicts and probes pinned in "MERGE, ELIM and the
    # seed tests on the ordered bi-bi seed"). {A, Pˣ} and {Bˣ, Q} are variants; {Bˣ, Pˣ} is
    # the seed's lumping twin and is skipped; every triple holds a passing pair. The
    # Theorell–Chance base (A, Q, TC = EA + B → EQ + P) fails every set of one or two
    # groups and gives {A, Q, TC}. Each variant fits two SS groups and two RE groups
    # (2 + 2 + 1 + 1) or three SS groups (2 + 2 + 2), less the Haldane relation: 5.
    a_p = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> EA
            EA + B ⇌ EPQ
            EQ + P <--> EPQ
            E + Q ⇌ EQ
        end
    end
    b_q = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B <--> EPQ
            EQ + P ⇌ EPQ
            E + Q <--> EQ
        end
    end
    tc = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> EA
            EA + B <--> EQ + P
            E + Q <--> EQ
        end
    end
    variants = _testhelper_move(ER._seed_variants, seed, bi_bi_rxn)
    @test length(variants) == 3
    @test Set(variants) == Set([a_p, b_q, tc])
    for v in variants
        fitted = _testhelper_fitted(v)
        @test (fitted, _testhelper_identifiable_rank(v)) == (5, 5)
        @test !_testhelper_degenerate(v)
    end
end

@testset "_seed_variants: an ordered seed whose B group is shared" begin
    ER = EnzymeRates.Enumeration
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            (EA + B ⇌ EAB, EQ + B ⇌ EBQ)
            EAB <--> EPQ
            EQ + P ⇌ EPQ
            E + Q ⇌ EQ
        end
    end
    # The merged base holds A, Bˣ (EA + B → EPQ with the abortive EQ + B ⇌ EBQ),
    # Pˣ and Q; the abortive step is a dead end, and its group carries flux through the
    # fused step, so every group is a unit. The verdicts are the undecorated seed's: the
    # abortive step lies on no cycle, so it changes no turnover test, and it leaves no node
    # (EPQ is the one node, with exits Bˣ and Pˣ). Singletons fail V; {A, Q} fails C;
    # {A, Bˣ} and {Pˣ, Q} fail V. {A, Pˣ}, {Bˣ, Q} and {Bˣ, Pˣ} are variants: {Bˣ, Pˣ} is no
    # lumping twin, because the Bˣ group holds two steps. Each fits 2 + 2 + 1 + 1 − 1 = 5.
    # ELIM of EPQ leaves the abortive step alone in its group, which carries no flux
    # in the all-steady-state base, so it is no unit and stays RE. As in the undecorated
    # base, every set of one or two of A, Q and TC fails, and {A, Q, TC} fits
    # 2 + 2 + 2 + 1 − 1 = 6.
    b_p = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            (EA + B <--> EPQ, EQ + B <--> EBQ)
            EQ + P <--> EPQ
            E + Q ⇌ EQ
        end
    end
    a_p = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> EA
            (EA + B ⇌ EPQ, EQ + B ⇌ EBQ)
            EQ + P <--> EPQ
            E + Q ⇌ EQ
        end
    end
    b_q = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            (EA + B <--> EPQ, EQ + B <--> EBQ)
            EQ + P ⇌ EPQ
            E + Q <--> EQ
        end
    end
    tc = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> EA
            EQ + B ⇌ EBQ
            EA + B <--> EQ + P
            E + Q <--> EQ
        end
    end
    variants = _testhelper_move(ER._seed_variants, seed, bi_bi_rxn)
    @test length(variants) == 4
    @test Set(variants) == Set([b_p, a_p, b_q, tc])
    for (v, n) in ((b_p, 5), (a_p, 5), (b_q, 5), (tc, 6))
        fitted = _testhelper_fitted(v)
        @test (fitted, _testhelper_identifiable_rank(v)) == (n, n)
        @test !_testhelper_degenerate(v)
    end
    # The rejected candidates, each degenerate by the probe as well.
    base, tc_base = _testhelper_bases(seed)
    bA, bQ = _testhelper_binds(tc_base, :A), _testhelper_binds(tc_base, :Q)
    rejected = vcat(
        [_testhelper_flip_matching(base, _testhelper_binds(base, x))
         for x in (:A, :B, :P, :Q)],
        [_testhelper_flip_matching(base, _testhelper_binds(base, xs...))
         for xs in ([:A, :Q], [:A, :B], [:P, :Q])],
        [_testhelper_flip_matching(tc_base, ps...)
         for ps in ([bA], [bQ], [_testhelper_is_tc], [bA, bQ],
                    [bA, _testhelper_is_tc], [bQ, _testhelper_is_tc])])
    for m in rejected
        @test ER._degenerate(_testhelper_candidate(m)) && _testhelper_degenerate(m)
    end
end

@testset "_seed_variants: the undecorated ping-pong seed" begin
    ER = EnzymeRates
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            E + Q ⇌ EQ
        end
    end
    # Merging both isomerizations gives A (E + A → E(P; res), fused), P, B
    # (E(; res) + B → EQ, fused) and Q, all units, with the merged complexes E(P; res) and
    # EQ as C's nodes. Every singleton fails V. {A, Q} (PP-AQ) and {B, P} (PP-BP) pass:
    # each node keeps one RE exit (P from E(P; res) and B from EQ, or A and Q), and each
    # side's steps turned RE leave the other side's steady-state group on the cycle.
    # {A, P} fails C at EQ (RE exits B and Q), {B, Q} at E(P; res) (A and P); {A, B} has
    # no forward and {P, Q} no reverse maximal rate. Every triple holds PP-AQ or PP-BP. No
    # merged complex has both its steps steady state in a variant, so neither is a twin.
    # ELIM of E(P; res) gives TC1 = E + A → E(; res) + P beside B and Q; of EQ,
    # TC2 = E(; res) + B → E + Q beside A and P. In each Theorell–Chance base a set of one
    # or two groups leaves the TC step RE (C fails) or turns both of one side's groups RE
    # (V fails); all three steady state pass. Each variant fits 2 + 2 + 1 + 1 − 1 or
    # 2 + 2 + 2 − 1 = 5.
    pp_aq = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EQ
            E + Q <--> EQ
        end
    end
    pp_bp = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + P <--> EP_res_plusA_minusP
            E_res_plusA_minusP + B <--> EQ
            E + Q ⇌ EQ
        end
    end
    half_tc1 = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> E_res_plusA_minusP + P
            E_res_plusA_minusP + B <--> EQ
            E + Q <--> EQ
        end
    end
    half_tc2 = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P <--> EP_res_plusA_minusP
            E_res_plusA_minusP + B <--> E + Q
        end
    end
    variants = _testhelper_move(ER.Enumeration._seed_variants, seed, bi_bi_pp_rxn)
    @test length(variants) == 4
    @test Set(variants) == Set([pp_aq, pp_bp, half_tc1, half_tc2])
    for v in variants
        fitted = _testhelper_fitted(v)
        @test (fitted, _testhelper_identifiable_rank(v)) == (5, 5)
        @test !_testhelper_degenerate(v)
    end
    # The rejected candidates, each degenerate by the probe as well.
    base, tc1, tc2 = _testhelper_bases(seed)
    # A Theorell–Chance base holds its TC step and the bindings of the other half's two
    # metabolites, x and y.
    function _testhelper_tc_rejected(g)
        x, y = [g.catalytic.metabolites[only(e.taken_up)] for e in g.catalytic.steps
                if EnzymeRates.Enumeration._is_binding(e)]
        bx, by = _testhelper_binds(g, x), _testhelper_binds(g, y)
        [_testhelper_flip_matching(g, ps...)
         for ps in ([_testhelper_is_tc], [bx], [by], [_testhelper_is_tc, bx],
                    [_testhelper_is_tc, by], [bx, by])]
    end
    rejected = vcat(
        [_testhelper_flip_matching(base, _testhelper_binds(base, x))
         for x in (:A, :B, :P, :Q)],
        [_testhelper_flip_matching(base, _testhelper_binds(base, xs...))
         for xs in ([:A, :P], [:B, :Q], [:A, :B], [:P, :Q])],
        _testhelper_tc_rejected(tc1), _testhelper_tc_rejected(tc2))
    for m in rejected
        @test ER.Enumeration._degenerate(
            _testhelper_candidate(m)) && _testhelper_degenerate(m)
    end
end

@testset "_seed_variants: the ordered/random seed" begin
    ER = EnzymeRates
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EPQ
            (EQ + P ⇌ EPQ, E + P ⇌ EP)
            (EP + Q ⇌ EPQ, E + Q ⇌ EQ)
        end
    end
    # The merged base holds A, Bˣ (EA + B → EPQ), Pˣ (EQ + P → EPQ,
    # E + P ⇌ EP) and Qˣ (EP + Q → EPQ, E + Q ⇌ EQ), all units. The node EPQ
    # has three exits: Bˣ gives B off, Pˣ's step gives P off and Qˣ's gives Q off. Every
    # singleton fails V.
    # {A, Pˣ} keeps the RE exits Bˣ and Qˣ, {A, Qˣ} keeps Bˣ and Pˣ: both fail C. {A, Bˣ}
    # turned RE with Pˣ and Qˣ closes a turnover cycle (no forward maximal rate), and
    # {Pˣ, Qˣ} likewise backward. {Bˣ, Pˣ} passes: V for products turns Pˣ and Qˣ RE, which
    # closes only the balanced square E → EP → EPQ ← EQ ← E, and the node keeps one
    # RE exit, Q; {Bˣ, Qˣ} is its mirror. EPQ has three steps, so neither is a twin.
    # Among the triples only {A, Pˣ, Qˣ} has three failing pairs, and it passes: the node
    # keeps the one RE exit Bˣ. Fitted: 1 + 2 + 2 + 1 − 1 = 5 for the pairs, and
    # 2 + 1 + 2 + 2 − 1 = 6 for the triple; the shared P and Q groups satisfy the square's
    # Wegscheider relation by themselves.
    b_p = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B <--> EPQ
            (EQ + P <--> EPQ, E + P <--> EP)
            (EP + Q ⇌ EPQ, E + Q ⇌ EQ)
        end
    end
    b_q = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B <--> EPQ
            (EQ + P ⇌ EPQ, E + P ⇌ EP)
            (EP + Q <--> EPQ, E + Q <--> EQ)
        end
    end
    a_p_q = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A <--> EA
            EA + B ⇌ EPQ
            (EQ + P <--> EPQ, E + P <--> EP)
            (EP + Q <--> EPQ, E + Q <--> EQ)
        end
    end
    variants = _testhelper_move(ER.Enumeration._seed_variants, seed, bi_bi_rxn)
    @test length(variants) == 3
    @test Set(variants) == Set([b_p, b_q, a_p_q])
    for (v, n) in ((b_p, 5), (b_q, 5), (a_p_q, 6))
        fitted = _testhelper_fitted(v)
        @test (fitted, _testhelper_identifiable_rank(v)) == (n, n)
        @test !_testhelper_degenerate(v)
    end
    # ELIM refuses the merged complex: it has three steps.
    iso = only(filter(EnzymeRates.Enumeration._is_isomerization, seed.catalytic.steps))
    merged = ER.Enumeration._merge_isomerization(seed.catalytic.steps, iso)
    @test count(s -> s.to == iso.to, merged) == 3
    @test ER.Enumeration._eliminate_form(merged, iso.to,
                                         seed.catalytic.substrates) === nothing
    # The merged base, the only one: the isomerization merged onto EPQ, every step RE.
    base = only(_testhelper_bases(seed))
    # The expected groups turn the reaction over at rapid equilibrium, which the guard
    # rejects; the constructor builds them unchecked.
    @test base == @_testhelper_unguarded(@enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EPQ
            (EQ + P ⇌ EPQ, E + P ⇌ EP)
            (EP + Q ⇌ EPQ, E + Q ⇌ EQ)
        end
    end)
    # The rejected candidates, each degenerate by the probe as well.
    for xs in ([:A], [:B], [:P], [:Q], [:A, :P], [:A, :Q], [:A, :B], [:P, :Q])
        m = _testhelper_flip_matching(base, _testhelper_binds(base, xs...))
        @test (xs, ER.Enumeration._degenerate(_testhelper_candidate(m)),
               _testhelper_degenerate(m)) ==
              (xs, true, true)
    end
end

@testset "_seed_bases keeps an iso step" begin
    # The iso ordered bi-bi seed. The merge takes its chemistry isomerization alone:
    # EprimePQ takes over EAB's binding of B, and the iso step stays, steady state. ELIM of
    # the merged complex EprimePQ gives the Theorell–Chance step EA + B ⇌ EprimeQ + P.
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    merged = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    tc = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EprimeQ + P
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    @test _testhelper_bases(seed) == [merged, tc]
end

@testset "_seed_variants: an iso seed" begin
    ER = EnzymeRates.Enumeration
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    # The merged base holds A (E + A ⇌ EA), Bˣ (EA + B → EprimePQ), Pˣ
    # (EprimeQ + P → EprimePQ), Q (Eprime + Q ⇌ EprimeQ) and the iso step, steady state,
    # which leaves no rapid-equilibrium turnover cycle: no set fails V. C fails exactly
    # when Bˣ and Pˣ, the exits of the merged complex EprimePQ, both stay RE, so {Bˣ} and
    # {Pˣ} are the smallest sets that pass. Neither is a lumping twin: that needs both of
    # EprimePQ's steps steady state. The Theorell–Chance base holds A, Q, TC
    # (EA + B → EprimeQ + P) and the iso step. The empty set fails C, the RE TC step
    # crossing sides, and so do {A}, {Q} and {A, Q}; {TC} passes, the iso step still
    # closing no turnover cycle. Each merged variant fits 2 + 1 + 1 + 1 for its groups
    # and 2 for the iso step, less the Haldane relation: 6; the Theorell–Chance variant
    # 2 + 1 + 1 + 2 − 1 = 5.
    b = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B <--> EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    p = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EprimePQ
            EprimeQ + P <--> EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    tc = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B <--> EprimeQ + P
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    variants = _testhelper_move(ER._seed_variants, seed, bi_bi_rxn)
    @test length(variants) == 3
    @test Set(variants) == Set([b, p, tc])

    # An iso seed whose dead-end binding shares a metabolite's group, through the merge
    # and the elimination. A probe found no such elimination among the iso seeds of the
    # bi-bi ping-pong: its seed with EAQ, for one, gives each merged complex a third step,
    # into EAQ, so ELIM eliminates neither. This seed is the bi-ter ping-pong with its iso
    # step at the covalent form and the dead-end complex EAQ, whose binding EA + Q ⇌ EAQ
    # shares Q's group with ER + Q ⇌ EQR; `init_mechanisms` builds it. MERGE moves the
    # steps at EA onto EprimeP_res_plusA_minusP: A's binding becomes a fused binding into
    # it, and the dead-end binding the fused EprimeP_res_plusA_minusP + Q ⇌ EAQ, still in
    # Q's group. It also fuses B's binding into EQR. The dead-end binding is no exit of a
    # merged complex, so the merged base's verdicts are those of the seed without EAQ: the
    # iso step, steady state, leaves no rapid-equilibrium turnover cycle, so no set fails
    # V, and C fails while both exits of a merged complex stay RE, A and P of
    # EprimeP_res_plusA_minusP or B and Q of EQR. So {A, B}, {A, Q}, {P, B} and {P, Q} are
    # the smallest sets that pass. ELIM of EQR gives the Theorell–Chance step
    # E_res_plusA_minusP + B ⇌ ER + Q and leaves the dead-end binding alone in Q's group,
    # where it carries no flux, so it is no unit (`_minimal_flips`) and stays RE. C then
    # needs the TC step and one of A and P steady state: {A, TC} and {P, TC}.
    # EprimeP_res_plusA_minusP keeps three steps, so ELIM leaves it. Each merged variant
    # fits 2 + 2 + 1 + 1 + 1 for its groups and 2 for the iso step, less the Haldane
    # relation: 8, as without EAQ, since the dead-end binding shares Q's constants. Each
    # Theorell–Chance variant fits 2 + 2 + 1 + 1 + 1 + 2 − 1 = 8, one more than without
    # EAQ, for the constant of the dead-end binding alone in Q's group.
    bi_ter_rxn = @enzyme_reaction begin
        substrates: A[CN], B[X]
        products: P[C], Q[N], R[X]
    end
    seed_eaq = @enzyme_mechanism begin
        substrates: A, B; products: P, Q, R
        steps: begin
            E + A ⇌ EA
            EA <--> EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQR
            (ER + Q ⇌ EQR, EA + Q ⇌ EAQ)
            E + R ⇌ ER
        end
    end
    a_q = @enzyme_mechanism begin
        substrates: A, B; products: P, Q, R
        steps: begin
            E + R ⇌ ER
            E + A <--> EprimeP_res_plusA_minusP
            (ER + Q <--> EQR, EprimeP_res_plusA_minusP + Q <--> EAQ)
            E_res_plusA_minusP + B ⇌ EQR
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
        end
    end
    a_b = @enzyme_mechanism begin
        substrates: A, B; products: P, Q, R
        steps: begin
            E + R ⇌ ER
            E + A <--> EprimeP_res_plusA_minusP
            (ER + Q ⇌ EQR, EprimeP_res_plusA_minusP + Q ⇌ EAQ)
            E_res_plusA_minusP + B <--> EQR
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
        end
    end
    p_q = @enzyme_mechanism begin
        substrates: A, B; products: P, Q, R
        steps: begin
            E + R ⇌ ER
            E + A ⇌ EprimeP_res_plusA_minusP
            (ER + Q <--> EQR, EprimeP_res_plusA_minusP + Q <--> EAQ)
            E_res_plusA_minusP + B ⇌ EQR
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            Eprime_res_plusA_minusP + P <--> EprimeP_res_plusA_minusP
        end
    end
    p_b = @enzyme_mechanism begin
        substrates: A, B; products: P, Q, R
        steps: begin
            E + R ⇌ ER
            E + A ⇌ EprimeP_res_plusA_minusP
            (ER + Q ⇌ EQR, EprimeP_res_plusA_minusP + Q ⇌ EAQ)
            E_res_plusA_minusP + B <--> EQR
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            Eprime_res_plusA_minusP + P <--> EprimeP_res_plusA_minusP
        end
    end
    a_tc = @enzyme_mechanism begin
        substrates: A, B; products: P, Q, R
        steps: begin
            E + R ⇌ ER
            E + A <--> EprimeP_res_plusA_minusP
            E_res_plusA_minusP + B <--> ER + Q
            EprimeP_res_plusA_minusP + Q ⇌ EAQ
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
        end
    end
    p_tc = @enzyme_mechanism begin
        substrates: A, B; products: P, Q, R
        steps: begin
            E + R ⇌ ER
            E + A ⇌ EprimeP_res_plusA_minusP
            E_res_plusA_minusP + B <--> ER + Q
            EprimeP_res_plusA_minusP + Q ⇌ EAQ
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            Eprime_res_plusA_minusP + P <--> EprimeP_res_plusA_minusP
        end
    end
    init_bi_ter = _testhelper_mechanisms(ER.init_mechanisms(bi_ter_rxn))
    @test seed_eaq in init_bi_ter
    variants_eaq = _testhelper_move(ER._seed_variants, seed_eaq, bi_ter_rxn)
    @test length(variants_eaq) == 6
    @test Set(variants_eaq) == Set([a_q, a_b, p_q, p_b, a_tc, p_tc])
    @test all(in(init_bi_ter), variants_eaq)
    for (v, n) in ((b, 6), (p, 6), (tc, 5), (a_q, 8), (a_b, 8), (p_q, 8), (p_b, 8),
                   (a_tc, 8), (p_tc, 8))
        @test (_testhelper_fitted(v), _testhelper_identifiable_rank(v)) == (n, n)
        @test !_testhelper_degenerate(v)
    end
end

@testset "_seed_variants: the variants follow each base's canonical group order" begin
    ER = EnzymeRates.Enumeration
    # A ter-ter seed whose merged base moves the D binding into EPQR. That
    # binding's group then sorts after the P group, which binds P at EAB first, so in
    # the canonical group order of the base the P group comes before the D group. The
    # minimal flip sets, by level and then by their groups' canonical places, give the
    # variants in this order: the merged base flipped at {B, P}, {R, D}, {P, D}, {P, A},
    # {D, Q}, then the Theorell–Chance base (TC = EAB + D → EQR + P, which
    # replaces EPQR) flipped at {B, R, TC}, {B, TC, Q}, {R, TC, A}, {TC, A, Q}.
    seed = @enzyme_mechanism begin
        substrates: A, B, D; products: P, Q, R
        steps: begin
            E + B ⇌ EB
            E + R ⇌ ER
            EAB + D ⇌ EABD
            (EAB + P ⇌ EABP, EB + P ⇌ EBP, EQR + P ⇌ EPQR)
            EABD <--> EPQR
            (EB + A ⇌ EAB, EBP + A ⇌ EABP)
            ER + Q ⇌ EQR
        end
    end
    expected = [
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B <--> EB
                E + R ⇌ ER
                EAB + D ⇌ EPQR
                (EAB + P <--> EABP, EB + P <--> EBP,
                 EQR + P <--> EPQR)
                (EB + A ⇌ EAB, EBP + A ⇌ EABP)
                ER + Q ⇌ EQR
            end
        end),
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B ⇌ EB
                E + R <--> ER
                EAB + D <--> EPQR
                (EAB + P ⇌ EABP, EB + P ⇌ EBP, EQR + P ⇌ EPQR)
                (EB + A ⇌ EAB, EBP + A ⇌ EABP)
                ER + Q ⇌ EQR
            end
        end),
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B ⇌ EB
                E + R ⇌ ER
                EAB + D <--> EPQR
                (EAB + P <--> EABP, EB + P <--> EBP,
                 EQR + P <--> EPQR)
                (EB + A ⇌ EAB, EBP + A ⇌ EABP)
                ER + Q ⇌ EQR
            end
        end),
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B ⇌ EB
                E + R ⇌ ER
                EAB + D ⇌ EPQR
                (EAB + P <--> EABP, EB + P <--> EBP,
                 EQR + P <--> EPQR)
                (EB + A <--> EAB, EBP + A <--> EABP)
                ER + Q ⇌ EQR
            end
        end),
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B ⇌ EB
                E + R ⇌ ER
                EAB + D <--> EPQR
                (EAB + P ⇌ EABP, EB + P ⇌ EBP, EQR + P ⇌ EPQR)
                (EB + A ⇌ EAB, EBP + A ⇌ EABP)
                ER + Q <--> EQR
            end
        end),
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B <--> EB
                E + R <--> ER
                (EAB + P ⇌ EABP, EB + P ⇌ EBP)
                (EB + A ⇌ EAB, EBP + A ⇌ EABP)
                ER + Q ⇌ EQR
                EAB + D <--> EQR + P
            end
        end),
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B <--> EB
                E + R ⇌ ER
                (EAB + P ⇌ EABP, EB + P ⇌ EBP)
                (EB + A ⇌ EAB, EBP + A ⇌ EABP)
                ER + Q <--> EQR
                EAB + D <--> EQR + P
            end
        end),
        (@enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B ⇌ EB
                E + R <--> ER
                (EAB + P ⇌ EABP, EB + P ⇌ EBP)
                (EB + A <--> EAB, EBP + A <--> EABP)
                ER + Q ⇌ EQR
                EAB + D <--> EQR + P
            end
        end),
        @enzyme_mechanism begin
            substrates: A, B, D; products: P, Q, R
            steps: begin
                E + B ⇌ EB
                E + R ⇌ ER
                (EAB + P ⇌ EABP, EB + P ⇌ EBP)
                (EB + A <--> EAB, EBP + A <--> EABP)
                ER + Q <--> EQR
                EAB + D <--> EQR + P
            end
        end
    ]
    @test _testhelper_move(ER._seed_variants, seed, ter_ter_rxn) == expected
end

@testset "_seed_candidate_screen agrees with the group predicates on every candidate" begin
    ER = EnzymeRates
    # The screen reads the turnover, maximal-rate and chemistry tests of a candidate from
    # index arrays. On every subset of the groups of eight bases flipped to steady state it
    # must give the verdict of `has_turnover_cycle`, `_has_vmax` both ways and
    # `_chemistry_equilibrates_both_sides` on the flipped flags.
    ordered = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EPQ
            EQ + P ⇌ EPQ
            E + Q ⇌ EQ
        end
    end
    shared_b = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            (EA + B ⇌ EAB, EQ + B ⇌ EBQ)
            EAB <--> EPQ
            EQ + P ⇌ EPQ
            E + Q ⇌ EQ
        end
    end
    ordered_random = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EAB
            EAB <--> EPQ
            (EQ + P ⇌ EPQ, E + P ⇌ EP)
            (EP + Q ⇌ EPQ, E + Q ⇌ EQ)
        end
    end
    ping_pong = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            E + Q ⇌ EQ
        end
    end
    # Bases: merged and Theorell–Chance for the two ordered seeds, merged only for the
    # ordered/random seed, merged and both halves for the ping-pong seed.
    all_bases = [b for seed in (ordered, shared_b, ordered_random, ping_pong)
                 for b in _testhelper_bases(seed)]
    @test [length(_testhelper_group_members(b.catalytic)) for b in all_bases] ==
          [4, 3, 4, 4, 4, 4, 3, 3]
    # The screen's verdict and the predicates' verdict on every subset of the groups of the
    # base `m`, every edge of which is at rapid equilibrium.
    function _testhelper_sweep(m)
        screen = ER.Enumeration._seed_candidate_screen(_testhelper_candidate(m))
        map(0:(2^length(_testhelper_group_members(m.catalytic)) - 1)) do bits
            ss = BitVector([isodd(bits >> (g - 1))
                            for g in 1:length(_testhelper_group_members(m.catalytic))])
            re = BitVector([!ss[e.kinetic_group] for e in m.catalytic.steps])
            expected = !ER.Mechanisms.has_turnover_cycle(m.catalytic, re) &&
                ER.Enumeration._has_vmax(m.catalytic, re, m.catalytic.substrates) &&
                ER.Enumeration._has_vmax(m.catalytic, re, m.catalytic.products) &&
                !ER.Enumeration._chemistry_equilibrates_both_sides(_testhelper_candidate(m),
                                                                   re)
            (ss, screen(re), expected)
        end
    end
    verdicts = Bool[]
    for base in all_bases, (ss, screened, expected) in _testhelper_sweep(base)
        @test (ss, screened) == (ss, expected)
        push!(verdicts, expected)
    end
    @test length(verdicts) == 16 + 8 + 16 + 16 + 16 + 16 + 8 + 8
    @test 0 < count(verdicts) < length(verdicts)

    # Aggregate pin over the whole bi_bi_pp_rxn seed set: the 86 bases of its 62 ordinary
    # seeds (merged, and Theorell–Chance where ELIM applies) and every subset of their
    # groups, then the same for its 9 iso seeds.
    # 8 bases of decorated ping-pong seeds hold a fused binding of a product, which makes
    # no chemistry node: the merge turns a dead-end binding of P at the substrate-side
    # form into one, and leaves that merged complex with three steps. The 35 merged bases
    # of the seeds with a random-order side hold a merged complex of three or four steps.
    pp_init = _testhelper_mechanisms(ER.Enumeration.init_mechanisms(bi_bi_pp_rxn))
    pp_seeds = filter(m -> _testhelper_holds_chemistry(m) && !_testhelper_iso(m), pp_init)
    pp_bases = [b for seed in pp_seeds for b in _testhelper_bases(seed)]
    # The fused bindings of base `b` that bind one of the metabolites `ms`, not as a
    # modifier copy.
    _testhelper_fused(b, ms) =
        (c = _testhelper_candidate(b);
         [e for (k, e) in enumerate(b.catalytic.steps)
          if _testhelper_is_fused(c, e) && !_testhelper_binds_copy(c, k) &&
             only(e.taken_up) in ms])
    # Whether a fused binding of a substrate enters a form of three or more edges.
    _testhelper_three_step_complex(b) =
        any(_testhelper_fused(b, b.catalytic.substrates)) do e
        count(d -> e.to in (d.from, d.to), b.catalytic.steps) >= 3
    end
    @test (length(pp_seeds), length(pp_bases)) == (62, 86)
    @test count(b -> !isempty(_testhelper_fused(b, b.catalytic.products)), pp_bases) == 8
    @test count(b -> !isempty(_testhelper_fused(b, b.catalytic.products)) &&
                     _testhelper_three_step_complex(b), pp_bases) == 8
    @test count(_testhelper_three_step_complex, pp_bases) == 35 + 8
    outcomes = [o for b in pp_bases for o in _testhelper_sweep(b)]
    @test length(outcomes) == 1344
    @test isempty([(ss, screened) for (ss, screened, expected) in outcomes
                   if screened != expected])
    @test count(o -> o[3], outcomes) == 484
    # The iso seeds: 9 merged bases and 2 Theorell–Chance ones, each holding its iso
    # steps. The sweep turns an iso step rapid equilibrium in every subset that leaves out
    # its group, which no flip search does. The 6 bases of the 4 decorated ping-pong seeds
    # hold a fused binding of a product into a merged complex of three steps, and the 5
    # merged bases of seeds with a random-order side hold one of three or four steps.
    iso_seeds = filter(m -> _testhelper_holds_chemistry(m) && _testhelper_iso(m), pp_init)
    iso_bases = [b for seed in iso_seeds for b in _testhelper_bases(seed)]
    @test (length(iso_seeds), length(iso_bases)) == (9, 11)
    @test count(b -> !isempty(_testhelper_fused(b, b.catalytic.products)), iso_bases) == 6
    @test count(b -> !isempty(_testhelper_fused(b, b.catalytic.products)) &&
                     _testhelper_three_step_complex(b), iso_bases) == 6
    @test count(_testhelper_three_step_complex, iso_bases) == 5 + 6
    iso_outcomes = [o for b in iso_bases for o in _testhelper_sweep(b)]
    @test length(iso_outcomes) == 320
    @test isempty([(ss, screened) for (ss, screened, expected) in iso_outcomes
                   if screened != expected])
    @test count(o -> o[3], iso_outcomes) == 152
end

@testset "_seed_candidate_screen accepts an iso step" begin
    ER = EnzymeRates
    # The merged base of the iso ordered bi-bi seed. Its iso step is steady state and
    # exchanges no metabolite, so the maximal-rate tests never turn it rapid equilibrium
    # and no set of the binding groups closes a turnover cycle. C fails exactly when B and
    # P, which leave the merged complex EprimePQ, both stay rapid equilibrium. On each set
    # of the four binding groups flipped to steady state the screen gives the verdict of
    # the group predicates.
    base = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA + B ⇌ EprimePQ
            EprimeQ + P ⇌ EprimePQ
            Eprime + Q ⇌ EprimeQ
            Eprime <--> E
        end
    end
    screen = ER.Enumeration._seed_candidate_screen(_testhelper_candidate(base))
    bound = [:A, :B, :P, :Q]
    for bits in 0:15
        xs = bound[[isodd(bits >> (i - 1)) for i in eachindex(bound)]]
        re = _testhelper_flip_flags(base, _testhelper_binds(base, xs...))
        predicates = !ER.Mechanisms.has_turnover_cycle(base.catalytic, re) &&
            ER.Enumeration._has_vmax(base.catalytic, re, base.catalytic.substrates) &&
            ER.Enumeration._has_vmax(base.catalytic, re, base.catalytic.products) &&
            !ER.Enumeration._chemistry_equilibrates_both_sides(_testhelper_candidate(base),
                                                               re)
        passes = :B in xs || :P in xs
        @test (xs, screen(re), predicates) == (xs, passes, passes)
    end
end

@testset "_seed_candidate_screen refuses a graph that holds a chemistry isomerization" begin
    # A base has every chemistry isomerization of its seed merged, and the screen takes
    # each chemistry node for a merged complex, so it refuses the seed itself.
    seed = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            EP ⇌ E + P
        end
    end
    @test_throws(ErrorException("_seed_candidate_screen: the seed base holds a chemistry " *
                                "isomerization; a base has every chemistry " *
                                "isomerization merged"),
                 EnzymeRates.Enumeration._seed_candidate_screen(
                     _testhelper_candidate(seed)))
end

@testset "bi-bi init_mechanisms structural golden" begin
    # Canonical, derivation-free key for one Mechanism: per kinetic group,
    # the sorted set of (from form, to form, bound metabolite, RE/SS) tuples;
    # groups themselves sorted so the key is order-independent.
    function _testhelper_mech_struct_key(m::EnzymeRates.Mechanism)
        g = _testhelper_graph(m)
        grpkeys = [join(sort([
                       string((Symbol(g.forms[s.from]), Symbol(g.forms[s.to]),
                               _testhelper_is_binding(s) ? only(s.consumed) : :iso,
                               s.rapid_equilibrium))
                       for s in g.steps if s.group == k]), "|")
                   for k in unique(s.group for s in g.steps)]
        join(sort(grpkeys), " ;; ")
    end

    init = _testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(bi_bi_rxn))
    mech_keys = sort([_testhelper_mech_struct_key(m) for m in init])
    @test length(unique(mech_keys)) == length(mech_keys)   # no structural dups post-dedup

    fixture = joinpath(@__DIR__, "..", "fixtures", "bi_bi_init_golden.txt")
    if !isfile(fixture)
        mkpath(dirname(fixture)); write(fixture, join(mech_keys, "\n"))
        @warn "bootstrapped the bi-bi starting set's golden fixture; commit it" fixture
    end
    golden = readlines(fixture)
    @test mech_keys == golden          # permanent structural regression gate
end

@testset "init division-freeness (bi_bi_pp)" begin
    # Every enumerated init mechanism's derived rate equation must stay finite
    # when any single metabolite concentration is zero (real data has zeros).
    # `isfinite` suffices here: a residual coupling that survived the
    # concentration-GCD would put the same 1/conc factor in BOTH numerator and
    # denominator, so a zeroed metabolite yields Inf/Inf = NaN, which isfinite
    # catches (no separate != 0 check needed).
    mets = [:A, :B, :P, :Q]
    for m in unique!(collect(
        _testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(bi_bi_pp_rxn))))
        params, Keq =
            _testhelper_random_independent_params(m; rng = Random.MersenneTwister(1))
        rate = compile_rate_equation(m)
        for zeroed in mets
            cvals = Tuple(n == zeroed ? 0.0 : 1.0 for n in mets)
            concs = NamedTuple{Tuple(mets)}(cvals)
            v = rate(concs, params, Keq)
            @test isfinite(v)
        end
    end
end

@testset "seed_mechanisms" begin
    # Tag-stripped skeleton: normalize every regulator state to :OnlyA so the
    # 2^n one-ligand-site state assignments of a lineage collapse to one key.
    # The catalytic backbone and allosteric_states are preserved.
    _testhelper_skeleton_key(m) = hash(EnzymeRates.Mechanism(
        m.catalytic, EnzymeRates.Mechanisms.Allostery(m.allosteric.allosteric_states,
        m.allosteric.oligomeric_state,
        [EnzymeRates.Mechanisms.RegulatorySite(
            s.ligands, s.multiplicity,
            fill(:OnlyA, length(s.allosteric_states)))
                 for s in m.allosteric.regulatory_sites])))

    # The allosteric state of ligand `reg` wherever it sits, or :none.
    function _testhelper_state_of(m, reg)
        for site in m.allosteric.regulatory_sites
            for (lig, st) in zip(site.ligands,
                                 site.allosteric_states)
                lig == reg && return st
            end
        end
        :none
    end

    # The seeds of a reaction with two undesignated allosteric regulators, both required.
    # Their names differ from the `rxn` and `seeds` that other subtests assign.
    rxn_xy = @enzyme_reaction begin
        substrates: A[C6H12O6]
        products:   B[C6H12O6]
        allosteric_regulators: X, Y
        oligomeric_state: 2
    end
    seeds_xy = _testhelper_mechanisms(
        EnzymeRates.Enumeration.seed_mechanisms(rxn_xy, Set([:X, :Y]), Set{Symbol}()))

    @testset "undesignated: skeletons × 2²" begin
        @test !isempty(seeds_xy)
        # Every seed is a fully-regulated allosteric mechanism with X and Y each at their
        # own single-ligand site, neither tagged :NonequalAI.
        for s in seeds_xy
            @test _testhelper_is_allosteric(s)
            @test EnzymeRates.Enumeration._bound_allo_regs(s) == Set([:X, :Y])
            sites = s.allosteric.regulatory_sites
            @test length(sites) == 2
            @test all(length(si.ligands) == 1 for si in sites)
            @test :NonequalAI ∉ [st for si in sites for st in si.allosteric_states]
        end
        # Each lineage contributes exactly 2² = 4 state assignments.
        skels = Dict{UInt64, Int}()
        for s in seeds_xy
            k = _testhelper_skeleton_key(s)
            skels[k] = get(skels, k, 0) + 1
        end
        @test all(==(4), values(skels))
        @test length(seeds_xy) == 4 * length(skels)
    end

    @testset "designated types collapse to ×1" begin
        rxn_d = @enzyme_reaction begin
            substrates: A[C6H12O6]
            products:   B[C6H12O6]
            allosteric_regulators: X::Activator, Y::Inhibitor
            oligomeric_state: 2
        end
        seeds_d =
            _testhelper_mechanisms(EnzymeRates.Enumeration.seed_mechanisms(
                rxn_d, Set([:X, :Y]), Set{Symbol}()))
        @test !isempty(seeds_d)
        # One state assignment per lineage: seed count equals the skeleton count.
        skels_d = Set(_testhelper_skeleton_key(s) for s in seeds_d)
        @test length(seeds_d) == length(skels_d)
        # The same catalytic-allostery skeletons as the undesignated build.
        @test length(seeds_xy) == 4 * length(seeds_d)
        # An activator seeds as :OnlyA, an inhibitor as :OnlyI.
        for s in seeds_d
            @test _testhelper_state_of(s, :X) == :OnlyA
            @test _testhelper_state_of(s, :Y) == :OnlyI
        end
    end

    @testset "required vs optional" begin
        rxn = @enzyme_reaction begin
            substrates: A[C6H12O6]
            products:   B[C6H12O6]
            allosteric_regulators: X, Y, Z
            oligomeric_state: 2
        end
        seeds = _testhelper_mechanisms(
            EnzymeRates.Enumeration.seed_mechanisms(rxn, Set([:X, :Y]), Set{Symbol}()))
        @test !isempty(seeds)
        for s in seeds
            @test issubset(Set([:X, :Y]), EnzymeRates.Enumeration._bound_allo_regs(s))
            @test !(:Z in EnzymeRates.Enumeration._bound_allo_regs(s))
        end
    end

    @testset "per-lineage floor invariant" begin
        n_required = 2
        # A required allosteric regulator adds one dissociation constant; the two
        # required regulators additionally lift the mechanism to two
        # conformations, so a seed carries its base catalytic count + n_required
        # + 1 (L). Compile is slow; sample a few seeds.
        for s in seeds_xy[1:min(3, length(seeds_xy))]
            base = _testhelper_plain_of(s)
            base_count = _testhelper_fitted(base)
            seed_count = _testhelper_fitted(s)
            @test seed_count == base_count + n_required + 1
        end
    end

    @testset "competitive-only: non-allosteric seeds, no L" begin
        rxn = @enzyme_reaction begin
            substrates: A[C6H12O6]
            products:   B[C6H12O6]
            competitive_inhibitors: I
        end
        seeds = _testhelper_mechanisms(
            EnzymeRates.Enumeration.seed_mechanisms(rxn, Set{Symbol}(), Set([:I])))
        @test !isempty(seeds)
        # No allosteric-lifting move fires: every seed is a plain mechanism that
        # binds I as a dead-end competitive binding, and carries no L.
        for s in seeds
            @test !_testhelper_is_allosteric(s)
            @test :I in EnzymeRates.Enumeration._bound_comp_inhibitors(
                _testhelper_candidate(s))
        end
        # Floor is base + n_required_comp (no L). Uni-uni has three starting mechanisms,
        # its seed and the two merged variants of its iso version. I binds free E of the
        # seed, and free E, free Eprime or both of each variant, as it competes with A,
        # with B or with both, so the seeds come one, three and three from the bases in
        # their order.
        inits = _testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(rxn))
        @test length(inits) == 3 && length(seeds) == 7
        for (s, base) in zip(seeds, inits[[1, 2, 2, 2, 3, 3, 3]])
            fp = parameters(s)
            @test length(fp) == _testhelper_fitted(base) + 1
            @test !(:L in fp)
        end
    end
end

@testset "seed_mechanisms errors when no mechanism binds every required regulator" begin
    # No reaction that declares its regulators is known to reach this error: uni-uni with
    # S, with P, or with S and P as their own competitive inhibitors; uni-uni with S as its
    # own inhibitor and S and P sharing the catalytic site; uni-bi with S; bi-uni with P;
    # and uni-uni with S as a required allosteric regulator all have seeds. So the test
    # requires a competitive inhibitor that the reaction does not declare, which no move
    # binds, and the beam must say so rather than return nothing.
    err = try
        _testhelper_mechanisms(EnzymeRates.Enumeration.seed_mechanisms(
            uni_uni_rxn, Set{Symbol}(), Set([:I]))); nothing
    catch e
        e
    end
    @test err isa ErrorException
    # The user calls `candidate_mechanisms`, so the message names it.
    @test startswith(err.msg, "candidate_mechanisms: no mechanism binds every required " *
                              "regulator")
    @test occursin("required regulator", err.msg)
    @test occursin("competitive inhibitors: I", err.msg)
    @test occursin("allosteric regulators: none", err.msg)
    @test occursin("binds only enzyme forms it does not bind as a substrate or product, " *
                   "and only where its complex is not redundant. Mark a regulator " *
                   "optional", err.msg)
    @test occursin("optional_competitive_inhibitors", err.msg)
end

@testset "seed_mechanisms: a uni-uni substrate inhibits its iso mechanisms" begin
    # Uni-uni with S as its own competitive inhibitor. A copy of S binds no form where S
    # itself is free: free E in the ordinary seed and in each iso variant. In the ordinary
    # seed every form but E holds S or P, so the seed binds no copy. In the two merged iso
    # variants S's productive binding at E leads straight to the merged complex EprimeP,
    # at steady state in one, and S binds no Eprime form productively, so S bound at a
    # second site of free Eprime is a complex of its own: the copy competing with P, or
    # with S and P, binds free Eprime alone. Its complex is a dead end, so the rate at
    # zero P has an S² term in its denominator, substrate inhibition, and the data
    # determine all 5 constants each mechanism fits. The copy at free E would only
    # reweigh the term of EprimeP, and where S binds E at steady state the data would
    # determine 4 of its 5 constants.
    rxn = @enzyme_reaction begin
        substrates: S[C]
        products: P[C]
        competitive_inhibitors: S
    end
    s_slow_eprime = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            Eprime + S ⇌ EprimeSmod
            E + S <--> EprimeP
            Eprime <--> E
            Eprime + P ⇌ EprimeP
        end
    end
    p_slow_eprime = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            Eprime + S ⇌ EprimeSmod
            E + S ⇌ EprimeP
            Eprime <--> E
            Eprime + P <--> EprimeP
        end
    end
    s_slow_e = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ESmod
            E + S <--> EprimeP
            Eprime <--> E
            Eprime + P ⇌ EprimeP
        end
    end
    seeds = _testhelper_mechanisms(
        EnzymeRates.Enumeration.seed_mechanisms(rxn, Set{Symbol}(), Set([:S])))
    @test length(seeds) == 2
    @test Set(seeds) == Set([s_slow_eprime, p_slow_eprime])
    for m in (s_slow_eprime, p_slow_eprime)
        @test (_testhelper_fitted(m), _testhelper_identifiable_rank(m)) == (5, 5)
    end
    @test (_testhelper_fitted(s_slow_e), _testhelper_identifiable_rank(s_slow_e)) == (5, 4)
end

@testset "candidate_mechanisms: a uni-uni product inhibits its iso mechanisms" begin
    # Uni-uni with P as its own competitive inhibitor, the mirror of the testset above. In
    # the ordinary seed P binds free E, and every other form holds S or P, so the seed
    # binds no copy. In the two merged iso variants P binds free Eprime alone, so a copy of
    # P binds there in no pattern; competing with S, or with S and P, it binds free E,
    # where it is a complex of its own: product inhibition with a P² term in the rate's
    # denominator at zero S. Two mechanisms, both iso, and the data determine all 5
    # constants each fits.
    rxn = @enzyme_reaction begin
        substrates: S[C]
        products: P[C]
        competitive_inhibitors: P
    end
    s_slow_e = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + P ⇌ EPmod
            E + S <--> EprimeP
            Eprime <--> E
            Eprime + P ⇌ EprimeP
        end
    end
    p_slow_e = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + P ⇌ EPmod
            E + S ⇌ EprimeP
            Eprime <--> E
            Eprime + P <--> EprimeP
        end
    end
    found = _testhelper_mechanisms(EnzymeRates.Enumeration.candidate_mechanisms(rxn))
    @test length(found) == 2
    @test Set(found) == Set([s_slow_e, p_slow_e])
    for m in found
        @test (_testhelper_fitted(m), _testhelper_identifiable_rank(m)) == (5, 5)
    end
end

@testset "seed_mechanisms binds a bi-bi substrate as its own inhibitor" begin
    # Bi-bi with A as its own inhibitor has placements that create a new complex.
    bibi = @enzyme_reaction begin
        substrates: A[C], B[N]
        products: P[C], Q[N]
        competitive_inhibitors: A
    end
    seeds = _testhelper_mechanisms(
        EnzymeRates.Enumeration.seed_mechanisms(bibi, Set{Symbol}(), Set([:A])))
    @test !isempty(seeds)
    @test all(m -> EnzymeRates.Enumeration._assert_emission_rules(
        _testhelper_candidate(m)) === nothing, seeds)
    @test all(m -> :A in EnzymeRates.Enumeration._bound_comp_inhibitors(
        _testhelper_candidate(m)), seeds)
end

@testset "candidate_mechanisms: a bi-bi substrate's copy competes with the substrate" begin
    # Bi-bi with A as its own inhibitor. A copy of A binds no form where A is free, but it
    # may still compete with A. In the Theorell–Chance mechanism below, where B's binding
    # gives off Q and leaves EP, A is free at E, B at EA, Q at EA (into the dead-end
    # complex EAQ) and at EP, and P at E. The copy competing with A and Q binds where Q is
    # free but neither A nor Q sits: EP alone, since EA holds A and A binds E. Its site
    # overlaps those of A and Q, and the data determine all 7 constants.
    rxn = @enzyme_reaction begin
        substrates: A[C], B[N]
        products: P[C], Q[N]
        competitive_inhibitors: A
    end
    at_EP = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A <--> EA
            E + P <--> EP
            EA + Q ⇌ EAQ
            EA + B <--> EP + Q
            EP + A ⇌ EAmodP
        end
    end
    found = _testhelper_mechanisms(EnzymeRates.Enumeration.candidate_mechanisms(rxn))
    @test at_EP in found
    @test (_testhelper_fitted(at_EP), _testhelper_identifiable_rank(at_EP)) == (7, 7)
end

@testset "seed_mechanisms grows the merged and Theorell–Chance seeds" begin
    ER = EnzymeRates
    # A required dead-end inhibitor is placed on every init mechanism, the merged and
    # Theorell–Chance variants included, so some seed carries a fused binding.
    rxn = @enzyme_reaction begin
        substrates: A[C], B[N]
        products: P[C], Q[N]
        competitive_inhibitors: I
    end
    seeds = _testhelper_mechanisms(
        ER.Enumeration.seed_mechanisms(rxn, Set{Symbol}(), Set([:I])))
    _testhelper_fused(m) =
        (c = _testhelper_candidate(m);
         any(e -> _testhelper_is_fused(c, e), m.catalytic.steps))
    @test all(m -> :I in ER.Enumeration._bound_comp_inhibitors(_testhelper_candidate(m)),
              seeds)
    @test any(_testhelper_fused, seeds)
end

@testset "seed_mechanisms wave-parallel equivalence" begin
    # Inline serial FIFO BFS = the reference the parallel version must match. It expands
    # every seed node and returns those the enumerator returns (`_enumerator_returns`).
    _testhelper_binds_all_required(m, req_allo, req_comp) =
        issubset(req_allo, EnzymeRates.Enumeration._bound_allo_regs(m)) &&
        issubset(req_comp,
                 EnzymeRates.Enumeration._bound_comp_inhibitors(_testhelper_candidate(m)))
    function _testhelper_serial_seed_reference(rxn, req_allo, req_comp)
        visited = Set{UInt64}()
        queue = EnzymeRates.Mechanism[]
        seeds = EnzymeRates.Mechanism[]
        _testhelper_enq(m) = begin
            h = hash(m)
            h in visited && return
            push!(visited, h); push!(queue, m)
            _testhelper_binds_all_required(m, req_allo, req_comp) && push!(seeds, m)
        end
        for m in _testhelper_mechanisms(EnzymeRates.Enumeration._base_tier(
                unique(EnzymeRates.Enumeration.init_mechanisms(rxn)), rxn))
            _testhelper_enq(m)
        end
        while !isempty(queue)
            m = popfirst!(queue)
            lifted = isempty(req_allo) ? [] : !_testhelper_is_allosteric(m) ?
                _testhelper_move(EnzymeRates.Enumeration._expand_to_allosteric, m, rxn) :
                _testhelper_move(EnzymeRates.Enumeration._expand_add_allosteric_regulator,
                                 m, rxn)
            for c in [lifted;
                      _testhelper_move(
                          EnzymeRates.Enumeration._expand_add_dead_end_regulator, m, rxn)]
                EnzymeRates.Enumeration._is_seed_node(_testhelper_candidate(c), rxn,
                                                      req_allo, req_comp) &&
                    _testhelper_enq(c)
            end
        end
        filter(m -> EnzymeRates.Enumeration._enumerator_returns(_testhelper_candidate(m)),
               seeds)
    end

    req = Set([:R])
    empty = Set{Symbol}()
    got = _testhelper_mechanisms(
        EnzymeRates.Enumeration.seed_mechanisms(uni_uni_allo_reg, req, empty))
    ref = _testhelper_serial_seed_reference(uni_uni_allo_reg, req, empty)

    @test got == ref                                   # same seeds, same order
    @test !isempty(got)                                # the case is non-trivial
    @test allunique(hash.(got))                        # no duplicate structures
    @test all(m -> _testhelper_binds_all_required(m, req, empty), got)
    # deterministic
    @test _testhelper_mechanisms(
        EnzymeRates.Enumeration.seed_mechanisms(uni_uni_allo_reg, req, empty)) == got
end

@testset "seed_mechanisms drops a seed the guard rejects" begin
    ER = EnzymeRates
    rxn = @enzyme_reaction begin
        substrates: A[CX], B[N]
        products: P[C], Q[NX]
        allosteric_regulators: R
        oligomeric_state: 2
        shared_catalytic_site: (A, P)
    end
    seeds = _testhelper_mechanisms(
        ER.Enumeration.seed_mechanisms(rxn, Set([:R]), Set{Symbol}()))
    # Aggregate regression pin over the whole seed set: the search reaches 8,650 seeds and
    # the enumerator drops 2,290 of them. 324 fail the hyperbolic rule, 78 keep a form
    # that only bindings they exclude enter (`_kept_forms_keep_a_binding`), and the guard
    # rejects 1,888: 612 `_FILLED`, 552 `_PUMPED`, 380 `_FAST_STEP_PINNED` and 344
    # `_BRIDGE`.
    @test length(seeds) == 6360
    @test all(_testhelper_is_valid, seeds)
    # The six-step ping-pong with every binding and the second half-reaction at rapid
    # equilibrium is degenerate, so the search binds R to its flip children instead
    # (`_base_tier`). Three versions of two of them, each with R::OnlyA. With both
    # half-reactions at steady state and both tagged :OnlyA the guard admits the
    # mechanism, and it is a seed. With Q's release at steady state instead, the same
    # tags fail admission's face condition (`_BRIDGE`), and the second half-reaction
    # tagged alone leaves the inactive conformation the two sides of the
    # rapid-equilibrium step EB_res_plusA_minusP ⇌ EQ joined (`_FAST_STEP_PINNED`):
    # neither is a seed. On every such flip child the guard admits the first
    # half-reaction alone :OnlyA, which it refused (`_SPLIT`) on the degenerate mechanism.
    both = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        oligomeric_state: 2
        steps: begin
            E + A ⇌ EA                                        :: EqualAI
            EA <--> EP_res_plusA_minusP                    :: OnlyA
            EP_res_plusA_minusP ⇌ E_res_plusA_minusP + P  :: EqualAI
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP  :: EqualAI
            EB_res_plusA_minusP <--> EQ                    :: OnlyA
            EQ ⇌ E + Q                                        :: EqualAI
        end
        regulatory_site(2): R::OnlyA
    end
    @test both ∈ seeds
    both_q_slow = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        oligomeric_state: 2
        steps: begin
            E + A ⇌ EA                                        :: EqualAI
            EA <--> EP_res_plusA_minusP                    :: OnlyA
            EP_res_plusA_minusP ⇌ E_res_plusA_minusP + P  :: EqualAI
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP  :: EqualAI
            EB_res_plusA_minusP ⇌ EQ                       :: OnlyA
            EQ <--> E + Q                                     :: EqualAI
        end
        regulatory_site(2): R::OnlyA
    end
    @test ER.Derivation._guard(both_q_slow).fault === ER.Derivation._BRIDGE
    @test both_q_slow ∉ seeds
    half2_q_slow = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        oligomeric_state: 2
        steps: begin
            E + A ⇌ EA                                        :: EqualAI
            EA <--> EP_res_plusA_minusP                    :: EqualAI
            EP_res_plusA_minusP ⇌ E_res_plusA_minusP + P  :: EqualAI
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP  :: EqualAI
            EB_res_plusA_minusP ⇌ EQ                       :: OnlyA
            EQ <--> E + Q                                     :: EqualAI
        end
        regulatory_site(2): R::OnlyA
    end
    v = ER.Derivation._guard(half2_q_slow)
    @test (v.fault, ER.Mechanisms.step_text(half2_q_slow.catalytic, v.edge)) ==
          (ER.Derivation._FAST_STEP_PINNED, "EB_res_plusA_minusP ⇌ EQ")
    @test half2_q_slow ∉ seeds
    # The search builds both, so the guard is what keeps them out. Their plain mechanism,
    # the flip child with Q's release at steady state, is in the base tier, and the
    # search's step from it (`_seed_node_children`) gives both: the tagging move
    # (`_expand_to_allosteric`) tags chemistry groups alone :OnlyA and places R::OnlyA at
    # a new site.
    q_slow = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            EP_res_plusA_minusP ⇌ E_res_plusA_minusP + P
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            EQ <--> E + Q
        end
    end
    @test q_slow ∈ _testhelper_mechanisms(
        ER.Enumeration._base_tier(unique(ER.Enumeration.init_mechanisms(rxn)), rxn))
    built = _testhelper_mechanisms(only(ER.Enumeration._seed_node_children(
        [_testhelper_candidate(q_slow)], rxn, Set([:R]), Set{Symbol}())))
    @test both_q_slow ∈ built
    @test half2_q_slow ∈ built
end

@testset "candidate_mechanisms expands degenerate seeds instead of fitting them" begin
    rxn = @enzyme_reaction begin
        substrates: A[CX], B[N]
        products: P[C], Q[NX]
    end
    seeds = unique!(
        collect(_testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(rxn))))
    degenerate = filter(m -> EnzymeRates.Enumeration._degenerate(_testhelper_candidate(m)),
                        seeds)
    # The seven ordinary ping-pong seeds and the 4 iso ping-pong seeds with a dead-end
    # complex.
    @test length(degenerate) == 11
    base = [c.mechanism for c in EnzymeRates.Enumeration.candidate_mechanisms(rxn)]
    @test !any(EnzymeRates.Enumeration._degenerate, _testhelper_candidate.(base))
    cures =
        unique!([c for m in degenerate
                 for c in _testhelper_move(EnzymeRates.Enumeration._expand_re_to_ss, m)
                 if !EnzymeRates.Enumeration._degenerate(_testhelper_candidate(c))])
    @test length(cures) == 33                      # three per ping-pong seed
    # Only a flip changes which steps are at rapid equilibrium, so every other move leaves
    # a degenerate seed's child degenerate.
    kids = _testhelper_children(
        rxn, EnzymeRates.Mechanism[degenerate...])
    @test Set(filter(m -> !EnzymeRates.Enumeration._degenerate(_testhelper_candidate(m)),
                     kids)) == Set(cures)
    @test Set(base) ==
          Set(vcat(filter(m -> !EnzymeRates.Enumeration._degenerate(
                               _testhelper_candidate(m)), seeds), cures))
    @test length(base) == 361
end

@testset "starting mechanisms of the ping-pong bi-bi with R required" begin
# Built once for the two testsets inside: the call takes 10 s in a fresh process.
starting_with_R = EnzymeRates.Enumeration.candidate_mechanisms(
    @enzyme_reaction begin
        substrates: A[CX], B[N]
        products: P[C], Q[NX]
        allosteric_regulators: R
        oligomeric_state: (1, 2)
    end)

@testset "seed_mechanisms starts from the base tier" begin
    # Aggregate regression pins over two whole starting sets. The search binds R to the 361
    # mechanisms of the base tier, none of them degenerate, and the moves that bind it keep
    # every rapid-equilibrium flag, so no starting mechanism is degenerate.
    ER = EnzymeRates
    starting = starting_with_R
    @test length(starting) == 22074
    @test !any(ER.Enumeration._degenerate, starting)
    rxn_inhibited = @enzyme_reaction begin
        substrates: A[CX], B[N]
        products: P[C], Q[NX]
        competitive_inhibitors: I
        oligomeric_state: (1, 2)
    end
    @test length(ER.Enumeration.candidate_mechanisms(rxn_inhibited)) == 2755
end

@testset "starting mechanisms hold one half-reaction :OnlyA and a :NonequalAI pair" begin
    # With R required the starting mechanisms are grown from the base tier by the tagging
    # and regulator moves (`seed_mechanisms`), never by `_expand_change_allo_state`. On the
    # six-step ping-pong with both half-reactions at steady state they hold the version
    # whose inactive conformation stops the first half-reaction alone, and the version
    # whose inactive conformation binds A and B with constants of its own: A's and B's
    # bindings tagged :OnlyA are refused, so the tagging move tags them :NonequalAI. Each
    # binds R. Both have one subunit; the reaction allows one or two.
    half1 = @enzyme_mechanism begin
        substrates: A, B ; products: P, Q ; oligomeric_state: 1
        steps: begin
            E + A ⇌ EA                                   :: EqualAI
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP :: EqualAI
            E + Q ⇌ EQ                                   :: EqualAI
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP :: EqualAI
            EA <--> EP_res_plusA_minusP                  :: OnlyA
            EB_res_plusA_minusP <--> EQ                  :: EqualAI
        end
        regulatory_site(1): R::OnlyA
    end
    a_b_nonequal = @enzyme_mechanism begin
        substrates: A, B ; products: P, Q ; oligomeric_state: 1
        steps: begin
            E + A ⇌ EA                                   :: NonequalAI
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP :: NonequalAI
            E + Q ⇌ EQ                                   :: EqualAI
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP :: EqualAI
            EA <--> EP_res_plusA_minusP                  :: EqualAI
            EB_res_plusA_minusP <--> EQ                  :: EqualAI
        end
        regulatory_site(1): R::OnlyA
    end
    starting = _testhelper_mechanisms(starting_with_R)
    @test half1 in starting
    @test a_b_nonequal in starting
end

end # starting mechanisms of the ping-pong bi-bi with R required

@testset "a declared activator is never :OnlyI in a starting mechanism" begin
    # With R required, every starting mechanism of the uni-uni reaction binds R at a site
    # of its own. The tagging move emits its child with the chemistry alone :OnlyA twice
    # more, with R at a site tagged :OnlyA and tagged :OnlyI, and the regulator move gives
    # R to the tagging move's other children. An activator binds the active conformation,
    # so no starting mechanism holds R :OnlyI when R is declared one; with R declared
    # neither way some starting mechanism does.
    function _testhelper_states_of_R(rxn)
        starting = _testhelper_mechanisms(EnzymeRates.Enumeration.candidate_mechanisms(rxn))
        [only(state for site in m.allosteric.regulatory_sites
              for (ligand, state) in zip(site.ligands, site.allosteric_states)
              if ligand === :R)
         for m in starting]
    end
    activator = _testhelper_states_of_R(@enzyme_reaction begin
        substrates: S[C]
        products: P[C]
        allosteric_regulators: R::Activator
    end)
    @test !isempty(activator)
    @test :OnlyI ∉ activator
    undeclared = _testhelper_states_of_R(@enzyme_reaction begin
        substrates: S[C]
        products: P[C]
        allosteric_regulators: R
    end)
    @test :OnlyI in undeclared
end

@testset "_base_tier replaces a degenerate seed by the flips that cure it" begin
    # The undecorated ping-pong seed. Its steady-state chemistry EA → E(P; res) is a
    # qualifying chain, so the flip rule keeps its flanks, the A and P bindings, at rapid
    # equilibrium. The rapid-equilibrium chemistry E(B; res) ⇌ EQ is left by the B and
    # the Q binding, both rapid equilibrium, so the seed is degenerate. Each of the other
    # three groups alone raises the segment count, and each flip cures the seed: it turns
    # that chemistry steady state, or one of its two exits.
    ER = EnzymeRates
    rxn = @enzyme_reaction begin
        substrates: A[CX], B[N]
        products: P[C], Q[NX]
    end
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            E + Q ⇌ EQ
        end
    end
    chemistry_flipped = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP <--> EQ
            E + Q ⇌ EQ
        end
    end
    b_flipped = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B <--> EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            E + Q ⇌ EQ
        end
    end
    q_flipped = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            E + A ⇌ EA
            EA <--> EP_res_plusA_minusP
            E_res_plusA_minusP + P ⇌ EP_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            E + Q <--> EQ
        end
    end
    @test ER.Enumeration._degenerate(_testhelper_candidate(seed))
    base = _testhelper_mechanisms(
        ER.Enumeration._base_tier(_testhelper_candidate.([seed]), rxn))
    @test length(base) == 3
    @test Set(base) == Set([chemistry_flipped, b_flipped, q_flipped])
end

@testset "_base_tier replaces a degenerate iso seed" begin
    # The iso ping-pong seed with its iso step at the covalent form and the dead-end
    # complex EAQ, which joins A's and Q's groups. As in the ordinary seed, the
    # rapid-equilibrium chemistry EB_res_plusA_minusP ⇌ EQ is left by the B and the Q
    # binding, both rapid equilibrium, so the seed is degenerate. Its flip units are the
    # groups of A, Q, B, P and that chemistry. Flipping A or P leaves the chemistry and
    # both its exits RE, still degenerate; flipping the chemistry, B or Q cures it.
    ER = EnzymeRates
    seed = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            (E + A ⇌ EA, EQ + A ⇌ EAQ)
            EA <--> EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            (E + Q ⇌ EQ, EA + Q ⇌ EAQ)
        end
    end
    chemistry_flipped = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            (E + A ⇌ EA, EQ + A ⇌ EAQ)
            EA <--> EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP <--> EQ
            (E + Q ⇌ EQ, EA + Q ⇌ EAQ)
        end
    end
    b_flipped = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            (E + A ⇌ EA, EQ + A ⇌ EAQ)
            EA <--> EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            E_res_plusA_minusP + B <--> EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            (E + Q ⇌ EQ, EA + Q ⇌ EAQ)
        end
    end
    q_flipped = @enzyme_mechanism begin
        substrates: A, B; products: P, Q
        steps: begin
            (E + A ⇌ EA, EQ + A ⇌ EAQ)
            EA <--> EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP + P ⇌ EprimeP_res_plusA_minusP
            Eprime_res_plusA_minusP <--> E_res_plusA_minusP
            E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
            EB_res_plusA_minusP ⇌ EQ
            (E + Q <--> EQ, EA + Q <--> EAQ)
        end
    end
    @test ER.Enumeration._degenerate(_testhelper_candidate(seed))
    flips = _testhelper_move(ER.Enumeration._expand_re_to_ss, seed)
    @test length(flips) == 5
    @test count(m -> ER.Enumeration._degenerate(_testhelper_candidate(m)), flips) == 2
    base = _testhelper_mechanisms(
        ER.Enumeration._base_tier(_testhelper_candidate.([seed]), bi_bi_pp_rxn))
    @test length(base) == 3
    @test Set(base) == Set([chemistry_flipped, b_flipped, q_flipped])
end

@testset "_base_tier throws a degenerate seed's expansion error" begin
    # A gives its O to B. The isomerization EA ⇌ EP turns bound A into bound P with no
    # covalent residual to hold the O, so it does not conserve atoms (EPB ⇌ EPQ makes the
    # O from nothing in turn), and the atom-conservation assertion raises on the seed's
    # flip children. The cycle takes up A and B and gives off P and Q, so the guard admits
    # the seed and its flip children. With the Q binding steady state the seed has no
    # maximal rate in products (turning that binding rapid equilibrium closes an all-RE
    # turnover cycle), so it is degenerate and expanded.
    rxn_bad = @enzyme_reaction begin
        substrates: A[CO], B[N]
        products:   P[C], Q[NO]
    end
    m_bad = @enzyme_mechanism begin
        substrates: A, B
        products: P, Q
        steps: begin
            E + A ⇌ EA
            EA ⇌ EP
            EP + B ⇌ EPB
            EPB ⇌ EPQ
            EPQ ⇌ EQ + P
            E + Q <--> EQ
        end
    end
    @test EnzymeRates.Enumeration._degenerate(_testhelper_candidate(m_bad))
    err = try
        _testhelper_mechanisms(EnzymeRates.Enumeration._base_tier(
            _testhelper_candidate.([m_bad]), rxn_bad)); nothing
    catch e
        e
    end
    @test err isa ErrorException
    # The error is the assertion's: the isomerization EA → EP loses A's O.
    @test occursin("atom-non-conserving step EA → EP", err.msg)
    @test occursin("= Dict(:O => -1)", err.msg)
end

@testset "_base_tier keeps every flip child the guard admits" begin
    # Every step is rapid equilibrium, so the catalytic cycle E, ES, EP, F turns over
    # at rapid equilibrium: the seed is degenerate and expanded. The six flips of two steps
    # of the ring cut it, and each passes every face of the guard: the conformations flip
    # at E, so F needs no rapid-equilibrium link to it. No failure is recorded.
    ER = EnzymeRates
    rxn = @enzyme_reaction begin
        substrates: S[C]
        products: P[C]
    end
    seed = @_testhelper_unguarded @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ES      :: EqualAI
            ES ⇌ EP       :: EqualAI
            EP ⇌ F + P      :: EqualAI
            F ⇌ E             :: EqualAI
        end
    end
    # Untyped: inside `T[...]` the parser reads `begin` as an index keyword.
    kept = [
        (@enzyme_mechanism begin
            substrates: S
            products: P
            steps: begin
                E + S <--> ES   :: EqualAI
                ES <--> EP    :: EqualAI
                EP ⇌ F + P      :: EqualAI
                F ⇌ E             :: EqualAI
            end
        end),
        (@enzyme_mechanism begin
            substrates: S
            products: P
            steps: begin
                E + S <--> ES   :: EqualAI
                ES ⇌ EP       :: EqualAI
                EP <--> F + P   :: EqualAI
                F ⇌ E             :: EqualAI
            end
        end),
        (@enzyme_mechanism begin
            substrates: S
            products: P
            steps: begin
                E + S ⇌ ES      :: EqualAI
                ES <--> EP    :: EqualAI
                EP <--> F + P   :: EqualAI
                F ⇌ E             :: EqualAI
            end
        end),
        (@enzyme_mechanism begin
            substrates: S
            products: P
            steps: begin
                E + S <--> ES   :: EqualAI
                ES ⇌ EP       :: EqualAI
                EP ⇌ F + P      :: EqualAI
                F <--> E          :: EqualAI
            end
        end),
        (@enzyme_mechanism begin
            substrates: S
            products: P
            steps: begin
                E + S ⇌ ES      :: EqualAI
                ES <--> EP    :: EqualAI
                EP ⇌ F + P      :: EqualAI
                F <--> E          :: EqualAI
            end
        end),
        @enzyme_mechanism begin
            substrates: S
            products: P
            steps: begin
                E + S ⇌ ES      :: EqualAI
                ES ⇌ EP       :: EqualAI
                EP <--> F + P   :: EqualAI
                F <--> E          :: EqualAI
            end
        end]
    @test ER.Enumeration._degenerate(_testhelper_candidate(seed))
    @test length(_testhelper_move(ER.Enumeration._expand_re_to_ss, seed)) == 6
    @test all(_testhelper_is_valid, _testhelper_move(ER.Enumeration._expand_re_to_ss, seed))
    base = _testhelper_mechanisms(
        ER.Enumeration._base_tier(_testhelper_candidate.([seed]), rxn))
    @test length(base) == 6
    @test Set(base) == Set(kept)
end

@testset "candidate_mechanisms starts from seeds that bind every required regulator" begin
    # A required competitive inhibitor makes the beam start from `seed_mechanisms`; the
    # unregulated `init_mechanisms` mechanisms are not among them. Of those three, the
    # ordinary seed, where S and P are free only at E, binds I at E, and each merged
    # variant of the iso version binds I where it competes with S (free E), with P (free
    # Eprime) or with both. Seven mechanisms, and the data determine every constant each
    # fits.
    ER = EnzymeRates
    rxn = @enzyme_reaction begin
        substrates: S[C]
        products: P[C]
        competitive_inhibitors: I
    end
    ordinary = @enzyme_mechanism begin
        substrates: S; products: P; modifiers: I
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            E + P ⇌ EP
            E + I ⇌ EI
        end
    end
    # The iso variant with S's binding into EprimeP at steady state, I at E, at Eprime and
    # at both.
    s_slow_e = @enzyme_mechanism begin
        substrates: S; products: P; modifiers: I
        steps: begin
            E + S <--> EprimeP
            Eprime <--> E
            Eprime + P ⇌ EprimeP
            E + I ⇌ EI
        end
    end
    s_slow_eprime = @enzyme_mechanism begin
        substrates: S; products: P; modifiers: I
        steps: begin
            E + S <--> EprimeP
            Eprime <--> E
            Eprime + P ⇌ EprimeP
            Eprime + I ⇌ EprimeI
        end
    end
    s_slow_both = @enzyme_mechanism begin
        substrates: S; products: P; modifiers: I
        steps: begin
            E + S <--> EprimeP
            Eprime <--> E
            Eprime + P ⇌ EprimeP
            (E + I ⇌ EI, Eprime + I ⇌ EprimeI)
        end
    end
    # The iso variant with P's binding into EprimeP at steady state, the same three.
    p_slow_e = @enzyme_mechanism begin
        substrates: S; products: P; modifiers: I
        steps: begin
            E + S ⇌ EprimeP
            Eprime <--> E
            Eprime + P <--> EprimeP
            E + I ⇌ EI
        end
    end
    p_slow_eprime = @enzyme_mechanism begin
        substrates: S; products: P; modifiers: I
        steps: begin
            E + S ⇌ EprimeP
            Eprime <--> E
            Eprime + P <--> EprimeP
            Eprime + I ⇌ EprimeI
        end
    end
    p_slow_both = @enzyme_mechanism begin
        substrates: S; products: P; modifiers: I
        steps: begin
            E + S ⇌ EprimeP
            Eprime <--> E
            Eprime + P <--> EprimeP
            (E + I ⇌ EI, Eprime + I ⇌ EprimeI)
        end
    end
    expected = [ordinary, s_slow_e, s_slow_eprime, s_slow_both, p_slow_e, p_slow_eprime,
                p_slow_both]
    base = [c.mechanism for c in ER.Enumeration.candidate_mechanisms(rxn)]
    @test length(base) == 7
    @test Set(base) == Set(expected)
    @test allunique(expected)
    @test all(m -> :I in ER.Enumeration._bound_comp_inhibitors(_testhelper_candidate(m)),
              base)
    @test Set(base) == Set(_testhelper_mechanisms(
        ER.Enumeration.seed_mechanisms(rxn, Set{Symbol}(), Set([:I]))))
    for m in expected
        @test _testhelper_identifiable_rank(m) == _testhelper_fitted(m)
    end
end

@testset "rank of the iso starting mechanisms" begin
    # Aggregate check over whole starting sets: the number of constants the data
    # determine (`_testhelper_identifiable_rank`) against the number fitted. A seed or
    # variant with one iso step that is not degenerate is at rank on the three reactions.
    # On bi_bi_pp_rxn the only phantoms are the 8 variants with both iso steps, none of
    # which has a dead-end complex, and 6 of the 12 replacements (`_base_tier`) of the 4
    # degenerate iso seeds, each of which has one iso step. The one iso seed with both iso
    # steps has no dead-end complex and is left out, so no degenerate seed has two.
    ER = EnzymeRates.Enumeration
    fitted(c) = length(_testhelper_dependent_param_exprs(c.mechanism)[2])
    determined(c) = _testhelper_identifiable_rank(c.mechanism)
    phantom(c) = determined(c) < fitted(c)
    for (rxn, n) in ((uni_uni_rxn, 2), (bi_bi_rxn, 27), (bi_bi_pp_rxn, 63))
        one_iso = [c for c in ER.init_mechanisms(rxn)
                   if _testhelper_iso_steps(c) == 1 && !ER._degenerate(c)]
        @test length(one_iso) == n
        @test count(c -> determined(c) == fitted(c), one_iso) == n
    end
    init = ER.init_mechanisms(bi_bi_pp_rxn)
    # Whether a form of candidate `c` binds a substrate and a product: a dead-end complex.
    _testhelper_dead_end(c) = any(f -> any(in((:A, :B)), f.productive) &&
                                       any(in((:P, :Q)), f.productive), c.forms)
    two_iso = [c for c in init
               if _testhelper_iso_steps(c) == 2 && !_testhelper_holds_chemistry(c)]
    @test length(two_iso) == 8
    @test filter(phantom, two_iso) == filter(!_testhelper_dead_end, two_iso)
    @test count(!_testhelper_dead_end, two_iso) == 8
    degenerate = [c for c in init if _testhelper_iso(c) && ER._degenerate(c)]
    @test length(degenerate) == 4 && all(c -> _testhelper_iso_steps(c) == 1, degenerate)
    base = ER._base_tier(degenerate, bi_bi_pp_rxn)
    @test length(base) == 12
    @test count(phantom, base) == 6

    # The first topology of three half-reactions with three chemistry isomerizations,
    # without dead-end complexes: each of its 7 iso versions has 20 variants, at rank with
    # one iso step and phantoms by one constant per further iso step.
    three_halves = @enzyme_reaction begin
        substrates: A[XGH], B[Y], C[Z]
        products: P[X], Q[YG], R[ZH]
    end
    topo = first(t for t in ER._catalytic_topologies(three_halves)
                 if count(ER._is_isomerization, t.steps) == 3)
    versions = ER._iso_versions([topo])
    @test length(versions) == 7
    for v in versions
        s = only(d for d in ER._expand_substrate_product_dead_ends([v], three_halves)
                 if length(d.forms) == length(v.forms))
        seed = _testhelper_seed(three_halves, s)
        n = _testhelper_iso_steps(seed)
        variants = ER._seed_variants(seed, three_halves)
        @test length(variants) == 20
        @test all(c -> fitted(c) - determined(c) == n - 1, variants)
    end
end

@testset "ter-bi starting mechanisms hold no dead-end complex on Eprime" begin
    # The iso seed below binds B, A and D in order, releases Q and then P from Eprime, and
    # binds A beside P on Eprime. A binds no Eprime form in its cycle, so the dead-end
    # complex EprimeAP is not built, and neither is the seed. Every iso version binds its
    # substrates on E forms, and its Eprime forms only release products, so no starting
    # mechanism holds a form on Eprime that binds a substrate. Aggregate pin over the whole
    # seed set: the 72 iso seeds that hold a dead-end complex come from the iso versions of
    # ping-pong topologies, each with a covalent form, one iso step and every dead-end
    # complex on E. Each is degenerate, so the starting set holds its flip children in its
    # place (`_base_tier`). Each fits 9 constants; the data determine all 9 in 45 of them
    # and 8 in 27.
    ER = EnzymeRates.Enumeration
    m = @enzyme_mechanism begin
        substrates: A, B, D
        products: P, Q
        steps: begin
            E + B ⇌ EB
            (EB + A ⇌ EAB, EprimeP + A ⇌ EprimeAP)
            EAB + D ⇌ EABD
            EABD <--> EprimePQ
            EprimeP + Q ⇌ EprimePQ
            Eprime + P ⇌ EprimeP
            Eprime <--> E
        end
    end
    init = ER.init_mechanisms(ter_bi_rxn)
    @test m ∉ _testhelper_mechanisms(init)
    subs, prods = (:A, :B, :D), (:P, :Q)
    @test !any(c -> any(f -> f.label === :Eprime && any(in(subs), f.productive), c.forms),
               init)
    # Whether the record of a form shows a dead-end complex: a substrate and a product.
    _testhelper_dead_end(f) = any(in(subs), f.productive) && any(in(prods), f.productive)
    seeds = filter(c -> _testhelper_iso(c) && _testhelper_holds_chemistry(c) &&
                        any(_testhelper_dead_end, c.forms), init)
    @test length(seeds) == 72
    @test all(seeds) do c
        any(_testhelper_has_residual, c.forms) && _testhelper_iso_steps(c) == 1 &&
            ER._degenerate(c) &&
            all(f -> f.label === :E, filter(_testhelper_dead_end, c.forms))
    end
    counts = [(length(_testhelper_dependent_param_exprs(c.mechanism)[2]),
               _testhelper_identifiable_rank(c.mechanism)) for c in seeds]
    @test Dict(x => count(==(x), counts) for x in unique(counts)) ==
          Dict((9, 9) => 45, (9, 8) => 27)
end
