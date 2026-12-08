# ABOUTME: Tests of src/Derivation/rate_equation_dedup_key.jl: a law's canonical form
# ABOUTME: and the key that groups the mechanisms with one rate law.

# ── Canonical form and key of a law ───────────────────────────────────────────────────

# ── Toy laws over named constants ───────────────────────────────────────────

"""The polynomial Σ c·Π x^e of `terms`, each `c => [x => e, …]`, its variables looked up
by name in `vars`."""
_testhelper_poly(vars::EnzymeRates.Derivation._Vars, terms) =
    foldl(+, (EnzymeRates.Derivation._term(EnzymeRates.Derivation._monomial(
                  (vars.index[x] => e for (x, e) in xs)...), c) for (c, xs) in terms);
          init = zero(EnzymeRates.Derivation._Poly))

"""A plain law over the concentrations `concs`, the constants `constants` and `:Keq`,
with `H`, `Q` and `D` written as `_testhelper_poly` terms; the key reads no other field."""
function _testhelper_toy_law(concs, constants, H, Q, D)
    vars = EnzymeRates.Derivation._Vars()
    foreach(x -> EnzymeRates.Derivation._var!(vars, x; conc = true), concs)
    foreach(x -> EnzymeRates.Derivation._var!(vars, x), constants)
    EnzymeRates.Derivation._var!(vars, :Keq)
    p(ts) = _testhelper_poly(vars, ts)
    EnzymeRates.Derivation._Law(vars, p(H), p(Q), p(D), [p(D)],
                                [one(EnzymeRates.Derivation._Poly)],
                                EnzymeRates.Derivation._Mono())
end

"""Reversible Michaelis–Menten over the constants `k1`, `k2`, `k3`, `k4` (and `extra`,
which no term holds): `H = A − P/Keq`, `Q = k1·k2`, `D = k3 + k2 + k1·A + k4·P`."""
_testhelper_mm_law(k1, k2, k3, k4; extra = Symbol[]) = _testhelper_toy_law(
    [:A, :P], [k1, k2, k3, k4, extra...],
    [1 => [:A => 1], -1 => [:P => 1, :Keq => -1]], [1 => [k1 => 1, k2 => 1]],
    [1 => [k3 => 1], 1 => [k2 => 1], 1 => [k1 => 1, :A => 1], 1 => [k4 => 1, :P => 1]])

"""A law whose constants come in two symmetric pairs: `a`, `b` only as `a·b` and `c`, `d`
only as `c·d`."""
_testhelper_pairs_law(a, b, c, d) = _testhelper_toy_law(
    [:A, :P], [a, b, c, d], [1 => [:A => 1], -1 => [:P => 1, :Keq => -1]],
    [1 => Pair{Symbol, Int}[]],
    [1 => Pair{Symbol, Int}[], 1 => [a => 1, b => 1, :A => 1],
     1 => [c => 1, d => 1, :P => 1]])

"""A law whose denominator holds one term `x·y` per edge `(x, y)` of a graph on the six
constants p1…p6: every constant has degree 2, so refinement alone cannot split them."""
_testhelper_graph_law(edges) = _testhelper_toy_law(
    [:A, :P], [:p1, :p2, :p3, :p4, :p5, :p6],
    [1 => [:A => 1], -1 => [:P => 1, :Keq => -1]], [1 => Pair{Symbol, Int}[]],
    [1 => [x => 1, y => 1] for (x, y) in edges])

"""A law over the concentration S and nine constants a1…a9 that multiply S alike in
`D = 1 + Σ S·a_i`: 9! labellings tie."""
_testhelper_nine_law() = _testhelper_toy_law(
    [:S], [Symbol(:a, i) for i in 1:9], [1 => [:S => 1]], [1 => Pair{Symbol, Int}[]],
    [1 => Pair{Symbol, Int}[]; [1 => [Symbol(:a, i) => 1, :S => 1] for i in 1:9]])

const _testhelper_cycle6 = [(:p1, :p2), (:p2, :p3), (:p3, :p4), (:p4, :p5), (:p5, :p6),
                            (:p6, :p1)]

"""The mechanism a toy law passes to `_canonical`: a toy law, built from polynomials, has
none, and the key reads a law's mechanism only at the leaf cap, for its id."""
const _testhelper_toy_mechanism = @enzyme_mechanism begin
    substrates: A
    products: P
    steps: begin
        E + A ⇌ EA
        EA <--> E + P
    end
end

"""The canonical form (`_canonical`) of the toy law `L`."""
_testhelper_toy_canonical(L) =
    EnzymeRates.Derivation._canonical(L, _testhelper_toy_mechanism)

@testset "renaming fitted constants keeps the key and gives the induced order" begin
    a = _testhelper_toy_canonical(_testhelper_mm_law(:a, :b, :c, :d))
    b = _testhelper_toy_canonical(_testhelper_mm_law(:w, :x, :y, :z))
    c = _testhelper_toy_canonical(_testhelper_mm_law(:z, :y, :x, :w))
    @test a.key == b.key == c.key
    @test length(a.key) == 64 && all(in("0123456789abcdef"), a.key)
    @test Dict(zip(a.order, c.order)) == Dict(:a => :z, :b => :y, :c => :x, :d => :w)
    @test a.leaves == 1 && !a.capped
    # Random renamings of three toys, each a permutation of the constant names.
    rng = Random.MersenneTwister(94)
    for L in (_testhelper_mm_law(:a, :b, :c, :d), _testhelper_pairs_law(:a, :b, :c, :d),
              _testhelper_graph_law(_testhelper_cycle6))
        names = filter(!=(:Keq), L.vars.names[.!L.vars.conc])
        cL = _testhelper_toy_canonical(L)
        for _ in 1:3
            R = _testhelper_renamed_law(L, Dict(zip(names, shuffle(rng, names))))
            cR = _testhelper_toy_canonical(R)
            @test cR.key == cL.key
            @test _testhelper_same_law_under_map(L, R, cL.order, cR.order; rng)
        end
    end
    # Swapping two constants' roles in the denominator changes the function and the key.
    swapped = _testhelper_toy_law([:A, :P], [:a, :b, :c, :d],
        [1 => [:A => 1], -1 => [:P => 1, :Keq => -1]], [1 => [:a => 1, :b => 1]],
        [1 => [:c => 1], 1 => [:b => 1], 1 => [:b => 1, :A => 1], 1 => [:d => 1, :P => 1]])
    @test _testhelper_toy_canonical(swapped).key != a.key
end

@testset "the key brings each unit to lowest terms" begin
    # Q and D times 3·a⁻²·A, and H times 2: each unit's lowest-terms form, and so the key,
    # stay the same.
    base = _testhelper_mm_law(:a, :b, :c, :d)
    v = base.vars
    m = EnzymeRates.Derivation._monomial(v.index[:a] => -2, v.index[:A] => 1)
    scaled = EnzymeRates.Derivation._Law(v, EnzymeRates.Derivation._scale(base.H, 2),
                                         EnzymeRates.Derivation._scale(base.Q * m, 3),
                                         EnzymeRates.Derivation._scale(base.D * m, 3),
                                         base.sigma, base.trees, base.shift)
    @test _testhelper_toy_canonical(scaled).key ==
          _testhelper_toy_canonical(base).key
end

@testset "the key brings each MWC unit to lowest terms" begin
    # Each unit times its own integer and monomial: H by 2, (Q_A, D_A, fA) by 3·k⁻²·c,
    # (Q_I, D_I, fI) by 5·k and the two sites' (W_A, W_I) by 7·c² and 11·c³, with c a
    # concentration and k a constant. The rate doubles and the key stays the same. Scaling
    # fA alone, fI alone or one site's W_A alone changes the rate law and the key.
    rng = Random.MersenneTwister(219)
    for (name, nsites) in ("MWC Dimer" => 0,
                           "MWC Tetramer Random Bi-Bi RE + Two Allosteric Sites" => 2)
        @testset "$name" begin
            m = only(s for s in MECHANISM_TEST_SPECS if s.name == name).mechanism
            A = EnzymeRates.Derivation._memo_law(m)
            v = A.vars
            c = findfirst(v.conc)
            k = findfirst(i -> !v.conc[i] && v.names[i] ∉ (:Keq, :L), eachindex(v.names))
            ma = EnzymeRates.Derivation._monomial(k => -2, c => 1)
            mi = EnzymeRates.Derivation._monomial(k => 1)
            ms = [EnzymeRates.Derivation._monomial(c => i + 1) for i in 1:2]
            ns = (7, 11)
            sc(p, mo, n) = EnzymeRates.Derivation._scale(p * mo, n)
            key(L) = EnzymeRates.Derivation._canonical(L, m).key
            function _testhelper_scaled_conformation(C::EnzymeRates.Derivation._Law, mo, n)
                EnzymeRates.Derivation._Law(C.vars, C.H, sc(C.Q, mo, n), sc(C.D, mo, n),
                                            C.sigma, C.trees, C.shift)
            end
            function _testhelper_mwc(; H = A.H, active = A.active, inactive = A.inactive,
                                     fA = A.fA, fI = A.fI, sites = A.sites)
                EnzymeRates.Derivation._AlloLaw(v, H, active, inactive, fA, fI, sites, A.n)
            end
            scaled = _testhelper_mwc(;
                H = EnzymeRates.Derivation._scale(A.H, 2),
                active = _testhelper_scaled_conformation(A.active, ma, 3),
                inactive = _testhelper_scaled_conformation(A.inactive, mi, 5),
                fA = sc(A.fA, ma, 3), fI = sc(A.fI, mi, 5),
                sites = [(sc(WA, ms[i], ns[i]), sc(WI, ms[i], ns[i]), n)
                         for (i, (WA, WI, n)) in enumerate(A.sites)])
            env = Dict{Symbol, BigFloat}(x => exp(2 * big(rand(rng)) - 1) for x in v.names)
            rate(L) = _testhelper_evaluate_law(L, env)
            @test abs(rate(scaled) / rate(A) - 2) <= big(10)^-20
            @test key(scaled) == key(A)
            @test key(_testhelper_mwc(; fA = sc(A.fA, ma, 3))) != key(A)
            @test key(_testhelper_mwc(; fI = sc(A.fI, mi, 5))) != key(A)
            @test length(A.sites) == nsites
            for i in eachindex(A.sites)
                WA, WI, n = A.sites[i]
                sites = [A.sites[1:(i - 1)]; (sc(WA, ms[i], ns[i]), WI, n);
                         A.sites[(i + 1):end]]
                @test key(_testhelper_mwc(; sites)) != key(A)
            end
        end
    end
end

@testset "symmetric constants take 4 leaves and one key" begin
    # a and b tie, and c and d: two branches for each pair, four labellings in all.
    s = _testhelper_pairs_law(:a, :b, :c, :d)
    cs = _testhelper_toy_canonical(s)
    @test cs.leaves == 4 && !cs.capped
    s2 = _testhelper_renamed_law(s, Dict(:a => :d, :b => :a, :c => :c, :d => :b))
    c2 = _testhelper_toy_canonical(s2)
    @test c2.key == cs.key
    @test _testhelper_same_law_under_map(s, s2, cs.order, c2.order;
                                         rng = Random.MersenneTwister(95))
end

@testset "a 6-cycle and two triangles get different keys" begin
    # Both graphs are 2-regular, so refinement alone ties every constant; individualizing
    # tells them apart, and a relabelled 6-cycle keeps its key.
    cycle = _testhelper_graph_law(_testhelper_cycle6)
    triangles = _testhelper_graph_law([(:p1, :p2), (:p2, :p3), (:p3, :p1), (:p4, :p5),
                                       (:p5, :p6), (:p6, :p4)])
    k6 = _testhelper_toy_canonical(cycle)
    k33 = _testhelper_toy_canonical(triangles)
    @test k6.key != k33.key
    @test k6.leaves > 1 && k33.leaves > 1 && !k6.capped && !k33.capped
    names = [:p1, :p2, :p3, :p4, :p5, :p6]
    rename = Dict(zip(names, shuffle(Random.MersenneTwister(96), names)))
    @test _testhelper_toy_canonical(_testhelper_renamed_law(cycle, rename)).key == k6.key
end

@testset "an extra declared constant changes the key" begin
    plain = _testhelper_toy_canonical(_testhelper_mm_law(:a, :b, :c, :d))
    extra = _testhelper_toy_canonical(_testhelper_mm_law(:a, :b, :c, :d; extra = [:e]))
    @test extra.key != plain.key
    @test extra.order[end] === :e
    @test occursin("|P=5|absent=1", extra.text) && occursin("|P=4|absent=0", plain.text)
end

@testset "which metabolite binds changes the key" begin
    # Concentrations are labelled by name, so models that differ only in which inhibitor
    # or regulator binds, or where an inhibitor binds, get different keys.
    key(m) = EnzymeRates.Derivation._canonical(
        EnzymeRates.Derivation._memo_law(m), m).key
    uni_I = @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S ⇌ ES
            ES <--> E + P
            E + I ⇌ EI
        end
    end
    uni_J = @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: J
        steps: begin
            E + S ⇌ ES
            ES <--> E + P
            E + J ⇌ EJ
        end
    end
    unc_I = @enzyme_mechanism begin
        substrates: S
        products: P
        modifiers: I
        steps: begin
            E + S ⇌ ES
            ES <--> E + P
            ES + I ⇌ EIS
        end
    end
    allo_R = @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 2
        steps: begin
            E + S ⇌ ES       :: NonequalAI
            ES <--> E + P    :: NonequalAI
        end
        regulatory_site(1): R::OnlyA
    end
    allo_T = @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 2
        steps: begin
            E + S ⇌ ES       :: NonequalAI
            ES <--> E + P    :: NonequalAI
        end
        regulatory_site(1): T::OnlyA
    end
    @test key(uni_I) != key(uni_J)
    @test key(uni_I) != key(unc_I)
    @test key(allo_R) != key(allo_T)
end

@testset "at 100 leaves a law gets its mechanism's key" begin
    # Nine constants that tie: the search stops at the cap, and the law takes the key of
    # its mechanism's id, the first 16 hex digits of the SHA-256 of its text, so twins of
    # it are fitted apart.
    m = _testhelper_toy_mechanism
    id = bytes2hex(EnzymeRates.Derivation.sha256(sprint(show, m)))[1:16]
    c = EnzymeRates.Derivation._canonical(_testhelper_nine_law(), m)
    @test c.capped && c.leaves == EnzymeRates.Derivation._KEY_LEAF_CAP == 100
    @test c.text == "mechanism|" * id
    @test c.key == bytes2hex(EnzymeRates.Derivation.sha256("mechanism|" * id))
    @test c.order == [Symbol(:a, i) for i in 1:9]
end

@testset "five spec keys are pinned" begin
    # A key is the same in every process and Julia version.
    # These digests were read and checked on Julia 1.12.5 and 1.13.1, that of Segel Ping
    # Pong Bi Bi on 1.13.4.
    pinned = ("Uni-Uni" =>
                  "e654c0e40f4ecd1af22ade6f28d2307f9bb15b90e6a409efbdf2ef8fb3ec0fb5",
              "Segel Ordered Bi Bi" =>
                  "8709d323651f7c90d4139f4b0f459c3275d245cfc6e0157510a794a82e3c0a39",
              "Random-order Bi-Bi" =>
                  "373b0fe0beb850947b7a3401aca91854b7618ba93f9af8518d346379092dac39",
              "Segel Ping Pong Bi Bi" =>
                  "6d4b295d37d62d2486313081fcaa8c67cb32baf0896de58737b3ba91a281af1a",
              "MWC Dimer" =>
                  "8b54530459132227ea8fe854cce576346e7ae872ac59f137eab1f6a5d913cbbf")
    for (name, key) in pinned
        spec = only(s for s in MECHANISM_TEST_SPECS if s.name == name)
        m = spec.mechanism
        @test EnzymeRates.Derivation._canonical(
            EnzymeRates.Derivation._memo_law(m), m).key == key
    end
end

# ── One-subunit L phantoms ─────────────────────────────────────────────────

@testset "a certificate maps the phantom onto its L→0 law" begin
    # The merged uni-uni K-type at one catalytic subunit: E + S <--> EP and
    # E + P ⇌ EP, both :OnlyA. Its inactive conformation is free E alone, so the law is
    # v = N/(Y + L·X) with X a term of Y. The certificate scales P's dissociation constant
    # by (1 + L) and the uptake rate constant by 1/(1 + L): at every L the variant is its
    # law at L = 0, the law of its catalytic mechanism, at those constants.
    am = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> EP    :: OnlyA
            E + P ⇌ EP       :: OnlyA
        end
    end
    A = EnzymeRates.Derivation._memo_law(am)
    θ = [A.vars.names[v] for v in eachindex(A.vars.names)
         if !A.vars.conc[v] && !(A.vars.names[v] in (:Keq, :L))]
    @test θ == [:K_A_EP_to_E_P, :k_A_E_S_to_EP]
    @test EnzymeRates.Derivation._phantom_weights(A) == [1 // 1, -1 // 1]
    @test EnzymeRates.Derivation._is_phantom(A)
    @test _testhelper_phantom_map_holds(am; rng = Random.MersenneTwister(21))
end

@testset "an inactive conformation that binds substrate can be an L phantom" begin
    # The uni-uni at one catalytic subunit with S's and P's bindings :EqualAI and the
    # chemistry :OnlyA. The inactive conformation binds S and P under the active
    # conformation's constants and turns nothing over, so its denominator is the active
    # one's, Y = X, and the law is v = N/((1 + L)·X): the certificate scales the turnover
    # constant by 1/(1 + L) and leaves both dissociation constants, so the variant is an
    # L phantom though its inactive conformation binds. With S's binding :NonequalAI the
    # inactive conformation binds S under a constant of its own, a term the active
    # conformation lacks, and no certificate exists.
    am = @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 1
        steps: begin
            E + S ⇌ ES       :: EqualAI
            ES <--> EP     :: OnlyA
            E + P ⇌ EP       :: EqualAI
        end
    end
    A = EnzymeRates.Derivation._memo_law(am)
    @test EnzymeRates.Derivation._is_phantom(A)
    θ = [A.vars.names[v] for v in eachindex(A.vars.names)
         if !A.vars.conc[v] && !(A.vars.names[v] in (:Keq, :L))]
    @test θ == [:K_EP_to_E_P, :K_ES_to_E_S, :k_A_ES_to_EP]
    @test EnzymeRates.Derivation._phantom_weights(A) == [0 // 1, 0 // 1, -1 // 1]
    @test _testhelper_phantom_map_holds(am; rng = Random.MersenneTwister(22))
    s_relaxed = @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 1
        steps: begin
            E + S ⇌ ES       :: NonequalAI
            ES <--> EP     :: OnlyA
            E + P ⇌ EP       :: EqualAI
        end
    end
    @test !EnzymeRates.Derivation._is_phantom(EnzymeRates.Derivation._memo_law(s_relaxed))
end

@testset "the certificate alone decides an L phantom" begin
    # Three variants of the merged uni-uni K-type have no certificate: one at two subunits,
    # one with P's binding :NonequalAI (the inactive conformation binds P under a constant
    # of its own) and one with an :OnlyI site ligand. With an :OnlyA site ligand its
    # inactive conformation binds nothing, but the regulator reveals L and no certificate
    # exists. The Theorell–Chance K-type only_a binds Q at free E in its inactive
    # conformation, yet its certificate maps it onto its law at L = 0, so it is an L
    # phantom.
    two_subunits = @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 2
        steps: begin
            E + S <--> EP    :: OnlyA
            E + P ⇌ EP       :: OnlyA
        end
    end
    p_relaxed = @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 1
        steps: begin
            E + S <--> EP    :: OnlyA
            E + P ⇌ EP       :: NonequalAI
        end
    end
    onlyi_site = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> EP    :: OnlyA
            E + P ⇌ EP       :: OnlyA
        end
        regulatory_site(1): R::OnlyI
    end
    onlya_site = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> EP    :: OnlyA
            E + P ⇌ EP       :: OnlyA
        end
        regulatory_site(1): R::OnlyA
    end
    only_a = @enzyme_mechanism begin
        substrates: A, B ; products: P, Q ; oligomeric_state: 1
        steps: begin
            E + A ⇌ EA                :: OnlyA
            EA + B <--> EQ + P      :: OnlyA
            E + Q ⇌ EQ                :: EqualAI
        end
    end
    for am in (two_subunits, p_relaxed, onlyi_site, onlya_site)
        @test !EnzymeRates.Derivation._is_phantom(EnzymeRates.Derivation._memo_law(am))
    end
    @test !any(EnzymeRates.Mechanisms.steps_running_in_allosteric_conformations(
        onlya_site).inactive)
    @test EnzymeRates.Derivation._is_phantom(EnzymeRates.Derivation._memo_law(only_a))
    @test any(EnzymeRates.Mechanisms.steps_running_in_allosteric_conformations(
        only_a).inactive)
    @test _testhelper_phantom_map_holds(only_a; rng = Random.MersenneTwister(23))
end

@testset "a certificate's rows overflow to no certificate" begin
    # A one-subunit toy law v = A·k1^p / (1 + k1^p·A + k1·k2^q·A + L), its inactive
    # conformation free E alone. Its certificate weighs k1 by −1/p and k2 by
    # (1 − p)/(p·q): −1/2 and −1/6 for p = 2, q = 3. For p = 2^40 + 15 and q = 2^40 + 3 the
    # second weight's denominator leaves Int64, so the row reduction overflows and the
    # variant gets no certificate: identify fits it.
    function _testhelper_exponent_toy_law(p, q)
        vars = EnzymeRates.Derivation._Vars()
        a = EnzymeRates.Derivation._var!(vars, :A; conc = true)
        k1, k2 = EnzymeRates.Derivation._var!(vars, :k_one),
            EnzymeRates.Derivation._var!(vars, :k_two)
        EnzymeRates.Derivation._var!(vars, :Keq)
        EnzymeRates.Derivation._var!(vars, :L)
        t(ps...) = EnzymeRates.Derivation._term(EnzymeRates.Derivation._monomial(ps...))
        D = one(EnzymeRates.Derivation._Poly) + t(k1 => p, a => 1) +
            t(k1 => 1, k2 => q, a => 1)
        LA = EnzymeRates.Derivation._Law(vars, t(a => 1), t(k1 => p), D, [D],
                                         [one(EnzymeRates.Derivation._Poly)],
                                         EnzymeRates.Derivation._Mono())
        EnzymeRates.Derivation._AlloLaw(
            vars, t(a => 1), LA, EnzymeRates.Derivation._flip_only_law(LA),
            one(EnzymeRates.Derivation._Poly), one(EnzymeRates.Derivation._Poly),
            Tuple{EnzymeRates.Derivation._Poly, EnzymeRates.Derivation._Poly, Int}[], 1)
    end
    @test EnzymeRates.Derivation._phantom_weights(_testhelper_exponent_toy_law(2, 3)) ==
          [-1 // 2, -1 // 6]
    p, q = 2^40 + 15, 2^40 + 3
    @test denominator(big(1 - p) // (big(p) * q)) > typemax(Int)
    @test isempty(
        EnzymeRates.Derivation._phantom_weights(_testhelper_exponent_toy_law(p, q)))
end

@testset "rate_equation_dedup_key: a phantom has its own key and its active law's fit" begin
    # The merged uni-uni K-type at one catalytic subunit is an L phantom: its active law,
    # its law at L = 0, holds every fitted constant but L and is the law of the plain
    # merged uni-uni, so it reads that law's fit. Its own key, under which identify
    # lists it, is the key of its MWC law. The plain mechanism reads its own fit.
    plain = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> EP
            E + P ⇌ EP
        end
    end
    phantom = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S <--> EP    :: OnlyA
            E + P ⇌ EP       :: OnlyA
        end
    end
    A = EnzymeRates.Derivation._memo_law(phantom)
    own = EnzymeRates.Derivation._canonical(A, phantom)
    k = EnzymeRates.Derivation.rate_equation_dedup_key(phantom)
    p = EnzymeRates.Derivation.rate_equation_dedup_key(plain)
    @test (k.key, k.parameters, k.capped) == (own.key, own.order, false)
    @test k.fit_key == p.key == p.fit_key != k.key
    @test k.fit_parameters ==
          EnzymeRates.Derivation._canonical(A.active, phantom).order
    @test Set(k.fit_parameters) == Set([:K_A_EP_to_E_P, :k_A_E_S_to_EP])
    @test parameters(phantom) == (:K_A_EP_to_E_P, :k_A_E_S_to_EP, :L)
    @test p.fit_parameters == p.parameters

    # With S's and P's bindings and its regulatory site's one ligand R :EqualAI, the
    # certificate holds, yet the active law lacks R's constant: the variant reads its own
    # fit.
    regulated = @enzyme_mechanism begin
        substrates: S
        products: P
        oligomeric_state: 1
        steps: begin
            E + S ⇌ ES       :: EqualAI
            ES <--> EP     :: OnlyA
            E + P ⇌ EP       :: EqualAI
        end
        regulatory_site(1): R::EqualAI
    end
    @test EnzymeRates.Derivation._is_phantom(EnzymeRates.Derivation._memo_law(regulated))
    r = EnzymeRates.Derivation.rate_equation_dedup_key(regulated)
    @test (r.fit_key, r.fit_parameters) == (r.key, r.parameters)
end

@testset "a capped key keeps its text id" begin
    # Five two-step cycles E → X → E, alike up to the label of X, reach the leaf cap: the
    # law takes the SHA-256 of "mechanism|" and the first 16 hex digits of the SHA-256 of
    # the mechanism's text. Both strings were read once and must not change.
    pinwheel = @enzyme_mechanism begin
        substrates: A
        products: P
        steps: begin
            E + A <--> F + P
            F + A <--> E + P
            E + A <--> G + P
            G + A <--> E + P
            E + A <--> H + P
            H + A <--> E + P
            E + A <--> J + P
            J + A <--> E + P
            E + A <--> M + P
            M + A <--> E + P
        end
    end
    k = EnzymeRates.Derivation.rate_equation_dedup_key(pinwheel)
    @test k.capped
    @test k.key == bytes2hex(EnzymeRates.Derivation.sha256("mechanism|3e5cf962a87e32c2"))
    @test k.key == "aad3760e4c4c15acad2ac3f839b5ba7454edaeefc0efd0b913bdb6eb65bdc606"
end

# ── Keys of enumerated mechanisms ─────────────────────────────────────────────────────

# ─── _dedup_key ────────────────────────────────────────────────────────
@testset "_dedup_key" begin

# Mechanism dedup keys: struct equality. Mechanisms are canonical at
# construction, so dedup is just `unique!`, which relies on
# `Base.==` / `Base.hash` on the struct itself. This testset locks in the
# struct-equality contract that powers that dedup.
@testset "Allosteric mechanism — site multiplicity is part of the dedup key" begin
# Mechanism: differing site multiplicities → unequal because
# multiplicities are part of the structural identity.
am_m2 = @enzyme_mechanism begin
    substrates: S; products: P
    oligomeric_state: 2
    steps: begin
        E + P ⇌ EP    :: EqualAI
        E + S ⇌ ES    :: EqualAI
        ES <--> EP  :: EqualAI
    end
    regulatory_site(2): A::OnlyA
end
am_m4 = @enzyme_mechanism begin   # different multiplicity
    substrates: S; products: P
    oligomeric_state: 2
    steps: begin
        E + P ⇌ EP    :: EqualAI
        E + S ⇌ ES    :: EqualAI
        ES <--> EP  :: EqualAI
    end
    regulatory_site(4): A::OnlyA
end
_testhelper_assert_mechanism_invariants(am_m2)
_testhelper_assert_mechanism_invariants(am_m4)
@test am_m2 != am_m4
end
end

# ═══════════════════════════════════════════════════════════════════════
# Rate-equation dedup key
# ═══════════════════════════════════════════════════════════════════════

@testset "Rate-equation dedup key" begin
    @testset "Distinct mechanisms produce distinct dedup keys" begin
        # Ordered binding (A-first only) vs random binding (both A-first
        # and B-first paths). Same substrate set, same product set, but
        # the random mechanism has a different enzyme-form graph. The
        # dedup key must differ.
        m_ordered = @enzyme_mechanism begin
            substrates: A, B
            products: P
            steps: begin
                E + A ⇌ EA
                EA + B ⇌ EAB
                EAB <--> EP
                E + P ⇌ EP
            end
        end
        m_random = @enzyme_mechanism begin
            substrates: A, B
            products: P
            steps: begin
                E + A ⇌ EA
                E + B ⇌ EB
                EA + B ⇌ EAB
                EB + A ⇌ EAB
                EAB <--> EP
                E + P ⇌ EP
            end
        end
        key(m) = EnzymeRates.Derivation._canonical(
            EnzymeRates.Derivation._memo_law(m), m).key
        @test key(m_ordered) != key(m_random)
    end

    @testset "LDH Pattern-A: graph-distinct mechanisms of equal v share a dedup key" begin
        # LDH Pattern-A pair (11 steps each). m_a and m_b differ in step
        # ordering AND in which intermediate forms appear (m_a has
        # Lactate-binding via E_NADH only; m_b adds a Lactate-binding via
        # E_NAD path). After Pass-1 absorption their v polynomials are
        # equivalent. 11 steps is the minimal known case for this property
        # — smaller mechanisms produce graph-equivalent topologies
        # (already collapsed by step sorting) rather than graph-distinct
        # yet v-equivalent ones.
        ldh_m_a = @enzyme_mechanism begin
            substrates: NADH, Pyruvate
            products: Lactate, NAD
            steps: begin
                (E + Lactate ⇌ ELactate, ENADH + Lactate ⇌ ELactateNADH)
                (E + NAD ⇌ ENAD, ELactate + NAD ⇌ ELactateNAD,
                 EPyruvate + NAD ⇌ ENADPyruvate)
                (E + NADH ⇌ ENADH, ELactate + NADH ⇌ ELactateNADH)
                (E + Pyruvate ⇌ EPyruvate, ENAD + Pyruvate ⇌ ENADPyruvate,
                 ENADH + Pyruvate ⇌ ENADHPyruvate)
                ENADHPyruvate <--> ELactateNAD
            end
        end

        ldh_m_b = @enzyme_mechanism begin
            substrates: NADH, Pyruvate
            products: Lactate, NAD
            steps: begin
                (E + Lactate ⇌ ELactate, ENAD + Lactate ⇌ ELactateNAD,
                 ENADH + Lactate ⇌ ELactateNADH)
                (E + NAD ⇌ ENAD, EPyruvate + NAD ⇌ ENADPyruvate)
                (E + NADH ⇌ ENADH, ELactate + NADH ⇌ ELactateNADH)
                (E + Pyruvate ⇌ EPyruvate, ENAD + Pyruvate ⇌ ENADPyruvate,
                 ENADH + Pyruvate ⇌ ENADHPyruvate)
                ENADHPyruvate <--> ELactateNAD
            end
        end

        law_a = EnzymeRates.Derivation._memo_law(ldh_m_a)
        law_b = EnzymeRates.Derivation._memo_law(ldh_m_b)
        canon_a = EnzymeRates.Derivation._canonical(law_a, ldh_m_a)
        canon_b = EnzymeRates.Derivation._canonical(law_b, ldh_m_b)
        key_a = canon_a.key
        @test key_a == canon_b.key
        @test _testhelper_same_law_under_map(law_a, law_b, canon_a.order, canon_b.order;
                                             rng = Random.MersenneTwister(13))

        # Negative control: ldh_m_b with the E_NAD+Lactate step's
        # kinetic_group changed from 1 to 12 breaks the Lactate-
        # binding-via-NAD path's sharing with the direct E+Lactate
        # binding step. The resulting v polynomial differs.
        ldh_m_c = @enzyme_mechanism begin
            substrates: NADH, Pyruvate
            products: Lactate, NAD
            steps: begin
                (E + Lactate ⇌ ELactate, ENADH + Lactate ⇌ ELactateNADH)
                (E + NAD ⇌ ENAD, EPyruvate + NAD ⇌ ENADPyruvate)
                (E + NADH ⇌ ENADH, ELactate + NADH ⇌ ELactateNADH)
                (E + Pyruvate ⇌ EPyruvate, ENAD + Pyruvate ⇌ ENADPyruvate,
                 ENADH + Pyruvate ⇌ ENADHPyruvate)
                ENAD + Lactate ⇌ ELactateNAD
                ENADHPyruvate <--> ELactateNAD
            end
        end
        @test key_a != EnzymeRates.Derivation._canonical(
            EnzymeRates.Derivation._memo_law(ldh_m_c), ldh_m_c).key
    end

    @testset "rate_equation_string emits section labels" begin
        # Minimal uni-uni 3-step mechanism.
        uni_uni_3step = @enzyme_mechanism begin
            substrates: S
            products: P
            steps: begin
                E + S ⇌ ES
                ES <--> EP
                E + P ⇌ EP
            end
        end

        # Random bi-uni with substrate-side mirror sharing: A-binding
        # steps share kinetic_group=1, B-binding steps share kg=2.
        biuni_mirror = @enzyme_mechanism begin
            substrates: A, B
            products: P
            steps: begin
                (E + A ⇌ EA, EB + A ⇌ EAB)
                (E + B ⇌ EB, EA + B ⇌ EAB)
                EAB <--> EP
                E + P ⇌ EP
            end
        end

        # With structural names, shared kinetic_group members collapse
        # via the value-context chokepoint — no separate user-defined
        # section is emitted.
        s_user = rate_equation_string(biuni_mirror)
        @test !occursin("# User defined constraints:", s_user)

        # Haldane section: any RE binding mechanism with Keq has it.
        # The Wegscheider section is not emitted on minimal mechanisms;
        # the LDH Pattern-A test above is the indirect regression for
        # that section's stripping.
        s_hal = rate_equation_string(uni_uni_3step)
        @test occursin("# Haldane constraints:", s_hal)

        # Wegscheider section: emitted when the thermodynamic constraint
        # system produces cycle equalities. Random bi-bi with all-
        # singleton kinetic groups (no Pass-1 absorption) preserves the
        # Wegscheider cycle relations and renders them as multi-symbol
        # RHSes in this section.
        m_weg = @enzyme_mechanism begin
            substrates: A, B
            products: P, Q
            steps: begin
                E + A ⇌ EA
                E + B ⇌ EB
                EA + B ⇌ EAB
                EB + A ⇌ EAB
                EAB <--> EPQ
                EP + Q ⇌ EPQ
                EQ + P ⇌ EPQ
                E + P ⇌ EP
                E + Q ⇌ EQ
            end
        end
        s_weg = rate_equation_string(m_weg)
        @test occursin("# Wegscheider constraints:", s_weg)
    end
end

# ── The key's hash and the bi-bi classes ──────────────────────────────────────────────

@testset "the key of a law is the SHA-256 of its canonical text" begin
    # identify fits one law per key. The key reads the law, not its printed text: it is the
    # 64-hex SHA-256 of the canonical text, the same on every call, and another law gets
    # another key.
    c = EnzymeRates.Derivation._canonical(
        EnzymeRates.Derivation._memo_law(_testhelper_uni_seed), _testhelper_uni_seed)
    again = EnzymeRates.Derivation._canonical(
        EnzymeRates.Derivation._memo_law(_testhelper_uni_seed), _testhelper_uni_seed)
    @test (again.key, again.text, again.order) == (c.key, c.text, c.order)
    @test c.key == bytes2hex(EnzymeRates.Derivation.sha256(c.text))
    @test occursin(r"^[0-9a-f]{64}$", c.key)
    ss_release = @enzyme_mechanism begin
        substrates: S
        products: P
        steps: begin
            E + S ⇌ ES
            ES <--> EP
            EP <--> E + P
        end
    end
    @test EnzymeRates.Derivation._canonical(
        EnzymeRates.Derivation._memo_law(ss_release), ss_release).key != c.key
end

@testset "the key partitions the bi-bi init laws into 266 classes" begin
    # The 239 ordinary bi-bi init mechanisms (55 seeds and their 184 merged and
    # Theorell–Chance variants) have 239 laws no renaming of fitted constants makes equal,
    # so the key gives 239 classes. The 27 iso ones (5 seeds and 22 variants) give 27
    # more, none of them an ordinary law's. On a fixed sample, every 16th mechanism (17 of
    # the 266), the same law gives the same key twice.
    reaction = @enzyme_reaction(begin
        substrates: A[C], B[N]
        products:   P[C], Q[N]
    end)
    init = _testhelper_mechanisms(EnzymeRates.Enumeration.init_mechanisms(reaction))
    dedup_keys = map(enumerate(init)) do (i, m)
        k = EnzymeRates.Derivation.rate_equation_dedup_key(m)
        @test !k.capped
        i % 16 == 1 && @test EnzymeRates.Derivation.rate_equation_dedup_key(m).key == k.key
        k.key
    end
    @test length(unique(dedup_keys[.!_testhelper_iso.(init)])) == 239
    @test length(unique(dedup_keys[_testhelper_iso.(init)])) == 27
    @test length(unique(dedup_keys)) == 266
end
