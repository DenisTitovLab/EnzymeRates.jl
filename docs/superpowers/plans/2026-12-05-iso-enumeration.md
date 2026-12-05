# Enumerate Cleland Iso Mechanisms Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `candidate_mechanisms(reaction)` also returns iso mechanisms: starting mechanisms
in which products leave from a second conformation `Eprime` and a steady-state iso step
`Eprime <--> E` closes the cycle.

**Architecture:** A function `_iso_versions` rewrites each catalytic topology into its iso
versions, one per non-empty set of its chemistry isomerizations. `init_mechanisms` feeds
them through the code that builds today's seeds and variants. `_seed_bases` merges
chemistry isomerizations only, `_seed_candidate_screen` accepts an iso step, and
`init_mechanisms` leaves out two kinds of iso mechanism. No expansion move changes.

**Tech Stack:** Julia 1.11+, the package's own modules (`Enumeration`, `Mechanisms`,
`Derivation`), `Test`, `TestEnv`.

**Spec:** `docs/superpowers/specs/2026-11-24-iso-enumeration-design.md`. Read it whole
before any task. Read `.claude/CLAUDE.md` whole too: its rules bind every task.

**One structural choice beyond the spec's first draft:** the iso versions come from a
function of their own, `_iso_versions`, which `init_mechanisms` calls, and
`_catalytic_topologies` stays as it is. Its docstring and its testsets (one steady-state
step, every form on conformation `:E`, the walk's rules) then stay true unchanged.

## Global Constraints

- No public name, argument or exported function changes. No expansion move changes
  (`src/Enumeration/expansion_moves.jl` is not edited). If a test shows a move
  mishandling an iso candidate, stop and report; do not patch the move.
- Every ordinary candidate stays: `init_mechanisms` with its iso candidates removed is
  today's output in today's order.
- No numeric rank computation in `src/`. No option that switches iso mechanisms off.
- One Julia process at a time (7.7 GB, no swap). Never run two test commands at once.
- Focused test run, from the repo root:
  `julia --project --heap-size-hint=3000M -e 'using TestEnv; TestEnv.activate(); using Test, EnzymeRates, LinearAlgebra, Random; include("test/testhelpers.jl"); include("test/<Module>/<file>.jl")'`
- Test and system output must be pristine. A failing test is never deleted or weakened;
  a pinned count that the change makes false is updated to the new measured value, with
  the old assertion's intent kept.
- Enumeration tests: write each mechanism in the testset with `@enzyme_mechanism`, hand
  it over as `_testhelper_candidate(m)`, assert `length(children) == n` and
  `Set(children) == Set(expected)`. Name forms as the enumerator does: `Eprime`,
  `EprimePQ`, `EprimeP_res_plusA_minusP`. Aggregate pins say so in a comment.
- Derivation tests: write the mechanism down, compare with a separately derived rate
  equation at random points.
- Every helper under `test/` has the `_testhelper_` prefix. 92-character lines.
- The second conformation's label is `:Eprime`. An iso step is at steady state, alone in
  its kinetic group.
- Commit after each task with the attribution lines the session gives. Do not push.

## Review Focus

- A reaction with `shared_catalytic_site` pairs: no iso starting mechanism binds both
  metabolites of a pair on either conformation (Task 3).
- A required regulator: `candidate_mechanisms` on the test reaction with `R` required
  returns 43,776 mechanisms, and with inhibitor `I` required 3,755 (Task 3).
- Uni-bi and bi-uni reactions: `init_mechanisms` builds iso candidates without error,
  each connected and atom-conserving (Task 3).
- A candidate read back from its form names: `_testhelper_candidate(c.mechanism)` has
  the forms of every iso starting candidate `c` (Task 3).
- The feature's purpose end to end: `identify_rate_equation` on data from a uni-uni iso
  mechanism selects a mechanism with an `Eprime` form (Task 4).

---

### Task 1: Iso versions of a topology

**Files:**
- Modify: `src/Enumeration/candidate_mechanism_type.jl` (beside `_is_iso`, line ~733)
- Modify: `src/Enumeration/starting_mechanisms.jl` (after `_catalytic_topologies`)
- Test: `test/Enumeration/test_candidate_mechanism_type.jl`,
  `test/Enumeration/test_starting_mechanisms.jl`

**Interfaces:**
- Consumes: `_FormRecord(label, productive, copies, adds, subtracts)`, `_is_iso(s)`,
  `_trimmed(forms, steps)`, `_catalytic_topologies(reaction)`.
- Produces:
  - `_is_iso_step(forms::Vector{_FormRecord}, s::Mechanisms.Step)::Bool`: `s` takes up
    and gives off nothing and its two forms' records differ only in `label`.
  - `_iso_versions(topos) -> Vector{@NamedTuple{forms::Vector{_FormRecord}, steps::Vector{Mechanisms.Step}}}`:
    the iso versions of the topologies `topos` of `_catalytic_topologies`, in
    the order of `topos`; for one topology, by the number of iso steps, then by the
    order of its chemistry isomerizations in `steps`. Each is a written graph
    (`_trimmed`), every step's group 0.

The rewrite for one chemistry isomerization `c` of a graph `(forms, steps)`; a release is
written as the binding it reverses, so a product-bound form is a step's `to`:

1. The product side is `c.to` and every form reached from it by walking product-binding
   steps backwards (`s.to == x`, `s.taken_up[1]` a product index, go to `s.from`), until
   a form whose `productive` is empty. That form is the bare form `T`; it is not part of
   the side. There is exactly one.
2. Add a form with the label `:Eprime` and the same other fields for each side form and
   for `T`.
3. Rewrite each step: an end on the side moves to its `:Eprime` form; a `from` equal to
   `T` moves to `T`'s `:Eprime` form when the step's `to` is on the side.
4. Append `Step(Eprime-T, T, Int[], Int[], false, 0)`.

A version with several iso steps applies the rewrite once per chemistry isomerization of
the set; step indices of the chemistry isomerizations do not change, since each rewrite
keeps step order and appends.

- [ ] **Step 1: Write the failing tests**

In `test_candidate_mechanism_type.jl`, testset `"_is_iso_step"`: with
`m = @enzyme_mechanism` of the ordered bi-bi below and `c = _testhelper_candidate(m)`,
`_is_iso_step(c.forms, step)` is true for `Eprime <--> E` only, false for
`EAB <--> EprimePQ` and for every binding.

In `test_starting_mechanisms.jl`, testset `"_iso_versions"`:

```julia
EN = EnzymeRates.Enumeration
texts(rxn, t) = (m = _testhelper_topo_mech(rxn, t);
                 Set(EnzymeRates.Mechanisms.step_text(m.catalytic, k)
                     for k in eachindex(m.catalytic.steps)))
# Ordered bi-bi, A then B, P released before Q: one chemistry step, one version.
topos = EN._catalytic_topologies(bi_bi_rxn)
ordered = only(t for t in topos if texts(bi_bi_rxn, t) ==
    Set(["E + A ⇌ EA", "EA + B ⇌ EAB", "EAB <--> EPQ", "EQ + P ⇌ EPQ", "E + Q ⇌ EQ"]))
@test [texts(bi_bi_rxn, v) for v in EN._iso_versions([ordered])] ==
      [Set(["E + A ⇌ EA", "EA + B ⇌ EAB", "EAB <--> EprimePQ", "EprimeQ + P ⇌ EprimePQ",
            "Eprime + Q ⇌ EprimeQ", "Eprime <--> E"])]
```

and, for the one ping-pong topology of `bi_bi_pp_rxn` (the topology with two
isomerizations), three versions in this order, `*` standing for `_res_plusA_minusP`:

```
iso step at F:  E + A ⇌ EA, EA <--> EprimeP*, Eprime* + P ⇌ EprimeP*, Eprime* <--> E*,
                E* + B ⇌ EB*, EB* ⇌ EQ, E + Q ⇌ EQ
iso step at E:  E + A ⇌ EA, EA <--> EP*, E* + P ⇌ EP*, E* + B ⇌ EB*, EB* ⇌ EprimeQ,
                Eprime + Q ⇌ EprimeQ, Eprime <--> E
both:           E + A ⇌ EA, EA <--> EprimeP*, Eprime* + P ⇌ EprimeP*, Eprime* <--> E*,
                E* + B ⇌ EB*, EB* ⇌ EprimeQ, Eprime + Q ⇌ EprimeQ, Eprime <--> E
```

Write the full names in the test. If `_testhelper_topo_mech` cannot build a mechanism
from a graph with `:Eprime` forms, fix the helper, not the test. Also assert:

```julia
three_halves = @enzyme_reaction begin
    substrates: A[XGH], B[Y], C[Z]
    products: P[X], Q[YG], R[ZH]
end
t3 = EN._catalytic_topologies(three_halves)
@test length(t3) == 234
@test length(EN._iso_versions(t3)) == 372    # 169 + 63 × 3 + 2 × 7
@test length(EN._iso_versions(EN._catalytic_topologies(uni_uni_rxn))) == 1
# Each version keeps its topology's flags and adds steady-state iso steps only.
@test all(count(!s.rapid_equilibrium for s in v.steps) ==
          1 + count(s -> EN._is_iso_step(v.forms, s), v.steps)
          for v in EN._iso_versions(t3))
```

- [ ] **Step 2: Run both files; the new testsets fail with `UndefVarError`**

- [ ] **Step 3: Implement `_is_iso_step` and `_iso_versions`**

`_is_iso_step` goes beside `_is_iso`, whose docstring gains one sentence: it holds for a
chemistry isomerization and for an iso step alike. `_iso_versions` gets a docstring that
states the rewrite as a caller needs it: which forms move onto `:Eprime`, where the iso
step sits, the order of the result. Keep the rewrite for one isomerization inside
`_iso_versions` unless a second caller appears.

- [ ] **Step 4: Run both files; all testsets pass, output pristine**

- [ ] **Step 5: Commit** (`Add the iso versions of a catalytic topology`)

### Task 2: Variants of an iso seed, and the name check

**Files:**
- Modify: `src/Enumeration/starting_mechanisms.jl` (`_seed_bases`,
  `_seed_candidate_screen`, `_check_decodable_names`, the docstring of
  `_expand_substrate_product_dead_ends`, the three comments at lines ~153, ~154, ~191
  that say "iso step" for a chemistry isomerization)
- Test: `test/Enumeration/test_starting_mechanisms.jl`

**Interfaces:**
- Consumes: `_is_iso_step`, `_iso_versions` (Task 1).
- Produces: `_seed_variants(c, rxn)` returns the variants of a seed that holds iso
  steps; `_expand_substrate_product_dead_ends` is called unchanged on iso versions;
  `_check_decodable_names(rxn)` refuses names that collide with the label `prime`.

Two code changes make the variant search handle an iso seed; a probe confirmed that with
them `_seed_variants` returns exactly the spec's variants:

- `_seed_bases`: `isos` holds the chemistry isomerizations only
  (`_is_iso(s) && !_is_iso_step(c.forms, s)`), and the merged base keeps each iso step at
  steady state where today it sets every flag to rapid equilibrium.
- `_seed_candidate_screen`: its error fires on a chemistry isomerization only. The body
  is otherwise unchanged.

`_check_decodable_names`: `"prime"` joins `written`, with the text
`"prime (the label of the second conformation)"`, so the existing search finds every
collision.

- [ ] **Step 1: Write the failing tests**, each mechanism inline:

1. `"_expand_substrate_product_dead_ends on an iso version"`: for the iso version of the
   ordered bi-bi topology (Task 1's test builds it), the set of form-name sets of the
   returned graphs. Derive the expected sets by hand from the function's three rules
   applied to both conformations, and state the rule in a comment: each dead-end form
   carries the label of the form it extends, and no binding joins forms of different
   labels. Assert the count and the exact set.
2. `"_seed_variants: an iso seed"`: the iso ordered bi-bi seed without a dead-end
   complex (the six steps of Task 1's expected version, chemistry and iso step at steady
   state). Expected, exactly three variants, two merged and one Theorell–Chance:

   ```
   E + A ⇌ EA, EA + B <--> EprimePQ, EprimeQ + P ⇌ EprimePQ, Eprime + Q ⇌ EprimeQ,
   Eprime <--> E
   E + A ⇌ EA, EA + B ⇌ EprimePQ, EprimeQ + P <--> EprimePQ, Eprime + Q ⇌ EprimeQ,
   Eprime <--> E
   E + A ⇌ EA, EA + B <--> EprimeQ + P, Eprime + Q ⇌ EprimeQ, Eprime <--> E
   ```

   And the same seed with the dead-end complex `EAP` (steps `EA + P ⇌ EAP` added, in
   `P`'s kinetic group): assert the exact variants, each written out. Compute them by
   running the function, then verify each by reading: it merges `EAB` into `EprimePQ`
   or eliminates the merged complex, keeps `Eprime <--> E` at steady state, and its
   steady-state groups are a smallest set that passes.
3. `"_seed_bases keeps an iso step"`: for the iso ordered bi-bi seed,
   `_testhelper_bases(m)` is the merged base (every step at rapid equilibrium but
   `Eprime <--> E`) and one Theorell–Chance base (`EA + B ⇌ EprimeQ + P`).
4. `"_seed_candidate_screen accepts an iso step"`: it returns a function for the merged
   iso base, and still errors on a base that holds a chemistry isomerization (keep the
   existing testset's assertion; reword its name to say "chemistry isomerization").
5. `"a metabolite name that collides with prime is refused"`:
   `candidate_mechanisms` throws for a uni-uni reaction with substrate `prime[C]`, and
   for a bi-bi reaction with substrates `A[C]` and `primeA[N]`; assert the full message
   of the first with `@test_throws ErrorException("...")`.

- [ ] **Step 2: Run the file; the new testsets fail**

- [ ] **Step 3: Implement the three changes and reword the docstrings and comments**

The docstring of `_expand_substrate_product_dead_ends` states its second precondition as
"every chemistry isomerization joins a substrate-only form to a product-only form"; an
iso step joins two bare forms and has no dead-end parallel. The docstrings of
`_seed_bases` and `_seed_candidate_screen` say what they do with an iso step.

- [ ] **Step 4: Run the file; all testsets pass, output pristine**

- [ ] **Step 5: Commit** (`Search the variants of a seed that holds iso steps`)

### Task 3: Iso mechanisms in the starting set

**Files:**
- Modify: `src/Enumeration/starting_mechanisms.jl` (`init_mechanisms` and its docstring,
  the `ABOUTME` lines if they no longer describe the file)
- Test: `test/Enumeration/test_starting_mechanisms.jl`

**Interfaces:**
- Consumes: `_iso_versions`, `_is_iso_step`, the changed `_seed_bases` and screen.
- Produces: `init_mechanisms(r)` returns today's seeds, the iso seeds, today's variants,
  the iso variants. `candidate_mechanisms` and `seed_mechanisms` pick them up through
  `_base_tier`, unchanged.

`init_mechanisms` builds its seeds from `[topos; _iso_versions(topos)]` and leaves out:

1. an iso seed in which every kinetic group holds one step (its variants are still
   searched);
2. a variant in which another step joins the two forms its iso step joins.

Numbers a probe measured with these rules, which the tests pin:

| Reaction | `init_mechanisms` | of them iso | `candidate_mechanisms` |
|:--|--:|--:|--:|
| `uni_uni_rxn` | 3 | 2 merged variants | 3 |
| `bi_bi_rxn` | 420 | 51 seeds, 110 merged, 20 Theorell–Chance | measure |
| `bi_bi_pp_rxn` | 571 | one iso step: 63 seeds, 166 merged, 36 TC; two: 6, 28, 8 | 621 |

`bi_bi_pp_rxn` with allosteric regulator `R` required at oligomeric states 1 and 2:
43,776 (today 14,078). With competitive inhibitor `I` required: 3,755 (today 1,548).

- [ ] **Step 1: Write the failing tests**

1. Exact sets, written out:
   - `"init_mechanisms: uni-uni iso candidates"`: the iso candidates of
     `init_mechanisms(uni_uni_rxn)` are exactly
     `E + S <--> EprimeP, Eprime + P ⇌ EprimeP, Eprime <--> E` and
     `E + S ⇌ EprimeP, Eprime + P <--> EprimeP, Eprime <--> E`. Comment: the seed is
     left out by rule 1 and the Theorell–Chance variant
     `E + S <--> Eprime + P, Eprime <--> E` by rule 2.
   - `"init_mechanisms leaves out an iso seed with one step in every kinetic group"`:
     the iso ordered bi-bi seed of Task 1 is not in `init_mechanisms(bi_bi_rxn)`; its
     two merged variants of Task 2 are.
   - `"_base_tier replaces a degenerate iso seed"`: the iso ping-pong seed with the iso
     step at `F` and the dead-end complex `EAQ`, written inline; assert it is
     degenerate (`_degenerate`) and that `_base_tier([c], bi_bi_pp_rxn)` is the exact
     set of its flip children that are not degenerate, each written out.
2. Aggregate pins, each marked `# aggregate pin`:
   - the table above; `iso(c)` is
     `any(f -> startswith(String(f), "Eprime"), c.mechanism.catalytic.enzyme_forms)`;
   - `filter(!iso, init_mechanisms(rxn))` equals today's `init_mechanisms(rxn)` for
     `uni_uni_rxn`, `bi_bi_rxn` and `bi_bi_pp_rxn`, in order. Capture today's lists
     before changing the source: in the test, rebuild them as the seeds of
     `_expand_substrate_product_dead_ends(_catalytic_topologies(rxn), rxn)` and their
     `_seed_variants`, exactly as today's `init_mechanisms` body does;
   - every candidate of `init_mechanisms` is distinct;
   - Review Focus: for `bi_bi_pp_rxn` with
     `shared_catalytic_site: (A, P)`, no form of an iso candidate binds both `A` and
     `P`; `init_mechanisms(uni_bi_rxn)` and of a bi-uni reaction hold iso candidates,
     each passing `_testhelper_connectivity_violations` and `_assert_atom_conserving`;
     `_testhelper_candidate(c.mechanism).forms == c.forms` for every iso candidate of
     `bi_bi_pp_rxn`.
3. `"rank of the iso starting mechanisms"` (`# aggregate check`), with
   `fitted(c) = length(_testhelper_dependent_param_exprs(c.mechanism)[2])` and
   `rank(c) = _testhelper_identifiable_rank(c.mechanism)`:
   - for `uni_uni_rxn`, `bi_bi_rxn`, `bi_bi_pp_rxn`: every iso candidate of
     `init_mechanisms` with one iso step that is not degenerate has `rank == fitted`;
   - `bi_bi_pp_rxn`: of the 36 variants with two iso steps exactly 8 have
     `rank < fitted` (a comment says they are the ones without a dead-end complex);
   - `_base_tier` of the degenerate iso seeds: 36 replacements from seeds with one iso
     step, 8 of them with `rank < fitted`; 18 from seeds with two, 12 with
     `rank < fitted`;
   - for the first topology of `three_halves` with three isomerizations, without
     dead-end complexes: build each of its 7 iso versions' seed as `init_mechanisms`
     does and take `_seed_variants`; each version has 20 variants, and
     `fitted - rank` is 0 for every variant with one iso step, 1 with two, 2 with three.
4. Update every assertion of this file that the change makes false. Run the file to find
   them. Known ones: the `init_mechanisms` counts (239, 264 and the seed and variant
   counts beside them), `length(starting) == 14078` → 43776,
   `candidate_mechanisms(rxn_inhibited) == 1548` → 3755, `"Uni-Uni: no dead-end forms"`,
   `"_seed_variants: the uni-uni seed has none"` (still true of the ordinary seed; say
   so), `"init mechanisms are connected, with one SS step per seed"` (an iso seed has one
   more steady-state step per iso step), the ter-ter count 251107 and its budget (next
   step). Testsets on `_catalytic_topologies` stay true and stay unchanged.

- [ ] **Step 2: Run the file; the new testsets fail, the old pass**

- [ ] **Step 3: Implement the change to `init_mechanisms`**

Both rules read the candidate's graph and kinetic groups (`_kinetic_groups`,
`_is_iso_step`). The docstring says in a caller's terms which iso mechanisms the result
holds and which two kinds it leaves out, and why (each fits a constant the data cannot
determine, or repeats a rate equation).

- [ ] **Step 4: Run the file. Fix every failure by the rule in Global Constraints**

If the rank test finds a phantom among the seeds and variants with one iso step, or a
count differs from the table, stop and report BLOCKED with the mechanism: the probe and
the code disagree, and that is the maintainer's to resolve.

- [ ] **Step 5: Re-measure the guards of this file**

- The memory bounds on the bi-bi starting set and one expansion: read the new values and
  set each bound as the testset's comment prescribes (per-candidate bytes: 3.5% above
  the measured value). The per-candidate bound must not rise by more than a few percent;
  if it does, stop and report.
- The ter-ter testsets: `length(init_mechanisms(ter_ter_rxn))` and its time and byte
  bounds. Run them alone first, with `--heap-size-hint=3000M`, and record the count, the
  seconds outside garbage collection, the allocated bytes and the live bytes after the
  call. Set the count to the measured value. Keep each bound's ratio to the local
  measurement as it is today (today 38 s local against a 400 s bound; round the new
  bound up to the next 100 s). Put the old and new numbers in the report: the maintainer
  has accepted raising these bounds and approves the values afterwards.
- If the ter-ter call needs more than 3 GB or more than 10 minutes locally, stop and
  report BLOCKED with the numbers.

- [ ] **Step 6: Run the file; all testsets pass, output pristine**

- [ ] **Step 7: Commit** (`Start the search from iso mechanisms too`)

### Task 4: Tests elsewhere that read the starting set

**Files:**
- Modify: `test/Mechanisms/test_mechanism_type.jl`,
  `test/Derivation/test_rate_equation_derivation.jl`,
  `test/Enumeration/test_expansion_moves.jl`,
  `test/Enumeration/test_candidate_mechanism_type.jl`,
  `test/test_identify_rate_equation.jl`, `test/test_oracles.jl`,
  `test/test_compile_budget.jl`, and any other test file the full suite shows failing

**Interfaces:**
- Consumes: the starting set of Task 3. Produces: a green full suite.

- [ ] **Step 1: Fix the known breakages, one file at a time, with a focused run each**

- `only(init_mechanisms(...))` on a uni-uni reaction
  (`test_mechanism_type.jl` twice, `test_rate_equation_derivation.jl` once): take the
  ordinary mechanism, the first candidate, and assert it holds no `Eprime` form.
- `[278, 1548, 15852]` in `test_expansion_moves.jl`: the new population sizes, and the
  sample sizes derived from them.
- Tests that run a check over a whole starting set keep running over the whole set.

- [ ] **Step 2: Add the end-to-end test** in `test/test_identify_rate_equation.jl`,
testset `"identify_rate_equation selects an iso mechanism"`: generate rates from

```julia
@enzyme_mechanism begin
    substrates: S
    products: P
    steps: begin
        E + S <--> EprimeP
        Eprime + P ⇌ EprimeP
        Eprime <--> E
    end
end
```

at parameters that make the `S·P` denominator term large, over a grid of `S` and `P`
that includes both together, with the noise and settings the file's smallest existing
recovery test uses. Assert the selected mechanism has a form whose name starts with
`Eprime`. If recovery needs settings no existing test uses, report that with the losses
of the three starting mechanisms; do not loosen the assertion.

- [ ] **Step 3: Run the full suite in the background and read all of its output**

`timeout 2400 julia --project -e 'using Pkg; Pkg.test(julia_args=["--heap-size-hint=2500M"])'`

Fix each failure in the test's own terms. A failure of a speed, memory or compile
budget that is not a count goes in the report with its numbers, not into a looser bound.

- [ ] **Step 4: Commit** (`Update the tests that read the starting set`)

### Task 5: The moves on iso candidates

**Files:**
- Test: `test/Enumeration/test_expansion_moves.jl`

**Interfaces:**
- Consumes: nothing new; the moves are unchanged. Produces: tests only.

Each testset writes its parent inline and asserts the count and the exact set of
children. Derive each expected child from the move's documented rule, then check it
against the move's output; a child the rule does not explain is a finding to report.

- [ ] **Step 1: Write the testsets**

1. `"_expand_re_to_ss on a merged iso ordered bi-bi"`: parent
   `E + A ⇌ EA, EA + B <--> EprimePQ, EprimeQ + P ⇌ EprimePQ, Eprime + Q ⇌ EprimeQ,
   Eprime <--> E`.
2. `"_expand_split_kinetic_group divides a group by conformation"`: an iso ordered
   bi-bi seed with two dead-end complexes whose shared kinetic group holds steps on `E`
   forms and on `Eprime` forms.
3. `"_expand_to_allosteric on a merged iso ordered bi-bi"`: the parent of testset 1,
   reaction with one allosteric regulator `R` and `oligomeric_state: 1`. 38 children:
   31 that tag sets of kinetic groups `:OnlyA` without a regulatory site, given as state
   assignments with `_testhelper_with_states` under the three conditions of
   `.claude/CLAUDE.md`; the 6 with a regulatory site and the 1 with a `:NonequalAI`
   group written out.
4. `"_expand_to_allosteric gives a non-hyperbolic iso parent children at one subunit
   only"`: the iso ordered bi-bi seed with the dead-end complex `EAP`, oligomeric states
   1 and 2; assert `!_hyperbolic_catalysis(parent)`, the exact children, and that each
   has `oligomeric_state == 1`.
5. `"_expand_add_dead_end_regulator on a merged iso ordered bi-bi"`: reaction with
   competitive inhibitor `I`; the exact children, with the inhibitor's forms on both
   conformations.

- [ ] **Step 2: Run the file; all testsets pass, output pristine**

- [ ] **Step 3: Commit** (`Test the expansion moves on iso candidates`)

### Task 6: Derivation tests of iso rate equations

**Files:**
- Modify: `test/testhelpers.jl` (one helper)
- Test: `test/Derivation/test_rate_equation_derivation.jl`

**Interfaces:**
- Produces: `_testhelper_denominator_terms(m, metabolites) -> Set{String}`: the
  denominator monomials of the rate equation of the plain mechanism `m`, each written
  like `"A·B·Q"`, the constant term as `""`.

`_testhelper_denominator_terms` interpolates. With `n` metabolites, exponents 0 to 2 and
the grid `1:3` per metabolite, at `BigFloat` precision 512: draw the fitted constants
and `Keq` at random, evaluate `D(x) = (∏ substrates − ∏ products / Keq) / v(x)` on the
grid with `_testhelper_evaluate_law(EnzymeRates.Derivation._memo_law(m), env)`, solve
the Vandermonde system for the coefficients, check the interpolant against `D` at one
off-grid point to `1e-60` of the largest coefficient (error if it fails: the denominator
is not such a polynomial), and return the monomials whose coefficient exceeds `1e-60` of
the largest.

- [ ] **Step 1: Write the tests**

1. `"iso ordered bi-bi matches its hand-derived rate equation"`: the six-step seed of
   Task 1 against the appendix of the spec, as an `analytical_rate_fn` in the style the
   file uses, at random parameters and concentrations.
2. `"an iso mechanism with a dead-end complex"`: the same seed with `EA + P ⇌ EAP`,
   against `_testhelper_reference_qssa`, and
   `"A·P^2·Q" in _testhelper_denominator_terms(m, [:A, :B, :P, :Q])` (the helper writes
   a square as `P^2`).
3. `"Segel's iso schemes add the terms of Table IX-5"`: five pairs, every step at steady
   state, each iso scheme against `_testhelper_reference_qssa`, and
   `terms(iso) == terms(ordinary) ∪ added`:

   | Scheme | Ordinary steps | Iso steps | `added` |
   |:--|:--|:--|:--|
   | Ordered bi-bi | `E + A <--> EA`, `EA + B <--> EPQ`, `EPQ <--> EQ + P`, `EQ <--> E + Q` | product side on `Eprime`, `Eprime <--> E` | `A·B·Q`, `A·P·Q`, `A·B·P·Q` |
   | Theorell–Chance | `E + A <--> EA`, `EA + B <--> EQ + P`, `EQ <--> E + Q` | `EA + B <--> EprimeQ + P`, `EprimeQ <--> Eprime + Q`, `Eprime <--> E` | `A·B·Q`, `A·P·Q` |
   | Ping-pong, iso step at `E` | `E + A <--> EP*`, `EP* <--> E* + P`, `E* + B <--> EQ`, `EQ <--> E + Q` | second half's product side on `Eprime` | `A·Q`, `A·B·Q`, `A·P·Q` |
   | Ping-pong, iso step at `F` | as above | first half's product side on `Eprime`, `Eprime* <--> E*` | `B·P`, `A·B·P`, `B·P·Q` |
   | Ping-pong, both | as above | both | all six |

   `*` is `_res_plusA_minusP`. A probe measured exactly these sets.
4. `"a ping-pong of three half-reactions with an iso step after each"`: written out,
   every step at steady state, against `_testhelper_reference_qssa`.
5. `"an allosteric iso mechanism"`: the merged iso ordered bi-bi with the iso step's
   kinetic group tagged `:OnlyA`, and with it tagged `:NonequalAI`, at one and two
   subunits, each against the reference the file's allosteric testsets use.

- [ ] **Step 2: Run the file; all testsets pass, output pristine.** A mismatch with a
reference is a derivation bug: stop and report it with the mechanism.

- [ ] **Step 3: Commit** (`Test the rate equations of iso mechanisms`)

### Task 7: Docs, roadmap, version

**Files:**
- Modify: `docs/src/identify/enumeration_engine.md`, `docs/src/identify/combinatorics.md`,
  `docs/src/roadmap.md`, `docs/src/developer.md`, `docs/src/tutorial.md` and
  `docs/src/getting_started.md` if their text states what the change makes false,
  `ROADMAP.md`, `Project.toml`, `.claude/CLAUDE.md` (the memory-guard sentence, only if
  a bound it quotes changed)
- Delete: `docs/superpowers/specs/2026-11-24-iso-enumeration-design.md`,
  `docs/superpowers/plans/2026-12-05-iso-enumeration.md`

- [ ] **Step 1: Docs pages**, as the spec's "Guards and docs" lists: the starting-set
section of `enumeration_engine.md` gains a paragraph on iso versions and the two kinds
left out, and its counts are re-read from the tests; `combinatorics.md`'s counts,
its ter-ter 250,855 included; `docs/src/roadmap.md` loses the iso entry and rewords the
allosteric ping-pong sentence; `developer.md`'s sentence on a slow isomerization and
`_requires_hyperbolic_catalysis` is reworded. Write for a scientist: problem first, one
example, then names.

- [ ] **Step 2: `ROADMAP.md`**, as the spec lists: remove "Enumerate Cleland iso
mechanisms" and give its kinetic-cooperativity note an entry of its own; reword the
allosteric ping-pong Known issue; update the Known issues that quote starting-set
counts; add the new entries the spec names, with its measured numbers.

- [ ] **Step 3: `Project.toml` version 0.12.0.** Run `julia test/update_module_map.jl`
and `test/test_boundaries.jl` (focused run); update the Developer page's file table if
the boundary test asks.

- [ ] **Step 4: Delete the spec and this plan** (`git rm`). Before deleting, check that
every number the docs and `ROADMAP.md` now quote is in a test or in `ROADMAP.md` itself.

- [ ] **Step 5: Run the full suite in the background; read all output; it passes.**

- [ ] **Step 6: Commit** (`Document iso enumeration and bump to 0.12.0`)
