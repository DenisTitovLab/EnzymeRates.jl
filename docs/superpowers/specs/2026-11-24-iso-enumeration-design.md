# Enumerate Cleland iso mechanisms: design

Date: 2026-11-24, revised 2026-12-04 for 0.11.1. Status: awaiting the maintainer's approval.

## The problem

In an iso mechanism the chemistry leaves the enzyme in a second conformation, which
returns to the first only through a slow step of its own. Cleland and Segel tabulate these
mechanisms because their rate equations hold concentration terms that no one-conformation
mechanism has. The package derives the rate equation of an iso mechanism that a user
writes, but its search builds none, so it can never select one.

## The proposed change

For every mechanism the search starts from, it also starts from the iso versions of that
mechanism: the same binding order and dead-end complexes, with the products leaving from
the second conformation and one more step that returns the free enzyme to the first. The
search then expands these as it expands any mechanism. It leaves out the iso mechanisms
that fit a constant the data cannot determine.

## What an iso mechanism adds

The second conformation is written `Eprime`, and the step `Eprime <--> E` is the iso step,
the names of `docs/src/deriving/iso.md`. Denominator terms, read from the package's own
rate equations and equal to Segel's Table IX-5:

| Mechanism | Ordinary denominator | Iso adds |
|:--|:--|:--|
| Ordered bi-bi | `1, A, Q, A·B, P·Q` | `A·B·Q, A·P·Q, A·B·P·Q` |
| Theorell–Chance | as ordered | `A·P·Q, A·B·Q` |
| Random bi-bi, rapid equilibrium | `1, A, B, P, Q, A·B, P·Q` | `A·B·P, A·B·Q, A·P·Q, B·P·Q, A·B·P·Q` |
| Ordered with dead end `EAP` | the ordered terms and `A·P` | the three iso terms and `A·P²·Q` |
| Ping-pong, iso step at free `E` | `A, B, P, Q, A·B, A·P, B·Q, P·Q` | `A·Q, A·B·Q, A·P·Q` |
| Ping-pong, iso step at the covalent form | as above | `B·P, A·B·P, B·P·Q` |
| Ping-pong, both iso steps | as above | all six |
| Ordered ter-ter | `1, A, R, A·B, Q·R, A·B·D, P·Q·R` | `A·B·D·R, A·P·Q·R, A·B·D·Q·R, A·B·P·Q·R, A·B·D·P·Q·R` |

Segel calls the three ping-pong rows Iso Tetra Uni (E isomerizes), Uni Uni Iso Uni Uni
(F isomerizes) and Di-Iso. With a dead-end complex the iso rate equation carries a squared
term: the dead-end binding in one conformation multiplies the catalytic binding of the same
metabolite in the other, because the two conformations are not at equilibrium.

## Goals

- `candidate_mechanisms(reaction)` also returns iso mechanisms, for every reaction:
  - for each catalytic topology and each of its chemistry steps, the version with one iso
    step after that chemistry step;
  - for each topology with two chemistry steps (ping-pong) and a dead-end complex, the
    version with an iso step after each.
- No iso mechanism in the starting set is a phantom: a mechanism whose fitted constants
  outnumber the constants the data determine (`_testhelper_identifiable_rank`,
  `test/testhelpers.jl`, computes that number). A test checks this for uni-uni, bi-bi and
  ping-pong bi-bi.
- The seven expansion moves expand an iso candidate as they expand any other.
- No public name, argument or exported function changes.

## Non-goals

- Kinetic cooperativity of a monomer (mnemonic and slow-transition mechanisms, where both
  conformations bind substrate). It stays parked; see `ROADMAP.md`.
- The Known issue "An allosteric ping-pong whose covalent forms empty only by binding B
  cannot stop both half-reactions". Its fix needs the two allosteric conformations to
  interconvert at the covalent form, a change to the allosteric derivation.
- A ping-pong with both iso steps and no dead-end complex. Every form of it is a phantom.
- Fitting fewer constants than a mechanism has. A phantom iso mechanism could be kept if
  one of its constants were computed from the others; the maintainer declined that here
  and asked for it as its own project (`ROADMAP.md`, "Fit a law in its identifiable
  coefficient form").
- A guarantee that every descendant of an iso candidate is free of phantoms. The guarantee
  covers the starting set and its children by `_expand_re_to_ss`.

## Anti-goals

- A numeric rank computation in `src/`. The rank is a test-time tool only.
- An option to switch iso mechanisms off, or a limit on which reactions get them.
- A limit on the allosteric states of an iso step. The maintainer decided on 2026-12-04
  that it is tagged like any kinetic group.
- Any change to the ordinary candidates: the starting set holds every candidate it holds
  today.

## What the probes established

All from throwaway probes, using the enumerator's own functions and
`_testhelper_identifiable_rank`. The counts of the first five paragraphs are from 0.11.0;
#110 did not change the plain starting set.

**The phantom.** An iso mechanism can carry the dwell-time gauge that `ROADMAP.md` names:
one direction in parameter space that leaves the rate equation unchanged. It lengthens the
enzyme's stay among the `E` forms and shortens its stay among the `Eprime` forms. It exists
only when the binding constants on each side can absorb the change, and a binding constant
shared by two steps cannot. So random order on a side, or a dead-end complex, removes it.

**Seeds.** A seed is a topology with a set of dead-end complexes, every binding at rapid
equilibrium and its chemistry step and iso step at steady state. Over the uni-uni and
bi-bi starting sets, the iso seed is a phantom exactly when every kinetic group holds one
step: uni-uni and the four ordered bi-bi seeds without dead-end complexes, each one
constant over its rank. The other 51 bi-bi iso seeds fit 7 constants at rank 7.

**Variants.** The starting set also holds each seed's merged and Theorell–Chance variants
(the engine page, "Merged and Theorell–Chance variants"). Every smallest such variant of an
iso seed is free of phantoms: 112 merged and 21 Theorell–Chance for uni-uni and bi-bi, 56
and 16 for the bi-bi ping-pong with one iso step.

**More steady-state steps.** On one topology per class, a phantom appears among the larger
steady-state sets only when some merged complex with exactly two steps has both at steady
state. That pattern is a phantom in every case tested but one, which has the rate equation
of a seed already in the set.

**Both iso steps on a ping-pong.** Without a dead-end complex every form is a phantom.
With each of the six dead-end sets, all 66 forms tested are free of phantoms; the smallest
fit 8 or 9 constants.

**What the skipped ordered seeds lose.** For the ordered bi-bi without dead-end complexes
the set holds the two merged variants (the last substrate's binding at steady state, or the
first product's release) in place of the seed. They reach the seed's rate equations in
which, with the constant term set to 1, the `A·B·Q` coefficient is at least the `A·B`
coefficient times the `Q` coefficient, or the same holds for `A·P·Q` against `A` and `P·Q`.
About a third of randomly drawn rate equations of the seed lie outside both. The maintainer
accepted this loss. For uni-uni the merged variants reach every rate equation of the seed.

**Ter-ter.** Ter-ter has 223 topologies, 54 of them with two chemistry steps, so 277
versions with one iso step; its 35,665 ordinary seeds gain 48,775 iso seeds. Its ordinary
mechanisms cannot give the iso terms: each pairs the first substrate with the last product,
which in a one-conformation ordered mechanism both bind only free `E`.

**Allosteric children, on 0.11.1.** `_expand_to_allosteric` (makes a plain mechanism
allosteric, `src/Enumeration/expansion_moves.jl`) ran on three iso mechanisms free of
phantoms and on their ordinary versions, at one and two subunits with one declared
regulator. "Returned" counts the children at two subunits, without a regulatory site, that
`_enumerator_returns` (the enumerator's last filter,
`src/Enumeration/candidate_mechanism_type.jl`) accepts.

| Parent (fitted constants) | Children emitted | Returned | Phantoms among returned |
|:--|--:|--:|--:|
| Ordered bi-bi, merged (5) | 36 | 12 | 0 |
| Its iso version (6) | 76 | 25 | 1 |
| Random bi-bi seed (5) | 70 | 27 | 1 |
| Its iso version (7) | 142 | 56 | 0 |
| Ping-pong, merged (5) | 44 | 9 | 1 |
| Its iso version (7) | 92 | 22 | 0 |

The two phantom iso seeds give 36 phantoms of 56 and 87 of 93. At one subunit many
children are phantoms for ordinary and iso parents alike, the Known issues on `L`; with
the iso step `:OnlyA`, 54 of 68 are.

**A finding outside this change.** Today's ordinary ping-pong, merged with all four
kinetic groups at steady state, fits 7 constants at rank 6. `_expand_re_to_ss` reaches it.
It goes in `ROADMAP.md` as a Known issue.

## Approaches

1. **Build the iso versions with the topologies (chosen).** The dead-end, grouping, merge
   and variant-search code then runs on them as on any topology. The dead-end code already
   keys on the conformation label, so a dead-end complex stays inside one conformation and
   no equilibrium path joins `E` to `Eprime`. The iso seeds come out of the same pipeline.
   Cost: see "Search cost".
2. **Relabel each finished merged or Theorell–Chance variant.** Less code changes, but it
   misses the iso seeds, and a dead-end complex such as `EAQ`, which binds to both `EA`
   and `EQ`, would join the two conformations at equilibrium unless a special case splits
   it.
3. **An eighth move, "add an iso step".** The search would try iso only on promising
   parents. But the cheapest ordered iso mechanisms (6 fitted constants) have no valid
   ordinary parent, since without the iso step they have no maximal rate, so the move
   would have to rewrite its parent, which no move does.

The maintainer chose approach 1, with phantoms kept out by rules that read the mechanism's
graph and that a test-time rank check pins.

## Design

### An iso version of a topology

`_catalytic_topologies` (`src/Enumeration/starting_mechanisms.jl`) builds each catalytic
topology of a reaction: its forms and steps, without dead-end complexes. For a topology and
one of its chemistry isomerizations, the iso version moves that isomerization's product
side onto `Eprime` and adds an iso step:

- The product side is the isomerization's product-bound form and every form reached from
  it by releasing products, down to the bare form `T` that holds no reactant (free `E`, or
  the covalent form of a ping-pong's first half).
- Each such form but `T` becomes the form with the same contents and the label `Eprime`.
  The last releases lead to a new bare form, `T` with the label `Eprime`.
- The iso step joins that form to `T`. It is at steady state and alone in its kinetic
  group.

Ordered bi-bi, as the seed writes it:

```
E + A ⇌ EA
EA + B ⇌ EAB
EAB <--> EprimePQ
EprimePQ ⇌ EprimeQ + P
EprimeQ ⇌ Eprime + Q
Eprime <--> E
```

Bi-bi ping-pong with the iso step after the first half, unmerged:

```
E + A ⇌ EA
EA <--> EprimeP_res_plusA_minusP
EprimeP_res_plusA_minusP ⇌ Eprime_res_plusA_minusP + P
Eprime_res_plusA_minusP <--> E_res_plusA_minusP
E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
EB_res_plusA_minusP ⇌ EQ
EQ ⇌ E + Q
```

A topology with `n` chemistry isomerizations has `n` versions with one iso step. A
topology with two also has the version with both, which the starting set keeps only with a
dead-end complex (rule 3 below).

### Where they enter

`_catalytic_topologies` returns today's topologies first, unchanged and in today's order,
then the iso versions. `_expand_substrate_product_dead_ends` (adds each set of dead-end
complexes) and `_seed_groups` (groups a seed's steps), both in the same file, then treat
an iso version as a topology. The dead-end function needs no change: the probes ran it on
iso topologies and it built each dead-end complex in the conformation of the form it
extends.

`init_mechanisms` (the plain starting mechanisms, same file) returns today's candidates
first, in today's order, then the iso seeds, then their variants. Since 0.11.1 both
`candidate_mechanisms(reaction)` and `seed_mechanisms` (the starting mechanisms when a
regulator is required) start from `init_mechanisms`, so iso mechanisms reach both with no
further code.

### Telling the iso step from chemistry

Today a step that takes up and gives off nothing is a chemistry isomerization (`_is_iso`,
`src/Enumeration/candidate_mechanism_type.jl`). An iso step is such a step too. The
enumerator tells them apart by the forms: an iso step joins two forms whose records
(`_FormRecord`) differ only in the label. Three places use the distinction, all in
`src/Enumeration/starting_mechanisms.jl`:

- **The seed's flags.** A seed puts its first chemistry isomerization and its iso steps at
  steady state and every other step at rapid equilibrium.
- **The merge.** `_seed_bases` (builds the merged and Theorell–Chance graphs of a seed)
  merges chemistry isomerizations only. The graph keeps its iso step, at steady state.
- **The variant screen.** `_seed_candidate_screen` (the cheap tests of a variant's
  steady-state set) must accept a graph that holds an iso step. It errors today on any
  isomerization.

An iso step is created at steady state and no move turns a step back to rapid equilibrium,
so it never equilibrates. At rapid equilibrium it would give the one-conformation rate
equation with a spare constant.

### Keeping phantoms out

Three rules, each reading the graph and the kinetic groups, with no numerics:

1. An iso seed in which every kinetic group holds one step is not emitted. Its variants
   are.
2. A mechanism with an iso step is not emitted when some merged complex has exactly two
   steps and both are at steady state. The rule applies in the variant search
   (`_seed_variants`) and in `_expand_re_to_ss` (changes a kinetic group from rapid
   equilibrium to steady state, `src/Enumeration/expansion_moves.jl`). It lives beside
   `_merged_complexes` (finds a mechanism's merged complexes) in
   `candidate_mechanism_type.jl`, since both files use it. Today's `_lumping_twin` rule,
   which skips an ordinary merged variant with the rate equation of its seed, stays as it
   is.
3. A version with two iso steps is built only on a topology with a dead-end complex.

A seed that rule 1 skips is skipped outright. This differs from a degenerate ping-pong
seed, which `_base_tier` (builds the plain mechanisms the search starts from,
`starting_mechanisms.jl`) replaces by its children: the skipped iso seed's children by
`_expand_re_to_ss` would be mechanisms that rule 2 skips as well.

### The moves

No move is written for iso mechanisms, and only `_expand_re_to_ss` changes, by rule 2.

- `_expand_split_kinetic_group` (gives the steps of one kinetic group constants of their
  own by binding context) already divides a group by conformation; an iso candidate
  is the first the engine builds that reaches that code.
- `_expand_to_allosteric` tags the iso step's kinetic group `:OnlyA` or `:EqualAI` like any
  other, and `_expand_change_allo_state` (tags groups `:NonequalAI`) can tag it so.
  `_chemistry_groups` (marks the groups whose `:OnlyA` sets are also emitted with a
  regulator) counts every step but a plain binding, so it counts the iso step as
  chemistry. The maintainer agreed
  to both on 2026-12-04. Neither function changes.
- Above one catalytic subunit `_expand_to_allosteric` gives no child to a parent whose
  rate equation is not hyperbolic. That covers every iso mechanism with a dead-end
  complex, because of the squared term.

### Names

`Eprime` is the second label. `_check_decodable_names` (refuses a reaction whose
metabolite names make two forms spell alike, `starting_mechanisms.jl`) must treat it as it
treats `E`.

## Tests

Following the rules in `CLAUDE.md`:

- **Derivation** (`test/Derivation/`). The iso ordered bi-bi mechanism, merged with the
  last substrate's binding at steady state, written out with `@enzyme_mechanism` and
  compared with its hand-derived rate equation at random points (appendix). One more with
  a dead-end complex, compared with the mass-action steady state
  (`_testhelper_reference_qssa`), with an assertion that the rate equation is of degree 2
  in the dead-end metabolite. For Segel's iso ordered bi-bi, iso Theorell–Chance and three
  iso ping-pong schemes, each written out, the set of denominator terms equals the
  ordinary scheme's plus the terms Table IX-5 lists.
- **Topologies and starting set** (`test/Enumeration/test_starting_mechanisms.jl`). The
  uni-uni iso starting candidates written out in full as an exact set. For bi-bi, the
  count, the count of each kind (seeds, merged, Theorell–Chance), and that the first 239
  candidates of `init_mechanisms` are today's in today's order. The same for the bi-bi
  ping-pong reaction, with the versions that hold both iso steps counted apart.
- **Moves** (`test/Enumeration/test_expansion_moves.jl`). The exact children of the merged
  iso ordered bi-bi candidate by `_expand_re_to_ss`, written out, showing that the child
  with both steps of the merged complex at steady state is absent. The exact children of
  one iso candidate with a dead-end pair by `_expand_split_kinetic_group`, showing the
  split by conformation. The exact children of the merged iso ordered bi-bi candidate by
  `_expand_to_allosteric` at one oligomeric state, given as state assignments
  (`_testhelper_with_states`) since they exceed 20, and the same parent with one declared
  regulator, showing the sets that hold the iso step emitted with it. An iso parent with a
  dead-end complex getting children at one subunit only.
- **Rank check** (an aggregate check, marked as one). For the uni-uni, bi-bi and bi-bi
  ping-pong reactions, every iso candidate of the starting set and every child of it by
  `_expand_re_to_ss` has `_testhelper_identifiable_rank` equal to its fitted-constant
  count. The probe's check of the three starting sets, 261 mechanisms, ran in 12 s
  including startup; the children are several times as many. The test runs in the suite in
  full if it takes under about a minute. If it takes longer the builder asks the
  maintainer where it should run.

## Search cost

Measured on 0.11.1 with a probe that built the iso starting mechanisms beside the
ordinary ones (one iso step only), for the bi-bi reaction `A[CX] + B[N] → P[C] + Q[NX]`
at one and two subunits:

| | Today | With iso |
|:--|--:|--:|
| Plain starting mechanisms | 278 | 567 |
| Starting mechanisms, regulator `R` required | 14,078 | 37,026 |
| Time to build that set | 9 s | 28 s |
| Starting mechanisms, inhibitor `I` required | 1,548 | 3,269 |

The same probe on the maintainer's PFKP reaction (ordered or ping-pong bi-bi, both
substrate and product pairs declared `shared_catalytic_site`, five typed allosteric
regulators all required, four subunits):

| | 0.11.0 | 0.11.1 | With iso |
|:--|--:|--:|--:|
| Plain starting mechanisms | | 184 | 412 |
| Of those, hyperbolic | | 71 | 130 |
| `candidate_mechanisms(rxn)` | 722 | 1,641 | 3,141 |

PFKP grows 1.9 times, less than the test reaction: at four subunits only a parent with a
hyperbolic rate equation becomes allosteric, and an iso mechanism with a dead-end complex
is not hyperbolic. Of the 3,141, 1,125 fit 11 constants, the smallest count, against
1,077 of today's 1,641.

- An iso parent has one more kinetic group, so `_expand_to_allosteric` gives it about
  twice the children. That is why the set with a required regulator grows 2.6 times while
  the plain set doubles.
- Every declared regulator is required by default, and `identify_rate_equation` fits the
  whole starting set in its first batch. So a reaction with one regulator fits 2.6 times
  as many mechanisms before any selection.
- With an inhibitor and a regulator both required the set is 236,444 today. At the same
  ratio it would be about 620,000; this was not built. The builder measures it early and
  stops to ask if it no longer fits the machine.
- There is no switch. The maintainer chose on 2026-12-04 to tag the iso step like any
  group, knowing the first of these figures as an estimate of 2.5 times.

## Guards and docs

- The bi-bi memory bounds in `test/Enumeration/test_starting_mechanisms.jl` are
  re-measured for the larger starting set.
- The ter-ter budget test pins 251,107 candidates, under 400 s outside garbage collection.
  With iso versions expect about 600,000 candidates, about 90 s locally where it takes
  38 s now, about 800 s on the macOS runner, and about 1.7 GiB live where it holds 723 MiB.
  These are estimates from the seed counts. The maintainer accepted raising the ter-ter
  bounds. The builder measures early, brings the measured numbers for approval of the new
  bounds, and stops to ask if the full suite no longer fits beside the 4 GB the 7.7 GB
  machine allows it.
- `docs/src/identify/enumeration_engine.md`: the starting set section, its counts, a
  paragraph on iso versions and the three rules, and move 1. `docs/src/roadmap.md`: the
  iso entry goes. `docs/src/developer.md` and the module map only if a file's `ABOUTME`
  lines or the calls between files change.
- `ROADMAP.md`: the entry "Enumerate Cleland iso mechanisms" goes, and the Known issues
  that give starting-set counts get the new numbers. New entries: the rate equations of
  the ordered iso seed that the starting set cannot reach, the ping-pong with both iso
  steps and no dead-end complex, phantoms among deeper children of iso candidates, the
  ordinary merged ping-pong with four steady-state groups at rank 6, and whether
  identify's handling of `L` phantoms covers an iso step tagged `:OnlyA` at one subunit.
- A minor version bump, to 0.12.0, since the search space grows.

## Left to the builder

- Whether an iso version is made inside the topology walk or by rewriting a finished
  topology. The probes rewrote finished topologies.
- The name and placement of the function that recognises an iso step and of rule 2's
  function, within the file rules of `CLAUDE.md`.
- How the variant screen treats an iso step internally.
- How the Table IX-5 test reads a rate equation's denominator terms. The probe
  interpolated the denominator at integer concentrations in `BigFloat`.
- The order of work, provided the rank check runs early: if it finds a phantom outside the
  three rules, the builder extends a rule toward skipping more and reports it, and stops
  to ask if no simple rule on the graph fits.

## Calls made without the maintainer

- The version with both iso steps is built on topologies with a dead-end complex and
  skipped without one. Proposed on 2026-11-24 and not answered.
- The first-batch cost with a required regulator is accepted without a switch, following
  the maintainer's earlier choice for ter-ter.

## Appendix: the hand-derived law

Iso ordered bi-bi with every binding at rapid equilibrium, chemistry `EAB <--> EprimePQ`
with rate constants `k1` forward and `km1` reverse, and the iso step `Eprime <--> E` with
`k2` forward and `km2` reverse. Write `a = A/K_A`, `ab = A·B/(K_A·K_B)`, `q = Q/K_Q`,
`pq = P·Q/(K_P·K_Q)`. Then

```
v = (k1·k2·ab − km1·km2·pq) / den
den = (k2 + km2) + k2·a + (k1 + k2)·ab + km2·q + (km1 + km2)·pq
      + km1·a·pq + k1·ab·q + (k1 + km1)·ab·pq
```

The package's law for this mechanism agreed with it to 2.4e-14. The merged variant with
the last substrate's binding at steady state is this law at `k1 → ∞` with `k1/K_B` held
fixed, which gives the law the derivation test compares against; the builder derives that
limit and checks it against the mass-action steady state before using it.
