# Dead-end complexes and inhibitors that follow the conformation: design

## Problem

An iso mechanism has two conformations of the enzyme: the substrates bind one (`E`) and
the products leave the other (`Eprime`). The enumerator ignores this when it adds a
dead-end complex of a substrate and a product: on the iso ordered bi-bi it builds a
complex of A and P on `E`, though P never binds `E`, and a complex of A and Q on `Eprime`,
though A never binds `Eprime`. It is equally blind when it adds a competitive inhibitor:
the inhibitor always binds both conformations, and the enzyme isomerizes with the
inhibitor bound as fast as without it. So the search holds complexes with no biophysical
basis, lacks the inhibitor that binds one conformation alone, and its starting sets are
about twice as large as they need be, which is most of why the test suite grew from 11 to
18 minutes when the iso mechanisms arrived.

## Proposed change

A metabolite joins a dead-end complex on a conformation only if it binds that conformation
in the catalytic cycle. A competitive inhibitor mimics what it competes with: it competes
with at least one substrate or product, no longer with at least one of each, and binds
where those bind, so it lands on `E`, on `Eprime` or on both as they do. An enzyme form
with an inhibitor bound can bind and release other ligands, and does nothing else: no
chemistry and no change of conformation. A substrate or product that is its own inhibitor
binds only the forms that do not bind it productively.

## Why

The maintainer's reasoning, 2026-12-07:

- If S1 does not bind `Eprime`, a dead-end complex of `Eprime`, S1 and a product cannot
  exist either. A mechanism that needs S1 on `Eprime` gets it by declaring S1 a
  competitive inhibitor, as it gets competition of S1 with S2.
- The search does not allow `EprimeP <--> EP`, so it should not allow `EprimeI <--> EI`.
- `EAI + B <--> EIQ + P` would let I act as an activator; that waits until activators of
  the catalytic mechanism are added on purpose.

## Goals, non-goals, anti-goals

Goals:

- Rules 1 to 4 below, in the enumerator.
- Tests, docs and `ROADMAP.md` that describe the mechanisms as enumerated, with the
  counts re-measured.
- A test suite whose time is measured again afterwards and reported against `main`'s 11
  minutes.

Non-goals:

- No change to `Derivation`, `DSL`, `Mechanisms` or `Fitting`. A hand-written mechanism
  may still hold any complex or step; only the enumerator stops building some.
- No activators of the catalytic mechanism.
- No change to the allosteric moves, to `_redundant_copy_groups` (drops an inhibitor copy
  the data cannot tell from a productive complex) or to `_inhibitors_bind` (requires an
  inhibitor to bind in some allosteric conformation), both in
  `src/Enumeration/candidate_mechanism_type.jl`.

Anti-goals:

- A second rule in the inhibitor move that names conformations. The conformation an
  inhibitor binds must follow from what it competes with.
- A switch that turns any of the rules off.

## How the enumerator works today

- `_expand_substrate_product_dead_ends(topos, reaction)`
  (`src/Enumeration/starting_mechanisms.jl`) takes each catalytic topology or iso version
  and adds dead-end forms. A dead-end form is a catalytic form with one more substrate or
  product bound that holds at least one of each, not all of either, and no declared
  `shared_catalytic_site` pair. It keeps the conformation of the form it extends, whatever
  the added metabolite binds. Each competition pattern (`_competition_patterns`, the sets
  of forbidden substrate–product pairs) keeps the forms that hold none of its pairs.
- `init_mechanisms` (same file) leaves out an iso seed in which every kinetic group holds
  one step, since it fits a constant the data cannot determine; its merged and
  Theorell–Chance variants (`_seed_variants`) stay.
- `_expand_add_dead_end_regulator(c, rxn)` (`src/Enumeration/expansion_moves.jl`) adds one
  competitive inhibitor to a candidate. `_inhibitor_competition_patterns` lists what the
  inhibitor competes with: at least one substrate, at least one product and any subset of
  the inhibitors already bound. The inhibitor is placed at each form where a competed
  metabolite is free (`_forms_where_free`), but at none that holds every substrate, every
  product or a competed metabolite. All its bindings form one new rapid-equilibrium
  kinetic group, one constant.
- `_dead_end_graph(c, reg, sites)` (same file) builds the child's steps. Each step of the
  parent whose two ends are both sites is copied between the two complexes, in the step's
  own kinetic group: a binding (`EI + Q ⇌ EIQ` beside `E + Q ⇌ EQ`), the iso step
  (`EprimeI <--> EI`), a Theorell–Chance step (`EAI + B <--> EIQ + P`), or the chemistry
  isomerization of a ping-pong half-reaction (`EBI_res_plusA_minusP <--> EIQ`, testset
  "_expand_add_dead_end_regulator: inhibitor mirrors one half-reaction",
  `test/Enumeration/test_expansion_moves.jl`).
- A substrate or product declared as its own competitive inhibitor binds as a copy at a
  dead-end site (`ESmod`), placed by the same move.

## The rules

### Rule 1: a dead-end complex follows the conformation

In `_expand_substrate_product_dead_ends`, a metabolite `m` extends a catalytic form `x`
only if some step of the topology takes up or gives off `m` at a form of `x`'s
conformation. The conformation is the form's label (`E` or `Eprime`); a covalent residual
does not make a conformation, so ordinary mechanisms, ping-pong ones included, are
unchanged.

Consequences, measured in a scratch copy:

- In every iso version of a sequential topology the substrates bind only `E` forms and
  the products only `Eprime` forms, so it gets no substrate–product dead-end complex. A
  ping-pong iso version keeps those on a conformation that binds a substrate and a
  product.
- A fully ordered sequential iso seed then has one step in every kinetic group and is
  left out by the existing rule of `init_mechanisms`; it enters as its merged and
  Theorell–Chance variants only. An iso seed with random-order binding on the substrate
  or the product side keeps its chemistry isomerization. Of the 27 iso bi-bi starting
  mechanisms that remain, 5 are such seeds, 18 are merged variants and 4 are
  Theorell–Chance variants.

### Rule 2: an inhibitor competes with at least one substrate or product

`_inhibitor_competition_patterns` returns every pattern with a non-empty set of
substrates and products together, and any subset of the bound inhibitors. Placement is
unchanged. So:

- On an iso mechanism of a sequential reaction an inhibitor that competes with substrates
  alone binds `E` forms, one that competes with products alone binds `Eprime` forms, and
  one that competes with both binds forms of both conformations.
- Ordinary mechanisms gain placements too. The ordered bi-bi gains I at `EA` alone
  (competitive with B, uncompetitive with A) and I at `EQ` alone; today I at `EA` always
  comes with `E` or `EQ`.

### Rule 3: an inhibitor's complexes only bind and release

`_dead_end_graph` copies a step between two complexes only if it is a plain binding
(`_is_plain_binding`, `src/Enumeration/candidate_mechanism_type.jl`: it takes up one
metabolite and its second form is its first with that metabolite added). Every other step
is chemistry or a change of conformation and is not copied: an iso step, a chemistry
isomerization, a fused binding (the last substrate binding straight into the
product-bound form), a Theorell–Chance step, an exchange. Two documented behaviours go
with it:

- `EprimeI <--> EI`: with I at free `E` and free `Eprime`, the two complexes are dead
  ends of their own conformation.
- The half-reaction of a ping-pong run with the inhibitor bound
  (`docs/src/identify/enumeration_engine.md`, "In a ping-pong mechanism it can carry out
  the one half-reaction whose ligands the inhibitor does not compete with"), whether the
  half-reaction is a chemistry isomerization or a Theorell–Chance step.

The scratch copy that gave the counts below copied every step that takes up or gives off
exactly one metabolite, so it still copied a fused binding between two sites. The counts
of the rows with an inhibitor may therefore differ from the built rule's: they show the
size of the change and are not an acceptance check.

The bindings of one placement stay one kinetic group with one constant;
`_expand_split_kinetic_group` (gives the steps of a kinetic group constants of their own,
same file) can part the `E` and the `Eprime` binding afterwards.

### Rule 4: a reactant that is its own inhibitor binds where it does not bind productively

Proposed by the assistant, not yet approved. For an inhibitor that is a substrate or
product M of the reaction, `_expand_add_dead_end_regulator` skips each pattern in which M
competes with M, and places the copy at no form where M is free on a productive step.

Reason: with rules 1 to 3 alone, the uni-uni reaction that declares S its own inhibitor
gets five starting mechanisms, and one of them, `E + S ⇌ ESmod` beside the merged
`E + S <--> EprimeP`, fits 5 constants of which the data determine 4. The merged step
already stands for S bound at `E`, so the copy adds no term to the rate equation.
`_redundant_copy_groups` does not catch it, because the mechanism has no `ES` form to
compare with. With rule 4 the reaction gets exactly two starting mechanisms, the two
merged iso variants with `Eprime + S ⇌ EprimeSmod`, whose rate equation has the S² term of
substrate inhibition and whose 5 constants the data determine. This is the maintainer's own
statement of where such a complex comes from: S on the conformation that does not bind
it.

What rule 4 gives up: the copy of M at a form that also binds M productively, a second,
non-productive orientation of a complex the mechanism has. Today's search keeps such a
copy where `_redundant_copy_groups` finds the data can tell it from the productive
complex, as beside a steady-state binding of M. About a dozen testsets of
`test/Enumeration/test_expansion_moves.jl` (roughly lines 2577 to 4340, for example
"Mechanism — ordered bi-bi with A as its own inhibitor: three placements") reach
`_redundant_copy_groups` through such a placement. Under rule 4 the move no longer makes
those placements; the function still decides a copy beside a substrate–product dead-end
complex of the same composition (A's copy at `EQ` beside `EAQ`), and the split, tagging
and relaxing moves still call it. Those testsets are rewritten so that each property they
assert of `_redundant_copy_groups` stays asserted, on a placement the move still makes or
on a candidate written by hand.

If the maintainer declines rule 4, rules 1 to 3 stand alone: the uni-uni testset pins
the five mechanisms, and `ROADMAP.md` records the one that fits an undetermined
constant.

Measured on the bi-bi reaction with A, and with P, as its own inhibitor (scratch copy,
rank of the sensitivity matrix by `_testhelper_identifiable_rank`, `test/testhelpers.jl`):

| Rules | Starting mechanisms, ordinary + iso | Sampled | Fit an undetermined constant |
|:--|--:|--:|--:|
| today | 1,319 + 991 | 166 per reaction | 0 (A), 1 (P) |
| 1 to 3 | 1,568 + 256 | 169 per reaction | 5 (A), 1 (P) |
| 1 to 3, M never competes with M | 1,017 + 153 | 238 per reaction | 1 (A), 0 (P) |
| 1 to 4 | 595 + 153 | 451 per reaction | 0 (A), 0 (P) |

## Examples to pin in tests

The merged iso ordered bi-bi `E + A ⇌ EA`, `EA + B <--> EprimePQ`,
`EprimeQ + P ⇌ EprimePQ`, `Eprime + Q ⇌ EprimeQ`, `Eprime <--> E` with inhibitor I has 4
children today and 8 under the rules: I at `E`, at `EA`, at `EprimeQ`, at `Eprime`, and
the four pairs of one `E` form and one `Eprime` form, none with `EprimeI <--> EI`. Each
fits 7 constants that the data determine.

The ordinary ordered bi-bi has 4 children today and 6 under the rules: `{E}`, `{EA}`,
`{EQ}`, `{E, EQ}`, `{EA, EQ}`, `{E, EA}`. The ordinary ordered Theorell–Chance mechanism
has the same six placements, and `{EA, EQ}` no longer holds `EAI + B <--> EIQ + P`. Each
fits 6 constants that the data determine.

The uni-uni reaction with a foreign inhibitor I has 7 starting mechanisms: the ordinary
seed with `EI`, and each of the two merged iso variants with I at `E`, at `Eprime` and at
both. All have every constant determined.

## Measured in a scratch copy

Counts of starting mechanisms, by `init_mechanisms` for the first five rows and
`candidate_mechanisms` for the rest. Rules 1 to 3 for the rows with I; rule 4 does not
touch a foreign inhibitor.

| Reaction | Today | Under the rules | `main`, no iso |
|:--|--:|--:|--:|
| uni-bi | 16 | 16 | 7 |
| bi-bi | 420 (181 iso) | 266 (27 iso) | 239 |
| bi-bi ping-pong | 571 (307 iso) | 339 (75 iso) | 264 |
| ter-ter with three shared sites | 136,544 | 70,297 | not measured |
| ter-ter | 554,113 | 269,917 | 251,107 |
| ping-pong, regulator R required, one or two subunits | 43,776 | 22,074 | 14,078 |
| ping-pong, regulators R and S required | 73,004 | 29,600 | not measured |
| bi-bi, inhibitor I required | not measured | 1,896 (273 iso) | not measured |
| ping-pong, inhibitor I required | 3,755 (2,207 iso) | 2,755 (857 iso) | 1,548 |

In samples of the bi-bi starting mechanisms with I under rules 1 to 3 (61 of 1,623
ordinary, 69 of 273 iso), none fits an undetermined constant, and every one passes
`_assert_emission_rules`.

## Approaches considered

Placing the inhibitor:

- **A. Split by conformation.** Keep "at least one substrate and one product" and emit,
  beside each placement, its `E` part and its `Eprime` part. Ordinary mechanisms
  unchanged; the move gains a rule that names conformations.
- **B. Mimic a substrate alone or a product alone (chosen).** One rule; the conformation
  follows from what the inhibitor competes with; it also gives ordinary mechanisms the
  inhibitor at `EA` alone. Cost: about 20% more ordinary starting mechanisms where an
  inhibitor is required (bi-bi 1,355 to 1,623, ping-pong 1,548 to 1,898), and the pinned
  counts of those sets change.

An inhibitor on both conformations:

- **Locked (chosen).** No step joins `EI` and `EprimeI`.
- **Isomerizing, as today.** `EprimeI <--> EI` with the iso step's constants. On the
  uni-uni reaction with S as its own inhibitor it gave a rate that stays hyperbolic in S
  at zero P.
- **Both.** Twice the children for a distinction the maintainer does not want.

## What the change touches

Source, all in `src/Enumeration/`:

- `starting_mechanisms.jl`: `_expand_substrate_product_dead_ends` (rule 1) and its
  docstring; the docstring of `init_mechanisms` where it describes iso seeds.
- `expansion_moves.jl`: `_inhibitor_competition_patterns` (rule 2), `_dead_end_graph`
  (rule 3), `_expand_add_dead_end_regulator` (rule 4) and their docstrings.

No public name, argument or export changes. The version stays 0.12.0: the iso mechanisms
are not released, and this is part of the same change, on the branch `iso-enumeration`.

Tests, under the Enumeration-engine rules of `.claude/CLAUDE.md` (mechanisms written in
the testset, exact children):

- About 40 places in `test/Enumeration/test_expansion_moves.jl` name
  `_expand_add_dead_end_regulator`; each exact child set gains the one-sided placements
  and loses copied iso and Theorell–Chance steps. This is the largest part of the work.
- The testsets of `test/Enumeration/test_starting_mechanisms.jl` that pin iso seeds,
  dead-end forms, the starting sets and their counts; the testset "seed_mechanisms: a
  uni-uni substrate inhibits its iso mechanisms" becomes the two mechanisms of rule 4.
- Every aggregate pin and sample over a population that holds iso mechanisms or a
  required inhibitor, in `test/Enumeration/`, `test/Derivation/` and
  `test/test_oracles.jl`.
- Testsets whose subject goes: "a kept ter-bi iso seed fits a constant the data cannot
  determine" (rule 1 removes its seed with `EprimeAP`), and
  "_expand_add_dead_end_regulator: inhibitor mirrors one half-reaction" and the
  `n_half > 0` assertion of "_expand_add_dead_end_regulator: inhibitor never runs the net
  reaction" (rule 3). Each is replaced by a testset that pins the behaviour under the
  rules: the seed is absent, and no child holds a copied chemistry step.

Guards. A count pin changes in the commit of the rule that changes it. The byte and time
bounds are re-measured by their existing formulas on Julia 1.11.9 and 1.13.4 and brought
to the maintainer for approval before they change:

- "the enumeration holds and allocates a bounded number of bytes": the counts 420 and
  181, the mean bytes an iso candidate holds (bound 3.5% above), the bytes the bi-bi
  starting set allocates (bound 25% above the larger).
- "init_mechanisms on ter-ter with shared sites within its budgets": the count 136,544,
  the time and the allocation bound.

Docs: `docs/src/identify/enumeration_engine.md` (iso dead-end forms, the inhibitor move
and its mirror steps, the counts), `docs/src/identify/combinatorics.md` (counts),
`docs/src/developer.md` where it describes the dead-end move, and any tutorial output that
changes.

`ROADMAP.md`: retire "A competitive inhibitor of an iso mechanism always binds both
conformations" and "An inhibitor bound at free `E` and free `Eprime` returns with the iso
step's constants"; update "No declared reaction is known to reach "no mechanism binds
every required regulator""; re-measure and then update or retire the entries on iso
phantoms ("Some iso mechanisms of the starting set fit a constant the data cannot
determine", the entry on
reactions with three substrates or products, "Iso mechanisms have more phantom children",
"The starting set lacks some rate equations of the iso ordered bi-bi seed"), the ter-ter
entry and the suite-time entry.

## Left to the builder

- How rule 1 reads which metabolites bind a conformation, and how rule 3 tells a binding
  step, with the existing predicates of `candidate_mechanism_type.jl` where they fit.
- The order of work, provided each commit leaves the suite green.
- Whether a rule changes any allosteric child set beyond what the tests pin; report it if
  so.
- After the change: the suite's time and peak memory against `main`, and a count of
  undetermined constants in samples of the new starting sets, the allosteric ones
  included.

## Open for the maintainer

1. Rule 4, as proposed above.
