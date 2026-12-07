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
about twice as large as they need be.

## Proposed change

A metabolite joins a dead-end complex on a conformation only if it binds that conformation
in the catalytic cycle. A competitive inhibitor mimics what it competes with: it competes
with at least one substrate or product, no longer with at least one of each, and binds
where those bind, so it lands on `E`, on `Eprime` or on both as they do. An ordinary
mechanism gains the inhibitor that binds one enzyme form alone. An enzyme form with an
inhibitor bound can bind and release other ligands, and does nothing else: no chemistry
and no change of conformation. A substrate or product that is its own inhibitor binds only
the forms that do not bind it productively.

## Why

The maintainer's reasoning, 2026-12-07:

- If S1 does not bind `Eprime`, a dead-end complex of `Eprime`, S1 and a product cannot
  exist either. A mechanism that needs S1 on `Eprime` gets it by declaring S1 a
  competitive inhibitor, as it gets competition of S1 with S2.
- The search does not allow `EprimeP <--> EP`, so it should not allow `EprimeI <--> EI`.
- `EAI + B <--> EIQ + P` would let I act as an activator; that waits until activators of
  the catalytic mechanism are added on purpose.
- An inhibitor may compete with a substrate alone or a product alone in ordinary
  mechanisms too, not only in iso ones. The maintainer first expected an inhibitor to
  compete with at least one of each and chose this after the counts under "Approaches
  considered": textbook iso mechanisms let S bind `E` alone and P bind `Eprime` alone,
  and a dead-end inhibitor that binds one enzyme form is the standard case of
  dead-end inhibition.
- A second molecule of S1 at a site that overlaps the sites of both S1 and S2 must stay
  possible, so a substrate's copy may compete with the substrate itself.
- Whatever a complex of substrates and products may do, an inhibitor's complex may do,
  and no more: an inhibitor must not be more permissive than a product at the same site.
  `EAI` must not react while `EAQ` is a dead end. A step copied onto inhibitor-bound
  forms starts with the constants of the step it copies and may get its own later, as a
  substrate's or a product's does.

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
  the data cannot tell from a productive complex,
  `src/Enumeration/candidate_mechanism_type.jl`) or to `_inhibitors_bind` (requires an
  inhibitor to bind in some allosteric conformation, `src/Enumeration/expansion_moves.jl`).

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

The principle: an inhibitor stands in for a metabolite it competes with, and its complex
does what that metabolite's dead-end complex does. Rule 2 already places it by this
principle: I sits on `EA` where Q, which it competes with, binds `EA` to give `EAQ`. A
dead-end complex of a substrate and a product only binds and releases
(`_expand_substrate_product_dead_ends` gives it no other step), so the inhibitor's
complex does the same. Proposed by the assistant on the maintainer's requirement above
and confirmed by him on 2026-12-07 against the alternatives under "Approaches
considered".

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

A consequence, not a rule of its own: no step between two of the inhibitor's complexes
takes up or gives off a metabolite the inhibitor competes with. A plain binding of such a
metabolite would end at a complex that holds it, and the placement leaves out every form
that holds a competed metabolite; the steps that take one up without a form holding it,
a fused binding and a Theorell–Chance step, are not plain bindings. So the enzyme never
turns over with the inhibitor bound. A child does not record what its inhibitor competes
with, so the tests assert the first fact, that every step between two complexes is a
plain binding, and the exact child sets show the second placement by placement.

The scratch copy that gave the counts below copied every step that takes up or gives off
exactly one metabolite, so it still copied a fused binding between two sites. The counts
of the rows with an inhibitor may therefore differ from the built rule's: they show the
size of the change and are not an acceptance check.

The bindings of one placement stay one kinetic group with one constant;
`_expand_split_kinetic_group` (gives the steps of a kinetic group constants of their own,
same file) can part the `E` and the `Eprime` binding afterwards.

### Rule 4: a reactant that is its own inhibitor binds where it does not bind productively

Proposed by the assistant and approved by the maintainer. For an inhibitor that is a
substrate or product M of the reaction, `_expand_add_dead_end_regulator` places the copy
at no form where M itself is free on a step of the candidate, as
`_forms_where_free(c, M, false)` reads it: the form a step takes M up from, and the form
a step gives M off to, since the step run backwards takes M up there. So on the
Theorell–Chance step `EA + B <--> EQ + P` a copy of P is not placed at `EQ`. A binding
into a substrate–product dead-end complex counts: in a mechanism with `EQ + A ⇌ EAQ` a
copy of A is not placed at `EQ`. The competition patterns are those of rule 2, and the
rule only removes forms from a pattern's placement: the copy may compete with M.

Reason: a copy of M on a form that also binds M makes a complex of the composition of
one the mechanism already holds, or of one that a fused step stands for (`ES` in
`E + S <--> EprimeP`, `EPQ` in `EA + B <--> EQ + P`). So it changes the coefficient of a
term of the rate equation and adds none. Three measurements:

- With rules 1 to 3 alone, the uni-uni reaction that declares S its own inhibitor gets
  five starting mechanisms, and one of them, `E + S ⇌ ESmod` beside the merged
  `E + S <--> EprimeP`, fits 5 constants of which the data determine 4.
  `_redundant_copy_groups` does not catch it, because the mechanism has no `ES` form to
  compare with. With rule 4 the reaction gets exactly two starting mechanisms, the two
  merged iso variants with `Eprime + S ⇌ EprimeSmod`, whose rate equation has the S² term
  of substrate inhibition and whose 5 constants the data determine. This is the
  maintainer's own statement of where such a complex comes from: S on the conformation
  that does not bind it.
- On the ordinary ordered bi-bi with a steady-state binding of A, today's move returns
  A's copy at `E` alone, and that child fits 7 constants of which the data determine 6.
- On the bi-bi reaction with A, or with P, as its own inhibitor, rule 4 leaves no
  sampled starting mechanism with an undetermined constant (the table below).

What rule 4 keeps: every placement that gives substrate inhibition. The second molecule
of M sits on a form that holds M (`EA + A ⇌ EAAmod`, A in the site of B, the A² term),
on a form that does not bind M (`EQ + A ⇌ EAmodQ` in a mechanism without `EAQ`;
`E_res_plusA_minusP + A` in a ping-pong mechanism) or on the conformation that does not
bind M
(`Eprime + S ⇌ EprimeSmod`). A copy that competes with M itself, the site that overlaps
the sites of S1 and S2, lands on the forms that hold neither and do not bind M: the
starting mechanism `E + A <--> EA`, `E + P <--> EP`, `EA + Q ⇌ EAQ`,
`EA + B <--> EP + Q` with `EP + A ⇌ EAmodP` alone is one of 72 of the bi-bi reaction that
exist only because of such a pattern, and all 72 fit constants the data determine.

What rule 4 gives up: the copy of M at a form that also binds M, a second, non-productive
orientation of a complex the mechanism has. Today's search keeps such a copy where
`_redundant_copy_groups` finds the data can tell it from the productive complex. About a
dozen testsets of `test/Enumeration/test_expansion_moves.jl` (roughly lines 2577 to
4340, for example "Mechanism — ordered bi-bi with A as its own inhibitor: three
placements") reach `_redundant_copy_groups` through such a placement, which the move no
longer makes. The function stays, since the split, tagging and relaxing moves call it.
Those testsets are rewritten so that each property they assert of
`_redundant_copy_groups` stays asserted, on a placement the move still makes or on a
candidate written by hand. Whether any placement the move still makes can be redundant
is for the builder to measure and report.

Measured on the bi-bi reaction with A, and with P, as its own inhibitor (scratch copy,
rank of the sensitivity matrix by `_testhelper_identifiable_rank`, `test/testhelpers.jl`):

| Rules | Starting mechanisms, ordinary + iso | Sampled | Fit an undetermined constant |
|:--|--:|--:|--:|
| today | 1,319 + 991 | 166 per reaction | 0 (A), 1 (P) |
| 1 to 3 | 1,568 + 256 | 169 per reaction | 5 (A), 1 (P) |
| 1 to 4 | 667 + 153 | 237 per reaction | 0 (A), 0 (P) |

On the ping-pong bi-bi with A as its own inhibitor the starting mechanisms go from
1,504 + 2,193 to 783 + 423. Rule 4 does not remove the undetermined constants there: 1 of
87 sampled ordinary mechanisms and 8 of 85 iso ones fit one, against 1 of 84 and 9 of 82
today. The all-rapid-equilibrium ping-pong parent used as an example below already fits 7
constants of which the data determine 6.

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

A as its own inhibitor (rule 4), the children of `_expand_add_dead_end_regulator` by the
forms that hold the copy:

| Parent | Today | Under the rules |
|:--|:--|:--|
| ordinary ordered bi-bi, all bindings at rapid equilibrium | `{E, EQ}`, `{EA, EQ}`, `{E, EA}` | `{EQ}`, `{EA}`, `{EA, EQ}` |
| the same with `E + A <--> EA` | those three and `{E}` | `{EQ}`, `{EA}`, `{EA, EQ}` |
| ping-pong bi-bi, `E + A ⇌ EA` to `EQ ⇌ E + Q` | `{E, E_res_plusA_minusP}`, `{E_res_plusA_minusP}` | `{E_res_plusA_minusP}` |
| merged iso ordered bi-bi (above) | `{E, EprimeQ}`, `{E, Eprime}`, `{EA, EprimeQ}`, `{EA, Eprime}` | `{EprimeQ}`, `{Eprime}`, `{EA}`, `{EA, EprimeQ}`, `{EA, Eprime}` |

Every child under the rules fits one constant more than its parent, and the data
determine as many more.

## Measured in a scratch copy

Counts of starting mechanisms, by `init_mechanisms` for the first five rows and
`candidate_mechanisms` for the rest. Rule 4 does not touch a foreign inhibitor.

| Reaction | Today | Under the rules | `main`, no iso |
|:--|--:|--:|--:|
| uni-bi | 16 | 16 | 7 |
| bi-bi | 420 (181 iso) | 266 (27 iso) | 239 |
| bi-bi ping-pong | 571 (307 iso) | 339 (75 iso) | 264 |
| ter-ter with three shared sites | 136,544 | 70,297 | not measured |
| ter-ter | 554,113 | 269,917 | 251,107 |
| ping-pong, regulator R required, one or two subunits | 43,776 | 22,074 | 14,078 |
| ping-pong, regulators R and S required | 73,004 | 29,600 | not measured |
| bi-bi, inhibitor I required | 2,352 (997 iso) | 1,896 (273 iso) | 1,355 |
| ping-pong, inhibitor I required | 3,755 (2,207 iso) | 2,755 (857 iso) | 1,548 |
| bi-bi, inhibitors I and J required | 28,072 (12,649 iso) | 25,506 (4,707 iso) | 15,423 |
| ter-bi, inhibitor I required | 123,273 (72,346 iso) | 81,025 (15,995 iso) | 50,927 |

For the four rows with an inhibitor the last column is today's count of ordinary
mechanisms, taken as `main`'s; no run on `main` confirmed it. In the row with I and J,
rules 1 and 3 without rule 2 leave 15,323 ordinary mechanisms, 100 fewer than today;
which of them rule 3 removes was not traced.

In samples of the bi-bi starting mechanisms with I under rules 1 to 3 (61 of 1,623
ordinary, 69 of 273 iso), none fits an undetermined constant, and every one passes
`_assert_emission_rules`. Of the ping-pong ones with I, 1 of 52 sampled ordinary
mechanisms and 6 of 51 iso ones fit an undetermined constant, against 0 of 52 and 4 of 51
today.

## Approaches considered

Placing the inhibitor. Starting mechanisms, ordinary + iso, each column with rules 1 and 3
(scratch copy):

| Reaction | Today | One of each | A | B (chosen) |
|:--|--:|--:|--:|--:|
| uni-uni + I | 1 + 2 | 1 + 2 | 1 + 6 | 1 + 6 |
| bi-bi + I | 1,355 + 997 | 1,355 + 147 | 1,355 + 273 | 1,623 + 273 |
| ping-pong bi-bi + I | 1,548 + 2,207 | 1,548 + 523 | 1,548 + 749 | 1,898 + 857 |
| bi-bi + I, J | 15,423 + 12,649 | 15,323 + 1,827 | 15,323 + 4,707 | 20,799 + 4,707 |
| ter-bi + I | 50,927 + 72,346 | 50,927 + 10,671 | 50,927 + 12,562 | 65,030 + 15,995 |

- **One of each, as today.** The inhibitor competes with at least one substrate and one
  product. On an iso mechanism it then always binds both conformations, which is the
  problem this design starts from.
- **A. One-sided on a one-sided conformation.** An inhibitor may compete with substrates
  alone or products alone only where every conformation it binds holds that kind alone.
  Ordinary mechanisms unchanged; the move gains a rule that names conformations. Measured
  in the column A.
- **B. Mimic a substrate alone or a product alone (chosen).** One rule; the conformation
  follows from what the inhibitor competes with; it also gives ordinary mechanisms the
  inhibitor that binds one enzyme form, as at `EA` alone. Cost: 20 to 36% more ordinary
  starting mechanisms where an inhibitor is required, and the pinned counts of those sets
  change. The maintainer chose it over A on 2026-12-07, with these counts in hand.

A reactant as its own inhibitor:

- **No fourth rule.** Rules 1 to 3 leave mechanisms that fit an undetermined constant (the
  table under rule 4).
- **Never where it binds (chosen).** Rule 4.
- **Never where it binds, and never competing with itself.** 595 + 153 starting
  mechanisms on the bi-bi reaction with A as its own inhibitor against 667 + 153, none of
  238 sampled with an undetermined constant. It forbids a second molecule of S1 at a site
  that overlaps S1's own, which the maintainer wants kept, and the 72 mechanisms it would
  drop all fit constants the data determine.

What an inhibitor's complexes do, measured on the ping-pong bi-bi with I (scratch copy,
rules 1, 2 and 4 in the last two rows; undetermined constants in samples of about 50
ordinary and 50 iso mechanisms):

| Version | Starting mechanisms, ordinary + iso | Undetermined, ordinary | Undetermined, iso |
|:--|--:|--:|--:|
| today | 1,548 + 2,207 | 0 of 52 | 4 of 51 |
| bindings only | 1,898 + 857 | 1 of 52 | 6 of 51 |
| all but conformation and competed steps | 1,922 + 873 | 0 of 51 | 3 of 52 |

- **As today.** Every step between two complexes is copied. The enzyme can then turn
  over with I bound across Theorell–Chance steps: on `E + A <--> E_res_plusA_minusP + P`,
  `E_res_plusA_minusP + B <--> E + Q` with I on both forms, both steps are copied, I has
  no effect, and the child fits 4 constants of which the data determine 3.
- **All but conformation and competed steps.** A complex does what the free form does,
  but changes no conformation and runs no step that takes up or gives off a metabolite
  the inhibitor competes with. It gives the inhibitor at one site of a two-site ping-pong
  enzyme, such as a biotin-dependent carboxylase, with the other site still turning over
  (`EBI_res_plusA_minusP <--> EIQ`), and it has the fewest undetermined constants in the
  samples. Rejected: `EAI` reacts where `EAQ`, the product Q at the same site, is a dead
  end, so I can raise the rate by displacing Q.
- **Bindings only (chosen).** Rule 3. An inhibitor at one site that leaves the other
  half-reaction alone is still enumerated as I on the forms of its own half-reaction (I
  competing with A alone binds `E` alone, and no form of the second half-reaction holds
  it). What is lost is I staying bound while the other site reacts, which differs in the
  rate equation by terms in I and a product together.
- **Both react.** Let a substrate–product complex run the chemistry of the site it
  leaves free (`EAQ` to a form of `E_res_plusA_minusP` that holds P and Q), and the
  inhibitor's complex with it. This is a ping-pong mechanism whose two sites act
  independently. It needs forms the search does not build (a product on the form that
  does not release it, a form that holds every product) and changes the ordinary
  ping-pong starting sets, so it is a change of its own, recorded in `ROADMAP.md`.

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
- The own-inhibitor testsets of `test/Enumeration/test_expansion_moves.jl` named under
  rule 4.
- Every aggregate pin and sample over a population that holds iso mechanisms or a
  required inhibitor, in `test/Enumeration/`, `test/Derivation/` and
  `test/test_oracles.jl`.
- Testsets whose subject goes: "a kept ter-bi iso seed fits a constant the data cannot
  determine" (rule 1 removes its seed with `EprimeAP`), and
  "_expand_add_dead_end_regulator: inhibitor mirrors one half-reaction" (rule 3). Each is
  replaced by a testset that pins the behaviour under the rules: the seed is absent, and
  no child holds a copied chemistry step.
- "_expand_add_dead_end_regulator: inhibitor never runs the net reaction" asserts that
  some substrate has no binding among the inhibitor's complexes, which rested on
  competition with at least one substrate. Under rule 2 an inhibitor that competes with
  products alone lets every substrate bind beside it, and under rule 3 its complexes run
  no chemistry at all. The testset's assertion becomes rule 3's: every step between two
  forms that hold the inhibitor is a plain binding. Its `n_half > 0` assertion goes. The
  same sentence of the move's docstring and of `docs/src/identify/enumeration_engine.md`
  ("the inhibitor-bound branch can never complete the net reaction") is rewritten to
  match.
- Parents written by hand for other moves that hold a form or step the enumerator no
  longer builds, such as `EprimeAQ` in "_expand_split_kinetic_group divides a group by
  conformation", are rewritten on a mechanism it does build, an inhibitor's group on `E`
  and `Eprime` for that one, with each assertion kept. The assistant's call, in the
  spirit of the rule of `.claude/CLAUDE.md` to write a test's mechanism the enumerator's
  way.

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

`ROADMAP.md`, where the idea "Ping-pong mechanisms whose two sites act independently"
("Both react" above) is already recorded: retire "A competitive inhibitor of an iso
mechanism always binds both conformations" and "An inhibitor bound at free `E` and free
`Eprime` returns with the iso step's constants"; update "No declared reaction is known to
reach "no mechanism binds every required regulator""; re-measure and then update or retire
the entries on iso phantoms ("Some iso mechanisms of the starting set fit a constant the
data cannot determine", the entry on reactions with three substrates or products, "Iso
mechanisms have more phantom children", "The starting set lacks some rate equations of the
iso ordered bi-bi seed"), the ter-ter entry and the suite-time entry.

## Left to the builder

- How rule 1 reads which metabolites bind a conformation, and how rule 3 tells a binding
  step, with the existing predicates of `candidate_mechanism_type.jl` where they fit.
- The order of work, provided each commit leaves the suite green.
- Whether a rule changes any allosteric child set beyond what the tests pin; report it if
  so.
- After the change: the suite's time and peak memory against `main`, and a count of
  undetermined constants in samples of the new starting sets, the allosteric ones
  included.
