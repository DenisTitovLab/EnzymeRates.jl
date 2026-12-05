# Enumerate Cleland iso mechanisms: design

Date: 2026-11-24, revised 2026-12-05 for 0.11.1. Status: approved by the maintainer on
2026-12-05; plan in `docs/superpowers/plans/2026-12-05-iso-enumeration.md`.

## The problem

In an iso mechanism the chemistry leaves the enzyme in a second conformation, which
returns to the first only through a slow step of its own. Cleland and Segel tabulate these
mechanisms because their rate equations hold concentration terms that no one-conformation
mechanism has. The package derives the rate equation of an iso mechanism that a user
writes, but its search builds none, so it can never select one.

## The proposed change

For each order of binding and release that the search starts from, it also starts from
versions in which the products leave from a second conformation and, once the last of
them has left, one more step returns the enzyme to the first. A ping-pong gets a version
for each half-reaction and for each set of them. These versions go through the same
construction as today's starting mechanisms, dead-end complexes and merged complexes
included, and the search expands them as it expands any mechanism. It leaves out the
versions with ordered binding, no dead-end complex and every binding at rapid
equilibrium, which always fit a constant the data cannot determine, and the one starting
mechanism that repeats a rate equation the search already has.

## Terms

- **Ordinary mechanism:** one with a single conformation, as every mechanism the search
  builds today.
- **Iso step:** the step that returns the enzyme to its first conformation, `Eprime <--> E`
  in `docs/src/deriving/iso.md`. The second conformation is written `Eprime`.
- **Chemistry step:** a chemistry isomerization, the step that turns bound substrates
  into bound products (`EAB <--> EPQ`). A sequential mechanism has one and a ping-pong
  one per half-reaction.
- **Iso version** of a topology: the topology with the product side of one or more of its
  chemistry steps moved onto `Eprime` and an iso step added for each ("An iso version of
  a topology" below).
- **Seed, variant:** the two kinds of mechanism `init_mechanisms`
  (`src/Enumeration/starting_mechanisms.jl`) builds, as in
  `docs/src/identify/enumeration_engine.md`. A seed has every binding at rapid
  equilibrium and its central complexes unmerged. A variant has merged central complexes,
  or a Theorell–Chance step, and the fewest steady-state steps that give a valid rate
  equation.
- **Degenerate:** a mechanism whose rate ignores a substrate or never saturates, the test
  of `_degenerate` (`src/Enumeration/candidate_mechanism_type.jl`). Every ping-pong seed
  is one.
- **Replacement:** one of the flip children that stand in for a degenerate seed in the
  starting set, as `docs/src/identify/enumeration_engine.md` puts it. It has one more
  kinetic group at steady state than the seed and is not degenerate.
- **Unregulated starting set:** what `candidate_mechanisms(reaction)` returns when the
  reaction requires no regulator, as on the same docs page: the seeds, the variants and
  the replacements.
- **Dead-end complex:** a "dead-end form" on that page, an enzyme form off the catalytic
  cycle such as `EAP`.
- **Rank:** the number of constants the data determine, computed by
  `_testhelper_identifiable_rank` (`test/testhelpers.jl`) from the rate equation's
  sensitivities at random points.
- **Phantom:** a mechanism with more fitted constants than its rank, as in `ROADMAP.md`.
- **Test reaction:** `A[CX] + B[N] → P[C] + Q[NX]`, `bi_bi_pp_rxn` in
  `test/testhelpers.jl`, the bi-bi reaction the test suite uses for counts. Its atoms
  allow a ping-pong. `bi_bi_rxn`, `A[C] + B[N] → P[C] + Q[N]`, allows none.
- **Hyperbolic:** a rate equation with no metabolite at a power above one, the test of
  `_hyperbolic_catalysis` (`src/Enumeration/candidate_mechanism_type.jl`).

## What an iso mechanism adds

Denominator terms, read from the package's rate equations. The ordered, random and ter-ter
rows have every binding at rapid equilibrium; the Theorell–Chance and ping-pong rows have
every step at steady state, as Segel draws them. The added terms of the ordered,
Theorell–Chance and ping-pong rows are those of Segel's Table IX-5.

| Mechanism | Ordinary denominator | Iso adds |
|:--|:--|:--|
| Ordered bi-bi | `1, A, Q, A·B, P·Q` | `A·B·Q, A·P·Q, A·B·P·Q` |
| Theorell–Chance | not recorded | `A·P·Q, A·B·Q` |
| Random bi-bi | `1, A, B, P, Q, A·B, P·Q` | `A·B·P, A·B·Q, A·P·Q, B·P·Q, A·B·P·Q` |
| Ordered with dead end `EAP` | the ordered terms and `A·P` | the three iso terms and `A·P²·Q` |
| Ping-pong, iso step after the second half | `A, B, P, Q, A·B, A·P, B·Q, P·Q` | `A·Q, A·B·Q, A·P·Q` |
| Ping-pong, iso step after the first half | as above | `B·P, A·B·P, B·P·Q` |
| Ping-pong, both iso steps | as above | all six |
| Ordered ter-ter | `1, A, R, A·B, Q·R, A·B·D, P·Q·R` | `A·B·D·R, A·P·Q·R, A·B·D·Q·R, A·B·P·Q·R, A·B·D·P·Q·R` |

Segel calls the three ping-pong rows Iso Tetra Uni (E isomerizes), Uni Uni Iso Uni Uni
(F isomerizes) and Di-Iso. An iso step after the second half-reaction is at free `E`; one
after the first is at the covalent form. Where a dead-end complex binds a metabolite in one
conformation and the catalytic cycle binds it in the other, the rate equation carries that
metabolite squared, because the two conformations are not at equilibrium.

## Goals

- `candidate_mechanisms(reaction)` also returns iso mechanisms, for every reaction: for
  each catalytic topology and each non-empty set of its chemistry steps, the version with
  one iso step per chemistry step of the set. The iso step does not follow the chemistry
  step directly. It sits at the bare enzyme form that is left when the products of that
  chemistry step have gone: free `E`, or the covalent form `F` after a ping-pong's first
  half-reaction. A sequential mechanism has one chemistry step and so one version. A
  bi-bi ping-pong has two and so three versions (iso step at `F`, at `E`, at both). A
  ping-pong of three half-reactions has seven.
- Phantoms among the iso mechanisms of the unregulated starting set are confined to two
  places, each pinned by a test.
  - No seed or variant with one iso step is a phantom. A test checks this for uni-uni,
    `bi_bi_rxn` and the test reaction; a probe found none on ter-ter either.
  - Some variants with several iso steps are phantoms, and they stay. The maintainer
    decided on 2026-12-04 to keep them for the day a rate equation can be fitted by its
    coefficients.
  - Some replacements of degenerate seeds are phantoms, as today: all 5 phantoms among
    today's 278 unregulated starting mechanisms of the test reaction are replacements of
    ping-pong seeds.
- A degenerate iso seed is replaced by its children with one more steady-state step, as a
  degenerate ordinary seed is today. The maintainer decided this on 2026-12-04: the two
  cases are alike and are treated alike. The one exception is a seed the design leaves
  out for another reason ("Which iso mechanisms are left out").
- The seven expansion moves expand an iso candidate as they expand any other, with no
  change to a move.
- No public name, argument or exported function changes.

## Non-goals

- Kinetic cooperativity of a monomer (mnemonic and slow-transition mechanisms, where both
  conformations bind substrate). It stays parked.
- The Known issue "An allosteric ping-pong whose covalent forms empty only by binding B
  cannot stop both half-reactions". Its fix needs the two allosteric conformations to
  interconvert at the covalent form, a change to the allosteric derivation.
- Fitting fewer constants than a mechanism has. It would fit the phantoms this design
  keeps without their undetermined constants, and would let the seeds it leaves out
  return. The maintainer asked for it as its own project (`ROADMAP.md`, "Fit a law in its
  identifiable coefficient form").
- Removing phantoms from the variants with several iso steps, from the replacements of
  degenerate seeds, from the children of iso mechanisms, or from the starting set once
  regulators are required. The maintainer decided on 2026-12-04 to keep phantom children;
  `ROADMAP.md` already holds that one must not be filtered, since it can lead to rate
  equations its parent lacks. The numbers are under "What the probes established".

## Anti-goals

- A numeric rank computation in `src/`. The rank is a test-time tool only.
- An option to switch iso mechanisms off, or a limit on which reactions get them.
- A limit on the allosteric states of an iso step. The maintainer decided on 2026-12-04
  that it is tagged like any kinetic group.
- Any change to the ordinary candidates: the starting set holds every candidate it holds
  today.

## What the probes established

All from throwaway probes on 0.11.1 that built the iso mechanisms with the enumerator's
own functions. The probes search a seed's variants with a loop of their own; run on
today's topologies, with the lumping-twin rule of the docs page applied, that loop
returns exactly `init_mechanisms`' 239 candidates for `bi_bi_rxn` and 264 for the test
reaction. No iso variant of either reaction is a lumping twin. Unless a reaction is
named, the counts are for the test reaction.

**Why some iso mechanisms are phantoms.** An iso mechanism can carry the dwell-time gauge
that `ROADMAP.md` names: a change of constants that lengthens the enzyme's stay among the
`E` forms, shortens its stay among the `Eprime` forms and leaves the rate equation
unchanged. It exists when the binding constants on each side can absorb the change. A
binding constant shared by two steps often cannot, so random order on a side, or a
dead-end complex, usually removes it.

**The starting mechanisms.** A seed is a topology with a set of dead-end complexes, every
binding at rapid equilibrium, and its first chemistry step and its iso step at steady
state. With one iso step per mechanism:

| | Seeds | Merged variants | Theorell–Chance variants |
|:--|--:|--:|--:|
| Built | 69 | 166 | 36 |
| Left out: every kinetic group holds one step | 6 | | |
| Degenerate, replaced by their children | 12 | | |
| Kept as built | 51 | 166 | 36 |
| Phantoms among those kept | 0 | 0 | 0 |

- A kinetic group is the set of steps that share one constant. In a seed, the steps
  that bind one metabolite share a group: with random order `A` binds `E` and `EB`, and
  with the dead-end complex `EAP` it binds `E` and `EP`, two steps in one group either
  way. In an ordered mechanism without a dead-end complex each metabolite binds once, so
  every kinetic group holds one step. The 6 such seeds are the four ordered bi-bi seeds
  (two orders of binding, two of release) and the two ping-pong seeds (iso step at `F`,
  or at `E`). Each is a phantom, by one constant or two. So is each of the 26 mechanisms
  reached from them by `_expand_re_to_ss` (changes a kinetic group from rapid equilibrium
  to steady state, `src/Enumeration/expansion_moves.jl`), applied until nothing new
  appears.
- The 12 degenerate seeds are the ping-pong seeds with a dead-end complex. Their 36
  replacements fit 9 constants,
  and 8 are phantoms. Today's 7 degenerate ping-pong seeds have 21 replacements, of which
  5 are phantoms (the Known issue "A rapid-equilibrium isomerization of a covalent
  intermediate can be unidentifiable").
- For uni-uni the one seed is a phantom and is left out; two merged variants are kept, at
  rank; the Theorell–Chance variant is the duplicate described next.

**What the replacements and the left-out seeds add.** A probe read each mechanism's
denominator terms and compared them with those of the kept seeds and variants (it could
not read the terms of 166 of the 546 kept ones).

| Mechanisms | No kept one has its terms | A kept one has its terms; the kept one has fewer determined constants | A kept one has its terms and at least as many determined constants | Not read |
|:--|--:|--:|--:|--:|
| Today's 21 replacements | 8 | 9 | 0 | 4 |
| 36 replacements, one iso step | 18 | 14 | 0 | 4 |
| 18 replacements, both iso steps | 10 | 8 | 0 | 0 |
| 6 children of the two ping-pong seeds left out | 0 | 0 | 6 | 0 |
| 3 children of the left-out seed with both iso steps | 0 | 0 | 3 | 0 |
| 4 ordered seeds left out | 0 | 0 | 4 | 0 |

So a replacement gives the search something no kept mechanism gives, and the children of
a left-out ping-pong seed give it nothing in terms or in determined constants. On this
the maintainer decided on 2026-12-05 to leave those seeds out, and the replacement of
degenerate seeds with a dead-end complex stands. Equal terms and equal rank do not show
that every rate equation is covered: the two kept variants of an ordered seed miss some
of its rate equations, as below.

**One duplicate.** The uni-uni Theorell–Chance variant, `E + S <--> Eprime + P` with
`Eprime <--> E`, has the ordinary uni-uni seed's denominator terms and its three fitted
constants: it is the same rate equation. No other iso starting mechanism has the
denominator terms of an ordinary one, among the 199 of 253 whose terms the probe could
read. `Derivation.rate_equation_dedup_key` gives the uni-uni pair different keys.

**Both iso steps on a ping-pong.** With a dead-end complex: 24 merged and 4
Theorell–Chance variants, of 9 and 8 fitted constants, none a phantom, none hyperbolic.
The 6 seeds with a dead-end complex are degenerate; their 18 replacements fit 11
constants, and 12 are phantoms. Without a dead-end complex: 4 merged and 4
Theorell–Chance variants, of 9 and 8 fitted constants, each a phantom by one constant,
all hyperbolic. `_expand_re_to_ss` reaches 7 more mechanisms from them, Segel's Di-Iso
scheme with every step at steady state among them (11 fitted constants, rank 8); each is
a phantom. These 8 variants are the only way a ping-pong with both iso steps and no
dead-end complex enters the search: no move adds an iso step. No other kept seed or
variant has the denominator terms of any of them, among those whose terms the probe
could read. The seed without a
dead-end complex has one step in every kinetic group and is left out as above.

**Several iso steps beyond bi-bi.** A reaction that allows three half-reactions,
`A[XGH] + B[Y] + C[Z] → P[X] + Q[YG] + R[ZH]`, has 234 topologies: 169 with one chemistry
step, 63 with two and 2 with three. On one topology with three, over all its 265 sets of
dead-end complexes:

| Iso steps | Variants | Phantoms without a dead-end complex | Phantoms with a dead-end complex |
|:--|--:|--:|--:|
| One, at any of the three places (5 sets sampled) | 52 to 56 | 0 of 20 | 0 of 32 to 36 |
| Two, at any two | 2,312 each | 20 of 20, by one constant | 12 of 2,292 |
| Three | 2,312 | 20 of 20, by two constants | 36 of 2,292 |

The first row sampled 5 of the 265 sets; the others used all of them.

On six sampled topologies with two chemistry steps (a sequential part and a ping-pong
part), with up to 12 sets of dead-end complexes each, the variants with both iso steps and
no dead-end complex are phantoms on three and at rank on the other three; with a dead-end
complex 10 of about 330 are phantoms, all on one topology. In a second sample of three
such topologies, one has 26 phantoms among its 134 variants with and without a dead-end
complex. So "a variant with several iso steps is at rank exactly when it has a dead-end
complex" holds for bi-bi only. Two graph rules were tried against these ranks: the number
of parts the forms fall into once the iso steps are removed, with and without counting two
parts as joined when a kinetic group has a step in each. Neither predicts the phantoms.
The design therefore leaves out no mechanism for holding several iso steps.

**One iso step on ter-ter.** For the reaction of three half-reactions above, all 234
topologies without dead-end complexes: the 98 seeds with one step per kinetic group are
all phantoms; of the other 203 seeds, 133 are at rank and 70 are degenerate; all 1,365
variants whose rate equation is under the 5,000-term cap are at rank (26 are over it).
With dead-end complexes, on 14 sampled topologies and up to 12 sets each, no seed or
variant is a phantom among the about 870 whose rank was read. The suite does not repeat
these ter-ter checks.

**Quad-quad.** A reaction of four substrates and four products needs no special
treatment. The enumerator allows no isomerization that converts four substrates, so each
of the 5,268 topologies of `A[C] + B[N] + D[X] + F[Y] → P[C] + Q[N] + R[X] + S[Y]` is a
ping-pong: 4,836 with two chemistry steps and 432 with three, which gives 17,532 iso
versions. The probe built the iso versions of one topology of each kind without dead-end
complexes: the variants with one iso step are at rank, those with two are phantoms by one
constant and those with three by two, as on bi-bi and ter-ter. A quad-quad starting set
is out of reach today, though, before any iso version: one topology has about 30,000 sets
of dead-end complexes, where a ter-ter topology has 265.

**What leaving out the ordered seeds costs.** The ordered bi-bi iso seed without a
dead-end complex is the mechanism of the appendix: four bindings at rapid equilibrium,
chemistry (`k1` forward, `km1` reverse) and the iso step (`k2` for `Eprime → E`, `km2`
back) at steady state. It fits 7 constants and the data determine 6. In its place the set
holds its two merged variants, of 6 constants each and at rank: one with the last
substrate's binding at steady state, one with the first product's release.

The two variants do not give every rate equation the seed gives. In the seed's rate
equation, with the constant term set to 1, they reach the cases where the `A·B·Q`
coefficient is at least the `A·B` coefficient times the `Q` coefficient, or the `A·P·Q`
coefficient at least the `A` coefficient times the `P·Q` coefficient. By the appendix's
formula the first holds exactly when `k1 ≥ km2` and the second when `km1 ≥ k2`. What they
miss is the seed with `k1 < km2` and `km1 < k2`: an iso step faster than the chemistry in
both directions, which makes the three iso terms small without removing them. A third to
a half of randomly drawn rate equations of the seed are of that kind, by the spread of
the constants drawn.

The search still reaches those rate equations, one expansion later. The child of either
variant by `_expand_re_to_ss` with both steps of the merged complex at steady state is
the seed's lumping twin: it fits 7 constants, the data determine 6, and in 150 random
draws it gave the missed kind 56 times where the seed gave it 67 times and the two
variants never. So leaving the seed out removes its rate equations from the first batch
and not from the search, and the mechanism that brings them back carries one
undetermined constant, as the seed would. The maintainer accepted leaving the seed out
on 2026-11-24.

**Children by `_expand_re_to_ss`.** Of the mechanisms with one iso step:

| Parents | Children | Phantoms |
|:--|--:|--:|
| 51 seeds | 196 | 28 |
| 166 merged variants | 324 | 24 |
| 36 Theorell–Chance variants | 48 | 4 |
| 36 replacements of degenerate seeds | 96 | 30 |
| Today's 278 ordinary starting mechanisms | 482 | 16 |

Two rules on the graph were tried against these phantoms. Dropping a child in which some
merged complex has exactly two steps, both at steady state (a lumping twin, which the
paragraph above shows the search needs), removes the 28 phantom
children of the variants and 12 children that are not phantoms. Dropping a child with a
steady-state binding beside a steady-state chemistry step removes the 28 phantom children
of the seeds and 108 that are not. Neither is adopted.

**Allosteric children.** `_expand_to_allosteric` (makes a plain mechanism allosteric,
`src/Enumeration/expansion_moves.jl`) ran on three iso starting mechanisms and on their
ordinary versions, at one and two subunits with one declared regulator. The move emits a
child for every set of kinetic groups it can tag `:OnlyA`, and
`candidate_mechanisms(reaction, parent)` then drops those that `_enumerator_returns`
refuses (the package's validity check rejects the child's rate equation, a conformation
keeps a form that only bindings it excludes enter, or the child is not hyperbolic where
it must be, `candidate_mechanism_type.jl`). That step is today's: it
drops 8 of the 36 children of the ordinary ordered parent and 14 of the 76 of the same
parent with an iso step.

| Parent (fitted constants) | Emitted | Returned | Phantoms, two subunits | Phantoms, one subunit |
|:--|--:|--:|--:|--:|
| Ordered bi-bi, merged (5) | 36 | 28 | 0 of 14 | 6 of 14 |
| The same with an iso step (6) | 76 | 62 | 1 of 31 | 20 of 31 |
| Random bi-bi seed (5) | 70 | 58 | 1 of 29 | 16 of 29 |
| The same with an iso step (7) | 142 | 124 | 0 of 62 | 23 of 62 |
| Ping-pong, merged (5) | 44 | 22 | 1 of 11 | 5 of 11 |
| The same with an iso step (7) | 92 | 72 | 0 of 36 | 14 of 36 |

An iso parent has one more kinetic group, so about twice the children. At one subunit
many children are phantoms for ordinary and iso parents alike, the Known issues on `L`;
of the 53 returned children of the three iso parents that tag the iso step `:OnlyA` and
have no regulatory site, 40 are. The ordered iso seed that is left out gives 36 phantoms
among its 56 returned children without a regulatory site at two subunits.

**Hyperbolic.** Of the 210 seeds and variants with one iso step and a dead-end complex, 2
are hyperbolic; of the 43 without, 37 are. Of the 36 replacements, 4 are. With both iso
steps the 8 variants without a dead-end complex are, and none with one is.

**Ter-ter gets iso versions too.** The maintainer asked whether ordinary ter-ter
mechanisms already give the iso terms, which would spare building ter-ter iso versions.
That was not measured on ter-ter. On bi-bi no iso starting mechanism has the denominator
terms of an ordinary one, apart from the uni-uni duplicate. For the ordered ter-ter
without a dead-end complex there is an argument: each iso term multiplies the first
substrate by the last product, and in the ordinary ordered mechanism both bind only free
`E`. Iso versions are therefore built for ter-ter as for every reaction. The suite's
ter-ter reaction (`ter_ter_rxn`, `test/Enumeration/test_starting_mechanisms.jl`) has 223
topologies, 54 of them with two chemistry steps and none with three, so 277 versions
with one iso step and 54 with two.

## Approaches

1. **Build the iso versions with the topologies (chosen).** The dead-end, grouping, merge
   and variant-search code then runs on them as on any topology. The dead-end code already
   keys on the conformation label, so a dead-end complex stays inside one conformation and
   no equilibrium path joins `E` to `Eprime`.
2. **Relabel each finished merged or Theorell–Chance variant.** Less code changes, but it
   misses the iso seeds, and a dead-end complex such as `EAQ`, which binds to both `EA`
   and `EQ`, would join the two conformations at equilibrium unless a special case splits
   it.
3. **An eighth move, "add an iso step".** The search would try iso only on promising
   parents. But the cheapest ordered iso mechanisms (6 fitted constants) have no valid
   ordinary parent, since without the iso step they have no maximal rate, so the move
   would have to rewrite its parent, which no move does.

The maintainer chose approach 1.

## Design

Every change is in `src/Enumeration/starting_mechanisms.jl`.

### An iso version of a topology

`_catalytic_topologies` builds each catalytic topology of a reaction: its forms and steps,
without dead-end complexes, the first chemistry isomerization at steady state and every
other step at rapid equilibrium. For a topology and one of its chemistry isomerizations,
the iso version moves that isomerization's product side onto `Eprime` and adds an iso
step at the bare form the products leave behind:

- The product side is the isomerization's product-bound form and every form reached from
  it by releasing products, down to the bare form `T` that holds no reactant (free `E`, or
  the covalent form of a ping-pong's first half).
- Each such form but `T` becomes the form with the same contents and the label `Eprime`.
  The last releases lead to a new bare form, `T` with the label `Eprime`.
- The iso step joins that form to `T`. It is at steady state and alone in its kinetic
  group.

Ordered bi-bi:

```
E + A ⇌ EA
EA + B ⇌ EAB
EAB <--> EprimePQ
EprimePQ ⇌ EprimeQ + P
EprimeQ ⇌ Eprime + Q
Eprime <--> E
```

Bi-bi ping-pong with the iso step after the first half:

```
E + A ⇌ EA
EA <--> EprimeP_res_plusA_minusP
EprimeP_res_plusA_minusP ⇌ Eprime_res_plusA_minusP + P
Eprime_res_plusA_minusP <--> E_res_plusA_minusP
E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
EB_res_plusA_minusP ⇌ EQ
EQ ⇌ E + Q
```

A version with several iso steps repeats this for each chemistry isomerization of a set.
Every second conformation carries the one label `Eprime`; forms of different halves
differ in their contents, so no two forms share a name.
A topology with `n` chemistry isomerizations has one version per non-empty set of them,
`2ⁿ − 1` in all: 1 for a sequential mechanism, 3 for a bi-bi ping-pong, 7 for a ping-pong
of three half-reactions. The enumerator builds at most three chemistry steps for a
ter-ter reaction, and only 2 of the 234 topologies of the probed one have three, so the
count stays small.

### Where they enter

`_catalytic_topologies` stays as it is. A function beside it, `_iso_versions`, returns
the iso versions of its topologies: in the order of their topologies and, for one
topology, by the number of iso steps and then by the order of its chemistry steps.
`init_mechanisms` builds its seeds from today's topologies followed by the iso versions.
`_expand_substrate_product_dead_ends` (adds each set of dead-end complexes to a topology)
and `_seed_groups` (puts a seed's steps in kinetic groups) then treat an iso version as a
topology. The probes ran the dead-end function on iso topologies unchanged, and it built
each dead-end complex in the conformation of the form it extends. Its docstring states a
precondition, that every isomerization joins a substrate-only form to a product-only form,
which an iso step breaks; the docstring is reworded.

`init_mechanisms` (the seeds and their variants) keeps its shape: every seed, then every
seed's variants. So its output is today's seeds, the iso seeds, today's variants, the iso
variants. Taking the iso candidates out of it leaves today's output in today's order.
`_seed_variants` (finds a seed's variants, same file) skips a merged variant that is its
seed's lumping twin, since the seed gives the same rate equations. That rule is
unchanged. No iso variant of the two bi-bi reactions is a lumping twin, so the rule
drops nothing there, even where the seed itself is left out.

Since 0.11.1 both `candidate_mechanisms(reaction)` and `seed_mechanisms` (the starting
mechanisms when a regulator is required) start from `init_mechanisms` through `_base_tier`
(replaces each degenerate seed by its children by `_expand_re_to_ss`), so iso mechanisms
reach both with no further code.

### Telling the iso step from chemistry

Today a step that takes up and gives off nothing is a chemistry isomerization (`_is_iso`,
`src/Enumeration/candidate_mechanism_type.jl`). An iso step is such a step too. The
enumerator tells them apart by the forms: an iso step joins two forms whose records
(`_FormRecord`, the enumerator's note of a form's label and contents, same file) differ
only in the label. Three places use the distinction:

- **The seed's flags.** A seed has its first chemistry isomerization and its iso steps at
  steady state and every other step at rapid equilibrium.
- **The merge.** `_seed_bases` (builds the merged and Theorell–Chance bases of a seed)
  merges chemistry isomerizations only. A base keeps its iso step, at steady state.
- **The variant screen.** `_seed_candidate_screen` (the cheap tests of the set of steps
  a variant puts at steady state) must accept a base that holds an iso step. It errors
  today on any isomerization.

Comments in this file say "iso step" for any isomerization; they are reworded to
"isomerization".

An iso step is at steady state, alone in its group and carries flux. No move returns such
a step to rapid equilibrium: the only one that returns any is
`_expand_split_kinetic_group` (gives the steps of one kinetic group constants of their
own, `src/Enumeration/expansion_moves.jl`), for a part of a group that carries no flux. At
rapid equilibrium an iso step would give the ordinary rate equation with a spare constant.

### Which iso mechanisms are left out

`init_mechanisms` leaves out two kinds, each by reading the graph and the kinetic
groups:

1. An iso seed in which every kinetic group holds one step: an ordered mechanism, or a
   ping-pong of ordered halves, without a dead-end complex, with any number of iso steps.
   A seed has its central complexes unmerged (`EA <--> EprimeP_res_plusA_minusP` is a
   step of its own), so this leaves out no scheme with merged central complexes, as
   Cleland and Segel draw them. Its variants stay. On bi-bi, and on ter-ter where it was
   measured, every such seed is a phantom and every other seed with one iso step is at
   rank or degenerate. The rule comes before the test for a degenerate seed. A ping-pong
   seed of this kind is degenerate too, and is left out and not replaced: each mechanism
   `_expand_re_to_ss` reaches from it is a phantom by two constants or more, and a kept
   mechanism has the terms of each of its children with as many determined constants.
   The maintainer confirmed this on 2026-12-05.
2. A variant in which another step joins the two forms its iso step joins: the uni-uni
   Theorell–Chance variant.

Every other iso seed is treated as an ordinary seed is. `_base_tier` replaces a degenerate
one by its children by `_expand_re_to_ss` that are not degenerate, and it needs no change.
No mechanism is left out for holding several iso steps: the variants with both iso steps
and no dead-end complex are phantoms on bi-bi and are kept.

The two decisions follow one principle. A phantom is left out of the starting set where
the search reaches its rate equations without it, and kept where nothing else brings
its terms into the search.

### The moves

No move changes.

- `_expand_split_kinetic_group` divides a group by binding context and already divides it
  by conformation; an iso candidate is the first the engine builds that reaches that code.
- `_expand_to_allosteric` tags the iso step's kinetic group `:OnlyA` or `:EqualAI` like any
  other, and `_expand_change_allo_state` (tags groups `:NonequalAI`, same file) can tag it
  so. `_chemistry_groups` (marks the groups whose `:OnlyA` sets are also emitted with a
  regulator, same file) counts every step but a plain binding, so it treats the iso step
  as it treats a chemistry step. The maintainer agreed to both on 2026-12-04.
- Above one catalytic subunit `_expand_to_allosteric` gives no child to a parent that is
  not hyperbolic. That covers nearly every iso mechanism with a dead-end complex.

### Names

`_check_decodable_names` (refuses a reaction whose metabolite names let one form name be
read two ways, `src/Enumeration/starting_mechanisms.jl`) checks the reactant names and
the modifier-copy labels. With a second label, `Eprime` could spell both the free second
conformation and `E` holding a metabolite named `prime`, and `EprimeA` both `Eprime`
holding `A` and `E` holding `primeA`. So `prime` joins the words the function checks. It
then refuses every reaction whose names can spell a string two ways with `prime` among
them, and its error names `prime` as the label of the second conformation.

## Tests

Following the rules in `CLAUDE.md`. Each mechanism is written out with
`@enzyme_mechanism` unless the bullet says it is an aggregate check.

- **Derivation** (`test/Derivation/test_rate_equation_derivation.jl`).
  - The iso ordered bi-bi with every binding at rapid equilibrium, compared with the
    hand-derived rate equation of the appendix at random points.
  - An iso ordered bi-bi with a dead-end complex, compared with the mass-action steady
    state (`_testhelper_reference_qssa`, same file), with an assertion that the rate
    equation is of degree 2 in the dead-end metabolite.
  - Segel's iso ordered bi-bi, iso Theorell–Chance and three iso ping-pong schemes, every
    step at steady state. Each is compared with the mass-action steady state, and its
    denominator terms equal the ordinary scheme's plus the terms Table IX-5 lists.
  - A ping-pong of three half-reactions with an iso step after each, compared with the
    mass-action steady state.
  - An allosteric iso ordered bi-bi with the iso step's kinetic group tagged `:OnlyA`,
    and one with it tagged `:NonequalAI`, at one and two subunits, each compared with a
    reference built as the file's allosteric testsets build theirs.
- **Starting set** (`test/Enumeration/test_starting_mechanisms.jl`).
  - Exact sets, each written out:
    - the three iso versions `_iso_versions` gives the bi-bi ping-pong topology, and the
      one it gives an ordered bi-bi topology;
    - the dead-end forms `_expand_substrate_product_dead_ends` adds to the iso ordered
      bi-bi topology, each on the conformation of the form it extends;
    - the variants `_seed_variants` gives an iso ordered bi-bi seed with a dead-end
      complex;
    - what `_base_tier` returns for a degenerate iso ping-pong seed with a dead-end
      complex;
    - the uni-uni iso starting candidates: the two merged variants, the seed and the
      Theorell–Chance variant left out;
    - that `init_mechanisms` leaves out the iso ordered bi-bi seed without a dead-end
      complex and keeps its two merged variants.
  - Aggregate pins, marked as such. For `bi_bi_rxn`, the count of iso seeds, merged
    variants and Theorell–Chance variants (51, 110, 20), and that `init_mechanisms`
    without its iso candidates is today's 239 in today's order. The same for the test
    reaction, with the mechanisms that hold two iso steps counted apart.
  - For the reaction with three half-reactions, the number of iso versions
    `_iso_versions` returns: 372 for the 234 ordinary topologies (169 + 63 × 3 + 2 × 7).
  - Reactions with a metabolite named `prime`, and with `primeA` beside `A`, are refused.
  - Existing testsets of this file that the change makes false are rewritten for iso
    versions; none is weakened. They are "topology counts" and the quad-quad and
    ter-ter counts, "isomerization patterns come in content order", "isomerization
    constraints" (an iso step's first form holds no substrate), the testset that every
    form is on conformation `:E`, "init mechanisms are connected, with one SS step per
    seed", the testsets that tell sequential from ping-pong by counting isomerizations,
    those that assert that no variant holds an isomerization, and
    "_seed_candidate_screen refuses a graph that holds an isomerization". Their comments
    that say "iso step" for a chemistry isomerization are reworded with the source's.
  - **Rank** (an aggregate check, marked as one). For the uni-uni reaction, `bi_bi_rxn`
    and the test reaction, every seed and variant with one iso step in the unregulated
    starting set has `_testhelper_identifiable_rank` equal to its fitted-constant count.
    The phantoms elsewhere are pinned on the test reaction: 8 of the 36 variants with
    both iso steps (those without a dead-end complex), 8 of the 36 replacements of
    degenerate seeds with one iso step, and 12 of the 18 with two. For one topology of
    three half-reactions without dead-end complexes, the 20 variants of each version are
    at rank with one iso step, phantoms by one constant with two, and by two with three.
    The probes computed about 600 ranks in 20 s including startup.
- **Tests elsewhere that read the starting set.** Each is updated to the new set, none
  weakened:
  - `only(init_mechanisms(...))` on a uni-uni reaction, which then has three candidates
    (`test/Mechanisms/test_mechanism_type.jl`, twice;
    `test/Derivation/test_rate_equation_derivation.jl`, once);
  - the population sizes `[278, 1548, 15852]` in
    `test/Enumeration/test_expansion_moves.jl`;
  - the tests that run over a starting set in `test/Mechanisms/test_mechanism_type.jl`,
    `test/test_identify_rate_equation.jl`, `test/test_oracles.jl` and
    `test/test_compile_budget.jl`, whose counts, times and budgets are re-read.
- **Moves** (`test/Enumeration/test_expansion_moves.jl`), each on a parent written in the
  testset with its exact children.
  - `_expand_re_to_ss` on the merged iso ordered bi-bi.
  - `_expand_split_kinetic_group` on an iso candidate with two dead-end complexes, showing
    the split by conformation.
  - `_expand_to_allosteric` on the merged iso ordered bi-bi at one oligomeric state with
    one declared regulator. The probe counted 38 children. The 31 that tag sets of groups
    `:OnlyA` without a regulatory site are given as state assignments
    (`_testhelper_with_states`, `test/testhelpers.jl`). The rest are written out: the 6
    with a regulatory site, which include the sets that hold the iso step, and the one
    with a `:NonequalAI` group.
  - `_expand_to_allosteric` on an iso candidate that is not hyperbolic, at oligomeric
    states 1 and 2: its exact children, all at one subunit.
  - `_expand_add_dead_end_regulator` (binds a competitive inhibitor, same file) on the
    merged iso ordered bi-bi: the inhibitor binds forms of both conformations.
  - The other three moves act on regulatory sites and allosteric states and read no
    conformation label; they get no iso testset.

## Search cost

Measured with a probe that added the iso mechanisms of this design to the starting set.

| Test reaction, one or two subunits | Today | With iso |
|:--|--:|--:|
| Unregulated starting mechanisms | 278 | 621 |
| Starting mechanisms, regulator `R` required | 14,078 | 43,776 |
| Time to build that set | 9 s | 42 s |
| Starting mechanisms, inhibitor `I` required | 1,548 | 3,755 |

| PFKP | 0.11.0 | 0.11.1 | With iso |
|:--|--:|--:|--:|
| Unregulated starting mechanisms | | 184 | 474 |
| `candidate_mechanisms(rxn)` | 722 | 1,641 | 3,579 |

PFKP is the maintainer's reaction: bi-bi with a ping-pong, two `shared_catalytic_site`
pairs, five typed allosteric regulators all required, four subunits.

- The 621 are today's 278, 289 with one iso step and 54 with two. Of the 54, 8 are the
  variants with both iso steps and no dead-end complex; keeping them adds 876 to the set
  with `R` required and 438 to PFKP's.
- An iso parent has one more kinetic group, so `_expand_to_allosteric` gives it about
  twice the children. The set with a required regulator therefore grows more than the
  unregulated set: 3.1 times on the test reaction.
- PFKP grows 2.2 times. At four subunits only a hyperbolic parent becomes allosteric, and
  few iso mechanisms with a dead-end complex are hyperbolic.
- Every declared regulator is required by default, and `identify_rate_equation` fits the
  whole starting set in its first batch. So these ratios are the growth of the first
  batch.
- With an inhibitor and a regulator both required the test reaction's set is 236,444
  today. At the same ratio it would be about 735,000; this was not built. The builder
  measures it early and stops to ask if it no longer fits the machine.

## Guards and docs

- The bi-bi memory bounds in `test/Enumeration/test_starting_mechanisms.jl` are
  re-measured for the larger starting set.
- The ter-ter budget test pins 251,107 candidates, under 400 s outside garbage collection.
  An estimate from seed counts gave about 600,000 candidates, about 90 s locally where
  it takes 38 s now, about 800 s on the macOS runner, and about 1.7 GiB live where it
  holds 723 MiB. The maintainer accepted raising the ter-ter bounds on that estimate. It
  predates the versions with two iso steps: it covers the 277 versions with one and not
  the 54 with two, so the real numbers are higher, by about a tenth if a version with two
  iso steps costs what one with one does.
  The builder measures early, brings the measured numbers for approval of the new bounds,
  and stops to ask if the full suite no longer fits beside the 4 GB the 7.7 GB machine
  allows it.
- `docs/src/identify/enumeration_engine.md`: the starting set section and its counts, with
  a paragraph on iso versions and the two kinds left out.
  `docs/src/identify/combinatorics.md`: its starting-set counts, and its ter-ter count
  of 250,855, which is wrong today (the test pins 251,107).
  `docs/src/tutorial.md` and `docs/src/getting_started.md` run `identify_rate_equation`
  on a uni-uni reaction, whose starting set grows from one mechanism to three; their
  text and printed results are re-read.
  `docs/src/developer.md` says a slow isomerization would add a
  `_requires_hyperbolic_catalysis` method; this design adds none, and the sentence is
  reworded.
  The docstrings of `_catalytic_topologies`, `init_mechanisms`, `_seed_bases` and
  `_seed_candidate_screen`, and the memory-guard sentence in `.claude/CLAUDE.md` if its
  bounds change.
  `docs/src/roadmap.md`: the iso entry goes, and the sentence that the allosteric
  ping-pong fix "will come with iso mechanisms" is reworded.
  `docs/src/developer.md` and the module map only if a file's `ABOUTME` lines or the calls
  between files change.
- `ROADMAP.md`:
  - The entry "Enumerate Cleland iso mechanisms" goes. Its note that kinetic cooperativity
    is parked becomes an entry of its own.
  - The Known issue on the allosteric ping-pong ends "that belongs with iso mechanisms";
    it is reworded.
  - The Known issues that give starting-set counts get the new numbers.
  - New entries: the rate equations of the ordered iso seed that the starting set lacks
    and the search reaches only through a phantom child; phantoms among the variants with
    several iso steps and among the replacements of degenerate iso seeds, with the counts
    above and the two graph rules that failed to predict them; phantoms among the children
    of iso mechanisms, with the counts above; whether identify's handling of `L` phantoms
    covers an iso step tagged `:OnlyA` at one subunit; that `rate_equation_dedup_key`
    gives two keys to the uni-uni pair with one rate equation; and that a quad-quad
    reaction's starting set is too large to build (about 5,268 topologies of about 30,000
    sets of dead-end complexes each, by count and not run).
- A minor version bump, to 0.12.0, since the search space grows.

## Left to the builder

- Whether an iso version is made inside the topology walk or by rewriting a finished
  topology. The probes rewrote finished topologies.
- The name of the function that recognises an iso step.
- How the variant screen treats an iso step internally.
- How the Table IX-5 test reads a rate equation's denominator terms. The probe
  interpolated the denominator at integer concentrations in `BigFloat`; it could not read
  the terms of a rate equation whose numerator holds more than the mass-action factor.
- If the rank test finds a phantom among the seeds and variants with one iso step, the
  builder reports it and stops to ask.

## Calls made without the maintainer

- The order of `init_mechanisms`: today's candidates keep their relative order and are no
  longer its first 239.
- The iso versions come from a function of their own, `_iso_versions`, and
  `_catalytic_topologies` is unchanged, so its existing testsets stay true as written.
- Leaving out the uni-uni Theorell–Chance variant as a duplicate.
- Applying the replacement of degenerate seeds to the seeds with two iso steps as well,
  where 12 of the 18 replacements are phantoms.
- No switch for the larger first batch, read from the maintainer's acceptance of the
  larger ter-ter set.
- The other tests and docs pages that read the starting set are updated to it, the
  tutorial's and the getting-started page's printed results among them.

## Appendix: the hand-derived rate equation

Iso ordered bi-bi with every binding at rapid equilibrium, chemistry `EAB <--> EprimePQ`
with rate constants `k1` forward and `km1` reverse, and the iso step `Eprime <--> E` with
`k2` forward and `km2` reverse. Write `a = A/K_A`, `ab = A·B/(K_A·K_B)`, `q = Q/K_Q`,
`pq = P·Q/(K_P·K_Q)`. Then

```
v = (k1·k2·ab − km1·km2·pq) / den
den = (k2 + km2) + k2·a + (k1 + k2)·ab + km2·q + (km1 + km2)·pq
      + km1·a·pq + k1·ab·q + (k1 + km1)·ab·pq
```

The package's rate equation for this mechanism agreed with it to 2.4e-14. The mechanism is
one of the seeds the starting set leaves out, which does not matter to a derivation test.
