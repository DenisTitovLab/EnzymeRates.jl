# Enumerate Cleland iso mechanisms: design

Date: 2026-11-24. Status: awaiting the maintainer's approval.

## Intent

In an iso mechanism the chemistry leaves the enzyme in a second conformation, `Eprime`,
that returns to `E` only through a slow step of its own. The derivation handles such
mechanisms, but the enumerator builds none, so `identify_rate_equation` cannot select
one. This change adds them to the starting set.

They are worth adding because they put concentration terms in the rate law that no
one-conformation mechanism has. An iso seed fits two parameters more than the ordinary
seed, and the cheapest iso variants fit one more or none:

| Mechanism | Ordinary denominator | Iso adds |
|:--|:--|:--|
| Ordered bi-bi | `1, A, Q, A·B, P·Q` | `A·B·Q, A·P·Q, A·B·P·Q` |
| Random bi-bi, rapid equilibrium | `1, A, B, P, Q, A·B, P·Q` | `A·B·P, A·B·Q, A·P·Q, B·P·Q, A·B·P·Q` |
| Ordered with dead end `EAP` | the ordered terms and `A·P` | the three iso terms and `A·P²·Q` |

With a dead-end complex the iso law carries a squared term: the dead-end binding in one
conformation multiplies the catalytic binding of the same metabolite in the other,
because the two conformations are not at equilibrium with each other.

## Goals

- `candidate_mechanisms(reaction)` also returns the iso twins of every catalytic topology
  of every reaction: sequential mechanisms with one flip, and ping-pong mechanisms with
  one flip after any one of their chemistry steps.
- Every iso mechanism in the starting set is phantom-free: its fitted-parameter count
  equals its identifiable rank. A test checks this for uni-uni, bi-bi and ping-pong bi-bi.
- The seven moves expand an iso candidate as they expand any other.
- No public name, argument or exported function changes.

## Non-goals

- Kinetic cooperativity of a monomer (mnemonic and slow-transition mechanisms, where both
  conformations bind substrate). It stays parked; see `ROADMAP.md`.
- The allosteric ping-pong whose covalent forms empty only by binding B. Its fix needs the
  MWC conformations to interconvert at the covalent form, which is a change to the
  allosteric derivation and not to enumeration.
- A ping-pong with a flip after both half-reactions. Every form of it carries one phantom.
- The dependent-constant rule "switch-product = 1". The maintainer declined it.
- A guarantee that every descendant of an iso candidate is phantom-free. The guarantee
  covers the starting set and its children by the flip move.

## Anti-goals

- A numeric rank computation in `src/`. The rank is a test-time tool only.
- An option to switch iso mechanisms off, or a limit on which reactions get them.
- Any change to the ordinary candidates: the starting set holds every candidate it holds
  today.

## What the probes established

All from throwaway probes on 0.11.0, using the enumerator's own grouping and the test
helper `_testhelper_identifiable_rank`.

**The phantom.** An iso mechanism can carry a dwell-time gauge: one direction in parameter
space that leaves the law unchanged. Split the forms into two rooms, those on `E` and those
on `Eprime`, joined by two doors, chemistry and the flip. Adding a time `t` to the lifetime
of both exits from one room and subtracting it from both exits of the other leaves the law
unchanged, provided each room's binding constants can absorb the change. A binding constant
shared by two steps cannot absorb it, so sharing removes the gauge.

**Seeds.** Over the whole uni-uni and bi-bi starting sets, the iso seed carries the phantom
exactly when every kinetic group holds one step: 5 seeds (uni-uni, and the four ordered
bi-bi seeds without dead ends), each one constant over its rank. The other 51 bi-bi seeds,
with random order on a side or any dead-end complex, are clean at 7 fitted.

**Variants.** Every inclusion-minimal merged or Theorell–Chance variant is clean: 112
merged and 21 Theorell–Chance for uni-uni and bi-bi, 56 and 16 for the bi-bi ping-pong
with one flip.

**Flip children.** On one topology per class, a phantom appears among the supersets of the
minimal variants only when some merged complex with exactly two steps has both at steady
state. That pattern is a phantom in every case tested but one, where it is the lumping twin
of a clean seed and so adds nothing. A bi-bi ping-pong with two flips has a phantom in
every pattern.

**What the skipped seeds lose.** For the ordered seed without dead ends, the two merged
variants (last substrate's binding at steady state, or first product's release) reach the
part of the seed's family where at least one of two cross terms is as large as the product
of its parts: with the constant term set to 1, the `A·B·Q` coefficient at least the `A·B`
coefficient times the `Q` coefficient, or the same for `A·P·Q` against `A` and `P·Q`. About
a third of randomly drawn laws lie outside both. The maintainer accepted this loss. For
uni-uni the merged variants reach the whole family.

**Ter-ter.** The ordered ter-ter seed has the terms `1, A, R, A·B, Q·R, A·B·D, P·Q·R` at 7
fitted. Its iso twin adds `A·B·D·R, A·P·Q·R, A·B·D·Q·R, A·B·P·Q·R, A·B·D·P·Q·R` at 9. Each
new term pairs the first substrate with the last product, which in a one-conformation
ordered mechanism both bind only free `E`. Ter-ter has 223 topologies, 54 of them with two
chemistry steps, so 277 twins; its 35,665 ordinary seeds gain 48,775 iso seeds.

**Promotion to allosteric.** The tagging move ran on three iso candidates (a random-order
seed, the merged ordered variant, an ordered seed with dead ends) and the guard kept every
child, with the flip tagged either way (see "The allosteric moves"). The hyperbolic test
refused the candidate with dead ends above one subunit.

**A finding outside this change.** Today's ordinary ping-pong, merged with all four
kinetic groups at steady state, fits 7 parameters at rank 6. The flip move reaches it. It
goes in `ROADMAP.md` as a known issue.

## Approaches

1. **Build iso twins in the topology builder (chosen).** The dead-end, grouping, merge and
   variant-search code then runs on them as on any topology. The dead-end code already
   keys on the conformation label, so abortive complexes stay inside one conformation and
   no equilibrium path joins `E` to `Eprime`. The clean iso seeds come out of the same
   pipeline. Cost: the bi-bi starting set grows from 239 to about 420, and the ter-ter one
   to about 2.4 times its size.
2. **Relabel each finished merged or Theorell–Chance base.** Less code changes, but it
   misses the iso seeds, and an abortive complex such as `EAQ`, which binds to both `EA`
   and `EQ`, would bridge the two conformations at equilibrium unless it is split by a
   special case.
3. **An eighth move, "add an enzyme isomerization".** The search would try iso only on
   promising parents. But the cheapest ordered forms (6 fitted) have no valid ordinary
   parent, since without the flip they have no maximal rate, so the move would have to
   rewrite its parent, which no move does.

The maintainer chose approach 1, with phantoms kept out by structural skip rules that a
test-time rank census pins.

## Design

### An iso twin

For a catalytic topology and one of its chemistry isomerizations, the iso twin moves that
isomerization's product side onto the conformation `Eprime` and adds a flip:

- The product side is the isomerization's product-bound form and every form reached from
  it by releasing products, down to the bare form `T` that holds no reactant (free `E`, or
  the covalent form of a ping-pong's first half).
- Each such form but `T` becomes the form with the same contents and the label `Eprime`.
  The last releases lead to a new bare form, `T` with the label `Eprime`.
- One step, the flip, joins that form to `T`. It is steady state and alone in its kinetic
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

Bi-bi ping-pong with the flip after the first half, unmerged:

```
E + A ⇌ EA
EA <--> EprimeP_res_plusA_minusP
EprimeP_res_plusA_minusP ⇌ Eprime_res_plusA_minusP + P
Eprime_res_plusA_minusP <--> E_res_plusA_minusP
E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP
EB_res_plusA_minusP ⇌ EQ
EQ ⇌ E + Q
```

A topology with `n` chemistry isomerizations has `n` twins, one per isomerization. No
mechanism holds two flips.

### The topology builder

`_catalytic_topologies` returns today's topologies first, unchanged and in today's order,
then the iso twins in the order of their topologies and, within one, of its chemistry
isomerizations. The dead-end step and `_seed_groups` then treat a twin as a topology. The
dead-end step needs no change: the probes ran it on iso topologies and it built each
abortive complex in the conformation of the form it extends.

`init_mechanisms` returns today's candidates first, in today's order, then the iso ones:
the iso seeds, then their variants. With required regulators (`seed_mechanisms`) and after
`_base_tier`, the order follows the growth as it does now, and is still the same for any
number of workers.

### The flip is not chemistry

Today a step that takes up and gives off nothing counts as a chemistry isomerization
(`_is_iso`). A flip is such a step too, so the enumerator needs to tell them apart: a flip
joins two forms whose records differ only in the label. Four places must use the
distinction:

- **The seed's flags.** A seed puts its first chemistry isomerization and its flip at
  steady state and every other step at rapid equilibrium.
- **The merge.** `_seed_bases` merges chemistry isomerizations only. A base keeps its flip,
  at steady state; the variant search flips other groups around it.
- **The variant screen.** `_seed_candidate_screen` must accept a base that holds a flip. It
  errors today on any isomerization.
- **The allosteric moves.** `_chemistry_groups` leaves the flip's group out, so the flip
  counts with the bindings (see "The allosteric moves").

A flip is created at steady state and no move turns a step back to rapid equilibrium, so a
flip never equilibrates. A flip at rapid equilibrium would give the one-conformation law
with a spare constant.

### Phantom skips

Three structural rules keep phantoms out. Each reads the graph and the groups, with no
numerics.

1. **Seed rule.** An iso seed in which every kinetic group holds one step is not emitted.
   Its variants are.
2. **Merged-complex rule.** A mechanism with a flip is not emitted when some merged complex
   has exactly two steps and both are at steady state. The rule applies in the variant
   search and in the flip-to-steady-state move. It lives beside `_merged_complexes` in
   `candidate_mechanism_type.jl`, since both `starting_mechanisms.jl` and
   `expansion_moves.jl` use it. Today's `_lumping_twin` rule for ordinary mechanisms stays
   as it is.
3. **One flip.** Follows from the construction; no move adds a flip.

A seed the seed rule skips is skipped outright. This differs from a degenerate ping-pong
seed, which stays in the starting set so that the search can expand it: the skipped iso
seed's flip children would be its lumping twins, which rule 2 skips as well.

### The moves

No move is written for iso mechanisms. The flip-to-steady-state move gains rule 2. The
split move already divides a group by conformation; an iso candidate is the first the
engine builds that reaches that code.

### The allosteric moves

The maintainer decided that the flip counts with the bindings:

- A tagging base leaves the flip `:EqualAI`. The inactive conformation keeps both `E` and
  `Eprime`, at equilibrium with each other through the flip's two rate constants, and
  binds products at `Eprime` as the active conformation does.
- A K-type child may tag the flip `:OnlyA`, as it may any binding group. The inactive
  conformation then has no `Eprime` form.
- The relaxing move relaxes the flip on its own, not with the chemistry groups.

The modeling choice "Every step but a plain binding is chemistry" on the engine page is
reworded to except the flip.

Above one catalytic subunit the promotion already drops a parent whose catalytic scheme
is not hyperbolic. That drops every iso form with a dead-end complex, because of the
squared term; a test pins it.

### Names

`Eprime` is the second label. `_check_decodable_names` must treat it as it treats `E`, so
that a metabolite whose name makes `E…` and `Eprime…` spell one form two ways is refused
with today's error.

## Tests

Following the rules in `CLAUDE.md`:

- **Derivation** (`test/Derivation/`). The iso ordered bi-bi mechanism, merged with the
  last substrate's binding at steady state, written out with `@enzyme_mechanism` and
  compared with its hand-derived law at random points. The law is in the appendix. One
  more with a dead-end complex, compared with the mass-action steady state
  (`_testhelper_reference_qssa`), with an assertion that the law is of degree 2 in the
  dead-end metabolite.
- **Topologies and starting set** (`test/Enumeration/test_starting_mechanisms.jl`). The
  uni-uni iso starting candidates written out in full as an exact set. For bi-bi, the
  count, the count of each kind (seeds, merged, Theorell–Chance), and that the first 239
  candidates are today's in today's order. The same for the bi-bi ping-pong reaction.
- **Moves** (`test/Enumeration/test_expansion_moves.jl`). The exact children of the merged
  iso ordered bi-bi candidate by the flip move, written out, showing that the child with
  both steps of the merged complex at steady state is absent. The exact children of one
  iso candidate with a dead-end pair by the split move, showing the split by conformation.
  The exact children of the merged iso ordered bi-bi candidate by the promotion to
  allosteric, written out, showing the flip `:EqualAI` in the base and `:OnlyA` in a
  K-type child. Promotion at two subunits refusing an iso parent with a dead-end complex.
- **Rank census** (an aggregate check, marked as one). For the uni-uni, bi-bi and bi-bi
  ping-pong reactions, every iso candidate of the starting set and every child of it by
  the flip move has `_testhelper_identifiable_rank` equal to its fitted-parameter count.
  The probe's census of the three starting sets, 261 mechanisms, ran in 12 s including
  startup; the flip children are several times as many. The test runs in the suite in
  full if it takes under about a minute. If it takes longer the builder asks the
  maintainer where it should run.

## Guards and docs

- The bi-bi memory bounds in `test/Enumeration/test_starting_mechanisms.jl` are
  re-measured for the larger starting set.
- The ter-ter budget test pins 251,107 candidates, under 400 s outside garbage collection.
  With iso twins expect about 600,000 candidates, about 90 s locally where it takes 38 s
  now, about 800 s on the macOS runner, and about 1.7 GiB live where it holds 723 MiB.
  These are estimates from the seed counts. The maintainer accepted raising the ter-ter
  bounds. The builder measures early, brings the measured numbers for approval of the new
  bounds, and stops to ask if the full suite no longer fits beside the 4 GB the 7.7 GB
  machine allows it.
- `docs/src/identify/enumeration_engine.md`: the starting set section, its counts, a
  paragraph on iso twins and the three skip rules, the promotion section's definition of
  a chemistry group, and the modeling choice on chemistry. `docs/src/roadmap.md`: the iso entry
  goes. `docs/src/developer.md` and the module map only if a file's `ABOUTME` lines or the
  calls between files change.
- `ROADMAP.md`: the entry "Enumerate Cleland iso mechanisms" goes. New entries: the weak
  iso band of the ordered seed, the double-flip ping-pong, phantoms among deeper children
  of iso candidates, and the ordinary fully steady-state merged ping-pong at rank 6.
- A minor version bump, since the search space grows.

## Left to the builder

- Whether the topology builder makes a twin inside its walk or by rewriting a finished
  topology. The probes rewrote finished topologies.
- The name and placement of the flip predicate and of rule 2's function, within the file
  rules of `CLAUDE.md`.
- How the variant screen treats a flip internally.
- The order of work, provided the census runs early: if it finds a phantom outside the
  three rules, the builder extends a rule toward skipping more and reports it, and stops
  to ask if no simple structural rule fits.

## Search cost

The bi-bi starting set grows from 239 to about 420, and a reaction with required
regulators grows in about the same proportion, so the first round of fits takes about 1.8
times as long. There is no switch. The maintainer accepted the larger ter-ter set; this
document reads that as accepting the bi-bi cost too.

## Appendix: the hand-derived law

Iso ordered bi-bi with every binding at rapid equilibrium, chemistry `EAB <--> EprimePQ`
with rate constants `k1` forward and `km1` reverse, and the flip `Eprime <--> E` with `k2`
forward and `km2` reverse. Write `a = A/K_A`, `ab = A·B/(K_A·K_B)`, `q = Q/K_Q`,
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
