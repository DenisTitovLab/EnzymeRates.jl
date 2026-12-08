# Dead-end complexes and inhibitors that follow the conformation: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development
> (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps
> use checkbox (`- [ ]`) syntax for tracking.

**Goal:** The enumerator builds a dead-end complex and places a competitive inhibitor only
where the four rules of the spec allow, and every test, docs page and `ROADMAP.md` entry
describes the mechanisms it then returns.

**Architecture:** Rule 1 changes `_expand_substrate_product_dead_ends`
(`src/Enumeration/starting_mechanisms.jl`). Rules 2, 3 and 4 change the inhibitor move
(`_inhibitor_competition_patterns`, `_dead_end_graph` and
`_expand_add_dead_end_regulator`, `src/Enumeration/expansion_moves.jl`). No public name,
argument or export changes; no other module changes. Most of the work is in the tests:
exact child sets and whole-population pins, rewritten rule by rule so that each commit
leaves the suite green.

**Tech Stack:** Julia 1.13.4 (the default `julia`), Julia 1.11.9 (`julia +1.11`) for the
last task's guard readings, `Test`, `TestEnv` for focused runs.

**Spec:** `docs/superpowers/specs/2026-12-07-conformation-selective-dead-ends-design.md`.
Read it whole before a task; the plan does not repeat its reasons.

## Global Constraints

- Read `.claude/CLAUDE.md` first. Its sections "Enumeration-engine tests", "Names,
  comments and docstrings" and "Guards" bind every task.
- One Julia process at a time: the machine has 7.7 GB and no swap. Start each Julia run
  as `flock /tmp/enzymerates-julia.lock julia …`, wait for it to exit, and never start a
  second one.
- Focused run of one test file (the longest takes about 4.5 minutes):
  `flock /tmp/enzymerates-julia.lock julia --project -e 'using TestEnv; TestEnv.activate(); using Test, EnzymeRates, LinearAlgebra, Random; include("test/testhelpers.jl"); include("test/<Module>/<file>.jl")'`
- Full suite (about 12 minutes), in the background, reading the result before reporting:
  `flock /tmp/enzymerates-julia.lock timeout 1800 julia --project -e 'using Pkg; Pkg.test(julia_args=["--heap-size-hint=2500M"])'`
- Each task ends with a full suite that passes with pristine output. A task's commits may
  be several, but the last one leaves the suite green.
- Source changes stay in the functions the task names. No change to `Derivation`, `DSL`,
  `Mechanisms` or `Fitting`, to the allosteric moves, to `_redundant_copy_groups` or to
  `_inhibitors_bind`. No switch, keyword or flag that turns a rule off.
- A mechanism in an enumeration test is written inline with `@enzyme_mechanism` and
  handed over as `_testhelper_candidate(m)`; a move's children are asserted as an exact
  count and an exact set, every expected child written out. The one exception is an
  aggregate pin over a whole population, which says so in its comment.
- A failing test is never deleted or weakened to pass. Three testsets lose their subject
  and are replaced as their task says; every other testset keeps each property it
  asserts, on the mechanisms the enumerator now returns.
- An aggregate count pin takes the value the implementation gives. Where this plan lists
  an expected value, compare; a difference is reported with its cause in the task report
  and is never pinned silently. The expected values come from a scratch copy whose rule 3
  copied every step with exactly one metabolite taken up or given off, so they can differ
  where a fused binding lies between two inhibitor complexes.
- A sampled testset keeps its sample within 20% of today's size: change the stride, and
  give the new population and sample counts in its comment.
- Byte and time bounds are the maintainer's: `held_ordinary < 1_650`, `held_iso < 1_814`,
  `start_bytes < 97_000_000`, `expand_bytes < 38_500_000`
  ("the enumeration holds and allocates a bounded number of bytes") and
  `run.time - run.gctime < 170`, `run.bytes < 58 * 2^30` ("init_mechanisms on ter-ter with
  shared sites within its budgets"), both in
  `test/Enumeration/test_starting_mechanisms.jl`. Do not edit a bound. If one fails, stop
  and report BLOCKED with the reading. The count pins inside those testsets change like
  any other.
- Comments, docstrings and docs describe the code as it is: no "no longer", "previously",
  "new" or "old". The docstring of a changed function and the passage of
  `docs/src/identify/enumeration_engine.md` that describes the changed behaviour change
  in the same commit as the code. Counts in `docs/src/identify/combinatorics.md`,
  `docs/src/identify/enumeration_engine.md` and `docs/src/developer.md` change in the
  commit that changes their pin.
- The task report says whether a rule changed an allosteric child set beyond what the
  tests pinned, and lists every expected value of this plan that the implementation did
  not give.
- 92-character lines. The version stays 0.12.0. Work on the branch `iso-enumeration`; do
  not push.
- End every commit message with:
  `Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>` and
  `Claude-Session: https://claude.ai/code/session_015DwkaCadYegywngsAGdAuP`.

## Review Focus

1. **A conformation that binds a substrate and a product.** A ping-pong iso version has
   one; rule 1 must keep its dead-end complexes there and drop them only where the
   conformation does not bind the added metabolite. Task 1 pins one such version exactly.
2. **An existing inhibitor in the pattern.** With J bound, a pattern of J alone, with no
   substrate and no product, must not appear (rule 2). Task 3 pins the patterns of the
   bi-bi reaction with one bound inhibitor exactly.
3. **A copy where its reactant binds in reverse or into a dead-end complex.** Rule 4 must
   keep a copy of P off `EQ` of `EA + B <--> EQ + P`, and a copy of A off `EQ` when the
   mechanism holds `EQ + A ⇌ EAQ`. Task 4 pins both.
4. **An allosteric parent.** The inhibitor move still gives the `:EqualAI`, `:OnlyA` and
   `:OnlyI` children of each placement, and still drops the ones `_inhibitors_bind`
   refuses. Task 3 runs the one-sided placements on an allosteric parent.
5. **A required inhibitor that no mechanism can bind.** `candidate_mechanisms` on the
   uni-uni reaction with P as its own inhibitor must return mechanisms or raise its
   existing error, not an empty set. Task 4 pins what it returns.

---

### Task 1: Rule 1, a dead-end complex follows the conformation

**Files:**
- Modify: `src/Enumeration/starting_mechanisms.jl` (`_expand_substrate_product_dead_ends`
  and its docstring; the docstring of `init_mechanisms` where it describes iso seeds)
- Test: `test/Enumeration/test_starting_mechanisms.jl`, and the files under "Fallout"

**Interfaces:**
- Consumes: nothing from other tasks.
- Produces: starting sets without a dead-end complex on a conformation that does not
  bind the added metabolite. Later tasks rely on the counts this task pins.

- [ ] **Step 1: Rewrite the testset "_expand_substrate_product_dead_ends on an iso
  version" so that it fails**

On the iso version of the ordered bi-bi it has today (`E + A ⇌ EA`, `EA + B ⇌ EAB`,
`EAB <--> EprimePQ`, `EprimeQ + P ⇌ EprimePQ`, `Eprime + Q ⇌ EprimeQ`, `Eprime <--> E`):

```julia
result = EnzymeRates.Enumeration._expand_substrate_product_dead_ends([topo], bi_bi_rxn)
@test length(result) == 1
@test _testhelper_form_names(bi_bi_rxn, only(result)) == Set(cycle)
@test _testhelper_step_texts(bi_bi_rxn, only(result)) == Set(topo_steps)
```

Add, in the same testset, one iso version of the ping-pong bi-bi topology whose iso step
sits at the covalent form (written inline, forms named the enumerator's way, on the
reaction `A[CX], B[N]` to `P[C], Q[NX]`). Work out by hand which catalytic forms each
conformation holds and which metabolites a step takes up or gives off there, and assert
the exact number of results and the exact set of form-name sets, as the testset does
today. The comment gives, per conformation, the metabolites that bind it and the
dead-end forms that follow.

- [ ] **Step 2: Run the testset and see it fail**

Focused run of `test/Enumeration/test_starting_mechanisms.jl`.
Expected: the rewritten testset fails with `length(result) == 5` evaluated.

- [ ] **Step 3: Implement rule 1 in `_expand_substrate_product_dead_ends`**

Inside the loop over `topos`, before the loop that builds `dead_ends`: a dictionary from
each conformation label of the topology's forms to the set of metabolites that some step
takes up or gives off with an end of that label (a topology's steps index `reactants`).
A metabolite `m` extends the catalytic form `x` only if it is in the set of
`forms[x].label`. A covalent residual is not part of the label. Rewrite the docstring's
list of what a dead-end form is to include this condition, and the sentence of the
docstring of `init_mechanisms` on which iso seeds remain.

- [ ] **Step 4: Run the testset and see it pass**

- [ ] **Step 5: Bring the fallout to the mechanisms now returned**

Run the full suite and work through every failure. Expected values from the scratch copy,
`init_mechanisms` unless said otherwise:

| Reaction | Today | Expected |
|:--|--:|--:|
| uni-uni | 3 | 3 |
| uni-bi | 16 | 16 |
| bi-bi, `A[C], B[N]` to `P[C], Q[N]` | 420 (181 iso) | 266 (27 iso: 5 seeds, 18 merged, 4 Theorell–Chance) |
| ping-pong bi-bi, `A[CX], B[N]` to `P[C], Q[NX]` | 571 (307 iso) | 339 (75 iso) |
| ter-ter with three shared sites | 136,544 | 70,297 |
| ping-pong with R required, one or two subunits (`candidate_mechanisms`) | 43,776 | 22,074 |
| ping-pong with R and S required (`candidate_mechanisms`) | 73,004 | 29,600 |
| bi-bi with inhibitor I (`candidate_mechanisms`), ordinary + iso | 1,355 + 997 | 1,355 + 147 |

The ordinary mechanisms of every set are unchanged; only iso mechanisms go. In
"init_mechanisms: the seeds, then their merged and Theorell–Chance variants" rewrite the
comment's derivation of each count for the sets as they are: a fully ordered sequential
iso seed now has one step in every kinetic group and is left out, so it enters as its
variants only.

A trial run of the suite on a scratch copy with rule 1 failed in these testsets; the
full suite is the authority, and a testset can fail again in a later task:

- `test/Enumeration/test_starting_mechanisms.jl`: "Bi-Bi Ping-Pong: 6 dead-end forms → 7
  variants", "init_mechanisms: the seeds, then their merged and Theorell–Chance
  variants", "the enumeration holds and allocates a bounded number of bytes" (the counts
  420 and 181 only), "init_mechanisms on ter-ter with shared sites within its budgets"
  (the two counts only), "_seed_candidate_screen agrees with the group predicates on
  every candidate", "bi-bi init_mechanisms structural golden" (and its golden file),
  "candidate_mechanisms expands degenerate seeds instead of fitting them",
  "seed_mechanisms starts from the base tier", "rank of the iso starting mechanisms", "a
  kept ter-bi iso seed fits a constant the data cannot determine".
- `test/Enumeration/test_expansion_moves.jl`: "Allosteric mechanism — a split keeps its
  parent's interior verdict", "to_allosteric and change_allo_state reach every
  irreducible version", "change_allo_state gains a constant on mechanisms with two
  regulators", "Mechanism — Bi-bi init-tier (actual-count buckets)", "_re_segment_count",
  "_expand_re_to_ss (group-set flips)", "_expand_split_kinetic_group (context
  bipartitions)", "catalytic moves on bi-bi to depth 2: counts and both rules on every
  child", "every bi-bi init mechanism and child is what its nodes and steps build".
- `test/Mechanisms/test_mechanism_type.jl`: "a graph's canonical form, pinned as text,
  read back from its Sig and raw", "storage round trips".
- `test/Derivation/test_rate_equation_dedup_key.jl`: "the key partitions the bi-bi init
  laws into 420 classes" (rename it for its count).
- `test/Derivation/test_allosteric_rate_equation_correctness_guard.jl`: "sampled
  taggings: the rule agrees with the mass-action oracles".
- `test/test_oracles.jl`: "ping-pong seeds' tagging children are admitted, distinct and
  oracle-checked", "the graph test equals the exact LP over the grid and the
  population", "every flagged one-subunit bi-bi variant is its L→0 law's family", "every
  flagged one-subunit ping-pong tagging child is its L→0 law's family".

A parent written by hand for another move may hold a dead-end form that rule 1 no longer
builds, as `EprimeAQ` and `EprimeAP` do in "_expand_split_kinetic_group divides a group
by conformation" (`test/Enumeration/test_expansion_moves.jl`). `grep` the test files for
form names that put a substrate on `Eprime` or a product on an `E` form of an iso
mechanism, and rewrite each such parent on a mechanism the enumerator builds, keeping
every assertion; where the property needs a kinetic group on both conformations and no
dead-end form can give one before Task 3, leave the parent, list it in the report, and
Task 3 rewrites it on an inhibitor's group at `E` and `Eprime`.

The testset "a kept ter-bi iso seed fits a constant the data cannot determine" loses its
subject, the seed with `EprimeAP`. Replace it with a testset that pins, on the same
ter-bi reaction, that no starting mechanism holds a dead-end form on `Eprime` that binds
a substrate, and, for the iso seeds with a dead-end form that remain (if any), their
fitted count and `_testhelper_identifiable_rank`.

- [ ] **Step 6: Update the docs and `ROADMAP.md` for rule 1**

`docs/src/identify/enumeration_engine.md`: the passage on dead-end forms of iso versions
(near "each dead-end form stays in the conformation of the form it"), the passages on
which iso seeds are left out, and the counts near "420 mechanisms in all" and "571
mechanisms in all". `docs/src/identify/combinatorics.md`: the counts near "Seeds and
variants together number 420". `ROADMAP.md`: re-measure and then update or retire "Some
iso mechanisms of the starting set fit a constant the data cannot determine", the entry
that begins "On a reaction with three substrates or products, some iso seeds with a
dead-end", "Iso mechanisms have more phantom children", "The starting set lacks some
rate equations of the iso ordered bi-bi seed" and the count in "The ter-ter starting set
is large to hold"; each keeps only what a run under rule 1 shows.

- [ ] **Step 7: Full suite, then commit**

Expected: every test passes, output pristine.

```bash
git add -A src test docs ROADMAP.md
git commit -m "Build a dead-end complex only where its metabolite binds the conformation"
```

### Task 2: Rule 3, an inhibitor's complexes only bind and release

**Files:**
- Modify: `src/Enumeration/expansion_moves.jl` (`_dead_end_graph` and its docstring; the
  sentence of the docstring of `_expand_add_dead_end_regulator` on mirrored steps)
- Modify: `docs/src/identify/enumeration_engine.md` ("Mirror steps" under "Add a
  competitive inhibitor binding site", and the paragraph that begins
  "**Competitive-inhibitor binding stays at equilibrium.**")
- Test: `test/Enumeration/test_expansion_moves.jl`, and the files under "Fallout"

**Interfaces:**
- Consumes: `_is_plain_binding(c::CandidateMechanism, k::Int)`
  (`src/Enumeration/candidate_mechanism_type.jl`), unchanged.
- Produces: children whose every step between two inhibitor-bound forms is a plain
  binding. Tasks 3 and 4 write their expected children on that basis.

- [ ] **Step 1: Write the failing tests**

In `test/Enumeration/test_expansion_moves.jl`:

1. Replace "_expand_add_dead_end_regulator: inhibitor mirrors one half-reaction" by
   "_expand_add_dead_end_regulator copies no chemistry onto an inhibitor's complexes". On
   the parent that testset has today, assert the exact children, each written out, none
   holding `EBI_res_plusA_minusP <--> EIQ`.
2. In "_expand_add_dead_end_regulator: inhibitor never runs the net reaction" replace
   the loop's assertion and remove `n_half`:

```julia
c = _testhelper_candidate(k)
bound(f) = _testhelper_inhibitor_bound(k, f)
between = [j for (j, e) in enumerate(k.catalytic.steps) if bound(e.from) && bound(e.to)]
@test all(j -> EnzymeRates.Enumeration._is_plain_binding(c, j), between)
```

   with `k` each child, and rename the testset
   "_expand_add_dead_end_regulator: an inhibitor's complexes only bind and release". Its
   comment states the rule and its consequence (spec, rule 3).
3. In "_expand_add_dead_end_regulator on a merged iso ordered bi-bi" the child with I at
   `E` and `Eprime` holds no `EprimeI <--> EI`; in "Mechanism — dead-end sites on a
   Theorell–Chance step" the child with I at `EA` and `EQ` holds no
   `EAI + B <--> EIQ + P`. Rewrite the expected children and the comments.
4. A testset "_expand_add_dead_end_regulator on a ping-pong of two Theorell–Chance
   steps": parent `E + A <--> E_res_plusA_minusP + P`,
   `E_res_plusA_minusP + B <--> E + Q`, reaction `A[CX], B[N]` to `P[C], Q[NX]` with
   inhibitor I. Today's move gives three children, one of which copies both steps and
   fits 4 constants of which the data determine 3. Assert exactly three children, I at
   `{E}`, at `{E_res_plusA_minusP}` and at both, each written out with no step between
   `EI` and `EI_res_plusA_minusP`, and for each child
   `_testhelper_identifiable_rank(k) == _testhelper_fitted(k) == 4`.

- [ ] **Step 2: Run the file and see the four fail**

- [ ] **Step 3: Implement rule 3 in `_dead_end_graph`**

The loop over the parent's steps copies step `k` only if both its ends are sites and
`_is_plain_binding(c, k)`. Docstring: "each plain binding between two sites copied
between their complexes, in the binding's own group".

- [ ] **Step 4: Run the file and see them pass**

- [ ] **Step 5: Bring the fallout to the mechanisms now returned**

Expected `candidate_mechanisms` counts after this task, ordinary + iso: bi-bi with I
1,355 + 147; ping-pong bi-bi with I 1,548 + 523; bi-bi with I and J 15,323 + 1,827;
uni-uni with I 1 + 2. The testset "seed_mechanisms: a uni-uni substrate inhibits its iso
mechanisms" changes here: its two mechanisms lose `EprimeSmod <--> ESmod`; re-derive
what `seed_mechanisms` returns, pin it exactly with each mechanism's fitted count and
`_testhelper_identifiable_rank`, and rewrite the comment.

The trial run with rules 1 and 3 failed, beyond Task 1's list, in "Mechanism —
dead-end sites on a Theorell–Chance step", "the dead-end move drops an :OnlyI inhibitor
the inactive state cannot bind", the two testsets Step 1 replaces,
"_expand_add_dead_end_regulator on a merged iso ordered bi-bi" and "seed_mechanisms: a
uni-uni substrate inhibits its iso mechanisms", and again in "to_allosteric and
change_allo_state reach every irreducible version" and "catalytic moves on bi-bi to
depth 2: counts and both rules on every child" (populations with an inhibitor). Rewrite
any parent written by hand for another move that holds a copied iso step, chemistry step
or Theorell–Chance step between two inhibitor complexes.

- [ ] **Step 6: Rewrite the two docs passages**

"Mirror steps": a plain binding between two forms that hold the inhibitor is copied in
its own kinetic group; nothing else is, so an inhibitor's complexes change no
conformation and run no chemistry, and the enzyme never turns over with the inhibitor
bound. Remove the sentences on the half-reaction of a ping-pong mechanism and on the
two-site picture; `ROADMAP.md` holds that idea ("Ping-pong mechanisms whose two sites
act independently"). `ROADMAP.md`: retire "An inhibitor bound at free `E` and free
`Eprime` returns with the iso step's constants".

- [ ] **Step 7: Full suite, then commit**

```bash
git add -A src test docs ROADMAP.md
git commit -m "Copy only plain bindings onto an inhibitor's complexes"
```

### Task 3: Rule 2, an inhibitor competes with at least one substrate or product

**Files:**
- Modify: `src/Enumeration/expansion_moves.jl` (`_inhibitor_competition_patterns` and its
  docstring; the docstring of `_expand_add_dead_end_regulator`)
- Modify: `docs/src/identify/enumeration_engine.md` ("Add a competitive inhibitor binding
  site")
- Test: `test/Enumeration/test_expansion_moves.jl`, and the files under "Fallout"

**Interfaces:**
- Consumes: Task 2's rule (expected children hold plain bindings only).
- Produces: `_inhibitor_competition_patterns(sub_names, prod_names, existing_inhibitors)`
  returns every `(substrates, products, inhibitors)` with the substrates and products not
  both empty, in today's order with the empty set first in each list of subsets.

- [ ] **Step 1: Write the failing tests**

1. "_inhibitor_competition_patterns":

```julia
pats = EnzymeRates.Enumeration._inhibitor_competition_patterns(
    Set([:S]), Set([:P]), Symbol[])
@test Set(pats) == Set([(Set([:S]), Set{Symbol}(), Set{Symbol}()),
                        (Set{Symbol}(), Set([:P]), Set{Symbol}()),
                        (Set([:S]), Set([:P]), Set{Symbol}())])
@test length(pats) == 3
```

   and the counts `4 × 4 - 1 = 15` (bi-bi), `8 × 8 - 1 = 63` (ter-ter), `30`, `60` and
   `120` with one, two and three bound inhibitors. Add the exact set for the bi-bi
   reaction with one bound inhibitor `:J`, and assert that no pattern has both its
   substrates and its products empty.
2. In "_expand_add_dead_end_regulator on a merged iso ordered bi-bi": eight children, I
   at `E`, at `EA`, at `EprimeQ`, at `Eprime`, and the four pairs of one `E` form and
   one `Eprime` form, each written out; each fits 7 constants and has
   `_testhelper_identifiable_rank` 7.
3. A testset "_expand_add_dead_end_regulator places an inhibitor on one form of the
   ordered bi-bi": the ordinary ordered bi-bi (`E + A ⇌ EA`, `EA + B ⇌ EAB`,
   `EAB <--> EPQ`, `EQ + P ⇌ EPQ`, `E + Q ⇌ EQ`) with I has exactly six children, I at
   `{E}`, `{EA}`, `{EQ}`, `{E, EQ}`, `{EA, EQ}`, `{E, EA}`, each written out, each with
   6 fitted constants and rank 6.
4. In "Mechanism — dead-end sites on a Theorell–Chance step": the same six placements.
5. An allosteric parent (Review Focus 4): in "the dead-end move drops an :OnlyI
   inhibitor the inactive state cannot bind", extend the exact expected set with the
   one-sided placements, each in the states the move emits and `_inhibitors_bind`
   accepts.

- [ ] **Step 2: Run the file and see them fail**

- [ ] **Step 3: Implement rule 2**

`_inhibitor_competition_patterns` takes every subset of the substrates and every subset
of the products, the empty ones included, and leaves out the pair of two empty sets.
Docstrings of both functions: "at least one substrate or product".

- [ ] **Step 4: Run the file and see them pass**

- [ ] **Step 5: Bring the fallout to the mechanisms now returned**

Every exact child set of `_expand_add_dead_end_regulator` gains the one-sided
placements. Expected `candidate_mechanisms` counts, ordinary + iso: uni-uni with I 1 + 6
(the ordinary seed with `EI`, and each merged iso variant with I at `E`, at `Eprime` and
at both); bi-bi with I 1,623 + 273; ping-pong bi-bi with I 1,898 + 857; bi-bi with I and
J 20,799 + 4,707; ter-bi with I 65,030 + 15,995. Add the uni-uni set with I as an exact
pin of its seven mechanisms in `test/Enumeration/test_starting_mechanisms.jl`, each with
`_testhelper_identifiable_rank` equal to its fitted count.

The trial run with rules 1, 3 and 2 failed, beyond the earlier lists, in
"_inhibitor_competition_patterns", "Mechanism — bi-bi + I: variants", "Mechanism — a
copy whose complexes sort among the parent's forms", "Mechanism — ordered bi-bi with A
as its own inhibitor: three placements", "Mechanism — shared A group with abortive EAQ:
the gauge decides", "Mechanism — a second copy may share an older copy's composition",
"Mechanism — a copy's form hosts a copy that competes with its reactant", "Mechanism —
an inhibitor that competes with A binds the copy's form E(A*)", "Mechanism — a form that
holds only a copy has room for an inhibitor", "Mechanism — competing with B targets
where B binds, not where B* binds" (`test/Enumeration/test_expansion_moves.jl`),
"_hyperbolic_catalysis" (`test/Enumeration/test_candidate_mechanism_type.jl`),
"seed_mechanisms" and "candidate_mechanisms starts from seeds that bind every required
regulator" (`test/Enumeration/test_starting_mechanisms.jl`) and "identify_rate_equation"
(`test/test_identify_rate_equation.jl`, the row count of `initial_mechanisms.csv`; find
why it differs from `init_mechanisms` before changing anything there). The testsets with
a reactant's copy change again in Task 4: here, give each its exact children under rules
1 to 3 and keep its assertions; do not reshape it for rule 4. Rewrite the parents Task 1
left for this task.

- [ ] **Step 6: Docs**

"Add a competitive inhibitor binding site": the inhibitor competes with at least one
substrate or product and binds the forms where those bind, so on an iso mechanism it
binds `E` forms, `Eprime` forms or both, and on an ordinary mechanism it can bind one
form alone. `ROADMAP.md`: retire "A competitive inhibitor of an iso mechanism always
binds both conformations".

- [ ] **Step 7: Full suite, then commit**

```bash
git add -A src test docs ROADMAP.md
git commit -m "Let an inhibitor compete with a substrate alone or a product alone"
```

### Task 4: Rule 4, a reactant's copy binds no form that binds the reactant

**Files:**
- Modify: `src/Enumeration/expansion_moves.jl` (`_expand_add_dead_end_regulator` and its
  docstring)
- Modify: `docs/src/identify/enumeration_engine.md` (the sentences on a substrate or
  product declared as its own competitive inhibitor, under "Binding capacity" and "No
  redundant copy", and the sentence near "A uni-uni reaction whose substrate is also
  declared a competitive inhibitor")
- Test: `test/Enumeration/test_expansion_moves.jl`,
  `test/Enumeration/test_starting_mechanisms.jl`,
  `test/Enumeration/test_candidate_mechanism_type.jl`, and the files under "Fallout"

**Interfaces:**
- Consumes: `_forms_where_free(c, name, false)` (same file), unchanged: the forms where
  `name` is free on a productive step, in either direction of the step.
- Produces: for an inhibitor that is a substrate or product M, no placement holds a form
  of `_forms_where_free(c, M, false)`.

- [ ] **Step 1: Write the failing tests**

1. Rewrite "Mechanism — ordered bi-bi with A as its own inhibitor: three placements":
   the children are the copy at `{EQ}`, `{EA}` and `{EA, EQ}`, each written out, on the
   all-rapid-equilibrium parent, and the same three on the parent with `E + A <--> EA`
   (today that parent also gives the copy at `{E}`, 7 fitted constants of which the data
   determine 6). Each child fits one constant more than its parent and
   `_testhelper_identifiable_rank` rises by one.
2. A testset "a reactant's copy binds no form that binds the reactant" with three
   parents written inline:
   - `E + A <--> EA`, `EA + B <--> EQ + P`, `E + Q <--> EQ` with P as its own inhibitor:
     no child holds `EPmodQ`.
   - an ordered bi-bi with the dead-end complex `EAQ` (`EA + Q ⇌ EAQ`, `EQ + A ⇌ EAQ`)
     and A as its own inhibitor: no child holds `EAmodQ`.
   - the ping-pong bi-bi `E + A ⇌ EA`, `EA <--> EP_res_plusA_minusP`,
     `EP_res_plusA_minusP ⇌ E_res_plusA_minusP + P`,
     `E_res_plusA_minusP + B ⇌ EB_res_plusA_minusP`, `EB_res_plusA_minusP <--> EQ`,
     `EQ ⇌ E + Q` with A as its own inhibitor: exactly one child, the copy at
     `E_res_plusA_minusP`.
   Each with its exact children written out.
3. On the merged iso ordered bi-bi with A as its own inhibitor: exactly five children,
   the copy at `{EprimeQ}`, `{Eprime}`, `{EA}`, `{EA, EprimeQ}` and `{EA, Eprime}`, each
   with 7 fitted constants and rank 7.
4. Rewrite "seed_mechanisms: a uni-uni substrate inhibits its iso mechanisms": exactly
   two mechanisms, the two merged iso variants with `Eprime + S ⇌ EprimeSmod` alone;
   each fits 5 constants with rank 5; the comment says the rate equation has the S² term
   of substrate inhibition.
5. The same reaction with P as its own inhibitor (Review Focus 5): pin exactly what
   `candidate_mechanisms` returns.
6. On the bi-bi reaction with A as its own inhibitor, `candidate_mechanisms` holds a
   mechanism with exactly the steps `E + A <--> EA`, `E + P <--> EP`, `EA + Q ⇌ EAQ`,
   `EA + B <--> EP + Q`, `EP + A ⇌ EAmodP` (the copy competes with A itself and lands
   where neither A nor Q sits), with 7 fitted constants and rank 7. Write it inline with
   the kinetic groups the enumerator gives it.

- [ ] **Step 2: Run the two files and see them fail**

- [ ] **Step 3: Implement rule 4**

In `_expand_add_dead_end_regulator` the placements are per inhibitor. For an inhibitor
whose name is a substrate or product of `rxn`, each pattern's placement leaves out the
forms of `_forms_where_free(c, reg, false)`; the patterns are unchanged, and a placement
left empty is dropped as today. Docstring: one sentence stating the rule.

- [ ] **Step 4: Run the two files and see them pass**

- [ ] **Step 5: Bring the fallout to the mechanisms now returned**

About a dozen testsets of `test/Enumeration/test_expansion_moves.jl` between
"Mechanism — a copy whose complexes sort among the parent's forms" and "Allosteric
mechanism — free enzyme binds a copy in every conformation", and "_hyperbolic_catalysis"
in `test/Enumeration/test_candidate_mechanism_type.jl`, place a reactant's copy on a
form that binds the reactant. Each asserts a property of `_redundant_copy_groups` or of
the placement: keep every such property asserted, on a placement the move still makes
or, where the move makes none, on a candidate written by hand and passed to the function
itself. In the report, say for each testset which it was, and whether any placement the
move still makes is found redundant by `_redundant_copy_groups`.

Expected `candidate_mechanisms` counts, ordinary + iso: uni-uni with S as its own
inhibitor 0 + 2; bi-bi with A, and with P, as its own inhibitor 667 + 153; ping-pong
bi-bi with A as its own inhibitor 783 + 423.

The trial run with all four rules failed, beyond the earlier lists, in "Allosteric
mechanism — a copy new only in the inactive state is kept" and "Allosteric mechanism —
free enzyme binds a copy in every conformation".

- [ ] **Step 6: Docs and `ROADMAP.md`**

The three passages named under Files. `ROADMAP.md`: update "No declared reaction is
known to reach "no mechanism binds every required regulator"" with what test 5 of Step 1
found.

- [ ] **Step 7: Full suite, then commit**

```bash
git add -A src test docs ROADMAP.md
git commit -m "Keep a reactant's inhibitor copy off the forms that bind the reactant"
```

### Task 5: Measure, and bring the records up to date

**Files:**
- Modify: `ROADMAP.md`, `docs/src/developer.md`, `docs/src/identify/combinatorics.md`,
  `docs/src/identify/enumeration_engine.md`, `.claude/CLAUDE.md` only where a count or a
  testset name it gives is now wrong

**Interfaces:**
- Consumes: Tasks 1 to 4, committed.
- Produces: a report file with the readings below, for the maintainer.

- [ ] **Step 1: Search the records for what the four tasks left stale**

`grep` `docs/src`, `ROADMAP.md`, `README.md` and the comments of `src/Enumeration/` and
`test/` for each count that a task changed (420, 181, 571, 307, 136,544, 43,776, 73,004,
3,755, 2,207, 1,548, 2,352 and the others the task reports list), for
"mirror", "half-reaction" and "both conformations", and for the names of the testsets
that were renamed or replaced. Correct each to what the code does.

- [ ] **Step 2: Count undetermined constants in samples of the starting sets**

A scratch script, not committed: for the bi-bi and the ping-pong bi-bi reaction, each
plain, with inhibitor I, with A as its own inhibitor, and with regulator R at one or two
subunits, sample about 50 ordinary and 50 iso starting mechanisms
(`candidate_mechanisms`) and count those with
`_testhelper_identifiable_rank(m) < _testhelper_fitted(m)` (`test/testhelpers.jl`). The
spec gives the scratch copy's readings for the sets with an inhibitor.

- [ ] **Step 3: Read the guards' quantities on both Julia versions**

For "the enumeration holds and allocates a bounded number of bytes" and
"init_mechanisms on ter-ter with shared sites within its budgets": on Julia 1.13.4 and
on 1.11.9 (`julia +1.11`), the mean bytes an ordinary and an iso bi-bi starting candidate
holds, the bytes the bi-bi starting set and one expansion allocate, and the count, time
outside garbage collection and bytes of the ter-ter call. Do not change a bound; do
bring the readings that the two testsets' comments quote to these. The
report gives each reading beside its bound and the bound its existing formula would give
(3.5% above the mean held; 25% above the larger allocation of the two versions).

- [ ] **Step 4: Time the suite**

One full suite under `/usr/bin/time -v`: the test summary's time, the two processes'
test counts, and the peak resident memory. `main` took 10m54s; this branch took 11m46s
before Task 1.

- [ ] **Step 5: Update `ROADMAP.md` and build the docs**

"The full suite takes about 12 minutes…" and "The full suite peaks at about 3.4 GB…"
take Step 4's readings; "The ter-ter starting set is large to hold" takes Step 3's; a
new or updated entry records Step 2's counts where any is above zero. Build the docs
once, in the background (`flock /tmp/enzymerates-julia.lock timeout 2400 julia
--project=docs docs/make.jl`), and read its output: an `@example` block that prints a
count or a mechanism must still read right beside its prose. If the build does not
finish in 40 minutes, stop it and say so in the report.

- [ ] **Step 6: Full suite, then commit**

```bash
git add -A docs ROADMAP.md .claude/CLAUDE.md
git commit -m "Bring the docs and the roadmap to the rules for dead-end complexes"
```

Write the report to the path the controller gives: Step 2's table, Step 3's readings
beside their bounds, Step 4's readings, and every difference from an expected value of
this plan that the earlier task reports recorded.

---

After the final whole-branch review, the controller deletes the spec and this plan in one
commit (`git rm docs/superpowers/specs/2026-12-07-conformation-selective-dead-ends-design.md
docs/superpowers/plans/2026-12-07-conformation-selective-dead-ends.md`), as
`.claude/CLAUDE.md` asks of the pull request that implements a change.
