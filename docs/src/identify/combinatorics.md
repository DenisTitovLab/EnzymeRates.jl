# How many mechanisms? The combinatorics of enumeration

Even a simple enzyme has a surprising number of plausible mechanisms. The reason
is that a mechanism is built from several independent choices, and the counts
multiply. This page walks through those choices for an enzyme with two
substrates and two products, a bi-bi reaction, with concrete numbers. The point
is not the exact totals but how fast they grow, which is why
[`identify_rate_equation`](@ref) filters the search instead of fitting
everything.

## Binding order

Substrates can bind one after another in a fixed order, or in any order. Two
substrates give three arrangements: A first, B first, or either. Products leave
the same way, independently, so a bi-bi has 3 × 3 = 9 binding-and-release
skeletons. A third substrate raises the substrate side from 3 to 13, and a
ping-pong enzyme, which releases a product before the next substrate binds, adds
more skeletons on top.

Each skeleton also comes in an iso version ([Iso mechanisms](@ref)): the chemistry
leaves the enzyme in a second conformation, the products leave from it, and one more
step returns the free enzyme to the first conformation. A ping-pong skeleton comes in
three, with that step after its first half-reaction, after its second, or after both. A
mechanism without that step is *ordinary*.

## Dead-end complexes

An enzyme can bind a substrate and a product at the same time and get stuck: a
dead-end complex that sits off the catalytic cycle. Each pairing of a substrate
with a product may be allowed or forbidden, and every reactant must be
forbidden from at least one partner. For a bi-bi that gives 7 patterns of dead ends.
Together with binding order, that gives 55 ordinary bi-bi seeds, the simplest mechanisms
of the search, and 35,665 for a ter-ter reaction. The 55 falls short of
9 × 7 = 63 because patterns that add the same forms to a skeleton give the same
mechanism, and equivalent mechanisms are counted once. The iso versions give 5 bi-bi
seeds more. An iso version of a sequential topology binds the substrates on one
conformation and the products on the other, so it has no dead-end complex, and the 4
ordered ones are left out, since each fits a constant the data cannot determine
([The enumeration engine](@ref)).

The `shared_catalytic_site` keyword removes patterns a chemist already knows are
impossible, such as ATP and ADP occupying one site together.

## Merged and Theorell–Chance variants

Each seed also yields variants with its chemistry folded into the steps around
it. In a merged variant the last substrate binds straight into the
product-bound complex; in a Theorell–Chance variant one step takes up the last
substrate and gives off the first product. A variant is each smallest set of
kinetic groups made steady state that gives a mechanism whose rate needs every
substrate and every product and saturates in both directions. Some textbook
laws, the steady-state ordered and ping-pong laws among them, exist in the search
only through these variants. Seeds and variants together number 266 for a bi-bi
reaction: 239 ordinary (184 of them variants) and 27 iso (22 variants). When the
atoms allow a ping-pong cycle they number 339, 264 of them ordinary (62 seeds). A
ping-pong seed's rate at zero products ignores one substrate, so the search fits the
seed's flip children in its place, and the bi-bi starting set then holds 361
mechanisms. A uni-bi reaction gives 16 (7 ordinary, 3 of them seeds) and a ter-ter
reaction 269,917, or 70,297 when `shared_catalytic_site` pairs each substrate with one
product. A uni-uni reaction has its one ordinary seed and the two merged variants of its
iso version.

## Which forms share an affinity

A starting mechanism gives each metabolite one binding constant, whatever the
enzyme already holds. The search then asks whether the affinity for A changes
once B is bound, or once a product is bound. Each such question divides A's
binding steps into two groups with separate constants, and the questions
compose: A's affinity may depend on B alone, on P alone, or on both. For the
random-order bi-bi with dead ends, the search reaches 16 different ways of
sharing constants, from one constant per metabolite up to one constant per
binding step.

## Equilibrium or steady state

Each binding can be fast enough to sit at equilibrium, or slow enough that its
on and off rates both matter. The search flips groups of shared steps to steady
state, one group or several at a time, and each flip divides the enzyme's forms
into more regions that are in equilibrium among themselves. The number of ways
to divide the forms is the real count here: the random-order bi-bi with dead
ends has 9 enzyme forms and 1,434 distinct ways of partitioning them into
equilibrated regions. The number of steady-state variants grows with the number
of enzyme forms, which grows with substrates, products, and dead ends together.

## Competitive inhibitors

A declared competitive inhibitor competes with at least one substrate or product and
binds the enzyme forms where those bind, once for each distinct set of forms those give.
One inhibitor adds a median of seven variants per starting mechanism of
`A[C] + B[N] → P[C] + Q[N]` (4 to 15); a second inhibitor binds independently and
roughly doubles that. Each further inhibitor multiplies the count again.

## Allosteric regulation

Making an enzyme allosteric adds an inactive conformation. Every kinetic group may
then run in both conformations with the same constants, in both with different
ones, or in the active one only, a competitive inhibitor's binding also in the
inactive one only, and every regulator takes one of four states. With no regulator
declared, an ordinary bi-bi promotes to a median of 13 allosteric variants (7 to 27)
and an iso one, which has one more kinetic group, to 27 (12 to 56), counted once over
the 266 starting mechanisms of `A[C] + B[N] → P[C] + Q[N]`. Each regulator adds
variants of its own; two regulators may also share a site or sit at separate sites.

## Putting it together

The choices multiply. Binding order, dead ends and the iso versions give the 60 bi-bi
seeds, and their variants bring the starting set to 266; sharing structure,
steady-state detail, inhibitors, and allosteric states each multiply that by tens
to thousands. Fitting one equation takes about a second (see
[How long a fit takes](@ref)), but at those counts an exhaustive search of a bi-bi with one
regulator would still take far too long. The search therefore keeps only the promising
candidates at each parameter count, drops equations too dense to fit, starts
from fully regulated mechanisms when the regulators are known, and honors
`shared_catalytic_site`. See [Best mechanism selection](@ref) for those filters
and [The enumeration engine](@ref) for the moves that build the space.
