# Local manuscript review

The compiled manuscript is **10 pages**, in 11-point type with one-inch
margins. The main discussion runs through page 7. The density proof is
Appendix A, on pages 7–9; proof scope and references finish on page 10.

The title is *Uniform Hadamard constructions and their interval coverage*.
The manuscript leads with the positive construction, the count of distinct
orders in every fixed-ratio interval, and explicit formulas with arbitrarily
many independent source parameters. Its later limitation theorem concerns
only the stated source and product rules.

## How the proof works

1. The fixed finite ingredient consists of four matrices of order 2524.
   Their nonzero positions partition the whole matrix, and their cross
   products cancel. This ingredient is proved in the companion construction
   paper and has its own exact witness.
2. For every prime power q congruent to 1 modulo 4, Turyn supplies four
   smaller sign matrices with two precise norm identities. Spence's recurrence
   enlarges them by a factor q while preserving both identities. Tracking the
   two norms separately makes the unwanted all-one term cancel at every step.
3. Substitute those four matrices into the fixed design. The disjoint
   positions force every final entry to be a sign, and the cancellation
   identities give Gram matrix nI. The resulting order is
   n = 1262(q+1)q^r, for every nonnegative r.
4. To count distinct orders, first use only r=0 and prime q. That part is
   injective and the prime number theorem in the progression 1 modulo 4
   gives the exact leading term (lambda-1)N/(2524 log N). All other prime
   powers and later recurrence stages together add only O(sqrt(N) log N)
   possible parameters. Repetitions can only reduce this error; no assumption
   of an injective full parameterization is made.
5. The classical two-, four-, and twelve-input products yield a formula for
   any number k of independent sources. Their exact minimum power-of-two
   overhead is ceil(7(k-1)/11). The proof is a lower bound from cost per
   additional factor, followed by an explicit construction checking eleven
   possible remainders.

The same argument works with any separately verified design of type
(t,t,t,t), giving orders 2t(q+1)q^r and leading interval constant 1/(4t).
It does not assume that such designs exist for every t.

The limitation proof is separate. A fixed two-adic exponent bounds the
number of source factors. A bounded product of the sparse source sets
still supplies o(N) orders in [N,lambda N]. Finally the integers divisible
by a very large power of two occupy only a small fraction of the interval.
This proves density zero for the declared closure, including all Paley
inputs. It says nothing about nonexistence of other Hadamard matrices.

## Mathematical and language audit

The density-math side agent independently read the full manuscript and
confirmed the source induction, character sum, distinct-order asymptotic,
minimum-cost formula, and qualitative density proof. Its one suggested
attribution correction was applied. The optional quantitative density
bound was omitted from this first draft.

The text identifies the existing ingredients at their first use:
Cooper–Wallis substitution, Turyn starters, Spence recurrence, and the
Agayan–Sarukhanyan/Craigen–Seberry–Zhang/de Launey products. It does not
call these new multiplication laws, and does not infer a new finite-order
priority claim from a family formula. The companion paper already states
the uniform source theorem; this note develops its count and product
consequences. No global improvement over existing density or gap bounds
is claimed. Mark's result is identified as an external preprint.

The language audit replaced broad research positioning with the actual
matrix identities and the counting question. Each induction step explains
why the hypotheses matter. The main text does not carry finite witness
catalogues, search logs, private submission details, or a formalization
claim for these new arguments. The abstract gives concrete conclusions;
the limitations proof, the relative-density discussion, and the comparison with small-gap results are in an appendix. The manuscript was also scanned
for stock promotional phrases and checked for unresolved references and
overfull boxes. None remain. The first page was visually inspected after
compilation.

The finite arithmetic replay was run independently from this drafting
directory. The exact canonical module command in Appendix B was then run
successfully in the staging repository, and its focused suite passed all
11 tests. It checks the count as a set, parameter collisions, exact
powers of two, the leaf budget through 128, and the ceiling formula
through 256 leaves. These finite checks do not prove the prime-number
theorem or the asymptotic by experiment.

## Publication status

**Nothing has been created, changed, submitted, or published remotely.**
The requested future target is `hexagon:2611.00962v2`. A read-only public
API request returned HTTP 404; an unpublished reservation need not appear
in that public endpoint. Thus its ownership, editable draft, and version
status have not been verified. That response does not establish that the
reservation is unavailable.

Sasha's latest instruction requires explicit approval before any remote
write. This directory is a local review package only. No submission
credentials or private administrative preference file is included.
