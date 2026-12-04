# The global sampling target is one fourth-moment parameter

Let v=4m−1, r=2m−1 and λ=m−1, with m≥2. Matrices are binary v×v
matrices with all row and column sums r. No symmetry is imposed on a
matrix. Permutation invariance below refers only to random relabeling.

## An exact four-cycle formula

For distinct rows i,j write Lij for their intersection size. Exact
column margins give

    sum_{i≠j} Lij = v r(r−1) = v(v−1)λ.

Let C4(G) count unordered all-one 2×2 rectangles, equivalently four-cycles
in the associated simple bipartite graph. Then

    C4(G) = sum_{i<j} binom(Lij,2),
    E(G) = 4 C4(G) − v(v−1)λ(λ−1).

This follows by expanding E=sum_{i≠j}(Lij−λ)² and using
L²=L+2 binom(L,2). Thus the desired graph has the smallest possible
four-cycle count, with every row intersection equal to λ. This is a
global extremal requirement, not just a low average edge correlation.

Randomly and independently relabel rows and columns of any sampling law.
This changes neither energy nor margins. Let

    p4 = E[G11 G12 G21 G22],
    p4* = λ(λ−1) / [v(v−1)].

Then, exactly,

    E[E(G)] = v²(v−1)² (p4 − p4*).

The rigidity-gap certificate therefore asks for the single bound

    p4 < p4* + Δm/[v²(v−1)²],
    Δm = 4(sqrt(m+1)−1)².

The allowed excess is asymptotic to 1/(64m³). Equivalently, a uniformly
chosen pair of distinct rows must have intersection variance below
Δm/[v(v−1)] ~ 1/(4m). This quantifies the precision needed from a
globally defined sampler. Ordinary first- and second-moment balancing
does not reach this conclusion.

## What the lower-order tensor already knows

After random row and column relabeling, every entry-product moment of
degree at most three is fixed by v and r, independently of the sampled
matrix. At degree four all these moments depend on one free parameter,
which can be taken to be p4.

Here is a short proof. A product of distinct entries specifies a simple
bipartite graph. Before injectivity is imposed, a forest with e edges
and c connected components has v^c r^e homomorphisms into an r-regular
bipartite graph with v vertices on each side. This follows by choosing
one root per component and then one of r neighbors along every tree
edge. Inclusion–exclusion over identified vertices within each side
recovers injective counts. Up to three edges every resulting simple
quotient graph is a forest. With four edges the only additional graph
is the four-cycle, whose homomorphism count is

    tr((GGᵀ)²) = r⁴ + (v−1)m² + E(G).

Thus cubic moment control cannot distinguish a Hadamard core from any
other regular core after relabeling. The fourth-order rectangle statistic
is the first quantity that can do so.

For example, the full covariance tensor is already fixed and positive
semidefinite for every such law. With Q=I−J/v it is

    Cov(Gij,Gkl) = r(v−r)/(v−1)² · Qik Qjl.

Its positivity therefore cannot distinguish a zero-energy design from
an arbitrary regular core either.

## An explicit ideal two-row law, for every m

Make a two-row binary matrix whose column types 11,10,01,00 occur
respectively m−1,m,m,m times, and randomly permute its columns. Both
rows have weight r and their intersection is exactly λ. For two distinct
ordered columns of types a,b, their probability is

    c_a (c_b − 1_{a=b}) / [v(v−1)].

These 16 probabilities are nonnegative, sum to one, and are invariant
under transposition of the 2×2 block. They give precisely p4*. Hence
there is no local 2×2 probability inconsistency at the ideal value for
any m≥2.

Each literal pair can separately be completed to a full regular binary
matrix. The remaining column demands are r−2,r−1,r, lie between 0 and
v−2, and sum to (v−2)r. The constant-in-each-column fractional matrix
with entries demand/(v−2) has those margins and entries in [0,1];
integrality of the bounded transportation polytope supplies a binary
completion. Such a completion need not make the other row pairs ideal.

The unresolved step is a simultaneous coupling: v random r-subsets of
a v-set, with the displayed two-row law for every pair. If this law has
a v-row extension, all pairs have intersection λ almost surely and a
Hadamard matrix follows. Column regularity is automatic: GGᵀ=mI+λJ
is nonsingular, G1=r1, and G(Gᵀ1−r1)=0. Conversely, random relabeling
of one Hadamard core realizes exactly this two-row law. Thus this full
extension question is equivalent to existence; local positivity alone
does not answer it.

## Exact replay and scope

Run `python -O -m theory.code.signed_birkhoff_moments --output /tmp/game-moments.json`. The standard-library replay checks
the rectangle identity on 22 regular cyclic controls, three known
Sylvester cores, and the complete ideal 2×2 laws for m=2,...,12. The
formulas above prove the statements for every m≥2.

The stronger local symbolic audit remains exploratory and is not an input
to these proofs. No general Hadamard existence theorem follows from the
local laws. The [research review](../docs/RESEARCH_REVIEW.md) states the remaining
full-matrix sampling target.
