# Issue 340: primary-source audit and a safe theoretical bridge

The issue proposes an all-size composition problem. It is a suitable
mathematical motivation for a theoretical programme, separately from the
finite order-2396 search. No causal or physical provenance claim is needed.

The current research README and exact diagnostic were pinned at commit
`346b9520efcbefa3ffe5605d7662624abb648ad1`. The issue itself links earlier
checkpoints `9fe9c5ad5f0254d4ad82a0df4f2390ad5a63d23b` and
`4dbce997a8fa39a900c71b6c4a024141c826a5bf`.

## What the quaternion source actually supplies

Bennett, Bright, Colinot and Nayak, arXiv:2601.22337v1 (29 January 2026),
Theorems 4, 5 and 9 identify perfect Q+-sequences with cyclic QT and
Williamson-type quadruples. Here Q+ is Q8 union qQ8, where
q=(1+i+j+k)/2. Left multiplication by q rotates this 16-element alphabet
to the 16 all-half-integral Hurwitz units P=qQ8 union q²Q8. A P-valued
quaternion Hadamard array of order n gives a real H(4n) by replacing each
entry u by 2L(u).

The cyclic restriction matters. Section 1.1 and Section 1.3 state that no
such cyclic Q+-perfect sequences exist at lengths 35, 47, 53 or 59. This
uses the paper's QT/Williamson-type equivalence and Fitzpatrick–O'Keeffe's
2023 theorem plus earlier exhaustive symmetric nonexistence results.
The original 2023 paper is Discrete Mathematics 346(12), 113615,
doi:10.1016/j.disc.2023.113615, Theorem 1.1 and Corollary 1.2. Its publisher
redirect was inaccessible, but the author-uploaded full text and the 2026
primary paper both state the precise corollary. It has not been re-proved
or recomputed in this audit.

The 2026 appendix supplies the literal Q+ sequences `x+JJ+` and `YJ+--+J`
of lengths five and seven. Consequently a universal product that remained
a P-valued perfect array on the direct-product group would fail: C5 x C7
is C35, where no such sequence exists. This does not exclude H(140),
arbitrary non-group-developed quaternion matrices, or larger outputs.

## A literal raw-product obstruction for scalar descent

The adjacent standard-library script `replay_literal_product.py` verifies
every exact quaternion correlation of those two published sequences,
their rotations into P and their raw product on C5 x C7. The raw product
is perfect over the full Hurwitz-unit group and uses twelve symbols,
five sparse and seven half-integral.

Its actual used palette contains the relation x+y=z with coordinates
multiplied by two:

    x=(-1,-1,-1,-1), y=(0,0,2,0), z=(-1,-1,1,-1).

Any fixed real-linear scalar map would send this relation to
Phi(x)+Phi(y)-Phi(z)=0. If each image were a sign block, every coordinate
on the left would be odd, a contradiction. Thus dimension enlargement
alone cannot flatten this actual raw-product palette through a fixed
linear scalar map, in any output dimension. This is an application of
the existing odd-vanishing-sum obstruction in Butson Towers. It does not
exclude maps retaining the two separate input symbols, nonlocal mixing,
or position-dependent transformations. This audit makes no novelty claim.

The external `verify_triality.py` was also replayed. It passed the 1,152
lattice cases, its square-minus-identity and order-three controls, and the
phase-grid diagnostic. That is a replay of the finite diagnostic, not an
independent verification of the entire all-size written proof or a Lean
kernel check.

## The tempting eight-dimensional product is already classical

For a P-valued quaternion array, the complex representation chi gives
(1+i)chi(Q) in BH(2n,4). Tensoring two such sources and realifying gives
H(8nm). A periodic T-matrix doubling of a QT quadruple gives the same
order through the established orthogonal-design route. The latter
construction produces periodic T-matrices, not necessarily aperiodic
T-sequences.

This H(8nm) conclusion adds no existence coverage beyond the general
Agayan–Sarukhanyan product: arbitrary H(4n) and H(4m) already suffice.
Moreover, the repository already uses that binary rule in
`current_source_preflight.py` and its lower-order-search audit. It must
not be described as a new quaternionic construction or as the first
application of that rule here.

## Pinned product rules with no extra source restrictions

All parameters below are positive integers. Inputs can repeat, and no
coprimality, parity, regularity, circulant or Williamson assumptions are
required beyond existence of the stated real Hadamard matrices.

| Inputs | Output | Primary proof read |
| --- | --- | --- |
| H(4a), H(4b) | H(8ab) | de Launey 1993, Section 2; Seberry–Yamada 1992, Lemma 2.4, p.443 |
| H(4a), H(4b), H(4c), H(4d) | H(16abcd) | Craigen–Seberry–Zhang 1992, Theorem 1, p.319; de Launey 1993, Section 2 |
| Twelve H(4a_i) | H(512 product a_i) | de Launey 1993, unnumbered theorem, Section 3, p.125 |

The original four-input paper was inspected visually. Its two lemmas
construct an orthogonal pair and two disjoint weighing matrices from
arbitrary Hadamard inputs. Section 2 of de Launey also gives brief proofs.
For example, divide H(4a) into four column blocks H1,...,H4 and H(4b)
into four row blocks K1,...,K4. Then

    A=((H1+H2) tensor K1 + (H1-H2) tensor K2)/2,
    B=((H3+H4) tensor K3 + (H3-H4) tensor K4)/2

are sign matrices of order 4ab with AA^T+BB^T=8abI and AB^T=0.
The matrix [[A,B],[-B,A]] gives H(8ab). From an analogous pair C,D,
the matrices (C+D)/2 and (C-D)/2 are disjoint weighing matrices; plugging
them into A tensor W + B tensor Z yields the four-input order. These
operations use whole row/column blocks and retain separate channels,
which is why they are outside the fixed entrywise 4x4 rule of issue 340.

The twelve-input primary theorem also constructs an orthogonal pair of
order 256 product a_i. Its paper offers this specific improvement over
the two-/four-input rules, not a general arbitrary-arity theorem.
This is a bounded literature audit, not an exhaustive claim that no
other known products improve a particular parameter. The general
asymptotic existence literature is separate.

## A legitimate all-parameter corollary for our sources

For any list of existing source orders H(4a_i), let c(1)=0 and compute

    c(r)=min(1+c(r-1), 2+c(r-3), 7+c(r-11)),

using only valid indices. The three primary rules prove

    H(2^(c(r)+2) product_i a_i).

This minimizes the exponent among compositions of exactly these three
rules; it does not assert global optimality. It concerns existence, not
matrix equivalence. Repeated inputs and extra Sylvester doublings give
unbounded explicit families.

Our established uniform source theorem has

    a(q,s)=631 ((q+1)/2) q^s,

for prime powers q=1 mod4 and s>=0. Substitution gives a multiparameter
existence theorem for arbitrary lists of q_i and s_i. The binary-only
special case is

    H(2 * 631^r product_i (q_i+1) q_i^s_i).

For r=4, the four-input rule improves this by a factor of two to

    H(631^4 product_i (q_i+1) q_i^s_i).

For r=12 the twelve-input rule gives exponent nine on product a_i,
where the binary-/four-input rules give exponent ten. These are derived
classical closures of our source theorem. They must not be counted as
newly invented product constructions, and no claim that every output
order is new follows. The 49 finite novelty labels and 17 selected
families need not change merely because their closure is stated.

## Primary URLs

- Issue and scope: https://github.com/1337isnot1337/solved-conjectures/issues/340
- Perfect sequences: https://arxiv.org/html/2601.22337v1
- Original four-input product: https://documents.uow.edu.au/~jennie/WEBPDF/168_1992.pdf
- Two/four/twelve primary proof: https://ajc.maths.uq.edu.au/pdf/7/ocr-ajc-v7-p123.pdf
- Construction survey: https://arxiv.org/html/2610.27175v1
- Seberry–Yamada chapter: https://documents.uow.edu.au/~jennie/WEBPDF/175_1992.pdf

The manifest records versions, hashes and the exact theorem locations.
