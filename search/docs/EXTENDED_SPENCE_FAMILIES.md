# Eight additional explicit Spence-source families

The exact T631 coefficient design and the classical Turyn and Spence
constructions give the uniform mathematical existence statement

\[
H\bigl(1262(q+1)q^r\bigr),\qquad
q\equiv1\pmod4\text{ an odd prime power},\quad r\ge0.
\]

The source construction is classical. The additional claims concern the
listed output-family specializations, whose priority and first-order status
are assessed separately in the dated manuscript inventory. This uniform
statement subsumes the fixed-parameter Spence families and contributes no
additional family to the explicit family count.

The implementation and static certificate add these eight fixed parameters:

| q | Source order at r=0 | Hadamard order family |
|---:|---:|---:|
| 25 | 13 | 32812 · 25^r |
| 73 | 37 | 93388 · 73^r |
| 157 | 79 | 199396 · 157^r |
| 181 | 91 | 229684 · 181^r |
| 193 | 97 | 244828 · 193^r |
| 233 | 117 | 295308 · 233^r |
| 10301 | 5151 | 13001124 · 10301^r |
| 30757 | 15379 | 38816596 · 30757^r |

Together with the previously retained eight Spence families and one cubic
family, this gives seventeen explicit families. Their existence proof covers
every stage; it does not assert priority or novelty of every member. In
particular some first expanded orders have classical independent constructions.
The frozen Lean archive covers the original nine families. The current
checkout also verifies the general quadratic-character starter and its
iteration over every finite field of the stated size.
[Prime-power proof](../../formal/ButsonTowers/FieldSpence.lean)
· [Current proof inventory](FORMALIZATION.md)

## Strong source proof

The classical Turyn theorem provides symmetric circulants
\((X+I,X-I,Y,Y)\) of order \(w=(q+1)/2\) for every odd prime power
\(q\equiv1\pmod4\). Its Williamson norm gives \(X^2+Y^2=qI\).
Reorder the four components to \((D,E,F,G)=(Y,Y,X+I,X-I)\). Then

\[
M_0=(D-E)^2+(F-G)^2=4I,\qquad
P_0=(D+E)^2+(F+G)^2=4qI.
\]

For the symmetric Paley core \(Q\), \(Q^2=qI-J\), \(QJ=0\).
Apply the classical Spence transform to each ordered pair \((A,B)\):

\[
U=(A-B)/2,\quad V=(A+B)/2,\qquad
(A',B')=(U\otimes J+V\otimes(Q+I),\;
U\otimes J+V\otimes(Q-I)).
\]

The half-sum and half-difference have disjoint entry supports, so every
resulting entry is a sign. Commutativity and symmetry are inherited. The
strong norms satisfy

\[
M_{r+1}=P_r\otimes I,\qquad
P_{r+1}=qP_r\otimes I+(qM_r-P_r)\otimes J.
\]

Thus \(M_r=4q^rI\), \(P_r=4q^{r+1}I\), and the sum of four
component squares is \(4wq^rI\). The exact T631 coefficient design gives
the stated Hadamard order \(2524wq^r\) with sign entries. The proof uses
no extra prime condition at later stages.

Primary sources: the general symmetric-circulant Turyn input appears in
Theorem 2 and Lemma 1 on printed page 352 of
[Seberry and Balonin (2017)](https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf).
The strong recurrence is the classical construction in
[Spence (1977), Theorem 4](https://doi.org/10.1017/S1446788700020255).

## Scalar algebra and reconstruction

Write q=p^e and w0=(q+1)/2. At every stage the scalar algebra is
`Q[G]`, where `G=C_w0 x (C_p)^(e*r)`. Since p is coprime to w0,
its complete cyclotomic decomposition has, for each divisor d of w0,
one factor `Q(zeta_d)` and `(q^r-1)/(p-1)` factors `Q(zeta_(dp))`.
At r=0 the latter multiplicity is zero. The total rational dimension is
`w0*q^r`; no factor is discarded.

The involution inverts every group element and conjugates each field
factor. The normalized regular trace is the identity coefficient, or
`1/|G|` times the sum of all field traces with their full multiplicities.
It gives metric `I_|G|` in the inverse-group basis. The action is
`rho(f)[i,j]=f[j-i]`, using componentwise subtraction, and conjugation
becomes transpose. Complete Fourier evaluation and inverse reconstruction
retain the full group algebra, including zeros in individual field factors.

The weighted source has order 2524 and Gram scale `2524*|G|`. Its actual
palette consists of signed copies of the four verified group polynomials;
it is not asserted to be a Butson matrix over a root alphabet. The literal
regular-action images are sign group-circulants. Disjoint coefficient-design
supports therefore give final signs and equal endpoint order and Gram scale
`2524*|G|`. The [scalar record](../../certificates/scalar-lift/extended-spence-families-20261128/scalar-reconstruction.json)
retains the all-stage formulas and every field factor at stages 0, 1 and 12
for all eight parameters. Its [replay](../../certificates/scalar-lift/extended-spence-families-20261128/scalar-reconstruction.py)
checks all finite factor dimensions without constructing a dense endpoint.

## Retained executable data

The module executes the eight fixed parameters above. The certificate retains
the literal four starter rows, their hashes, the literal Paley character rows,
complete exact base checks, the induction proof and six independently replayable
first expansions. It does not treat the finite verification as a proof of the
uniform prime-power input theorem.

For prime q, write \(\mathbb F_{q^2}=\mathbb F_q[\alpha]/(\alpha^2-d)\),
\(g=c+\alpha\), and \(g^{(q+1)/2}=\delta\alpha\). The retained choices are:

| q | d | c | delta |
|---:|---:|---:|---:|
| 73 | 5 | 4 | 22 |
| 157 | 2 | 6 | 86 |
| 181 | 2 | 2 | 180 |
| 193 | 5 | 7 | 146 |
| 233 | 3 | 3 | 85 |
| 10301 | 2 | 6 | 2885 |
| 30757 | 2 | 6 | 27180 |

For q=25 the source is retained WT13, with channel signs (-1,+1,-1,-1).
The Paley core uses \(\mathbb F_5[\beta]/(\beta^2-2)\), labels a+5b and
componentwise subtraction. Integer subtraction modulo 25 is not the field's
additive operation; the tests explicitly detect that error.

For prime parameters the module verifies every cyclic Gram coefficient using
exact integer NTT and a strict residual bound. Symmetric circulant structure
then implies the full matrix identities. It allocates no dense starter or
Paley matrix. The only dense Paley check is the 25 by 25 composite-field case.

## Finite replay scope and cost

The six records in `first_expanded_members`, selected by q, are:

| q | Source order at r=1 | Endpoint order |
|---:|---:|---:|
| 25 | 325 | 820300 |
| 73 | 2701 | 6817324 |
| 157 | 12403 | 31305172 |
| 181 | 16471 | 41572804 |
| 193 | 18721 | 47251804 |
| 233 | 27261 | 68806764 |

Each record proves all three exact group-ring norms at every group coefficient,
records the complete coefficient-row hash and concludes the full endpoint Gram
algebraically from the unchanged T631 design. Entry samples are supplementary;
no dense endpoint is allocated. Finite-order novelty is never inferred by this
code. The two largest q values have complete exact base verification and the
all-stage proof, plus stage-12 entry controls; their first-expanded sources
are not materialized or included in the finite replay inventory.

`finite_member` rejects transform volume above 2^23 or an insufficient integer
residual bound before allocating coefficient rows. `ExtendedSpenceSource`
supports exact entries using O(r) recurrence steps. A cold q=30757 base check
took 0.108 CPU seconds and 51,920,896 bytes peak RSS in the retained benchmark;
its starter and Paley NTT lengths were 32768 and 65536. The benchmark is
environment-specific evidence of the bounded base cost.

Run the module with `--output PATH` to regenerate its certificate. `--q Q --r R
--entry CHANNEL ROW COLUMN` gives an exact source entry. Regeneration is
deterministic for unchanged source files. Run `search/tests/test_extended_spence_families.py`
for static-certificate, composite-field, complete finite-norm, corruption,
resource-bound and implicit-entry controls. Old family parameter dictionaries
and source files remain unchanged.
