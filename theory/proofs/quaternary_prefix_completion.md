# Completing five missing quaternary Hadamard rows

Let \(N\) be even. Suppose \(A\) has \(N-d\) rows of length \(N\),
entries in \(\{1,i,-1,-i\}\), and \(AA^*=NI_{N-d}\). Expand a row \(z\)
to the real sign row \(x(z)\) whose \(j\)th pair is the real and
imaginary parts of \((1+i)z_j\). Include both \(x(z)\) and \(Jx(z)\),
where \(J(u,v)=(-v,u)\) on each coordinate pair. Call the resulting
real matrix \(P\). It has width \(n=2N\) and \(PP^{\mathsf T}=nI\).

* With at most three quaternary rows missing, every such \(A\) completes.
* With four or five missing, \(A\) completes **if and only if** \(P\)
  has an ordinary real Hadamard completion. At four, one may decide
  this by checking for an all-odd integer vector in \(\ker P\).
  At five, there are at most 256 choices to test for the first new
  row, up to multiplication by a fourth root of unity.

The ten missing real rows at \(d=5\) may all be filled in pairs even
if the ordinary completion we start with has no visible pairs among
its last ten rows. The theorem requires the stated orthogonal prefix
at the prescribed width.

## How to add a pair

Every real sign row \(x\) decodes to a unique quaternary word. Since
the row space of \(P\) is invariant under \(J\), so is its orthogonal
complement. Thus a sign row perpendicular to \(P\) always supplies
two perpendicular rows \(x,Jx\). Their complex word is perpendicular
to every row of \(A\), since the two real dot products give the real and
imaginary parts of the Hermitian product, up to sign and a factor of two.

With at most six real rows missing, Verheiden's seven-row theorem
provides an ordinary completion. Take one row from it, append its
pair, and repeat. At eight missing real rows, the same argument works
as soon as one eligible sign row exists. The eight-row criterion says
that an all-odd integer null vector already suffices.
[Verheiden, Chapter IV](https://thesis.caltech.edu/2899/) ·
[Eight-row criterion](eight_row_completion.md)

## What a real completion gives at any deficiency

Let \(d\ge2\), assume a real completion is given, and write its
\(k=2d\) missing rows as \(v_1,\ldots,v_k\). They form an orthogonal
basis for the \(J\)-invariant complement, each of squared norm \(n\).
The integer matrix \(S_{ij}=\langle Jv_i,v_j\rangle\) is skew and
satisfies \(SS^{\mathsf T}=n^2I_k\) by expansion in this basis.

For a fixed \(i\), divide the off-diagonal entries of row \(i\) of \(S\)
by their positive gcd \(g_i\). If a normalized entry at \(s\) is even,
pick another, at \(t\), that is odd. The integer vector
\[
             (S_{it}/g_i)v_s-(S_{is}/g_i)v_t
\]
has all entries odd. It is perpendicular to \(P,v_i,Jv_i\).
This includes the case \(S_{is}=0\). Thus appending the pair of \(v_i\)
leaves an odd null vector whenever these normalized entries have mixed
parities.

There are at most two exceptions, and there are none unless \(d\equiv1
\pmod4\). Indeed, if all \(k-1\) normalized entries are odd, their
squared sum is \((n/g_i)^2\). A rational number with integral square
is integral, so \(n/g_i\) is an odd integer. Reduction modulo eight
now gives \(k-1\equiv1\pmod8\). For each exceptional row, row \(i\) of
\(S+nI_k\) divided by \(g_i\) therefore has all entries odd.
The rows so obtained are perpendicular because \(S\) is skew and
\((S+nI_k)(S+nI_k)^{\mathsf T}=2n^2I_k\).
In length \(k\equiv2\pmod4\), there cannot be three mutually
perpendicular all-odd integer rows. Reduce their entries to signs
modulo four. Orthogonality requires odd Hamming distance for each
pair, whereas the three distances have even sum.

At \(d=5\) we can choose at least eight of the ten real rows for this
first pair. Each leaves eight missing real rows and an odd null
vector. The four-row result fills them in quaternary form. For larger
\(d\), the parity argument still gives the odd vector, while the
eight-row finishing theorem applies specifically at \(d=5\).

## A direct test at the orders \(4\bmod8\)

Suppose \(N\equiv2\pmod4\) and \(d=5\). Let \(p\) be the coordinatewise
product of all rows of \(P\), and write \(q_j(x)=x_{2j-1}x_{2j}\).
Then a completion exists precisely when some eligible sign row \(x\)
makes the product of the rows of \(P,x,Jx\) nonconstant.

Sufficiency follows from the nonconstant-product criterion at eight
missing real rows. For necessity take an ordinary completion and consider
its ten missing rows. Each prescribed row pair contributes \((-q_j,q_j)\)
on coordinate pair \(j\), and there are \(N-5\) such pairs of rows, an odd
number. Thus a candidate leaving a constant product must satisfy
\(q_j(x)=\sigma p_{2j-1}\) for every \(j\), with one global
\(\sigma\in\{1,-1\}\). For fixed \(\sigma\) the first entries of the
coordinate pairs determine the row, and the dot product of two such
rows is twice the dot product on their first entries. At length
\(N\equiv2\pmod4\), at most two sign words can be mutually orthogonal.
At most four of the ten completing rows give a constant product.
[Nonconstant column products at deficiency eight](eight_row_completion.md#the-residual-columns)

To list candidate complex rows, choose \(d\) coordinate pivots of the
complex nullspace. Their values determine the whole word. Fix the
first pivot to 1 by a common phase, then try the \(4^{d-1}\) assignments
on the others. In real coordinates put \(K=nI-P^{\mathsf T}P\).
Its columns occur in pairs related by \(J\), up to sign. The span
of any initial sequence of whole pairs is \(J\)-invariant. Each new
pair therefore adds zero or two independent columns, since \(J^2=-I\)
has no real eigenvector even on the quotient. The ordinary column
pivots of \(K\) consequently form \(d\) whole pairs. If their indices
are \(D\), then \(K_{DD}\) is nonsingular and each eligible row is
\(x_D K_{DD}^{-1}K_{D,:}\), since \(K/n\) projects onto the nullspace.
The construction below checks the interpolated entries and returns
the completed exponent matrix. At \(d=5\) the preceding product test suffices for
\(N\equiv2\pmod4\). For other even \(N\) the odd-kernel test after
appending each candidate also decides the question.
[Exact construction](../code/quaternary_prefix_completion.py) ·
[Positive and negative controls](../tests/test_quaternary_prefix_completion.py)

The obstruction at four missing rows occurs already at width six.
Take the two rows \((1,1,1,1,1,1)\) and \((1,1,1,-1,-1,-1)\), and
call the pair \(B\). A further row would have to sum to zero on each
triple. An odd number of Gaussian units cannot sum to zero, as each
is 1 modulo \(1+i\). At five missing rows an eligible row can still
lead to failure. Take a quaternary Hadamard matrix of order six,
omit a row \(h\), and call the other rows \(U\). Stack
\([U\ U]\) above \([B\ {-B}]\). For an eligible word \((x,y)\),
\(x+y=\alpha h\) for some complex number \(\alpha\). After entrywise
division by \(h\), all coordinate sums are the same sum of two
Gaussian units. If \(\alpha=0\), eligibility would give \(Bx^*=0\).
If \(|\alpha|=\sqrt2\), the two units at each coordinate are a fixed
pair in either order, so \(x-y\) is a nonzero scalar times a Gaussian
unit word perpendicular to \(B\), again impossible. If \(|\alpha|=2\),
the only possibilities are common phase multiples of \((h,h)\).
Thus this seven-row prefix of width twelve has exactly one eligible
complex line and cannot complete.

## How many exact choices suffice at five or six missing rows?

Assume throughout this section that \(N\equiv2\pmod4\), with the first
row and column normalized to ones. An *eligible line* is a fourth-root
word orthogonal to the prefix, up to a common fourth root. Use its
unique representative with first coordinate one. The mask of a row
records its imaginary entries. Write \(S\) for the binary sum of the
retained masks, keeping the zero first coordinate.

At four missing rows the prefix completes exactly when \(S\ne0\).
Indeed the product of the two expanded rows arising from a word
with mask \(a\) has physical coordinate pair
\((-(-1)^{a_j},(-1)^{a_j})\). The number of retained complex rows
is even, so the product of the expanded prefix has coordinate pairs
\(((-1)^{S_j},(-1)^{S_j})\). The first pair is positive. Hence the
product is nonconstant exactly when \(S\ne0\). Apply the real
eight-row criterion and the four-row pairing argument above. In
particular, independent retained nonfirst masks suffice.
[Eight missing real rows at orders four modulo eight](theta_lattice_completion.md#eight-missing-rows-at-every-order-4bmod-8)

**Five missing rows.** Every prefix has at least one eligible line.
It completes exactly when it has at least two. In the failure case
its unique line has mask \(S\). In the completion case at least five
different eligible masks occur, each extending the prescribed masks
to an independent list.

For existence of the first line, apply the projected-lattice result
to the real expanded prefix. Its residual space has dimension ten.
The positive integral unimodular lattice constructed there is either
\(\mathbb Z^{10}\) or \(E_8\perp\mathbb Z^2\). In either case a unit
pairs oddly with every residual column because the columns are
characteristic. The sum of the squared pairings is \(2N\) by the
residual frame identity. All \(2N\) pairings must therefore be signs.
They give a real sign row perpendicular to the prefix, whose quarter
turn is also perpendicular. Decoding gives one eligible complex line.
[Projected lattice and the rank-ten classification](theta_lattice_completion.md#eight-to-eleven-missing-rows)
· [Elkies, classification through rank eleven, p. 3](https://people.math.harvard.edu/~elkies/M272.19/sep04.pdf#page=3)

Any eligible line with mask \(a\ne S\) leaves four missing rows with
nonzero mask sum, so it completes. Suppose two distinct eligible
lines both have mask \(S\), and choose their dephased words \(z,w\).
Their Hermitian product is real since their masks coincide. Thus
\(x(z)\) and \(Jx(w)\) are perpendicular real sign rows. If \(p\) is
the product of the doubled prefix, the odd number of retained complex
rows gives \(p_{2j-1}=-(-1)^{S_j}\), \(p_{2j}=(-1)^{S_j}\).
Consequently \(p\,x(z)=Jx(z)\) entrywise. After adjoining
\(x(z),Jx(w)\), the new column product equals \(Jx(z)\,Jx(w)\).
It is nonconstant because the two words are on different lines.
The rank-eight criterion now gives a real completion. The five-row
pairing theorem above turns this into a quaternary completion.
Conversely the five missing rows in any square completion are
eligible, with different masks. Their masks extend the retained
ones independently because every proper sublist of the nonfirst
masks of a full matrix is independent.
[Mask independence](quaternary_sign_lifts.md#extending-the-imaginary-supports)

There is also a sufficient test requiring only linear algebra.
Multiply column \(j\) of the prefix by \(i^{-S_j}\) and stack the
real and imaginary parts of the resulting matrix. A line with mask
\(S\) would give a sign vector in the real kernel of this stack.
Full column rank, over the rationals or modulo an odd prime, excludes
this possibility. The guaranteed eligible line then completes.

**Six missing rows.** Join two eligible lines by an edge when they
are perpendicular. The prefix completes exactly when a vertex has
at least two neighbors. A graph from a noncompletable prefix is
therefore empty or a disjoint union of edges. To see this, append
any vertex \(z\). Its neighbors are precisely the eligible lines
at the resulting five-row deficit. There is at least one, and two
suffice for completion. Conversely any full completion supplies a
clique of size six.

Suppose the retained masks are independent. Then \(S\ne0\). In the
failure case the unique neighbor of a vertex of mask \(a\) has mask
\(S+a\), by the five-row conclusion. Hence the exact candidate
counts in the two classes \(a,S+a\) agree for every \(a\). An imbalance
between any such classes, or an odd total number of eligible lines,
certifies completion without testing pairwise inner products.
At any deficit \(d>6\), applying the same criterion after \(d-6\)
mutually orthogonal eligible choices certifies completion if their
common eligible neighbors contain a vertex with at least two neighbors
in this common set. Conversely, a completion supplies such a choice.

At width ten both obstructions can actually occur. In each line of
the table prepend the all-ones row. A string records the exponents
of the fourth roots in a further row.

| Further prescribed rows | Missing rows | Exact eligible lines |
| --- | ---: | ---: |
| `0211113333 0132202200 0320022210` | 6 | 0 |
| `0211113333 0132202200 0323012120` | 6 | 14 |
| `0211113333 0132202200 0323012120 0123133012` | 5 | 1 |

The second prefix has a six-clique. Appending `0123133012` to it
leaves the sole eligible line `0301232021` and prevents completion.
All three prefixes have independent nonfirst masks. Thus even a
completable prefix at six missing rows can have an exact next choice
that destroys completion. The [finite regression](../tests/test_quaternary_prefix_completion.py)
checks the Grams and enumerates all \(4^9\) dephased words at width
ten. The examples disprove a guarantee for every width at these deficits.
Whether all sufficiently large widths behave differently remains open.
