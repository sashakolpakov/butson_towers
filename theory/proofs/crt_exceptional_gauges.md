# Failed partners that survive copywise signs in the exceptional border

In the [dyadic-to-general transfer](crt_pair_transfer.md), an exceptional
row is indexed by a full spatial position \(v\) and a copy
\(\ell\in\{1,\ldots,e\}\). On a secondary regular copy of type \(\alpha\),
its entries are a row of a Hadamard matrix \(H_\alpha\) on the retained
coordinates. Allow that row to be multiplied by an arbitrary sign
\(m_{\alpha,c,\ell}(v)\). The sign may depend on every coordinate of
\(v\), including all retained coordinates. It is constant over the
spatial positions *inside* this regular copy. In the signed-twin square
the second regular bank still uses the negative transpose of the first.
Use the transpose signs for the other axis and keep the exceptional
corner \(J_e\otimes H\). Its Gram vanishes between different spatial
positions. Write \(d\) for the overall mean number of failed partners
on either axis, and assume \(e>0\).

Let \(R=N/L\), \(x=\log N\), \(y=\log x\). In the signed-twin
construction with its specified secondary widths these signs still give
\[
                  d\gg \frac{e^2}{R}\sum_i p_i
                       \asymp \frac{e^2 x^5}{R y}.             \tag{1}
\]
The proof uses a single fixed auxiliary prime. We first give a bound
that also works with freely chosen secondary multiplicities and the
reserved-word construction.

## A rank bound on each primary line

Fix all exceptional coordinates except the primary coordinate of size
\(p_i\), including the Klein coordinate. For a secondary copy retaining
\(i\), two different values of that coordinate give orthogonal
Hadamard rows. Multiplying them by arbitrary overall signs preserves
this zero. For a copy omitting \(i\), its retained spatial label is
constant on the whole line. Its contribution for two exceptional
labels is the product of their signs times the spatial row length.
Consequently, for different values of the primary coordinate, the
entire inner product is the dot product of weighted sign vectors.
Their coordinates enumerate the copies omitting \(i\). Each coordinate's
positive weight is the square root of its spatial length, including
any repetitions. All vectors have the same nonzero norm.

Let \(D_i\) bound the number of independent sign slots used in this
description. The two twin banks have identical sign products, so
\(D_i=\sum_j b_{ij}\) suffices. In the reserved-word construction
a physical tag position can have its own copywise sign. Then one can
use \(D_i=\sum_t t\sum_j b_{t,ij}\), where \(t\) runs over the tag
lengths of the pools. A fixed entry sign depending on regular spatial
position and tag cancels in the exceptional Gram provided it is common
to the two exceptional rows. Pooling gives complete spatial copies
with a constant number of tag positions at every retained position.
Allowing a new exceptional-dependent sign to vary with the regular
spatial position within one of those copies requires a different
rank estimate.

There are \(m=e p_i\) vectors on the line. After normalizing them, their
Gram has trace \(m\), rank at most \(D_i\), and entries of magnitude
at most one. Its squared Frobenius norm is at least \(m^2/D_i\), by
Cauchy–Schwarz on the nonzero eigenvalues. There are therefore at least
\(m^2/D_i\) nonzero ordered inner products. At most \(e^2p_i\) of the
pairs have the same primary coordinate. Sum the remaining count over
the \(4L/p_i\) lines and then over \(i\). Different primary mismatch
coordinates specify disjoint ordered pairs. Division by \(n=4LR\)
gives, with \((u)_+=\max(u,0)\),
\[
                    d\ge\frac{e^2}{R}
                          \sum_i (p_i/D_i-1)_+.                 \tag{2}
\]
Exact orthogonality on the exceptional rows in particular requires
\(D_i\ge p_i\) for every \(i\).

For the reserved-word construction the physical tag widths are
\(O(q)\), with \(q\asymp x/y\), and the secondary allocation in each
of the two pools gives \(\sum_j b_{t,ij}=O(U)\), with
\(U\asymp y^5/\log y\). Thus even for separate signs at every tag
position, (2) yields
\[
            d\gg \frac{e^2 x^4\log y}{R y^5}.
\]
Here the primes near the largest primary prime contribute
\(\asymp x^5/y\) to \(\sum_i p_i\), and each of their fourth powers
exceeds \(qU\) by a factor tending to infinity. At the scale
\(R\asymp x^{5/2}y^2/\sqrt{\log y}\) this becomes
\(\Omega(e^2 x^{3/2}(\log y)^{3/2}/y^7)\).
When the physical tag positions all use the same new sign, their
repeated coordinates can instead be combined with the square root
of the tag length as weight in (2).

## A fixed auxiliary prime gives the stronger signed-twin bound

The second auxiliary factor is \(h=h_2=7^4\) for all sufficiently large
\(n\). The allocation increases only \(b_{i1}\) after it takes residue
representatives, so \(1\le b_{i2}\le h\). Fix \(i\) and let \(b=b_{i2}\).

For a pair on the preceding primary line with unequal \(i\)-coordinates,
write \(s_j\) for the integer dot product across the \(b_{ij}\) signs
of the copies of type \((i,j)\). The factors of twice the retained
spatial widths give an entire Gram entry proportional to
\[
                     \sum_j (F/h_j)s_j,\qquad F=\prod_j h_j.
\]
All other regular types and the exceptional corner give zero.
Reducing this integer sum modulo \(h\) shows that a zero would
require \(h\mid s_2\).

If \(b<h\), every nonzero dot in these \(b\) sign slots has
\(0<|s_2|<h\) and hence already forces a genuine failure. Apply the
line rank bound just to these \(b\) slots. The contribution from
primary \(i\) is at least \(e^2(p_i/h-1)_+/R\).

If \(b=h\), take exceptional labels differing in precisely the primary
coordinate \(i\) and the auxiliary coordinate \(2\). Exactly the type
\((i,2)\) omits both. Its dot across \(b=h\) signs is odd and nonzero.
This gives \(e^2(p_i-1)(h-1)/R\) failed partners in the overall mean.
The pairs counted for different primary indices are disjoint in both
cases. The large primary factors yield (1), including arbitrary choices
of the signs and of the core.

At the scale of the transfer theorem, (1) gives
\(\Omega(e^2x^{5/2}\sqrt{\log y}/y^3)\).
There is also a lower bound independent of the secondary construction.
Let \(Z\) have \(r=(n-4Le)/2\) rows and \(w=4Le\) columns in the
signed-twin matrix. Normalizing its rows and applying the trace-rank
inequality again gives at least \(r^2/w-r\) ordered distinct pairs
with a nonzero entry in \(ZZ^{\mathsf T}\). At least two of the four
ordered twin pairs then fail, since their two possible products are
\(2(AA^{\mathsf T})_{uv}\pm(ZZ^{\mathsf T})_{uv}\). The column axis
uses \(A^{\mathsf T}A\). Thus
\[
                        d\ge\frac{2r}{n}(r/w-1)_+ .             \tag{3}
\]
With \(e\) bounded and positive and \(R\to\infty\), (3) is
\(\Omega(R/e)\). In particular adjusting a polylogarithmic scale \(R\)
while keeping the same prime schedule, the stated residue widths and
a valid secondary decomposition leaves
\(d\gg\sqrt{e\sum_i p_i}\gg x^{5/2}/\sqrt y\), by (1) and (3).
Orders congruent to four modulo eight have \(e\ge1\) in this transfer.

## Permutations of the retained rows

Both (1) and (2) still apply if, separately in each regular copy or
physical tag slot, one permutes the retained-position labels used to
select its native rows. The permutation must be common to all
exceptional labels being compared on a given line. It sends unequal
retained positions to orthogonal rows and identical ones to the same
direction. Signs on those directions are already allowed. A common
signed permutation of the regular spatial columns likewise preserves
every local dot product. The permutations may differ between copies
and slots.

If the permutations are chosen separately for different exceptional
copies, the same proofs apply to pairs *within* each exceptional
copy. This replaces \(e^2\) by \(e\) in (1) and (2). More generally,
on a fixed line it suffices that every type retaining \(i\) have
orthogonal restrictions at unequal \(i\)-coordinates. For an omitting
type whose chosen direction can now vary along that line, count the
dimension of the span of those restrictions in place of its one sign
slot in (2). This version permits arbitrary local row or column
reorderings that satisfy the stated orthogonality and dimension tests.
