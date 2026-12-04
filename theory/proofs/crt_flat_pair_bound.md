# Sparse nonorthogonality with a uniform bound on its size

For every sufficiently large \(n\in4\mathbb N\), there is a nonsingular
symmetric sign matrix \(S\) of order \(n\) satisfying
\[
 p_r=p_c=O\!\left(\frac{(\log n)^5}{n\log\log n}\right),
 \qquad
 \max_{x\ne y}|(SS^{\mathsf T})_{xy}|
   =O\!\left(\frac{n\sqrt{\log\log n}}{(\log n)^2}\right).
 \tag{1}
\]
The probabilities concern uniformly chosen distinct pairs of rows and
columns. The same maximum bound holds for columns by symmetry.
When \(n\equiv4\pmod8\), the probability in (1) is also bounded below
by a positive constant times \((\log n)^5/(n\log\log n)\) for this
construction. There is an orthogonal set of \(4L\) rows, with
\(L\asymp n\log\log n/(\log n)^5\).

## Widths and spatial groups

We use the [full-rank singleton construction](crt_tagged_full_rank.md)
with the following choices of dimensions. Write \(N=n/4\),
\(X=\log N\), \(Y=\log X\), and \(R_0=X^5/Y\). Choose eight distinct
fixed odd primes. For each take the smallest power of the form
\(\ell^{4h}\) at least \(X^4\). Start with the product of these eight
sizes, then include fourth powers of successive primes greater than
\(X\) until the next one would exceed the target \(N/R_0\) for the
total product. The last ordinary prime is \(\asymp X\), and the number
included is \(\asymp X/Y\). Indeed the initial eight factors contribute
\(O(\log X)\) to the logarithm of the product, while
\(4\sum_{X<p\le z}\log p=4(z-X)+o(X)\) for \(z\) a fixed multiple of
\(X\). Taking multiples on either side of \(5X/4\) bounds the stopping
point, and the prime number theorem counts the selected factors.

The remaining ratio \(T\) to the target lies in \([1,O(X^4)]\).
For each of the eight initial primes multiply its size by the largest
\(\ell^{4h}\le T^{1/8}\), allowing \(h=0\). This changes the product
by a factor between \(T/\prod\ell^4\) and \(T\). Each final tuning
size is \(O(X^{9/2})\). The ordinary coordinates already contribute
\(\asymp X^5/Y\) to the sum of the sizes, and the eight changes
preserve its order. Write \(p_s\) for the distinct sizes, \(k\)
for their number, \(L=\prod_s p_s\), \(Q=\sum_s p_s\), and \(R=N/L\).
Then
\[
 R\asymp Q\asymp R_0,\qquad k\asymp X/Y,\qquad
 X^4\le\min_s p_s\le\max_s p_s=O(X^{9/2}).
 \tag{2}
\]
All groups, including repeated powers at the fixed primes, support
the [compatible Hadamard kernels](crt_pair_probability.md).

As in the full-rank construction, take \(q\) the smallest dyadic integer
at least \(k+1\) and give the \(t=q-1\) singleton types each one omitted
group, using every group once or twice. Write \(d_i\) for the size
omitted by type \(i\), \(G\) for the full spatial group of order \(4L\),
\(G_i\) for its spatial quotient of order \(4L/d_i\), and \(H,H_i\)
for their respective symmetric Hadamard matrices. Choose
\[
   12(d_i+t+2)\le a_i<12(d_i+t+2)+8d_i,\qquad
   a_i\equiv4\pmod8 .
\]
Assign the residues modulo each \(p_s\) so that
\((L/p_s)\sum_{i:\,d_i=p_s}a_i\equiv N\pmod{p_s}\), using residue
zero for a duplicate if needed. Each interval contains the desired
representative. Thus \(A=R-\sum_i a_i/d_i\) is a positive integer.
We have \(a_i\asymp d_i\), \(\sum_i a_i/d_i=O(k)\),
\(\sum_i a_i=O(Q)\) and \(\sum_i a_i^2/d_i=O(Q)\). Let \(b\) be the
largest odd integer at most \(A/q\), \(a_D=qb\) and \(e=A-a_D<2q\).
The full type \(D\) has \(a_D\) copies and the exceptional full type
\(E\) has \(e\) copies. We omit \(E\) when \(e=0\). These choices give
\[
 b\asymp X^4,\qquad
 \frac{n-4La_D}{n}=\frac{e+\sum_i a_i/d_i}{R}=O(X^{-4}).
 \tag{3}
\]

## The words at a singleton type

Use the copy vectors \(\mathbf1_i,u_{ij},v_{i,z}\) from the
[full-rank construction](crt_tagged_full_rank.md), with \(z\) running
over the omitted group of size \(d_i\). We additionally require
\[
 \max_{c\ne c'}\left|\sum_z v_{i,z}(c)v_{i,z}(c')\right|
                 =O(\sqrt{d_iY})\quad\hbox{for every }i.       \tag{4}
\]
The [three comparable Paley orders](theta_three_prime_border.md#three-paley-orders)
write each \(a_i\equiv4\pmod8\) as the sum of three Hadamard orders,
each \((1/3+o(1))a_i\). Each panel has enough rows for all \(d_i+t\)
labels. Independently in each panel, assign a uniform ordered list
of distinct rows to the labels and multiply each assigned row by
an independent fair sign. Concatenation across the panels makes
distinct labels orthogonal. Normalizing the designated constant
row by column signs preserves all absolute values in (4).

For two distinct columns of the same panel, the sum in (4) samples
\(d_i\) coordinates without replacement from their balanced sign
product. For columns of different panels the summands are independent
fair signs conditional on the row lists. In either case the probability
of magnitude exceeding \(h\) is at most \(2\exp(-h^2/(2d_i))\) by the
usual Hoeffding bound. There are at most \(\sum_i a_i^2=X^{O(1)}\)
comparisons, so a fixed sufficiently large constant in (4) works
simultaneously.

## Signs on the full copies

Index the \(D\) copies by \((s,r)\in\mathbb F_2^{\log_2 q}\times
\mathbb Z/b\). Use the dephased symmetric Walsh matrix \(W\) on the
class index. Assign its \(q-1\) nonconstant characters to the
singleton types, writing \(w_i(s,r)\) for the assigned character at
\(s\). Use precisely the singleton diagonal blocks, off-diagonal
blocks and \(D,i\) blocks from the
[full-rank construction](crt_tagged_full_rank.md#entries-of-the-square).
In particular, between \((s,r,x)\) of type \(D\) and \((c,y)\) of type
\(i\) the sign is \(w_i(s,r)v_{i,x_{s(i)}}(c)H_i(x|_{G_i},y)\),
where \(s(i)\) is the omitted coordinate index.

Take \(f(0)=0\), choose independent fair \(f(u)\) on one member of
every nonzero pair \(\{u,-u\}\) of \(\mathbb Z/b\), and put
\(f(-u)=-f(u)\). The copy matrix \(C\) on \(D\) has entries
\[
 C_{sr,tz}=\mathbf1_{\{r+z=0\}}+W_{st}f(r+z).
\]
This is symmetric with sign entries. Use \(C\otimes H\) on \(D,D\).
Independently choose \(e\) even sign functions \(u_\ell\) on
\(\mathbb Z/b\), using independent fair signs on the orbits of negation.
Use \(u_\ell(r)H(x,y)\) between the \(D\) copy \((s,r)\) and \(E\)
copy \(\ell\). Use all-positive copy factors between \(E\) and the
singletons and use \(-J_e\otimes H\) on \(E,E\).

The choices can be made so that, for one absolute constant, all three
quantities below are \(O(\sqrt{b\log b})\):
\[
 \max_{\delta\ne0}\left|\sum_z f(z)f(z+\delta)\right|,\qquad
 \max_{\ell,r}\left|\sum_z f(r+z)u_\ell(z)\right|,\qquad
 \max_{\ell\ne m}\left|\sum_z u_\ell(z)u_m(z)\right|.          \tag{5}
\]
For the first maximum the expected sum is \(-1\). Only
\(2z=-\delta\) gives two terms from the same sign pair. Reversing one
independent sign pair changes the sum by at most eight, so the
bounded-differences inequality gives a tail of the form
\(2\exp(-c h^2/b)\) about the mean. For the second maximum, condition
on \(f\) and sum independent signs of the even mask with coefficients
of magnitude at most two. For the last maximum condition on one mask
and argue in the same way. There are polynomially many comparisons
in \(b\). The masks at this choice are linearly independent: their
Gram diagonal is \(b\) and \(e\sqrt{b\log b}=o(b)\).
[McDiarmid, *On the method of bounded differences*](https://doi.org/10.1017/CBO9781107359949.008)

## Nonsingularity

On a nontrivial cyclic Fourier character \(\chi\), \(C\) changes the
character to its inverse and acts on the class coordinates by
\(M_\chi=J_q+t_\chi W\), with \(t_\chi=\sum_u f(u)\chi(u)\).
The number \(t_\chi\) is purely imaginary by oddness. It is nonzero:
in the cyclotomic integer ring it is congruent to
\(\sum_{u\ne0}\chi(u)=-1\) modulo two, and \(1/2\) is not an
algebraic integer. Since \(\mathbf1^{\mathsf T}W^{-1}\mathbf1=1\),
the rank-one inverse formula gives
\[
  M_\chi\ \hbox{invertible},\qquad
  \mathbf1^{\mathsf T}M_\chi^{-1}\mathbf1=1/(1+t_\chi).
 \tag{6}
\]
At the trivial character the class matrix is \(J_q\). Hence the
kernel of \(C\) is exactly the span of the \(q-1\) vectors \(w_i\).
Let \(C^\dagger\) agree with the inverse on the orthogonal complement
of this kernel and be zero on the kernel. Define
\(m_\ell=\mathbf1_q\otimes u_\ell\) and
\(B_{\ell j}=m_\ell^{\mathsf T}C^\dagger m_j\). Each \(m_\ell\)
is orthogonal to the kernel. On an even real input
\(\mathbf1_q\otimes u\), the regular quadratic form is a sum over
the unitary cyclic Fourier transform of \(u\). Its weights on
\(|\widehat u(\chi)|^2\) are \(1\) at the trivial character
and \(\operatorname{Re}(1/(1+t_\chi))=1/(1+|t_\chi|^2)>0\)
elsewhere. Indeed the Fourier coefficients of even real inputs are
real and equal at inverse characters, and
\(\mathbf1^{\mathsf T}J_q^\dagger\mathbf1=1\).
Independence of the masks makes \(B\) positive definite.

The nonconstant sectors of the singleton banks are as in the
[full-rank proof](crt_tagged_full_rank.md#decomposing-the-copy-spaces).
The \(d_i\) directions \(v_{i,z}\), with their spatial coordinates,
map bijectively onto the spatial directions of the \(w_i\) line in
the \(D\) kernel. The paired \(u_{ij},u_{ji}\) sectors and the
remaining singleton directions are invertible by that proof. No
exceptional copy couples to any of these directions.

Eliminate the regular \(D\) block and the singleton constant lines,
whose diagonal blocks are \((a_i-2)H_i\). Write \(U_i\) for spatial
pullback from \(G_i\) to \(G\). The Schur complement at the individual
\(E\) copies, after left multiplication by \(I_e\otimes H^{-1}\), is
\[
   -(J_e+B)\otimes I
    -\sum_i\frac{a_i\sqrt{d_i}}{a_i-2}\,
                  J_e\otimes\frac{U_iU_i^{\mathsf T}}{d_i}.
\]
Here \(H U_i=\sqrt{d_i}U_iH_i\) and the spatial factors
\(U_iU_i^{\mathsf T}/d_i\) are orthogonal projections. This matrix
is negative definite since \(B>0\). When \(e=0\) there is no Schur
complement to check. Thus \(S\) is nonsingular.

## Counting the failed pairs and bounding their inner products

The [pair count](crt_tagged_full_rank.md#surviving-row-pairs) still
applies. In a \(D,i\) comparison through \(D\), \(Cw_i=0\).
In an \(E,i\) comparison there, \(m_\ell^{\mathsf T}w_i=0\).
All changed blocks across full types have scalar copy coefficients
independent of spatial labels. Hence distinct row types can fail
only when their labels agree on all common spatial coordinates, and
two \(D\) rows must have identical spatial positions. Two rows of the
same singleton type or of type \(E\) may also differ at one retained
odd coordinate. The count uses (2), \(e=O(k)\), and
\(\sum_i a_i^2/d_i=O(Q)\), giving \(p_r=p_c=O(1/L)\) as before.
A fixed \(D\) copy therefore supplies \(4L\) orthogonal rows.

It suffices to bound separately the contribution from \(D\) columns
to each inner product. All other columns together have width
\(O(n/X^4)\) by (3). For two \(D\) rows, the full-column contribution
vanishes at different spatial positions. At the same position it
equals \(4L\) times the corresponding copy inner product. For
\(\delta=r'-r\ne0\), this inner product is
\[
 q\left[\mathbf1_{s=s'}\sum_z f(z)f(z+\delta)
       +(\mathbf1_{s'=0}-\mathbf1_{s=0})f(\delta)\right].
\]
At \(\delta=0,\ s\ne s'\) it is \(q\). For a \(D,E\) pair at the same
position the copy sum is
\(q[u_\ell(-r)+\mathbf1_{s=0}\sum_z f(r+z)u_\ell(z)]\).
For \(E,E\) at the same position and different copies the sum is
\(q\langle u_\ell,u_m\rangle\). Spatial disagreement gives zero
in both cases. By (5), all these inner products through \(D\) are
\(O(4Lq\sqrt{b\log b})=O(n\sqrt{Y}/X^2)\).

For two different singleton types the \(D\) contribution is zero,
as it is for a singleton compared to \(D\) or \(E\). For two rows
of the same singleton type it also vanishes at distinct spatial
positions. At the same position and with distinct copies \(c,c'\)
it equals
\[
           a_D(4L/d_i)\sum_z v_{i,z}(c)v_{i,z}(c').
\]
By (2) and (4) its magnitude is at most
\(O(n\sqrt{Y/d_i})=O(n\sqrt{Y}/X^2)\). This proves the maximum in (1).

Finally suppose \(n\equiv4\pmod8\), so \(N\) and \(e\) are odd.
Take two distinct \(D\) copies \(a,a'\) at the same spatial position.
Within each spatial column copy the two rows have the same
Hadamard entries up to one overall sign. Its width is four times
an odd integer, so their total Hamming distance is divisible by four.
Their inner product, the order minus twice that distance, is
\(4\pmod8\). Thus every such pair fails, giving a lower bound
\((a_D/R)^2(1-1/a_D)/(4L)\asymp 1/L\) before conditioning on distinct
labels. This lower bound concerns the displayed construction.

## Permuting the four Klein labels still leaves a failed partner

At \(n\equiv4\pmod8\), the preceding lower bound persists under a
natural change to the entries. In each spatial column copy one may
permute the four Klein row labels separately for each full row copy
and fixed odd spatial position, change the signs of the four
restrictions separately, and apply a common column permutation or
sign change. The permutations of the Klein labels may differ from one
column copy to the next. The partner that fails can then have a
different Klein label.

In fact, partition the columns into blocks of widths \(4s_g\).
Fix an odd spatial position and two distinct full row copies. Suppose
that within each block, the four row restrictions from either copy
form the same four orthogonal sign directions up to permutation and
sign. These are the four rows of the native spatial matrix at that
odd position in the construction above. Fix one row of the first
copy. Of its four block inner products against rows of the second
copy, precisely one is \(\pm4s_g\), the others zero. Summing the four
inner products over the whole matrix gives, after division by four,
\[
                  \sum_g (\pm s_g)\equiv n/4\equiv1\pmod2.
\]
Each inner product is a multiple of four, so at least one of the four
is \(4\pmod8\). Each full row thus has at least \(a_D-1\) distinct
failed partners, one in each other full copy. The distinct-pair
probability on rows is at least
\((a_D/R)(a_D-1)/(n-1)\asymp1/L\). The statement on columns holds
under the transposed hypothesis. To eliminate all these partners at
primitive orders a construction must allow different copies to use
different sets of directions in some column blocks, or change the
copy decomposition.
