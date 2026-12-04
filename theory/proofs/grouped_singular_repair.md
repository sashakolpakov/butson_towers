# Changing the grouped signs on the deficient directions

Let \(n=\ell G+M\), \(G=gh=M+d\), and \(s=\ell G\). At every sufficiently
large multiple of four the grouped construction gives an \(s\)-by-\(s\)
sign square \(X\). On within-group contrasts it has squared scale \(n\).
On the group constants its \(G\)-by-\(G\) matrix \(B\) has squared scale
\(\lambda=M+\ell d\). We change only constant tag blocks of \(X\).
After appending \(M\) sign rows, the resulting \(n\)-by-\(s\) sign
matrix \(T\) satisfies
\[
                    \|T^{\mathsf T}T-nI_s\|_F^2=O(Gnd).       \tag{1}
\]
For the same prescribed panel before the changes, the left side is
\(\ell^2 G M d=(1+o(1))n^2d\). Thus the factor gained in squared
error is of order at least \(\ell\). One can choose the panel to meet both necessary conditions derived
below, on the local Gram and on the supports of the allowed changes.
The appended rows are mutually orthogonal at their present length \(s\). The estimates concern a
rectangular sign matrix at the prescribed target scale.

## Widths and editable positions

Write \(P=I_G\otimes{\bf1}_\ell\) and \(Q=P/\sqrt\ell\), so \(Q\) is
an isometry onto the group constants. Use \(H\) for the symmetric
Hadamard matrix of order \(h\). The scalar design at order \(g\) has
disjoint signed coefficients \(A,C,D\), of weights \(u,v,w\) with
\(u+v+w=g\) and \(n=(\ell+1)uh+4w\). In this notation
\[
  B=-A\otimes H+\ell C\otimes H+D\otimes H',
  \qquad d=(\ell+1)(v+w)h-4w .
\]
Here \(H'=(\ell-2)I\pm\ell C_h\), with the skew conference matrix
\(C_h\) used in constructing \(X\). The term \(\ell C\otimes H\)
comes from the physical blocks \(C\otimes H\otimes J_\ell\). Any
replacement of \(H\) in these blocks by a sign matrix preserves all
physical signs and preserves the action on contrasts. Put
\[
 B_0=B-\ell C\otimes H,\qquad
 B_0^{\mathsf T}B_0=B_0B_0^{\mathsf T}=\lambda_0 I_G,\qquad
 \lambda_0=\lambda-\ell^2vh .
\]
This uses the same cancellation of mixed terms as for \(B\), now
with the coefficient \(C\) deleted.
[Scalar group identity](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)

We use widths with the following estimates:
\[
 \ell\longrightarrow\infty,\quad M\sim G,\quad
 d/G=o(\ell^{-2}),\quad w/v=O(\ell^{-1}),\quad d/g\gg\ell^2 .
                                                               \tag{2}
\]
For the estimates with the random choice of panel we also use
\(\ell/\log n\to\infty\). To verify them pointwise, take any fixed
\(\alpha>2,\ J>3\alpha+2\), and \(2\eta>3\alpha+J\) in the
[pointwise choice of widths](scalar_group_row_iteration.md#choosing-the-group-sizes-at-a-prescribed-length).
Thus \(\ell+1\asymp(\log n)^\alpha\), \(g\asymp\sqrt n(\log n)^\eta\),
\(v\sim g/(\log n)^{2\alpha+J}\), and \(w<(\ell+1)h/4=O(n/g)\).
These give \(w/v=O((\log n)^{2\alpha+J-2\eta})\),
\(d/G\asymp(\log n)^{-\alpha-J}\) and \(d/g=n^{1/2+o(1)}\).
No input matrix at order \(M\) is needed. In the
[two-spatial-factor widths](two_spatial_widths_density.md) (2) holds
as well, since \(v\sim g/(\log n)^{3a+3}\),
\(g\asymp\sqrt n(\log n)^{2a+4}\), \(\ell\asymp(\log n)^a\),
and \(w=O(n/g)\).

It follows from (2) and the formula for \(d\) that
\[
 vh=\frac{d}{\ell+1}(1+O(\ell^{-1})),\qquad
 \lambda_0=M+O(d),\qquad \lambda\sim G .
\]
For the middle estimate expand
\(\lambda_0-M=\ell[vh+(\ell+1)wh-4w]\).

## Reassigning the spatial rows

Take \(r=\lceil d/g\rceil\), so \(r<h\) and \(gr=d+O(g)\). Choose
\(r\) distinct rows of \(H\) and form a sign matrix \(K\) of order \(h\)
by repeating them with multiplicities \(\lfloor h/r\rfloor\) or
\(\lceil h/r\rceil\), using \(h\) rows altogether. Let \(\mathcal S\)
be the tensor product of \(\mathbb R^g\) with the span of the chosen
spatial rows, regarded as column vectors. Replace \(H\) by \(K\) at
the physical \(C\) blocks. The resulting square \(X'\) has matrix
\(B'=B_0+T_0\) on constants, where \(T_0=\ell C\otimes K\).
The nonzero singular values of \(T_0\) are
\(\ell\sqrt{vh m_j}\), each with multiplicity \(g\), where \(m_j\)
is the number of copies of row \(j\). Its right singular subspace
is \(\mathcal S\).

Uniformly over these multiplicities,
\[
                  \ell^2 vh m_j=(1+O(\ell^{-1}))n .
\]
Indeed \(m_j=(G/d)(1+O(g/d+d/G))\) and \(n=\ell G+M\).
For each unit vector \(x\in\mathcal S\), the actual change on constants
therefore satisfies
\[
  \|(B'-B)x\|\ \ge\
  \ell\sqrt{vh}\left(\sqrt{\lfloor h/r\rfloor}-1\right)
       \ \ge\ (1-O(\ell^{-1}))\sqrt n .
\]
Here \(\ell\sqrt{vh}/\sqrt n=O(\sqrt{d/G})=o(\ell^{-1})\).
In particular this exceeds \(\sqrt n-\sqrt\lambda\) at large \(n\),
the distance required just to bring a direction of the original
small scale to the target scale. Weyl's singular-value inequality
and \(\|B_0\|=\sqrt{\lambda_0}=O(\sqrt G)\) give \(gr\) singular
values of \(B'\) equal to \((1+O(\ell^{-1/2}))\sqrt n\) and all
the rest at most \(\sqrt{\lambda_0}\). At least \(G-2gr\) singular
values are exactly \(\sqrt{\lambda_0}\), since
\(B'^{\mathsf T}B'-\lambda_0 I\) has rank at most \(2gr\).

## Appending sign rows

Use any order-\(g\) Hadamard matrix \(H_g\). The columns of
\(H_g\otimes H^{\mathsf T}\) corresponding to the selected spatial
rows span \(\mathcal S\). Choose \(d\) of them for a matrix \(V\) and
put all other columns in \(L\). Denote \(VV^{\mathsf T}/G\) by \(\Pi\).
Append \(L^{\mathsf T}P^{\mathsf T}\) below \(X'\) to obtain \(T\).
Its bottom rows have Gram \(\ell G I_M\). On contrasts the column
Gram of \(T\) is already \(nI\). On constants the remaining error is
\[
  E=B'^{\mathsf T}B'-[MI+(n-M)\Pi] .
\]
The two parts are invariant, so (1) is precisely a bound on
\(\|E\|_F^2\). With \(B\) in place of \(B'\) the error is
\(\ell(dI-G\Pi)\), proving the earlier exact count.

In \(B'^{\mathsf T}B'\) the two mixed terms have total Frobenius
norm at most \(2\sqrt{\lambda_0}\,\|T_0\|_F=O(\sqrt{Gnd})\).
The scalar term \((\lambda_0-M)I\) has norm \(O(d\sqrt G)\).
On the \(d\) selected directions \(T_0^{\mathsf T}T_0\) has
eigenvalues \(n+O(n/\ell)\), and the target there is \(n-M\)
after removing \(MI\). The \(gr-d<g\) leftover directions have
eigenvalues \(O(n)\); every other direction has eigenvalue zero.
Thus this part of the error has squared norm
\(O(d n^2/\ell^2+g n^2)=O(Gnd)\) by (2).
This proves (1).

## Which omitted directions could give an exact completion?

Keep the grouped contrasts and allow arbitrary sign changes to the
constant tag blocks. In a given outer row \(i\) of \(B\), the set of
mutable column positions is \(S_i=\{j:|B_{ij}|=\ell\}\).
Every entry of \(B\) is odd. Its squared row norm exceeds \(G\) by
\((\ell-1)d\), so \(|S_i|\le d/(\ell+1)\).
A sign-preserving change \(E_0\) of the constants is supported on
these positions, with each nonzero entry of magnitude \(2\ell\).
Consequently \(\|E_0\|_F^2\le4\ell^2Gd/(\ell+1)\).

If the first \(s\) columns, after appending the panel defined by \(L\),
are orthogonal, \(B+E_0\) must have squared scale \(n\) on the
\(d\)-dimensional range of \(\Pi\). Applying the reverse triangle
inequality to an orthonormal basis gives
\[
 d(\sqrt n-\sqrt\lambda)^2
 \le \|E_0\Pi\|_F^2
 \le \frac{4\ell^2d}{\ell+1}
              \sum_{i=1}^G\|\Pi[S_i,S_i]\|_{\rm op}.
\]
For each row, the second inequality bounds the squared projected
norm by \(\|\Pi[S_i,S_i]\|_{\rm op}\) times the squared row norm.
Thus the average of these compression norms must be at least
\(1/4-o(1)\). In particular a positive proportion must exceed \(1/8\).

For any fixed order-\(G\) Hadamard matrix, choose its \(d\) omitted
columns uniformly without replacement. At a fixed nonempty \(S_i\)
the unscaled restricted Gram is a sum of \(d\) positive semidefinite
matrices, each of norm at most \(|S_i|\), with expectation \(dI\).
The matrix Chernoff inequality bounds its chance of exceeding
\(4d\) in operator norm by
\[
        |S_i|(e^3/4^4)^{d/|S_i|}.
\]
A union bound gives failure probability \(O(G^2\exp(-c\ell))=o(1)\).
Thus with probability at least \(1-O(G^2\exp(-c\ell))\) **every**
compression has norm at most \(4d/G=o(1)\). For those panels the
required column orthogonality is impossible even if the upper-right
and corner blocks are chosen afterwards.
[Tropp, Theorem 2.2, sampling without replacement](https://tropp.caltech.edu/papers/Tro11-Improved-Analysis-preprint.pdf#page=4)

There is a second necessary condition involving each dyadic input
position separately. Fix one and restrict the column Gram on constants
to its \(h\) spatial coordinates. Each of its \(u\) type-\(A\) blocks
is immutable and contributes \(hI_h\). All other contributions
are positive semidefinite. The \(h\)-row slice \(V_i\) of the omitted
panel must therefore satisfy
\[
                 \ell V_i V_i^{\mathsf T}\succeq(uh-M)I_h,\qquad
                  uh-M=d-(v+w)h=(1-o(1))d>0 .
\]
In the row-reassignment construction \(V_i\) has rank at most \(r<h\).
For those panels, summing the resulting squared error over the
\(g\) diagonal spatial blocks shows that **any** sign-preserving
constant-block repair has squared error at least
\(g(h-r)(uh-M)^2\). This restriction identifies the missing spatial
directions even after the gain in (1). Transposition gives the same
conditions for a row panel. The mixed-pair threshold for full
sign squares remains open. [Full-square criterion](grouped_axis_tradeoff.md#a-different-border-and-an-exact-condition-on-the-interior)

## Choosing a panel that passes both conditions

One can retain (1) while meeting the compression and spatial-rank tests
at every sufficiently large multiple of four. In the
\(H_g\otimes H^{\mathsf T}\) basis put
\[
             b=\left\lceil\frac{uh-M}{\ell h}\right\rceil.
\]
At the pointwise widths above and at the two-factor widths,
\(d/h\gg\ell\), since \(d/h=(d/G)g\) is
\(n^{1/2+o(1)}\). Thus \(hb=O(d/\ell)\). First omit \(b\)
dyadic columns for **every** spatial row frequency. Then take the
remaining omissions from the \(r\) spatial frequencies used for \(K\),
completing an entire set of \(g\) dyadic columns for one such frequency
first. This is possible since \(d-hb\gg g\), and the total available
within the \(r\) frequencies was \(gr\ge d\) before making the first
choices.

The restriction \(V_i\) to any fixed dyadic position now satisfies
\(V_iV_i^{\mathsf T}\succeq bh I_h\), by orthogonality of the \(h\)
spatial words, each occurring at least \(b\) times with either sign.
A full dyadic fiber at a spatial frequency with word \(f\) puts
\(e_j\otimes f\) in the omitted span for every dyadic \(j\).
Every row of \(B\) has a mutable whole spatial line at some dyadic
column \(j\), since \(v>0\) and the entire coefficient-\(C\) tag
block is constant. Thus \(\|\Pi[S_i,S_i]\|_{\rm op}=1\) in every row.

At most \(hb\) of the \(d\) omitted directions fall outside
\(\mathcal S\). The Gram computation for (1) only changes in that
many directions and their displaced partners. Their total additional
squared error in comparing \(T_0^{\mathsf T}T_0\) with
\((n-M)\Pi\) is \(O(n^2 hb)=O(Gnd)\). Thus (1) holds for this
choice as well. It supplies lower bounds on the local panel Grams
and on their concentration wherever edits are permitted. Exact
orthogonality of the full rectangle would require vanishing of \(E\).
