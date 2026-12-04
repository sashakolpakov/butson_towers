# A saturated sign panel in an orthogonal frame at every large order

Fix \(\varepsilon>0\). For every sufficiently large \(n\) divisible
by four, there is a sign matrix \(W\) with \(a\) rows of length \(n\)
and \(WW^{\mathsf T}=nI_a\), where
\[
             n/2-O_\varepsilon(n^{17/30+\varepsilon})\le a<n/2.
\]
A specified set of \(c=a/2\) columns of this same frame forms a
panel \(B\) whose integer row lattice contains \(2\mathbb Z^c\).
In fact it is the full lattice of integer vectors with all coordinates
of the same parity.

To choose the parameters take the near-half decomposition
\(n=(p+1)+b\) with \(p\equiv3\pmod4\) prime, \(a=p+1<n/2\)
as in the display, and \(b>a\) a Hadamard order. More explicitly,
the complementary size \(b\) is divisible by the common dyadic
Hadamard grid step, since \(p\) is chosen in the class \(n-1\)
modulo that step. Let \(W\) concatenate the full order-\(a\)
normalized Paley matrix with any \(a\) rows of an order-\(b\)
Hadamard matrix. The two row Grams add to \(nI_a\). The specified
columns are any \(c\) consecutive finite labels in the cyclic order
of the Paley block. They exclude the infinity column.
[Near-half decomposition and its prime estimate](partial_row_join.md)

## The integral lattice on consecutive Paley columns

Write \(\chi\) for the quadratic character of \(\mathbb F_p\),
extended by zero at zero, and \(Q_{xy}=\chi(x-y)\).
Use the Paley matrix with all ones in its infinity row and column
and finite square \(Q-I\). Its row Gram follows from
\(Q^{\mathsf T}=-Q\), \(Q\mathbf1=0\) and
\(QQ^{\mathsf T}=pI-J\).
The half-differences between the infinity row and the finite rows
on the finite columns form the zero-one circulant
\[
                        D=(J-Q+I)/2.
\]
Its generating set is zero together with the nonzero quadratic
nonresidues. In particular its row sum is \((p+1)/2\).
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

Adjoin a row of ones to \(D\). Over every prime field, the resulting
matrix has full column rank on the specified \(c\) consecutive
columns. Indeed, in characteristic \(\ell\ne p\) work in a splitting
field containing a primitive \(p\)-th root \(z\). The row span of
a circulant contains every Fourier character on which its generator
has a nonzero transform. This follows by taking linear combinations
of its translates; the Fourier matrix is invertible because
\(\ell\ne p\). For a nonzero residue frequency and a nonresidue
frequency the two transform values are, in some order,
\[
       1+\sum_{h\text{ a nonresidue}}z^h,\qquad
       1+\sum_{h\text{ a nonzero residue}}z^h.
\]
Their sum is one. Consequently at least \((p-1)/2\) distinct
nonconstant characters belong to the row span, also in characteristic
two. The adjoined row supplies the constant character. Restrict any
\(c\) of these characters to \(c\) consecutive cyclic positions.
Their evaluation determinant is a Vandermonde determinant on distinct
powers of \(z\), times a nonzero factor from the starting position.
This proves independence after scalar extension and hence over the
prime field. In characteristic \(p\) the circulant \(D\) itself is
invertible: its generating polynomial evaluated at one is
\((p+1)/2\ne0\) modulo \(p\), and \(X^p-1=(X-1)^p\).

The integer row lattice of the restricted augmented matrix is
therefore \(\mathbb Z^c\), by Smith normal form. Twice every row
of this matrix belongs to the original sign-row lattice: twice the
ones row comes from the infinity row and twice each incidence row
is a difference of two sign rows. This gives \(2\mathbb Z^c\).
Adding the infinity row and observing that each sign row has all
coordinates odd proves the asserted description of the lattice.

In particular the parity-lattice test for these \(c\) coordinates
already holds with a genuine orthogonal row exterior. If the other
\(n-c\) columns can be extended below those rows to mutually
orthogonal sign columns, the unspecified corner is forced to be
sign-valued by the cover criterion. Producing these compatible
columns remains necessary. The construction of the row exterior
and its primitive panel does not assume they exist.
[Corner recovery from the panel](pair_cover_sign_completion.md#proof-and-recovery)

## Cropping the Paley rows while retaining a half-width panel

Let \(p\equiv3\pmod4\) be prime, \(t=(p-1)/2\), and \(S\) any \(t\)
consecutive finite labels, read cyclically. Write \(R=\mathbb F_p\setminus S\).
Take just the \(t+1\) finite rows \(R\) and the columns \(S\cup\{\infty\}\)
of the normalized Paley matrix. Their square sign panel \(B\) satisfies
\[
                 |\det B|=2^t.
\]
This is the smallest positive determinant magnitude of any sign matrix of
this size, since subtracting one row from the others gives a factor \(2^t\).
Its rows generate the full parity lattice in \(\mathbb Z^{t+1}\).

The determinant was evaluated by Robin Chapman, who also determined its
sign for \(p>3\). To identify his matrix, translate \(S\) to
\(\{0,\ldots,t-1\}\) and put the infinity column last. The first \(t\)
rows of \(B^{\mathsf T}\) have entries \(\chi(t+j-i)\) for
\(1\le i\le t\) and \(1\le j\le t+1\). Its last row is all ones. This is
the matrix \(D_p\) in the proof of Chapman's Theorem 5.
[Chapman, *Determinants of Legendre symbol matrices*, §4, Theorem 5](https://www.impan.pl/shop/publication/transaction/download/product/83684#page=9)

Here is a proof of the magnitude by reduction modulo every prime. Put
\(U=[\mathbf1,D_{R,S}]\), with \(D\) as above. In characteristic
\(\ell\ne p\), take a primitive \(p\)-th root \(z\) in a splitting
field and set \(f(x)=D_{x,0}\), so \(D_{xy}=f(x-y)\). A column relation
in \(U\) gives a scalar \(\lambda\) and a vector \(\alpha\) on \(S\).
Extend \(\alpha\) by zero and write
\[
              g_x=\lambda+\sum_y f(x-y)\alpha_y.
\]
The relation says that \(g\) is supported on \(S\). If \(S\) starts at \(s\), let
\(P(X)=\sum_{j=0}^{t-1}\alpha_{s+j}X^j\) and
\(T(X)=\sum_{j=0}^{t-1}g_{s+j}X^j\). With the convention
\(\widehat f(r)=\sum_x f(x)z^{rx}\), the constant has zero transform
at every \(r\ne0\), and the common factor \(z^{rs}\) cancels. Hence
\(T(z^r)=\widehat f(r)P(z^r)\) there. The two quadratic classes give
two transform values \(u,v\), each attained \(t\) times. In characteristic
two their sum is one. In odd characteristic their difference is, up to
sign, a nonconstant eigenvalue of \(Q\), whose square is \(-p\) by
\(Q^2=J-pI\). Thus \(u\ne v\) in both cases. Each of \(uP-T\) and
\(vP-T\) has degree less than \(t\) and vanishes at \(t\) distinct
points. Both vanish identically, so \(P=0\) and then \(\lambda=0\).

In characteristic \(p\), the relation on \(R\) becomes
\[
             2\lambda+\sum_{y\in S}\alpha_y\bigl(1-(x-y)^t\bigr)=0
                    \qquad(x\in R)
\]
by Euler's criterion. This polynomial has degree at most \(t\) and
vanishes at \(t+1\) points. Its coefficients of degrees \(t,t-1,\ldots,1\)
give the moment equations \(\sum_y\alpha_y y^j=0\) for
\(0\le j<t\), since the corresponding binomial coefficients are
units modulo \(p\). Vandermonde invertibility gives \(\alpha=0\),
and the constant term now gives \(\lambda=0\).

Thus \(U\) is square and nonsingular modulo every prime, so
\(|\det U|=1\). Subtract the infinity column from every finite column of
\(B\). The resulting finite block is \(-2D_{R,S}\), giving the asserted
determinant magnitude. The sign rows lie in the parity lattice, whose
index in \(\mathbb Z^{t+1}\) is also \(2^t\), so they generate it.
In particular, for **any** \(J_0\subseteq S\), the rows of
\([\mathbf1,D_{R,J_0}]\) generate \(\mathbb Z^{1+|J_0|}\) by projection
of the unimodular row basis. Projecting \(B\) to any nonempty set of
columns likewise gives the full parity lattice on those coordinates.

One may restore the infinity row and any finite rows in \(S\) without
changing the parity lattice, since the square basis is already present.
This permits deletion of any consecutive interval of at most \(t\)
finite rows contained in \(S\). If the prescribed row and column
positions start at different labels, permute the row labels separately
when placing the Paley block. The proof also works for the transposed
Paley matrix. Replacing \(Q\) by \(-Q\) interchanges the two Fourier
values and changes the sign of the positive-degree terms in the
characteristic-\(p\) calculation.

<a id="a-panel-with-only-one-surplus-row"></a>

## A square panel at every sufficiently large order

For every fixed \(\varepsilon>0\) and all sufficiently large \(4\mid n\),
there is a \(c\times n\) sign matrix \(W\) with \(WW^{\mathsf T}=nI_c\).
Its rows on a specified set of \(c\) columns form a square sign panel
of determinant magnitude \(2^{c-1}\), where
\[
                   n/3-O_\varepsilon(n^{17/30+\varepsilon})
                       \le c<n/3 .
\]

To see this, take \(0<\eta<\min(\varepsilon,13/30)\), put
\(H=n^{17/30+\eta}\), and take the common dyadic Hadamard grid
step \(Q=n^{o(1)}\). In the interval
\((2n/3-2H,2n/3-H]\) choose a prime \(p\equiv n-1\pmod Q\).
The residue is odd and \(Q\) is a power of two divisible by four.
Since \(H/\varphi(Q)\ge n^{17/30+\eta/2}\) eventually, the same
dyadic progression estimate as in the near-half construction gives
von Mangoldt weight asymptotic to \(H/\varphi(Q)\). Proper
prime powers contribute at most \(O(\sqrt n\log^2 n)\), so the
required prime exists. Thus \(b=p+1\) is a Paley order, and
\(a=n-b\) is a positive multiple of \(Q\), hence a Hadamard
order. We have \(c=b/2=n/3-O(H)\) and \(a\ge c+1\).
[Prime estimate, Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1) ·
[Dyadic Hadamard grid](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)

Take the \(c\) finite rows \(R\) of the order-\(b\) Paley block. On the
\(c\) columns \(S\cup\{\infty\}\) they form the square panel above.
Append any \(c\) rows from the order-\(a\) Hadamard matrix. The two
row Grams add to \((a+b)I_c=nI_c\). One may include the Paley infinity
row and one more row from the order-\(a\) matrix to obtain the
corresponding frame with one extra row.
