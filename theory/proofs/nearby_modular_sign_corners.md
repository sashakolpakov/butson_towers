# Modulo-seven sign matrices obtained from a nearby Hadamard order

For every sufficiently large multiple of four \(n\), there is a sign
matrix \(Y\) of order \(n\) such that
\[
 YY^{\mathsf T}\equiv Y^{\mathsf T}Y\equiv nI\pmod7,\qquad
 \|Y\|_{\mathrm{op}}\le253\sqrt n+506.
\]
There is a Hadamard order \(h=n-g\), where
\(0\le g\le 2^{O(3^{\log^* n})}\), such that at least \(n-2g\)
singular values of \(Y\) are exactly \(\sqrt h\). In particular the
empirical eigenvalue distribution of \(YY^{\mathsf T}/n\) tends to a
point mass at one. The order and the two Gram congruences are exact
at each \(n\).

The construction copies distinct coordinates of a nearby ordinary
Hadamard matrix. Each enlarged diagonal block uses at most 253 rows.
The congruences follow from the same modular-design principle used
in local extensions. The choice of a compatible *nearby* donor and
the distinctness of the sites control the real spectrum.
[Modular extensions and their block identities](dyadic_tournament_designs.md) ·
[Kuperberg, *Hadamard matrices modulo \(p\) and small modular Hadamard matrices*](https://arxiv.org/abs/1409.0148)

## The seven local blocks

Let \(a=n\bmod7\). We need a sign square \(S\) of size \(s\equiv1\bmod7\)
whose row and column sums are one modulo seven and whose two Grams satisfy
\[
                 SS^{\mathsf T}\equiv S^{\mathsf T}S
                 \equiv aI+(1-a)J\pmod7.                  \tag{1}
\]
The table gives one choice in every residue. The last column is the
largest power of two dividing the increment \(s-1\).

| \(a\) | \(S\) | \(s\) | \(2^{v_2(s-1)}\) |
|---|---|---:|---:|
| 0 | \(J_8\) | 8 | 1 |
| 1 | Menon design, \(2D-J\) | 36 | 1 |
| 2 | Point–hyperplane incidence of \(\mathrm{PG}(3,2)\), \(J-2D\) | 15 | 2 |
| 3 | Two Paley tournaments, \((w,q)=(23,11)\) | 253 | 4 |
| 4 | \(2I_8-J_8\) | 8 | 1 |
| 5 | Two Paley tournaments, \((w,q)=(11,23)\) | 253 | 4 |
| 6 | Two Paley tournaments, \((w,q)=(47,3)\) | 141 | 4 |

For \(a=1\) a direct model of the design uses the additive group
\(\mathbb F_2^2\times\mathbb F_3^2\). Match its four binary labels
with the four lines through zero in the ternary plane. At each label
take its line, except that at one label take the complement of the
line. This gives a set \(T\) of \(3+3+3+6=15\) points. Let \(D\)
be the incidence matrix of its translates. A nontrivial character on
the ternary plane is trivial on exactly one of the four lines. Its sum
over \(T\), including any binary character, therefore has magnitude
three. For a nontrivial binary character trivial on the ternary plane
the same magnitude follows from the four sizes \(3,3,3,6\).
Thus the convolution Gram of \(D\) has eigenvalue \(15^2\) at the
constant character and nine elsewhere, giving
\(DD^{\mathsf T}=D^{\mathsf T}D=9I+6J\).
The sign matrix \(2D-J\) has line sums \(-6\) and Gram \(36I\).

For \(a=2\), take \(D_{xy}=1\) when \(x\cdot y=0\), indexed by the
15 nonzero vectors of \(\mathbb F_2^4\). Every row has seven ones.
Two distinct rows have three common ones, so \(DD^{\mathsf T}=4I+3J\)
and \(S=J-2D\) has line sums one and Gram \(16I-J\).

For the tournament rows of the table put
\[
  T=A_q\otimes J_w+I_q\otimes(A_w+I_w),\qquad S=2T-J,
\]
where \(A_p(x,y)=1\) when \(y-x\) is a nonzero square modulo \(p\).
The two terms have disjoint support. Both line sums of \(T\) are
\((wq+1)/2\), so the line sums of \(S\) are one. The integer Gram
formula for the two tournaments is
\[
 TT^{\mathsf T}=T^{\mathsf T}T
 =\tfrac{w+1}{4}I+\tfrac{wq-1}{4}(I_q\otimes J_w)
 +\left(\tfrac{w(q-3)}4+\tfrac{w+1}2\right)J.
\]
Here \(wq\equiv1\bmod7\) and \(w+1\equiv a\bmod7\). After multiplying
by four to form the Gram of \(S\), the middle term disappears and the
identity coefficient is \(a\). The diagonal \(s\equiv1\bmod7\) gives
the remaining coefficient \(1-a\). The two elementary order-eight
blocks satisfy (1) by multiplication.
[Derivation of the tournament Gram](dyadic_tournament_designs.md#the-modular-design)

## A donor in the required progression

The short-interval theorem gives an integer \(E=O(3^{\log^* n})\),
which we take at least two, such that every positive multiple of \(2^E\)
up to \(n\) is an ordinary Hadamard order. Indeed its odd part has
dyadic threshold at most \(E\), and Sylvester doubling gives the rest.
Since \(\gcd(2^E,s-1)\mid4\mid n\), the two congruences
\[
                   h\equiv0\pmod{2^E},\qquad h\equiv n\pmod{s-1}
\]
are compatible. Take their largest solution at most \(n\). Then
\(g=n-h<\operatorname{lcm}(2^E,s-1)\le252\cdot2^E=o(n)\).
For large \(n\) this gives a positive donor \(H\) of order \(h\).
There are \(u=g/(s-1)\) distinct sites available to expand since
\(u=o(h)\). [Short-interval theorem and its uniform dyadic grid](friable_packet_orders.md)

## Checking both Gram matrices and the real spectrum

Let \(I\) denote the \(u\) selected donor indices. The \(n\)-by-\(h\)
replication matrix \(E_0\) has one unit row per unchanged index and
\(s\) copies per selected index. Start with \(E_0 H E_0^{\mathsf T}\).
In each expanded diagonal block \(i\), replace \(H_{ii}J_s\) by
\(H_{ii}S\). Call the resulting matrix \(Y\), and write \(Z\) for
the block diagonal change. All its nonzero blocks are
\(H_{ii}(S-J)\). Their row and column sums are zero modulo seven.

Now \(E_0^{\mathsf T}E_0\equiv I\), and both cross terms between
the replicated donor and \(Z\) vanish modulo seven, on either Gram
axis. The uncorrected row Gram is \(h E_0E_0^{\mathsf T}\equiv
n E_0E_0^{\mathsf T}\). In each expanded block, (1) gives
\((S-J)(S-J)^{\mathsf T}\equiv n(I-J)\). This changes its diagonal
Gram block \(nJ\) to \(nI\). The transposed calculation uses the
column Gram in (1) and proves the other congruence.

Over the reals, \(\|E_0\|^2\le s\), \(\|H\|=\sqrt h\) and
\(\|Z\|\le\|S-J\|\le2s\). This gives the asserted operator bound.
For the exact multiplicity, take \(x\in\mathbb R^h\) vanishing on
\(I\) with \(H^{\mathsf T}x\) also vanishing on \(I\). These are at
most \(2u\) linear constraints. Regard \(x\) as a vector on the
unchanged indices of \(Y\) by extending by zero on expanded fibres.
Then \(Y^{\mathsf T}x\) is precisely the same extension of
\(H^{\mathsf T}x\), since its coordinates on all the copies are zero.
Multiplying back gives \(YY^{\mathsf T}x=h x\), including zero on each
expanded fibre. Thus the exact multiplicity is at least
\(h-2u=n-g-2g/(s-1)\ge n-2g\).

If \(g>0\), any two different rows at one expanded site agree outside
its \(s\) columns. Their inner product is at least \(n-2s\); the
same statement holds for columns. Hence this particular modular
construction still has large individual correlations when expansion
is necessary. Its spectral conclusion concerns the proportion of
singular values. [Literal block, Gram and eigenspace checks](../tests/test_nearby_modular_sign_corners.py)

## What happens after deleting seven rows and columns

Take any \((n-7)\)-by-\((n-7)\) corner \(A\) of \(Y\). On the
retained rows let \(B\) consist of the seven deleted columns. The
full row congruence gives
\[
                nI-AA^{\mathsf T}\equiv BB^{\mathsf T}\pmod7 .
\]
Thus every such corner passes the one-prime rank test. When
\(g>0\), none meets the required real norm bound for \(n>520\).
Indeed \(g\) is divisible by both four and seven, so \(g\ge28\).
Deleting seven rows leaves at least two in the same expanded site,
since reducing all \(u\) sites to single rows would cost \(g\)
deletions. These two retained rows differ in at most \(s\le253\)
coordinates. Their inner product on the \(n-7\) retained columns is
at least \(n-7-2s>7\). The corresponding two-by-two principal
submatrix of the deficit has diagonal seven and negative determinant.
[Completion criterion](sign_core_border_completion.md)

This also gives a lower bound on the number of individual entries a
repair has to change. The retained rows from the expanded sites
contain at least \((g-7)/2\) disjoint pairs from common sites. A site
retaining \(t\) rows contributes \(\lfloor t/2\rfloor\ge(t-1)/2\).
In any corner of a true Hadamard matrix, two rows have Hamming
distance at least \((n-14)/2\), because the seven missing columns
can offset an inner product of magnitude at most seven. Each of the
disjoint pairs starts at distance at most \(s\). Changing \(A\)
into a completable corner therefore takes at least
\[
                     \frac{(g-7)(n-14-2s)}4
\]
entry changes. The same conclusion holds on the column axis.
