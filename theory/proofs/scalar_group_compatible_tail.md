# Orthogonal sign columns for the remaining tail

Fix \(A>0\). For a relative-density-one set of lengths \(4\mid n\),
the scalar group construction admits a choice of its two Paley inputs
for which
\[
   r(n)\ge\ell M=n-w,\qquad w\le n/(\log n)^A,
   \qquad r(w)\ge M.
\]
Here \(r(w)\) counts orthogonal sign rows of length \(w\). Thus the
last inequality supplies a \(w\)-by-\(M\) sign matrix \(T\) with
\(T^{\mathsf T}T=wI_M\). In the top \(\ell M\) rows, the part on the
last \(M\) columns consists of the rows of \(H_M\), each repeated
\(\ell\) times. Its Gram is \(\ell M I_M\), so adjoining \(T\) makes
those \(M\) columns mutually orthogonal with squared norm \(n\).
Their inner products with the other columns still have to be controlled.
[Scalar group transfer](scalar_group_deficit.md) · [Other corner equations](scalar_group_wings.md)

## Which tail lengths suffice?

Use the parameters and intervals of the density-one proof on \([X,2X]\).
Write \(L=\log X,\ a_*=A+2\). A prime \(\ell\equiv3\pmod4\) lies
between \(L^{a_*}/2\) and \(L^{a_*}\), \(t=\ell+1\), \(g\) is a power
of two with \(g\asymp X^{1/2}L^{a_*+3}\), and
\[
       D=\ell g,\qquad B=X/L^{2a_*+2},\qquad U\asymp B/D.
\]
The cell representation uses \(n=D(p+1)+(q+1)\) with both prime
inputs \(3\bmod4\). Put \(h=p+1,\ M=q+1,\ d=gh-M\). On the cells
we have \(d\asymp B,\ M\asymp X/t\), and
\[
          w=M+\ell d=gh+(\ell-1)d,
          \qquad w-M\asymp w/L^2,\qquad 4\mid w.
\]
Fix any \(E>2\), for example \(E=3\). Call a length \(w\) good if it
admits the rational square of Gram \(wI_w\) from the density-one
theorem with at least \(w-w/(\log w)^E\) entire sign rows and
columns. Then \(r(w)\ge M\) for all large \(X\). In the full range \(cX/t\le w\le C X/t\) only
\(O_A((X/t)L^{-2/5})\) admissible lengths can violate this sufficient
condition, by the simultaneous conclusion of the proof of the same
density estimate and a covering by a bounded number of dyadic intervals. [Density-one estimate, equation (1)](scalar_group_density_one.md)

We count the representations that use one of these bad lengths.
Choose the target cells as a partition, shortening the end cells if
necessary, within the intervals used for the density proof. Each
representation then has a unique target cell. Using a covering with
bounded multiplicity changes the following estimates by a fixed factor.
In all but \(O_A(XL^{-2/5})\) admissible targets, the total weight
\(F\) is at least \(c_0 U\). Each representation has weight at most
\(L^2\) times a fixed constant. The original weight also counts prime
powers. In each cell their total contribution to \(\sum_n F\) is
\(o_A(BU L^{-1})\). Indeed, writing \(P\asymp X/(tg)\) and
\(x\asymp X/t\), there are \(O(\sqrt P\log P)\) proper prime powers
in the whole range of the first input and \(O(\sqrt x\log x)\) in
that of the second. Bound the number of possibilities for the other
input by \(O(B)\) and \(O(U)\), respectively, and each weight by
\(O(L^2)\). Both \(P/U\) and \(x/B\) are powers of \(L\) up to constant
factors. Summing over \(O_A(X/B)\) cells gives \(o_A(XU L^{-1})\).

## Multiplicity of one tail length

Fix \(w\) in the range above. From \(w=g(p+1)+(\ell-1)d\) and
\(0<d\ll B\), the possible \(p\) lie in a single interval of
length \(O_A(\ell B/g)\). Also
\[
                    w=D(p+1)-(\ell-1)(q+1).
\]
Since \(\gcd(D,\ell-1)=2\), put \(b=(\ell-1)/2,\ a=D/2\), and
\(e=(w-D+\ell-1)/2\). The equation is \(ap-bq=e\), where
\(\gcd(a,b)=1\). Thus \(p=p_0+bz\) and \(q=q_0+az\) for an integer
\(z\) in an interval of length \(O_A(B/g)\). We may take
\(0\le p_0<b\) and \(q_0=(ap_0-e)/b\). The determinant of the two
forms has absolute value \(|e|\). It is nonzero because
\(w\asymp X/t\gg D\), and \(|abe|\le X^{O_A(1)}\).

Write \(H=C_A B/g\), increasing the constant to contain the full
interval for \(z\). We have \(H=X^{1/2+o(1)}\). The two-prime upper
sieve bounds the number of its prime pairs by
\[
            \ll \frac{H}{(\log H)^2}(\log\log X)^{O(1)}.          \tag{1}
\]
For completeness, at primes \(s\nmid 2abe\) the product of the two
linear forms has exactly two forbidden residues modulo \(s\). A fixed
prime divisor of either form rules out prime pairs, since the actual
primes \(p,q\) exceed every prime factor of \(ab\), whose odd factors
divide either \(\ell\) or \(b\). Otherwise omit the primes dividing
\(2abe\) from the sieve. Removing their local factors costs at most
\(\prod_{s\mid 2abe,\,s>2}(1-2/s)^{-1}\ll(\log\log X)^{O(1)}\).
Indeed the factors are bounded by a fixed constant times the square
of the usual totient product, as the remaining Euler product converges.
The standard bound \(m/\varphi(m)\ll\log\log(3m)\) applies here.
The remainder at squarefree sieve level \(d'\) is \(O(2^{\omega(d')})\)
by residue counting on the \(z\)-interval. The Selberg upper sieve with
cutoff \(H^{1/10}\) now gives (1), exactly as in the interval proof.
Both actual primes exceed the cutoff. [Interval sieve proof](scalar_group_interval.md#counting-distinct-orders)

Multiplying (1) by \(O(L^2)\) bounds the total weight at this \(w\)
by \(O_A((B/g)(\log\log X)^{O(1)})\). Summing over bad \(w\) gives
\[
    \ll_A \frac X t L^{-2/5}\frac Bg(\log\log X)^{O(1)}
     \ll_A XU L^{-2/5}(\log\log X)^{O(1)}=o(XU).
\]
Except at \(O_A(XL^{-2/5}(\log\log X)^{O(1)})\) targets, the sum of
this weight and the proper-prime-power weight is less than \(c_0 U/2\).
At each remaining target with \(F\ge c_0 U\) some pair of primes
has a good tail length. This proves the claim in each dyadic interval.

More generally, given a fixed \(J>0\), one may obtain
\((w-M)/M\asymp (\log X)^{-J}\) along the same density-one conclusion.
In the density-one construction replace \(K/g\) by
\(L^{-2a_*-J}\) up to integer rounding, take
\(B=X/L^{2a_*+J}\), and choose the power of two \(g\asymp
X^{1/2}L^{a_*+J+2}\). The relation \(th\asymp X/g=o(K)\)
holds since \(g^2/(X L^{2a_*+J})\asymp L^{J+4}\).
The window lengths and the ratios \(P/U,x/B\) remain within fixed
powers of \(L\), and the modulus in the variance argument still has
size \(x^{1/2+o(1)}\). All its estimates apply with constants depending
on \(A,J\). Using the simultaneous conclusion for \(w\) with any fixed exponent
\(E>J\) and repeating the same fixed-\(w\) sieve proves the assertion.

## Two internally orthogonal families on each axis

Put \(k=\ell d=w-M\), and choose a good \(w\) as above. Take a rational
square \(V\) of Gram \(wI_w\) with at least \(w-e\) entire sign rows
and columns, where \(e=\lceil w/(\log w)^E\rceil<k\) for large \(w\).
Independently permute its rows and its columns so the last \(M\) of
each consist of signs. Write
\[
             V=\begin{pmatrix}V_{11}&V_{12}\\V_{21}&V_{22}\end{pmatrix},
             \qquad (\text{block sizes }k,M).
\]
In particular \(V_{12},V_{21},V_{22}\) have sign entries.
Replace any non-sign entries in \(V_{11}\) by signs to obtain \(V'_{11}\).
The \(w\)-by-\(M\) column frame \(T=(V_{12}^{\mathsf T},V_{22}^{\mathsf T})^{\mathsf T}\)
and the \(M\)-by-\(w\) row frame \((V_{21},V_{22})\) share precisely
\(V_{22}\). Their column and row Grams are both \(wI_M\).

In the scalar-deficit square \(X\), keep a set \(R\) of \(M\) row
groups and a set \(C\) of \(M\) column groups. Write \(D_r,D_c\)
for their complements. Let \(P_R,P_C\) repeat each group coordinate
\(\ell\) times, and let \(H_r,H_c\) be Hadamard matrices of order
\(M\). With successive block sizes \(\ell M,k,M\) on both axes, take the sign square
\[
  Y=\begin{pmatrix}
     X_{R,C} & X_{R,D_c} & P_RH_r\\
     X_{D_r,C} & V'_{11} & V_{12}\\
     H_c^{\mathsf T}P_C^{\mathsf T} & V_{21} & V_{22}
  \end{pmatrix}.
\]
The first \(\ell M\) rows have Gram \(nI_{\ell M}\). On the first two
blocks these are exactly the retained rows of \(X\) on all its columns.
The scalar-deficit identity there gives Gram \(nI_{\ell M}-MP_RP_R^{\mathsf T}\),
and their last block supplies \(MP_RP_R^{\mathsf T}\). The same
calculation on the first \(\ell M\) columns uses \(P_C\) and \(H_c\).
For the last \(M\) rows, the first block contributes
\(H_c^{\mathsf T}P_C^{\mathsf T}P_CH_c=\ell M I_M\), and the last
two blocks contribute \(wI_M\). For the last \(M\) columns, the top
block contributes \(H_r^{\mathsf T}P_R^{\mathsf T}P_RH_r=\ell M I_M\),
and its tail contributes \(T^{\mathsf T}T=wI_M\). Since \(\ell M+w=n\),
these two Grams are \(nI_M\). Thus on each axis the first \(\ell M\)
indices and the last \(M\) indices give two disjoint internally
orthogonal families, covering \(n-k\) indices. Their cross Gram has
many nonzero entries, as the estimate below shows.

Among the first \(k\) columns of \(V\), at least \(k-e\) also consist
entirely of signs. They are pairwise orthogonal vectors of length
\(w\) in \(\ker(T^{\mathsf T})\), a space of dimension \(k\). Their
entries survive the replacements in \(V_{11}\). The first \(k\) rows
of \(V\) give the analogous sign vectors perpendicular to its last
\(M\) rows. The exponent \(E>J\) can be chosen arbitrarily large
before taking the density limit, so these directions span all but
at most \(\lceil w/(\log w)^E\rceil\) dimensions of the respective
orthogonal complements within the tails.

## Inner products between the two families

For the square \(Y\) just displayed, let \(e\) count the pairs
consisting of one of the first \(\ell M\) rows and one of the
last \(M\) rows with nonzero inner product. Uniformly in the
choice of the smaller tail frames and their orientations,
\[
 e\ \ge\
 \frac{n(kM-dw)-wk^2}{(k+d)^2}
       =(1-o(1))\,\frac{nM}{k}.                                \tag{2}
\]
The same estimate holds for column pairs from the two families.
Their contribution alone exceeds the mixed stopping threshold by
a factor tending to infinity. Equation (2) concerns the displayed
two-sided prescription. The more flexible one-sided completion
permits different entries throughout the bottom physical rows.
[One-sided completion formula](scalar_group_one_wing.md)

Let \(E\) be the cross Gram of the row families, and let \(Q_R\)
subtract the row means within the retained groups. The first block
of \(E\) is \(X_{R,C}P_C H_c\), which is constant within each row
group. The last block contributes \(P_RH_r V_{22}^{\mathsf T}\),
also group-constant. Let \(Q_D\) subtract the means within the
deleted column groups. The middle block therefore gives
\[
              Q_R E=X_{R,D_c} Q_D V_{21}^{\mathsf T},
\]
using that each physical block preserves both the constants and
their orthogonal complement. The squared operator norm of \(V_{21}\)
is at most \(w\) because its rows, together with \(V_{22}\), have
Gram \(wI_M\). Thus the squared Frobenius norm of
\(Q_D V_{21}^{\mathsf T}\) is at least \(kM-dw\): removing the
group means subtracts a projection of rank \(d\).

On group contrasts the full \(X\) multiplies squared lengths by \(n\).
After applying \(X\) to the deleted-column contrasts, omitting the
\(k\) deleted physical rows subtracts at most
\(\|X_{D_r,D_c}\|_F^2\|Q_DV_{21}^{\mathsf T}\|_{\rm op}^2\le k^2 w\).
Consequently \(\|Q_RE\|_F^2\ge n(kM-dw)-k^2w\).

Fix one column of \(E\) and one retained row group. Only the middle
block of \(E\) varies within that group. In a normalized Hadamard
core, two rows differ in \(t/2\) positions. In a signed block
\(J_\ell-2I\) they differ in two positions, and in a constant
block they agree. Thus over \(d\) deleted groups the inner products
in question have diameter at most \(td=k+d\). If a zero occurs,
the sum of squared deviations from the mean is at most the sum
of squares about zero. Otherwise all \(\ell\) entries are nonzero
and each differs from the mean by at most \(k+d\). In both cases
the squared deviations sum to at most \((k+d)^2\) times the number
of nonzeros. Summing over groups and columns proves (2).
Here \(w/M\to1,\ d/k=1/\ell\to0,\ k/n\to0\), which gives the
displayed asymptotic. Transposition proves the column assertion.
