# Repairing complete layers after a Hadamard crop

For every sufficiently large multiple of four \(n\) we construct an
invertible sign square \(Z\) of order \(n\) with the following properties.
At least \(n-n^{3/4+o(1)}\) singular values are exactly \(\sqrt n\), and
\(\|Z\|_{\rm op}\le(1+o(1))\sqrt n\). The construction begins with a
ternary weighing matrix of order \(R=n+d\), where \(d=n^{3/4+o(1)}\).
There is an integer \(0\le e=o(d)\) such that at least \(n-e\) singular
values of \(Z\) lie in \([(1-o(1))\sqrt n,(1+o(1))\sqrt n]\).

To obtain this last bound, delete \(q\) complete layers of physical
indices. The deleted columns of an inner Hadamard matrix identify the
subspace on which this operation loses norm. We partition one group
of outer coefficients into \(q\) disjoint matrices of equal weight.
Each fills holes on one of those directions. The resulting square
has order \(n+e\), so only the last \(e\) deletions can still leave
singular values outside the stated interval.

## The outer design and its \(q\) parts

We use the [Paley construction and its weight allocation](paley_gram_defect.md).
In its notation \(h=3^{2j+1}+1=4s\), with \(s\) odd, \(S\) is the
skew conference matrix of order \(h\), and \(H\) is a symmetric
Hadamard matrix of the same order satisfying \(HS=-SH\). At a
symmetric Hadamard order \(b\) divisible by four and coprime to \(s\),
fix \(H_b=H_b^{\mathsf T}\) and put \(a=hb\). The three inner matrices
are \(H\otimes H_b\), \(H\otimes I_b\), and \(S\otimes H_b\), of
weights \(a,h,a-b\), respectively.

Let \(r=r_0q\), where \(r_0\) is dyadic and \(q=4^k\). At order \(r_0\)
the symmetric form of Robinson's design has disjoint, anticommuting
coefficients with weights \(1,2,2,4,4,\ldots,r_0/4,r_0/4\), totalling
\(r_0-3\). The three discarded unit coefficients remain available as
signed permutations in the original design. All coefficients came
from that design by a common signed column permutation. Consequently
the sum over *any* subset of the original coefficients, including
discarded ones, has operator norm equal to the square root of its
total weight. [Robinson, Lemma 3.2](https://doi.org/10.1017/S0004972700023327)

Use a nondegenerate alternating bilinear form \([\, ,\,]\) on
\(\mathbb F_2^{2k}\) and write \(H_q(i,j)=(-1)^{[i,j]}\).
This is a symmetric Hadamard matrix by character orthogonality. For
each \(g\in\mathbb F_2^{2k}\), retain its entries on \(j=i+g\)
and set all others to zero, obtaining \(P_g\). On this support the
entry is \((-1)^{[i,g]}\). These signed permutations are symmetric
involutions and satisfy
\[
 H_q=\sum_g P_g,\qquad P_gP_f=(-1)^{[g,f]}P_{g+f}=P_fP_g .
\]

Allocate weights \(z,u,x,w\) in the base design of order \(r_0\).
The corresponding retained coefficient sums are \(D_z,D_u,D_x\);
the \(w\) part is set aside. Define
\[
\begin{split}
 M&=D_z\otimes H_q\otimes H+D_x\otimes H_q\otimes S,\\
 N&=D_u\otimes I_q\otimes H,\qquad
 W=M\otimes H_b+N\otimes I_b .
\end{split}
\]
In \(W\) the middle type has \(I_q\) on the new indices. The other
two use all of \(H_q\). The dense third type splits into \(q\)
disjoint parts \(D_x\otimes P_g\), each a weighing matrix of weight
\(x\), with its original signs. The outer anticommutations and the
identities for \(H,S\) give, on both axes,
\[
 MM^{\mathsf T}=\nu I,\quad NN^{\mathsf T}=hu I,\quad
 MN^{\mathsf T}+NM^{\mathsf T}=0,\qquad
 \nu=q\{hz+(h-1)x\}.
\]
The corresponding transposed products satisfy the same identities.
Thus \(W\) is a ternary weighing matrix at order \(R=rhb\) and
weight \(b\nu+hu\). We next make this weight exactly \(n\).

## Choosing the orders and assigning the digits

Fix \(0<\eta<1/8\). Take the largest permitted
\(h\le n^{1/4-\eta}\) and the least dyadic \(r\ge n^{1/2+\eta}\).
Then \(h\asymp n^{1/4-\eta}\) and \(b_*=n/(rh)\asymp n^{1/4}\).
Let \(Q=n^{o(1)}\) be a dyadic grid spacing divisible by four
whose multiples through \(n\) are symmetric Hadamard orders.
The symmetric short-interval theorem gives such a grid by Walsh
doubling. Put \(J=2\cdot4^{\omega(s)}=n^{o(1)}\). Every \(J\)
consecutive integers include one coprime to \(s\), by inclusion-exclusion
as in the Paley proof. [Symmetric grid and coprimality bound](paley_gram_defect.md#choosing-the-orders)

Choose \(q\) as the least power of four at least
\((Q(J+2)+\log n)^2\). Thus \(q\to\infty\), \(q=n^{o(1)}\),
\(r_0=r/q\) is eventually a power of two at least eight, and
\(Q(J+2)=o(q)\). Choose a multiple \(b\) of \(Q\), coprime to \(s\),
in \([b_*+q,b_*+q+Q(J+2)]\). We obtain
\[
 d=R-n=rhq+e,\qquad 0\le e\le rhQ(J+2)=o(rhq),\qquad b\sim b_* .
\]

Write \(\Delta=(r_0-3)qa-n=d-3qa\). As \(r/b^2\gg n^\eta\)
up to a fixed constant and \(hq/b=o(1)\), for large \(n\)
\[
             4q^2ab\le\Delta<rb/4,\qquad \Delta\sim rhq .
\]
In fact \(q^2ab/(rhq)=qb^2/r\to0\) and \(qa/(rhq)=b/r\to0\).
The required equations are
\[
 z+u+x+w=r_0-3,\qquad
 \Delta=(qa-h)u+bq x+qa w .
\]
First solve \(hu\equiv n\pmod{bq}\). Since \(h=4s\) and
\(\gcd(s,bq)=1\), this fixes \(u\) modulo \(bq/4\).
Increasing \(u\) by that modulus changes
\(E=(\Delta-(qa-h)u)/(bq)\) by \(-s(qb-1)\), which is odd.
One of the eight representatives \(0\le u<2bq\) gives \(8\mid E\).
Let \(T_0\) be the least power of two at least \(2bq\). Select
\(0\le w<T_0/4\) by \(sw\equiv E/4\pmod{T_0/4}\).
Then \(w\) is even and \(x=E-hw\) is a multiple of \(T_0\).

Both \(u<2bq\) and \(w<bq\), so
\((qa-h)u+qa w<3q^2ab\). This proves \(x\ge0\), while
\(x\le\Delta/(bq)<r_0/4\). The two sets of binary digits of \(u,w\)
below \(T_0\) use at most two copies of each weight and only \(u\)
can use weight one. All digits of \(x\) are at or above \(T_0\).
The above scale bounds also give \(T_0<r_0/4\) eventually. Assign
every remaining coefficient to \(z\). This realizes the equations
with actual coefficients, and gives \(b\nu+hu=n\). Furthermore
\[
 x=(1+o(1))\frac{rh}{b},\qquad b\sqrt{x}=(1+o(1))\sqrt n ,
\]
because the two subtracted terms are \(O(q^2ab)=o(\Delta)\).

## Deleting layers and filling their directions

Delete the same \(q\) inner sites \(L\subseteq[b]\) from the rows and
columns at each of the \(rh\) outer sites. Write \(J_b=[b]\setminus L\),
\(G=H_b[J_b,J_b]\), \(T=H_b[J_b,L]\), and \(C=H_b[L,L]\). Here \(J_b\)
is an index set; write \(\mathbf J_h\) for the all-ones matrix below.
From \(H_b^2=bI\),
\[
 GT=-TC,\qquad T^{\mathsf T}T=bI-C^2,\qquad G^2=bI-TT^{\mathsf T}.
\]
We have \(\|C\|_{\rm op}\le q\) and \(q^2=o(b)\). Thus \(T\) has rank
\(q\) and all its singular values are \((1+o(1))\sqrt b\).
The space \(\mathcal S=\operatorname{im}T\) and its orthogonal complement
are invariant under the symmetric matrix \(G\). Its restriction to
\(\mathcal S\) has norm at most \(q\), since it is similar to \(-C\).
On \(\mathcal S^\perp\), \(G^2=bI\).

Identify the \(q\) deleted labels with the \(q\) indices \(g\) and let
\(t_g\) be their columns in \(T\). The retained weighing block
\(M\otimes G+N\otimes I_{b-q}\) has both Grams \(nI\) on
\(\mathbb R^{rh}\otimes\mathcal S^\perp\). On
\(\mathbb R^{rh}\otimes\mathcal S\) its operator norm is at most
\(q\sqrt\nu+\sqrt{hu}=o(\sqrt n)\).

The \(S\)-diagonal of each dense-type block is empty. On its \(g\)th
outer part fill it with
\[
          F_C=\sum_g (D_x\otimes P_g\otimes I_h)\otimes t_gt_g^{\mathsf T}.
\]
The outer supports for distinct \(g\) are disjoint and each dyad is
a sign block. This fill vanishes on \(\mathbb R^{rh}\otimes\mathcal S^\perp\)
and has image in \(\mathbb R^{rh}\otimes\mathcal S\). After reordering
indices, its restriction there is
\[
 (I\otimes T)\,\operatorname{diag}_g(D_x\otimes P_g\otimes I_h)
             (I\otimes T)^{\mathsf T}.
\]
The middle operator has every singular value equal to \(\sqrt{x}\).
The outer factors are invertible between the \(q\)-coordinate model
and \(\mathcal S\); their singular values lie in
\([\sqrt{b-q^2},\sqrt b]\). Consequently every singular value of
this restriction lies in \([(b-q^2)\sqrt{x},b\sqrt{x}]\).
Adding back the retained weighing block gives singular values
\((1+o(1))\sqrt n\) on the whole space, uniformly in the choice of \(L\).

It remains to fill the completely empty and the sparse-type holes.
These fills can be defined before cropping. Let \(D_0\) be the sum
of the weight-\(w\) group and the three discarded units, so
\(\|D_0\|_{\rm op}=\sqrt{w+3}\). Use the following three terms:
\[
\begin{split}
 &D_0\otimes H_q\otimes\mathbf J_h\otimes H_b,\\
 &D_u\otimes(H_q-\operatorname{diag}H_q)\otimes\mathbf J_h\otimes H_b,\\
 &D_u\otimes I_q\otimes\mathbf J_h\otimes(H_b-\operatorname{diag}H_b).
\end{split}
\]
Here each diagonal denotes the diagonal matrix extracted from the given
Hadamard matrix. The first term fills whole blocks, the second fills
the off-diagonal \(q\)-sites of the \(u\) group, and the third fills
the off-diagonal \(b\)-sites at its remaining positions. The three
supports are disjoint and, together with \(F_C\), fill exactly the
holes. The sum has rank at most \(3rb\). Its operator norm is at most
\[
 h\sqrt b\{\sqrt{q(w+3)}+(\sqrt q+1)\sqrt u\}
       +h(\sqrt b+1)\sqrt u=O(qa)=o(\sqrt n).
\]
Restricting it to the retained sites preserves both upper bounds.
The resulting sign square \(Y\) of order \(n+e\) therefore has
**all** singular values in \([(1-o(1))\sqrt n,(1+o(1))\sqrt n]\).

## Returning to the prescribed order

Retain any \(n\) rows of \(Y\). Their Gram is a principal submatrix
of \(YY^{\mathsf T}\), so all eigenvalues are \((1+o(1))n\). These
rows are independent. Select any \(n\) columns giving a nonsingular
minor \(Z\). Deleting the \(e\) other columns subtracts a positive
semidefinite matrix of rank at most \(e\) from the row Gram.
Interlacing leaves at least \(n-e\) singular values of \(Z\) in the
same interval, and all singular values obey its upper bound.

The original weighing block restricted to the sites of \(Z\) has Gram
\(nI-KK^{\mathsf T}\) for some \(n\times d\) matrix \(K\).
The dense-type fill has rank at most \(rhq\), and the other fills have
rank at most \(3rb\). Thus the exact Gram defect has rank at most
\(d+2rhq+6rb=O(n^{3/4+\eta})\). This calculation, the relative
spectral bounds, and \(e/d\to0\) hold for each fixed \(\eta\).
To obtain the simultaneous statement, take \(\eta_j\downarrow0\)
and thresholds increasing to infinity. Beyond the \(j\)th threshold
require that the rank be at most \(n^{3/4+2\eta_j}\), that
\(\left|\log d/\log n-3/4\right|\le1/j\), and that both \(e/d\) and
the relative errors in the singular-value interval be at most \(1/j\).
At each order use the largest applicable \(j\).

The [finite control](../tests/test_repairing_deleted_layers.py) checks
the individual signed outer parts, the two Gram identities, the
restricted singular scales and the remaining hole supports by exact
integer matrix arithmetic.

## How much Gram error remains?

We can make the last deletion account for the leading term in the
squared Gram error. This also identifies which directions would need
another repair. Write \(g=rh\) and \(G_0=Q(J+2)\). Choose the first
admissible \(b\) at or above \(b_*+q+G_0\). The same coprimality
argument puts it at most \(G_0\) further on. Now
\[
  gG_0\le e\le 2gG_0,\qquad d=gq+e,\qquad
  \theta=\frac{e}{gq}\asymp\frac{G_0}{q}=o(1).
\]
All previous allocations still work. At each fixed \(\eta\), both
\(\theta\) and \(1/\theta\) are \(n^{o(1)}\). In particular, a fixed
negative power of \(n\) is negligible relative to \(\theta\).

Consider the square of side \(n+e\) just after the dense holes have
been filled. On the \(gq\) directions in \(\mathbb R^g\otimes\mathcal S\)
its singular values differ from \(\sqrt n\) by \(O(\theta\sqrt n)\).
Indeed the weight allocation gives \(bqx=d+O(q^2ab)\). Thus
\[
  \frac{b^2 x}{n}
  =\frac{gb}{n}\bigl(1+\theta+O(qb^2/r)\bigr)=1+O(\theta).
\]
Here \(gb=n+d\), \(d/n\ll\theta\), and \(qb^2/r=n^{-\eta+o(1)}\).
The factor \(q^2/b\) from \(T^{\mathsf T}T\), and the relative
operator bound \(q/\sqrt b+\sqrt{hu/n}\) from the retained weighing
block, are also negligible relative to \(\theta\). Every other
singular value is exactly \(\sqrt n\). The Frobenius norm of the
Gram error at this stage is therefore
\(O(n\sqrt{gq}\,\theta)=o(n\sqrt e)\).

The remaining holes have degree \(d-bqx=O(q^2ab)\) per original
row. This is \(o(e)\), since \(q^2ab/e=O(q^2b^2/(rG_0))\).
Their filling has Frobenius norm \(o(\sqrt{ne})\). Both before and
after this filling the operator norm is \(O(\sqrt n)\), so the change
in the Gram matrix has Frobenius norm \(o(n\sqrt e)\). Consequently
the fully signed square satisfies
\[
                    \|YY^{\mathsf T}-nI_{n+e}\|_F=o(n\sqrt e).
\]
All these estimates also hold with the two axes interchanged.

For any final crop let \(K\) consist of its \(n\) retained rows in
the last \(e\) deleted columns. Exactly, \(ZZ^{\mathsf T}\) is the
corresponding principal submatrix of \(YY^{\mathsf T}\) minus
\(KK^{\mathsf T}\). Since \(K\) is a sign rectangle,
\(\operatorname{tr}K^{\mathsf T}K=ne\); its squared operator norm
is at most \((1+o(1))n\). Cauchy–Schwarz on its \(e\) squared
singular values gives \(\|KK^{\mathsf T}\|_F\ge n\sqrt e\), and
the trace times the squared operator norm yields the matching upper
bound. Thus every final crop, including the invertible minor, obeys
\[
 \|ZZ^{\mathsf T}-nI+KK^{\mathsf T}\|_F=o(n\sqrt e),\qquad
 \|ZZ^{\mathsf T}-nI\|_F^2=(1+o(1))n^2e=o(n^2d).
\]
The same diagonal choice of thresholds as above gives the estimates
with a single parameter choice at each order.

There is a direct way to see what happens to the smallest singular
values. In any sign square \(Y\) of order \(n+e\), with \(1\le e\le n\),
choose an \(e\)-dimensional subspace containing the columns of \(K\).
The trace of \(ZZ^{\mathsf T}\) on that subspace is at most
\(e\|Y\|_{\rm op}^2-ne\). The variational principle therefore gives
\[
  \frac1e\sum_{j=n-e+1}^n\sigma_j(Z)^2
             \le \|Y\|_{\rm op}^2-n,\qquad
    \sigma_1(Z)\ge\cdots\ge\sigma_n(Z).
\]
Here the right side is \(o(n)\). Another deletion from this parent
therefore cannot make a Hadamard matrix. To retain the progress made
on the complete layers, the next repair must also restore the scale
on the final erased panel.

## Choosing the last rounding independently of the symmetric grid

The number of completely deleted layers can be an odd integer \(k\)
slightly smaller than the dyadic auxiliary order \(q\). With this choice
the final deletion count satisfies
\[
             g\le e<3g,\qquad g=rh\asymp n^{3/4}.
\]
The preceding spectral conclusions still hold, including the leading
error \((1+o(1))n^2e\). The spacing of the symmetric Hadamard orders
used to choose \(b\) no longer multiplies the bound on \(e\).

**The missing positions at order \(q\).** Write \(q=2^\ell\), with
\(\ell\ge2\). We need a symmetric Hadamard matrix \(\widehat H_q\)
commuting with a symmetric weighing matrix of any prescribed weight
\(j<q\). Take
\[
 F=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 U=F^{\otimes\ell},\qquad
 P=J\otimes I_2^{\otimes(\ell-2)}\otimes J.
\]
The matrix \(P\) is a symmetric signed permutation commuting with \(U\).
For \(2\le i\le\ell\), set
\[
      T_i=F^{\otimes(i-1)}\otimes J\otimes I_2^{\otimes(\ell-i)} .
\]
The \(T_i\) are skew, pairwise anticommute, have respective weights
\(2^{i-1}\), and anticommute with both \(P\) and \(U\). These
identities follow from \(FJ=-JF\). Their supports and the support of
\(I\) are disjoint. In fact \(T_i\) occupies exactly the binary
index differences whose last nonzero coordinate is \(i\).
Write \(j=\epsilon_0+\sum_{i=2}^\ell\epsilon_i2^{i-1}\) in binary.
Then
\[
 B_j=\left(\epsilon_0 I+\sum_{i=2}^\ell\epsilon_iT_i\right)P,
 \qquad \widehat H_q=UP
\]
are both symmetric and commute. To check commutation, if \(A\) is
the factor in parentheses, then \(PAP=A^{\mathsf T}\) and
\(AU=UA^{\mathsf T}\). Also \(B_j^2=jI\) and
\(\widehat H_q^2=qI\). Right multiplication by \(P\) translates
every support by the same binary index difference. Thus the complement
of \(|B_j|\) is the disjoint union of exactly \(q-j\) permutation
supports, one for each missing binary difference.
[Dyadic weighing generators of Geramita, Pullman and Wallis](https://doi.org/10.1017/S0004972700040703)

**Choice of \(b,k\) and \(e\).** Keep \(h=4s,r,b_*=n/(rh)\) and
the symmetric grid spacing \(Q\) as above. Let \(t\) be the least odd
integer at least \(b_*+1\). Choose a dyadic \(q\) at least
\((Q(2\cdot9^{\omega(s)}+2)+\log n)^2\), taking the least such power
so that \(q=n^{o(1)}\). Choose a multiple \(b\) of \(Q\) just below
\(t+q\) satisfying \(\gcd(b(b-t),s)=1\).

For completeness, write \(b=Qy\). Each odd prime \(p\mid s\)
excludes \(\nu_p\le2\) residue classes for \(y\), since \(Q\) is a
power of two. In \(M\) consecutive integers the count avoiding them
is at least
\[
 M\prod_{p\mid s}(1-\nu_p/p)-\prod_{p\mid s}(1+\nu_p).
\]
This is inclusion-exclusion, with at most one unit of rounding error per
simultaneous residue class. The two products are respectively at least
\(3^{-\omega(s)}\) and at most \(3^{\omega(s)}\). Therefore a choice
exists among the last \(2\cdot9^{\omega(s)}\) multiples of \(Q\)
below \(t+q\).
As \(s\le n\), the factorial bound used above gives
\(9^{\omega(s)}=n^{o(1)}\).

Now \(k=b-t\) is odd, coprime to \(s\), and \(k=q-o(q)>0\).
Use \(j=q-k\) in the commuting pair. The target number of final
deletions is exactly
\[
     e=rh(b-k)-n=g(t-b_*),\qquad 1\le t-b_*<3,\qquad d=gk+e.
\]

**New dense coefficient and allocation.** In the definition of \(M\)
use \(\widehat H_q\) for \(H_q\), and replace its dense inner
coefficient \(\widehat H_q\otimes S\) by
\[
                 K=\widehat H_q\otimes S+B_j\otimes I_h .
\]
The summands have disjoint supports. Their cross terms in both Grams
cancel because \(S\) is skew and \(B_j\) commutes with
\(\widehat H_q\). Thus \(K\) has weight \(q(h-1)+j=qh-k\).
It is amicable on both axes with \(\widehat H_q\otimes H\) and
\(I_q\otimes H\): for the skew summand this follows from \(HS=-SH\);
for the symmetric summand it follows from commutation. Thus both
Grams of \(W\) are still \(nI\) once
\[
        \nu=qh z+(qh-k)x,\qquad b\nu+hu=n .
\]

Let \(r_0=r/q\), \(\Delta=(r_0-3)qa-n=d-3qa\). As before
\(\Delta\sim gk\), \(q^2ab=o(\Delta)\) and \(\Delta=o(r_0bk)\).
The allocation equation becomes
\[
                 \Delta=(qa-h)u+bkx+qa w .
\]
Solve \(hu\equiv n\pmod b\). If \(u\) increases by \(b/4\), the
integer \(E=(\Delta-(qa-h)u)/b\) changes by the odd integer
\(-s(qb-1)\). Among the \(8q\) representatives below \(2bq\) choose
the one giving \(8q\mid E\). Let \(P_0\) be the least power of two
at least \(2bq\). We have \(\gcd(qh,kP_0)=4q\), because \(s\) is odd,
\(\gcd(s,k)=1\), \(k\) is odd, and \(8q\mid P_0\). The congruence
\[
                  qh w\equiv E\pmod{kP_0}
\]
has a least nonnegative solution \(w<kP_0/(4q)\le P_0/4\). This
solution is even, as is seen after division by \(4q\) and reduction
modulo two. Set \(x=(E-qh w)/k\). It is divisible by \(P_0\),
positive for sufficiently large \(n\) since \(u,w=O(bq)\), and
less than \(r_0/4\). The digits of \(u,w,x\) therefore use the
same available coefficients as before. All others go to \(z\).
In particular
\[
                   bkx=d+O(q^2ab),\qquad x\sim g/b .
\]

Delete \(k\) inner sites everywhere and assign one of the \(k\)
permutation supports missing from \(B_j\) to each deleted site.
On the \(h\)-dimensional diagonal of a dense block this fills exactly
the remaining holes. Each outer part has both Grams \(xI\).
The calculation on \(\operatorname{im}T\) uses these Grams and the
disjoint supports; the individual permutations need no additional
commutation property. With \(k\) in place of the number of deleted
sites, that calculation gives singular scales between
\((b-k^2)\sqrt{x}\) and \(b\sqrt{x}\) for the dense fill. The other
three fills and their rank and norm bounds are unchanged.

Finally set \(\theta=e/(gk)\asymp 1/k\). We still have
\[
   b^2x/n=1+O(\theta),\qquad d-bkx=O(q^2ab)=o(e).
\]
Indeed \(qb^2/r=n^{-\eta+o(1)}\), and \(q^2ab/e=O(q^2b^2/r)=o(1)\).
The relative errors \(k^2/b\), \(k/\sqrt b\), and \(\sqrt{hu/n}\)
are negligible compared with \(\theta\). The Frobenius argument above
therefore gives \((1+o(1))n^2e\) for every final crop, with the
same invertible-minor conclusion. In taking diagonal thresholds one
can keep \(n^{3/4}/10\le g\le2n^{3/4}\) uniformly: these constants
come from the fixed geometric spacing of \(h\) and the dyadic spacing
of \(r\). Hence \(e=\Theta(n^{3/4})\) also for the simultaneous
parameter choice.

The actual signs in the holes now satisfy the concentration condition
on *both* axes. To see this, partition the original weighing matrix
into blocks \(A,B,C',D\), with \(A\) the final \(n\)-square crop,
and put \(F=Z-A\), \(E=Z^{\mathsf T}Z-nI\). Write
\(h_F=\|F\|_F^2=nd-\|D\|_F^2\sim nd\). In the trace calculation
for an exact completion there is now one extra term:
\[
 \|FA^{\mathsf T}\|_F^2
 =\|BD^{\mathsf T}\|_F^2-2\langle BD^{\mathsf T}C',F\rangle
                         +\langle A^{\mathsf T}A,E\rangle .
\]
Since \(Z\) is a sign square, \(\operatorname{tr}E=0\).
The last inner product is therefore
\(-\langle {C'}^{\mathsf T}C',E\rangle\), of absolute value at most
\(n\sqrt d\,\|E\|_F=O(n^2\sqrt{de})=o(nh_F)\).
The first two terms have combined absolute value at most
\(n(d^2+2d\sqrt{h_F})=o(nh_F)\). It follows that
\[
 \|F{C'}^{\mathsf T}\|_F^2=(1-o(1))n h_F,\qquad
 \|F^{\mathsf T}B\|_F^2=(1-o(1))n h_F.
\]
Here the first identity uses
\(A^{\mathsf T}A+{C'}^{\mathsf T}C'=nI\); the second follows
by transposition. The deleted rows and columns capture almost the
entire transformed squared norm of the signs placed in the holes.
[Necessary condition for an exact filling](weighing_crop_completion.md#a-necessary-condition-on-the-deleted-rows)
