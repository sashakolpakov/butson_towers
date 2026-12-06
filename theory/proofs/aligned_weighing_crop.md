# Concentrating the erased panel in three inner classes

At every sufficiently large order \(n=4m\), one can choose the principal crop
of a symmetric weighing matrix so that every row's zero columns contain a
large space mapped almost entirely into the deleted rows. The same holds
with the two axes exchanged. In addition, a family of actual sign fillings
solves the Gram equations outside three inner classes. The remaining problem
is an exact weighted matrix equation on those classes. We have not proved
that it has a solution.

## Where to delete

Use the [three-weight construction](low_rank_gram_completion.md), with
outer order \(r\) the least power of two at least \(n^{3/5}\). Its inner
orders are chosen as follows. Write \(Q=n^{o(1)}\) for the common dyadic
grid of symmetric Hadamard orders, and \(T=(Q+\log n)^2\). Choose
\[
 h=4\cdot3^{4j}\asymp n^{1/5}/T,\qquad
 b=4Qk\le \frac{n}{r(h-1)}
\]
with \(b\) maximal subject to \(3\nmid k\). Consecutive eligible \(h\)'s
have ratio 81, and the gap in eligible \(b\)'s is at most \(8Q\). Thus
\(b\asymp n^{1/5}T\). Put \(a=hb\), \(R=ra\), and set
\[
 e=n-r(h-1)b,\qquad d=R-n=rb-e.
\]
Here \(0\le e\le8rhQ=o(rb)\), \(a\asymp n^{2/5}\), and
\(d/a^2\to\infty\). The arithmetic allocation in the three-weight
construction applies: \(h/4\) is odd and coprime to \(b\); its reserve has
size at most \(2a\), which \(d\) pays for since \(d>a(2a+2)\).
The reserve itself fits because \(a=o(r)\). We obtain
\[
 W=S_z\otimes H_h\otimes H_b+
   S_u\otimes H_h\otimes I_b+
   S_y\otimes I_h\otimes H_b,\qquad W^2=nI_R .
\]
The outer coefficient sums are symmetric, have disjoint supports,
anticommute and square to \(zI,uI,yI\), respectively. The allocation gives
\(u<2b\), \(y<hb\). There are \(w=r-z-u-y=(1+o(1))d/a\) completely
blank outer tiles in each outer row. Indeed
\(a(r-z)=d+hu+by\), while \(u+y=O(a)=o(d/a)\).

Take \(H_h\) to be a symmetric Bush-type Hadamard matrix. Such a matrix
exists at every order \(4v^4\) with \(v\) odd. It has \(\sqrt h\) equal
classes; its diagonal blocks are all ones and its other blocks have
zero row and column sums. In particular \(H_h\mathbf1=\sqrt h\,\mathbf1\)
and every diagonal entry is one. The order \(b/4\) lies on the symmetric
grid. We take \(H_b=H_4\otimes H_{b/4}\), with \(H_4\) symmetric and all
four diagonal entries one. The order-four Bush matrix has these properties.
[Muzychuk and Xiang](https://arxiv.org/abs/math/0501026)

Choose one inner site \(p\) among the \(h\) sites. Of the \(rb\) physical
sites whose \(h\)-index is \(p\), retain just \(e\), all with \(b\)-indices
in a set \(L\) of size \(\lceil e/r\rceil\). Delete the other \(d\) sites
on both axes, and denote their set by \(D\). For later use we can retain
the \(e\) sites in pairs under a fixed-point-free outer involution
\(\sigma\) whose tiles are entirely blank. Each of the three omitted skew
unit coefficients, after the common right multiplier, supplies such an
involution through its unsigned support. Take complete \(b\)-levels and
as many outer pairs as needed at the last level; \(e\) and \(r\) are even.

## What each row can send to the deleted panel

Let \(\Gamma_i\) be the \(w\) completely blank outer tiles for physical
row \(i\), and \(S_i\) its full set of zero columns. Write
\(\phi=H_he_p\) and take
\[
 V_b=\{v:v_j=(H_bv)_j=0\text{ for all }j\in L\}.
\]
Thus \(\dim V_b\ge b-2|L|=(1-o(1))b\). In the columns indexed by \(S_i\)
consider
\[
 X_i=\mathbb R^{\Gamma_i}\otimes\operatorname{span}(\phi)\otimes V_b .
\]
For every \(x\in X_i\) we have the exact identity
\[
             \|W_{D,S_i}x\|^2=[n-(1-1/h)by]\,\|x\|^2 .
\]
Indeed \(H_h\phi=he_p\), so the first two channels land in the \(p\) slab.
All three vanish at its \(e\) retained sites by the two conditions on \(v\).
Only the third channel can land outside the slab. Its total squared norm
is \(by\|x\|^2\); the \(p\) coordinate carries \(1/h\) of that norm
because \(\phi\) is a sign vector. The identity follows by orthogonality
of \(W/\sqrt n\). Symmetry gives the column assertion.

In particular \(\dim X_i\ge(1-o(1))d/h=n^{3/5+o(1)}\).
Every one of the strip norm ratios in the
[necessary concentration condition](weighing_crop_completion.md) is
at least \(1-by/n=1-O(n^{-2/5+o(1)})\). Their combined deficit is
\(O(by)=o(d)\). The vectors giving this estimate need not be signs.

## The remaining weighted equation

The \(h\)-indices have three classes: the singleton \(p\), the \(+1\)
sites of \(\phi\) other than \(p\), and its \(-1\) sites. Their sizes are
\(1,(h+\sqrt h-2)/2,(h-\sqrt h)/2\). The space of functions constant
on these classes is
\[
 U_h=\operatorname{span}(\mathbf1,e_p,\phi).
\]
It is invariant under \(H_h\) by regularity and \(H_h\phi=he_p\).
Write \(U=\mathbb R^r\otimes U_h\otimes\mathbb R^b\).
All deleted coordinate axes lie in \(U\), and \(W\) preserves \(U\).
Thus every erased panel column, restricted to the crop, belongs to the
retained class space \(U'\) of dimension \(3rb-d\).

Use the following symmetric filling of the retained zeros. In wholly
blank outer tiles prescribe signs arbitrarily by the row and column
classes, keeping the outer and \(b\)-indices as part of the class
labels. Use the same rule on the zeros in the \(S_u\) tiles, where the
allowed \(b\)-indices differ. Transposed entries get equal signs. For
the \(S_y\) tiles set
\[
 E_b=I_4\otimes H_{b/4},\qquad D_b=H_b-2E_b,
 \qquad F_y=S_y\otimes(J_h-I_h)\otimes D_b .
\]
The diagonal choice for \(H_4\) makes \(D_b\) a sign matrix.
Also \(2E_b\) commutes with \(H_b\) and \((2E_b)^2=bI\).
The class-constant fills vanish on \(U^\perp\), and all fillings
preserve \(U\). On \(U^\perp\), the filled third channel acts as
\(S_y\otimes I_h\otimes 2E_b\), because \(J_h\) vanishes there.
This channel commutes on the inner factors with the first two, and its
squared weight is the original \(by\). The outer anticommutation now
proves \(Z^2=nI\) on \(U^\perp\) for every filling in this family.
Taking the principal crop leaves this whole space intact. If \(y>0\),
the change on it has rank \(r(h-3)b/4\): \(H_4-2I_4\) has rank one
and \(S_y\) is invertible. The construction can therefore change the
action on many directions while retaining their exact Gram.

Let \(P\) have the retained class indicators as its columns, and put
\(N=P^{\mathsf T}P\). Compute the integer quotient \(B\) from \(ZP=PB\);
each entry is the sum from one row into the indicated column class.
The physical symmetry gives \(B^{\mathsf T}N=NB\). Since the Gram on
\(U^\perp\) is already exact, a choice of these signs gives a Hadamard
matrix **if and only if**
\[
                         B^{\mathsf T}NB=nN .
\]
The quotient has just \(3rb-d=n^{4/5+o(1)}\) rows. Its entries include
the original dense donor contributions, so they cannot be prescribed
independently.

The fill \(F=Z-W_{\rm crop}\) itself can be made invertible on \(U'\).
This establishes the range requirement
\(\operatorname{im}(W_{\rm kept,deleted})\subseteq\operatorname{im}F\).
For each outer pair \(i,\sigma i\), the two lists of retained types have
the same length \(v\ge2\) by the paired choice of sites. In the completely
blank tile between them each sign variable joins one type on either side,
giving the complete bipartite graph \(K_{v,v}\). Select a Hamiltonian
cycle in each of these graphs. In the determinant of \(F|_{U'}\) in
class-value coordinates, consider the product of the signs on all the
selected cycles. It uses as many different signs as the degree of the
determinant. Exactly two orientations of each cycle contribute: a
permutation using every selected edge once has to orient each cycle
consistently. The orientations have the same permutation sign, and
each term has weight \(\det N\), the product of the target class
multiplicities. Thus the coefficient is \(\pm2^{r/2}\det N\).
Terms with repeated variables have lower degree after imposing
\(s^2=1\) and cannot cancel it. Some assignment makes this determinant
nonzero. This range statement does not prescribe singular values on
the erased panel; the weighted equation above remains to be solved.

The literal order-404 check uses a donor of order 512, with 108 deleted
sites. It verifies the norm identity on several independent modes and the
full Gram restriction on all within-class differences. [Exact replay](../tests/test_aligned_weighing_crop.py)
