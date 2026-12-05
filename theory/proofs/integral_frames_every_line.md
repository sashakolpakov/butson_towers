# An integer square with almost all signs in every row and column

For every sufficiently large multiple \(n\) of four there is an integer
\(n\)-by-\(n\) matrix \(Y\) with
\[
 YY^{\mathsf T}=Y^{\mathsf T}Y=nI,\qquad
 \max_{\text{row or column }L}\#\{j: |L_j|\ne1\}
                 \le n^{4/5+o(1)} .
\]
A bound on the total number of exceptions can allow some rows to
consist entirely of zeros and large entries. Here we control every
line in the same square and keep the Gram identities exact.

## A symmetric conference matrix and its missing entries

Write \(n=4m\). Let \(p\equiv3\bmod4\) be prime and \(c=p+1\).
The skew Paley conference matrix \(C\) has indices
\(\{\infty\}\cup\mathbb F_p\). Take \(C_{\infty j}=1\),
\(C_{j\infty}=-1\), \(C_{\infty\infty}=0\) and \(C_{ij}=\chi(j-i)\)
on finite indices, with \(\chi\) the quadratic character and
\(\chi(0)=0\). Then \(CC^{\mathsf T}=pI\). This follows from
\(\sum_j\chi(j)=0\) and \(\sum_j\chi(j-a)\chi(j-b)=-1\)
for \(a\ne b\), since \((j-a)/(j-b)\) ranges over all residues except one.

Let \(P e_j=e_{-j}\) on finite indices and \(P e_\infty=-e_\infty\).
Since \(\chi(-1)=-1\), we have \(PCP=-C\). Consequently \(S=PC\)
is symmetric, \(S^2=pI\), and \(SP+PS=0\). Its zeros are exactly
the support of \(P\). In particular \(S_{00}=0\) and \(P e_0=e_0\).
These two identities allow us to enlarge selected coordinate groups
without losing integrality.

Let \(q\ge4\) be a power of two, \(t=q^2\), \(F_t\) the symmetric
Sylvester matrix, and \(H_k\) a symmetric Hadamard matrix. Index the
\(b=ckt\) spatial coordinates by triples \((a,i,j)\) with \(a\) an
index of \(S\), \(1\le i\le k\), \(1\le j\le t\). Put
\[
 W=S\otimes H_k\otimes F_t,\qquad D=P\otimes I_{kt}.
\]
These are symmetric, \(W^2=pktI\), \(D^2=I\), and \(WD+DW=0\).
Every nonzero \(t\)-by-\(t\) block of \(W\) is a signed \(F_t\).

Use \(L(w)\) for the matrix of left multiplication by a quaternion
in coordinates \(1,i,j,k\). For an integer quadruple \(x\) write
\(x'=x_1i+x_2j+x_3k\) and \(a_*=1+i+j+k\). Take the base matrix
\[
 (L(a_*)\otimes I_b)
 \big[I_4\otimes(W+x_0D)+L(x')\otimes I_b\big].
\]
The imaginary term is skew and commutes with the first term in
brackets. Its squared norm is \(\|x'\|^2\), while
\((W+x_0D)^2=(pkt+x_0^2)I\). Both Grams of the base are therefore
\(4(pkt+\|x\|^2)I\). The entries of \(L(a_*)\) are all signs.

## Enlarging groups of coordinates

Suppose \(b\le m\), \(\|x\|^2=m-pkt\), and \(z\) is a quaternion
of squared norm \(m\) with \(z\equiv x\bmod t\) coordinatewise.
Add \(g=m-b\) spatial coordinates, giving each a four-by-four block
\(L(a_*)L(z)\) on the diagonal. All the other entries involving these
new coordinates are zero. Both Grams are now \(nI_n\).

Use groups \((0,i,*)\) with distinct \(i\). Enlarge all \(d=t\)
indices in a group, or enlarge a quarter with \(d=t/4\) using
\(F_t=F_4\otimes F_{t/4}\). Write \(w=\sqrt d\) and \(s=w+1\).
Take a weighing matrix \(B\) of side \(d+s=w^2+w+1\) and weight \(d\).
Its entries are \(0,\pm1\), with exactly \(d\) signs in each row
and column. Such a matrix exists for every prime power \(w\).
[Seberry Wallis and Whiteman, Theorem 1](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/some-results-on-weighing-matrices/F49E4AA479613DD1CBA16713F3FA7EDA)

Assign \(s\) new coordinates to the group. Write \(B=[B_0\ B_1]\)
with \(d\) and \(s\) columns. Apply the orthogonal matrix
\[
       U=B\operatorname{diag}(F_d^{\mathsf T}/d,\ I_s/w)
\]
to these \(d+s\) spatial coordinates on every sheet, using the same
change on both axes. Indeed \(BB^{\mathsf T}=dI\) and the block
diagonal factor has both Grams \(I/d\).

For the \(W\) term, two enlarged groups have zero interaction since
both their outer labels are zero. Across an enlarged group and an
ordinary group, \(U\binom{F_d}{0}=B_0\). A full Walsh group uses
this identity once, and a quarter group uses it on each of four
signed copies of \(F_d\). Transposition handles the opposite axis.
On an enlarged group \(D\) fixes the old coordinates. Before the
common left factor \(L(a_*)\), the correction on this group was
\(L(x)\) on the old indices and \(L(z)\) on the new ones. It becomes
\[
          L(x)\otimes I_{d+s}+
          L(z-x)\otimes B_1B_1^{\mathsf T}/d .
\]
Since \(d\mid t\), this is integral. The correction has no coupling
from this group to any other. Thus we retain integrality everywhere
and the orthogonal changes preserve the Grams.

In a row from an enlarged group, each of the \(pk\) ordinary groups
with nonzero outer interaction supplies at least \(t(1-s/d)\)
spatial signs. A row of \(B_0\) has at most \(s\) zeros, and the
quarter construction repeats it four times. Each spatial sign gives
four real signs, and none meets the local correction. In an ordinary
row, each nonzero outer interaction supplies \(t\) spatial signs:
a column of \(B_0\) has weight \(d\) after the change. The \(D\) term
lies at outer zeros and the imaginary term can affect at most four
real signs at the row's own spatial index. The same count applies
to columns. Hence every line has at most
\[
                 4[m-pkt+pkt(2/q+4/q^2)+1]                    \tag{1}
\]
entries outside \(\{-1,1\}\).

## Choosing the dimensions at a prescribed odd index

First suppose \(m\) is odd. Let \(Q=Q(m)\) be a power of two such
that every positive multiple of \(Q\) through \(4m\) is a symmetric
Hadamard order. The symmetric donor theorem supplies such a step
with \(Q=m^{o(1)}\). Set
\[
         T=\frac{m^{1/5}}{Q^2\log m}.
\]
Take a power of two \(q\) in \([T/2,T]\) and a prime \(p\equiv3\bmod4\)
in \([T,2T]\), which exists for all sufficiently large \(m\) by the
prime number theorem in this fixed progression. Keep \(c=p+1\) and
\(t=q^2\). [Symmetric donor grid](friable_packet_orders.md#symmetric-hadamard-matrices)

Choose \(k\) divisible by \(4Q\) in the interval
\[
      \frac{m}{ct+q/4}\ \le k\le\ \frac{m}{ct+q/8}.
\]
Its length is \(\asymp m/T^5\gg Q\). Thus \(H_k\) exists and the
number \(g=m-ckt\) of new sites lies between \(kq/8\) and \(kq/4\).
The two increments \(q+1\) and \(q/2+1\) are coprime. As
\(g\gg m/T^2\gg q^2\), it is a nonnegative sum of these increments:
choose fewer than \(q+1\) copies of \(q/2+1\) giving the right residue
modulo \(q+1\); the remaining multiple of \(q+1\) is positive.
Any such sum has at most \(g/(q/2+1)<k\) terms. Distinct groups at
outer label zero accommodate all of them.

Write \(v=pkt\) for the spatial weight. The equality
\(m-v=kt+g\) gives
\[
              v\asymp m,\qquad m-v\asymp m/T .
\]
We next show how to match the two four-square vectors at this
particular \(v\). This avoids selecting a donor by enumerating
four-square representations.

## Matching the two norms

Put \(B=tQ\), and choose the nearest positive integer
\(a\equiv m\bmod4\) to \(v/B^2\). The latter tends to infinity.
The integer
\[
                 d=\frac{v/B+Ba}{2}
\]
is even, since \(4\mid k/Q\) and \(4\mid B\). We claim that
\(am-d^2\) is a positive sum of three squares. Indeed,
\[
       4B^2(am-d^2)=4B^2a(m-v)-(v-B^2a)^2 .
\]
The first term on the right is \(\asymp m^2/T\), while the second
is \(O(B^4)=O(T^8Q^4)=o(m^2/T)\). Moreover \(am-d^2\equiv1\bmod4\),
because \(a\equiv m\bmod4\) and \(m\) is odd. Legendre's three-square
theorem applies, so there is an integer quaternion \(u\) of norm
\(am\) and real part \(d\). [Three-square criterion](https://isa-afp.org/entries/Three_Squares.html)

We use the following factorization with a prescribed norm. If an
integer quaternion \(u\) has odd norm \(am\), then
\[
                   u=\bar e z,\qquad N(e)=a,\quad N(z)=m
\]
for integer quaternions \(e,z\). Here \(N\) is the sum of the four
coordinate squares. For completeness, work first in the Hurwitz
order \(\mathcal O\), whose elements have either four integer or
four strict half-integer coordinates. This order is norm-Euclidean,
so its one-sided ideals are principal.

For any prime \(\ell\mid a\), remove a left factor of norm \(\ell\).
If \(u\in\ell\mathcal O\), take any \(\pi\) of norm \(\ell\) by four
squares and write \(u=\pi\bar\pi(u/\ell)\). Otherwise
\(u\mathcal O+\ell\mathcal O=\pi\mathcal O\). From
\(\ell\in\pi\mathcal O\) we get \(N(\pi)\mid\ell^2\).
This norm cannot be one: a relation \(1=uf+\ell h\) would give
\(1\equiv N(u)N(f)=0\bmod\ell\) by taking norms. To justify this
congruence, the cross term in \(N(uf+\ell h)\) is \(\ell\) times the
integral reduced trace of \(uf\bar h\). Nor can \(N(\pi)=\ell^2\),
which would give \(\pi\mathcal O=\ell\mathcal O\). Thus \(N(\pi)=\ell\)
and \(u\in\pi\mathcal O\). Repeating for the prime factors of \(a\),
with multiplicities, gives \(u=\alpha\beta\) with the required
factor norms. This argument also covers nonprimitive \(u\).
[Voight, *Quaternion Algebras*, Chapter 11, §§3–4](https://jvoight.github.io/quat-book-v1.0.5.pdf#page=181)

There is a Hurwitz unit \(h\) such that \(\alpha h\) has integer
coordinates. Take \(h=1\) if \(\alpha\) is integral. Otherwise write
\(\alpha=(a_0+a_1i+a_2j+a_3k)/2\) with all \(a_i\) odd. In the
unit \(h=(s_0+s_1i+s_2j+s_3k)/2\), choose each sign so that the
four terms \(a_0s_0,-a_1s_1,-a_2s_2,-a_3s_3\) are one modulo four.
The real coordinate of \(\alpha h\) is integral, so its other
coordinates are integral as well. Now \(h^{-1}\beta=
\overline{\alpha h}\,u/a\) has coordinates with odd denominators
and belongs to \(\mathcal O\), hence is integral. Set
\(\bar e=\alpha h\) and \(z=h^{-1}\beta\).

The real part of \(\bar e z\) is the ordinary dot product
\(e\cdot z=d\). Taking \(x=z-Be\) now gives
\[
        x\equiv z\bmod t,\qquad
        N(x)=m-2Bd+B^2a=m-v.
\]
This supplies the two vectors for the enlarged groups. Substitution
in (1) bounds the number of exceptional entries on any one line by
\(O(m/T)=m^{4/5+o(1)}\).

## Restoring powers of two

Write a general target as \(n=2^j4u\) with \(u\) odd, and take the
uniform dyadic donor step through \(n\). If \(2^j\) is at least this
step, then \(n\) itself is a Hadamard order. Otherwise
\(2^j=n^{o(1)}\), so \(u=n^{1-o(1)}\). Tensor the constructed frame
at \(4u\) with the Sylvester matrix of order \(2^j\). Each old sign
produces \(2^j\) signs on each corresponding line, and each exception
produces \(2^j\) exceptions. Both Grams become \(nI\), and the
line bound is \(2^j(4u)^{4/5+o(1)}=n^{4/5+o(1)}\).

### The factor multiplying \(n^{4/5}\)

For odd \(m\), take \(T=(m/Q)^{1/5}/4\), where \(Q=m^{o(1)}\) is a
dyadic donor step through \(4m\). The interval for \(k\) has length
\[
 \frac{mq/8}{(ct+q/4)(ct+q/8)}\ \ge\ \frac{m}{256T^5}=4Q .
\]
Here \(q\ge T/2\) and both denominator factors are at most \(4T^3\)
for large \(T\). The interval therefore contains a multiple of \(4Q\).
Also \(g\asymp m/T^2\gg q^2\), as required for the two enlargement sizes.
In the norm calculation take \(B=t\). Both \(v/B=pk\) and \(B\) are
divisible by four, so \(d\) is even. We have \(v/B^2\asymp m/T^4\to\infty\),
and the ratio of the rounding error \(O(B^4)\) to \(m^2/T\) is
\(O(T^9/m^2)=O(m^{-1/5})\). The norm matching thus goes through, and
(1) gives \(O(m^{4/5}Q^{1/5})\) exceptions per line.

For arbitrary \(n=4\cdot2^j u\) with \(u\) odd, use a single symmetric
donor step \(Q\) through \(n\). If \(2^j\ge Q\), the grid gives an
exact sign matrix. Otherwise \(u\ge n/(4Q)\), so \(Q=u^{o(1)}\) and
the odd-index estimate applies with this same \(Q\). Doubling gives
\[
 O\!\left(2^j u^{4/5}Q^{1/5}\right)
   =O\!\left(n^{4/5}(2^jQ)^{1/5}\right)
   =O\!\left(n^{4/5}Q^{2/5}\right).
\]
The [symmetric order bound](../../manuscripts/hadamard_orders_in_short_intervals.tex) permits
\(Q=2^{\lceil 2^{C3^{\log^* n}}\rceil}\) for an absolute \(C\). For each
fixed \(r\ge1\), \(3^{\log^* n}=o(\log^{(r+2)}n)\), hence
\(Q=(\log^{(r)}n)^{o(1)}\). In particular, for every fixed \(r\ge1\)
and \(\epsilon>0\), every sufficiently large multiple of four admits
the stated integer square with \(O(n^{4/5}(\log^{(r)}n)^\epsilon)\)
exceptions in each row and column.

The [literal replay](../tests/test_integral_frames_every_line.py)
checks both full integer Grams and the individual line bounds. It
includes both enlargement sizes in the same square and the norm
matching at an odd index congruent to seven modulo eight. Run
from the repository root with

~~~sh
env PYTHONPATH=src:. .venv/bin/python -m pytest -q theory/tests/test_integral_frames_every_line.py
~~~
