# Using orthogonal sign words on parts of an omitted coordinate set

For every sufficiently large multiple \(n\) of four, there is a symmetric
ordinary sign square for which
\[
          p_r=p_c\le \frac{(\log n)^{13/3+o(1)}}{n}.
\]
For every sufficiently large multiple of sixteen the exponent is
\(4+o(1)\). Here \(p_r\) and \(p_c\) concern uniformly chosen pairs of
distinct rows and columns. The matrices below have rank \(o(n)\).

The construction starts with the [Hadamard matrices on subproducts](crt_pair_probability.md).
Two row types can see different coordinates of the same column. On
coordinates visible only to the row, we assign orthogonal sign words to
parts of the coordinate set. Rows in different parts then cancel before
the spatial inner product is taken. We allocate more words to the row
types that would otherwise contribute more failed pairs.

## Choosing the widths

Write \(N=n/4,\ X=\log N,\ Y=\log X\). Use the fourth powers
\(r_1,\ldots,r_s\) of the odd primes up to \(4Y\), excluding five and
starting with \(r_1=81\). Put \(F=\prod_j r_j\). Beginning at \(F\),
multiply by fourth powers of successive primes above \(4Y\) while
the product stays at most \(N/(XY)\). Then include the largest power
\(5^{4b}\) that fits, if \(b>0\). Call these additional factors
\(p_1,\ldots,p_k\), put \(P=\prod_i p_i,\ L=PF,\ R=N/L\).
The factors are pairwise coprime, including the optional power of five.
The prime number theorem gives
\[
 R\asymp XY,\quad F=X^{16+o(1)},\quad k=O(X/Y),\quad
 s=O(Y/\log Y),\quad \max_i p_i=O(X^4),\quad \sum_j r_j=X^{o(1)}.
\]
Indeed the last ordinary prime is \(O(X)\), and the tuning factor is
smaller than the next unused fourth power. The final product lies
within a factor \(5^4\) of its target. In particular \(F\ge\max_i p_i\).
Both \(\sum_i p_i^{-1/2}\) and \(\sum_j r_j^{-1/2}\) are bounded,
by comparison with the sum of the inverse squares of the positive
integers and one extra term for the tuning factor.

A regular type \((i,j)\) omits coordinates of sizes \(p_i,r_j\).
A regular type \(j\) omits only \(r_j\), and type \(D\) omits none.
Let \(M=ks+s+1\) be the number of regular types. For a type \(\alpha\)
write \(S_\alpha\) for its omitted set, \(d_\alpha\) for the product
of its omitted sizes, and \(a_\alpha\) for its copy count. Each copy
has \(4L/d_\alpha\) spatial positions, including the Klein coordinate.
A possible additional type \(E\) omits nothing and has \(e\le3\) copies.

Fix \(1/4\le\delta\le1/2\), set \(K=\lceil X\rceil\) and
\[
       B_i=\lceil 16(K+M+p_i^\delta)\rceil,\qquad
       B=\lceil 16(K+M)\rceil .
\]
We give the exact integer allocation. For each \(i\), take
\(\Lambda_i=\sum_j(B_i+r_j)F/r_j\), and choose the unique \(m_i\) in
\([\Lambda_i,\Lambda_i+p_i)\) satisfying
\[
                      4(P/p_i)m_i\equiv N\pmod {p_i}.
\]
Choose \(c_{ij}\in[B_i,B_i+r_j)\) with
\(c_{ij}F/r_j\equiv m_i\bmod r_j\). The difference
\(m_i-\sum_j c_{ij}F/r_j\) is a nonnegative multiple of \(F\), at most
\((s+1)F\). Increase \(c_{i1}\) by \(r_1\) times this multiple's
quotient by \(F\). Then \(a_{ij}=4c_{ij}\) and
\(\sum_j c_{ij}F/r_j=m_i\). Uniformly in \(i,j\),
\[
                         a_{ij}\asymp K+p_i^\delta ,
\]
since \(M=O(K)\), \(\max r_j=O(Y^4)\) and \(r_1\) is fixed.
The integer \(Z=(N-\sum_i4(P/p_i)m_i)/P\) exists by the primary
congruences. Choose \(c_j\in[B,B+r_j)\) with
\(4c_jF/r_j\equiv Z\bmod r_j\), and set \(a_j=4c_j\asymp K\).
Finally put
\[
 A=(Z-\sum_j4c_jF/r_j)/F,\qquad e=A\bmod4,\qquad a_D=A-e.
\]
All inverses used here exist since the factors are odd and coprime.
The total cost in units of \(L\) before allocating \(D,E\) is
\[
  \sum_{i,j}\frac{a_{ij}}{p_i r_j}+\sum_j\frac{a_j}{r_j}=O(K).
\]
This follows from the reciprocal-square sums and
\(p_i^{\delta-1}\le p_i^{-1/2}\). Thus \(A=R-O(K)\sim R\),
and all regular copy counts are multiples of four and exceed
\(12(M+1)\) for large \(N\). The total width is exactly \(4N\).
If \(16\mid n\), then \(4\mid N\), and the oddness of \(L\) gives
\(e=0\) from the width equation.

## Assigning words and counting possible partners

All sums in the next definitions range over regular types:
\[
 S_0=\sum_\alpha a_\alpha,\qquad
 w_\alpha=\frac{a_\alpha}{\sqrt{d_\alpha}},\qquad
 S_1=\sum_\alpha w_\alpha,\qquad Q=\sum_\alpha d_\alpha .
\]
For types \(\alpha,\beta\), let \(h_{\alpha\beta}\) be the product
of sizes in \(S_\beta\setminus S_\alpha\), with empty product one.
In a column of type \(\beta\), rows of type \(\alpha\) can carry
\(h_{\alpha\beta}\) different labels on these private coordinates.
Partition them into
\[
 t_{\alpha\beta}=\min\!\left(h_{\alpha\beta},
         1+\left\lfloor\frac{a_\beta w_\alpha}{12S_1}\right\rfloor\right)
\]
parts whose sizes differ by at most one. Assign a separate sign word
of length \(a_\beta\) to each part and source type. Choose all of
these words mutually orthogonal within the family for \(\beta\).
One further word stands for \(E\); switching coordinates makes that
word all plus. There is room since the number of words required is at
most \(1+M+a_\beta/12\le a_\beta/3\). Graham and Shparlinski show
that every sufficiently large length \(m\) divisible by four has a
family of \(m/2-o(m)\) orthogonal sign words.
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Let \(U_\beta(\alpha,x)\) be the word assigned to the private part
containing the row position \(x\). For the family carried by \(E\)
use the constant word for every source. For row \((\alpha,u,x)\) and
column \((\beta,v,y)\), multiply the usual symmetric Hadamard entry
on their common coordinates by
\[
                    U_\beta(\alpha,x)_v\,U_\alpha(\beta,y)_u .
\]
The square is symmetric and every block meeting \(E\) uses the
original spatial kernel.

In regular columns of type \(\beta\), summation over \(v\) kills
pairs from different source types. For two rows of the same regular
type \(\alpha\), it also kills pairs in different private parts.
The two remaining word factors depend only on column coordinates
in \(S_\alpha\setminus S_\beta\). Neither spatial kernel uses these
coordinates, so their sum gives a scalar. The spatial inner product
forces agreement on the Klein coordinate and every coordinate
outside \(S_\alpha\cup S_\beta\). Thus for each fixed row there are
at most \(a_\alpha\lceil h_{\alpha\beta}/t_{\alpha\beta}\rceil\)
possible partners through this summation type, including the row
itself in the count.

Let \(\bar d_{\rm fail}\) denote the mean number of distinct failed
partners. The regular row types have proportions \(a_\alpha/(R d_\alpha)\).
The contribution just counted is at most
\[
  \frac{1}{R}\sum_{\alpha,\beta}\frac{a_\alpha^2}{d_\alpha}
                 \left\lceil\frac{h_{\alpha\beta}}{t_{\alpha\beta}}\right\rceil
  \ \le\
  \frac{M}{R}\sum_\alpha\frac{a_\alpha^2}{d_\alpha}
  +\frac{12 S_1^2}{R}\sum_\beta\frac{d_\beta}{a_\beta}.       \tag{1}
\]
Indeed the ceiling is at most
\(1+12 h_{\alpha\beta}S_1/(a_\beta w_\alpha)\), including when all
parts are singletons, and \(h_{\alpha\beta}\le d_\beta\).

Two \(E\) rows meet unmodified kernels in all regular columns.
Through type \(\beta\) their spatial labels must agree off \(S_\beta\),
including the Klein coordinate. This adds at most \(e^2Q/R\) to the
mean degree. An \(E\) row and a regular row have orthogonal words
in every regular summation type. Finally, in columns of type \(E\),
the native marginal identity forces two rows to agree on their
common coordinates. Given their types \(\alpha,\gamma\), the fraction
of spatial pairs agreeing there is at most \(d_\alpha d_\gamma/(4L)\).
Averaging over both row types and multiplying by \(n\) bounds the
additional mean degree by \((S_0+e)^2/R\). This term occurs only if
\(e>0\). These bounds can count a diagonal or a pair more than once.
They bound the actual distinct-pair probability by
\(\bar d_{\rm fail}/(n-1)\) with the estimated mean degree on top.

## The exponents

The choice of widths gives
\[
 S_1=O(R),\quad S_0\le X^{1+4\delta+o(1)},\quad
 Q\le X^{5+o(1)},\quad
 \sum_\beta d_\beta/a_\beta\le X^{5-4\delta+o(1)}.
\]
For the first inequality use the sums of \(p_i^{-1/2},r_j^{-1/2}\)
and \(\sum_i p_i^{\delta-1/2}\le k\). For the last inequality bound
the double-omission terms by
\((\sum_j r_j)\sum_i p_i^{1-\delta}\). The remaining two bounds
follow from \(k\le X^{1+o(1)}, \max_i p_i=O(X^4)\) and \(s=X^{o(1)}\).

The first term in (1) is \(O(M S_1^2/R)=X^{2+o(1)}\); the second is
at most \(X^{6-4\delta+o(1)}\). The \(E,E\) terms through regular
columns are at most \(X^{4+o(1)}\), and the summation through \(E\)
costs at most \(X^{1+8\delta+o(1)}\). Balancing the last exponent
with \(6-4\delta\) gives \(\delta=5/12\) and the asserted exponent
\(13/3\). When \(E\) is absent, choose \(\delta=1/2\) instead to
obtain exponent four.

At the level of powers of \(X\), widening the full type does not
improve these estimates. If \(R=X^{\rho+o(1)}\) with \(\rho\ge1\),
the terms to balance in the presence of \(E\) have exponents
\(\rho+5-4\delta\) and
\(2\max(\rho,1+4\delta)-\rho\). Their maximum is at least
\(4+\rho/3\), by balancing the first with \(2+8\delta-\rho\).
The constraint \(a_D\ge12(M+1)\) entails \(\rho\ge1\) for this
schedule, since \(k=X^{1+o(1)}\). This calculation optimizes the
displayed upper estimates within these width choices.

At a fixed position of a type \(D\) row, changing its copy multiplies
each whole column type by a single sign. Indeed \(S_D\) is empty, so
the family for \(D\) uses only one word for each source type. These
rows span at most \(M+1\) dimensions per position. There are \(4L\)
positions and \(O(KL)\) rows outside type \(D\). Consequently the
whole square has rank \(O(KL)=O(n/Y)\). The pair bound measures
progress toward the stopping threshold; these matrices themselves
have dependent rows.


There is a direct lower bound for this construction. At one full
spatial position, rows of different full copies agree up to a single
sign on all columns of type \(D\). These columns occupy a \(1-o(1)\)
fraction of the square. Thus all such pairs fail, and the mean number
of failed partners is at least
\((a_D/R)(a_D-1)\asymp R\asymp(\log n)\log\log n\).
Recovering the constant in the stopping criterion would require a
different choice of entries in the full block.
