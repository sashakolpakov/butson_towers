# Exact singular values and the number of failed pairs

Let \(X\) be a square sign matrix of order \(n\). Write
\[
 D=XX^{\mathsf T}-nI,\qquad D'=X^{\mathsf T}X-nI,\qquad
 u=\operatorname{rank}D=\operatorname{rank}D'.
\]
Exactly \(n-u\) singular values of \(X\) are \(\sqrt n\). Join two
rows if their inner product is nonzero, and form the same graph for
columns. Write \(e_r,e_c\) for the edge counts and \(r,c\) for the
numbers of vertices incident to at least one edge. Call the other
labels clean. When \(u=0\), \(X\) is Hadamard.

For \(u>0\), put \(\theta=un/(rc)\). Then \(0<\theta\le1\), and
\[
  2e_r\ \ge\ \frac{rn}{c}(2-\theta),\qquad
  2e_c\ \ge\ \frac{cn}{r}(2-\theta).
  \tag{1}
\]
In particular,
\[
 \frac{e_r+e_c}{n}\ \ge\
       \frac12\left(\frac rc+\frac cr\right)(2-\theta).
 \tag{2}
\]
The earlier bound \(e_r+e_c\ge n\) follows immediately.
[The pair-count argument](gram_pair_threshold.md)

## The projection onto the Gram defect

The clean columns are mutually orthogonal and have squared norm
\(n\). The projector onto their joint perpendicular space has
diagonal \(c/n\) at every coordinate. Each clean column \(x_j\)
satisfies \(X^{\mathsf T}x_j=ne_j\), hence \(Dx_j=0\).
Consequently the projector \(P\) onto \(\operatorname{im}D\) has
diagonal entries \(\ell_i\le c/n\). These entries vanish off the
active rows and sum to \(u\). This gives \(u\le rc/n\).

For an active row \(i\), the normalized vector \(De_i/\|De_i\|\)
is supported on its neighbors \(N(i)\). Its rank-one projector is
bounded above by \(P\). Taking the diagonal sum over \(N(i)\) gives
\[
                  1\le\sum_{j\in N(i)}\ell_j .
\]
It follows first that every active degree \(d_i\) is at least \(n/c\).
Summing over active \(i\), then using \(\ell_j\le c/n\) on the
nonnegative excess degrees, gives
\[
 r\le\sum_j\ell_j d_j
    \le\frac{un}{c}+\frac cn\left(2e_r-\frac{rn}{c}\right).
\]
This is the row inequality in (1). Transposition proves the column
inequality. For integer rounding one may use \(k=\lceil n/c\rceil\)
in the same argument to obtain
\[
            2e_r\ge kr+\frac nc\max(0,r-ku).
\]

## Near equality forces clean rows and columns

Suppose \(u>0\) and \(e_r+e_c\le(1+\varepsilon)n\), where
\(0\le\varepsilon<1\). Both factors on the right of (2) are at
least one. Thus
\[
   un\le rc\le\frac{un}{1-\varepsilon},\qquad
   \max(r/c,c/r)\le
            1+\varepsilon+\sqrt{\varepsilon(2+\varepsilon)} .
 \tag{3}
\]
In particular, when \(\varepsilon=o(1)\),
\(r,c=(1+O(\sqrt{\varepsilon}))\sqrt{un}\).
For the [all-order singular-value bound](exact_bulk_singular_values.md),
\(u\le n^{3/4+o(1)}\). A non-Hadamard square with this rank bound
and \(e_r+e_c\le(1+o(1))n\) must have all but at most
\(n^{7/8+o(1)}\) individual rows orthogonal to every other row.
The same conclusion holds for columns.

There is an arithmetic restriction on the rank at this scale. Write
\(e_r+e_c=n+h\), with \(h=o(n)\), and set
\(d=\lceil n/c\rceil,\ f=\lceil n/r\rceil\). Then
\[
           cd=n+O(h),\qquad rf=n+O(h),\qquad udf=n+O(h).
\]
Indeed \(rd+cf\le2(n+h)\) by the minimum degrees, whereas
\(rn/c+cn/r\ge2n\). Subtracting gives
\((r/c)(cd-n)+(c/r)(rf-n)\le2h\). Both terms are nonnegative,
and \(r/c=1+O(\sqrt{h/n})\) by (3). This proves the first two
estimates. For the third, use \(udf=\theta(cd)(rf)/n\) and
\(1-h/n\le\theta\le1\). Subtracting
\(d=(n+O(h))/c\) and \(f=(n+O(h))/r\) gives
\[
         |d-f|=O\!\left(\sqrt{h/u}+h/\sqrt{un}\right).
\]
Thus along a sequence with \(h=o(u)\), the integers \(d,f\) must
eventually agree and \(n/u=d^2+O(h/u)\). A rank sequence for which
\(n/u\) stays a positive distance from every integer square cannot
approach the minimum within \(o(u)\) pairs.

Conversely, if every row is active and \(u=o(n)\), the matrix has
at least \((2-o(1))n\) failed pairs across the two axes. Indeed set
\(t=c/n\). If \(t\le1/4\), the first factor in (2) is at least two.
If \(t\ge1/4\), the second factor is at least \(2-4u/n\).
When both axes are fully active, (2) gives \(e_r+e_c\ge2n-u\).
Flipping one entry in any Hadamard matrix of order \(n>2\) attains
this last bound. On each axis the altered label has \(n-1\) nonzero
inner products and every other pair remains orthogonal, so each
defect has rank two. Large singular-value multiplicity alone
therefore gives no strict pair estimate.

## Equality and the stopping probability

At \(e_r+e_c=n\) and \(u>0\), (2) forces \(r=c\) and \(rc=un\).
All active row and column degrees equal \(d=n/r\), a positive
integer, and \(n=ud^2\). The equality classification gives \(u/2\)
components \(K_{d,d}\) on each axis. If \(d>1\), it is even.
Switching signs and compressing the active groups gives a sign square
of order \(u\), with \(u=2\) or \(4\mid u\). Replacing this square
by a Hadamard matrix of order \(u\), when available, repairs the
original matrix. [Classification and block replacement](gram_pair_equality.md)

At \(n\equiv4\pmod8\) the integer \(u\) is even at equality.
An even \(d\) would make \(8\mid ud^2\), so \(d=1\) and \(u=n\).
It follows that at these orders any non-Hadamard square with \(u<n\)
has \(e_r+e_c\ge n+1\).

For a law on sign squares let \(p\) be the probability that a uniform
pair fails, choosing the row or column axis with equal probability.
Then \(n(n-1)p=\mathbb E(e_r+e_c)\). For any law supported on
\(u<n\) at \(n\equiv4\pmod8\),
\[
 \Pr(X\text{ is Hadamard})\ \ge\
                   1-\frac{n(n-1)}{n+1}\,p .
\]
Even the non-strict estimate \(p\le1/(n-1)\) would give success
probability at least \(1/(n+1)\) per draw. At other orders the same
conclusion applies to the output *after repair* if a Hadamard matrix
is available at every compression order \(u\) that arises at equality.
Either application still requires an upper estimate on the pair
counts from the sampler.

A clean row enforces \(u<n\), since its coordinate vector belongs to
\(\ker D\). Any compatible pair of prescribed orthogonal sign frames
can keep every prescribed row and column and make one chosen row
clean by balancing each remaining row on its free entries.
[Balancing the free signs](partial_frame_margins.md#one-clean-row)

There is also a direct test using two independent draws at any order.
Let \(S=e_r+e_c\) and \(S'\) be the count on the second draw. Retaining
the better draw gives mean \(\mathbb E S-\mathbb E|S-S'|/2\).
Thus even when the mean exceeds \(n\), an excess smaller than
\(\mathbb E|S-S'|/2\) gives the strict mixed pair estimate for the
selected square. This identity uses the same full sign square for
the counts on both axes in each draw.

### Why the non-strict estimate on one residue class would cover every large order

Suppose that for every sufficiently large \(k\equiv4\pmod8\) a law on
ordinary sign squares is supported on \(u<k\) and satisfies
\[
                   k(k-1)p_k<k+1 .
\]
The preceding gap gives a Hadamard matrix at each such \(k\). This
implies existence at **every** sufficiently large multiple of four.
Indeed write \(n=2^j k\) with \(k=4m\) and \(m\) odd. For \(k\) above
the cutoff, tensor the matrix at \(k\) with the Walsh matrix of order
\(2^j\). Below the cutoff there are only finitely many odd parts
\(m\). For each, a Hadamard matrix exists at \(2^{a(m)}m\) for some
finite \(a(m)\), and doubling gives all larger exponents. Choosing the
maximum cutoff over this finite list proves the claim. In particular
the non-strict bound \(p_k\le1/(k-1)\) on the stated rank class is
sufficient for the full large-order theorem. The
[dyadic existence result](symmetric_hadamard_orders.md) supplies the
finite-odd-part step independently of the sampling hypothesis.

## A larger gap at almost every order for laws of small defect rank

Fix \(0<\eta<1/8\). Let \(N\) grow, and set \(s=\lfloor
N^{1/8-\eta}\rfloor\) and \(U=N^{3/4+o(1)}\), with any prescribed
subpower factor. Except for \(o(N)\) integers \(n\in[N,2N]\), every
sign square of order \(n\) with \(0<u\le U\) satisfies
\[
                         e_r+e_c>n+s .
\]
The same density-one conclusion holds relative to the multiples of four.

To count exceptions, suppose \(e_r+e_c=n+h\) with \(0\le h\le s\).
The preceding arithmetic estimates give \(|n-udf|\le Cs\),
\(d,f\asymp\sqrt{N/u}\), and \(|d-f|\le C\sqrt{s/u}\) for one
absolute constant \(C\). For \(u>C^2s\) this forces \(d=f\).
Now \(d\gg\sqrt{N/U}\), and for each \(d\ll\sqrt N\) there are
\(O(1+N/d^2)\) possible \(u\). Each product \(ud^2\) accounts for
\(O(s)\) integers in the interval. Summing over \(d\) gives
\(O(s\sqrt{NU})\) integers. For \(u\le C^2s\) count by \(u\)
instead. There are \(O(\sqrt{N/u})\) choices of \(d\), then
\(O(1+\sqrt{s/u})\) choices of \(f\), and \(O(s)\) choices of \(n\).
Their total is \(O(\sqrt N\,s^{3/2}\log(2s))\). Both totals are
\(o(N)\) for the stated \(s,U\).

On every nonexceptional order, any sampler supported on defect ranks
at most \(U\) therefore obeys
\[
          \Pr(X\text{ is Hadamard})
            \ge 1-\frac{n(n-1)}{n+s+1}\,p .
\]
At \(p\le1/(n-1)\) its success probability is at least
\((s+1)/(n+s+1)\). This density statement concerns the gap on failure.
It supplies no upper bound on \(p\), nor a density claim for
Hadamard orders.

## Testing every repair on the active rectangle

Order the clean labels first and write
\[
                  X=\begin{pmatrix} A&B\\ C&Z\end{pmatrix},
                  \qquad Z\in\{-1,1\}^{r\times c}.
\]
Every repair that leaves the three other blocks fixed can be tested
by assigning signs at just \(w^2\) positions of \(Z\), where
\[
          u\le w\le rc/n .
\]
Under (3) this gives at most \(2^{\,u^2/(1-\varepsilon)^2}\)
assignments, each followed by exact linear algebra and a sign and
Gram check.

To see this, let \(S=\ker C^{\mathsf T}\subset\mathbb R^r\) and
\(T=\ker B\subset\mathbb R^c\). Clean-label orthogonality gives
\(AA^{\mathsf T}+BB^{\mathsf T}=nI_{n-r}\) and
\(A^{\mathsf T}A+C^{\mathsf T}C=nI_{n-c}\).
If \(s\) singular values of \(A\) equal \(\sqrt n\), it follows that
\(\operatorname{rank}B=n-r-s\) and \(\operatorname{rank}C=n-c-s\).
Thus \(\dim S=\dim T=w=r+c+s-n\). The image of \(D\), restricted
to the active coordinates, is contained in \(S\). Conversely, padded
by zeros on the clean coordinates, \(S\) lies in the perpendicular
space of the clean columns. The diagonal bound \(c/n\) for that
space, summed over the \(r\) active coordinates, proves the two
bounds on \(w\).

An alteration \(\Delta\) of \(Z\) preserves all clean-to-active
orthogonalities exactly when \(C^{\mathsf T}\Delta=0\) and
\(B\Delta^{\mathsf T}=0\). Choose rational basis matrices \(U,V\)
for \(S,T\), respectively. Then \(\Delta=UMV^{\mathsf T}\) for a
unique \(w\)-square \(M\). Select \(w\) independent rows of each
basis. The final signs at their \(w\)-by-\(w\) intersection determine
that submatrix of \(\Delta\), hence all of \(M\). This enumerates
every sign repair on the specified rectangle.

A real repair there always exists. On \(\ker D'\), \(X\) already
acts as \(\sqrt n\) times an isometry onto \(\ker D\). Replace its
action from \(\operatorname{im}D'\) to \(\operatorname{im}D\) by
\(\sqrt n\) times any isometry between these two \(u\)-dimensional
spaces. Both defect spaces are supported on the active labels, so
this changes only \(Z\). The remaining existence question is whether
any permitted choice has sign entries.
