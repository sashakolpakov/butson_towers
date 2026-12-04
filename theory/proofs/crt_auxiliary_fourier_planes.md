# Two-dimensional Fourier subspaces in the auxiliary panels

Let \(x=\log(n/4)\) and \(y=\log x\). For every sufficiently large
multiple of four \(n\), there is a symmetric sign square of rank
\(n-o(n)\) in which a uniform distinct pair, on either axis, fails
orthogonality with probability
\[
                  O\!\left(\frac{x^{5/2}y}{n\sqrt{\log y}}\right).
\]
The [one-dimensional filter](crt_auxiliary_fourier_panels.md) allowed
\(4p^3\) partners on an auxiliary group of size \(p^4\). We choose a
different native Hadamard kernel on that group and obtain \(4p^2\).

## Putting two circles in opposite halves of a spread

Let \(p\equiv3\bmod4\) be any sufficiently large prime,
\(E=\mathbb F_{p^2}\), and let \(\omega\) generate \(E^\times\). Put
\(\lambda=\omega^{(p+1)/2}\), so \(\lambda^p=-\lambda\).
Corollary 3.8 of Momihara and Xiang, with their \(m=(p+1)/2\), gives
four projective sets \(C_0,C_1,C_2,C_3\) of type Q on \(E^2\). Its
parameters \(T_0,T_1\) are arbitrary subsets of \(\mathbb F_p\) of
size \((p-1)/2\). On the spread
\(K_z=\{(w,wz):w\in E\}\), \(K_\infty=0\times E\), the sets
\(C_0,C_2\) partition the nonzero vectors of one half of the spread,
and \(C_1,C_3\) partition the other half. For finite \(z\), the first
half contains \(K_z\) precisely when the two statements
\[
        \operatorname{Tr}(z)\in T_0,\qquad
        \operatorname{Tr}(\lambda z)\in T_1
\]
have different truth values. The first half also contains \(K_\infty\).
Multiplication by \(\lambda\) in both coordinates interchanges \(C_0\)
with \(C_2\), and \(C_1\) with \(C_3\). Indeed the corollary gives
one direction of each interchange, and \(\lambda^2\in\mathbb F_p^\times\)
fixes every projective set. We identify each projective set with
its union of nonzero vector representatives.
[Momihara and Xiang, Corollary 3.8 and its proof](https://arxiv.org/pdf/1905.08470#page=9)

We choose \(T_0,T_1\) so that all spread lines with slope on one norm
circle belong to the first half and all those on a second circle to
the other half. Write \(z=u+\lambda v\). The two traces are
\(2u,2\lambda^2v\), and \(\operatorname N(z)=u^2-\lambda^2v^2\).
Since \(\lambda^2\) and \(-1\) are nonsquares in \(\mathbb F_p\), the
norm becomes \(X^2+Y^2\) after rescaling each trace separately by
a nonzero constant. Thus it suffices to choose two half-size sets in
the \(X,Y\) coordinates.

We will choose distinct nonsquares \(t_1,t_2\in\mathbb F_p\). Neither circle
\(X^2+Y^2=t_j\) meets an axis. Form a bipartite graph with one copy
of the nonzero squares on each side. Join \(s\) to \(w\) when
\(s+w=t_j\), and label this edge \(j\). We seek bits on the vertices
that differ on the first edges and agree on the second. Each edge
class is a matching. Following an alternating path by two steps
changes its left vertex by \(t_1-t_2\) or its negative, always in the
same direction along the path. A cycle would therefore traverse all
\(p\) residues on the left, which contains only \((p-1)/2\) squares.
Every nontrivial component is a path, and its required bits are
determined up to simultaneous complementation.

Each path has \(O(\sqrt p)\) vertices. Its left vertices form a run
of nonzero squares in an arithmetic progression with nonzero step
\(d\). For the quadratic character \(\chi\) and \(1\le h<p\),
\[
    \sum_{a\bmod p}\left|\sum_{j=1}^{h}\chi(a+jd)\right|^2
                   = h(p-h).
\]
For distinct shifts the complete product sum is \(-1\), by the
substitution \((a+jd)/(a+kd)\), and the diagonal sum is \(p-1\).
A run of length \(2h\) gives at least \(h\) starting points for an
interval of length \(h\) with character sum \(h\). Thus \(h^2\le p\).

We can ensure at least \(p/9\) isolated vertices on each side.
For a fixed nonzero square \(s\), there are \(p/4+O(1)\) choices of
\(t\) with \(\chi(t)=\chi(t-s)=-1\). Expand the two indicators and
use the complete product sum \(-1\) above. Draw the radii without
replacement from the nonsquares. The probability of isolating \(s\)
is then \(1/4+O(1/p)\), so the expected count on the left is
\(p/8+O(1)\). Choose radii attaining at least this expectation.
The two sides have identical isolated vertices because their edge
condition \(s+w=t_j\) is symmetric.

Choose independently and with equal probability between the two
complementary bit assignments on each nontrivial path. On each side
the expected number of ones is half its number of nonisolated
vertices, with variance \(O(p^{3/2})\): the sum of the squared path
sizes is at most the largest size times their total. With positive
probability each count differs from its mean by at most \(p^{7/8}\).
Choose the isolated bits on each side to give exactly \((p-3)/4\)
ones. This target is within \(O(1)\) of half the total number of
vertices, and there are \(\asymp p\) free bits on each side.
For each side include zero in its set and include both square roots
of every vertex whose bit is one. Both sets now have size
\(1+2(p-3)/4=(p-1)/2\). Rescaling them back to the trace coordinates
gives the claimed spread halves on the two entire circles.

## Assigning a Fourier table entry to each plane

Use the reversible difference set construction with these four type Q
sets. Write \(s=(p^2+1)/2\) and \(k=(s-1)/2=(p^2-1)/4\). Choose any
\(k\) spread lines of the second half, with union of nonzero vectors
\(A\), and \(k\) lines of the first, with union \(B\). The difference
set slices are
\[
        C_0\cup A,\qquad C_1\cup B,\qquad C_2\cup A,\qquad
                           E^2\setminus(C_3\cup B).
\]
Their sign functions form the native two-by-two table used in the
compatible product, with the complemented slice last.
[Muzychuk and Xiang, construction before Theorem 3.1](https://arxiv.org/pdf/math/0501026#page=4)

Index the characters of \(E^2\) by \((a,b)\), with pairing
\(\operatorname{Tr}(au+bv)\). For \(b\ne0\), the character annihilates
exactly the spread line with slope \(z=-a/b\). Its sum on the nonzero
vectors of a spread line is \(p^2-1\) if it annihilates the line,
and \(-1\) otherwise. Its sum on each \(C_j\) belongs to
\(\{k,k-p^2\}\). Indeed the defining two plane intersection sizes
of a type Q set give the character sum \(p|C_j\cap\Pi|-|C_j|\)
using *projective point counts* in this formula, with \(\Pi\) the
character's projective hyperplane.

Suppose \(z\) is in the second half. The two character sums on
\(C_0,C_2\) add to \(-s\), since their union comprises the first
half. Hence one equals \(k\) and the other \(k-p^2\). The character
sum on \(A\) is \(p^2{\bf1}_{K_z\subset A\cup\{0\}}-k\).
Whether this line was selected therefore determines which of
the two slices \(0,2\) has the nonzero Fourier entry. The same
calculation for \(z\) in the first half applies to entries \(1,3\)
with \(B\), the complement changing only the sign of a nontrivial
Fourier coefficient. The two remaining entries vanish by the native
single-entry Fourier identity. Multiplying a character by \(\lambda\)
preserves \(z\) and interchanges the two \(C_j\) sums within either
pair. This interchanges its active entry.

For each circle choose \(c\in E^\times\) of that norm. The frequency
plane
\[
                U_c=\{(-c b^p,b):b\in E\}
\]
has dimension two over \(\mathbb F_p\). At its nonzero frequencies
the slopes \(c b^{p-1}\) run over the entire circle, once per
projective point of \(U_c\). Thus for that circle we can prescribe
one active entry throughout \(U_c\) by choosing membership of its
\(p+1\) spread lines in the appropriate one of \(A,B\). Their
memberships at the other circle concern the other set, and the
remaining lines can always be chosen to bring each set to size \(k\)
for sufficiently large \(p\). On \(\lambda U_c\) the paired entry
is active throughout. Taken together the two circles supply one
two-dimensional frequency subspace for each of the four entries.

## The bank and the all-order count

For each table entry \(h\) choose a surjective \(\mathbb F_p\)-linear
map \(\xi_h:E^2\to E\) whose pullback of the dual of \(E\) is the
chosen plane. For a common dyadic \(T\ge p^2\) take \(p^2\) distinct
columns \(\phi_v(t)\) of its Walsh matrix, indexed by \(t\in E\).
Pick four distinct scalars \(\alpha_h\in E\). For each Walsh row
\(v\) and shift \(a\in E\), replace native table entry \(h\) by
\[
                  F_h\phi_v(\xi_h(z)+\alpha_h a),
\]
where \(F_h\) is its sign in the order-two Walsh table. At the
trivial character the means are common. At each nontrivial frequency
the replacement is supported at its native table entry. Thus its
Fourier transform is a scalar multiple of the native one, as required
also for translated copies. On averaging over \(v,a\), Walsh
orthogonality gives \({\bf1}_{\xi_h(z-z')=0}\) for the same-entry
products. A cross product averages to \(1/p^2\), since the shift
slopes differ. The cross terms cancel as in equation (2) of the
[panel proof](crt_auxiliary_fourier_panels.md). The surviving four
kernels have \(p^2\) positions apiece. In fact the four planes are
\(U_c,U_{-c},U_d,U_{-d}\), where \(c,d\) have distinct norms.
They intersect pairwise only at zero, by the displayed formula for
\(U_c\). Their annihilators have the same property. Hence the union
of the four kernels has exactly \(4p^2-3\) positions including zero.
The bank size is \(Tp^2\).

Two is the largest dimension available for this particular Fourier
argument. If all nonzero frequencies of a subspace of dimension \(d\)
belong to one table entry, take any other entry. Its sum on each coset
of the annihilator is the same, by Fourier inversion on the quotient.
Its total sum is \(\pm p^2\), so each coset sum equals \(\pm p^{2-d}\).
That sum is an integer, which forces \(d\le2\).

Use as auxiliary bases the primes \(r\equiv3\bmod4\) above the fixed
local threshold and at most \(16y\). The prime number theorem in this
fixed progression gives \(\prod r^2=x^{16+o(1)}\). Take the ordinary
primary prime bases above \(16y\), and reserve five for tuning. Thus
the auxiliary product of squares exceeds the largest primary size
\(p_i=O(x^4)\) as required. Choose a common dyadic \(T\asymp y^2\)
at least \((16y)^2\). Equation (3) of the panel proof still prescribes
exactly the divisibility \(Tr^2\) of every double-omission count.
Its residue proof applies with this \(T\) and the same fixed smallest
auxiliary prime. Before the full type, the number of copies is now
\(O(xy^6)\), and their width in units of the spatial product is
\(O(Ts'\sum_i1/p_i+s')\), where \(s'=O(y/\log y)\) counts the
auxiliaries. Both are \(o(R/q)\) at
\[
    R\asymp R_*=x^{5/2}y/\sqrt{\log y},\qquad q\asymp x/y.
\]
Hence the number of physical copies is \(O(R)\). For an exceptional
row the support count in the panel proof becomes
\[
        1+\sum_r r^4+4\sum_i p_i\sum_r r^2
              =O(x^5y^2/\log y)=O(R_*^2),
\]
using \(\sum_i p_i=O(x^5/y)\) and \(\sum_r r^2=O(y^3/\log y)\).
The common-coordinate count through exceptional columns still costs
\(O(R)\) in mean degree, as does the exceptional support bound divided
by \(R\). The regular core has rank \(n-o(n)\) and mean failed
degree \(O(x^2 y^8)=o(R)\). Division by \(n-1\) proves the bound.
When \(n\equiv4\bmod8\), changing one primary position and changing an
auxiliary position by a nonzero vector in one of the kernels proves
the matching lower order for these panels by the same argument as
in the one-dimensional construction.

## A lower bound for every filling around the same principal block

Let \(A\) be any \(a\)-by-\(a\) principal block of a sign square \(X\)
of order \(n=a+b\), where \(b>0\). Write \(e_r\) and \(e_c\) for the
unordered nonorthogonal pair counts, computed at the width of their
matrix. Independently on each axis \(j\in\{r,c\}\) one has
\[
            e_j(X)+e_j(A)\ \ge\ \frac{a(a-b)}{2b}.
\]
Indeed, the \(a\)-by-\(b\) sign rectangle \(Z\) adjoining the first
\(a\) rows has \(\|ZZ^{\mathsf T}\|_F^2=\|Z^{\mathsf T}Z\|_F^2
\ge b a^2\), from the \(b\) diagonal entries on the right. The
diagonal on the left accounts for \(ab^2\), and each unordered pair
of rows with a nonzero inner product accounts for at most \(2b^2\).
Thus the rectangle contributes nonzero inner products on at least
\(a(a-b)/(2b)\) pairs. Wherever the corresponding entry of
\(AA^{\mathsf T}\) is zero, that pair fails in the full square.
Transposition gives the column statement.

In the all-order construction above \(a=n_R=n-4eL\). Whenever the
border is present, \(1\le e\le15\), \(a/b=R/e-1\), and the regular
block has mean failed degree \(O(x^2y^8)=o(R)\) on each axis. Write
\(p_j(X)=e_j(X)/\binom n2\). The inequality gives, for every sign
filling around this same block,
\[
       (n-1)p_j(X) \ \ge\
       \frac an\left(\frac ab-1-\frac{2e_j(A)}a\right)
       \ \ge\ (1-o(1))\,R/e .
\]
The border is present at every multiple of four with \(64\nmid n\),
since \(n_R\) is divisible by 64. The upper bound in this note is
therefore sharp in order across this entire range. It remains sharp
even if all the signs outside the regular block may be changed. To
reach the stopping threshold while using a border this narrow, the
regular block must supply enough nonzero inner products to cancel
those forced by the rectangle.

This also quantifies the cancellation needed in a sampler that chooses
the two blocks together. Keep \(a>b>0\) fixed at order \(n\), sample
the matrix, and independently draw a uniform axis and distinct pair.
Let \(B\) be the event that both labels are in the principal block and
the adjoining rectangle contributes a nonzero inner product. The
rectangle bound just proved gives
\(\Pr(B)\ge a(a-b)/(bn(n-1))\) under every matrix law. If the mixed
failure probability is below \(1/(n-1)\), it follows that
\[
       \Pr(\text{the two contributions fail to cancel}\mid B)
                < \frac{bn}{a(a-b)}.
\]
For \(b=o(n)\) this upper bound is \((1+o(1))b/n\). Thus the sampler
must achieve exact cancellation on a fraction at least
\(1-(1+o(1))b/n\) of these pairs. Pairs outside \(B\) also count in
the full stopping test.

## Why the same filter cannot simply be repeated on every coordinate

There is an arithmetic constraint on the number of tables in a bank.
It follows from the required cancellation even if the shifts that
produce it are chosen differently. Let \(q=p^d\), and let \(\xi_h\)
map the spatial group onto \(\mathbb F_p^d\) at the four table entries
\(h=(r,s)\). Suppose their dual images intersect pairwise only at zero.
Let \(B_h\) be the \(M\)-by-\(q\) sign matrix of sampled words at entry
\(h\), before including the fixed sign \(F_h\). Assume
\[
        B_h^{\mathsf T}B_h=M I_q,\qquad B_h{\bf 1}=S
        \quad\text{with the same vector \(S\) for all \(h\)}.
\]
For bits \(u,v\) put \(\epsilon_h=F_h(-1)^{ur+vs}\).
Suppose the Gram kernel of
\(\sum_h\epsilon_h B_h(:,\xi_h(z))\) at \(z,z'\) is independent of
\(u,v\), as required by the common-coordinate calculation used above.
Then \(q\mid M\).

Indeed, write \(K_{hk}=B_h^{\mathsf T}B_k\). At a pair of nonzero
frequencies in the dual images of \(\xi_h,\xi_k\), only the ordered
term \(h,k\) contributes to the Fourier transform in \(z,z'\). When
\(h\ne k\), its sign \(\epsilon_h\epsilon_k\) changes with the bits.
Independence therefore forces each such Fourier coefficient of
\(K_{hk}\) to vanish. The coefficients having only one nonzero
frequency vanish as well, since
\[
     K_{hk}{\bf1}=B_h^{\mathsf T}S=M{\bf1},\qquad
     K_{hk}^{\mathsf T}{\bf1}=M{\bf1}.
\]
Thus \(K_{hk}\) is constant with integer entry \(M/q\).

In the exact width identity, all copies retaining a chosen primary
coordinate of size \(p^4\) contribute multiples of \(p\). If every
copy omitting it also belongs to a complete bank with the displayed
properties at that coordinate, their total width is a multiple of \(p\)
as well. This rules out that assignment whenever the pool width in
the identity is nonzero modulo \(p\). Using the same filter at more
coordinates therefore requires a new way to meet the width residues or
to cancel correlations across different banks.
