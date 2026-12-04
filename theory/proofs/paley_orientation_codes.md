# Which row signs can complete a prescribed Paley exterior?

Write $n=a+b$, where $b=p+1>a$ is a prime-field Paley order,
$p\equiv3\pmod4$, and $d=b-a=o(b)$. Take the exterior with blocks
$A,B,C^{\mathsf T}$ from the two-sided construction. Thus $A$ is an
order-$a$ Hadamard matrix and $B,C$ each consist of $a$ rows of an
order-$b$ Paley matrix. The deleted rows $D,E$ respectively lie in the
specified half-width finite intervals on their sides. Fix $A,B$, the
retained positions and the ordering of the rows of $C$. We may still
orient each of the $a$ rows of $C$ independently.

For a consecutive deletion on the $C$ side, a sign completion is
possible for **at most one orientation up to reversing every sign**.
A polynomial-time calculation finds the candidate orientations or
shows that none qualify. One further polynomial-time test decides
whether a candidate completes and recovers its corner. Consequently
the probability of success under uniform independent switching of
these $a$ rows is exactly zero or $2^{1-a}$. Finding a compatible
choice of $A,B$ and the retained positions remains open.
[Exterior and exact corner test](two_sided_paley_panel.md)

Choose an odd prime $q\mid b$ with $q\nmid n$. Such a choice of $b$
is available at every sufficiently large $4\mid n$ with
$d=O_\varepsilon(n^{17/30+\varepsilon})$ for fixed
$0<\varepsilon<13/30$. The near-half prime estimate gives
$n^{17/30+\varepsilon-o(1)}$ candidates. For every fixed $\sigma>0$,
the count of integers $b\le n$ supported on primes dividing $2n$ is at
most $n^\sigma\prod_{\ell\mid 2n,\ \ell\text{ prime}}(1-\ell^{-\sigma})^{-1}
=n^{\sigma+o(1)}$. Indeed $2n$ has $o(\log n)$ distinct prime factors,
and each logarithmic factor is bounded. Choosing $\sigma<17/30$ gives
the assertion. [Near-half prime estimate](partial_row_join.md)

## The subspaces that the exterior must match

Work over $\mathbb F_q$. Put $K_B=\ker B^{\mathsf T}$ and define
$K_C$ in the same way. The full Paley column space $L$ is self-dual
for the ordinary dot product. Its columns are orthogonal modulo $q$
since $q\mid b$, while the retained half-width square of determinant
$\pm2^{b/2-1}$ gives rank $b/2$ even after deletion. The deleted-row
panels give $D,E$ rank $d$. The code $K_B$ is the shortening of $L$
at the deleted positions. In other words, insert zeros at those
positions to get precisely the words in $L$ with those zeros. The same
holds for $C$, with row signs and permutations transported to its
coordinate labels. [Paley interval determinants](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel)

In fact $B\ker D=K_B$. The inclusion follows from
$B^{\mathsf T}B=-D^{\mathsf T}D$. Also $\ker B\subseteq\ker D$ since
adjoining $D$ leaves the rank of $B$ unchanged. The image $B\ker D$
has dimension $(b-d)-(b-b/2)=b/2-d=\dim K_B$.
If a sign corner exists, the exterior formula supplies an integral
matrix $W$ satisfying
\[
                     C^{\mathsf T}A^{\mathsf T}B=E^{\mathsf T}W D
                       \pmod q .
\]
Thus $A^{\mathsf T}K_B\subseteq K_C$. Their dimensions agree since
$AA^{\mathsf T}=aI$ and $a\equiv n\ne0\pmod q$. If $C_0$ is the
fixed choice before switching its rows, the necessary condition is
\[
              A^{\mathsf T}K_B=\operatorname{diag}(s)K_{C_0},
                  \qquad s\in\{1,-1\}^a .
\]
[Integrality of the residual matrix](two_sided_paley_panel.md#the-unique-possible-sign-completion)

Choose an information set for the code on the left, that is, a set of
$k=b/2-d$ coordinates on which projection is an isomorphism. The same
set must work on the right. With these coordinates first, compare the
two systematic row generators $[I_k\mid G]$ and $[I_k\mid G']$.
Their zero patterns must agree. On every nonzero entry the ratio must
be $s_i s_j$, where $i,j$ are its pivot and nonpivot coordinate
labels. Check that every ratio is a sign, then propagate it along
edges of this bipartite graph. An inconsistent cycle rules out every
orientation. Otherwise one common switch per connected component gives
all the solutions, including isolated coordinates. Every component
with an edge supports a nonzero generator word entirely inside it.
An isolated pivot would itself give a weight-one word.

## The finite word and its Fourier roots

Let $m=(p+1)/2$ and $t=m-1$. In the normalized Paley matrix the
finite block is $Q-I$, where $Q_{xy}=\chi(x-y)$. The sum of the finite
entries of every column is $-1$ in $\mathbb F_q$. Thus a codeword is
determined by its finite polynomial $f(X)=\sum_{j=0}^{p-1}x_jX^j$,
with $x_\infty=-f(1)$. Over a splitting field containing a primitive
$p$-th root $\zeta$, the eigenvalues of $Q$ at nonzero frequencies
$r$ are $\chi(r)\lambda$ with $\lambda^2=-p=1$ by $Q^2=J-pI$.
The finite column generators are the constant and the columns of $Q-I$.
Consequently $f(\zeta^r)=0$ for every $r$ in one quadratic class
$F\subset\mathbb F_p^\times$. These $t$ root conditions are
independent and leave dimension $p-t=m=\dim L$, so they characterize
the finite words after scalar extension.

## Every remaining coordinate occurs

If $J$ is a consecutive finite interval and $4(d-1)<(p-1)/2$, every
remaining coordinate is active. Otherwise for some $j\notin J$ the
linear dependence of its functional on those in $J$ supplies a word
of $L^\perp=L$ supported on $J\cup\{j\}$, nonzero at $j$. Translate
so $J=\{0,\ldots,d-1\}$. If $j=\infty$, the finite word polynomial
has degree at most $d-1$ and vanishes at $(p-1)/2$ distinct Fourier
roots. It is zero, forcing the infinity entry to vanish as well.
For finite $j$ the polynomial is $P(X)+cX^j$ with $\deg P<d$ and
$c\ne0$. Put $R=-P/c$. On the same class of Fourier roots $z$,
$R(z)=z^j$. Since $4$ is a nonzero square modulo $p$, the class is
closed under $z\mapsto z^4$. Thus $R(X^4)-R(X)^4$ has more roots
than its degree and vanishes identically. A nonzero polynomial obeying
this identity in odd characteristic must be a monomial. Indeed, after
extracting its lowest power of $X$, a first positive exponent $u$ has
nonzero coefficient in the fourth power, while the substitution
$X\mapsto X^4$ has no term of degree $u$. The monomial now agrees with
$X^j$ on at least two distinct $p$-th roots, so its exponent equals
$j$ modulo $p$. Its degree is less than $d$, contradicting $j\notin J$.
Thus every retained coordinate occurs in some shortened word.

## Only a global switch preserves the shortened code

Translate the labels again so that the retained finite interval is
$[0,p-d-1]$. A sign mask preserving the shortening over $\mathbb F_q$
also preserves it over the splitting field. Put
\[
                  g(X)=(X-1)\prod_{r\in F}(X-\zeta^r).
\]
This polynomial has degree $m$, nonzero constant coefficient and
leading coefficient one. For each $0\le i\le m-d-2$, the polynomial
$X^i g(X)$ and infinity entry zero give a shortened word. The words
with infinity entry zero and finite support in $[i,i+m]$ form a
line spanned by this word. After removing $X^i$, every such word
has degree at most $m$ and vanishes at all $m$ roots of $g$.
The mask must therefore be constant on the support of each shift.

The two end coefficients of $g$ ensure these constants agree.
The sum of the roots of $g$ plus the sum of their reciprocals is
$2+\sum_{r=1}^{p-1}\zeta^r=1$, because $-1$ is a nonsquare and
hence $-F$ is the other quadratic class. Thus $g_{m-1}$ or $g_1$
is nonzero, by the formulas for these coefficients in terms of the
roots. Since $g_0$ and $g_m$ are nonzero, the supports of any two
adjacent shifts meet. Their common sign $\sigma$ therefore holds at
both endpoints of every shift, covering
\[
                  [0,m-d-2]\ \cup\ [m,2m-d-2].
\]
The remaining finite interval has only $d+1$ coordinates. For a
shortened word $x$ and a stabilizing mask $M$, the word
$(I-\sigma M)x/2$ has finite support in this interval. Removing
the starting monomial leaves a polynomial of degree at most $d<t$
vanishing at every forbidden root. The finite part vanishes, and
so does the infinity entry. Thus $Mx=\sigma x$ throughout the code.
Every retained coordinate occurs, so $M=\sigma I$.

The same argument works for every diagonal operator preserving the
shortened code, including singular ones. Each shifted word still
spans a line, adjacent shifts still give the same scalar $\lambda$,
and the word $(M-\lambda I)x$ has finite support in the short remaining
interval. It vanishes by the same root count.

This gives a smaller orientation calculation for consecutive deletions.
Let the columns of $U$ be a basis of $K_B$. Solve the homogeneous linear
equations $U^{\mathsf T}A\operatorname{diag}(s)C_0=0$ over $\mathbb F_q$
in the $a$ unknown entries of $s$. If a sign solution $s_0$ exists,
every other solution $s$ gives a diagonal endomorphism of $K_{C_0}$
with entries $s_i/(s_0)_i$, by the orientation equality above.
That endomorphism is scalar. Hence the solution space must be a single
line. Check that its generator can be scaled to signs, and apply the
corner test to one of the two resulting masks. This also decides the
case in which the linear equations have no sign solution.

It follows that any two solutions of the orientation equation differ
by a global switch. The graph test returns this pair or proves there
is none. If one orientation has corner $Z$, the opposite orientation
has corner $-Z$, by negating the bottom $b$ rows. It suffices to run
the exact corner test on one representative.

## A bound for deletions in arbitrary positions

For any deleted set $J$ of size $d$ within the admissible interval,
at most $d$ remaining coordinates are identically zero on the
shortening. If $Z$ is their set, the projection of $L$ on $J\cup Z$
has rank at most $d$ because every functional on $Z$ is a linear
combination of the functionals on $J$. For every coordinate set $U$,
the orthogonal complement of $L|_U$ is the shortening of $L^\perp=L$
to words supported in $U$. It is self-orthogonal, so
$\dim(L|_U)\ge |U|/2$. Hence $|Z|\le d$.

Every nonzero word of $L$ has weight at least $1+\lceil\sqrt p\rceil$.
To see this, first move a nonzero coordinate to infinity by a signed
projective symmetry. Explicitly, put $v_\infty=(1,0)$, $v_j=(-j,1)$
and $S_{ij}=\chi(\det(v_i,v_j))$. The normalized Paley matrix is
$\operatorname{diag}(1,-I_p)(I+S)$. For $h\in\mathrm{SL}_2(\mathbb F_p)$
write $hv_i=\lambda_i v_{hi}$. The signed permutation
$e_i\mapsto\chi(\lambda_i)e_{hi}$ commutes with $S$ by determinant
invariance. Conjugating by the displayed diagonal gives a symmetry of
$L$ with the same transitive action on projective points. Now dilate
the finite word by a nonsquare and convolve it with the original.
The two Fourier zero sets cover every nonzero frequency. The
convolution is a constant word with nonzero Fourier coefficient
$f(1)^2=x_\infty^2$ at zero. Its support has size $p$ and is at most
$|\operatorname{supp}f|^2$, proving the claim. Each active graph
component supports a word of this minimum size, so there are at most
$d+\lfloor a/(1+\lceil\sqrt p\rceil)\rfloor$ components in all.

## The shared normalization already fails

If a column of $B$ is equal up to sign to a column of $A$, a sign
completion requires $3d+2\ge b$. The transposed condition applies
when a column of $C$ equals a row of $A$ up to sign. In either case
orthogonality would give a sign vector $z$ with $Cz=-a e_j$ or its
transposed counterpart. Averaging $z$ with the corresponding Paley
row gives a vector supported on $d/2$ positions whose Paley transform
is supported on at most $d+1$. The prime-field support inequality
gives the displayed restriction. Thus leaving the shared all-ones
line in place excludes a completion for $d=o(b)$. Choosing signs to
pass the code test still leaves the exact corner test to be satisfied.
[Paley support inequality and coincidence proof](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions)
