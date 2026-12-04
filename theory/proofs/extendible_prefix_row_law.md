# How far does one more perpendicular row take a prescribed frame?

Suppose the entries of a partial Hadamard matrix are already fixed and we
know that at least one more sign row fits. How many rows can we append
without changing the prefix? How often does choosing the next row
uniformly destroy a long continuation? Both questions admit uniform
bounds for a growing number of prescribed rows.

**Theorem.** Let \(0<a<2\) be fixed. At every sufficiently large width
\(n\) divisible by four, prescribe \(k\) mutually orthogonal sign rows,
where \(1\le k\le a\log n/\log\log n\). Suppose that at least one sign
row is perpendicular to the prefix. Then the prefix admits
\(n^{1-a/2-o(1)}\) additional mutually orthogonal rows. For fixed \(k\)
it admits at least \(c_k n\) such rows, with \(c_k>0\).
If we choose the next row uniformly among *all* perpendicular sign rows,
the probability that it still admits \(n^{1-a/2-o(1)}\) further rows is
at least \(1-2^{-n+o(n)}\). For fixed \(k\) this continuation also has
length at least \(c_{k+1}n\). All estimates are uniform in the prescribed
entries. Rows and coordinates are labelled throughout.

## A short certificate for one more row

Multiply columns by signs to make the first row all ones. Write \(A\)
for the matrix whose columns are the \(M\le 2^{k-1}\) distinct column
types of the prefix, and \(f_i\) for their multiplicities. The imbalance
\(u_i\) of a new row is the sum of its signs on the columns of type \(i\).
The possible imbalance vectors are exactly the integer solutions of
\[
 Au=0,\qquad u_i\equiv f_i\pmod2,\qquad |u_i|\le f_i.             \tag{1}
\]
Indeed, one may put \((f_i+u_i)/2\) plus signs anywhere in type \(i\).

Choose a solution of minimum \(\ell_1\) norm. We claim that
\[
 \|u\|_1\le B_k,\qquad B_k=2(k+1)k^{k/2}.                         \tag{2}
\]
Drop its zero coordinates and multiply each remaining column of \(A\)
by the sign of its coordinate. The resulting matrix has the positive
kernel vector \(w=|u|\). If its support is empty, (2) already holds.

Within this support choose a nonzero nonnegative dependence of minimal
support. On that support the kernel is one-dimensional. Otherwise one
could perturb the positive relation along an independent kernel vector,
up to the first vanishing coordinate, and leave a nonzero dependence
on fewer columns. Thus the support has \(s+1\) columns of rank
\(1\le s\le k\). Choose \(s\) independent rows. The signed cofactors
give positive integer coefficients after an overall sign change and
division by their common divisor. Every \(s\times s\) sign determinant
is divisible by \(2^{s-1}\), by subtracting its first row from the other
rows. Hadamard's determinant inequality bounds its magnitude by
\(s^{s/2}\). The primitive positive dependence \(c\) therefore satisfies
\[
 \|c\|_1\le (s+1)s^{s/2}/2^{s-1}\le(k+1)k^{k/2}/2^{k-1}.
\]
Here \(s^{s/2}/2^{s-1}\) has the same value at 1 and 2 and increases
for integer \(s\ge2\).

Subtract the largest real multiple of \(c\) that leaves \(w\)
nonnegative, then repeat on the remaining support. Each step removes
at least one coordinate, so at most \(M\) multiples occur. Every
multiplier is less than two. If one were at least two, the original
\(w\) would dominate \(2c\). Subtracting \(2c\) with the original
coordinate signs would preserve (1) and reduce \(\|u\|_1\). Adding up
the bounds and using \(M\le2^{k-1}\) proves (2).

## Appending many rows at once

Let \(K\) be the largest power of two at most \(n/[64(B_k+M)]\).
For the stated range of \(k\), we have \(B_k\le n^{a/2+o(1)}\),
\(M=n^{o(1)}\), and \(MB_k=o(n)\). Thus \(K\to\infty\),
\(n/M\ge 2B_k\), and \(K-1\ge n^{1-a/2-o(1)}\). For fixed \(k\),
\(K-1\gg_k n\).

Construct a second frame with \(K-1\) rows of width \(n\).
Set \(h=2\lfloor(n-4K)/(2K)\rfloor\), and \(R=n-hK\). Then
\(4K\le R<6K\) and \(4\mid R\). Use \(h\) copies of a normalized
Sylvester matrix of order \(K\), keeping the same \(K-1\) rows,
including the all-ones row. On the remaining \(R\) positions take
\(K\) perpendicular rows, normalize the first to all ones, and append
the first \(K-1\) rows of this piece to the corresponding Sylvester
rows. Such a residual frame exists because every sufficiently large
multiple \(R\) of four supports at least \(R/2-o(R)\) perpendicular
sign rows. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Write \(D\) for the distinct column types of the second frame and
\(g_j\) for their counts. On the residual piece sum the omitted row
on each type, giving a vector \(v\) with \(Dv=0\) and
\(\|v\|_1\le R\). As \(h\) is even, \(v_j\equiv g_j\pmod2\).
The all-plus type \(j_0\) from the Sylvester pieces satisfies
\(g_{j_0}-|v_{j_0}|\ge h\ge n/K-6\ge B_k\). A most frequent type
\(i_0\) in the prescribed rows satisfies
\(f_{i_0}-|u_{i_0}|\ge n/M-B_k\ge n/(2M)>6K\).

We can now put the columns of the second frame in physical positions
and give each of them a sign so that the two frames are perpendicular.
Use the integer table
\[
 T=u e_{j_0}^{\mathsf T}+e_{i_0}v^{\mathsf T}.
\]
Since both frames have an all-ones first row, \(\sum_i u_i=\sum_jv_j=0\).
The row and column sums of \(T\) are \(u\) and \(v\). For each cell,
match \(|T_{ij}|\) columns of the indicated types and give each matched
column of the second frame the sign of \(T_{ij}\). The two capacity
inequalities above ensure that all matches fit, including the common
cell. The remaining margins are even and have equal total. Group the
unused columns in pairs of identical type on each side, match these
pairs arbitrarily, and assign opposite signs in each matched pair.
The cross Gram matrix is \(ATD^{\mathsf T}=0\) by (1) and \(Dv=0\).
This single signed column permutation preserves the internal inner
products of the second frame. Undoing the initial column normalization
on both frames restores every prescribed entry.

The first appended row has imbalance \(u\). Permuting coordinates
within each type of the prescribed prefix shows that *every* member
of the orbit \(\mathcal O_u\) of words with this imbalance admits the
same continuation length. The matching argument also appears in the
[extension result for prefixes containing every column type](rich_prefix_extension.md).

## The uniform next row

The orbit just constructed already contains at least
\[
 |\mathcal O_u|=\prod_i\binom{f_i}{(f_i+u_i)/2}
 \ \ge\ 2^{n-O(M\log(1+n/M)+B_k)}.                              \tag{3}
\]
To see this, put \(p_i=(1+u_i/f_i)/2\). The binomial probability of the
mode \(f_ip_i\) is at least \(1/(f_i+1)\). The deficit of the binary
entropy from its maximum is at most \((2p_i-1)^2\) in natural units,
by \(\log x\le x-1\). Now sum \(u_i^2/f_i\le |u_i|\) and use concavity
of the logarithm on the factors \(f_i+1\).

Choose \(y\) uniformly among all rows perpendicular to the prefix,
and write \(t_i\) for its imbalances. On type \(i\), its inner product
with a word of imbalance \(u_i\) ranges in steps of four from
\(-f_i+|u_i+t_i|\) to \(f_i-|u_i-t_i|\). Indeed, the overlap of the
two sets of plus positions takes every integer between its minimum
and maximum. Choices in different types are independent, so the
total inner product also takes every fourth integer between its
extremes. The totals are all divisible by four because both words
have \(n/2\) plus signs and \(4\mid n\). Consequently,
\[
 \|t\|_1\le n-B_k\quad\Longrightarrow\quad
 \text{some }z\in\mathcal O_u\text{ is perpendicular to }y.         \tag{4}
\]
The triangle inequality puts the lower endpoint at or below zero and
the upper endpoint at or above it. Hence the prescribed prefix with
\(y\) appended has at least one more row.

If the condition on the left of (4) fails, \(y\) is within Hamming distance
\(B_k/2\) of one of the at most \(2^M\) words constant on each type.
Taking the majority sign on each type gives distance
\((n-\|t\|_1)/2\). The exceptional probability is therefore at most
\[
 \frac{2^M\sum_{j=0}^{\lfloor B_k/2\rfloor}\binom nj}{|\mathcal O_u|}
 \le 2^{-n+o(n)}.
\]
Here \(B_k=o(n)\), so each ball has \(2^{o(n)}\) words, and the
denominator is \(2^{n-o(n)}\) by (3). On the complementary event
apply the preceding construction with \(k+1\) prescribed rows.
Increasing \(k\) by one preserves the bounds
\(B_{k+1}\le n^{a/2+o(1)}\) and \(2^k=n^{o(1)}\), giving the claimed
number of further rows. The probability refers to the first uniform
choice. The longer continuation comes from matching columns. How
frequently a sequence of uniform choices reaches full height remains
open.

## Taking several uniform steps from the prescribed prefix

Fix \(0<b<1-a/2\). Starting at the same prescribed frame and choosing
each next row uniformly among all eligible rows, we can take
\(\lfloor b\log_2 n\rfloor\) successive steps with probability at least
\(1-2^{-n+o(n)}\). The starting frame can be any extendible prefix in
the theorem.

To prove this, let \(u\) be any feasible imbalance vector for the
current frame, with \(\|u\|_1\le B\), and let \(M\) be its number of
types. Estimates (3) and (4) use only these two bounds. When the new
row \(y\) satisfies (4) with \(B\) in place of \(B_k\), there is a
feasible vector on the refined types of the enlarged frame with norm
at most \(2B+4M\).

Indeed, in each old type of size \(f\), split the columns into
\(f_+,f_-\) according to \(y\). If the old imbalance is \(u_i\), the two
new imbalances have the form \(s_i,u_i-s_i\). The permissible values
of \(s_i\) are the integers of parity \(f_+\) in the interval
\[
 [\max(-f_+,u_i-f_-),\,\min(f_+,u_i+f_-)].
\]
Its endpoints have that parity. The real point \(u_i f_+/f\) lies in
the interval and between 0 and \(u_i\). Choose the closest permissible
point to it. It lies within one unit of that segment, giving
\(\sum_i(|s_i|+|u_i-s_i|)\le B+2M\). Also
\(|\sum_i s_i|\le B/2+M\), since the positive and negative parts of
\(u\) each have total magnitude \(\|u\|_1/2\).

Orthogonality to \(y\) requires \(\sum_i s_i=0\), because
\(\sum_i u_i=0\). This total is attainable by (4). Move the \(s_i\) in
steps of two, all in the required direction, until their sum is zero.
The sum of the interval capacities in that direction suffices, and
the initial sum has the same parity as zero. Each unit of change
increases the total norm by at most two. The refined vector therefore
has the claimed norm and retains the required parities. Summing its
entries within each old type recovers \(u\), which preserves
orthogonality to the earlier rows.

After \(j\) successful steps there are at most \(2^j M\) types, and
the norm can be bounded by \(2^j(B_k+2jM)\), by induction with the
preceding inequality. For \(j\le b\log_2 n\), both quantities are at
most \(n^{a/2+b+o(1)}=o(n)\). The argument following (4) bounds the
conditional chance of losing this guarantee at the next step by
\(2^{-n+o(n)}\), uniformly in the history. Summing over the stated
number of steps proves the assertion.

## A polynomial number of uniform steps

A different estimate reaches further at the cost of a smaller
exponential constant in the probability bound. Retain the notation
for the *initial* prefix. Write \(B=\|u\|_1\) and
\(L=1+B+M\log(1+n/M)\). There are absolute constants \(c,c'>0\)
such that the uniform sequential sampler takes at least
\[
 J=\left\lfloor c\min\left\{
 \frac{\sqrt{n/\log n}}{(1+B)^{1/3}},\ \frac nL
 \right\}\right\rfloor                                                   \tag{5}
\]
steps with probability at least \(1-e^{-c'n}\), for all sufficiently
large widths in the theorem. Thus a fixed extendible prefix height
allows \(c_k\sqrt{n/\log n}\) uniform steps. For
\(k\le a\log n/\log\log n\), (5) gives at least
\(n^{\min(1/2-a/6,\,1-a/2)-o(1)}\) steps. The proof uses one small
imbalance vector from the initial prefix throughout.

Within each initial type, leave \(|u_i|\) positions unpaired with
their signs fixed to the sign of \(u_i\). Pair the remaining positions
and assign opposite signs in every pair. Choose the unpaired positions
and the pairing uniformly, then choose the orientation of each pair
independently and fairly. The resulting word is uniform on
\(\mathcal O_u\) by invariance under permutations within types. There
are \(m=(n-B)/2\) pairs. In our range \(B=o(n)\), hence \(m\asymp n\).

For comparison with the sequential sampler, initially take \(j\) new
rows \(X\) of independent fair signs, for \(1\le j\le J\). Fix a pairing.
For a pair of columns \(p,q\) write \(d=(X_p-X_q)/2\), choosing either
order in advance. The vectors \(d_1,\ldots,d_m\) are independent, with
independent coordinates taking \(0,1,-1\) with probabilities
\(1/2,1/4,1/4\). Once the array is fixed, orthogonality of an orbit word
to \(X\) asks for
\[
 S=\sum_{\ell=1}^m\varepsilon_\ell d_\ell=b,\qquad
 b=-\frac12\sum_{\text{unpaired }p}z_p X_p ,
\]
where \(z_p\) are the fixed signs. The target is integral since \(B\)
is even, and \(\|b\|_2\le B\sqrt j/2\).

### Typical arrays for a fixed pairing

Use the torus \((\mathbb R/2\pi\mathbb Z)^j\), its Euclidean distance,
and \(G=(\pi\mathbb Z)^j\) modulo \(2\pi\). Set
\(\rho=c_0/[(1+B)^{1/3}\sqrt j]\), with a sufficiently small absolute
\(c_0>0\). Except on a set of arrays of probability \(e^{-\Omega(n)}\),
the fixed pairing satisfies both estimates below for absolute
positive constants.
\[
 c_1 n I\preceq\sum_\ell d_\ell d_\ell^{\mathsf T}\preceq C_1 n I,
 \qquad
 \sum_\ell\sin^2(\theta\cdot d_\ell)\ge c_2 n\rho^2
 \quad\text{if }\operatorname{dist}(\theta,G)\ge\rho.                    \tag{6}
\]

Here are details of the probability estimate. For each unit vector
\(v\), the random variable \(v\cdot d\) has variance \(1/2\), bounded
fourth moment and a subgaussian tail with absolute constants, by
multiplying the coordinate moment generating functions. In particular
\(\mathbb E e^{\eta(v\cdot d)^2}\) is uniformly bounded for some
\(\eta>0\). Exponential Markov bounds the sum of squares above by
\(Cm\) except with probability \(e^{-c m}\). Paley–Zygmund gives a
fixed positive probability that \((v\cdot d)^2\) exceeds an absolute
constant. A binomial tail bounds the same sum below by \(c_3m\) with
the same form of exception. Apply both bounds on a fixed-mesh net of
the sphere of size \(e^{O(j)}\). The upper bound on the net first gives
an operator norm bound on the whole sphere by approximation. The error
in the lower quadratic bound is then at most twice that operator norm
times the mesh size. Choosing the mesh sufficiently fine proves the
first assertion of (6).

For the second assertion put \(Y=\sin^2(\theta\cdot d)\). If
\(r=\operatorname{dist}(\theta,G)\), independence gives
\(2\mathbb E Y=1-\prod_h\cos^2(\theta_h)\ge c_4\min(r^2,1)\).
Indeed, translate to the nearest point in \(G\) and use
\(\cos^2 x\le e^{-x^2}\) for \(|x|\le\pi/2\). For \(r\le1\), the
fourth-moment bound gives \(\mathbb E Y^2\le C r^4\). Paley–Zygmund,
and \(0\le Y\le1\) when \(r\ge1\), show that
\(Y\ge c_5\min(r^2,1)\) with probability at least \(c_5\).
A binomial tail bound and a torus grid now give the second assertion.
In detail, take coordinate spacing \(\eta_1\rho^2/j\) for a small
absolute \(\eta_1\). A nearest grid point is within
\(\eta_1\rho^2/\sqrt j\). Its distance to \(G\) is at least \(\rho/2\)
if the original point has distance at least \(\rho\). Each summand is
\(\sqrt j\)-Lipschitz. The grid has
\(\exp(O(j\log(Cj/\rho^2)))=\exp(o(n))\) points in (5), so the
total failure probability remains \(e^{-\Omega(n)}\).

### The target and the Fourier integral

Consider a pairing satisfying (6). Suppose now that the rows of \(X\)
are balanced, as every eligible history must be. There is a real
vector \(\lambda\) such that
\[
 \sum_\ell d_\ell\tanh(\lambda\cdot d_\ell)=b,\qquad
 \|\lambda\|_2\le C\|b\|_2/n .
\]
For \(b=0\) take \(\lambda=0\). Otherwise minimize
\(F(x)=\sum_\ell\log\cosh(x\cdot d_\ell)-x\cdot b\) on the ball
of radius \(C\|b\|_2/n\). On this ball
\(\max_\ell|x\cdot d_\ell|\le C B j/n\), which is smaller than an
absolute constant by (5). Its Hessian is
\(\sum_\ell\operatorname{sech}^2(x\cdot d_\ell)d_\ell d_\ell^{\mathsf T}
\succeq c_6 n I\). Taylor's inequality gives
\(F(x)\ge c_6 n\|x\|_2^2/2-\|x\|_2\|b\|_2>F(0)\) on the boundary for
sufficiently large \(C\). Choose the constant \(c\) in (5) after this
choice. An interior minimizer gives the asserted identity.

Tilt the independent orientation signs by \(\exp(\lambda\cdot S)\),
so the mean of \(S\) under the new law is \(b\). The fair-sign
probability of \(S=b\) is its tilted probability times \(e^{F(\lambda)}\),
and \(F(\lambda)\ge-CB^2j/n\). To lower-bound the tilted probability,
integrate the centered characteristic function
\[
 \Psi(\theta)=e^{-i\theta\cdot b}
 \prod_\ell\frac{\cosh(x_\ell+i\,\theta\cdot d_\ell)}{\cosh x_\ell},
 \qquad x_\ell=\lambda\cdot d_\ell,
\]
against normalized Haar measure on the torus. The squared modulus
of a factor is \(1-\operatorname{sech}^2(x_\ell)\sin^2(\theta\cdot d_\ell)\).
By (6), outside the \(\rho\)-balls about \(G\) the product has modulus
at most \(e^{-c_7 n\rho^2}\).

Every translated ball has the same integrand as the ball at zero.
In fact, setting all orientations to plus gives a balanced word \(z\)
and \(Xz=2(\sum_\ell d_\ell-b)\). Every coordinate of \(Xz\) is
divisible by four because the corresponding row of \(X\) and \(z\)
are balanced and \(4\mid n\). Thus \(\sum_\ell d_\ell-b\) is even
coordinatewise, and translation by any \(g\in G\) multiplies the
integrand by \(e^{i g\cdot(\sum_\ell d_\ell-b)}=1\).

On the ball at zero, write \(t_\ell=\theta\cdot d_\ell\), so
\(|t_\ell|\le c_0\). The centered phase of one factor is
\(\arctan(\tanh x_\ell\tan t_\ell)-t_\ell\tanh x_\ell\), of magnitude
at most \(C|x_\ell|\,|t_\ell|^3\). This follows from the cubic Taylor
remainders for tangent and arctangent at zero. The linear phase terms
sum to \(\theta\cdot b\) by the tilt equation. Using the upper
covariance bound in (6), the absolute total phase is at most
\[
 C(Bj/n)\,\sqrt j\,\|\theta\|_2
 \sum_\ell(\theta\cdot d_\ell)^2
 \le C' B j^{3/2}\|\theta\|_2^3\le \tfrac14
\]
after decreasing \(c_0\). The real part is positive throughout each
ball. On the smaller cube
\(\|\theta\|_\infty\le 1/(j\sqrt n)\), which lies inside the zero ball
for large \(n\), it is at least an absolute positive constant. Indeed,
\(\sum_\ell t_\ell^2\le C n\|\theta\|_2^2\le C\), and the modulus
of each factor is at least \(e^{-C t_\ell^2}\).
The cube has normalized volume \(e^{-O(j\log n)}\). Since
\(n\rho^2=c_0^2 n/[(1+B)^{2/3}j]\), (5) makes the exterior integral
smaller than half this lower bound. Fourier inversion and removal of
the tilt therefore give, for every such pairing,
\[
 \Pr_{\varepsilon}(S=b)\ge \exp[-C(j\log n+B^2j/n)].                 \tag{7}
\]

### Returning to the sequential law

The probability over independent \(X\) that more than half of the
random pairings fail (6) is \(e^{-\Omega(n)}\), by averaging the
fixed-pairing bound and applying Markov's inequality. Call all other
arrays good. For a good orthogonal history, average (7) over its good
pairings and use (3). The fraction \(p_j\) of *all* sign words eligible
at that history satisfies
\[
 p_j\ge\exp[-C(L+j\log n+B^2j/n)] .
\]
At \(j=0\), (3) alone gives \(p_0\ge e^{-CL}\).

The density of any particular orthogonal history of length \(j\) under
the sequential sampler relative to the independent array law is
\(\prod_{i<j}p_i^{-1}\). If this is the first bad history, its earlier
prefixes were good. Its density is then at most
\(\exp(C[jL+j^2\log n+B^2j^2/n])\). The event of a bad width-\(n\)
array under the independent law costs \(e^{-c_8 n}\), uniformly in
\(1\le j\le J\). Each term in the density exponent is at most a small
constant times \(n\) by (5), after choosing \(c\) sufficiently small.
Summing over the first bad index gives \(e^{-c'n}\). At a good history
the lower bound for \(p_j\) guarantees that another row is available.
This proves (5).

## Refreshing one row

At every admissible width one can use a single exchange to escape even a
prescribed prefix with no eligible next row. Under the size assumptions
of the theorem, take any orthogonal \(k\)-row prefix, \(k\ge2\), and
remove any one of its rows. The remaining \(k-1\) rows admit the
removed row as a witness. Redraw that row uniformly from all eligible
sign words. With probability at least \(1-2^{-n+o(1)}\) the refreshed
\(k\)-row prefix admits \(n^{1-a/2-o(1)}\) additional rows. Every entry
in the \(k-1\) retained rows stays fixed. For fixed \(k\) the
continuation has length at least a positive constant times \(n\).
Starting the sequential sampler at the deletion gives the success bound
in (5), with the redraw counted as its first step. The exchange
preserves all row orthogonality equations at both sign endpoints.

## Widths at which every short prefix extends

There is also an arithmetic condition under which every prescribed
prefix has a first extension. For \(k\ge2\) define
\[
 D_k=\left\lfloor k^{k/2}/2^{k-1}\right\rfloor,\qquad
 Q_k=4\operatorname{lcm}(1,2,\ldots,D_k).
\]
If \(Q_k\mid n\) and \(n\ge4k\,2^{2k-2}D_k\), then every \(k\)-row
orthogonal sign frame of width \(n\) admits a perpendicular sign row.
Consequently the earlier continuation and sampling bounds start from
any prescribed prefix at those widths, in their stated height ranges.

To prove this, normalize the first row and use the types \(A_i\) and
counts \(f_i\) as before. Call a type frequent if
\(f_i\ge n/(2kM)\), where \(M\le2^{k-1}\) is the number present. The
frequent types span \(\mathbb R^k\). Indeed,
\(\sum_i f_i A_i A_i^{\mathsf T}=nI_k\). The other types have total
multiplicity below \(n/(2k)\), and each \(A_i A_i^{\mathsf T}\) has
operator norm \(k\). Choose \(k\) independent frequent types and write
\(H\) for their square matrix. Its determinant has absolute value
\(2^{k-1}d\), with \(1\le d\le D_k\).

Let \(x_i\) be the number of plus signs we will use on type \(i\).
The orthogonality equations are \(\sum_i x_i A_i=(n/2)e_1\), since
the row sums of the prescribed frame are \(n,0,\ldots,0\). Every
entry of \(H^{-1}e_1\) has denominator dividing \(2d\), since its
cofactor is a sign determinant of order \(k-1\) and hence divisible
by \(2^{k-2}\). Thus \((n/2)H^{-1}e_1\) is integral as soon as
\(4d\mid n\), which follows from \(Q_k\mid n\).

For each type outside the basis, choose
\(x_i=d\lfloor f_i/(2d)\rfloor\). This is a valid count, and its
distance from \(f_i/2\) is less than \(d\). By Cramer's rule each
entry of \(H^{-1}A_i\) has denominator dividing \(d\) and magnitude
at most \(D_k/d\), by applying the sign determinant bound to the
matrix with one column replaced. Set the basis counts to
\[
 x_{\rm basis}=H^{-1}\left((n/2)e_1-
                    \sum_{i\ {\rm outside\ the\ basis}}x_i A_i\right).
\]
These counts are integral. Comparing with the real solution
\(x_i=f_i/2\), we see that every basis count differs from \(f_i/2\)
by at most \(M D_k\). The frequency bound and the width hypothesis
give \(f_i\ge n/(2kM)\ge2MD_k\) on the basis, so these counts also
lie between zero and \(f_i\). Placing the specified number of plus
signs in each type gives the desired row. For a given frame it
suffices that one frequent basis satisfy \(4d\mid n\).

For fixed \(k\) this includes a positive proportion of all widths
divisible by four. It also gives a statement in each fixed-ratio
interval with growing \(k\). Fix \(c>1\) and \(0<\alpha<2\). For large
\(N\), take \(2\le k\le\alpha\log\log N/\log\log\log N\). Then
\(D_k\le(\log N)^{\alpha/2+o(1)}\), and the elementary bound
\(\log\operatorname{lcm}(1,\ldots,D)\le D\log D\) gives \(Q_k=N^{o(1)}\).
The width hypothesis also holds throughout \([N,cN]\). Counting its
multiples of \(Q_k\) yields at least \(N^{1-o(1)}\) widths on which
every prescribed \(k\)-row frame admits an extension. At these heights
\(B_k=N^{o(1)}\), so the construction above supplies
\(n^{1-o(1)}\) further rows at each such width \(n\). This counts widths
with guaranteed partial-frame extension. Completion to full height is
open.
