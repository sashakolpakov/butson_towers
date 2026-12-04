# One further orthogonal sign row in a scalar-group frame

Let the sign square \(X\) have \(G=M+d\) groups of odd size
\(\ell\), and put \(P=I_G\otimes{\bf1}_\ell\). We use the identities
\[
 n=\ell G+M,\qquad XX^{\mathsf T}=nI-MPP^{\mathsf T},\qquad
 XP=PB,\qquad BB^{\mathsf T}=B^{\mathsf T}B=wI_G,\quad w=M+\ell d.
\]
Every entry of \(B\) is an odd integer of absolute value at most
\(\ell\), being a sum of \(\ell\) signs in a physical block. Assume
\(4\mid G,M\), and fix any Hadamard matrix \(H\) of order \(M\).
[Scalar-group identities](scalar_group_deficit.md)

Write \(k=\ell d,\ L=\log M\). Suppose for fixed \(\alpha>2\) and
\(J>3\alpha+2\) that \(\ell\asymp L^\alpha\) and
\(\delta=k/M\asymp L^{-J}\). Then one can choose \(M\) row groups
and assign the signed rows of \(H\) to them so that the resulting
\(\ell M\) full sign rows of length \(n\) admit one further
orthogonal sign row. The random procedure below succeeds with
probability tending to one. In particular, for any fixed \(A>0\),
the density-one choice with \(\alpha=A+2\) gives \(r(n)\ge\ell M+1\)
and \(n-\ell M\le n/(\log n)^A\) on a set of relative density one
among the multiples of four. The group choice and signs are part of
the construction. The [pointwise transfer](scalar_group_row_iteration.md)
also allows a rectangular input at every sufficiently large multiple
of four. A [joint choice](scalar_group_two_axis_extension.md) adds a
row and column on the same square.
[Density-one parameters](scalar_group_compatible_tail.md#which-tail-lengths-suffice)

## Matching the row sums

Given sign vectors \(y,t\) of respective lengths \(G,M\), try the
physical row \((Py,t)\). Its inner product with a retained row in
group \(i\), with signed tail \(h\), is \((By)_i+h t\). Hence it
suffices to match every absolute score \(|(Ht)_j|\) injectively
to an equal \(|(By)_i|\). Assign the row of \(H\) with the sign that
cancels the score. The old rows remain mutually orthogonal by the
first Gram identity, including rows in the same group.

Put \(R=\sqrt{4ML}\), \(s=\lfloor d/4\rfloor\). Prescribe \(s\) entries
of a mean vector \(z\) with magnitudes evenly spaced on \([0,R]\),
including the endpoints. Give one further entry the value
\((wk-\sum_{i=1}^s z_i^2)^{1/2}\), and set the others to zero.
The radicand is positive since \(sR^2=O(dML)=o(wk)\). Choose the
grid signs so that
\[
 \mu=B^{\mathsf T}z/w,\qquad B\mu=z,\qquad
 \sum_j\mu_j^2=k,\qquad \max_j|\mu_j|=O(\ell\sqrt{\delta}).
\]
Indeed the one further entry contributes at most \(\ell\sqrt{k/w}\)
to each coordinate. With independent fair signs on the grid,
the sum of squared coefficients of each coordinate is
at most \(s\ell^2 R^2/w^2\). Hoeffding's inequality and a union
bound over \(G\) give a choice with grid contribution
\(O(\ell\sqrt{d/M}\,L)=O(\ell\sqrt{\delta})\), since
\(\ell\gg L^2\). In particular all \(|\mu_j|\le1/2\) eventually.

Draw \(y_j\) independently with means \(\mu_j\), and \(t_j\)
independently and fairly. Condition each word separately on the
parity of its number of negative signs that makes all its row
scores \(2\bmod4\). To see that this is possible, reduce the odd
entries in each matrix to the representatives \(1,-1\bmod4\).
The inner product of two rows is zero modulo four, so the Hamming
distance of the reduced rows is even. All reduced row sums agree
modulo four. Changing one input sign adds two modulo four to every
score. The conditioning has probability \((1+O(2^{-G}))/2\) for
\(y\) by the product formula for sign parity, and \(1/2\) for \(t\).

Before conditioning, each score of \(B\) has variance
\[
 \sigma_i^2=w-\sum_j B_{ij}^2\mu_j^2
      =M-\sum_j(B_{ij}^2-1)\mu_j^2
      =M+O(M\delta^2\ell^2).
\]
Here \(\sum_j(B_{ij}^2-1)=w-G\le k\). The variances for \(H\) are
exactly \(M\).

## Local probabilities for up to four scores

Use \(D=B\) or \(H\), of order \(N=G\) or \(M\). On the \(H\) side
set all biases to zero. Let \(S_i\) be the score of row \(i\), and
let \(g_i\) be the normal density with the mean \(\zeta_i\) and
variance \(\sigma_i^2\) of its unconditioned score. Under the
parity conditioning put \(p_i=\Pr(|S_i|=r)\) and
\(N_D(r)=\#\{i:|S_i|=r\}\). Uniformly for \(r>0,\ r\equiv2\bmod4\),
\[
 \begin{split}
 p_i&=4[g_i(r)+g_i(-r)]+O(M^{-1}L^C),\\
 \mathbb E\big(N_D(r)-\mathbb E N_D(r)\big)^4&=O(ML^C).       \tag{1}
 \end{split}
\]
Here and below \(C\) denotes some fixed exponent and can increase
between bounds. The absolute errors suffice even at the largest
levels.

For \(j\le4\) distinct rows call their tuple regular if every one
of the \(2^{j-1}\) projective column patterns in \(\{\pm1\}^j/\{\pm1\}\)
occurs in at least \(c_jM\) columns consisting entirely of unit entries.
All but \(O_j(M^{j-1})\) tuples are regular for suitable \(c_j>0\).
To count patterns in \({\rm sgn}(D)\), expand the pattern indicator
in products indexed by even row subsets. For a nonempty even subset,
fix all rows except the last member of the subset. The other signs
in that subset have product a sign vector \(v\) of length \(N\).
The identity \(\sum_i|\langle D_i,v\rangle|^2\le wN\) gives only
\(O_j(1)\) last rows exceeding \(cM\) in absolute correlation for
each fixed \(c>0\). Replacing \(D_i\) by its signs changes the sum
by at most \(\sum_h(D_{ih}^2-1)\le k=o(M)\). Choose the correlation
cutoff small compared with \(2^{-j}\). Discarding columns containing
any nonunit entry in the tuple costs at most \(jk=o(M)\).

Even an irregular tuple contains \(j\) independent unit patterns
each repeated \(\gg_j M\) times. The full \(j\)-row Gram is at
least \(MI_j\). Dropping the at most \(jk\) nonunit columns subtracts
a matrix of operator norm at most \(j^2k\ell^2=o(M)\). Dropping
patterns that occur fewer than \(c'_jM\) times costs at most
\(2^{j-1}jc'_jM\) in operator norm. A small \(c'_j\) leaves a
positive definite Gram. Given all inputs outside \(j\) such
independent pattern classes, a prescribed score vector determines
each of their signed scalar sums. Each sum of \(\gg_j M\)
independent signs with biases at most \(1/2\) has maximum atom
\(O_j(M^{-1/2})\), by integrating its characteristic function,
bounded in modulus by \(\exp(-cM\sin^2\theta)\). The classes are
independent. Parity conditioning and taking absolute values cost
only fixed factors, proving the joint atom bound \(O_j(M^{-j/2})\)
for every tuple and every subset of its rows.

Write \(V=D\,{\rm diag}(1-\mu_j^2)D^{\mathsf T}\) and
\(R_{ab}=V_{ab}/M\) for distinct rows. Orthogonality of \(D\)
and the bias bound give
\[
 \max_{a\ne b}|R_{ab}|\ll\ell^2\delta=o(1/L),\qquad
 \sum_{a\ne b}R_{ab}^2=O(M),\qquad
 \sum_{a\ne b}|R_{ab}|=O(M^{3/2}).
\]
The first inequality follows by Cauchy–Schwarz from the row norms.
The next two follow from \(\|V\|_{\rm op}\le w\) and Cauchy–Schwarz.

For regular rows indexed by \(I\), \(|I|=j\), consider first the
unconditioned joint characteristic function. Its peaks on the
\(2\pi\)-torus are the annihilator \(E\) of \(2\mathcal L\), where
\(\mathcal L=\{v\in\mathbb Z^j:v_a\equiv v_b\bmod2\}\).
Indeed the signed unit patterns generate \(\mathcal L\), since they
supply one all-ones vector and every \(2e_a\) by taking differences
(for \(j=1\), the unit vector itself suffices). All actual columns,
including nonunit ones, belong to \(\mathcal L\).
Thus \(|E|=2^{2j-1}\). The possible scores belong to the affine
lattice \(\zeta_0+2\mathcal L\), where \(\zeta_0=D_I{\bf1}\) is
the all-positive score. Every target \(x=(\pm r)_I\) belongs to
this lattice because its differences from the row sums are even
and agree modulo four. Consequently all peaks give identical
integrals in Fourier inversion. Every such target also forces
the chosen input parity. Dividing its mass by the probability of
that parity gives a total prefactor \(4^j(1+O(2^{-N}))\) on the
integral about the origin, with the usual \((2\pi)^{-j}\) normalization.

The modulus of a single factor with argument \(u\) is
\((1-(1-\mu^2)\sin^2u)^{1/2}\). The repeated unit patterns therefore
bound the modulus of the product by
\(\exp(-c_jM\,{\rm dist}(\theta,E)^2)\). In fact, the sum of
\(\sin^2\langle v,\theta\rangle\) over the unit patterns vanishes
precisely at \(E\), has positive definite Hessian there, and is bounded
below away from those points by compactness. A ball of radius
\(C_0\sqrt{L/M}\) about each peak leaves total mass \(O(M^{-10})\)
outside for sufficiently large fixed \(C_0\).

In the ball at zero, extract the factor
\(\exp({\rm i}\langle\zeta,\theta\rangle-
\tfrac12\sum_{a\in I}V_{aa}\theta_a^2)\) from the characteristic
function. The logarithm of the remaining factor is
\[
 U_2+U_3+O_j(M\ell^4|\theta|^4),\quad
 U_2=-\sum_{a<b}V_{ab}\theta_a\theta_b,\qquad
 U_3=\frac{{\rm i}^3}{6}\sum_{a,b,c\in I}\kappa_{abc}\theta_a\theta_b\theta_c .
\]
The third cumulants satisfy \(|\kappa_{abc}|\ll_j M\ell^3\).
These estimates follow by summing Taylor expansions of the individual
logarithms near zero, where \(\ell|\theta|=o(1)\) and the four
derivatives are uniformly bounded in each scalar argument.
Here \(U_2,U_3=o(1)\) uniformly on the ball by the above bounds.
Replace the remaining factor by \(1+U_2+U_3\) and integrate.
The total error in the conditional joint probability is at most
\[
 C M^{-j/2}L^C\left(M^{-1}+\sum_{\{a,b\}\subset I}R_{ab}^2\right). \tag{2}
\]
Indeed the fourth-degree remainder and \(|U_3|^2\) cost
\(O(M^{-1}L^C)\) times the Gaussian mass. The largest value of
\(|U_2|^2\) is \(O(L^2\sum R_{ab}^2)\). Gaussian tails also allow
us to integrate the three retained terms over all of \(\mathbb R^j\).

Each retained monomial differentiates a product of the \(g_i\)
in the coordinates it uses. A derivative of order \(h\) of
\(g_i\) has supremum \(O_h(M^{-(h+1)/2})\), uniformly in its mean.
Now sum over the signs in \(x=(\pm r)_I\). The leading term is
\(\prod_{i\in I}4[g_i(r)+g_i(-r)]\). A monomial involving exactly
the labels in \(J'\subseteq I\) gives a coefficient depending on
those labels alone times the undifferentiated signed densities
for all the other labels. This factorization uses the \(4^j\)
prefactor above. The single-label cubic terms together with their
leading terms equal their exact marginals up to
\(O(M^{-3/2}L^C)\) by the same expansion for \(j=1\). In particular
the first assertion of (1) follows. Regrouping the expansion gives
the following expression, with additive error (2):
\[
 \Pr\bigl(|S_i|=r\text{ for all }i\in I\bigr)
 =
 \prod_{i\in I}p_i+
 \sum_{\substack{J'\subseteq I\\2\le |J'|\le3}}
       b_{J'}\prod_{i\in I\setminus J'}p_i .
 \tag{3}
\]
The pair coefficients have size
\(O(M^{-1}|R_{ab}|+M^{-3/2}L^C)\), and the triple coefficients have size
\(O(M^{-2}L^C)\), by the derivative bounds. Products of two
single-label cubic corrections cost \(O(M^{-1}L^C)\) relative to
the scale \(M^{-j/2}\). Replacing densities outside a pair term by
exact marginals costs at most that scale times
\(O(L^C[M^{-1}+R_{ab}^2])\), since
\(|R_{ab}|M^{-1/2}\le (R_{ab}^2+M^{-1})/2\).
All of these are already in (2). Formula (3) holds on every
subset of a regular tuple with the same coefficients for shared
labels, since the subset inherits abundant unit patterns.

Write \(J_i={\bf1}_{\{|S_i|=r\}}-p_i\). For any four distinct regular
rows, expanding \(\mathbb E\prod J_i\) cancels the explicit terms
in (3), since each term corrects at most three labels. The sum of
the errors over quadruples is \(O(ML^C)\). In this sum each fixed
pair lies in \(O(M^2)\) quadruples and \(\sum R_{ab}^2=O(M)\).
The \(O(M^3)\) irregular quadruples contribute \(O(M)\) by the
subset atom bound and \(p_i=O(M^{-1/2})\).

For three distinct labels with one repeated use
\(J_i^2=(1-2p_i)J_i+p_i(1-p_i)\). For a regular triple the centered
triple expectation contains just its triple coefficient and error (2).
Their sum in absolute value over triples is \(O(ML^C)\).
The irregular triples cost \(O(M^2 M^{-3/2})\).
The sum of absolute centered pair expectations over pairs is
\(O(\sqrt M L^C)\) by the pair coefficients, (2), the bounds on
\(\sum |R_{ab}|\) and \(\sum R_{ab}^2\), and the \(O(M)\)
irregular pairs. Multiplication by \(\sum_i p_i=O(\sqrt M)\)
controls the other contribution from \(J_i^2\).
For two distinct labels with any multiplicities the expectation
in absolute value is \(O(M^{-1})\), by the atom bounds. A single
label costs \(O(M^{-1/2})\). This proves the fourth-moment estimate.

## Every required level has enough rows

There are at least \(M\) rows of \(B\) with zero mean. For such a row
the difference between its marginal probability and that of a row
of \(H\) is \(O(M^{-1/2}\delta^2\ell^2+M^{-1}L^C)\), uniformly in
\(r\), using (1) and the bound \(O(M^{-3/2})\) for the derivative
of the normal density with respect to its variance. For every
\(0<r\le R\), at least \(c s/\sqrt L\) grid means have magnitude
within \(\sqrt M\) of \(r\). This holds at both endpoints because
the intersection of \([r-\sqrt M,r+\sqrt M]\) with the grid
interval has length at least \(\sqrt M\), and \(s/\sqrt L\to\infty\).
Each such row has marginal probability \(\gg M^{-1/2}\) at the
allowed level \(r\). Hence uniformly over these levels,
\[
 \mathbb E N_B(r)-\mathbb E N_H(r)
 \ \gg\ d/\sqrt{ML}.
\]
Indeed the total possible loss on \(M\) zero-mean rows is
\(O(\sqrt M\,\delta^2\ell^2+L^C)=o(d/\sqrt{ML})\), since
\(d=M\delta/\ell\) and \(\delta\ell^3\sqrt L=o(1)\).

By (1), the probability that either count deviates from its mean
by a third of this lower bound is \(O(ML^C/(d/\sqrt{ML})^4)\).
There are \(O(\sqrt{ML})\) possible levels up to \(R\), so the
sum of these probabilities is \(O(M^{-1/2}L^{C'})=o(1)\).
For \(t\), Hoeffding's bound followed by parity conditioning gives
\(\Pr(\max_i|(Ht)_i|>R)\le4M\exp(-R^2/(2M))=O(M^{-1})\).
All required levels are positive by parity. This proves the
simultaneous matching, and hence the asserted extra sign row.

## Keeping the extra row and the last columns together

At the [compatible tail lengths](scalar_group_compatible_tail.md) the
extra row can coexist with an orthogonal sign tail on all \(M\) last
columns. Let \(T_*\) be any sign matrix of size \(w\times M\) with
\(T_*^{\mathsf T}T_*=wI\), and choose any row \(t_*\) of it. Multiply
column \(j\) of \(T_*\) by \((t_*)_j t_j\). The chosen row becomes
the matched tail \(t\), and the column Gram remains \(wI\). Put
\((Py,t)\) on that row. The upper rows are orthogonal to it, and
their tails contribute \(\ell M I\) to the last column Gram.
Thus the same partially written square has \(\ell M+1\)
mutually orthogonal complete sign rows and \(M\) mutually orthogonal
complete sign columns.

There is also a rational square of Gram \(nI\) preserving every one
of these signs. A rational square of this Gram exists at any positive
multiple of four by using the four-square identity in diagonal blocks
of size four. Orthogonal reflections over the rationals can map its
first \(\ell M+1\) rows to the prescribed rows, one at a time in
the perpendicular space of those already matched. In the remaining
coordinates the prescribed pieces of the last \(M\) columns have
the same Gram as the current pieces. Both are \(wI-tt^{\mathsf T}\),
treating \(t\) as a column vector. The same reflection construction
matches two lists of rational vectors with the same Gram. Acting on
the remaining rows therefore makes the columns agree while preserving
the matched rows. What remains is to make the other entries signs.
[Rational reflection argument](sign_core_orthogonal_completion.md)

## Lifting the additional row to a family

Fix \(A,E>0\). There is a fixed \(b>0\) such that, in every interval
\([x,x+H]\), \(x\ge0\), all but \(O_{A,E}(H/(\log H)^E)\) admissible
orders have the following construction for sufficiently large \(H\).
Start with the grouped rows at a terminal length, match the extra row
there, and lift through the [residue-preserving transfers](scalar_group_uniform_intervals.md).
The descendants of the original grouped rows give at least
\(n(1-(\log H)^{-A})\) orthogonal sign rows. The descendants of the
additional row extend this same frame by at least
\[
                  \max\{1,\ n/[2H(\log H)^b]\}
\]
mutually orthogonal sign rows. The terminal frame is chosen by the
matching procedure. The result does not assert extension of an
arbitrarily prescribed input frame.

First, the terminal construction above, including the compatible tail,
is available outside \(O_{A_0,E_0}(X/(\log X)^{E_0})\) admissible
lengths in \([X,2X]\) for any fixed target exponents \(A_0,E_0>0\).
For this version take \(\alpha>\max(A_0,E_0)+4\), \(J>3\alpha+2\),
and use the tunable cells in the [compatible tail proof](scalar_group_compatible_tail.md).
In the [truncated Ramanujan estimate](scalar_group_ramanujan_intervals.md),
the first prime interval and its length, the second smooth window,
the dyadic group factor, and the moduli change from the displayed
schedule only by fixed powers of \(\log X\). Thus the Fourier estimate
and the fixed-modulus variance bound hold with adjusted fixed constants.
The exceptional class modulo \(\ell\) costs \(O(X/(\log X)^\alpha)\).
Choosing the Fourier error exponent large enough gives total weight
\(\gg U\) at each target outside \(O(X/(\log X)^{E_0+1})\) exceptions,
where \(U\) is the length of the first prime interval.

For compatibility, call a height \(w\) bad if the near-full rational
square at that height with relative deficit at most
\((\log w)^{-J-1}\) is unavailable. The same Ramanujan theorem,
now at scale \(w\asymp X/(\ell+1)\), bounds the number of bad heights
by \(O((X/(\ell+1))(\log X)^{-E_0-2})\). The fixed-height upper
sieve in the compatible tail proof bounds the total weight of their
representations by \(O(XU(\log X)^{-E_0-2}(\log\log X)^{O(1)})\).
The proper-prime-power contribution there is smaller than \(XU\)
by a positive power of \(X\), up to powers of \(\log X\), since the two
prime scales are \(X^{1/2+o(1)}\) and \(X^{1+o(1)}\). Removing all this
weight loses at most \(O(X/(\log X)^{E_0})\) additional targets.
At every remaining target the matching theorem applies to the chosen
representation, and the original row deficit is at most
\(n/(\log n)^{A_0}\).

Now choose dyadic \(H/2<Q\le H\), \(b=16(A+2)\), and stop the
residue-preserving transfers at \(m\le Q(\log Q)^b\). Mark the
residues of all admissible lengths below \(\sqrt Q\) and of the
exceptional terminal lengths up to this stopping bound. With
\(A_0=A+2,\ E_0=E+b+2\), their total cost is
\(O_{A,E}(Q/(\log Q)^{E+2})\) classes by dyadic summation. Each
occurs at most three times in the target interval. At an unmarked
terminal let \(q_0\) be the number of original grouped rows, so the
matching gives \(q_0+1\) orthogonal sign rows.

At every lift, assign all input rows to different groups at once.
Each produces \(\ell\) new orthogonal rows, with its own sign word
as the tail in that group. Restricting to the original input rows
gives precisely the frame obtained using just those assignments.
If \(P_*\) is the product of the successive values of \(\ell\)
(one for an empty chain), the two families therefore have
\(P_*q_0\) and \(P_*\) rows respectively. The product estimate for
the transfers gives \(P_*m/n\ge1-O((\log Q)^{-A-2})\), and
\(q_0/m\ge1-(\log m)^{-A_0}\) with \(m\ge\sqrt Q\).
These prove the claimed size for the first family. Also
\(P_*\ge n/(2m)\ge n/[2H(\log H)^b]\), proving the extension bound.

The same counts hold simultaneously for rows and columns of a single
sign square. At the terminal length use the [joint extension](scalar_group_two_axis_extension.md)
on two full frames of width \(M\). At each subsequent lift use all the
resulting words on their respective axes. The two assignments meet in
the fixed physical square \(X\), so either family can be traced back
to its terminal words. This gives \(P_*\) descendants of each added
word on its own axis.
