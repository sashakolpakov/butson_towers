# What source marginals can determine about the square coefficient

There is an absolute \(c>0\) such that for every sufficiently large
\(n\equiv4\bmod8\), the uniform binary isometry source has the same
joint answers to any \(\lfloor cn\rfloor\) vector queries as a measure
supported entirely on matrices that fail real orthogonality. The
queries may ask for \(gx\) or \(g^{-1}y\), in any adaptive order.
In particular, they may reveal entire rows and columns of the
dephased sign array. This statement holds whether or not an ordinary
Hadamard matrix exists at that order.
[Finite isometry source](normalized_theta_kernels.md#the-binary-orthogonal-group) ·
[Square theta coefficient](function_field_theta_kernel.md)

## Removing all successes while preserving uniform-source marginals

Let \(G=O(V,Q)\) with the uniform probability measure and
\(\dim V=n-2\). Write \(\mathcal H\subseteq G\) for the elements with
ordinary Hadamard output and \(\alpha=|\mathcal H|/|G|\).
Ferber, Jain and Zhao prove that the number of labeled real Hadamard
matrices is at most \(2^{(1-c_H)n^2/2}\) at all sufficiently large
multiples of four, with an absolute \(c_H>0\). The dephased array
determines its source element since its row labels span \(V\).
The group-size bound for a single marked base row gives
\(|G|\ge2^{n^2/2-O(n)}\). Thus
\(\alpha\le 2^{-c_Hn^2/2+O(n)}\).
[Ferber, Jain and Zhao, Theorem 1.2](https://doi.org/10.1017/S0963548321000377) ·
[Group-size bound](theta_partial_period.md#multiplicity-at-an-unconditional-theta-coefficient)

This gives a quantitative requirement for a biased sampler. Let
\(u\) be uniform on \(G\) and \(s=\mu(\mathcal H)\) the success probability
of another source law. When \(0<\alpha<1\), grouping the terms in
relative entropy according to success gives
\[
    D_{\rm KL}(\mu\|u)
    \ \ge\ s\log(s/\alpha)+(1-s)\log((1-s)/(1-\alpha))
    \ \ge\ s\log(1/\alpha)-\log 2 .
\]
In particular \(o(n^2)\) relative entropy from the uniform group
law forces \(s=o(1)\). The same conclusion holds at \(\alpha=0\)
because then \(s=0\). A sampler with success tending to one must
supply order \(n^2\) relative entropy. This is a condition on its
output distribution. It need not take \(n^2\) operations to create
that distribution.

For instance, suppose a sampler is compared with a chain whose
transition kernels \(K_i^0\) each preserve \(u\), started at \(u\).
If its actual initial law is \(\mu_0\) and its transitions are \(K_i\),
the relative entropy of its final law from \(u\) is at most
\[
       D_{\rm KL}(\mu_0\|u)+
       \sum_i \mathbb E_\mu D_{\rm KL}
                 (K_i(X_{i-1},\cdot)\|K_i^0(X_{i-1},\cdot)).
\]
Factor the joint path probabilities into transitions, add their
logarithms and then pass to the final marginal. This bound applies
to chains of probability kernels. Signed theta transforms need their
own estimates.

Fix \(t=\lfloor c_Hn/8\rfloor\). In the real function space
\(L^2(G)\) take \(\mathcal U\) to be the span of all indicators of
events \(gx_i=y_i\) for \(1\le i\le t\). Vacuous constraints
\(g0=0\) allow fewer queries, including the constant function.
This space is invariant under left translations of \(G\), and its
dimension \(D\) is at most \(|V|^{2t}\). Thus
\[
                       D\alpha\le 2^{-c_Hn^2/4+O(n)} .
\]

Let \(P\) be orthogonal projection onto \(\mathcal U\).
For an orthonormal basis \(\phi_1,\ldots,\phi_D\) of \(\mathcal U\),
\(\sum_j\phi_j(g)^2=D\) at every \(g\). Translation invariance makes
the sum constant, and its mean is \(D\). In particular
\(\|f\|_\infty\le\sqrt D\|f\|_2\) for \(f\in\mathcal U\).
The positive operator \(Tf=P(\mathbf1_{\mathcal H}f)\) on
\(\mathcal U\) has trace \(D\alpha\) by the same basis identity.
Its operator norm is at most that trace. Also
\(\|P\mathbf1_{\mathcal H}\|_2\le\alpha\sqrt D\), by pairing with a
unit vector in \(\mathcal U\).

For large \(n\), \(D\alpha<1/2\). Define
\[
 v=(I-T)^{-1}P\mathbf1_{\mathcal H},\qquad
 w=\mathbf1_{G\setminus\mathcal H}(1+v).
\]
Then \(\|v\|_\infty\le D\alpha/(1-D\alpha)<1\), so \(w\) is positive
on every failure and zero on every success. Moreover
\(Pw=1-P\mathbf1_{\mathcal H}+v-Tv=1\). Thus \(w\) is a density of
mean one and has the uniform-source expectation on every test in
\(\mathcal U\). On its support it differs from one by at most
\(2^{-c_Hn^2/4+O(n)}\).

A fixed transcript of an adaptive procedure is one event of the
above form. An inverse query \(g^{-1}y=x\) contributes the same
constraint as \(gx=y\). Hence every transcript has its uniform-source
probability under the new law, also after fixing the procedure's
independent random bits. In particular all joint laws of any \(t\)
chosen rows or columns, in any mixture, are preserved. The uniform
arithmetic source retains its specified group law. The reweighted
source agrees with it on the stated tests.

A separate distribution on failures also matches all simultaneous
entry-product moments using at most \(an\) positions in each row and
column, for a small absolute \(a>0\). This includes powers of the
full determinant. [Matching the entry products](theta_matching_moments.md)

## A positive full-degree weight and its finite-field trace formula

For a source output \(X=S(g)\) put
\[
 A=XX^{\mathsf T}-nI,\quad B=X^{\mathsf T}X-nI,\quad
 F=\|A\|_F^2=\|B\|_F^2,\quad W=\det(XX^{\mathsf T}/n).
\]
Both defects have zero diagonal and entries divisible by eight.
Moreover \(XX^{\mathsf T}/4\equiv I\bmod2\). Thus every output is
nonsingular and \(0<W\le1\), with equality to one precisely at an
ordinary Hadamard matrix.

The strict support and modulus inequality at modulus eight gives
\[
                         F>64(n-\sqrt F)\qquad (F>0).
\]
[Support and modulus bound](signed_gram_threshold.md#support-and-modulus-bound)

In particular \(F\ge32n\) at every failure for \(n\ge128\), by
considering \(\sqrt F\ge n/2\) and its complement. If \(1+x_i\) are
the eigenvalues of \(XX^{\mathsf T}/n\), their sum is \(n\), so
\[
                 -\log W=\sum_i(x_i-\log(1+x_i)).
\]
For \(|x_i|\le1/2\) the summand is at least \(2x_i^2/9\) by its
second derivative. A summand with \(|x_i|>1/2\) is at least
\(1/2-\log(3/2)\). As \(\sum_i x_i^2=F/n^2\), every failure at
\(n\ge128\) has \(W\le\exp(-4/n)<q=1-2/n\). The looser rational
endpoint allows exact arithmetic in the polynomial below.

For any source law this gives the explicit lower bound
\[
         \Pr(X\text{ is Hadamard})
                \ \ge\ \frac{\mathbb E W^j-q^j}{1-q^j},\qquad j\ge1.
\]
There is also a finite polynomial recovering the integer count.
Let \(T_j\) be the Chebyshev polynomial with
\(T_j(\cos\theta)=\cos(j\theta)\), and set
\[
       L_j(w)=\left(\frac{T_j(2w/q-1)}{T_j(2/q-1)}\right)^2 .
\]
It equals one at a success and lies between zero and
\(4\exp(-2j\,\operatorname{arcosh}(2/q-1))\) at a failure. Therefore
\(\lfloor\sum_{g\in G}L_j(W(g))\rfloor=|\mathcal H|\) when
\(2j\,\operatorname{arcosh}(2/q-1)>\log(4|G|)\). A choice
\(j=O(n^{5/2})\) suffices. These bounds need moments of the full
array; a positive estimate at the required precision remains open.

The moments have a formula on the finite-field source. Write
\(\pi\) also for the isometry of \(V\) induced by a permutation of
the \(n\) coordinates, and \(\operatorname{tr}_V\) for binary trace.
Then
\[
       \det S(g)=
       \sum_{\pi\in\mathfrak S_n}\operatorname{sgn}(\pi)
                       (-1)^{\operatorname{tr}_V(\pi^{-1}g)} .
\]
Indeed \(\sum_i v_i=0\) and
\(\sum_i v_i B(v_i,x)=x\): choose the even representative with last
coordinate zero and expand the sum. Also
\(\pi v_i=v_{\pi(i)}+v_{\pi(n)}\). Hence the sign in the permutation
product of entries is
\((-1)^{\sum_i B(\pi^{-1}g v_i,v_i)}
=(-1)^{\operatorname{tr}_V(\pi^{-1}g)}\).
For any law \(\mu\) write
\(\widehat\mu(M)=\mathbb E_\mu(-1)^{\operatorname{tr}_V(Mg)}\).
Expanding the determinant yields
\[
 \mathbb E_\mu W^j=n^{-nj}
  \sum_{\pi_1,\ldots,\pi_{2j}\in\mathfrak S_n}
   \left(\prod_{\ell=1}^{2j}\operatorname{sgn}(\pi_\ell)\right)
              \widehat\mu\!\left(\sum_{\ell=1}^{2j}\pi_\ell^{-1}\right).
\]
This is an alternating sum of actual finite-field Fourier coefficients.
The displayed lower bound depends on its value, including cancellations.
For \(j\le an\) with a sufficiently small absolute \(a>0\), its value
under the uniform group law agrees, up to exponentially small relative
error, with the corresponding independent-sign determinant moment.
[Moment comparison and its proof](theta_source_determinant.md)

For an exact check take the dephased Paley matrix at \(n=12\), with
last row and column positive, and core entries \(+1\) at nonzero
square differences \(i-j\bmod11\) and \(-1\) elsewhere. With row
indices starting at zero, the alternating trace sum equals
\(-2\,985\,984\) initially, \(512\,000\) after switching rows
\(\{0,1,2,3,4,5\}\), and \(-512\,000\) after a further switch on
\(\{3,4,5,6,7,8\}\). Fraction-free determinant elimination on the
three integer sign matrices gave the same values. The trace
calculation used the binary basis \(e_i+e_{10}\), \(0\le i<10\),
with section \(Tz=(z,\sum z,0)\) and projection
\(Cx=(x_i+x_{11})_{i<10}\). Then
\(\operatorname{tr}_V(\pi^{-1}g)=\sum_i(TgC)_{\pi(i),i}\).
Summing over subsets of available permutation images, with the usual
inversion sign for each added image, evaluates all permutation terms.

## A pair of explicit subgroup cosets

Let \(n\equiv4\bmod8\), \(n\ge12\), and suppose an ordinary Hadamard
matrix of order \(n\) exists. On the finite isometry source there are
two probability measures with identical joint laws on every set of
fewer than \(k\) complete rows, where
\[
               k\ge\max\{1,(n-1-33n^{1/3})/6\}.
\]
Their probabilities of producing a Hadamard matrix are \(2^{1-k}\)
and zero. Both measures are uniform on cosets of the same elementary
abelian subgroup. Thus identical row marginals can occur with a
positive and a vanishing full theta coefficient, even with this
restriction on the source laws.

This construction uses the initial Hadamard matrix to choose disjoint
six-row switches. [Source reflections](normalized_theta_kernels.md#six-column-moves-and-a-finite-field-source)

## Six rows with a nonzero joint product sum

Restrict an arbitrary sign array to \(r\) rows of length \(n\).
For a six-subset \(S\) of the rows put
\(c_S=\sum_{j=1}^n\prod_{i\in S}H_{ij}\).
For \(x\) the sum of a vector of \(r\) signs, define \(K_6(x;r)\)
as the coefficient of \(z^6\) in
\((1+z)^{(r+x)/2}(1-z)^{(r-x)/2}\). Expanding the square gives
\[
 \sum_{|S|=6}c_S^2
 = n\binom r6+\sum_{j\ne l}K_6(x_{jl};r),
 \qquad x_{jl}=\sum_i H_{ij}H_{il}.
\]
For \(r\ge6\), each term \(K_6\) is at least \(-515r^3/720\).
Indeed the generating polynomial gives
\[
 720K_6=x^6+(40-15r)x^4+(45r^2-210r+184)x^2
                           -15r(r-2)(r-4).
\]
The coefficient of \(x^2\) is nonnegative, and
\(x^6-15rx^4\ge-500r^3\) by minimizing the cubic in \(x^2/r\).
For \(r\ge10\), \(\binom r6\ge(r/2)^6/720\).
Consequently some \(c_S\ne0\) whenever \(r>33n^{1/3}\).

For the first choice of six rows there is a sharper calculation at
small orders. Dephase \(H\) with positive last row and column.
On its \(n-1\) nonbase rows \(x_{jl}=-1\) for every \(j\ne l\).
The generating polynomial is then \((1-z)(1-z^2)^{(n-2)/2}\), giving
\[
 \sum_{|S|=6}c_S^2
 =n\left[\binom{n-1}{6}-(n-1)\binom{(n-2)/2}{3}\right]>0.
\]
The two terms in brackets have ratio \((n-3)(n-5)/15>1\) at
\(n\ge12\). At \(n=4\) all six elements of the binary source give
ordinary Hadamard matrices; a zero-success source law there is impossible.

## Independent switches and two source measures

The source assigns to \(g\in O(V,Q)\) the matrix
\(S(g)_{ij}=(-1)^{B(gv_i,v_j)}\), with \(v_i=[e_i+e_n]\).
Take the source element giving the dephased \(H\).
For a six-set \(B_0\) avoiding row \(n\), let \(v\) be its indicator
class. It has \(Q(v)=1\). Precomposing \(g\) with the reflection
\(T_v:x\mapsto x+B(x,v)v\) multiplies each row in \(B_0\), entry by
entry, by the joint product of the six rows in \(B_0\). This follows
from \(B(v_i,v)=\mathbf1_{i\in B_0}\) and
\(\sum_{i\in B_0}v_i=v\). All other rows and the positive last column
retain their original values.

Start with all \(n-1\) nonbase labels available. Choose a six-set
\(S\) with \(c_S\ne0\), a witness \(\beta\in S\), and an available
label \(i\notin S\). Form the switch support
\(B_0=(S\setminus\{\beta\})\cup\{i\}\). Remove only \(B_0\) from the
available labels. Continue while more than \(33n^{1/3}\) labels
remain, making at least the first switch by the small-order calculation.
This gives the stated number \(k\) of disjoint six-sets. Their
reflections commute since their binary indicator vectors are
orthogonal.

Consider any nonempty choice of switches and take the last selected
one in construction order. Its witness \(\beta\) was available at that
step, lies outside the selected support, and is untouched by every
selected switch. The changed row \(i\) is the product of the five
original rows in \(S\setminus\{\beta\}\). Its inner product with the
original row \(\beta\) equals \(c_S\ne0\). Thus the unswitched array
is the unique ordinary Hadamard matrix among the \(2^k\) switch
choices. All choices give distinct source elements: a coincidence
would make their nonempty symmetric difference fix the initial array.

Choose the switch bits uniformly with even parity to obtain the first
law, and uniformly with odd parity for the second. These are cosets
of the even subgroup in the source. Any set of fewer than \(k\) rows
sees fewer than \(k\) bits, because the switch supports are disjoint.
Those bits have the same uniform law under either parity condition.
The conclusion also holds for a procedure that reads fewer than
\(k\) rows adaptively: each fixed transcript specifies its queried
rows and their values, so its probability agrees under both laws.
Only the even law includes the unswitched array. The surjection onto
the isometry group lets one realize the two laws by selecting one
function-field representative for each of their group elements.

One can even preserve the row marginals of the uniform law on the
entire group \(G=O(V,Q)\). Keep its mass outside the switch cube and
redistribute the cube's mass uniformly onto its odd half. Every joint
marginal on fewer than \(k\) rows is unchanged, while the full success
probability decreases by exactly \(1/|G|\). Redistributing onto the
even half increases it by the same amount. Successes elsewhere in
the group retain their original mass.
