# Two Paley tournaments give polynomial-size dyadic designs

Let \(M\) be a power of two, \(K=4M\), and \(m\) a positive integer. The
block extension of a normalized sign matrix of order
\(4m\bmod K\) uses a binary matrix \(D\) on \(v\) points with
\[
 v\equiv1\pmod K,\qquad k\equiv1\pmod {2M},\qquad
 DD^T\equiv (k-\lambda)I+\lambda J\pmod M,\qquad
 k-\lambda\equiv m\pmod M.
\]
Here every row and column has degree \(k\). We construct a symmetric
such \(D\) and give strides \(v-1\) that reach every sufficiently
large order in the residue class. All threshold constants are uniform
in \(m\).

## The modular design

Choose primes \(w,q\) with
\[
       w\equiv4m-1\pmod K,\qquad wq\equiv1\pmod K.
\]
Both primes are \(3\bmod4\). For each such prime \(p\) write \(A_p\)
for the adjacency matrix of its Paley tournament on the finite field:
\((A_p)_{xy}=1\) if \(y-x\) is a nonzero square. Its row and column
degrees are \((p-1)/2\), and
\[
 A_p+A_p^T=J-I,\qquad
 A_pA_p^T=A_p^TA_p=\tfrac{p+1}{4}I+\tfrac{p-3}{4}J.
\]
Indeed, for distinct \(x,y\) the sum of the quadratic characters
\(\sum_z\chi((z-x)(z-y))\) is \(-1\), by the bijection
\(z\mapsto(z-x)/(z-y)\) off \(y\). Removing \(x,y\) from the two
square-indicator factors gives \((p-3)/4\) common out-neighbors,
using \(\chi(-1)=-1\). Reversing all arrows gives the column formula.

On the \(v=qw\) ordered pairs put
\[
 B=A_w+I_w,\qquad
 D_0=A_q\otimes J_w+I_q\otimes B .
\]
These two summands have disjoint support. Each vertex has
\(k=w(q-1)/2+(w+1)/2=(v+1)/2\) ones in its row and in its column.
Put \(\mu=(w+1)/4\). The inner block has
\(BB^T=\mu(I_w+J_w)\) and degree \(2\mu\). Multiplying the blocks gives
the integer identity
\[
 D_0D_0^T =
 \mu I_v + \frac{v-1}{4}(I_q\otimes J_w)
       +\left(\frac{w(q-3)}4+2\mu\right)J_v.
 \tag{1}
\]
Here the middle coefficient is
\(w(q+1)/4-2\mu+\mu=(v-1)/4\). Since \(K\mid v-1\), it vanishes
modulo \(M\). On the diagonal of (1) the entry is \(k\), so the
surviving \(J\)-coefficient is \(k-\mu\bmod M\).
Also \(k\equiv1\pmod{2M}\) and \(\mu\equiv m\pmod M\).

Let \(P_p\) be the permutation matrix of \(x\mapsto-x\). Then
\(P_p A_p P_p=A_p^T\). With \(P=P_q\otimes P_w\) we have
\(P D_0 P=D_0^T\), hence \(D=D_0P\) is symmetric, with the same
degrees and row Gram as \(D_0\). In particular both Gram congruences
hold at the same modulus.

## Extension of a sign matrix

Let \(H\) be a normalized matrix of order \(h\equiv4m\bmod K\)
satisfying \(HH^T\equiv H^TH\equiv hI\pmod K\), and write \(C\)
for its core after the all-positive border row and column are removed.
Build the sign matrix of order \(h'=h-1+v\) given by
\[
            H'=\begin{pmatrix} C&J\\J&2D-J\end{pmatrix}.
\]
Two old rows have Gram congruence \(hI+(v-1)J\equiv h'I\pmod K\).
An old and a new row have dot product congruent to
\(-1+2k-v=0\). For two distinct new rows with intersection \(s\)
in the binary design the dot product is
\(h'-4(k-s)\equiv h'-4\mu\equiv0\pmod K\).
The corresponding column calculations use the same degrees and the
column Gram. Signs on rows and columns normalize the output for the
next step. A symmetric normalized input yields a symmetric output;
multiplying corresponding rows and columns by the same sign then
restores an all-positive border after choosing a positive pivot.
If a negative pivot is used, first negate the whole matrix.

For the seed take the Paley Hadamard matrix of order \(w+1\). It has
a symmetric representative: in the bordered Paley array, the core is
the skew character matrix plus or minus the identity, and multiplying
the core columns by \(P_w\) makes it symmetric; row and column signs
give the positive border. Explicitly, with \(S=A_w-A_w^T\) one can
take the all-positive border and core \((S-I)P_w\). Its rows and
columns sum to \(-1\) on the core and its core Gram is
\((w+1)I-J\), so the bordered sign matrix is Hadamard.

## Arithmetic of the strides

Fix a constant \(L>1\) for which the least prime in any reduced residue
class modulo \(d\) is \(O(d^L)\). Linnik's theorem supplies such an
\(L\); all estimates below use only this form. [Linnik, 1944](https://www.mathnet.ru/eng/sm6196)

First take \(w\) in the stated class modulo \(K\). Take \(q_1\) with
\[
                 wq_1\equiv1+K\pmod{2K}.
\]
Both primes are \(O(K^L)\). The first normalized stride
\(a=(wq_1-1)/K\) is odd, so \(v_2(wq_1-1)=v_2(K)\) exactly.
If \(a=1\), this stride already suffices. Otherwise \(w\) is a unit
modulo \(a\) and \(\gcd(K,a)=1\), so choose a prime \(q_2\) by
\[
       wq_2\equiv1\pmod K,\qquad wq_2\equiv2\pmod a.
\]
The Chinese remainder class modulo \(Ka\) is reduced, since \(a\)
is odd. For \(b=(wq_2-1)/K\) we have \(Kb\equiv1\pmod a\).
Consequently \(\gcd(a,b)=1\). Write the target order in the form
\(w+1+Kx\). For \(x\ge(a-1)(b-1)\) the two-generator Frobenius
bound writes \(x=ia+jb\) with \(i,j\ge0\). Applying the two extensions
gives a symmetric sign witness at that order.

The uniform bounds are \(a=O(K^{2L-1})\),
\(q_2=O(K^{2L^2})\), and \(b=O(K^{2L^2+L-1})\). Thus every
\(n=4m\) with
\(n\ge C K^{2L^2+3L-1}\) has such a witness for some absolute \(C\)
depending only on the chosen least-prime bound. Equivalently, one may
take a dyadic modulus \(K\gg n^{1/(2L^2+3L-1)}\) there.
The congruences alone do not bound the sizes of the nonzero integer
inner products.

## A modulus of size \(n^\theta\) for every \(\theta<5/29\)

A larger choice of strides improves the exponent. Fix \(s>12/5\) and
put \(X=K^s\). For \(Q=Kb\) with \(1\le b\le C\log K\) and every
reduced class modulo \(Q\), there are
\(\gg_s X/(\varphi(Q)\log X)\) primes in \((X/2,X]\), uniformly for
large dyadic \(K\) with \(C\) fixed.
Indeed the radical \(r=\prod_{p\mid Q}p\) is \(O_C(\log K)\), so
\(\sqrt r(\log r)^2=o(\log Q)\). The exceptional-zero criterion
following Corollary 3.1 of Thorner and Zaman therefore gives
\(\lambda=1\) and their exponent \(7/12\). Choose
\(0<\epsilon<5/12-1/s\). Then
\(X/(2\varphi(Q))\ge X^{7/12+\epsilon}\) for large \(K\).
Apply the uniform Corollary 3.1 with interval length \(X/2\):
its exponent denominator is \(o(\log X)\) since \(\log r=O(\log\log K)\);
its implied constant and \(c_9\) depend only on \(\epsilon\).
The weighted prime count is asymptotic to \(X/(2\varphi(Q))\).
[Thorner and Zaman, Corollary 3.1 and the exceptional-zero criterion](https://arxiv.org/pdf/2108.10878#page=6)

Take all primes \(w,q\le X\) in the classes \(4m-1,(4m-1)^{-1}\)
modulo \(K\), respectively, and form the set
\[
             T=\{(wq-1)/K\}.
\]
By unique factorization at most two ordered pairs give any product.
Thus
\[
       |T|\gg_s \frac{X^2}{K^2(\log X)^2},
       \qquad a:=\max T\le\frac{X^2}{K}.
\]
The gcd \(g\) of \(T\) is odd. Indeed for a fixed admissible \(w\)
there is a prime \(q\le X\) with \(wq\equiv1+K\pmod{2K}\).
Moreover \(w\) is coprime to \(Kg\), and every admissible \(q\)
lies in the single class \(w^{-1}\bmod Kg\). This class has at most
\(1+X/(Kg)\) representatives below \(X\). The lower bound on the
number of primes gives \(g\ll_s\log X\).
If \(g>1\), use the reduced Chinese remainder class
\[
        wq\equiv1\pmod K,\qquad wq\equiv2\pmod g.
\]
The same prime count applies with \(Q=Kg\), giving a prime
\(q\le X\) in this class. Its normalized stride already belongs to
\(T\) and is coprime to \(g\), a contradiction. Thus \(\gcd(T)=1\).

For completeness, reduce \(T\) in \(G=\mathbb Z/a\mathbb Z\), obtaining
a set \(U\) of size \(|T|\), containing zero and generating \(G\).
If \(jU\ne G\), its stabilizer \(H\) is proper and \(U+H\)
contains at least two cosets. Kneser's addition theorem implies
\[
       |jU|\ge j(|U+H|-|H|)+|H|\ge j|U|/2+|H|.
\]
Thus \(j=\lceil2a/|T|\rceil\) ensures \(jU=G\). Each residue
has an ordinary sum representative of at most \(ja\), using \(j\)
terms from \(T\). Adding copies of \(a\) then represents every
integer at least \(ja\). [Kneser's addition theorem, with proof by DeVos](https://arxiv.org/abs/1303.3539)

Starting with any admissible Paley seed, the order threshold is at most
\[
 X+1+Kja \ll_s KX^2(\log X)^2.
\]
For every \(\delta>0\) we may therefore take threshold
\(O_\delta(K^{29/5+\delta})\), choosing \(s\) sufficiently close
to \(12/5\). For every fixed \(0<\theta<5/29\), take the first
dyadic \(K\ge n^\theta\) and choose \(\delta\) with
\(\theta(29/5+\delta)<1\). All sufficiently large \(n=4m\)
satisfy the threshold. The resulting symmetric sign
matrix has both Gram matrices congruent to \(nI\bmod K\).

## Real Gram energy on the same modular witness

Let \(0<\theta<25/348\). For every \(\epsilon>0\) and sufficiently
large \(n=4m\), the construction admits a randomized
choice of the symmetric sign matrix \(Y\) and a dyadic
\(n^\theta\le K<2n^\theta\) such that
\[
 Y^2\equiv nI\pmod K,\qquad
 \mathbb E\|Y^2-nI\|_F^2
       \ll_{\theta,\epsilon} n^{31/12+(29/5)\theta+\epsilon}.
 \tag{2}
\]
The exponent is below three when \(\epsilon\) is small enough.
For example, at \(\theta=1/20\) its limiting value is \(431/150\).
Spending any additional fixed power \(n^\eta\) in the energy bound
gives failure probability \(O(n^{-\eta})\) by Markov's inequality.

To choose the seed, let \(z=n^{7/12+\theta+\xi}\), where \(\xi>0\)
is small. Equation (3.2) of Thorner and Zaman gives a prime
\(p\equiv n-1\pmod K\) in \((n-2z,n-z]\). Indeed the radical of
\(K\) is two. Their condition immediately preceding (3.2) excludes
an exceptional zero once the modulus exceeds a constant depending
only on this radical, so their factor \(\lambda\) is one.
The interval length divided by \(\varphi(K)\)
exceeds \((n-z)^{7/12+\xi/2}\) for large \(n\). In their error term
the denominator is \(o(\log n)\) at these parameters.
Use a symmetric Paley seed \(H\) of order \(h=p+1\). The missing
length \(d=n-h\) is divisible by \(K\) and is comparable to \(z\).
[Thorner and Zaman, §3.1, equation (3.2)](https://arxiv.org/pdf/2108.10878#page=7)

Use the preceding semigroup construction with \(s>12/5\) close to
\(12/5\). Its order increment threshold is
\(O_s(K^{2s+1}(\log K)^2)\).
Since \((29/5)\theta<7/12+\theta\) in the stated range, \(d\) is a
sum of strides \(v_i-1\), each with \(v_i\le V=K^{2s}\).
There are at most \(d/K<h\) nonzero strides; append zeros to obtain
a list of length \(h\). Randomly permute this list among the seed
indices. Write \(d_i=v_i-1\), so an unexpanded index has \(v_i=1\).

Replace each entry \(H_{ij}\) with \(i\ne j\) by its constant
\(v_i\)-by-\(v_j\) block. At index \(i\), use the diagonal block
\(H_{ii}S_i\), where \(S_i=2D_i-J\) for the symmetric design
assigned to that index, and \(S_i=(1)\) for an unexpanded site.
The row and column sums of \(S_i\) are exactly one. Every pattern of
assignments yields a symmetric sign matrix. For rows from distinct
sites \(i,j\) their dot product equals
\[
             W_{ij}=\sum_{k\ne i,j}d_k H_{ik}H_{jk}.
 \tag{3}
\]
In fact sites \(i,j\) contribute just the two original terms in
\(H_i\cdot H_j=0\). Every other original term is repeated \(v_k\)
times. This proves the congruence modulo \(K\) for these rows.
Distinct rows in one site \(i\) have dot product
\(n-v_i+(S_iS_i^T)_{ab}=n-4(k_i-s_{ab})\), where \(k_i\)
is the design degree and \(s_{ab}\) the intersection size. Its
divisibility by \(K\) follows from (1).

Set \(A=\sum_k d_k^2\le dV\). Conditional on the two assigned
values \(d_i,d_j\), the remaining \(N=h-2\) weights are a uniform
permutation. Write their mean as \(\mu'\). For distinct positions
the covariance is minus the population variance divided by \(N-1\),
since their sum is fixed. Thus the variance in (3) is at most
\(N/(N-1)\sum_{k\ne i,j}(d_k-\mu')^2\le2A\).
The remaining \(H_{ik}H_{jk}\) signs sum to at most two in absolute
value, by seed orthogonality. Consequently the absolute conditional
mean is at most \(2d/(h-2)\). Since \(h\) is comparable to \(n\)
and \(d=o(n)\), we have
\(\mathbb E[W_{ij}^2\mid d_i,d_j]\ll dV\).

Each such row-pair type has multiplicity \(v_i v_j\), fixed under
the conditioning. Summing the expectations contributes at most
\(O(n^2dV)\) to the energy, since \(\sum_i v_i=n\).
There are \(\sum_i v_i(v_i-1)=d+A\le 2dV\) ordered pairs of
distinct rows at the same site. Each contributes at most \(n^2\).
This proves the same bound on the full expected energy. Substituting
\(d=O(n^{7/12+\theta+\xi})\) and \(V=K^{2s}\), then taking
\(\xi\) small and \(s\) close enough to \(12/5\), gives (2).
Two rows created at the same site agree on all \(n-v_i\) outside
entries and therefore have dot product at least \(n-2v_i\).
Here \(V=o(n)\), so each expanded site supplies a pair with correlation
\((1-o(1))n\). Formula (2) bounds the aggregate contribution of those
pairs.

### Singular values and surviving seed directions

For every assignment of the strides the output is nonsingular over
the reals, including when \(K\mid n\). The zero-sum vectors supported
on an expanded site form an invariant subspace, since all its
off-site blocks are constant and its diagonal sign block has constant
line sums. Equation (1) gives the Gram of \(S_i=2D_i-J\) on this
subspace as
\[
       (w_i+1)I+(v_i-1)(I_{q_i}\otimes J_{w_i})\succeq (w_i+1)I.
\]
The sign \(H_{ii}\) in the diagonal block has no effect on the Gram.
On the orthogonal complement, take the unit indicators of the sites
as a basis. Writing \(D=\operatorname{diag}(\sqrt{v_i})\), the
matrix there is
\[
  D\bigl(H-\operatorname{diag}(H_{ii}d_i/v_i)\bigr)D .
\]
Each \(v_i\ge1\). The middle factor has smallest singular value at
least \(\sqrt h-1\), since every singular value of \(H\) is
\(\sqrt h\) and the diagonal correction has norm less than one.
Multiplication on either side by \(D\) preserves this lower bound.

More of the seed spectrum survives exactly. Let \(T=\{i:d_i>0\}\),
\(r=|T|\), and consider
\[
       W=\{x\in\mathbb R^h:x|_T=0,\ (Hx)|_T=0\}.
\]
These are at most \(2r\) homogeneous conditions. The space is
invariant under \(H\), because \(H^2=hI\). Embed \(W\) isometrically
in the new coordinates by retaining its singleton coordinates and
putting zeros throughout each expanded site; write this inclusion
as \(\iota\). For \(x\in W\), an output coordinate at site \(i\)
in \(Y\iota x\) equals \((Hx)_i\), since only singleton input
coordinates contribute. This value is zero throughout every expanded
site by the second defining condition. Hence
\(Y\iota x=\iota Hx\) and \(Y^2\iota x=h\iota x\).
Thus the full Gram retains eigenvalue \(h\) on at least \(h-2r\)
independent directions for every assignment, before averaging the
energy in (2).
