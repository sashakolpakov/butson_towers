# Prime-square multipliers from cyclotomic difference families

For odd \(b\), let \(\tau(b)\) be the least nonnegative integer \(t\)
for which there is a real Hadamard matrix of order \(2^t b\).
Let \(q\equiv3\pmod4\) be a prime power. Write \(s=v_2(q+1)\),
\(e=2^s\), and \(d=2^{e-2}\). For every positive odd \(b\) we have
\[
             \tau(q^2 b)\le \max\{e-2,\ s+\tau(b)\}.                \tag{1}
\]
In particular there is a Hadamard matrix of order \(dq^2\). When
\(e\ge8\) there is also a full orthogonal design
\[
       OD(dq^2;dq^2/4,dq^2/4,dq^2/4,dq^2/4).
\]
Every prime power \(q\equiv7\pmod{16}\) therefore gives a real Hadamard
matrix of order \(64q^2z\) for every Williamson-type width \(z\). The two
parameters are independent. Examples include \(z=u^4,9u^4\) for odd
\(u\), and \(z=r^2,2r^2+1\) for prime powers \(r\equiv1\pmod4\).
[Williamson substitution and donors](fourth_power_orders.md)

The arithmetic input is the difference family of Leung, Ma and
Schmidt, Corollary 5. Their Theorem 20 has a separate Jacobi-sum
condition and gives a regular matrix at order \(4q^2\) for certain
primes \(q\equiv7\pmod{16}\). Here the extra power of two lets us use
every block of Corollary 5. At \(q\equiv3\pmod8\) we recover the
classical order \(4q^2\). Priority for individual orders obtained from
(1) is unassessed. [Leung, Ma and Schmidt, Lemma 4, Corollaries 5–6
and Theorem 20](https://personal.ntu.edu.sg/bernhard/Publications/pub/NewHadamard.pdf)

## A choice of the cyclotomic blocks

Put \(G=(\mathbb F_{q^2},+)\), choose a primitive field element \(g\),
and write \(C_{t,j}=g^j\langle g^t\rangle\) for a multiplicative
cyclotomic class. The set \(L_j=C_{q+1,j}\) is a line with its
origin deleted. Put \(l=(q+1)/e\), which is odd, and choose the
parameter \(\alpha=1\) and the singleton \(A=\{0\}\) in Lemma 4.
For all \(e\) blocks use the same set \(B\), taking the first
\(\beta=(q-l)/2\) indices from \(0\le j\le q\) with \(e\nmid j\).
There are \(q+1-l=2\beta+1\) such indices. Define
\[
     H=C_{2e,0},\qquad M=\bigcup_{j\in B}L_j,\qquad
     D_r=g^r(H\cup M),\qquad 0\le r<e .
\]
The rotation is field multiplication. The correlations below use
field addition. The functions \(f_r=1-2\mathbf1_{D_r}\) satisfy
\[
            \sum_{r=0}^{e-1} f_r*f_r^*= e q^2\delta_0,            \tag{2}
\]
where \(f^*(x)=f(-x)\) and \(*\) denotes additive convolution.

Here is a direct check of (2) for this choice. In the integral group
ring write subsets for their indicator sums and \(1\) for \(\delta_0\).
Since \(v_2(q^2-1)=s+1\), the sets \(H,-H\) partition \(C_{e,0}\).
Together they form the \(l\) deleted lines with index divisible by
\(e\). For complete lines \(S_j=L_j+1\) one has \(S_iS_j=G\) for
distinct lines, by unique decomposition along the two directions,
and \(S_j^2=qS_j\). Expanding with \(M=\sum_{j\in B}S_j-\beta\)
and using \(q-2\beta-l=0\) gives
\[
 (H+M)(H^*+M)=HH^*-\beta(H+H^*)+\beta^2 1+
                       \beta(l+\beta-1)G .
\]
The right side is invariant under multiplication by \(g^e\).
Indeed \(HH^*\) is invariant under both \(g^{2e}\) and negation,
which together generate \(\langle g^e\rangle\). Summing the \(e\)
rotations therefore gives a constant away from zero. All the
\(D_r\) have size \((q^2-1)/(2e)+\beta(q-1)=q(q-1)/2\). Hence
each sign sum is \(q\). The sum of all coefficients on the left of
(2) is \(eq^2\), already its value at zero. The constant at the
remaining points must vanish.

## Reducing the width of the array

Let \(Z_i\) be the \(q^2\)-square sign matrix with entry
\(f_{i-1}(y-x)\) at \((x,y)\), for \(1\le i\le e\). These matrices and
their transposes commute. Equation (2) gives
\(\sum_i Z_iZ_i^{\mathsf T}=eq^2 I\). The permutation \(R\) on \(G\)
given by negation satisfies \(RZ_iR=Z_i^{\mathsf T}\).

In commuting symbols \(z_i\) and their formal conjugates, start with
\(D_1=[z_1]\) and put
\[
 D_{i+1}=\begin{pmatrix}D_i&z_{i+1}I\\
               -\bar z_{i+1}I&D_i^*\end{pmatrix},
\]
where the star also transposes the array. Multiplication gives both
Grams equal to \((\sum_{j\le i+1} z_j\bar z_j)I\). Substitute
\(Z_i,Z_i^{\mathsf T}\) for the two symbols. Before reduction there
are \(2^{e-1}\) block indices, indexed by \(x\in\mathbb F_2^{e-1}\)
with the newest bit last. At offset zero the entry is \(z_1\),
conjugated when \(\sum_jx_j\) is odd. At offset the \(j\)-th unit
vector the entry is
\[
        (-1)^{x_j+\cdots+x_{e-1}} z_{j+1},
        \qquad\text{conjugated when }x_j=1 .
\]
There are no other entries. These formulas follow by induction.
In the lower diagonal block the transpose shifts the old row by
the offset of the entry. For unit offset \(j\) this toggles \(x_j\),
canceling the extra conjugation and reversing the old sign.

Let \(u=(1,\ldots,1)\) and \(\sigma(x)=x_1+x_3+\cdots+x_{e-1}\)
in \(\mathbb F_2\). The signed permutation \(S\) sends basis vector
\(v_x\) to \((-1)^{\sigma(x)}v_{x+u}\). It squares to the identity since
\(\sigma(u)=e/2\equiv0\pmod2\). Translation by \(u\) conjugates every
symbol, since \(e-1\) is odd. At unit offset \(j\) it also changes
the sign by \((-1)^{e-j}=(-1)^j\), just the change of
\((-1)^{\sigma(x)}\) across that offset. Thus the substituted array
commutes with the orthogonal involution \(S\otimes R\).

Restrict to the \(+1\) eigenspace. For one representative \(x\) per
pair, embed a vector \(h\) on \(G\) by putting \(h/\sqrt2\) on sheet
\(x\) and \((-1)^{\sigma(x)}Rh/\sqrt2\) on sheet \(x+u\).
This gives an orthonormal identification with \(d\) copies of
\(\mathbb R^G\). Both Grams of the restricted array \(V\) are
\(eq^2 I\) since the eigenspace reduces the original array.
Offsets zero and the \(e-1\) units remain distinct modulo \(u\):
their pairwise differences have weight at most two, whereas
\(u\) has weight \(e-1\ge3\). Thus a representative row sees at most
one block from each paired input. The two normalization factors
cancel when its output is read off that representative. Every
nonzero block is one signed \(Z_i\) or \(Z_i^{\mathsf T}\), possibly
followed by \(R\), so it still consists entirely of signs.

## Filling the colour classes

Map the \(e-1\) unit offsets bijectively to the nonzero vectors of
\(\mathbb F_2^s\) and extend linearly. Their sum is zero, as each
coordinate is one precisely \(2^{s-1}\) times, and \(s\ge2\).
This gives a colour map on the quotient by \(u\). Each colour class
has \(d/e\) block indices. Each row sees one nonzero block in every
colour, and the same holds for columns.

Take any dyadic \(d'=2^w\ge d\) and pad \(V\) by direct sums to
\(d'\) block indices, with the same colour labels. Tensor each
physical entry with \(I_b\). Within each colour, group the \(d'/e\)
block indices and their \(b\) additional coordinates; keep each
field coordinate fixed. Multiply on the right, separately at
each colour and field coordinate, by a Hadamard matrix of order
\(d'b/e\). In those columns the old row has one sign, so the new
row is full. Its matrix has Gram
\((eq^2)(d'b/e)I=d'bq^2 I\). Such a filling matrix exists when
\(w\ge s+\tau(b)\), proving (1).

For \(e\ge8\) the quotient \(d/e\) is divisible by four. At
\(d'=d,b=1\), use instead a Sylvester matrix of order \(d/(4e)\)
tensored with the four-by-four quaternion orthogonal design on
\(x_1,\ldots,x_4\). Each new entry is a single signed variable and
the column Gram is \((dq^2/4)\sum_i x_i^2 I\). This proves the
full orthogonal-design assertion. Substituting any four amicable
sign blocks whose row Grams sum to \(4zI\) gives order \(dq^2 z\).

The [exact tests](../tests/test_cyclotomic_prime_square_multipliers.py)
build the field signs and the array from its defining recursion. They
check the correlations, the involution, the reduced supports and the
integer Gram identities, including the four-variable filling at
\(q=7,d=64\).

## How often does a fixed multiplier suffice?

Fix \(s\ge2\). For every odd prime \(p\) outside the single class
\(-1\bmod 2^{s+1}\), and for **every** \(j\ge1\), there is a real
Hadamard matrix of order
\[
                          2^{\,2^s-2}p^{2j}.                       \tag{3}
\]
The sufficient classes have relative density \(1-2^{-s}\) among the
primes in each interval \((X,cX]\) with fixed \(c>1\) as \(X\to\infty\).
For instance \(s=3\) gives order \(64p^{2j}\) on seven of the eight
odd residue classes modulo 16.

To prove (3), put \(q=p^j\). If \(q\equiv1\bmod4\), the classical
prime-power square construction gives \(H(4q^2)\). Otherwise \(j\) is
odd and \(p\equiv3\bmod4\). The quotient \((p^j+1)/(p+1)\) is odd,
so \(v_2(q+1)=v_2(p+1)\le s\). Apply (1) with \(b=1\), then double
as needed. The density follows from the prime number theorem in the
\(2^s\) reduced residue classes modulo \(2^{s+1}\). This counts the
classes covered by the proof. Individual primes in the remaining class
can also give the required matrix.
[Prime-power squares](fourth_power_orders.md#a-square-in-place-of-a-fourth-power) ·
[Prime number theorem in fixed progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)

Consequently, for **any** integer-valued function \(E(p)\to\infty\),
the proportion of primes in \((X,cX]\) for which \(H(2^{E(p)}p^{2j})\)
exists for every \(j\ge1\) tends to one. Indeed, for fixed \(s\),
eventually \(E(p)\ge2^s-2\), so the upper limiting fraction that can
fail is at most \(2^{-s}\). Now let \(s\) tend to infinity. The
probability here is over the choice of the prime. Each order counted
has an exact matrix construction.

There is also a uniform finite-range estimate. Put
\(T(p)=\sup_{j\ge1}\tau(p^{2j})\). For fixed \(c>1\), sufficiently
large \(X\) and every real \(L\ge2\),
\[
 \frac{\#\{X<p\le cX:\ p\ {\rm prime},\ T(p)>L\}}
      {\pi(cX)-\pi(X)} \ \ll_c\ L^{-1}.                           \tag{4}
\]
First take \(L\le\sqrt X\) and \(s=\lfloor\log_2(L+2)\rfloor\).
By (3) every exception has \(p\equiv-1\bmod Q\) with \(Q=2^{s+1}\).
Here \(\varphi(Q)=2^s>(L+2)/2\) and \(Q\le2(L+2)\). Brun–Titchmarsh
bounds even the count up to \(cX\) by
\(O_c(X/(\varphi(Q)\log(cX/Q)))=O_c(X/(L\log X))\).
The denominator in (4) is asymptotic to \((c-1)X/\log X\).
For the remaining range, write \(p^{2j}\) as a fourth power for even
\(j\), and as \(p^2\) times a fourth power for odd \(j\).
The packet bound for the cores \(1,p^2\) gives
\(T(p)\le C3^{\log^* X}<\sqrt X\) throughout the interval, once \(X\)
is sufficiently large (with \(c\) fixed). Thus (4) holds also there.
Integrating the tail gives bounded prime averages of \(T(p)^\alpha\)
for every fixed \(0<\alpha<1\). Integrating (4) only up to the packet
bound gives an average of \(T(p)\) of order at most \(1+\log^* X\).
[Brun–Titchmarsh, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15) ·
[Fourth-power bound](packet_order_multipliers.md)

The same argument allows arbitrary odd cofactors. For a prime in the
sufficient classes, uniformly in \(j\ge1\) and odd \(b\), we have
\[
                 \tau(bp^{2j})\le\max\{2^s-2,\ s+\tau(b)\}.
\]
For \(q\equiv3\bmod4\) this is (1). For \(q\equiv1\bmod4\) tensor
\(H(4q^2)\) with \(H(2^{\tau(b)}b)\) and use \(s\ge2\).
In particular fix an odd \(a\), let \(2^{f(a)}\) be the least width of
a packet of exact length \(a\), and put \(E_a=\max\{3,f(a)\}\).
The packet construction gives \(H(2^{E_a}au^4)\) for every odd \(u\).
Choose \(r\ge1\) primes \(p_1,\dots,p_r\) in the sufficient classes.
Repeated application gives
\[
 \tau\!\left(a u^4\prod_{i=1}^r p_i^{2j_i}\right)
 \le \max\{E_a+rs,\ 2^s-2+(r-1)s\}
 \qquad(u\ {\rm odd},\ j_i\ge1).
\]
The bound is independent of the primes' sizes, their multiplicities
and \(u\). For \(r\) independent prime choices in \((X,cX]\), the
proportion satisfying the residue conditions tends to
\((1-2^{-s})^r\). As above, an arbitrarily slowly growing dyadic
exponent therefore suffices with probability tending to one for any
fixed \(a,r\). The odd index in this statement has prescribed
factorization shape. Existence at \(4m\) for all sufficiently large
\(m\) remains open.
[Packet exponent and fourth-power substitution](packet_order_multipliers.md)
