# How often does a framed neighbor have a unit vector?

Fix \(n=4m\) with \(m\) odd and put \(s=n/2\). For an auxiliary odd
prime \(p\nmid n\), choose uniformly among the odd integer matrices
\(M\) satisfying \(MM^{\mathsf T}=np^2I_n\) and
\(\operatorname{rank}(M\bmod p)=1\). Such matrices exist for all
sufficiently large \(p\) at fixed \(n\). The rows of \(M/p\) form an
ordered characteristic frame in a unique \(p\)-neighbor \(L\) of
\(\mathbb Z^n\). Write \(B\) for the number of antipodal pairs of unit
vectors in \(L\). They give mutually orthogonal ordinary sign rows by
pairing with the frame. Indeed, each pairing with a unit is odd and
the sum of its \(n\) squared pairings is \(n\). In particular \(B=n\)
exactly when \(L\) is standard. [Rank-one neighbor correspondence](theta_neighbor_coefficient.md)

Take \(p\to\infty\) first, at fixed \(n\). In the resulting law both
moments have exact finite formulas. For \(q^a\Vert m\), let
\(T_j(q^a)\) count **all** self-dual submodules of a split quadratic
module of rank \(2j\) over \(\mathbb Z/q^a\), with \(T_0=1\). Then

\[
 \mu=\mathbb E B
   =2^{n-2}\prod_{q^a\Vert m}\frac{T_{s-1}(q^a)}{T_s(q^a)},\qquad
 \mathbb E[B(B-1)]
   =2^{n-3}\binom n{n/2}
       \prod_{q^a\Vert m}\frac{T_{s-2}(q^a)}{T_s(q^a)} .
 \tag{1}
\]

The empty products give \(B=4\) at \(m=1\). At a prime \(m\) the
first formula becomes \(2^{n-2}/(m^{s-1}+1)\).

## From the frame to a self-dual code

Let \(r(L)\) count ordered orthogonal frames of characteristic vectors
of squared norm \(n\), with the signs of the vectors retained.
Chenevier's neighbor theorem and the rank-one correspondence give each
class in the genus of \(\mathbb Z^n\) limiting weight proportional to
\(r(L)/|O(L)|\). The group \(O(L)\) acts freely on the ordered frames
because a frame spans the ambient space. We can therefore count
isometry classes of pairs consisting of a lattice and a marked frame,
giving each pair weight one. [Chenevier, Theorem A](https://arxiv.org/pdf/2104.06846#page=4)
· [Application to this genus](theta_neighbor_coefficient.md)

Rotate the marked frame onto \(2\sqrt m\,e_i\) in its prescribed order,
and put \(K=\sqrt m\,L\) in these coordinates. For \(z\in K\), the
characteristic condition says that all \(2z_i\) are integers congruent
to \(\|z\|^2/m\bmod 2\). The integral \(z\)'s thus have even
coordinate sum. They lie in \(D=\{z\in\mathbb Z^n:\sum z_i\in2\mathbb Z\}\).
All half-integral \(z\)'s belong to the same coset of \(D\), since
their differences are integral elements of \(K\). At least one occurs
because \(L\) is odd. There are two possible ambient lattices

\[
 \Delta_+=D\cup(\tfrac12\mathbf1+D),\qquad
 \Delta_-=D\cup(\tfrac12\mathbf1+e_1+D).
\]

Both are integral and unimodular, and reversal of one coordinate
interchanges them. For the unique choice \(\Delta\) containing \(K\),
duality gives \(m\Delta\subset K\subset\Delta\), since
\(K^*=K/m\). Hence \(K/m\Delta\) is self-dual in \(\Delta/m\Delta\).

Conversely, take the preimage \(K\) of any self-dual submodule.
Then \(K^*=K/m\), and \(L=K/\sqrt m\) is integral and unimodular.
It is odd because \(K\) contains \(m\) times a half-integral vector
of \(\Delta\) of squared norm \(m\). For each \(z\in K\),
\(\|z\|^2/m\) has the parity of \(\|z\|^2\), even on \(D\) and odd
on the other coset. Thus the fixed vectors \(2\sqrt m\,e_i\) are
characteristic and belong to \(L\) because \(2me_i\in m\Delta\).
Every positive definite odd unimodular lattice of this rank belongs
to the genus of \(\mathbb Z^n\). [Chenevier, §6.2](https://arxiv.org/pdf/2410.18788#page=32)

The marked coordinates allow no further identifications. The Chinese
remainder theorem therefore gives
\[
             \sum_{[L]}\frac{r(L)}{|O(L)|}
                 =2\prod_{q^a\Vert m}T_s(q^a).
\]
The factor two counts the two half-integral cosets. Both give the same
law of \(B\). Within either choice, the local submodules are uniform
and independent. At every odd \(q\mid m\) the form is split since it
has determinant one and \(s\) is even. [Local splitting and the prime-level count](orthogonal_lattice_sampling.md)

## Counting units and pairs of units

A unit corresponds to \(z\in K\) of squared norm \(m\). Such a vector
is half-integral, and every coordinate must have magnitude \(1/2\).
Each \(\Delta\) has \(2^{n-2}\) antipodal pairs of these half-sign
vectors. Each pair is primitive and isotropic modulo \(q^a\) for
every \(q^a\Vert m\). A self-dual submodule containing a fixed
primitive isotropic vector \(x\) corresponds to a self-dual submodule
in \(x^\perp/\langle x\rangle\). Choosing an isotropic dual to \(x\)
splits off a hyperbolic plane, so the quotient is split of rank two
less. This proves the first moment.

Distinct antipodal pairs occurring together must be orthogonal, since
their inner product in \(\Delta\) is divisible by \(m\) and has
magnitude less than \(m\). A given half-sign pair has
\(\binom n{n/2}/2\) orthogonal partners in its coset. Flipping \(n/2\)
coordinates preserves that coset because \(n/2\) is even. For an
orthogonal pair, the coordinatewise ratios take both signs. The two
vectors are therefore independent modulo every odd \(q\mid m\).
Their span splits off with two hyperbolic duals, so there are
\(T_{s-2}(q^a)\) local codes containing both. Counting ordered pairs
gives the second formula in (1).

For a finite check at a repeated prime, in split rank four over
\(\mathbb Z/9\) there are 41 self-dual submodules. Three contain a
fixed primitive isotropic vector and one contains a fixed isotropic
plane spanned by two independent basis vectors. These counts follow
by enumerating column Hermite forms of determinant \(81\) with diagonal
entries dividing nine and testing whether all column pairings vanish
modulo nine.

## What the moments imply

In split rank \(2j\) there are
\((q^j-1)(q^{j-1}+1)q^{(a-1)(2j-1)}\) primitive isotropic vectors.
At level \(q\) this follows by counting pairs \(u,v\) with \(u\cdot v=0\)
and excluding zero. Each primitive solution has \(q^{2j-1}\) lifts at
each successive level. The orthogonal group is transitive on them by
hyperbolic basis extension. Every self-dual submodule has size \(q^{aj}\).
Dividing this size by the primitive-vector count bounds the probability
that a given primitive isotropic vector belongs to the submodule by
\(q^{-a(j-1)}\), including when the submodule is nonfree. Applying this
bound at ranks \(2s\) and \(2s-2\) gives

\[
 \mu\le \frac{2^{n-2}}{m^{s-1}},\qquad
 \frac{\mathbb E[B(B-1)]}{\mu}
       \le\eta_n=\frac{\binom n{n/2}}{2m^{s-2}}.
\]

Cauchy–Schwarz and \(B\ge\mathbf1_{B>0}\) give
\(\mu/(1+\eta_n)\le\Pr(B>0)\le\mu\). Also
\(\Pr(B\ge2)\le\mu\eta_n/2\) and
\(\Pr(B=n)\le\mu\eta_n/[n(n-1)]\).
As odd \(m\to\infty\), both \(\mu\) and \(\eta_n\) tend to zero.
Conditional on finding a unit, the probability of finding exactly
one antipodal pair tends to one. These estimates concern the limiting
framed measure at each order. Whether the standard lattice occurs in
its support at every order remains the Hadamard existence question.
