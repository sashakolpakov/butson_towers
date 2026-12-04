# How much guidance makes most row and column pairs orthogonal?

Fix \(4\mid n\), put \(v=n-1\), and let \(\Omega\) be the binary \(v\)-square
cores with every row and column sum \(n/2-1\). For \(G\in\Omega\), border
\(2G-J\) with a positive row and column to obtain \(H\). Write \(S(G)\)
for the total number of unordered nonorthogonal pairs on its two axes.
The probability \(p\) that a uniform pair on a uniform axis fails is
\(\mathbb E S/[n(n-1)]\). At every order, either \(S=0\) or \(S\ge n\).
[Proof of the pair gap](gram_pair_threshold.md)

Use Brownian noise of unit covariance on the space of zero-margin real
matrices. In the uniform reference diffusion the drift \(a_U\) is the
posterior mean of \(G-(n/2-1)J/v\). A guide adds an adapted drift \(u_t\).
Call \(\mathcal I=\mathbb E_u\int_0^T\|u_t\|_F^2\,dt\) its action. Decode the
field at time \(T\) by maximizing its inner product with a core in \(\Omega\).
For every sequence of orders and deterministic times \(T_n>0\),
\[
 p_n\longrightarrow 0\quad\Longrightarrow\quad
 \liminf_{n\to\infty}\mathcal I_n/n^2\ \ge\ 2\log 2.
\]
This holds for bounded adapted controls, and more generally when the
path relative entropy is bounded by \(\mathcal I/2\). The constant is
attainable at every sufficiently large multiple of four. A second result
below gives a single pair-count guide that approaches the best available
failure probability to within \(o(1/n)\) at all those orders.
[Observation process and exact-margin decoder](fixed_margin_diffusion.md)

## How many bits describe a square with a small failure rate?

Let \(H\) now have any distribution on labelled \(n\)-square sign matrices,
and let \(d\) be its mean fraction of failed row pairs. There is an absolute
constant \(C\) for which its entropy in nats satisfies
\[
 \operatorname{Ent}(H)\le
 C n^2\left(\frac1{\log(3n)}+\sqrt d\right).                       \tag{1}
\]
The counting input is Blackthorn's Theorem 2.2. For any \(1\le t\le n\)
and any fixed symmetric integer \(t\)-square \(D\) with
\(\max D_{ii}\le n\), the number of integer \(t\)-by-\(n\) matrices with row
Gram \(D\) is at most \(\exp(C_0 n^2/\log(3n))\). Sign matrices are among
these realizations. The bound is uniform in \(D,t\), including at singular
Grams. [Blackthorn, preprint and formal supplement](https://doi.org/10.5281/zenodo.24643017)

Randomly permute the rows independently of \(H\), and divide them into \(k\)
blocks with sizes differing by at most one. Given the permutation, the
blocks determine \(H\). Encode each block's Gram, then its realization.
The diagonal is \(n\). For each unordered pair of distinct positions within
a block, the indicator of a nonzero inner product has unconditional mean
\(d\). Recording the indicator and, on failure, its value costs at most
\(h(d)+d\log(n+1)\) nats of entropy, where \(h\) is binary entropy.
Conditioning on the permutation can only lower the summed entropy bound.
There are at most \(n^2/(2k)\) such positions in total since each row has
at most \(\lceil n/k\rceil-1\le n/k\) partners in its block. Subadditivity
gives
\[
 \frac{\operatorname{Ent}(H)}{n^2}\le
 \frac{C_0 k}{\log(3n)}+\frac{h(d)+d\log(n+1)}{2k}.
\]
Choose \(k=\max(1,\lceil\sqrt{(h(d)+d\log(n+1))\log(3n)}\rceil)\),
capped at \(n\). For \(d\ge1/n\) the numerator of the second term is
\(O(d\log(3n))\). For \(d<1/n\) it is \(O(\log(3n)/n)\).
These inequalities prove (1).

For \(e=o(n^2)\), apply (1) to the uniform distribution on all sign squares
with at most \(e\) failed row pairs. There are \(\exp(o(n^2))\) such
squares. Under the reference diffusion each such prescribed core has
decoder probability at most \(2^{-n^2+o(n^2)}\), uniformly in the core and
in \(T>0\). For \(T\to\infty\) this last estimate follows just by summing
Gaussian likelihoods by Hamming distance. For arbitrary \(T>0\) it follows
from the row and column potentials for the exact-margin decoder.
[Proofs of both decoder bounds](fixed_margin_diffusion.md#drift-required-to-make-most-pairs-orthogonal)

If \(p_n\to0\), the expected row failure fraction is at most \(2p_n\).
By Markov's inequality there is an \(e=o(n^2)\) for which the controlled
output belongs to the preceding set with probability tending to one.
Its reference probability is at most \(2^{-n^2+o(n^2)}\). Relative
entropy on this single event is at least \((\log2-o(1))n^2\), proving
the action bound.

At \(T=8\log v\) there is a simple matching guide. Take the fixed-margin
core \(G_*\) with \(p_*=O(n^{-2/3})\) available at every sufficiently
large order and use its centered value as a constant total drift. The
reference path law is the uniform mixture of all such constant-drift path
laws. Its density dominates the chosen component times \(1/|\Omega|\).
Girsanov's identity therefore gives \(\mathcal I\le 2\log|\Omega|\le
2v^2\log2\). The pair error from decoding is
\(O(1/(n\sqrt{\log n}))\). This attains the leading constant for vanishing
pair failure at every large admissible order. [All-order core](fixed_margin_pair_bound.md)
· [Finite-time pair estimate](fixed_margin_diffusion.md#how-much-observation-time-recovers-the-binary-core)

For arbitrary prescribed times \(T_n>0\), one can also attain the same
leading action by tilting the reference process toward the set of terminal
fields that decode to this core. The allowed magnitude of the drift may
grow when \(T_n\) shrinks.
[Arbitrary-time construction](fixed_margin_diffusion.md#attaining-the-sharp-action-bound-at-any-positive-observation-time)

## A guide defined without knowing the best core

Give each \(G\in\Omega\) prior weight \(e^{-\lambda S(G)}\), and use its
posterior mean as the total drift of the same observation diffusion. Let
\(S_0=\min_{G\in\Omega}S(G)\). There are absolute constants \(C_1,C_2\)
such that for all large \(4\mid n\), every integer \(u\ge1\), and
\(\lambda\ge C_1\log n+1\), the hidden core satisfies
\[
 \Pr_\lambda\{S\ge S_0+u\}
 \le \exp\!\left(\frac{C_2 n^2}{\log n}-(\lambda-C_1\log n)u\right).
                                                                    \tag{2}
\]
Indeed, if \(S=k\) the row Gram has at most \(k\) nonzero off-diagonal
positions above the diagonal. There are at most \((C n^3)^k\) choices for
their locations and values when \(k\ge1\), by listing at most \(k\) position
and value pairs with blank padding. For \(k=0\) there is one Gram. Apply
the fixed-Gram bound to each choice. The partition sum is at least
\(e^{-\lambda S_0}\). Summing the resulting geometric tail leaves an extra
\(C_1S_0\log n+O(1)\) in its log bound. The all-order core above gives
\(S_0=O(n^{4/3})\), so this cost is absorbed in \(C_2n^2/\log n\).

In particular, with \(\lambda/(n/\log n)\to\infty\), summing (2) beyond
\(\lceil C_2 n^2/((\lambda-C_1\log n)\log n)\rceil\) gives
\(\mathbb E_\lambda(S-S_0)=o(n)\). At \(T=8\log(n-1)\) the same decoder
changes the mixed pair probability by \(O(1/(n\sqrt{\log n}))\), uniformly
in the prior. Consequently, at every sufficiently large admissible order,
\[
 0\ \le\ (n-1)p_{\rm decoded}-S_0/n\ \longrightarrow\ 0 .         \tag{3}
\]
For the lower bound, each decoded core has the required margins.

There is also an unconditional finite-time statement about attaining
the minimum exactly. Take \(\lambda=A n^2/\log n\) with sufficiently
large absolute \(A\). Equation (2) at \(u=1\) bounds the probability
of a nonminimal hidden core by \(\exp(-c n^2/\log n)\). At
\(T=12\log(n-1)\) the maximum-weight decoder recovers that core except
with probability \(O(1/(n^2\sqrt{\log n}))\). Thus the same model
outputs a global minimizer with probability tending to one along
*all* sufficiently large multiples of four, even when the value of the
minimum is unknown.

At orders admitting a Hadamard matrix, \(S_0=0\), and every other energy
is at least \(n\). Taking \(u=n\) in (2) shows that already
\(\lambda=A n/\log n\), for sufficiently large absolute \(A\), gives
hidden failure probability \(\exp(-\Omega(n^2/\log n))\) or less.
Finite-time decoding then gives an exact matrix with probability tending
to one. At an order with \(S_0>0\), the gap gives \(S_0/n\ge1\).
Thus (3) localizes the outstanding existence question to the minimum
itself. Neither the entropy estimate nor the concentration estimate
places that minimum below \(n\) at an arbitrary prescribed order.

## Exact sampling without evaluating the posterior drift

Take \(q=e^{-\lambda}=2^{-L}\), where \(L\) is a positive integer and
\(L\le n^A\) for a fixed \(A\). Put \(b=\lceil\log_2(2n)\rceil\).
Whenever \(L\ge b^2\), the full hidden-core law with weights \(q^S\)
can be sampled exactly in expected \(\exp(O(n^2/\log n))\) bit operations
and polynomial working space. Both inverse-temperature scales
\(n/\log n\) and \(n^2/\log n\) above satisfy this assumption for
large \(n\) after rounding \(\lambda/\log 2\) upwards to an integer.

Write \(R\) for the number of failed unordered row pairs in the bordered
square and take \(e=\lceil4n^2/b^2\rceil\). Visit labelled sign rows
in depth-first order, enforcing the positive border and pruning each
prefix as soon as its row failure count exceeds \(e\). At full length
check both margins and compute \(S\). For a prefix of \(t\) rows the
diagonal Gram entries are all \(n\), and listing at most \(e\) nonzero
off-diagonal positions and their values takes at most \((Cn^3)^e\)
choices. Theorem 2.2 bounds the number of realizations for each such
Gram by \(\exp(C_0 n^2/\log(3n))\), uniformly in \(1\le t\le n\).
Trying all \(2^n\) next rows per surviving prefix preserves the stated
time bound since \(e\log n=O(n^2/\log n)\). This traversal computes
the mass \(Z_{\rm low}=\sum_{G\in\Omega,\,R(G)\le e}q^{S(G)}\).
Keeping the least \(S\) seen also returns a global minimizer
deterministically, since every minimizer has
\(R\le S_0=O(n^{4/3})<e\) at every sufficiently large admissible order.

Use two proposal branches with masses \(Z_{\rm low}\) and
\(2^{v^2}q^{e+1}\). In the first branch draw an enumerated core
proportionally to its weight, using a second traversal, and accept it.
In the second draw \(v^2\) fair bits. Reject unless the margins agree
and \(R>e\), then accept with probability \(q^{S-e-1}\). Restart after
a rejection. Every regular core contributes exactly \(q^S\) to the
accepted mass, from precisely one branch. The first branch always
accepts and \(Z_{\rm low}\ge q^{S_0}\), so the expected number of
proposals is at most
\[
 1+2^{v^2-L(e+1-S_0)}=1+o(1).
\]
Here \(S_0=o(e)\) and \(Le\ge4n^2\). All proposal weights share the
dyadic denominator \(2^{L n(n-1)}\) for large \(n\). The integer
totals therefore use \(O((L+1)n^2)\) bits. Uniform integer draws
below a given total use fair bits and rejection with fewer than two
trials on average. The traversal stores just the current rows, their
partial counts and these integer totals.

Once the hidden core has been drawn, the observation process
\(\Theta_t=t(G-(n/2-1)J/v)+W_t\), with independent Brownian motion
on the zero-margin space, has the guided diffusion law. The bit bound
above covers the discrete core draw. Numerical simulation of Brownian
observations or evaluation of the posterior drift would require
separate precision and cost estimates.
