# A binary theta kernel for ordinary Hadamard matrices

Fix \(n=4m\ge12\) with \(m\) odd. We give functions on the affine
line over \(\mathbb F_{2^{n^2-4}}\) whose sign matrices run through
exactly the dephased order-\(n\) arrays with off-diagonal row Gram
entries divisible by eight. Every ordinary Hadamard matrix of order
\(n\) occurs after dephasing. The functions have a polynomial-size
arithmetic circuit. Proving that some evaluation has all row inner
products zero is the remaining existence problem.

These orders suffice for the asymptotic question. Write any admissible
order as \(2^e4m\) with \(m\) odd. A matrix at \(4m\) gives one at
\(2^e4m\) by tensoring with the order-two Hadamard matrix \(e\) times.
If existence at \(4m\) were established for all sufficiently large odd
\(m\), only finitely many odd parts would remain. For each fixed odd
part the [dyadic construction](symmetric_hadamard_orders.md) supplies
all sufficiently large powers of two times that part.

At every sufficiently large \(n=4m\) with \(m\) odd, the existing
construction already supplies an evaluation with squared Frobenius
Gram error at most \(n^{2+o(1)}\) and peak correlation \(n^{o(1)}\).
We can start at this matrix and retain the same range of possible
endpoints. [Near-orthogonal starting matrices](modular_transversal.md)

Alpöge's proposed argument uses successive theta lifts to play the role
of multiplicity in a function-field proof. Here the two operations
are a finite quadratic character sum and an integral lattice-coset theta
series. They act on test functions. An automorphic intertwining relation
between global fields would require a separate theorem.
[Alpöge's account, p. 1](https://alpo.ge/remark.pdf)

At level eight the binary Fourier operator is the restriction, up to
two explicit quadratic phases, of the Fourier operator in the integer
theta series itself. Its action on the ordinary Hadamard coefficient
can be calculated exactly. [Lattice inversion and coefficient formula](theta_weil_kernel.md)

Each dephased output also prescribes all mod-four residues of an exact
rational frame at the same order. One can compute such a frame from
its source label at any fixed odd denominator prime. A separate
neighbor argument gives a full frame with just one denominator line
for every output at all sufficiently large primes. [Constructive lift](theta_residue_lift.md) ·
[Counting by source residue](theta_neighbor_coefficient.md#a-single-denominator-line-with-all-sign-residues-prescribed)

## What the normalization buys

Let \(G\) be normal in a finite group \(\Gamma\). Suppose integral
virtual characters \(\chi_1,\ldots,\chi_a\) of \(\Gamma\) take values
in \(\{\pm1\}\) on a coset \(hG\). The joint sign exponents of these
characters, sampled uniformly on that coset, are uniform on an affine
binary subspace. Indeed, every product of the characters is an integral
virtual character. Its average on \(hG\) is the trace of \(h\) on the
virtual space of \(G\)-invariants, by the averaging projection and
normality. This trace is an algebraic integer because \(h\) has finite
order. As an average of signs it is rational in \([-1,1]\), hence zero
or \(\pm1\). The masks with absolute moment one are precisely those
whose character is constant on the support. They form a subspace
\(W\). For any support point \(x_0\), these moments are
\((-1)^{u\cdot x_0}\) on \(W\), so Fourier inversion gives the uniform
law on \(x_0+W^\perp\). The uniform coset measure is part of this
claim.

For \(a,b\in\mathbb F_2^s\) use the normalized signed sum
\[
 2^{-s}\sum_{u,v\in\mathbb F_2^s}
       (-1)^{u\cdot v+u\cdot a+v\cdot b}=(-1)^{a\cdot b}.
\]
Summing over \(u\) forces \(v=a\). At \(s=1\) the output exponent is
the Boolean AND of its inputs. Multiplication of signs adds their
exponents. These operations implement binary arithmetic circuits.
For example, two independent uniform bits and their AND have a joint
distribution on four points which do not form an affine plane. The
third sign has mean \(1/2\).

Given signs \(S_{ij}(P)\) at a source point \(P\), use the cosets
\(X_{ij}\equiv S_{ij}(P)\bmod4\) in the integral theta series. At
Fourier index \(nI\) each integer row has squared norm \(n\), so all
its \(n\) odd entries have absolute value one. Reduction modulo four
then gives \(X=S(P)\). Summing over \(P\), the coefficient counts
successful source points with their multiplicities.
[Integral theta coefficient](function_field_theta_kernel.md)

## The binary orthogonal group

Set \(V=\mathbf1^\perp/\langle\mathbf1\rangle\) over \(\mathbb F_2\),
with \(d=\dim V=n-2\). Write \(Q([x])=\mathrm{wt}(x)/2\bmod 2\).
Complementation preserves \(Q\), since \(4\mid n\). Its polar form
\(B([x],[y])=x\cdot y\) is nondegenerate because the radical on the
even words consists of the constants. Put \(v_i=[e_i+e_n]\) for
\(i<n\) and \(v_n=0\). To \(g\in O(V,Q)\) associate
\[
           S(g)_{ij}=(-1)^{B(gv_i,v_j)}.
\]
Its last row and column are positive. The row exponents are the
representatives of \(gv_i\) with last coordinate zero. Every pair
difference \(g[e_i+e_j]\), \(i\ne j\), has \(Q=1\), hence weight
\(2\bmod4\). The corresponding real inner product is divisible by
eight. Transposing sends \(g\) to \(g^{-1}\), giving the same
congruence for the columns.

Conversely, dephase a square sign array by changing row and column
signs until the last row and column are positive. Such changes preserve
the row Gram congruence. If all off-diagonal row inner products are
divisible by eight, each nonbase row exponent \(b_i\) and each
\(b_i+b_j\) for distinct nonbase rows have weight \(2\bmod4\).
Thus \(Q(b_i)=1\) and \(B(b_i,b_j)=1\) for \(i\ne j\).
The \(n-1\) classes have Gram matrix \(I+J\) of rank \(n-2\).
They span \(V\) and their sole dependence is the sum of all of them,
as for the \(v_i\). Hence \(v_i\mapsto b_i\) defines a unique linear
map preserving \(B\), and it preserves \(Q\) by polarization. This
proves the bijection using only the row congruence. The ordinary
target adds the requirement that every pair difference have weight
exactly \(n/2\).

## Six-column moves and a finite-field source

For \(Q(v)=1\) the orthogonal reflection sends \(x\) to
\(x+B(x,v)v\). If \(v\) is represented by a six-set \(A\), this
has a simple action on signs. In each row, multiply every entry in
the six columns by the product of the six old entries. Thus each
selected column is replaced, entrywise, by the product of the other
five old columns. Dephase again if the last column was selected.

Six-set reflections generate the group. Two six-sets meeting in five
places give a two-set reflection by conjugation, since
\(T_aT_bT_a=T_{T_a b}\). For any nonsingular class choose a
representative of weight \(w\le n/2\). While \(w\ge10\), a six-set
meeting this representative in five places reduces its weight by four.
Conjugating back expresses its reflection as a product of six-set
reflections. By Taylor's theorem each isometry is a product of at most
\(d+4\) reflections with arbitrary nonsingular normals. The exception
in that theorem has dimension four, whereas \(d\ge10\) here.
In particular \(O(n^2)\) six-column moves suffice between any two
dephased arrays in the locus. [Taylor, *The Geometry of the Classical
Groups*, Theorem 11.41](https://mail.maths.usyd.edu.au/u/don/papers/gcg.pdf#page=166)

The six-column move also gives an exact estimate of its cost. Write
\(E\) for the sum of squared real inner products over unordered row
pairs. For one pair let \(w\) be its Hamming distance and
\(S=n-2w\). Choose six coordinates uniformly. The probability of
choosing exactly \(j\) disagreements is
\(p_j=\binom wj\binom{n-w}{6-j}/\binom n6\). Complementing the six
entries of the difference word when \(j\) is odd changes \(S\) by
\(-8\) for \(j=1\), by \(+8\) for \(j=5\), and by zero otherwise.
Dephasing preserves the squared correlation. The exact expected change
for this pair is
\[
          64(p_1+p_5)+16S(p_5-p_1).
\]
Here \(S(p_5-p_1)\le0\), by comparing the two binomial products, so
the mean increase per step is at most \(64\binom n2\) at any state.
For the available starting states all \(|S|\le n^{o(1)}\). Uniformly
in that range \(p_1+p_5=3/16+O((1+|S|)/n)\) and
\(p_5-p_1=O((1+|S|)/n)\). Indeed drawing six indices without
replacement differs from independent draws with probability
\(O(1/n)\), and their disagreement frequency is
\(1/2-S/(2n)\). Thus the expected increase from the starting state is
\((12+o(1))\binom n2\). Choosing supports of size six keeps the walk
at a much smaller error scale for a step than an unrestricted uniform
reflection. The sign of the exact sum over pairs for a *given* six-set
decides whether that particular move improves the matrix.

To use short words directly, for every \(v\in V\) set
\[
          T_v x=x+Q(v)B(x,v)v .
\]
This is the identity for \(Q(v)=0\). Take \(L=d+4\) slots, each
with \(d\) binary coordinates, and evaluate
\(g=T_{w_L}\cdots T_{w_1}g_0\) for any fixed \(g_0\in O(V,Q)\),
where \(w_\ell\) is the vector in slot \(\ell\). Shorter words can
be padded with zeros. Taylor's bound proves that the image is the
full group.

Put \(D=dL=n^2-4\) and \(k=\mathbb F_{2^D}\). Choose a basis of
\(k/\mathbb F_2\) and its trace-dual basis \(\alpha_1,\ldots,\alpha_D\).
At \(P\in\mathbb A^1(k)\) the functions
\(p_i(P)=\operatorname{Tr}_{k/\mathbb F_2}(\alpha_iP)\) give
all \(D\)-bit strings exactly once. Feed them into the reflection
slots and compute \(h_{ij}(P)=B(gv_i,v_j)\) with binary arithmetic.
Each \(p_i\) is a polynomial given by its sum of Frobenius powers.
For the additive-character convention choose \(\lambda\in k\) of
trace one and set \(f_{ij}=\lambda h_{ij}\). Then
\((-1)^{\operatorname{Tr} f_{ij}(P)}=S(g)_{ij}\), also when \(D\)
is even. Shared squarings compute the traces, and the \(L\) group
steps use only evaluations of quadratic and bilinear forms and vector
arithmetic. This gives a polynomial-size circuit in \(n\). The base
field has \(2^D\) elements and an expanded polynomial can have
exponential degree. Group elements may have different numbers of
preimages. Surjectivity therefore preserves existence, with no
uniform sampling assertion.

## An orthogonal matrix over the function field itself

The same endpoints can be obtained from matrices that preserve the
quadratic form identically over \(k(t)\), before specialization. Use
the trace polynomials above to form each slot vector \(v(t)\). Fix
\(z=[e_1+e_2]\), so \(Q(z)=1\). Put
\[
 w(t)=Q(v(t))v(t)+(1+Q(v(t)))z,\qquad
 R_w(x)=x+\frac{B(x,w)}{Q(w)}w .
\]
At each \(t_0\in k\) the vector \(w(t_0)\) equals the chosen
nonsingular normal if the slot supplied one, and equals \(z\)
otherwise. Hence \(Q(w(t_0))=1\) for **every** base-field label.
The denominator is a nonzero polynomial. Remove its zeros for all
slots to obtain an open curve \(U\) with \(U(k)=k\).
For indeterminate \(t\), the identity
\(Q(x+sw)=Q(x)+sB(x,w)+s^2Q(w)\) shows that \(R_w\) preserves
\(Q\) over \(k(t)\). It is an involution.

The product \(G_0(t)\) of the \(L=d+4\) reflections belongs to
\(O(V,Q)(k(t))\). Its values on \(U(k)\) run through the entire
even-reflection subgroup over \(\mathbb F_2\). Indeed any element of
that subgroup has an even-length word of length at most \(L\) by
Taylor's bound and the Dickson invariant. Pad that word with pairs
\(R_zR_z\). The second matrix \(G_1(t)=R_zG_0(t)\) supplies the odd
component. Thus two copies of the same curve give the full source.
For existence alone, \(G_0\) suffices. The reflection in
\([e_1+e_2]\) transposes coordinates 1 and 2 and fixes the base
coordinate, so passing to the even component merely swaps two output
columns. [Taylor, Theorems 11.41 and 11.43](https://mail.maths.usyd.edu.au/u/don/papers/gcg.pdf#page=166)

The entry functions on the two curves are explicitly
\(f_{ij}(t)=\lambda B(G_b(t)v_i,v_j)\) for \(b=0,1\).
Evaluate their additive characters and apply the integer lattice
theta coefficient above. This starts from an orthogonal matrix over a
function field for every target order in this congruence class.
Orthogonality of the source controls the quadratic form \(Q\).
Vanishing of all the ordinary integer row inner products is the
additional condition measured by the target coefficient.

There is a shorter geometric source if one allows more than one
parameter. Take the orthogonal group variety \(O(V,Q)\) over
\(\mathbb F_2\) itself, with its matrix of coordinate functions.
On its binary rational points the entry functions
\(B(gv_i,v_j)\) give the same signs with each isometry counted once.
The coefficient at \(nI\) then counts the labeled dephased real
Hadamard matrices exactly. This uniform group count is also the one
used for the lower-degree multiplicity formula. The two curves above
give a one-parameter realization with explicit rational functions.

The [exact evaluator](../code/theta_kernel.py) takes the binary trace
coordinates as an integer label. An end-to-end control uses the
known Paley matrix of order twelve. The eight retained rows suffice
for the independent recovery test:

```python
from sympy import eye
from theory.code.theta_kernel import theta_kernel_matrix
from theory.code.theta_schur_completion import complete_schur_rows

source = theta_kernel_matrix(12, 3721087859580105107900820194)
assert source * source.T == 12 * eye(12)
recovered = complete_schur_rows(source[:8, :])
assert recovered is not None and recovered * recovered.T == 12 * eye(12)
```

The drift of a reflection and the positive counts for prescribed sets
of row pairs can both be studied inside this same source.
[Reflection drift](theta_reflection_drift.md) ·
[Prescribed orthogonal pairs](theta_partial_period.md)
