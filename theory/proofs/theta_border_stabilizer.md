# Which source arrays agree with a prescribed sign border?

At a sufficiently large order \(n\equiv4\pmod8\), take the three blocks
of orders \(a,b,c\) in the [two-sided border theorem](theta_three_prime_border.md).
Keep \(a-1\) of its prescribed rows and \(a-1\) of its prescribed
columns. Use a retained row and column as bases, changing signs so
that both are all plus. The corner now consists of a normalized
order-\(a\) Hadamard matrix with one nonbase row and one nonbase
column omitted.

The compatible dephased arrays in the [binary source](normalized_theta_kernels.md)
are parametrized without repetition by the orthogonal group of a
binary quadratic space of dimension
\[
                         r=n-2a+2.
\]
Here \(a=n/3+O_\epsilon(n^{2/3+\epsilon})\). For fixed small
\(\epsilon>0\) the number of arrays is
\(2^{(1/18+o(1))n^2}\). Each has an exact rational lift with the
same ordinary sign border. At any sufficiently large prime at this
fixed order, one denominator line suffices in each case.
[Lifts with prescribed residue](theta_border_neighbor_level.md)

## Computing the stabilizer from the signs

Use the base index \(n\) on both axes. In
\(V=\mathbf1^\perp/\langle\mathbf1\rangle\), put
\(v_i=[e_i+e_n]\) and \(v_n=0\). The polar form \(B\) is the
binary dot product and \(Q(x)=\mathrm{wt}(x)/2\bmod2\).
The sign in position \(i,j\) of the array for \(g\in O(V,Q)\)
is \((-1)^{B(gv_i,v_j)}\). Write \(b_i,c_j\) for the binary
exponents of the prescribed nonbase rows and columns, respectively.
Their base entries are zero, so the words specify classes in \(V\)
without choosing a sign.

The row prescriptions say \(gv_i=b_i\), and the column prescriptions
say \(gc_j=v_j\). One extension \(g_0\) exists by reduction of the
rational border. All extensions are \(g_0h\), where \(h\) fixes
the span \(W\) of the prescribed \(v_i,c_j\) pointwise. In this
order their polar Gram matrix is
\[
             \begin{pmatrix}P&D\\D^{\mathsf T}&P\end{pmatrix},
             \qquad P=I+J,\qquad \dim P=a-2.
\]
The matrix \(D\) consists of the nonbase corner exponents. The lower
diagonal block follows from the prescribed columns being orthogonal
as real sign vectors: each nonbase word has weight \(n/2\) and two
such words intersect in \(n/4\) coordinates, an odd number.

For the full normalized order-\(a\) core \(D_0\), column weights
are \(a/2\) and distinct columns intersect in \(a/4\) positions.
Both are even since \(8\mid a\). Delete a column, then a row with
remaining exponent vector \(v^{\mathsf T}\). Over \(\mathbb F_2\)
we obtain \(D^{\mathsf T}D=vv^{\mathsf T}\) and
\(D^{\mathsf T}\mathbf1=v\). Thus \(D^{\mathsf T}P D=0\).
Since \(a-2\) is even, \(P^2=I\) and the Schur complement of the
first diagonal block is \(P\). The full Gram is invertible. Hence
\(V=W\perp W^\perp\), and every isometry of the \(r\)-dimensional
perpendicular extends uniquely by the identity on \(W\).
The even-dimensional binary orthogonal-group order formula gives
\(\log_2|O(W^\perp)|=r(r-1)/2+O(1)\) for either quadratic type.
[Taylor, *The Geometry of the Classical Groups*, ch. 11](https://mail.maths.usyd.edu.au/u/don/papers/gcg.pdf)

The [implementation](../code/theta_border.py) builds the partial
isometry \((v_i,c_j)\mapsto(b_i,v_j)\) directly from the prescribed
signs. It extends it by identifying quadratic bases of the two
perpendiculars. Products of reflections there give the other arrays.
One can check an array by testing whether every two rows have distance
\(n/2\). The [finite controls](../tests/test_theta_border.py) include
recovery of a full ordinary matrix at order 28 from a specified border
and a word in the residual group.

This parametrization counts all completions of a *given* border that
pass the binary source equations. Specifying the three-block signs
restricts the ordinary existence problem. Indeed independent choices
of signs and row order in just one block usually preclude even one
further ordinary row. [Obstruction for independent orientations](theta_border_orientation.md)

## Rational reflections at a chosen prime

There is also a way to move between these arrays while keeping every
prescribed entry fixed, using rational reflections over a single
chosen odd prime \(p\). In the coordinates of the unmarked rows,
let \(F\) be the saturation of the lower parts of the marked columns
and let \(L=F^\perp\cap\mathbb Z^{n-a+1}\). One of these columns
is all plus. Thus \(L\) is even, and its reduction at two is the
nonsingular space \(W^\perp\) from the proof above. The local
splitting and the determinant giving it are recorded in the
[marked lattice calculation](theta_border_neighbor_level.md#the-lattice-at-two).

For a nonsingular normal \(w\), choose an integral lift \(u_0\in L\).
Write \(q(u)=u^2/2\). In the coset \(u_0+2L\) every sufficiently
large odd prime power \(p^e\) is represented by \(q\), with threshold
depending on the border. At two, take \(v\in L_2\) with \(u_0\cdot v\)
odd. The values \(q(u_0+2zv)\) cover all odd dyadic units, by the
odd derivative of \(z(u_0\cdot v)+2z^2q(v)\). At odd \(\ell\), the
discriminant group of \(L\) has at most \(a-1\) generators by
unimodular gluing. Its unimodular summand has rank at least
\(r-(a-1)=n-3a+3\), which tends to infinity by the separated prime
intervals used to choose \(a\). A unimodular ternary form over an
odd local ring contains a hyperbolic plane, by isotropy over the
residue field and smooth lifting. This represents every local
integer. The real form represents all positive values. The
positive-definite coset representation theorem in rank at least
five now applies. There are only finitely many normals at fixed
order. [Chan and Oh, Theorem 4.9(1)](https://arxiv.org/pdf/1208.6060#page=15)

With \(q(u)=p^e\), reflect the lower coordinates by
\(x\mapsto x-u(u\cdot x)/p^e\). This fixes the marked columns, and
the extension by the identity fixes the marked rows. For an odd column
\(x\equiv\mathbf1-2y\bmod4\), one has \(u\cdot\mathbf1=0\), so its
binary exponent changes by \((w\cdot y)w\). Composing these
reflections realizes the entire residual binary action over
\(\mathbb Z[1/p]\). To start and finish with denominator exactly \(p\)
and numerator rank one, the [neighbor theorem](theta_border_neighbor_level.md)
counts the lifts directly.
