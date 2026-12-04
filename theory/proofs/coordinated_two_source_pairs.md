# Coordinating the extra columns in a two-source square

For every sufficiently large \(4\mid n\) there is a nonsingular
ordinary sign square \(Y\) with column and row failure probabilities
\[
          (n-1)p_c=1+o(1),\qquad p_r\le\tfrac18+o(1).
\]
Here a failure means a nonzero ordinary inner product of a uniformly
chosen distinct pair. The second estimate holds on the same square.
For \(n\equiv4\bmod8\), this particular rule gives \(p_r=1/8+o(1)\).
The result concerns what one can retain on the other axis while
bringing the column count to the one-pair threshold. The unrestricted
mixed target remains \(1/(n-1)\).

## Choosing both source orders

Choose a dyadic \(w\) between \(\log n\) and \(2\log n\). Choose a prime
\(\ell\in[2\log n,6\log n]\) not dividing \(n/2-1\).
The product of the primes in this interval exceeds \(n\) for large
\(n\) by the prime number theorem. Set \(v=4\ell^4\), a Hadamard
order by the [Muzychuk–Xiang theorem](https://arxiv.org/abs/math/0501026).
Both \(w,v\) grow, both are polylogarithmic and \(\gcd(w,v)=4\).

Put \(Q=2^{\lceil C\log n/\log\log n\rceil}\), with \(C\) large enough
that multiples of \(Q\) of size at most \(n\) are Hadamard orders,
by the [dyadic existence bound](symmetric_hadamard_orders.md).
We use a prime \(p\) in the class \(n/2-1\bmod wvQ/2\) between
\(n/4-2n^{9/10}\) and \(n/4-n^{9/10}\). The residue is odd and
coprime to \(\ell\), so this is a reduced class. The interval result
of Thorner and Zaman applies to this mixed modulus \(M=wvQ/2=n^{o(1)}\).
In their notation \(x\asymp n\), \(h=n^{9/10}\), and their effective
lower bound for the possible exceptional-zero factor gives
\(\lambda\gg\min(1,M^{-1/2}\log x)=x^{-o(1)}\). Thus
\(\lambda h/\varphi(M)\ge x^{4/5}\) and \(\log x/\log M\to\infty\),
which gives positive prime weight in the interval.
[Thorner and Zaman, (1.2), (1.7) and §1.2](https://arxiv.org/html/2108.10878#S1.SS2)

Set \(a=2(p+1)\), \(b=n-a\), and \(d=b-a\). Then
\(a,b\sim n/2\), \(d\asymp n^{9/10}\), and \(b=wvL\) for a
Hadamard order \(L\) divisible by \(Q\). Use
\(H_b=H_w\otimes H_v\otimes H_L\), with constant first rows in
the first two factors. At order \(a\) use the following source \(H\).

* For \(p\equiv1\bmod4\) use the symmetric Paley conference matrix
  \(C_p\) of order \(p+1\), with zero diagonal. The Paley sign matrix
  has block rows \([C_p+I,C_p-I]\) and \([C_p-I,-C_p-I]\).
  At each label \(i\) consider the paired columns \(f_i,g_i\)
  in the two halves. Their product is \(+1\) on the upper half of
  the rows and \(-1\) on the lower half, except at the two rows of
  label \(i\), where those values are reversed.
* For \(p\equiv3\bmod4\) use the order-two Walsh matrix tensored
  with the order-\((p+1)\) Paley matrix. The paired columns then
  have the same product rule everywhere, with no exceptional rows.

Both formulas use [Paley's real constructions](https://doi.org/10.1002/sapm1933121311).

## Forming the square

Write \(d=xw+yv\) with \(x,y\) nonnegative integers. This is possible
since \(4\mid d\), the integers \(w/4,v/4\) are coprime and
\(d/4>(w/4)(v/4)\) for large \(n\). One may choose \(0\le y<w/4\)
by solving the congruence modulo \(w/4\).
In the column index set of \(H_b\), select \(x\) complete fibers
in the \(w\) coordinate and \(y\) complete fibers in the \(v\)
coordinate, each using its own index in the \(L\) coordinate.
There are enough such indices because \(x+y=O(d/\min(w,v))=o(L)\).
Write \(K\) for the \(d\) selected columns and \(J\) for the other
\(a\) columns.

Assign each fiber a different paired label \(i\) of \(H\); there are
\(p+1\) available. Choose a nonconstant row of \(H_w\) and one of
\(H_v\). On a fiber of either type, put \(f_i\) in the columns of the
upper array \(D\) where that chosen factor row is positive and \(g_i\)
where it is negative. Both halves have the same size. Form
\[
                  Y=\begin{pmatrix} H&H&D\\ J&-J&K\end{pmatrix}.
\]
The sums and differences of the paired columns span the top space
and the bottom space spanned by \(J\). Adding the last columns adds
all the independent directions \(K\) in the bottom space.
Thus \(Y\) is nonsingular.

## Counting on the two axes

The first \(2a\) columns have precisely \(a\) failed pairs, between
matched labels. Each last column contributes two failures against them,
since its top is a column of \(H\) and \(J^{\mathsf T}K=0\).
Two last columns can fail only if they use the same column of \(H\).
Each such direction occurs at most \(\max(w,v)/2\) times. Thus
\(e_c=a+2d+O(d\max(w,v))=n/2+o(n)\), giving the column bound.

For rows, the top-top correlations off the diagonal are the entries of
\(DD^{\mathsf T}\), the bottom-bottom correlations off the diagonal are
those of \(-KK^{\mathsf T}\), and the cross correlations are
\(DK^{\mathsf T}\). A bottom pair with different labels in both the
\(w\) and the \(v\) factors has zero contribution on every selected
fiber by factor orthogonality. This leaves \(O(1/w+1/v)\) of bottom
pairs. Each top row, restricted to a fiber of \(D\), is a constant
sign or a signed copy of the chosen nonconstant factor row. Thus all
cross pairs vanish except where the bottom label in at least one of
the factors is the constant or chosen label. This also costs
\(O(1/w+1/v)\) of cross pairs.

Outside at most \(2(x+y)=o(n)\) top rows, the ratio of the two assigned
columns on *every* fiber is fixed by the row's half. A top row in the
first half is constant on each fiber, and a top row in the second uses
the chosen balanced row there, each up to sign. Rows from opposite
halves are therefore perpendicular on \(D\). Only same-half top pairs
and pairs involving an exceptional top row remain. Their share among
all row pairs is at most \(2\binom{a/2}{2}/\binom n2+o(1)=1/8+o(1)\).

At \(n\equiv4\bmod8\) a pair of nonexceptional top rows in the same
half contributes exactly \(\pm w\) or \(\pm v\) on each fiber.
All lengths are divisible by four, so their signed sum is congruent
to their total \(d\equiv4\bmod8\). Every such pair fails. Thus
reordering the selected fibers or changing their assigned labels
within this rule leaves the limiting fraction \(1/8\) on that axis.
