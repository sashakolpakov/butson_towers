# Testing a seven-column Hadamard deficit over a single prime field

Let \(4\mid n\), \(n>7\), and \(0\le r<n\). Let \(A\) be a sign matrix
with \(n-r\) rows and \(n-7\) columns, and suppose its real Gram deficit
\(K=nI-AA^{\mathsf T}\) is positive semidefinite. If \(n>14r\), then
\[
             \operatorname{rank}_{\mathbb Q}K\le7
        \quad\Longleftrightarrow\quad
             \operatorname{rank}_{\mathbb F_7}K\le7 .
\]
Consequently, for \(r\le7\) and \(n>76r\), the given corner completes
to a Hadamard matrix exactly when the modular condition holds. The
prime is fixed even when \(7\mid n\). The completion follows from the
[seven-column sign factor and missing-row theorem](sign_core_border_completion.md).
The test requires a positive semidefinite deficit at the given order.

## The integral root lattice and its modular rank

Switch rows to have an even number of minus signs, which is possible
because their length \(n-7\) is odd. Retain \(K\) for the conjugated
deficit. Off-diagonal row distances are now even, so every entry of
\(K\) is \(-1\bmod4\), including its diagonal entries seven. The
integral positive semidefinite matrix
\[
                        B=(K+J)/4
\]
has diagonal two. Real Gram vectors \(z_i\) for \(B\) generate a
positive definite even integral root lattice \(L\), in their real span.
Indeed the coordinates of each \(z_i\) relative to an independent
subset have bounded denominators by the integral Gram equations.
The roots of this lattice have squared norm two and form a finite
simply laced root system. Its irreducible components have types
\(A_l,D_l,E_6,E_7,E_8\).
[ADE classification and Cartan determinants](https://people.math.harvard.edu/~elkies/M272.19/sep30.pdf)

There is a unique vector \(u\) in this span satisfying \(z_i\cdot u=1\)
for every \(i\). Indeed a relation among the \(z_i\) gives a vector
in the kernel of \(K+J\), hence of \(J\) by positivity. In orthonormal
coordinates, with \(Z\) the matrix of rows \(z_i\), this gives
\[
                  K=Z(4I-uu^{\mathsf T})Z^{\mathsf T}.
\]
Since \(Z\) has full column rank, \(\|u\|^2\le4\).

In a simple-root basis let \(C\) be the block Cartan matrix,
\(h\) the integer column of pairings of \(u\) with the simple roots,
and \(T\) the matrix of integral coordinates of the \(z_i\). The rows
of \(T\) generate the whole root lattice over the integers by definition,
so \(T\) has an integral left inverse. Thus the ranks of \(B,K\) over
any odd prime field equal the ranks of \(C,4C-hh^{\mathsf T}\)
respectively. The squared norm of \(u\) is \(h^{\mathsf T}C^{-1}h\).

Suppose that the rank of \(K\) modulo seven is at most seven, but its
rational rank is at least eight. Then \(C\) has modular rank at most
eight, and \(L\) has real rank at least eight. The only possible
component singular modulo seven is \(A_6\). Indeed \(A_l\) has
determinant \(l+1\) and a principal minor of size \(l-1\) of determinant
\(l\), so \(A_{7k-1}\) has modular rank \(7k-2\). All \(D\)- and
\(E\)-determinants are among \(1,2,3,4\). Two \(A_6\)'s already
have modular rank ten. Hence the real rank is eight unless an \(A_6\)
is present, in which case the real rank can be eight or nine.

## How many rows can lie in a component?

Each \(z_i\) is a root in a single component. Write \(b_j\) for the
number of rows in component \(j\), \(u_j\) for the projection of \(u\)
there, and \(s_j=\|u_j\|^2>0\). When \(s_j<4\),
\[
                    b_j/n\le s_j/(4-s_j).                       \tag{1}
\]
Use the indicator of these \(b_j\) rows in \(K\preceq nI\). Its quadratic
form is \(4\|\sum z_i\|^2-b_j^2\), where the sum is over the component
and pairs to \(b_j\) with \(u_j\). Cauchy's inequality now gives (1).

There is a sharper bound when the component is \(A_l\), \(l\ge2\),
and \(u_j\) is a root. In its coordinate model take
\(u_j=e_1-e_{l+1}\). Every root of height one is \(e_1-e_k\) or
\(e_k-e_{l+1}\) for \(2\le k\le l\). On the unit vector parallel to
\[
               e_1+e_{l+1}-\frac{2}{l-1}\sum_{k=2}^{l}e_k
\]
all these roots have squared projection \((l+1)/(2(l-1))\).
This direction is perpendicular to \(u\), hence
\((4I-uu^{\mathsf T})^{1/2}\) doubles it. The Gram representation of
\(K\) and \(K\preceq nI\) therefore give
\[
                    b_j/n\le(l-1)/(2(l+1)).                     \tag{2}
\]
This argument applies also when \(\|u\|^2=4\).

## The singular component

With one \(A_6\), the modular rank of \(C\) is seven or eight. If \(h\)
were outside its modular image, the rank of \(4C-hh^{\mathsf T}\) would
increase by one: a radical vector pairing nontrivially with \(h\)
forces the kernel of the update to be precisely \(\ker C\cap h^\perp\).
Thus \(h\) lies in the image of \(C\) modulo seven. On \(A_6\) this
means \(u_j\) lies in the root lattice itself. To see this, lift a
modular solution to \(h_j=C_j a+7b\) over the integers. Then
\(C_j^{-1}h_j=a+7C_j^{-1}b\) is integral since \(\det C_j=7\).
The other components have positive height norm, so \(0<s_j<4\).
The root lattice is even, hence \(u_j\) is a root. Its fraction of
rows is at most \(5/14\) by (2).

The remaining components have total rank at most three and total
height norm at most two. After taking the weights dominant, a component
has nonnegative integer simple-root pairings with at least one equal to
one: some positive root in that component has height one. In \(A_1\)
only the fundamental weight can occur, giving (1) at most \(1/7\).
In \(A_2\) the choices of norm at most two are a fundamental weight
of norm squared \(2/3\), or the highest root. Their bounds are \(1/5\)
and \(1/6\). In \(A_3\) the fundamental squared norms are \(3/4,1,3/4\),
and the only other choice is the highest root. The largest bound from
(1) for the former and (2) for the latter is \(1/3\). These lists follow
from \((C_{A_l}^{-1})_{ij}=\min(i,j)-ij/(l+1)\) with one-based indices.
At total rank at most three the remaining fractions sum to at most
\(3/7\). All components together account for at most \(11n/14\) rows.
This excludes both possible ranks. In particular the rank-nine
argument allows \(\|u\|^2=4\), when \(B\) has one more real rank
than \(K\).

## Rank eight without a singular component

Here \(C\) is invertible modulo seven. Its real rank and that of
\(K\) are both eight, so \(s=\|u\|^2<4\). The matrix determinant lemma
and the modular hypothesis give a positive integer divisible by seven,
\[
              \det(C)(4-s)=4\det(C)-h^{\mathsf T}
                               \operatorname{adj}(C)h .          \tag{3}
\]
The table gives all component types satisfying (3) and the largest
upper bound on \((\sum b_j)/n\) for each type, using (1) and (2).

| Components | Upper bound | Components | Upper bound |
|:--|--:|:--|--:|
| \(A_1^3 A_5\) | \(13/14\) | \(A_1 A_2^2 A_3\) | \(92/105\) |
| \(A_1 A_3 A_4\) | \(9/14\) | \(A_1 A_3 D_4\) | \(193/273\) |
| \(A_1 A_7\) | \(74/175\) | \(A_1 D_7\) | \(58/63\) |
| \(A_2^2 A_4\) | \(13/20\) | \(A_2 A_3^2\) | \(177/260\) |
| \(A_2 D_6\) | \(8/15\) | \(A_3 A_5\) | \(54/65\) |
| \(A_3 D_5\) | \(26/33\) | \(A_8\) | \(2/7\) |

For the finite calculation use all ADE diagrams up to rank eight,
omitting \(A_6\). In each component enumerate \(h_i\in\{0,1,2\}\)
with at least one entry one, retaining \(h^{\mathsf T}C^{-1}h<4\).
This list suffices because the inverse Cartan entries are positive and
their diagonal entries are at least \(1/2\); a simple-root pairing of
three already costs more than four in squared norm. For each component
record its determinant, squared norm and bound. In type \(A_l\) use
(2) for the highest root with Dynkin labels \((1,0,\ldots,0,1)\).
Combine component lists of total rank eight, adding norms and bounds
and multiplying determinants. Retain sums below four satisfying (3).
The calculation uses exact rational arithmetic throughout.
[Replay of the table](../tests/test_seven_column_modular_rank.py)

The largest bound is \(13/14\), whereas the \(n-r\) rows occupy a
fraction strictly greater than \(13/14\). The singular case gave
an even smaller bound. This contradicts rational rank at least eight.
The converse follows by reducing the integer minors of \(K\) modulo
seven.
