# How many independent row choices can a nearly orthogonal sign matrix tolerate?

Suppose a square sign matrix of order $n$ already measures every unit vector with gain close to $\sqrt n$. We can give each row its own menu of replacements. With the menus below, **every** choice still has nearly the same gain. At every sufficiently large order the menus produce $2^{(1+o(1))n^{5/4}}$ inequivalent matrices, even after allowing arbitrary signed row and column permutations and transposition.

## The tensor and its sections

Number the rows and columns of a sign matrix $D$ modulo $n$. Choose $0\le s\le n$. In row $i$, allow the signs in columns $i,i+1,\ldots,i+s-1$ to change independently. The remaining entries keep the signs of $D$. Thus each row has $2^s$ choices, and each column meets exactly $s$ adjustable positions.

One tensor records all the choices. Its first two indices are the row and column. There is also one control $w_i\in\{0,1\}^s$ per row. With $r$ the least nonnegative residue of $j-i$, put
$$
 T(i,j,w_0,\ldots,w_{n-1})=
 \begin{cases}
 (-1)^{w_i(r)}D_{ij},&r<s,\\
 D_{ij},&r\ge s .
 \end{cases}
$$
Fix the controls and leave $i,j$ free. Looking at the sign in position $(i,i+r)$ recovers bit $w_i(r)$, so these are exactly $2^{ns}$ distinct labelled sections. The tensor can be used as a rule for computing entries. There is no need to store its sections.

## A bound for every choice

Let $B$ be any one of the sections and put $E=B-D$. Each row and column of $E$ has at most $s$ nonzero entries, of absolute value $2$. For a vector $x$, Cauchy–Schwarz in each row gives
$$
 \|Ex\|_2^2
 \le 4s\sum_i\sum_{j\text{ adjustable in row }i}|x_j|^2
 =4s^2\|x\|_2^2 .
$$
Consequently, if the gains of $D$ on unit vectors lie between $(1-\delta)\sqrt n$ and $(1+\delta)\sqrt n$, the gains of **every** $B$ lie between
$$
 (1-\varepsilon)\sqrt n\quad\text{and}\quad(1+\varepsilon)\sqrt n,
 \qquad \varepsilon=\delta+\frac{2s}{\sqrt n}.
$$
The triangle inequality gives the upper bound, and applying it to $Dx=Bx-Ex$ gives the lower bound. When $\varepsilon<1$, every section is invertible and its condition number is at most $(1+\varepsilon)/(1-\varepsilon)$.

## Inequivalent sections in every width

Write $K(D,s)$ for the number of equivalence classes represented. There are $2^n n!$ choices of signed row permutation, the same number for columns, and two choices of orientation. One class therefore accounts for at most $2(2^n n!)^2$ labelled sections. This gives the finite bounds
$$
 \frac{2^{ns}}{2(2^n n!)^2}\le K(D,s)\le 2^{ns}.
$$
In particular, $\log_2 K(D,s)=ns+O(n\log n)$. The count applies to each sign donor separately.

Now take $s=\lfloor n^{1/4}\rfloor$. The extra relative gain error is at most $2n^{-1/4}$, and $n\log n=o(ns)$. Alexeev, Jasper and Mixon supply a square sign donor at every sufficiently large width whose condition number tends to one. Each column of a sign matrix has norm $\sqrt n$. Testing a coordinate unit vector shows that its smallest and largest gains bracket $\sqrt n$, and a condition number $1+u_n$ puts every gain between $\sqrt n/(1+u_n)$ and $(1+u_n)\sqrt n$. Taking $\delta=u_n$ in the finite bound proves that **all** the sections have condition number tending to one, uniformly over their controls, and
$$
 \lim_{n\to\infty}\frac{\log_2 K(D,\lfloor n^{1/4}\rfloor)}{n^{5/4}}=1 .
$$
For every fixed $0<\alpha<17/92$, the published donors give condition number $1+O(n^{-\alpha})$ for all these sections. The stronger donor estimate from the short-interval and rounding notes transfers in the same way. The result counts perturbations of known near-isometries. It leaves open whether any of the sections is exactly orthogonal at the missing Hadamard orders. [Alexeev, Jasper and Mixon, *Asymptotically optimal approximate Hadamard matrices*](https://doi.org/10.1112/blms.70525) · [Short-interval donor estimate](near_binary_signal_transforms.md#how-the-donor-distance-controls-binary-rounding)

The choice of a fourth root keeps the loss small. If a larger menu matters more, any choice with $s/\log n\to\infty$ and $s/\sqrt n\to0$ gives $2^{(1+o(1))ns}$ classes while the worst relative gain error still tends to zero. Both conclusions hold even if the choices in different rows are coordinated or adversarial.

## Formal verification

The finite proofs check the individual sign choices, their count, the quotient by signed permutations and transposition, and the gain estimate for every input vector. The all-width theorem takes the published condition-number statement as its sole external premise. Lean proves the normalization by testing a coordinate vector and proves the limit for the number of classes. [Switches and their exact count](../../formal/ButsonTowers/TensorSectionSwitches.lean) · [Equivalence classes](../../formal/ButsonTowers/TensorSectionClasses.lean) · [Cyclic gain bound](../../formal/ButsonTowers/TensorRowSections.lean) · [Uniform limit](../../formal/ButsonTowers/TensorRowAsymptotics.lean) · [Class-count limit](../../formal/ButsonTowers/TensorRowEntropy.lean) · [All-width theorem](../../formal/ButsonTowers/TensorConditionedDonors.lean)

From the repository root, run the full audit.

~~~sh
./scripts/check_formal.sh
~~~
