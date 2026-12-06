# Odd multipliers for Hadamard matrices with a free involution

Suppose a real Hadamard matrix of order $4a$ can be written as

\[
 H=\begin{pmatrix}A_0&A_1\\A_1&A_0\end{pmatrix}.                         \tag{1}
\]

For every odd positive integer $u$, there are Hadamard matrices of the same form of orders $4au^4$ and $36au^4$. In particular, when $a$ is odd the construction can be repeated without increasing the power of two in the order. The blocks in (1) may be arbitrary real sign matrices. A signed permutation involution of $H$ acting without fixed points on both the rows and the columns gives (1) whenever its signed row and column actions both square to the identity. Switch one representative in each signed two-cycle to turn both actions into ordinary swaps, then list the representatives first on each axis.

The same multiplication preserves binary complementary pairs on $C_2\times G$, for any finite abelian group $G$. In this case it retains the two functions themselves, on a larger product group. Below, periodic correlations always refer to the indicated group, which may be noncyclic.

## The switching formula

Let $K=C_2^2$, let $Y$ be an abelian group of order $w^2$, and suppose $b:K\times Y\to\{1,-1\}$ is reversible and perfect. Thus $b(k,-y)=b(k,y)$, and its autocorrelation is zero at every nonidentity translation. Write its four fibres as $b_{00},b_{10},b_{01},b_{11}$, with the subscripts in $K$. For $\varepsilon,\tau\in\{1,-1\}$ and a character $\eta$ of $Y$, write

\[
 F_{\tau,\varepsilon}(\eta)=\sum_{k,l=0}^{1}\tau^k\varepsilon^l\widehat b_{kl}(\eta).
\]

Perfection gives \(|F_{\tau,\varepsilon}(\eta)|=2w\) by Fourier inversion of the autocorrelation identity. Reversibility makes every value real. Hence each is either $2w$ or $-2w$.

For $l=0,1$ define a sign matrix over $Y$ by

\[
 C_l(y)=\tfrac12\big[(A_0+A_1)b_{0l}(y)+(A_0-A_1)b_{1l}(y)\big].       \tag{2}
\]

At each entry, agreement of $b_{0l}(y)$ and $b_{1l}(y)$ selects a signed copy of $A_0$, and disagreement selects a signed copy of $A_1$. The two Fourier blocks of the new matrix are

\[
 \widehat C_0(\eta)+\varepsilon\widehat C_1(\eta)
 =\tfrac12\big[F_{+,\varepsilon}(\eta) A_0+F_{-,\varepsilon}(\eta) A_1\big].       \tag{3}
\]

The right side is $\pm w(A_0+\delta A_1)$ for some $\delta\in\{1,-1\}$. The sign $\delta$ can depend on the character. Both $A_0+A_1$ and $A_0-A_1$ have row Gram $4aI$, as follows by diagonalizing (1) on its two-dimensional block index. Form the matrix with entries $C_{i+j}(z-y)_{r,s}$, with row $(i,y,r)$, column $(j,z,s)$, and $i+j$ read modulo two. It has $4aw^2$ rows. Fourier transformation on $C_2\times Y$ gives the blocks (3), each with row Gram $4aw^2 I$. The full matrix is consequently Hadamard. Its $C_2$ coordinate still realizes (1).

Muzychuk and Xiang construct the required reversible Hadamard difference set on $K\times Y$ for \(|Y|=u^4\) and every odd $u>1$. Giving the elements of the set sign $-1$ and the other elements sign $+1$ yields the required perfect function. The classical order-36 donor on $K\times\mathbb F_3^2$ gives the additional multiplier nine. Its fibres are the four lines through zero, with one fibre complemented. The four fibre sums are three copies of $3$ and one of $-3$. At a nontrivial character of \(\mathbb F_3^2\), exactly one line has character sum three and all others have sum zero. The resulting sign function therefore has Fourier magnitude six at every character of the full group. For $u=1$, multiplication by one leaves the seed itself. [Muzychuk and Xiang, construction preceding Theorem 3.1 and proof of Theorem 3.5](https://arxiv.org/pdf/math/0501026) and [the order-36 donor and fibre composition](fourth_power_orders.md).

Formula (2) is the sign version of Turyn's switching of two pairs of fibres. In his reversible difference-set composition both inputs are difference sets on a common Klein four group. Here the first input only has to satisfy the two matrix norms in (1). We make no priority claim for individual matrix orders. [Turyn's formula as stated in Muzychuk and Xiang, Theorem 3.3](https://arxiv.org/pdf/math/0501026#page=4).

There is a version with four arbitrary sign matrices $B_{kl}$ of order $v$. Form the four matrices $F_{\tau,\varepsilon}=\sum_{k,l}\tau^k\varepsilon^l B_{kl}$. Assume they have row Gram $4vI$ and that $F_{+,\varepsilon} F_{-,\varepsilon}^{\mathsf T}$ is symmetric for each $\varepsilon$. Use Kronecker products in (2), then assemble the output as in (1). Its two blocks after diagonalization are
\[
 \tfrac12(A_0\otimes F_{+,\varepsilon}+A_1\otimes F_{-,\varepsilon}).
\]
Their diagonal Gram terms sum to $4avI$ because $A_0A_0^{\mathsf T}+A_1A_1^{\mathsf T}=4aI$. The two cross terms cancel because $A_0A_1^{\mathsf T}=-A_1A_0^{\mathsf T}$ and the two donor cross products agree. This proves existence at $4av$ from the stated matrix conditions. If $A_0A_1^{\mathsf T}\ne0$, symmetry of those donor cross products is also necessary for this formula once the four individual Gram conditions hold. If $v$ is odd, the determinant of any $F_{\tau,\varepsilon}$ shows $v$ must be a square.

## Preservation of complementary functions

Let $p_1,\dots,p_t$ be sign functions on $C_2\times G$. They are complementary when their autocorrelations sum to zero off the identity and $2t|G|$ at the identity. Equivalently, writing $a_{j0},a_{j1}$ for the two slices of $p_j$, every character $\xi$ of $G$ satisfies

\[
 \sum_{j=1}^t |\widehat a_{j0}(\xi)+\delta\widehat a_{j1}(\xi)|^2=2t|G|,
 \qquad \delta=\pm1.
\]

Apply (2) separately to each $j$. In (3), the chosen sign $\delta$ is common to all $j$. Summing the squared absolute values gives exactly $2t|G|w^2$ at every character. The outputs are therefore complementary sign functions on $C_2\times G\times Y$. When $t=2$, let $P,Q$ be their group-developed sign matrices, so $PP^{\mathsf T}+QQ^{\mathsf T}=4|G|w^2I$. The block matrix with top row $(P,Q)$ and bottom row $(-Q^{\mathsf T},P^{\mathsf T})$ is a real Hadamard matrix of order $4|G|w^2$, since the two convolution matrices commute. A cyclic pair of length $2a$ with odd $a$ provides such an input by $C_{2a}=C_2\times C_a$. [Đoković and Kotsireas on periodic Golay pairs and their Hadamard matrices](https://arxiv.org/pdf/1310.5773#page=2).

For odd $a$, both seed models require $a$ to be a sum of two integer squares. For a complementary pair, its two row sums $x,y$ are even and $x^2+y^2=4a$. For (1), the matrix $(A_0+A_1)/2$ is a weighing matrix of order $2a$ and weight $a$. The standard sum-of-two-squares restriction on weighing matrices of order two modulo four applies. One proof writes $2a=4k+2$. The weighing matrix gives a rational isometry between the standard form in $4k+2$ variables and $a$ times that form. An integral four-square representation of $a$ gives a rational isometry in $4k$ variables by taking $k$ copies of quaternion multiplication. Witt cancellation gives an isometry in dimension two, so $a$ is a sum of two rational squares. Clearing denominators and using the two-square theorem gives the integer representation. Thus this class misses every odd $a$ having a prime congruent to three modulo four to odd exponent, even after arbitrary iteration. [Koukouvinos and Seberry on weighing matrices of order twice an odd integer](https://www.sciencedirect.com/science/article/pii/S0378375899000063).

## A limitation of universal one-sided substitution

Suppose one tries to inflate arbitrary seeds by applying a single real linear transformation to their rows. At each output entry assume the substitution is required to send every possible vector of independent input signs to a sign. A real linear functional with this property selects one signed coordinate. Indeed, changing signs shows that the maximum absolute value is the sum of the absolute coefficients, which must be one, while averaging its square shows that the sum of their squares is also one.

More explicitly, suppose a square integral weighing matrix $W$ of order $kv$ and weight $v$ has its columns partitioned into $v$ groups of size $k$, and every row selects one signed entry from each column group. For $v>1$ odd this is impossible. Modulo two, $W$ sends every column-group indicator to the same all-ones vector. It has a nontrivial kernel, whereas $WW^{\mathsf T}=vI$ makes it invertible modulo two. This restriction concerns a universal one-sided selector. Formula (2) uses the two correlated sign blocks of (1).

The [integer replay](../tests/test_involution_golay_multiplier.py) checks all periodic correlations after two successive multiplications and both complete Gram matrices in a separate matrix construction.
