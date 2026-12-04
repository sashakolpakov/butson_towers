# How often can a rational Paley join miss the signs?

At every sufficiently large order \(4\mid n\), the two-sided Paley construction gives rational matrices \(Y\) with \(YY^{\mathsf T}=nI\) and three prescribed sign blocks. Write \(b=p+1\) for the side of the remaining corner, where \(p\equiv3\pmod4\) is prime. Put \(a=n-b\) and \(d=b-a=o(b)\). For the integer parameters \(W\) described below, either \(Y\) is a Hadamard matrix or at least \(L^2\) of its corner entries fail to be odd integers, where

\[
      L=\left\lceil\sqrt p-\frac{2d}{\sqrt p+1}\right\rceil.
\]

In particular \(L^2/b\to1\). The construction supplies inputs at every such order. The estimate counts how many entries reveal an unsuccessful input. [Choice of orders and exterior](two_sided_paley_panel.md)

## The entry test and its probability

Fix the source orders at each \(n\). Draw any admissible quadruple \((A,B,C,W)\), then draw one of the \(b^2\) corner positions uniformly. Write \(e_n\) for the probability that its entry fails to be an odd integer. With \(g_n=L^2/b^2\), the deterministic bound gives

\[
     \Pr(Y\text{ is Hadamard})\ \ge\ 1-e_n/g_n.
\]

Thus \(e_n<g_n\) gives positive probability at that order. Since \(b=(n+d)/2\), the ratio \(b^2/((n-1)L^2)\) tends to \(1/2\). An estimate \(e_n\le1/(n-1)\) would give success probability at least \(1/2-o(1)\), and \(e_n=o(1/n)\) would give success probability tending to one. The same implications hold if the test counts every entry outside \(\{-1,1\}\) as a failure. Sampling a position in the whole \(n\times n\) square would replace \(b^2\) by \(n^2\) in the probability bound. An upper estimate of the required size for a law on these quadruples remains open.

## The rational input and its congruence

Let \(A\) be an order-\(a\) Hadamard matrix. Take \(B,C\) to be \(a\times b\) arrays of retained Paley rows. On each side the \(d\) deleted rows are finite and lie in a half-width interval as in the two-sided construction. Denote their arrays by \(D,E\), respectively. Orderings and signs of the retained rows can be absorbed into row and column equivalences of \(A\). We therefore use the normalized Paley matrix on each side. Its infinity row and column consist of ones and its finite block has entries \(\chi(i-j)-\delta_{ij}\), with \(\chi(0)=0\).

Choose an integer \(d\times d\) matrix \(W\) with \(W^{\mathsf T}W=nI_d\). There is a deterministic choice at every input order. Both \(a\) and \(b\) are multiples of four. Find a four-square representation of \(n\), for example the lexicographically first nonnegative one, and take \(d/4\) copies of the matrix of left multiplication by the corresponding integer quaternion. Multiplicativity of the quaternion norm gives the required Gram. Put

\[
  Y=\begin{pmatrix}A&B\\ C^{\mathsf T}&Z\end{pmatrix},\qquad
  bZ=E^{\mathsf T}WD-C^{\mathsf T}A^{\mathsf T}B,\qquad N=b(Z-J),
\]

where \(J\) is the \(b\times b\) matrix of ones. The two Paley row bases give \(YY^{\mathsf T}=Y^{\mathsf T}Y=nI\). An entry of \(Z\) is an odd integer exactly when the corresponding entry of \(N\) is divisible by \(2b\). If all entries pass, each row of \(Y\) has \(n\) odd integer entries and squared norm \(n\). Every entry must then be a sign. [Join parametrization](partial_row_join.md#what-is-required-to-complete-the-join)

Suppose an entry fails divisibility. There is a prime \(q\mid2b\) for which the smallest \(q\)-adic valuation \(t\) among the entries of \(N\) is less than \(v_q(2b)\). Then \(X=N/q^t\bmod q\) is nonzero, and every nonzero position of \(X\) fails the entry test. We will show that every nonzero row and column of \(X\) has at least \(L\) nonzero entries. A single nonzero row then meets at least \(L\) nonzero columns, each contributing at least \(L\) entries.

The block-diagonal quaternion matrix above is an input on which the
test is defined at every order. When $d>4$, a successful near-half
corner requires $W$ to be odd in every position, so this particular
input necessarily fails. A sampler intended to meet the entry bound
has to choose its parameters accordingly.
[Parity of the unique possible parameter](two_sided_paley_panel.md#the-unique-possible-sign-completion)

## Odd primes dividing \(b\)

Orthogonality of the retained and deleted Paley rows gives the exact equations

\[
        BN^{\mathsf T}=-b(AC+BJ),\qquad
        CN=-b(A^{\mathsf T}B+CJ).
\]

For odd \(q\) we have \(t<v_q(b)\). After division by \(q^t\), every row of \(X\) lies in \(\ker B\) and every column lies in \(\ker C\), viewing words as column vectors over \(\mathbb F_q\). Each retained array has a half-width minor whose determinant is a power of two up to sign. Hence each still has rank at least \(b/2\) modulo \(q\). The full Paley row space is self-orthogonal since \(q\mid b\), so its dimension is exactly \(b/2\). It equals the kernel of the retained rows. [Half-width determinant](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel)

The minimum weight of this extended quadratic-residue code is at least \(1+\lceil\sqrt p\rceil\). To see the square-root bound, move an occupied position to infinity and convolve the finite word with a nonsquare dilation. The zero sets of the two Fourier transforms cover all nonzero frequencies, and both transforms are nonzero at zero. Their convolution in the original coordinates is therefore a nonzero constant on all \(p\) finite positions. If the finite word has weight \(s\), this gives \(s^2\ge p\). The proof for the Paley column code applies to the row code as well, since simultaneously negating both finite labels transposes the normalized Paley matrix. [Transitivity and square-root bound](paley_orientation_codes.md#a-bound-for-deletions-in-arbitrary-positions)

## Every power of two, including the parity of an integral entry

Now \(q=2\) and \(t\le v_2(b)\). Let \(x\) be any nonzero row of \(X\), written as a column. The infinity row of the first cross equation gives \(\mathbf1^{\mathsf T}x=0\) over \(\mathbb F_2\). Indeed the corresponding row of \(AC\) is even entrywise, and the infinity row of \(BJ\) consists of the even number \(b\). This remains true when \(t=v_2(b)\).

For a retained finite row \(B_i\), let \(v_i=(B_\infty-B_i)/2\) be its incidence vector. Take the difference of the corresponding two rows in the same cross equation and divide it by two. Its right side is divisible by \(2b\). Indeed, \((A_\infty-A_i)/2\) has exactly \(a/2\) nonzero entries, so its product with each sign column of \(C\) is even. The sum of \(v_i\) is \(b/2\), also even. Dividing by \(2^t\) now shows that \(v_i x=0\bmod2\) for every retained finite \(i\).

Let \(S\subseteq\mathbb F_p\) be the finite support of \(x\) and put \(s=|S|\). The overall parity check excludes a word supported only at infinity, so \(s\ge1\). The infinity coordinate of \(v_i\) is zero. For every retained finite row \(i\notin S\), its check says that an even number of \(B_{ij}\), \(j\in S\), are negative. Consequently

\[
              \chi\left(\prod_{j\in S}(i-j)\right)=1.
\]

The character vanishes at the \(s\) roots. Only the \(d\) deleted indices can contribute a negative value. The sum over all \(i\in\mathbb F_p\) is therefore at least \(p-s-2d\). The polynomial has \(s\) distinct simple roots, so Weil's multiplicative character bound gives

\[
       p-s-2d\ \le\ (s-1)\sqrt p,\qquad
       s\ \ge\ \sqrt p-\frac{2d}{\sqrt p+1}.
\]

This gives the claimed weight for \(x\). Applying the same calculation to \(CN=-b(A^{\mathsf T}B+CJ)\) gives the column bound and completes the proof. [Weil, *On Some Exponential Sums*](https://doi.org/10.1073/pnas.34.5.204) · [Multiplicative character bound, Theorem 3.1](https://people.math.ethz.ch/~kowalski/exponential-sums-elementary.pdf#page=33)

## Returning an ordinary sign matrix

The two tests can also be used together while choosing $W$ freely among
all integer $d\times d$ matrices. Keep the same formula for $Y$.
Let $e_n$ again test a uniformly chosen corner entry for odd integrality,
and let $p_n$ test the dot product of a uniform row or column pair of this
$Y$. Put $M=b/2-d$ and $h_n=M(M-1)/(n(n-1))$. For any joint law of the
exterior and $W$,

$$
 \Pr(Y\text{ is Hadamard})\ \ge\ 1-\frac{e_n}{g_n}-\frac{p_n}{h_n}.
$$

The two cross equations used for the prime-divisor counts hold for every
integer $W$. Hence if $Y$ has a non-odd entry, its conditional entry
failure rate is at least $g_n$. The support proof for the Gram defect
uses only the displayed formula for $Y$. If its Gram differs from $nI$,
its conditional pair failure rate is at least $h_n$. If both tests pass
everywhere, the row norms force all odd entries to be signs. The union
bound proves the assertion, without any independence between the choices
of exterior and $W$. In particular, $g_n\sim2/n$ and $h_n\to1/16$ give
different numerical targets for the two tests.
[Pair bound from Paley support](two_sided_paley_panel.md#how-often-a-uniform-pair-sees-a-defect)

The entry test concerns an exactly orthogonal rational matrix. The mixed-pair test chooses a row pair or a column pair of a sign matrix and tests its inner product. To pass from the first problem to the second, draw \(k\) independent quadruples, verify their complete corners, and return the first Hadamard matrix found. If every draw fails, return a fixed sign matrix \(H_0\). Its mixed-pair failure probability \(p_{\rm mix}(H_0)\) bounds that of the output by

\[
       p_{\rm mix}(\mathrm{output})\le(e_n/g_n)^k p_{\rm mix}(H_0).
\]

If \(e_n\le(1-\delta)g_n\) for a fixed \(0<\delta<1\), any sign fallback reaches \(p_{\rm mix}<1/(n-1)\) with \(O_\delta(\log n)\) trials. The deterministic fallback with \(p_{\rm mix}(H_0)\le(\log n)^{O(1)}/(n-1)\) needs only \(O_\delta(\log\log n)\) trials. This procedure returns a sign matrix on every run. The entry-rate hypothesis is the unproved ingredient. [Deterministic sign fallback](gram_leverage_pair_probability.md)
