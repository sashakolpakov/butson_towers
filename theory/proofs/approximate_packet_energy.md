# A binary fixed-margin energy bound at every order

There is an absolute constant \(C\) such that, at every sufficiently large
\(n=4m\), one can construct a binary square \(G\) of side \(n-1\), with every
row and column sum equal to \(2m-1\), satisfying
\[
 \|GG^{\mathsf T}-mI-(m-1)J\|_F^2
       \le n^2\exp\!\bigl(C(1+\log\log n)^2\bigr).
 \tag{1}
\]
The construction is deterministic. The [nearby exact-order construction](complementary_matrix_orders.md)
gave a cubic power of \(\log\log n\) in the exponent by producing a Hadamard
matrix first. Here we use a short terminal pair of binary words whose
autocorrelations can be bounded explicitly. All logarithms are natural.

## A sign square before cropping

Fix \(0<\theta\le 1/2\). For every sufficiently large integer \(q\) there is
a power of two \(M_0\) with
\(\log M_0=O_\theta((1+\log\log q)^2)\). For every power of two
\(M\ge M_0\), we construct a sign square \(H\) of side \(N=Mq\). There is an
integer \(1\le b\le 2q^\theta+2\) and a symmetric real Laurent polynomial
\(f=\sum_{0<|j|<b} f_j z^j\) such that, with \(U_q\) the cyclic shift,
\[
 H^{\mathsf T}H-NI=HH^{\mathsf T}-NI
       =\tfrac M2 I_M\otimes f(U_q),\qquad
 \max_{|z|=1}|f(z)|\le Cb,\qquad \sum_j f_j^2\le Cb^2.
 \tag{2}
\]
In particular both Gram matrices have all eigenvalues within \(CMb\) of
\(N\). Each row has nonzero dot product with at most \(2(b-1)\) other rows,
and the same holds for columns. Either squared Frobenius defect is at most
\(CNM^2b^2\). These bounds concern the full square before any deletions.

### How many exact pieces are needed?

Use the length estimate [(2) of the exact packet proof](complementary_matrix_orders.md#spacing-with-constants-uniform-in-the-depth).
At tier \(r\ge1\) and width \(k_r=2\cdot4^r\), it constructs a length
\(a\le x\) with
\[
 x-a\le x\exp[-d_r(\log x)^{r/(r+1)}],\qquad d_r=\kappa/(r+1),
\]
where \(\kappa>0\) is absolute. Start with \(b_0=1\) for odd \(q\) and
\(b_0=2\) for even \(q\). Greedily subtract these lengths from the integer
\(R=(q-b_0)/2\) until \(R\le q^\theta\), using
\(r=\lceil\log\log(3q)\rceil\). If a positive remainder with logarithm
\(y\) is followed by another with logarithm \(y'\), then
\(y-y'\ge d_r y^{r/(r+1)}\). Concavity of \(y^{1/(r+1)}\) shows that this
power drops by at least \(d_r/(r+1)\) per step. Count all but the final
step, whose remainder may be zero. The number of lengths used is at most
\[
 1+\frac{(r+1)^2}{\kappa}(\log q)^{1/(r+1)}
              (1-\theta^{1/(r+1)})=O_\theta(r+1).
\]
Indeed \((\log q)^{1/(r+1)}\) is bounded and
\(1-\theta^{1/(r+1)}\le |\log\theta|/(r+1)\). Call the resulting lengths
\(a_i\), and set \(b=b_0+2R\). Then \(q=b+2\sum_i a_i\).

### The terminal pair and the two Gram identities

Write \(b\) as a sum of distinct powers of two. For every summand \(g\),
take one member of the binary Golay pair of length \(g\) given by the
usual doubling recursion. Concatenate these words to form a polynomial
\(p\) of length \(b\). On the unit circle each constituent has magnitude at
most \(\sqrt{2g}\), so \(|p|\le \sqrt{2b}/(1-2^{-1/2})\). Put
\(f(z)=2p(z)p(z^{-1})-2b\). The constant coefficient is zero, and the
supremum and coefficient estimates in (2) follow from this uniform bound
and Parseval's identity. In particular \(\sum_j |f_j|\le Cb^{3/2}\).

For a matrix polynomial use \(T^*(z)=T(z^{-1})^{\mathsf T}\). The terminal
width-two matrix is the Golay array with both input words equal to \(p\),
\[
 V(z)=\begin{pmatrix}p(z)&p(z)\\-\widetilde p(z)&\widetilde p(z)\end{pmatrix},
 \qquad \widetilde p(z)=z^{b-1}p(z^{-1}).
\]
Every coefficient consists entirely of signs, with one entry of each
index colour in every row and column. Both \(V^*V\) and \(VV^*\) equal
\((2b+f)I_2\).

Wrap each exact length \(a_i\) around the current length \(u\) by the
[\(2a_i+u\) construction](complementary_matrix_orders.md#a-binary-polynomial-matrix-at-every-exact-length).
In that formula the exterior operator \(A\) has both Grams \(4a_i I\).
The central operator \(B\) has both Grams \((2u+f)I\), since the common
delay and tensor identity leave the scalar polynomial unchanged. The
exterior and central factors commute including their adjoints. Thus the
off-diagonal terms in the block Gram vanish, and both new Grams are
\((2(2a_i+u)+f)I\). The support and colour argument uses only the two
occupied entries of opposite colours on each axis at each time. It
applies to the terminal array above. After all the wraps the width is
\(M_0=2\prod_i(2k_r)\), proving the claimed width bound.

Tensor with an identity if a larger width \(M\) is desired. Multiply on
the right by a block diagonal Walsh matrix, one block of order \(M/2\)
per colour. Every coefficient is now a full sign matrix. Because the
undensified Grams were scalar Laurent matrices, the two new Grams both
equal \(\frac M2(2q+f)I\). Evaluate at \(U_q\). The \(q\) consecutive
coefficient positions are distinct modulo \(q\), so the result is a
sign square. For all sufficiently large \(q\), \(2b-1\le q\), so the
nonzero shifts of \(f\) are distinct modulo \(q\). This proves (2) and
the stated row, column and Frobenius bounds.

In this full square a uniformly chosen distinct pair on either axis fails
with probability exactly \(|\{j:f_j\ne0\}|/(N-1)\). For \(b>1\) the
coefficient \(f_{b-1}=2p_0p_{b-1}\) is nonzero. The probability bound
\(<1/(N-1)\) would therefore require removing the terminal defect itself.

For a finite replay, `packet_with_terminal_word(word, exteriors)` takes
the specified binary word and checks the two exact polynomial Grams of
each exterior packet before wrapping it, innermost first. With its
result `packet`, `cyclic_evaluation(spread_packet(packet))` produces
the literal sign square. The code indexes time before channel, so its
two Gram defects are \((M/2)f(U_q)\otimes I_M\), the simultaneous
permutation of (2). The regression checks both Laurent Grams at every
lag and both full cyclic Grams, including coincident shifts in a short
period. [Packet operations](../code/complementary_matrix_packets.py) ·
[Exact integer regression](../tests/test_complementary_matrix_packets.py)

## Arbitrary orders and restoration of both binary margins

Suppose \(4\mid n\le N=Mq\) and \(s=N-n<M\). As \(q\) grows,
\(N\sim n\). The normalized sign square \(Y\) constructed below satisfies
\[
       F(Y):=\|YY^{\mathsf T}-nI\|_F^2
                 \le C\bigl(n M^2 b^2+n^2 s\bigr).                 \tag{3}
\]
The column Gram has the same squared Frobenius defect, since the two
Grams have the same eigenvalues. Formula (3) includes \(s=0\).

Normalize any row and column of \(H\) to all ones by sign changes on
the two axes, and retain both in the crop \(A\) of side \(n\).
By (2), \(\|H\|_{\rm op}=O(\sqrt n)\), also after normalization.
Let \(B\) comprise the omitted columns on the retained rows.
Then \(\|BB^{\mathsf T}\|_F\le\|B\|_{\rm op}\|B\|_F=O(n\sqrt s)\).
Restrict the full row Gram to the retained rows, subtract
\(BB^{\mathsf T}\) and replace \(NI\) by \(nI\). Since \(s\sqrt n\le n\sqrt s\),
this gives
\[
                \sqrt{F(A)}=O(\sqrt n M b+n\sqrt s).
\]

The sum of the absolute signed row sums in the full normalized square,
excluding the first row, is at most \((M/2)\sum_j|f_j|\le CM b^{3/2}\).
Each of these sums is the inner product with the distinguished row,
up to its row sign. Removing \(s\) columns introduces an additional
total deviation at most \(\sqrt n\,\|H\|_{\rm op}\sqrt s\le Cn\sqrt s\),
by applying \(H\) to their indicator vector. The column estimate is
identical, using the second Gram in (2).

Change to the binary core \((A_{\rm core}+J)/2\). Its row or column
deviation from \(2m-1\) is half the corresponding signed sum.
Bring each row to that target by single flips. Next transfer ones from
overfull to underfull columns within individual rows. Such a transfer
exists whenever their column sums differ, and preserves the row sums.
The [margin count](cropped_core.md#delete-rows-and-columns-then-restore-the-margins)
bounds the total number of changed signs by
\(k=O(Mb^{3/2}+n\sqrt s)\). In \(Y=A+Z\), therefore,
\(\|Z\|_F\le2\sqrt k\). Expanding its row Gram gives
\[
       \sqrt{F(Y)}\le\sqrt{F(A)}+O(\sqrt{nk}+k)
                      =O(\sqrt n M b+n\sqrt s).
\]
For the last step, \(b\le n\) and either \(s=0\) or \(s\ge1\).
Both margins are now exact. The normalized border is orthogonal to all
other rows and columns, and direct expansion gives
\(F(Y)=16\|GG^{\mathsf T}-mI-(m-1)J\|_F^2\) for its binary core \(G\).

Finally take \(\theta=1/2\). Choose a power of two \(M\) of size
\(\exp(O((1+\log\log n)^2))\) large enough for every \(q\le n\), using
the uniform width estimate above. Put \(q=\lceil n/M\rceil\), so
\(0\le s<M\) and \(b^2=O(q)\). Both terms of (3) are \(O(n^2M)\),
as required for (1). The estimate bounds fixed-margin energy above. It
leaves open whether a zero-energy matrix exists at every such order.

## Exact orders in short intervals at a prescribed power of two

Fix \(0<\eta<1\). There are constants \(C_\eta>0\) and \(c>0\), the
latter independent of \(\eta\), with the following property. For all
sufficiently large real \(X\), put \(L=1+\log\log X\). Choose any
integers \(s\ge C_\eta L^2\) and \(1\le R\le c\log X/L\), and any
odd residue \(a\bmod 2^R\). There is an **odd** integer \(q\) with
\[
      X-X^\eta\le q\le X,\qquad q\equiv a\pmod {2^R},
      \qquad H(2^s q)\ \text{exists}.                             \tag{4}
\]
Thus the exact power of two dividing the constructed order is the one
specified in advance. The output here is a full real Hadamard matrix.

First, any large integer \(Z\) has a packet of exact length \(u\le Z\)
with \(Z-u\le 2Z^{\eta/2}\) and width \(k_u\) satisfying
\(\log k_u=O_\eta((1+\log\log Z)^2)\). Use the truncated decomposition
above with \(\theta=\eta/2\), retain its exact exterior pieces, and put
the original dyadic centre \(b_0\in\{1,2\}\) inside. The omitted length
is twice the nonnegative final remainder.

Next, the [low binary digit construction, (2)](low_bit_packet_orders.md)
supplies an odd \(P\equiv a\bmod 2^R\), a nonnegative integer \(e\),
and a packet of length \(2^e P\) and width \(k_P\). With branching fixed
at five it gives \(\log P=O(R\log(2R))\) and
\(e+\log k_P=O(\log(2R))\). Choose \(c\) small enough that
\(P\le X^{1/2}\) throughout the stated range. Also
\(2^R=X^{O(1/L)}\), so \(Z=\lfloor(X-P)/2^R\rfloor\to\infty\)
uniformly in \(R,a\).

Take the packet at \(u\) just constructed, multiply its length by
\(2^{R+e-1}\) at the same width using dyadic packet products, and use
it as an exterior piece about the centre of length \(2^eP\). The exact
wrap has width \(2k_u k_P\) and length \(2^e q\), where
\(q=P+2^R u\). Densifying and evaluating at this length yields a real
Hadamard matrix of order \(2^e(2k_u k_P)q\). The power of two in front
of \(q\) has exponent \(O_\eta(L^2)\), and Walsh doubling supplies the
prescribed exponent \(s\). Since \(u\le Z\), the output lies below or
at \(X\). Its distance is at most \(2^R(1+2 Z^{\eta/2})\le X^\eta\)
for all sufficiently large \(X\). This proves (4).

## Both axes at the target order

For every fixed \(\varepsilon>0\), at each sufficiently large
\(n=2^s q\) with \(q\) odd and
\(s\ge C_\varepsilon(1+\log\log(3q))^2\), the fixed-margin binary
energy can be made at most \(n^{1+\varepsilon}\). To see this, the
[exact-order theorem](complementary_matrix_orders.md) already gives
zero at all exponents above \(C(1+\log\log(3q))^3\), and covers the
bounded odd parts for large \(n\). In the remaining range
\(M=2^s=q^{o(1)}\). Use (3) with no crop, \(M q=n\), and
\(\theta=\min(1/2,\varepsilon/4)\). The leading bound is
\(C n M^2 b^2\le n^{1+\varepsilon}\) after enlarging the lower
threshold for \(n\).

In particular, along any sequence with
\(s/(1+\log\log(3q))^2\to\infty\), the energy bound is
\(n^{1+o(1)}\). The probability that a uniformly chosen pair on a
uniformly chosen axis fails on this same square is at most
\(n^{-1+o(1)}\). Indeed a failed row pair contributes two or more to
the squared binary Gram defect, summed over the two orientations.
The same energy is obtained from the column Gram. Thus the total
number of failed unordered pairs on both axes is at most the energy,
and the probability is that total divided by \(n(n-1)\).
The sign of the \(o(1)\) in the exponent gives no strict bound below
\(1/(n-1)\). [Pair criterion](gram_pair_threshold.md)

## A fixed-margin fractional starting point with equal singular values

Let \(n=4m\), \(v=n-1\), \(k=2m-1\), \(\mu=k/v\), and \(Q=I-J/v\).
Starting from a Hadamard matrix of order \(N=n+s\) with \(s=o(\sqrt n)\),
one can construct a strictly interior core \(x\) with all margins \(k\)
such that **every** singular value of \(Y=x-\mu J\) on
\(\mathbf1^\perp\) is \(t\sqrt m\), with
\[
                        0<t<1,\qquad 1-t=O(s/\sqrt n+1/n).
\]
The same construction applies to the preceding approximate packet.
At every sufficiently large \(4\mid n\) it supplies this exactly
isotropic fractional frame with \(1-t=O((s+1)/\sqrt n)\), where
\(0\le s<M=\exp(O((1+\log\log n)^2))\). The estimates concern the
fractional core. A binary core at the target order still needs an
independent entry or rounding test.

**Correct the source Gram.** For an exact Hadamard input, use the
matrix itself. For the packet in (2) take \(\theta=1/4\), so
\(b=O(q^{1/4})\). Write \(H^TH=N(I+R)\), where
\(R=(2q)^{-1} I_M\otimes f(U_q)\). Its maximum absolute column sum is
at most \(C b^{3/2}/q\), using the coefficient bound proved above.
For large \(q\) this is below \(1/2\). The convergent binomial series
in that induced norm gives
\(\|(I+R)^{-1/2}-I\|_{1\to1}\le C b^{3/2}/q\).
Thus \(P=H(I+R)^{-1/2}\) satisfies \(P^TP=PP^T=NI\).
Each entry differs from the corresponding sign of \(H\) by at most
\(\delta=C b^{3/2}/q\): multiply a sign row by a column whose absolute
sum is bounded as above. Here \(N=Mq\sim n\) and \(M=n^{o(1)}\), so
\(\delta=O(q^{-5/8})=o(n^{-1/2})\). In the exact case take \(\delta=0\).
Normalize the signs of one row and one column of the original sign
square by row and column negations. Apply the same negations to \(P\),
and retain both distinguished labels below.

**Reduce the order while preserving orthogonality.** Write
\(P=\left(\begin{smallmatrix}A&B\\ C&S\end{smallmatrix}\right)\)
with \(A\) of size \(n\) and \(S\) of size \(s\). For \(s>0\),
\(\|S\|_{\rm op}\le(1+\delta)s<\sqrt N\) eventually. The square
\[
 U=\frac{A}{\sqrt N}
    +\frac{B}{\sqrt N}\bigl(I-S/\sqrt N\bigr)^{-1}\frac{C}{\sqrt N}
\]
is orthogonal. In fact, for an input vector \(z\), choose \(u\) solving
\(u=(Cz+Su)/\sqrt N\). The orthogonal map \(P/\sqrt N\) sends
\((z,u)\) to \((Uz,u)\); cancellation of \(\|u\|^2\) shows that
\(U\) preserves lengths. For \(s=0\) take \(U=P/\sqrt N\).
A row of \(B\) and a column of \(C\) each have norm at most
\((1+\delta)\sqrt s\). The inverse factor has operator norm at most
\(1/(1-(1+\delta)s/\sqrt N)\). Hence
\[
 \|\sqrt n\,U-A\|_{\max}=O(s/\sqrt n),
\]
including the factor \(\sqrt{n/N}=1+O(s/n)\) on \(A\).
Here \(\|\cdot\|_{\max}\) denotes the largest absolute entry.
Thus \(\sqrt n\,U\) is within \(O(\eta)\) entrywise of the normalized
sign crop, where \(\eta=\delta+s/\sqrt n\).

**Fix the border.** Suppose unit vectors \(a,b\) of length \(l\)
satisfy \(a=\mathbf1/\sqrt l\) and
\(\|b-a\|_\infty\le C\eta/\sqrt l\). The rotation
\[
 T=I+K+K^2/(1+a^Tb),\qquad K=ab^T-ba^T
\]
is orthogonal and sends \(b\) to \(a\). Indeed, with \(c=a^Tb\)
we have \(Kb=a-cb\), \(K^2b=-(1-c^2)b\), and
\(K^3=-(1-c^2)K\). These identities give \(Tb=a\) and \(T^TT=I\)
by expansion using \(K^T=-K\). The entries of \(K\)
have modulus \(O(\eta/l)\), since
\(K=a(b-a)^T-(b-a)a^T\). Therefore both maximum absolute row and
column sums of \(T-I\) are \(O(\eta)\) for small \(\eta\).
Apply this rotation on the left to the normalized first column of
\(\sqrt n\,U\), making that column all ones. Its change to any entry
is \(O(\eta)\) by the row-sum norm. The first row now starts at one
and its remaining \(v\) coordinates have norm \(\sqrt v\) and are
entrywise \(1+O(\eta)\). Apply the transpose of the corresponding
length-\(v\) rotation on the right, fixing the first coordinate.
The column-sum norm bounds this change by \(O(\eta)\) per entry.
The resulting square still has Gram \(nI\), now with an exactly
positive unit border and every entry within \(O(\eta)\) of its
original cropped sign.

Let \(K_0\) be its interior \(v\)-square. Its row and column sums
are \(-1\), and \(K_0K_0^T=nI-J\). Consequently
\((K_0+J/v)/2\) has zero margins and is a \(\sqrt m\)-scaled isometry
on \(\mathbf1^\perp\). The preliminary core \(x_*=(J+K_0)/2\)
has the correct margins and entries in \([-e,1+e]\), where
\(e=\max(0,\max_{ij}(-x_{*,ij}),\max_{ij}(x_{*,ij}-1))=O(\eta)\).
Choose \(t=\mu/(\mu+2e+1/n)\). The convex combination
\(x=(1-t)\mu J+t x_*\) is strictly interior, since
\((1-t)\mu>te\) and \(1-\mu\ge\mu\). It keeps the margins and
\(Y=t(K_0+J/v)/2\). This verifies the claimed common singular value,
including the case of a source already at the exact target order.
