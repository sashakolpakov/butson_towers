# How close can a sign matrix come to the prescribed orthogonal map?

Let \(H\) be the real Hadamard matrix of order \(h=n+d\) from the
[prescribed-corner theorem](prescribed_hadamard_corner.md). Write its
blocks as \(A,B,C,D\), with \(A\) of order \(n\) and \(DD^{\mathsf T}=dI\).
These choices exist for every sufficiently large multiple of four.
Here \(d\to\infty\), \(d=(\log n)^{o(1)}\), and the projective sign
patterns in the rows of \(B\) and columns of \(C\) have uniform relative
counting error \(\delta=n^{-1/8+o(1)}\). Let \(W\) be the integral
quaternion matrix from that construction, with \(W^{\mathsf T}W=nI\).

The real map that repairs the two panels and preserves the action of
the crop on their orthogonal complements is
\[
       A_* = A+J,\qquad J=B(W+D^{\mathsf T})C/n .
\]
Its singular values on the two summands are \(\sqrt n\) and \(\sqrt h\).
Multiplying the second summand by \(\sqrt{n/h}\) gives a real matrix
\(U\) satisfying \(U^{\mathsf T}U=nI\) and
\(\|U-A_*\|_{\rm op}=\sqrt h-\sqrt n\).

At every such order we can estimate both the edit cost and the
attainable accuracy for this particular \(U\). Distance counts entries
that differ from \(A\).

1. For \(n^{-1/5}\le\epsilon\le\epsilon_0\), where \(\epsilon_0>0\)
   is a sufficiently small absolute constant, the least distance of a
   sign matrix \(X\) satisfying \(\|X-U\|_{\rm op}\le\epsilon\sqrt n\)
   has order
   \[
       n^{3/2}\min\{\sqrt d,\log(1/\epsilon)\}.
   \]
2. For each fixed \(1/4<\alpha<1/2\), at tolerance
   \(\|X-U\|_{\rm op}\le n^\alpha\) the minimum is
   \[
               (1/\sqrt{2\pi}+o(1))n^{3/2}\sqrt d.                 \tag{1}
   \]
   A sign matrix with that leading cost attains error \(n^{1/4+o(1)}\)
   and satisfies both panel equations below.
   Even allowing arbitrary edit cost, every sign matrix has
   \[
       \|X-U\|_{\rm op}\ge
           (2(2\pi)^{-1/4}-o(1))n^{1/4}d^{1/4}.                    \tag{2}
   \]

   Over all sign matrices the optimal error is \(\Theta((nd)^{1/4})\).
   Independent rounding attains this scale and (1)'s edit cost
   simultaneously with probability tending to one.

The constructions for the two edit bounds enforce \(XC^{\mathsf T}=BW\)
and \(B^{\mathsf T}X=WC\). The lower bounds apply without either
restriction. An exact Hadamard matrix could act differently on the
complementary space, so (2) measures a limitation of rounding this
specific real map.

## A bounded test for small relative errors

Put \(O=W/\sqrt n\). It is a sum \(\sum_{l=1}^4 a_l S_l\) of signed
permutations from the four quaternion units, with \(\sum a_l^2=1\).
They are mutually orthogonal for the Frobenius product. Choose one,
adjusting its sign, so that \(\operatorname{tr}(OS^{\mathsf T})/d=a
\ge 1/2\). Write \(b_i\) for row \(i\) of \(B\) as a column vector
and \(c_j\) for column \(j\) of \(C\). For an odd \(r\), take
\[
    K_{ij}=p_r(b_i^{\mathsf T}S c_j/d),\qquad
    p_r(x)=\sin(r\arcsin x)=(-1)^{(r-1)/2}T_r(x).
\]
Thus \(|K_{ij}|\le1\). Its nuclear norm is at most \(n(1+\sqrt2)^r\).
Indeed, each monomial in the entries of \(b_i\circ S c_j\) is a
rank-one matrix of signs with nuclear norm \(n\). In the Walsh expansion
the coordinate average has coefficient absolute sum one. This sum is
submultiplicative, and the Chebyshev recurrence bounds it by
\((1+\sqrt2)^r\) for \(T_r\) of that average.

For independent uniform sign patterns \(b,c\), set \(x=b\circ Sc\).
Conditional on \(x\), the vector \(b\) is still uniform. Averaging
first over \(b\) removes all off-diagonal terms of \(OS^{\mathsf T}\)
in \(b^{\mathsf T}Oc\). Then symmetry in the coordinates of \(x\) gives
\[
  \mathbb E[(b^{\mathsf T}Oc)p_r(b^{\mathsf T}Sc/d)]
       =a\,\mathbb E[T p_r(T/d)],\qquad T=\sum_{s=1}^d x_s .
\]
The product on the left is invariant under either overall sign switch,
so the actual panel average differs by \(O(\delta d)\). The elementary
bound \(|p_r(x)-rx|\le 2r^3|x|^3\) follows from
\(|\sin t-t|\le |t|^3/6\) and the positive Taylor coefficients of
\(\arcsin x\) on \([0,1]\). Since \(\mathbb ET^2=d\) and
\(\mathbb ET^4=3d^2-2d\), we get
\(\mathbb E[T p_r(T/d)]\ge r-6r^3/d\).

Writing \(k=\operatorname{dist}(X,A)\), we have
\(2k\ge\langle X-A,K\rangle\). Pair \(X-A=(X-A_*)+J\) with \(K\).
The term from \(BD^{\mathsf T}C/n\) costs at most \(nd^{3/2}\).
Consequently
\[
 \frac{2k}{n^{3/2}}
 \ge a(r-6r^3/d)-O(\delta d+d^{3/2}/\sqrt n)
      - (1+\sqrt2)^r\,\frac{\|X-A_*\|_{\rm op}}{\sqrt n}.
\]
Choose \(r\) odd of size a sufficiently small constant times
\(\min\{\sqrt d,\log(1/\epsilon)\}\). Then the first term exceeds
\(r/4\) and the last is smaller than \(r/8\) for all large \(n\),
using the stated upper bound on \(\epsilon_0\). This proves the first
lower bound. For its upper bound take the odd-degree kernel in the
[two-panel construction](sparse_panel_transport.md) with degree a
large enough constant times \(\log(1/\epsilon)\), or use its linear
kernel as soon as that cost exceeds \(\sqrt d\). The rounding error
\(n^{1/4+o(1)}\) is \(o(\epsilon\sqrt n)\) throughout the stated range.

## Fine accuracy tests the full absolute sum

Orient all signatures to have positive first entry by switching rows
and columns. The sums and distances used here are invariant under these
switches. The matrix \(K_{ij}=\operatorname{sgn}(J_{ij})\), with value
zero at zero, has at most \(G=2^{d-1}\) different rows. It therefore
has nuclear norm at most \(n\sqrt G\). Duality now gives
\[
 2k\ge \sum_{ij}|J_{ij}|-n\sqrt G\,\|X-A_*\|_{\rm op}.             \tag{3}
\]
If \(\|X-U\|_{\rm op}\le n^\alpha\), the last term is
\(O(n^{1+\alpha+o(1)})=o(n^{3/2})\).

To evaluate the first term, fix a sign vector \(c\). The coefficients
of \(Oc\) have squared sum \(d\) and magnitude at most
\(\sum_l|a_l|\le2\). For a uniform \(b\), the sum
\(b^{\mathsf T}Oc/\sqrt d\) tends in law to a standard normal, uniformly
in this choice of \(c\) and of the quaternion. Indeed for fixed \(t\)
its characteristic function is \(\prod_j\cos(t(Oc)_j/\sqrt d)\);
the logarithm equals \(-t^2/2+O(t^4/d)\). The normalized second moment
is one, so truncation gives convergence of the absolute first moment
to \(\sqrt{2/\pi}\). The absolute product is projectively invariant.
The relative counting error on the two panels changes its average by
a factor \(1+O(\delta)\). Adding the corner term, whose absolute sum
is at most \(nd^{3/2}\), yields
\[
         \sum_{ij}|J_{ij}|
            =(\sqrt{2/\pi}+o(1))n^{3/2}\sqrt d.                    \tag{4}
\]

For the upper bound use the linear kernel in the two-panel proof.
Its initial cube-valued mean is \(A+J-A\circ|J|\), with fractional
edit cost \((\sum|J_{ij}|-\langle A,J\rangle)/2\). On each of the
\(G^2\) signature rectangles \(J\) is constant, and the sum of the
donor signs on a rectangle of size \(u\times v\) is at most
\(\sqrt{huv}\) in magnitude. Thus
\(|\langle A,J\rangle|\le Gn\sqrt h\,\|J\|_{\max}=n^{1+o(1)}\).
The inward displacement, projections and adjustment to integer block
margins in that proof add \(O(n^{3/2})\) to the cost. In fact the
uniform displacement \(2A/\sqrt n\) contributes \(n^{3/2}\), and the
row and column displacements contribute \(n^{1+o(1)}\) using the
bounds on their sums. The linear kernel has no higher-degree
projection term. The fixed-margin rounding preserves the adjusted
mean, satisfies the panel equations, and has operator error
\(n^{1/4+o(1)}\) with probability at least \(1-n^{-2}\). Conditional
expectation on this event increases the cost upper bound by at most
\((1-n^{-2})^{-1}\). This gives a sign matrix attaining (1).
[Projection and rounding estimates](sparse_panel_transport.md#preserving-both-panel-equations-inside-the-sign-cube)

Finally \(\|J\|_F=\|W+D^{\mathsf T}\|_F\le\sqrt{nd}+d\)
since the panel inclusions divided by \(\sqrt n\) are isometries.
For \(\|X-U\|_{\rm op}\le n^{1/3}\), the reverse triangle inequality
and (1)'s lower bound give
\[
 \sqrt n\,\|X-A_*\|_{\rm op}
      \ge \|X-A\|_F-\|J\|_F=2\sqrt k-\|J\|_F .
\]
This proves (2). If \(\|X-U\|_{\rm op}>n^{1/3}\), (2) already holds.

The same estimate describes the motion an exact solution would require.
Fix \(K>0\) and suppose \(\|X-U\|_{\rm op}\le K(nd)^{1/4}\). The
preceding lower bound on \(k\) gives
\(\|X-U\|_F^2\ge (4/\sqrt{2\pi}-o(1))n^{3/2}\sqrt d\), since the
Frobenius distance between \(U\) and \(A_*\) is at most
\(\sqrt n(\sqrt h-\sqrt n)\). Each squared singular value of \(X-U\)
is at most \(K^2\sqrt{nd}\). Summing them shows that a positive
fraction, depending only on \(K\), are at least a positive constant
times \(\sqrt{nd}\). If \(X\) is Hadamard, then \(R=U^{\mathsf T}X/n\)
is orthogonal and these singular values of \(X-U\) are
\(\sqrt n\,|e^{i\theta}-1|\) for eigenangles \(\theta\) of \(R\).
Thus tracking \(U\) this closely while reaching an exact matrix would
require motion through angles of order \((d/n)^{1/4}\) in a positive
fraction of the dimensions.

## The attainable error with independent signs

Set \(M=A+J-A\circ|J|\) and choose independent signs with these
means. The means lie in the cube since
\(\|J\|_{\max}\le d/\sqrt n+d^{3/2}/n=o(1)\).
The bias from \(A_*\) is \(A\circ|J|\), whose operator norm is at most
\(G\sqrt h\|J\|_{\max}=n^{o(1)}\). Indeed each signature block has
norm at most \(\sqrt h\|J\|_{\max}\), and the matrix of these block
bounds has norm at most \(G\) times its largest entry.

For every row and column, the sum of \(|J_{ij}|\) is
\(O(\sqrt{nd})\). For example the Euclidean norm of row \(i\) is
\(\|b_i^{\mathsf T}(W+D^{\mathsf T})\|_2/\sqrt n
\le\sqrt d(1+\sqrt{d/n})\), using \(CC^{\mathsf T}=nI\). The
variance of each rounded entry is at most \(4|J_{ij}|\). Thus in
the symmetric dilation of \(X-M\) the largest row variance sum is
\(O(\sqrt{nd})\), and the entries above the diagonal are independent,
centered and bounded by two. The bounded-entry norm inequality gives
\(\|X-M\|_{\rm op}=O((nd)^{1/4}+\sqrt{\log n})\) with probability at
least \(1-n^{-2}\). [Bandeira and van Handel, Corollary 3.12 and Remark 3.13](https://arxiv.org/pdf/1408.6185#page=21)

The expected edit count is
\((\sum|J_{ij}|-\langle A,J\rangle)/2\), with the leading term in
(1). The count is a sum of independent indicators and its variance
is at most its expectation, so its relative deviation tends to zero
in probability. This proves the upper bound matching (2) in order
of magnitude. For this independent rounding the two exact panel
equations were imposed only on \(A_*\).
