# Symmetric frames of trace zero with descending ternary denominators

At every sufficiently large \(n=4m\) there is a sequence of rational
symmetric matrices \(Y_j\) with
\[
        Y_j^2=nI,\qquad \operatorname{tr}Y_j=0 .
\]
At each step, an orthogonal conjugation lowers the exact common
denominator by a factor of three. Each denominator is a pure power of
three, and the numerator has only odd entries. Applying the left or
the right factor of that conjugation on its own keeps the incoming
denominator. The path may have order \(\log n\) consecutive steps,
with terminal denominator of order \(\sqrt n\).

Each matrix on this path is orthogonally conjugate **over the reals**
to every symmetric Hadamard matrix of order \(n\) and trace zero, if
one exists. Indeed each is symmetric with eigenvalues \(+\sqrt n\)
and \(-\sqrt n\), each of multiplicity \(n/2\). When \(n\) is
nonsquare every symmetric integral square with Gram \(nI\) has trace
zero, since its integral trace is an integer multiple of the
irrational number \(\sqrt n\). The construction supplies real
conjugacy and a rational path between its own states. Finding a
sign matrix in the rational orbit is still open. The symmetric
[short-interval constructions](symmetric_hadamard_orders.md) address
existence at the orders they produce.

## Four-dimensional symmetric blocks

It suffices to construct the path at \(4M\) with \(v_2(M)\) even.
Indeed let \(\tau=1\) if \(v_2(m)\) is even, and \(\tau=2\)
otherwise. Take \(M=m/\tau\). In the second case tensor the finished
path with the symmetric Sylvester matrix of order two and tensor
each change of basis with \(I_2\). This doubles the Gram scale and
preserves trace zero, symmetry and all exact denominators, including
the unilateral ones.

Write \(M=4^l u\) with \(u\) odd. Since \(2u\) is two or six
modulo eight, the three-square theorem gives
\(2u=A^2+B^2+(2d)^2\) with \(A,B\) odd. Take \(A\ge B\ge0\)
and \(d\ge0\). Then
\[
 (a,b,b,c)=2^l\big((A+B)/2,\ d,\ d,\ (A-B)/2\big)
\]
has squared length \(M\). Its sum \(t=a+2b+c\) satisfies
\(\sqrt M\le t\le2\sqrt M\) and has the parity of \(M\).
[Three-square theorem](https://isa-afp.org/entries/Three_Squares.html)

Use real coordinates \(1,i,j,k\) for quaternions and let \(L(z),R(z)\)
denote left and right multiplication. Let \(Q\) be conjugation by
\(i-j\), the signed permutation fixing 1 and sending
\((i,j,k)\) to \((-j,-i,-k)\). Put
\[
 x=a+bi+bj+ck,\quad g=1+i+j+k,\quad F=2L(x)Q,\quad S=L(g)Q .
\]
The involution \(Q\) sends \(x,g\) to \(\bar x,\bar g\), respectively.
Thus \(F,S\) are symmetric, \(F^2=4M I_4\), \(S^2=4I_4\), and
\[
                          FS+SF=4tI_4 .
\]
Both have trace zero. For example the four diagonal entries of
\(L(z)Q\) are \(z_1,z_4,-z_4,-z_1\) in this basis.
Also \(F\) is even integral and \(S\) is a sign matrix.

## The start at a prescribed order

Fix \(0<\epsilon<1\), and take any
\(1\le s\le(1-\epsilon)\log_{36}M\) for sufficiently large \(M\).
Use the scalar vectors \(v_0=(3,1,1,1)^{\mathsf T}\),
\(u_0=(1,-1,-1,-1)^{\mathsf T}\) of the [ternary descent](ternary_frame_descent.md).
Choose the largest multiple \(k\) of \(3^s\) such that
\(4^s k\le M-3\). Write \(b_0=M-4^sk\), so
\(3\le b_0<3+12^s\). Here \(k>0\) for large \(M\).

Let \(H\) be the least power of three such that
\[
       Ht\ge M+(3^s-1)b_0+6\cdot3^s,\qquad h=3^s H .             \tag{1}
\]
Since \(3^s=o(\sqrt M)\) uniformly in this range, \(3^{s+1}=o(H)\).
In particular \(9^s\mid h\). The number
\(N=(ht-12^sk)/9^s\) is an integer at least \(b_0+6\), and
\(N\equiv b_0\bmod2\).

Choose \(b_0\) quaternions \(q_r=z_r+e_r(i-j)\) with \(z_r\) odd
and \(\sum_r N(q_r)=N\), where \(N(q)=q\bar q\) is the quaternion
norm. For this choose \(\nu\in\{0,1,2,3\}\) so
\(N-2\nu\equiv b_0\bmod8\). Put \(e_r=1\) at \(\nu\) positions
and zero elsewhere. Since \(N-2\nu-b_0+3\) is positive and three
modulo eight, represent it by three odd squares. Use these three
entries together with \(b_0-3\) ones for the \(z_r\). Then
\(\sum(z_r^2+2e_r^2)=N\). The two imaginary coordinates in each
padding entry handle the residue modulo eight without an extra
denominator prime.

Let \(V\) be a \(4M\)-by-four matrix in four-square blocks. Each
of \(k\) groups of \(4^s\) indices has blocks given by the entries of
\(v_0^{\otimes s}\) times \(I_4\). On the remaining indices use
\(3^s R(q_r)\). The padding blocks commute with \(F,S\): right
multiplication commutes with left multiplication, and the quaternion
automorphism defining \(Q\) fixes \(q_r\).
In particular, for \(E=I_M\otimes F\), we have \(EV=VF\) and
\(V^{\mathsf T}V=ht I_4\). Start with
\[
                         Y_0=E-VSV^{\mathsf T}/h .
\]
The identities for \(F,S\) give \(Y_0^2=4M I\), and the trace of
the correction vanishes since it equals \(ht\operatorname{tr}(S)/h\).
Every block row of \(V\) has odd row sums, so the correction numerator
is odd everywhere. At a scalar unit site it contains \(S\), an
invertible matrix modulo three. The initial denominator is exactly \(h\).

## Symmetry throughout the descent

Take \(P=R(i+j+k)\). It commutes with \(L(g)\), and \(QP=-PQ\),
since \(Q(i+j+k)=-i-j-k\). Consequently
\[
                          P S P^{\mathsf T}=-3S.                   \tag{2}
\]
At step \(j\) apply the sixteen-coordinate reflection \(H_P\) of
the [packet identity](ternary_frame_descent.md#an-orthogonal-change-on-sixteen-coordinates)
on axis \(j\) in every group, and the identity on the padding. On
the right use its transpose. This orthogonal conjugation keeps \(Y_j\)
symmetric of trace zero and square \(4M I\) exactly.

Write \(V_j\) for the panel with its first \(j\) factors changed
from \(v_0\) to \(u_0\). Padding block \(r\) now equals
\(3^{s-j}R(q_r)(P^{\mathsf T})^j\). The single-axis change sends
\(V_{j-1}\) to \(V_jP\). On a group this is the packet identity;
on the padding it uses \(3I=P^{\mathsf T}P\). Formula (2) gives
\[
             Y_j=E_j-\frac{(-1)^j V_j S V_j^{\mathsf T}}{h/3^j},
                                                                        \tag{3}
\]
where \(E_j\) is the conjugate of \(E\).

On the padding \(E_j=E\). On each group its block is
\[
  E_j=T^{\otimes j}\otimes I_{4^{s-j}}\otimes F,\qquad
              T=(-1)\oplus (I_3-2J_3/3).
\]
In fact the factor \(F\) anticommutes with \(P\), so moving it across
\(H_P\) replaces that reflection by \(H_{-P}\).
Their product is \(T\otimes I_4\), by (4) in the
[descent proof](ternary_frame_descent.md#a-descending-path-far-from-every-integral-square).
The base is even at two and its denominator divides \(3^j\).
Thus the numerator contributed by \(E_j\) at the denominator \(h/3^j\)
is even and zero modulo three. Every row of \(V_j\) has odd sum at
two. Every group retains a scalar unit site, making the numerator
of (3) odd everywhere and nonzero modulo three. Its denominator is
therefore exactly \(h/3^j\).

The incoming height \(h/3^{j-1}\) also absorbs the denominator
of either unilateral change of \(E_{j-1}\), which divides \(3^j\),
with a factor of three to spare. The corresponding one-sided
correction has a submatrix \(\pm PS\) or \(\pm SP^{\mathsf T}\) at
sites whose scalar factors are units before and after the current
step. Neither matrix vanishes modulo three. This proves that each
individual factor keeps the incoming height.

Finally (1) gives
\[
 \frac{M+(3^s-1)b_0+6\cdot3^s}{t}\ \le H
  <3\,\frac{M+(3^s-1)b_0+6\cdot3^s}{t}.
\]
The overhead is \(O(36^s)=o(M)\). In particular
\(\sqrt M/2\le H\le(3+o(1))\sqrt M\); since \(m/2\le M\le m\),
these estimates hold at the square-root scale for every sufficiently
large \(n\). The conjugations have denominator three and no other
prime divides any frame denominator.

The [exact checks](../tests/test_symmetric_ternary_frames.py) cover
the trace and anticommutator identities, the residue adjustment by
quaternion padding, the sign change in (2), and both one-sided heights.

## How far the constructed path stays from signs

The denominator decreases, but the entries of these particular frames
remain far from signs. At step \(j\), including the possible Sylvester
doubling, write \(Y_j=B_j+C_j\) for the transported integral base and
rank correction. The base was integral at step zero. It has row norm
\(\sqrt n\) throughout. Each row of \(T\) has at most three nonzero
entries, so each row of \(B_j\) has at most \(w=4\tau 3^j\) nonzero
entries. Before doubling the correction has four nonzero singular
values, each \(2t\), since \(V^{\mathsf T}V=htI_4\) initially.
Orthogonal conjugation preserves them. Tensoring with the Sylvester
matrix scales the Frobenius norm by \(\tau\), so
\(\|C_j\|_F=4\tau t\le4\sqrt{\tau n}\).

The squared distance to the nearest sign matrix is
\(2(n^2-\sum_{il}|(Y_j)_{il}|)\). Apply Cauchy–Schwarz to each
row of the base and to all entries of the correction. This gives
\[
 \min_{R_{il}=\pm1}\|Y_j-R\|_F^2
 \ \ge\ 2n^2\left(1-\sqrt{w/n}-4\sqrt{\tau/n}\right).
\]
Here \(w=o(n)\). The squared distance is therefore
\((2-o(1))n^2\) uniformly over the whole path, including its smallest
denominator. The same calculation gives a necessary condition on
any continuation \(U Y_j W\) by orthogonal changes of basis.
If a row of \(U\) has at most \(a\) nonzero entries and a row of
\(W\) has at most \(b\), with both bounds holding for every row,
then each row of \(U B_j W\) has support at most \(awb\). The
correction retains its Frobenius norm. To come within a bounded
Frobenius distance of a sign matrix thus requires
\(awb\ge(1-O(n^{-1/2}))n\). A continuation must mix a growing
number of coordinates even if it seeks only a rounding that can
be repaired.

## A stopping test on this orbit

Let \(\mathcal O_n\) be the real orthogonal conjugacy class just
constructed. At a fixed order its members can all be approximated by
conjugating the starting matrix with rotations over \(\mathbb Z[1/3]\).
Indeed such rotations are dense in \(SO(n)\), even when required to
equal the identity modulo four. An orthogonal conjugating matrix of
determinant \(-1\) can be composed with a reflection in an eigenvector
of the starting matrix to obtain determinant one and the same image.
This density statement controls the real distance. It gives no bound
on the new denominator.
[Proof of density](theta_residue_lift.md#real-density-with-the-entire-source-residue-fixed)

Here is a finite criterion for when the real orbit contains a sign
matrix. For a symmetric sign matrix \(R\), write its eigenvalues in
decreasing order and put
\[
 \Phi(R)=\sum_{i=1}^{n/2}\lambda_i(R)-
       \sum_{i=n/2+1}^{n}\lambda_i(R),\qquad
 b_n=\bigl(\sqrt{n+4\sqrt{n-2}}-\sqrt n\bigr)^2 .
\]
For \(n\ge64\), if even one such \(R\) satisfies
\[
                   n\sqrt n-\Phi(R)<\frac{b_n}{2\sqrt n},
\]
then a symmetric sign matrix in \(\mathcal O_n\) can be recovered
from \(R\) by changing at most one diagonal entry. Conversely any sign
matrix in the orbit attains \(\Phi(R)=n\sqrt n\). This leaves a concrete
estimate to prove. The permitted deficit is asymptotic to
\(2/\sqrt n\).

To prove the criterion, write a member of the orbit as
\(Y=\sqrt n(2P-I)\) for a rank-\(n/2\) orthogonal projector \(P\).
In an eigenbasis of \(R\), the diagonal of \(P\) has entries in
\([0,1]\) summing to \(n/2\). Hence \(\operatorname{tr}(PR)\)
is largest when \(P\) projects onto the top half of the eigenspaces,
counted with multiplicity. Expanding the squared distance now gives
\[
 D=\min_{Y\in\mathcal O_n}\|R-Y\|_F^2
   =2n^2-2\sqrt n\,\Phi(R).
\]
At a minimizer the Gram defect obeys
\(\|R^2-nI\|_F\le2\sqrt{nD}+D\). The hypothesis \(D<b_n\)
therefore gives \(\|R^2-nI\|_F^2<16(n-2)\). The one-entry
repair theorem shows that \(R\) is Hadamard or has a unique one-entry
repair to a Hadamard matrix \(H\). Transposition preserves \(R\)
and takes a repair to another repair. Uniqueness forces the changed
entry to lie on the diagonal, so \(H\) is symmetric.
[One-entry repair and uniqueness](signed_gram_threshold.md#exact-finish-and-probabilistic-consequence) ·
[Energy gap up to the two-entry threshold](signed_gram_threshold.md#the-gap-above-a-one-entry-error)

Finally \(\|H-Y\|_F\le2+\sqrt D<4\), since \(b_n<4\).
If the multiplicities of \(+\sqrt n\) in \(H\) and \(Y\) differed,
one positive eigenspace would meet the other's negative eigenspace
in a nonzero vector. That would give \(\|H-Y\|_{\rm op}\ge2\sqrt n\).
Thus \(H\) has the required multiplicities and belongs to the orbit.

## Approximating all the entries at a prescribed order

For every sufficiently large multiple of four \(n\), the same starting
matrix has a conjugate \(X\) over \(\mathbb Z[1/3]\) with
\[
 X=X^{\mathsf T},\quad X^2=nI,\quad \operatorname{tr}X=0,\qquad
 \max_{i,j}\bigl||X_{ij}|-1\bigr|\le n^{-1/2+o(1)} .
\]
Its common numerator is odd everywhere. Thus exact orthogonality and
uniform approximation to the two signs hold at the prescribed order.
The size of the denominator in this approximation is uncontrolled.
Banica, Nechita and Schlenker give polar formulas for complementary
submatrices of a Hadamard matrix and conditions for the polar factor
to retain the cropped signs. Here we require a symmetric matrix of
prescribed inertia at every sufficiently large admissible order, and
take its approximants in a fixed rational conjugacy class.
[Banica, Nechita and Schlenker](https://arxiv.org/abs/1311.0764)

Use the symmetric-order corollary of the short-interval manuscript,
which supplies a symmetric Hadamard matrix at order \(2^e q\) for
each positive odd \(q\), with \(e\le2^{O(3^{\log^*q})}\). Choose
an integer \(E\le 2^{O(3^{\log^*n})}\) at least one larger than every
required exponent for \(q\le n\). Let \(N\) be the first multiple
of \(2^E\) strictly above \(n\). Its odd part is at most \(n\) for
large \(n\). At least one doubling by the symmetric Sylvester matrix
is available, so the resulting symmetric Hadamard matrix of order
\(N\) has trace zero. Write \(d=N-n\). Then \(d\) is even and
\(0<d\le2^E=n^{o(1)}\).
[Symmetric-order bound in the manuscript](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Delete the same \(d\) rows and columns and write the full matrix as
\[
                  \begin{pmatrix}A&B\\ B^{\mathsf T}&D\end{pmatrix}.
\]
Its square is \(NI\), giving
\(B^{\mathsf T}B=NI_d-D^2\) and \(AB=-BD\).
Since \(\|D\|_{\rm op}\le d<\sqrt N\), we may put
\(K=B(NI_d-D^2)^{-1/2}\). Its columns are orthonormal,
\(AK=-KD\), and each row of \(K\) has squared norm at most
\(d/(N-d^2)\). The eigenvalues of \(A\) off the column space of
\(K\) are \(\pm\sqrt N\) by \(A^2=NI_n-BB^{\mathsf T}\).
They have equal multiplicity because \(\operatorname{tr}A=-\operatorname{tr}D\)
and the restriction to the column space already has trace
\(-\operatorname{tr}D\).

Set \(\alpha=\sqrt{n/N}\), and choose a symmetric involution \(J\)
with \(d/2\) positive and \(d/2\) negative eigenvalues, for instance
the diagonal matrix with these signs. Define
\[
               Y=\alpha A+K(\sqrt n\,J+\alpha D)K^{\mathsf T}.
\]
On the column space of \(K\) the new matrix acts as \(\sqrt n\,J\).
On its orthogonal complement it acts as \(\alpha A\). Thus
\(Y\in\mathcal O_n\). The row norm bound for \(K\) gives, entry by entry,
\[
   |Y_{ij}-A_{ij}|\le 1-\alpha+
               \frac{d(\sqrt n+d)}{N-d^2}
               \le (1+o(1))\frac d{\sqrt n}.
\]
The density result above permits approximation of \(Y\) in every
entry to accuracy \(1/n\) by a conjugate \(X\) over \(\mathbb Z[1/3]\),
using a rotation congruent to the identity modulo four. This preserves
odd numerators and yields the claimed estimate. The nearest signs are
exactly the entries of \(A\). Because \(n-d>0\), the crop has an
eigenvalue of absolute value \(\sqrt N>\sqrt n\), so its square
differs from \(nI\).

One can also compute what the deletion costs in Frobenius distance.
The middle \(d\) eigenvalues of \(A\) are those of \(-D\), so
\(\Phi(A)=(n-d)\sqrt N+\Phi(D)\) in the notation of the stopping test
(where \(\Phi(D)\) splits the \(d\) eigenvalues in half). Cauchy–Schwarz
gives \(0\le \Phi(D)\le d^{3/2}\). Consequently
\[
 \min_{Z\in\mathcal O_n}\|A-Z\|_F^2
 =2n^2-2\sqrt n\bigl((n-d)\sqrt{n+d}+\Phi(D)\bigr)
 =nd+O\bigl(d^2+\sqrt n\,d^{3/2}\bigr).
\]
The minimizing \(Y\) is obtained by taking \(J\) positive on the
eigenvectors for the top half of the eigenvalues of \(-D\), and
negative on the rest. Thus the entrywise estimate holds even at
the Frobenius minimizer. The squared minimum is \((1+o(1))nd\),
while the stopping criterion requires a squared distance below
\(b_n<4\). Dividing the Frobenius norm by \(n\) also shows that at
least one entry differs from the prescribed crop sign by
\((1-o(1))\sqrt{d/n}\) or more, for every matrix on the orbit.
Thus the exponent \(-1/2\) in the entrywise estimate already has
the correct order on a logarithmic scale for this sign pattern.
