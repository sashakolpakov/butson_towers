# Probability of rounding from a cropped starting matrix

The deterministic decrease of continuous Gram energy has a limitation.
Start the prescribed-clock martingale from the interior frame made by
deleting \(d\ge1\) rows and columns. For this control, the probability
that *any* state up to its first stop rounds to a Hadamard matrix is at
most \(\exp(-c n^{3/2})\), for an absolute \(c>0\) and all sufficiently
large orders. In fact the rounded signs usually stay at the original
crop for the entire time. The argument applies to any extension with
the same bound on the covariance and the same clock. A later stage
with drift or with more concentrated covariance requires its own
analysis. [Prescribed clock and covariance](isotropic_tangent_noise.md)

## Where an exact rounding would have to go

Write \(n=4m\), \(N=n+d\), and partition the initial sign square as
\[
                \begin{pmatrix}A&B\\ C&S\end{pmatrix},
\]
where \(A\) is the \(n\)-square crop. Retain the normalized row and
column in \(A\). Use either an exact order-\(N\) source or the
approximate packet in the [starting construction](approximate_packet_energy.md).
Here \(1\le d=n^{o(1)}\), both full Gram errors have operator norm
\(o(n)\), and each full row and column has nonzero inner product with
at most \(D=n^{1/4+o(1)}\) other lines of the same kind. For an exact
source \(D=0\). In the packet construction one can take the next
strictly larger multiple of the packet width, also when the unshifted
width divides \(n\). Its required width bound holds uniformly for the
corresponding \(q\asymp n/M\) by choosing the original absolute
constant in \(M=2^{\lceil C(1+\log\log n)^2\rceil}\) large enough.
This gives positive crops at every sufficiently large target order.

We record three necessary properties of an arbitrary real sign
Hadamard matrix \(H\) of order \(n\), conditionally on its existence.
Let \(k\) be its Hamming distance from \(A\) and \(a_i,c_j\) the
numbers of changed entries in row \(i\) and column \(j\). Uniformly,
\[
 k\ge (1-o(1))\,nd/4,\qquad
 \sum_i a_i^2,\ \sum_j c_j^2\ \ge (1-o(1))\, n^2/4.             \tag{1}
\]
Indeed, \(B^TB=NI_d-S^TS+o_{\rm op}(n)\) and \(\|S\|_{\rm op}\le d\).
Consequently \(B\) has rank \(d\), with all singular values
\((1+o(1))\sqrt n\). If \(P\) projects onto its range,
\[
 \|PA\|_{\rm op}=o(\sqrt n),\qquad \|PH\|_F=\sqrt{nd}.
\]
The first estimate follows by compressing
\(AA^T=NI_n-BB^T+o_{\rm op}(n)\). The reverse triangle inequality
for the Frobenius norm gives the bound on \(k=\|H-A\|_F^2/4\).
For the column counts, \(\|B^T H\|_F=n\sqrt d\), whereas
\(\|B^TA\|_F\le\|B\|_{\rm op}\sqrt d\,\|PA\|_{\rm op}
=o(n\sqrt d)\). Each entry in column \(j\) of \(B^T(H-A)\) has
modulus at most \(2c_j\). Squaring and summing proves (1) on columns.
Transpose the argument using \(C\) for the row counts. In particular,
a change using only \(O(nd)\) cells would require a line with
\(\Omega(n/d)\) edits on *each* axis.

Before any edits the probability of a failed inner product in \(A\)
is at least \((1-o(1))/d\) on either axis, with a uniformly chosen
ordered pair of distinct lines. For rows, sum
\((B_i\cdot B_j)^2\) over all \(i,j\). The result is
\(\operatorname{tr}((B^TB)^2)=(1+o(1))n^2d\). Discard the diagonals
and the pairs with a nonzero full-source dot product, at total cost
at most \(n(D+1)d^2=o(n^2d)\). On the other pairs
\(A_i\cdot A_j=-B_i\cdot B_j\), of modulus at most \(d\).
The number of failures follows by division by \(d^2\).
The proof on columns uses \(CC^T\).

## The martingale estimate

Let \(v=n-1,\ h=n-2\). The initial core \(x_0\) is uniformly
\(o(1)\) from the bits of the core of \(A\). Its centered Gram scale
\(s_0^2\) satisfies \(m-s_0^2=O((d+1)\sqrt n)\), by the
[crop and border correction](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values).
The clock increases this scale at unit speed. Feasibility therefore
limits the total running time to \(T=m-s_0^2\). Allow stopping earlier
and hold the matrix fixed after its stop. For any fixed unit
Frobenius direction \(V\), the scalar martingale
\(\langle V,x_t-x_0\rangle_F\) has quadratic variation at most
\(3T/(h-1)\). The exponential maximal inequality gives
\[
 \Pr\left(\sup_{t\le T}\langle V,x_t-x_0\rangle_F\ge u\right)
                 \le \exp[-(h-1)u^2/(6T)] .                       \tag{2}
\]
If any one rounded sign changes, a cell travels at least \(1/3\)
for large \(n\). A union bound in (2) shows that the probability of
even one change is at most \(2v^2\exp[-(h-1)/(54T)]\).
Consequently the failed-pair probability for the rounded state is
at least \((1-o(1))/d\) on either axis at *any* observation time up
to this stop, using a fresh uniformly chosen pair given the matrix.

The contact stop itself typically occurs far above the rounding
cutoff. To see this, let \(Y(x)\) have normalized sign border and
interior \(2x-J\). On the interior contrast space its singular values
are \(2s\), where \(s^2=s_0^2+t\) during live time. On the span of the
border vector and the normalized all-ones core vector its matrix is
\(\left(\begin{smallmatrix}1&\sqrt v\\ \sqrt v&-1\end{smallmatrix}\right)\).
Hence \(\sigma_{\min}(Y(x))=2s\). If the nearest signs still give
\(A\), write \(\alpha\) for the largest core distance to its nearest
bit. The sum of these distances on each line is at most
\(b(t)/(1-\alpha)\), since \(z(1-z)=u(1-u)\) for \(u=\min(z,1-z)\).
The maximum absolute row and column sums bound the operator norm, so
\[
   2s-\sigma_{\min}(A)\le\|Y(x)-A\|_{\rm op}
                              \le 2b(t)/(1-\alpha).
\]
The compression argument gives \(\sigma_{\min}(A)=o(\sqrt n)\).
Thus even a deterministic path with \(s\ge s_0\) that rounds to this
crop has \(b(t)\ge(1/4-o(1))\sqrt n\). For the martingale, apply (2)
to every cell with \(u=\sqrt{C T\log n/n}=o(1)\).
For any fixed \(L>0\) a sufficiently large \(C=C_L\) gives,
with probability \(1-O(n^{-L})\), the original signs and
\(\alpha=o(1)\) simultaneously at every time up to the stop. On
this event the terminal common deficit still satisfies
\[
                         b(\tau)\ge (1/2-o(1))\sqrt n .
\]

For a Hadamard rounding, choose \(K=\lfloor nd/8\rfloor\). By (1),
at least \(K\) core entries would have crossed their midpoints at the
same observation time. The normalized border is fixed. For one of
at most \(2^K\binom{v^2}{K}\) choices of directions \(V\), supported
on those cells with values \(\pm1/\sqrt K\), the displacement is at
least \(\sqrt K/3\). By (2),
\[
 \Pr(\text{some state rounds to a Hadamard matrix})
 \le \exp\!\left[K\log(2\mathrm e v^2/K)-(h-1)K/(54T)\right].
\]
The positive term is \(O(nd\log n)=o(n^{3/2})\), and the negative
term has magnitude at least \(c_0 n^{3/2}\), since \(d\ge1\).
This proves the asserted bound, including the scheduled \(11/20\)
rounding time if it is reached. It also bounds the probability of a
fortunate rounding at a larger deficit.
