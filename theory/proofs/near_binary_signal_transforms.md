# Hadamard signal gain in every dimension

A real Hadamard transform measures \(n\) amplitudes in \(n\) channels
with coefficients of magnitude one. Its transpose divided by \(n\)
recovers the input, and a disturbance of Euclidean size \(r\) in the
measurements produces reconstruction error exactly \(r/\sqrt n\).
Which of these properties can be had at an arbitrary prescribed \(n\)?

Orthonormal transforms already exist in every dimension. The specific
requirement here is that every coefficient be real and use nearly the
full allowed amplitude, while the total signal energy and the number of
measurements agree with the Hadamard benchmark.
If complex coefficients are available, the discrete Fourier transform
already has constant coefficient magnitude and exact orthogonality at
every width. The construction below uses only real arithmetic.

**Every dimension admits a square, exactly orthogonal transform at
Hadamard gain whose coefficients approach the two values \(-1,+1\)
uniformly as \(n\) grows.** More precisely, one can choose real
\(n\)-by-\(n\) matrices \(W_n\) such that
\[
     W_n^\mathsf T W_n=nI,\qquad
     \delta_n:=\max_{ij}\big||W_{n,ij}|-1\big|
                       \le n^{-1/2+o(1)}.
\]
Consequently every input, every pairwise distance and every Euclidean
reconstruction error have exactly the ideal gain. A hard peak limit of
one is handled by scaling the whole matrix down once. This costs at
most \(1+O(n^{-1/2+o(1)})\) in noise variance. The exponent \(1/2\)
for the two-sided coefficient deviation is forced already at odd orders.

If the hardware allows several calibrated magnitudes, even a short
list suffices for decisions on the entire recovered signal. Take a
donor \(d\) rows above the requested width \(n\). A fixed transform
using at most \(d+1\) magnitudes has Gaussian decision error within
\(O(d/\sqrt n)\) of ideal for every loss in \([0,1]\), at the same
total energy. Here decision error means the absolute difference in
expected loss for the same rule and signal. The short-interval donors
give this guarantee at all sufficiently large widths, with fast
encoding and decoding. [Finite-level transform and proof](#how-many-calibrated-coefficient-levels-suffice)

There is also a way to keep every coefficient exactly \(+1\) or \(-1\)
and use exactly \(n\) measurements. For each acquisition, randomly
permute the input labels and independently reverse their signs before
applying a fixed square design. Undo this assignment in the ordinary
least-squares decoder. In independent Gaussian read noise of variance
\(\sigma^2\), the law of the entire returned vector approaches
\(\mathcal N(x,\sigma^2 I/n)\) in total variation, uniformly over all
inputs \(x\). This is the noise law an ideal Hadamard acquisition would
give. Thus any decision rule with loss between zero and one has a
vanishing additive risk difference, even if it acts jointly on all
\(n\) coordinates. The guarantee averages over the input assignment
for a single acquisition. [Proof and acquisition protocol](square_sign_gaussian_law.md)

## The square transform

Take an order \(h=n+d\) Hadamard matrix. For \(d=0\) use the matrix
itself. Otherwise divide by \(\sqrt h\) and write its blocks as
\(\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)\), with
\(A\) of size \(d<\sqrt h\). Put
\[
       U=D+C(I-A)^{-1}B,\qquad W=\sqrt n\,U .
\]
Given \(z\), solve \(u=Au+Bz\). Orthogonality of the source gives
\(\|(u,z)\|=\|(u,Uz)\|\), proving \(U^\mathsf TU=I\). Each
row of \(C\) and column of \(B\) has norm \(\sqrt{d/h}\). Since
\(\|A\|_2\le d/\sqrt h\), the inverse exists and the correction to any
one entry of \(D\) has magnitude at most \(d/(h-d\sqrt h)\).
In particular, the distance from \(W_{ij}\) to the original sign
\(\sqrt h D_{ij}\) is at most
\[
          1-\sqrt{n/h}+\sqrt{n/h}\,\frac{d}{\sqrt h-d}.
\]
Our nearby-order theorem gives \(d\le 2^{C3^{\log^*n}}=n^{o(1)}\)
at every sufficiently large integer \(n\). At the finitely many smaller
widths any orthogonal basis scaled by \(\sqrt n\) supplies the
nonasymptotic Gram equality. Another consequence of the formula is that
at most \(2^{2d+1}\) distinct coefficient values occur, since only the
old sign, one \(d\)-entry row of \(C\) and one \(d\)-entry column of
\(B\) enter an output coefficient. This is a bound on the number of
levels, independent of their calibration precision. [Nearby-order theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)
· [Submatrix orthogonalization, Alexeev, Jasper and Mixon](https://arxiv.org/html/2511.14653v2#S2)
· [Two-sided estimates for up to three deleted coordinates, Kumar, Kumar and Maitra](https://arxiv.org/html/2507.07028v1#S3)

For an arbitrary square \(W\) with this Gram, round it entrywise to
signs \(S\), choosing either sign at a zero. Write \(E=S-W\). Then
\(\|E\|_F\le n\delta_n\), where here \(\delta_n\) is the deviation of
this particular \(W\). Expanding the row Gram gives
\[
    \|SS^\mathsf T-nI\|_F\le 2\sqrt n\,\|E\|_F+\|E\|_F^2 .
\]
At odd \(n>1\) the left side is at least \(\sqrt{n(n-1)}\), because
every distinct pair of sign rows has odd inner product. At
\(n\equiv2\bmod4,\ n>2\), split the rows by the parity of the number
of negative entries. Within either class an inner product is two
modulo four. There are at least \(n(n-2)/2\) ordered pairs of distinct
rows in the same class, giving a lower bound \(\sqrt{2n(n-2)}\).
Thus the maximum distance to the two signs is at least \(c/\sqrt n\)
in both ranges. This lower bound concerns closeness of **all**
coefficient magnitudes to one. A bound only on the largest entry
permits some coefficients to be small or zero. [Earlier flatness criterion, Jaming and Matolcsi](https://arxiv.org/abs/1505.03668)
· [Sharp lower constants along subsequences](entrywise_orthogonal_rounding.md#sharp-constants-for-two-sided-flatness)

### How the donor distance controls binary rounding

Suppose the donor has order \(h=n+d\), where \(1\le d=o(\sqrt n)\).
With probability at least \(1-(2n)^{-2}\), independent sign rounding
of the repaired orthogonal transform gives a square sign matrix \(S\)
with
\[
 \kappa(S)-1=O\!\left(n^{-1/4}\sqrt d+\sqrt{\log n/n}\right).
\]
The probability concerns building the matrix once. After construction
the same matrix can be used for every signal. At \(d=0\) use the donor.

Indeed the block estimate above gives \(\max_{ij}|U_{ij}|\le
1/(\sqrt h-d)\). Let \(a=1/\max_{ij}|U_{ij}|\) and independently
choose each sign with mean \(aU_{ij}\). Every row and every column of
\(U\) has squared norm one. Thus in the centered matrix \(E=S-aU\)
the sum of the entry variances along each row or column is exactly
\(n-a^2\le 2d\sqrt h-d^2-d\). Each entry has magnitude at most two.
Apply the bounded-entry norm estimate of Bandeira and van Handel to
the symmetric matrix with diagonal blocks zero and off-diagonal blocks
\(E,E^{\mathsf T}\). Its upper triangular entries are independent,
and its norm is \(\|E\|_2\). Their centered-entry estimate gives
\(\|E\|_2\le C(\sqrt{n-a^2}+\sqrt{\log(2n)})\) with the probability
claimed above. Every singular value of \(S\) lies between
\(a-\|E\|_2\) and \(a+\|E\|_2\). Since \(a\sim\sqrt n\), the
condition number bound follows.
[Orthogonal repair and independent rounding, Alexeev, Jasper and Mixon](https://arxiv.org/html/2511.14653v2#S2) ·
[Centered-entry estimate, Remark 3.13](https://arxiv.org/pdf/1408.6185#page=21)

The short-interval theorem gives \(d\le 2^{C3^{\log^*n}}\), where
\(\log^*n\) counts the base-two logarithms needed to reach two or less. Substitution
gives \(\kappa(S)-1\le n^{-1/4}\exp(O(3^{\log^*n}))\) at every
sufficiently large integer width. The exponent \(1/4\) up to a
vanishing loss was already obtained by Mark. Here the shorter distance
to the donor bounds the remaining factor more tightly.
[Our short-interval theorem, Corollary 2](../../manuscripts/hadamard_orders_in_short_intervals.tex) ·
[Mark, Corollary 7.2](https://aixiv.online/pdf/2611.00465#page=10) ·
[Mark's quantitative bound, Theorem 13.3](https://github.com/L-iet/HadamardTensorStability/blob/847ccb97f60d099ae05215df7ff8c003f482783a/paper/main.pdf#page=16)

## Applying the transforms in \(O(n\log n)\) operations

The short-interval construction gives more information than the order
of its donor. This also bounds the cost of encoding and decoding each
new signal. The bound applies both to the real square orthogonal
transform above and to the square sign design obtained by adjoining
rows and columns to a donor smaller than the target.

Choose a common packet width \(k=2^{\lceil C3^{\log^* n}\rceil}\),
with \(C\) large enough for the exact packet-width bound. Eventually
\(k=o(\log n)\). The proof constructs a packet of every positive
integer length \(q\le n\), including even \(q\), at a width at most
\(k\). Direct sums bring a smaller packet to width \(k\). Taking
\(q=\lfloor n/k\rfloor\) or \(q=\lceil n/k\rceil\) gives a donor of
order \(h=kq\) on the desired side, with \(d=|h-n|<k\). The spreading
lemma supplies \(q\) sign matrices \(H_j\) of size \(k\). When the
coordinates are ordered by position on the cycle, the block in row
\(r\), column \(s\) of the donor is \(H_{r-s\bmod q}\).
[Exact packet-width proof and spreading lemma](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Precompute the \(q\) Fourier symbols, each a \(k\)-by-\(k\) matrix.
To multiply a vector by the donor, Fourier transform its \(k\)
channels along the cycle, multiply by the symbol at each frequency,
and invert the channel transforms. Conjugate-transposing each symbol
applies the transposed donor. Arbitrary-length FFTs give operation
count \(O(kq\log q+qk^2)=O(n\log n)\). The stored symbols take
\(O(hk)\) numbers. Here and below operation counts refer to arithmetic
per vector after setting up the design.
[Arbitrary-length FFTs](https://rocm.docs.amd.com/projects/rocFFT/en/docs-5.7.1/design/bluestein.html)

For a lower donor write the square sign design as
\(\left(\begin{smallmatrix}H&B\\ C&D\end{smallmatrix}\right)\).
Precompute \(R=H^{-1}B\) and factor the \(d\)-by-\(d\) matrix
\(K=D-CR\). For measured blocks \((u,v)\), compute
\[
    p=H^{\mathsf T}u/h,\qquad z=K^{-1}(v-Cp),\qquad
    \widehat x=(p-Rz,z).
\]
The border adds \(O(hd+d^2)\) operations to either multiplication
or inversion. A recorded signed permutation adds \(O(n)\). Thus the
fixed-design mean-square bound and the randomized Gaussian decision
bound both admit \(O(n\log n)\) encoding and decoding at every
sufficiently large width. These conclusions use the short-border design.
The independently rounded matrix in the condition-number theorem has
a different structure.
[Short-border estimates](short_border_signal_variance.md) ·
[Randomized decision guarantee](square_sign_gaussian_law.md) ·
[Fourier implementation for a supplied packet and sign border](../code/fourier_packet_signal.py) ·
[Forward and inverse checks against dense matrices](../tests/test_fourier_packet_signal.py)

For the upper donor use the normalized blocks \(A,B,C,D\) from the
square transform formula. Multiplication by \(D\) or \(D^{\mathsf T}\)
costs one donor transform by zero-padding the input and discarding
\(d\) output coordinates. The correction \(C(I-A)^{-1}B\) and its
transpose each cost \(O(nd+d^2)\) given the small factorization.
This proves the same complexity for the calibrated transform \(W\)
and its exact inverse \(W^{\mathsf T}/n\). The count concerns digital
processing. A device that explicitly loads each physical coefficient
still has \(n^2\) coefficient settings in a complete scan.

## Which signal-processing tasks have identical performance?

For \(y=W x+e\), decode by \(W^\mathsf T y/n\). For every \(x,e\),
\(\|\hat x-x\|_2=\|e\|_2/\sqrt n\), even for a fixed deterministic
disturbance. For zero-mean white noise of covariance \(\sigma^2I\),
the error covariance is exactly \(\sigma^2 I/n\). For noise whose
*distribution* is invariant under rotations and reflections, the
decoded observation has law \(x+e/\sqrt n\). Thus an estimator,
detector or classifier can be transferred from any equal-energy
orthogonal reference with the same error distribution for every
fixed input. If \(x\) is one of a set of codewords, all distances
between them are preserved as well. This applies, for example, when
estimating the gains of real inputs from an orthogonal sequence of
test signals. [Orthogonal training signals in channel estimation, Hassibi and Hochwald](https://doi.org/10.1109/TIT.2003.809594)

The cost of enforcing a peak of exactly one is explicit. Set
\(b=\max_{ij}|W_{ij}|\), where \(1\le b\le1+\delta_n\). Using
\(W/b\) retains equal gain in all directions. At fixed read-noise
level the norm of each decoded error increases by exactly \(b\);
the variance of every unit contrast increases by \(b^2\).

If the coefficient alphabet must remain binary, two alternatives
give different resource guarantees.

* **Exactly \(n\) signed measurements.** For every sufficiently large
  \(n\) there is a square sign matrix \(S\) with
  \(\kappa(S)\le1+n^{-1/4+o(1)}\). For \(B=S/\sqrt n\), the mean
  squared singular value is one, so
  \(1/\kappa\le\sigma_{\min}(B)\le\sigma_{\max}(B)\le\kappa\).
  All decoded noise norms lie within these factors of the ideal.
  One common gain adjustment can give an exact guarantee for every
  decision task in known white Gaussian noise. Multiply \(S\) by
  \(g=1/\sigma_{\min}(B)\le\kappa\). The decoder now has noise covariance
  \(\Sigma\preceq\sigma^2 I/n\). Adding independent Gaussian noise of
  covariance \(\sigma^2 I/n-\Sigma\) reproduces the ideal observation
  for every signal. Thus peak amplitude at most \(\kappa\), or
  modulation energy at most \(\kappa^2\) times the original, suffices.
  Under independent white noise the variance ratio for each input
  coordinate lies in \([1,1+(\kappa-\kappa^{-1})^2/4]\), including
  when only a specified subset of input columns is used and fitted.
  Its normalized column Gram is a principal submatrix, retains its
  unit diagonal, and has condition number at most \(\kappa^2\).
  A different square binary design gives average per-coordinate
  variance excess \(n^{-1+o(1)}\). Each fixed direction gets the
  same rate when the input assignment is randomized and recorded.
  [Square sign conditioning](https://arxiv.org/html/2511.14653v2#S2) ·
  [Mark's short-gap improvement, Corollary 7.2](https://aixiv.online/pdf/2611.00465#page=10) ·
  [Coordinate variance calculation](full_scan_imaging.md#if-both-the-square-shape-and-the-sign-alphabet-are-required) ·
  [Mean variance and parity lower bound](short_border_signal_variance.md) ·
  [Square binary encoder, decoder and exact variance certificate](../code/short_border_signal.py)
* **Exactly ideal performance with extra measurements.** Keep any
  \(n\) columns of the order-\(h\) donor. Multiplying their signs by
  the common gain \(\sqrt{n/h}\le1\) gives an \(h\)-by-\(n\) matrix
  \(T\) with \(T^\mathsf TT=nI\), total squared coefficient energy
  \(n^2\), and \(h-n\le 2^{C3^{\log^*n}}\) extra measurements at
  large widths. A larger power of two supplies a donor at every
  finite width. With known independent Gaussian noise variance,
  \(T^\mathsf T y/n\) has exactly the ideal observation law.
  Conversely, from the ideal observation \(z=x+\mathcal N(0,\sigma^2I/n)\)
  one can generate \(Tz+\eta\), with independent
  \(\eta\sim\mathcal N(0,\sigma^2(I-TT^\mathsf T/n))\). That has
  exactly the original rectangular measurement law for every \(x\).
  Hence every decision rule has an equal-risk counterpart in either
  experiment. The signs are still binary patterns with a common
  amplitude calibration. With unscaled signs the measurement energy
  is \(nh\). [Classical weighing designs, Koukouvinos and Seberry](https://documents.uow.edu.au/~jennie/WEBPDF/1997_05.pdf#page=3)

There is an exact boundary to these assertions. Suppose a real square
matrix \(A\) has \(|A_{ij}|\le1\). To do at least as well as the ideal
in **every** task in known white Gaussian noise, it must in particular
distinguish \(x=0\) from \(x=v\) at least as well for each \(v\).
For equally likely alternatives the optimal error is
\(\Phi(-\|Av\|/(2\sigma))\). Thus \(A^\mathsf T A\succeq nI\).
But \(\operatorname{tr}(A^\mathsf T A)\le n^2\). Equality is forced,
so every entry has magnitude one and \(A^\mathsf T A=nI\). The
three requirements of square shape, strict unit peak and universal
zero loss therefore recover the Hadamard problem exactly.

For a fixed binary instrument, a test using just two input channels
already detects any failure of orthogonality. Pick columns \(i,j\)
with inner product \(c\ne0\), and distinguish silence from
\(v=e_i-\operatorname{sgn}(c)e_j\). The ideal squared separation is
\(2n\), while the instrument gives \(\|Av\|^2=2(n-|c|)\).
Even the optimal Gaussian detector then has a strictly higher error
probability. When the instrument has a prescribed bank of outputs,
one can instead calibrate the assignment of input signs and labels
once. At unit peak and the same noise level, the error probability
for every decision on the joint outputs then differs from ideal by
a quantity controlled by their rank and the measured mean variance.
[Fixed transform for prescribed outputs](square_sign_gaussian_law.md#a-fixed-binary-transform-for-prescribed-outputs)

### Quantizing a signal at its original width

Suppose a codec transforms a real signal of length \(n\), rounds each
coefficient to one of a prescribed set of levels, and inverts the
transform. A randomized Hadamard transform first reverses each input
sign independently with probability \(1/2\). The encoder and decoder
share these signs. We compare the **actual expected squared reconstruction
error** of this procedure at the same width, with the same scalar quantizer.
The comparison is for each input vector, with no distribution assumed
for the signals.

Use any invertible sign matrix \(M\), put \(B=M/\sqrt n\), and let \(D\)
be the diagonal matrix of random signs. Write \(Q\) for the scalar rule,
including the decoding of each codeword to a real value. With
\(z=BDx\), the reconstructed vector is \(DB^{-1}Q(z)\). Every \(z_i\)
has the same law as
\[
        T=\frac{1}{\sqrt n}\sum_{j=1}^n\varepsilon_j x_j,
\]
where the \(\varepsilon_j\) are independent fair signs. Multiplying a
fair sign by the fixed sign \(M_{ij}\) explains why the row drops out.
Set \(r=\mathbb E|Q(T)-T|^2<\infty\). The rule is the same in each
coordinate and any randomness it uses is independent of \(D\).
For a normalized Hadamard transform the total distortion is exactly
\(nr\), since its inverse preserves lengths. This formula defines
the benchmark even at widths that have no Hadamard matrix. If the
scalar code uses \(b\) bits, both constructions use \(nb\) payload
bits with shared input signs and the same quantizer settings.

For ordinary inverse decoding the following inequalities hold at
every width:
\[
 \frac{nr}{s_{\max}(B)^2}\ \le\
 \mathbb E\|DB^{-1}Q(BDx)-x\|_2^2
 \ \le\ \frac{nr}{s_{\min}(B)^2}.
\]
Indeed the coefficient-error vector \(e=Q(z)-z\) has
\(\mathbb E\|e\|^2=nr\), and \(\|DB^{-1}e\|=\|B^{-1}e\|\).
The conclusion includes deterministic rounding, saturation, one-bit
quantization and shared dither. It also covers \(r=0\), when recovery is
exact. The all-width binary conditioning bound and
\(1/\kappa(B)\le s_{\min}(B)\le s_{\max}(B)\le\kappa(B)\) put the
distortion within a relative \(n^{-1/4+o(1)}\) of the benchmark,
uniformly in the input and the scalar rule.

For **independent unbiased rounding**, there is an exact finite
answer. Assume that on every reachable scalar input \(t\),
\(\mathbb E[Q(t)]=t\), and use independent randomness in each
coordinate conditional on \(z\). The cross moments
\(\mathbb E[e_i e_j\mid z]\) vanish for \(i\ne j\). Averaging over
the input signs gives \(\mathbb E[ee^{\mathsf T}]=rI\), even if the
rounding variance depends on the coefficient. Hence
\[
 \mathbb E\|DB^{-1}Q(BDx)-x\|_2^2
   =a(M)\,nr,\qquad
 a(M)=\frac1n\operatorname{tr}\big((B^{\mathsf T}B)^{-1}\big).
\]
The square binary construction from a nearby smaller Hadamard matrix
gives \(1\le a(M)\le1+n^{-1+o(1)}\) at every sufficiently large width.
One matrix works for all the signals and all such scalar quantizers.
At an odd width, and at a width congruent to two modulo four above
two, the lower bound \(a(M)\ge1+c/n\) makes the exponent sharp in
this model. The encoder can certify \(a(M)\) for the matrix it
actually uses. With the structured donors from the short-interval
construction, the forward and inverse transforms each take
\(O(n\log n)\) arithmetic operations per signal after setup.
[Construction, finite certificate and parity lower bound](short_border_signal_variance.md) ·
[Cost of the two transforms](#applying-the-transforms-in-onlog-n-operations)

For example, two output levels \(-R,+R\) suffice for unbiased rounding
throughout \([-R,R]\). Given \(t\), choose \(+R\) with probability
\((1+t/R)/2\), for \(R>0\). If \(\|x\|_1/\sqrt n\le R\), this range
covers every possible measurement. Then \(nr=nR^2-\|x\|_2^2\) exactly.
Ordinary deterministic one-bit thresholding satisfies the preceding
two-sided bound. The exact trace formula uses unbiased rounding.

Randomized Hadamard quantization and the common one-coordinate law
already appear in the literature. The inverse-Gram trace is also
classical for white quantization errors. Here the common marginal law
survives replacing every row by an arbitrary sign row, and the sign
randomization gives the white second moment under independent
unbiased rounding. This transfers the distortion comparison to
unpadded binary transforms of every width. [Feng, Indyk, Kapralov,
Krachun and Prokhorov, §2](https://arxiv.org/html/2605.13810v2#S2) ·
[Goyal, Kovačević and Kelner, §3](https://doi.org/10.1006/acha.2000.0340) ·
[Finite comparison over all input signs and rounding outcomes](../tests/test_near_binary_signal.py)

### How much bounded noise can a fixed binary transform tolerate?

Suppose the only information about the disturbance in a complete scan
is that its Euclidean norm is at most \(r\). Fix an invertible sign
matrix \(S\) and write \(a=\sigma_{\min}(S)/\sqrt n\),
\(b=\sigma_{\max}(S)/\sqrt n\). An ideal orthogonal scan returns the
signal up to an error in the ball of radius \(r/\sqrt n\). For the
binary scan, inversion gives the exact set of possible errors
\[
  B_2\!\left(0,\frac{r}{b\sqrt n}\right)
  \ \subseteq\ \{u:\|Su\|_2\le r\}
  \ \subseteq\ B_2\!\left(0,\frac{r}{a\sqrt n}\right).
\]
Both radii are attained along singular vectors. Any decision rule
guaranteed to succeed on the ideal scan up to disturbance \(r_0\)
therefore succeeds on the decoded binary scan up to \(a r_0\), for
every signal in its original guarantee. This applies to arbitrary
bounded disturbances, including ones that depend on the signal.
For example, if the closest two allowed signals are distance \(d\)
apart, nearest-neighbor decoding is always correct for
\(r<a\sqrt n\,d/2\).

If two amplitude levels \(\pm g\) are available, taking \(g=1/a\)
restores the full ideal noise radius for every task simultaneously.
This gain is necessary for a uniform guarantee over all tasks. If
\(ga<1\), choose two signals separated along a least singular vector.
At some noise radius the ideal measurement balls are disjoint and
those of \(gS\) overlap, so even an optimal decoder can confuse the
signals. Because a sign matrix has mean squared singular value \(n\),
we have \(1/\kappa(S)\le a\le1\). The all-width conditioning theorem
therefore gives \(g\le 1+n^{-1/4+o(1)}\). At unit peak, the same
design retains at least the fraction \(1/\kappa(S)\) of the ideal
noise radius. At a given width the measured \(a\) gives the sharp
fraction directly.

### How much signal-to-noise ratio does a fixed binary design cost?

The singular values of one measured design give a finite answer for
every decision problem in known white Gaussian noise. Let \(S\) be an
invertible square sign matrix and put
\[
       a=\sigma_{\min}(S)/\sqrt n,\qquad
       b=\sigma_{\max}(S)/\sqrt n.
\]
The mean squared normalized singular value is one, so
\(a\le 1\le b\) and \(b/a=\kappa(S)\). Use the ideal observation
\(x+\tau Z/\sqrt n\) as a reference, where \(Z\) is standard Gaussian.
For the same prior and loss, let \(R_{\rm ideal}(\tau)\) be the optimal
Bayes risk at noise level \(\tau\), and let \(R_S(\sigma)\) be the
optimal risk from observing \(Sx+\sigma Z\). Then
\[
 R_{\rm ideal}(\sigma/b)\ \le\ R_S(\sigma)\ \le\ R_{\rm ideal}(\sigma/a).
\]
The same inequalities hold for minimax risk on any specified signal set.
Indeed the covariance of the decoded noise is
\(\sigma^2(S^{\mathsf T}S)^{-1}\). It lies between the two scalar
covariances at the displayed noise levels. In either comparison,
adding independent Gaussian noise with covariance equal to the
difference reproduces the less informative observation for each signal.
The endpoints are sharp for tests between two signals separated along
a singular direction attaining the corresponding endpoint.
[Ordering of linear normal models, Torgersen](https://www.sciencedirect.com/science/article/pii/0378375884900405)

Thus the worst extra power signal-to-noise ratio needed to meet an
ideal performance target is \(-20\log_{10} a\) decibels, at most
\(20\log_{10}\kappa(S)\). This compares the full optimal performance
curve and requires no random reassignment of coefficients. For binary
detection one can also bound the error difference at the *same* noise
level. For two equally likely signals separated by \(v\), the optimal
error is \(\Phi(-\|Sv\|/(2\sigma))\), with \(\Phi\) the standard normal
distribution function. The corresponding ideal error uses \(\sqrt n\|v\|\).
For \(u>0\) the absolute derivative of \(\Phi(-u)\) with respect to
\(\log u\) is at most \(1/\sqrt{2\pi e}\). Hence for every signal pair
and every positive noise level the absolute error difference is at most
\(\log(\kappa(S))/\sqrt{2\pi e}\). For example, a verified condition
number of at most 1.01 certifies a worst power penalty below 0.087 dB
for all tasks and an error difference below 0.25 percentage points for
every such binary test.

### What is the largest loss for a decision at the same noise level?

Consider one full scan with a fixed nonsingular square matrix \(A\), known
Gaussian read-noise variance \(\sigma^2>0\), and unrestricted signal
\(x\in\mathbb R^n\). We ask how well a receiver can reproduce the ideal
observation so that any decision rule designed for it still works. Invert
the scan, rotate into singular coordinates, and measure signal and noise in
units of \(\sigma/\sqrt n\). In these units the ideal noise is standard
Gaussian. The actual noise variances \(\lambda_i\) are the eigenvalues of
\(\Gamma=n(A^{\mathsf T}A)^{-1}\). Let \(B=\{i:\lambda_i>1\}\) be the
directions where the scan is noisier than ideal, and write
\(\Lambda_B=\operatorname{diag}(\lambda_i:i\in B)\).

The smallest achievable worst-signal total-variation error for simulating
one ideal observation from one scan is exactly
\[
       D(A)=d_{\rm TV}\bigl(N(0,\Lambda_B),N(0,I_B)\bigr).
\]
It is zero when \(B\) is empty. Total variation here is the supremum of the
probability difference over events. Any ideal decision rule with loss in
\([0,1]\) therefore has a scan-based rule whose risk increases by at most
\(D(A)\) at every signal. One estimation problem attains this gap in
optimal minimax risk. For the comparison in the opposite direction, take
the reciprocals of the \(\lambda_i<1\) instead. These are instances of the
classical comparison of Gaussian location experiments. [Torgersen, Examples 7–8](https://doi.org/10.1214/aoms/1177692372) · [van der Vaart, §9](https://doi.org/10.1214/aos/1028674836)

For the upper bound, the receiver adds independent Gaussian noise of
variance \(1-\lambda_i\) in each direction where \(\lambda_i<1\). Those
coordinates now have exactly the ideal law and are independent of the
others. The total-variation error on the full vector equals the displayed
distance for any common signal.

To see why no procedure can improve this bound, suppose \(B\ne\varnothing\)
and call an estimate successful when its error on \(B\) lies in the ellipsoid
\[
 E=\left\{u:\sum_{i\in B}(1-\lambda_i^{-1})u_i^2
                           \le L\right\},\qquad
 L=\sum_{i\in B}\log\lambda_i .
\]
This is the set where the ideal error density exceeds the actual error
density on \(B\). In either experiment the decoded observation itself is
minimax for this loss. Its success probability is the centered Gaussian
mass of \(E\) for every signal. To obtain a matching bound on all
estimators, put an independent \(N(0,t^2)\) prior on each signal coordinate.
The posterior is Gaussian with a deterministic diagonal covariance, and
centering the estimate at its posterior mean maximizes the mass of \(E\).
Indeed every coordinate slice of the ellipsoid is a centered interval,
whose Gaussian mass decreases when its center is shifted. As \(t\) tends
to infinity the posterior covariance tends to the observation noise
covariance. The optimal prior-averaged success probability thus tends to
the value already attained uniformly by ordinary inversion. The difference
between the two minimax success probabilities is precisely \(D(A)\).

Only the weak singular directions enter the finite calculation. For
independent standard normal \(Z_i\), compute
\[
 D(A)=
 \Pr\!\left\{\sum_{i\in B}(1-\lambda_i^{-1})Z_i^2\le L\right\}
 -
 \Pr\!\left\{\sum_{i\in B}(\lambda_i-1)Z_i^2\le L\right\}.
\]
A certificate requiring only logarithms uses
\[
 T=\sum_{i\in B}\log\frac{1+\lambda_i}{2\sqrt{\lambda_i}},
 \qquad
 1-e^{-T/2}\ \le\ D(A)\ \le\ \sqrt{1-e^{-T}} .
\]
In fact the product of the one-coordinate Gaussian Hellinger affinities
is \(e^{-T/2}\). Integrating the smaller of the two densities gives the
lower bound, and Cauchy–Schwarz applied to the difference of their square
roots times their sum gives the upper bound. In particular
\(T\le-\log(1-\eta^2)\) certifies a risk increase of at most \(\eta\)
for every task. Conversely \(T>-2\log(1-\eta)\) excludes that tolerance;
the weighted chi-square formula decides the intermediate cases.

Given the singular values of a measured design, the following returns
the two bounds in floating point. Their accuracy also depends on the
accuracy of the supplied singular values.

~~~python
import numpy as np
from theory.code.near_binary_signal import gaussian_decision_gap_bounds

lower, upper = gaussian_decision_gap_bounds(np.linalg.svd(A, compute_uv=False))
~~~

[Finite-design calculation](../code/near_binary_signal.py)

Along growing widths, \(D(A)\to0\) exactly when
\(\sum_{i\in B}(\lambda_i-1)^2\to0\). Indeed \(T\to0\) forces every weak
variance uniformly close to one, where its contribution to \(T\) is
\((\lambda_i-1)^2/8+O(|\lambda_i-1|^3)\). This explains why a small
worst-direction penalty can accumulate in a decision on the whole vector.
For example, scaling an exactly orthogonal scan down by a peak factor
\(b_n=1+c/\sqrt n\), \(c>0\) fixed, makes every normalized variance
\(b_n^2\). In the exact formula the two probabilities become ordinary
chi-square probabilities at \(2n\log b_n/(1-b_n^{-2})\) and at that
threshold divided by \(b_n^2\). The chi-square central limit theorem gives
the nonzero limiting risk gap \(2\Phi(c/\sqrt2)-1\).

### How many calibrated coefficient levels suffice?

There is a fixed square transform with only \(d+1\) coefficient
magnitudes when the donor is \(d\) rows larger than the target.
At a short gap it gives the ideal Gaussian observation up to error
\(O(d/\sqrt n)\) in total variation. Its forward and inverse each take
\(O(n\log n)\) operations after setup. The design uses the same number
of measurements and the same total coefficient energy as the ideal.

Use the blocks of the normalized donor from above, put
\(K=(I-A)^{-1}\), and recall that \(U=D+CKB\) is orthogonal.
Replace \(K\) by the identity, giving \(U_0=D+CB\). Every physical
coefficient of \(\sqrt n\,U_0\) has the form
\[
        \sqrt{n/h}\,s+\frac{\sqrt n}{h}\,j,\qquad
        s\in\{-1,1\},\quad j\in\{-d,-d+2,\ldots,d\}.
\]
The symmetry of the possible \(j\)'s gives at most \(d+1\) distinct
magnitudes. One common calibration \(g=\sqrt n/\|U_0\|_F\) restores
squared energy \(n^2\) and preserves the count. For \(d=0\) use the
donor itself.

Here are finite bounds for the calibrated design \(M=\sqrt n\,gU_0\).
Write \(b=d/(\sqrt h-d)\), assuming \(d<\sqrt h\). The blocks \(B,C\)
are contractions because the donor is orthogonal. Also
\(\|A\|_F=d/\sqrt h\), so
\[
   \|U_0-U\|_F\le\|K-I\|_F
       \le\|K\|_2\|A\|_F\le b .
\]
Rescaling \(U_0\) to Frobenius norm \(\sqrt n\) moves it by
\(\big|\|U_0\|_F-\sqrt n\big|\le b\). Thus the singular values
\(s_i\) of \(gU_0\) satisfy \(\sum_i(s_i-1)^2\le(2b)^2\), by the
minimum-distance property of the orthogonal polar factor. If
\(\zeta=2b\le1/4\), the matrix is invertible and its peak is at most
\[
          \frac{\sqrt{n/h}+\sqrt n\,d/h}{1-b/\sqrt n}.
\]
In the short-interval construction \(d\) grows more slowly than every
positive power of \(n\), so the peak is \(1+O(d/\sqrt n)\).

Ordinary inversion of \(M\) recovers the input exactly in the
absence of noise. In white Gaussian noise the normalized covariance
of the decoded error has eigenvalues \(s_i^{-2}\). Translation and
scaling remove the signal and the common noise level when comparing
this law with the ideal. The sum of the two directed Gaussian
relative entropies is \(\frac12\sum_i(s_i-s_i^{-1})^2\).
Pinsker's inequality in both directions gives
\[
  d_{\rm TV}\le\sqrt{\tfrac18\sum_i(s_i-s_i^{-1})^2}
       \le \frac{1+(1-\zeta)^{-1}}{\sqrt8}\,\zeta\le\zeta .
\]
Hence at every sufficiently large integer width the change in risk
for the same decision rule, with any loss in \([0,1]\), is at most
\(2d/(\sqrt h-d)\), hence at most \(n^{-1/2+o(1)}\). This comparison
is uniform over signals and positive noise levels for one fixed
assignment. For mean-zero white noise with covariance \(\sigma^2I\),
the relative excess in *total mean-square reconstruction error*
is at most \(O(d^2/n^2)\). Indeed \(\sum_i s_i^2=n\) by the energy
normalization, so its exact value is
\(n^{-1}\sum_i(s_i^{-1}-s_i)^2\).

A finer calibration can meet a specified tolerance \(0<\eta\le1/4\)
at the width in hand even when \(2b>\eta\). Use \(K_q=I\) whenever
\(\|K-I\|_F\le\eta/2\). Otherwise round each entry of \(K\) to the
nearest multiple of \(\eta/d\), giving \(\|K_q-K\|_F\le\eta/2\).
Use \(U_q=D+CK_qB\) and restore its total energy. The same proof with
\(\zeta=\eta\) gives the requested risk bound. To count the levels,
a correction entry is \(h^{-1}u^{\mathsf T}K_qv\) for length-\(d\)
sign vectors \(u,v\). Before division by \(h\), this is a multiple of
\(\eta/d\) of magnitude at most \(d\|K_q\|_2\). At short gaps
\(d=o(\sqrt h)\) this gives \(O(1+d^2/\eta)\) possible magnitudes.
When the identity suffices the sharper \(d+1\) count applies.

Both choices preserve the fast transform. Before final scaling,
\(U_q=U+C\Delta B\) with \(\Delta=K_q-K\). For normalized data \(y\),
write \(z=U^{\mathsf T}y\). The solution is \(z-U^{\mathsf T}Ct\), where
\[
            (I+\Delta B U^{\mathsf T}C)t=\Delta Bz .
\]
Substitution verifies the equation. The small matrix is invertible
by \(\det(I+XY)=\det(I+YX)\) and the established bound on the
perturbation of \(U\). The \(d\)-dimensional factorization is done
once. Forward multiplication and inversion add \(O(nd+d^2)\) work
to the donor transforms. These are arithmetic bounds for the fixed
design. The number of amplitude levels and the precision required to
calibrate their small separations are distinct specifications.

The width-based implementation also puts a uniform ceiling on the
peak at finite widths. At powers of two use the ordinary Sylvester
matrix. At other widths run the interval planner above \(n-1\). Use
the calibrated packet when \(d^2<h\) and its peak bound is at most
\(\sqrt2\). For a rounded feedback matrix the bound tested is
\(g\sqrt n(1/\sqrt h+d\|K_q\|_2/h)\), using the actual gain \(g\)
for that matrix. At the remaining widths use the classical real
Hartley transform, with entries
\(\cos(2\pi ij/n)+\sin(2\pi ij/n)\). Its peak is at most \(\sqrt2\),
its Gram is exactly \(nI\), and an FFT applies it at the requested
dimension. It uses at most \(n\) magnitudes. [The discrete Hartley transform](https://www.fftw.org/doc/The-Discrete-Hartley-Transform.html)

This gives the requested statistical tolerance at **every** positive
width, with a peak at most \(\sqrt2\) in the mathematical model.
The interval planner supplies \(d=o(\log n)\) at every sufficiently
large width. Its core packet width is \(o(\log n)\), and extra Walsh
doublings can be applied separately by the fast Walsh transform.
For fixed \(\eta\) the packet peak bound then tends to one and the
identity feedback eventually suffices. Thus the large-width conclusions
on the number of levels and their closeness to the signs apply through
all dimensions. For a finite width one can inspect the actual masks
and the numerical error bound returned by the implementation.
[Interval planner proof](constructing_short_interval_orders.md#running-the-construction)

For an input vector \(x\), the width-based constructor chooses the
transform and prepares the decoder. Here the requested tolerance is a
one-percentage-point bound on the change in probability for any
event determined by the decoded signal under white Gaussian noise.

~~~python
from theory.code.calibrated_packet_signal import calibrated_transform_for_width

design = calibrated_transform_for_width(len(x), tolerance=0.01)
y = design.forward(x) + read_noise
x_hat = design.solve(y)
~~~

The numerical bound is available as \(\texttt{design.gaussian_tv_bound}\).
The class also returns any individual physical mask and an upper bound
on the number of magnitudes needed. Device calibration and digital
roundoff must be accounted for separately when they matter at the
requested tolerance. [Implementation](../code/calibrated_packet_signal.py)

As a finite check, at tolerance \(0.01\) with the default seed the
selector used 28 packet designs, eight exact Sylvester designs and
92 Hartley transforms across widths 1 through 128. Building their
matrices from the physical masks and taking dense singular values
confirmed each numerical Gaussian bound. The largest reported bound
was below \(0.00321\) and the largest coefficient magnitude was
\(\sqrt2\) to floating-point precision.

### Random assignment at fixed energy

Randomizing a square sign design before measuring also leaves a strict
finite-width distinction. Consider testing \(0\) against
\(v=e_i+s e_j\) with equal prior probabilities, where \(i\ne j\) and
\(s=\pm1\) are specified to the decision rule. Even when given the
design \(M\), the optimal error conditional on \(M\) is
\(f(\|Mv\|^2)\), where \(f(u)=\Phi(-\sqrt u/(2\sigma))\).
This function is strictly convex for \(u>0\) and remains strictly
convex on \([0,\infty)\) by continuity. Average first over the two
possible tasks indexed by \(s\). The two squared gains are
\(2n\pm2(M^\mathsf T M)_{ij}\), so the average error is at least
\(f(2n)\), the ideal error for either task. The inequality is strict
whenever the column inner product is nonzero. If the design has
positive probability of being nonorthogonal, at least one pair
\((i,j)\) has positive probability of a nonzero inner product. For
that pair at least one fixed choice of \(s\) has strictly greater
error averaged over the design draw. The all-dimension comparison
bounds the size of such losses asymptotically.

This comparison concerns linear measurements and specified noise.
Properties such as a fast Walsh algorithm, sparsity of a particular
signal in the transform basis or recovery after discarding measurements
need their own proofs. [Comparison of Gaussian experiments, Torgersen](https://www.sciencedirect.com/science/article/pii/0378375884900405)

Alexeev, Jasper and Mixon established the all-dimension near-unit sign
condition number and asymptotic peak flatness. The calculation here
uses their repair with our short-interval bound, and spells out the
resources held fixed in each signal comparison. Mark had already
derived the \(1/4\) exponent up to a vanishing loss. A finite
implementation of the orthogonal transform is available for any
supplied packed donor with \(0\le h-n<\sqrt h\).
[Published result](https://doi.org/10.1112/blms.70525) ·
[Implementation](../code/near_binary_signal.py) ·
[Imaging example and replay](full_scan_imaging.md)

For a verified real sign donor \(H\), the following returns the
equal-energy square transform and recovers the input. Passing a NumPy
generator as the optional keyword argument sign_rng instead samples
a square sign matrix by the independent rounding method. Evaluate the
actual singular values of a finite sign draw before using it.

~~~python
import numpy as np
from theory.code.near_binary_signal import transform_blocks

packed = np.packbits(H < 0, axis=1, bitorder="little")
W = np.vstack([block for _, block in transform_blocks(packed, n)])
y = W @ x
x_recovered = W.T @ y / n
~~~
