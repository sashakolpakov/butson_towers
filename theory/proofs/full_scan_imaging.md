# Full-resolution imaging at a prescribed pixel count

A Hadamard scan gives the same gain to every direction of a static
scene. Its binary masks use the full modulation range at every pixel.
Both properties matter when comparing exposure times. The identity
matrix also has condition number one. With the same peak coefficient
of one, its singular values are one, while those of an order-\(n\)
Hadamard matrix are \(\sqrt n\). That difference in signal gain matters
to a noisy detector.

Suppose there are \(n\) pixels and we have a real Hadamard matrix
\(H\) of order \(h\ge n\). There are three ways to use it. Keeping all
\(h\) measurements gives exactly equal gain with binary masks. If
two-level or grayscale modulation is available, the square construction
below gives equal gain in exactly \(n\) measurements. With complementary
binary masks and a photon-counting detector, recording both counts can
save the all-open measurement. At \(n=h-1\) this last observation gives
an exactly \(n\)-pair binary scan in the ideal photon model.

## What one mask pair measures

Let \(x_j\ge0\) be the detected photon rate attributable to pixel \(j\)
when fully open, and let \(F=\sum_j x_j\). For a signed row \(a\) with
\(|a_j|\le1\), display the two intensity masks \((1+a_j)/2\) and
\((1-a_j)/2\), successively for time \(t\) each. Assume independent
Poisson arrivals, a constant background rate \(\beta\) per exposure and
independent zero-mean detector read errors with variance \(r^2\) in
count units. The difference of the readings, divided by \(t\), has mean
\(a^\mathsf T x\) and variance
\[
                v(t)=(F+2\beta)/t+2r^2/t^2.
\]
This variance is the same for every row. The rates and the modulation
are assumed stable throughout the scan, with linear unsaturated
response. The comparisons fix active integration time and exclude
mask-switching dead time. Measurements on photon-limited imagers show
why the comparison with raster scanning also depends on the scene
and illumination. [Scotté, Galland and Rigneault](https://doi.org/10.1088/2515-7647/acc70b)

## Exact orthogonality with a few extra binary measurements

Take any \(n\) columns of \(H\) and keep all the rows, giving a binary
signed sensing matrix \(S\). Then \(S^\mathsf T S=hI_n\). From the
differences \(y\) reconstruct \(\hat x=S^\mathsf T y/h\). In a
noiseless scan this recovers every scene. With the noise above, the
estimate is unbiased and its covariance is \(v(t)I_n/h\).

Compare with the hypothetical exact square sign scan at \(n\), giving
both instruments the same total integration time \(T\). Substituting
\(t=T/(2h)\), the variance at each pixel is
\[
              2(F+2\beta)/T+8h r^2/T^2 .
\]
Replace \(h\) by \(n\) for the square reference. The photon term is
identical. The detector read term increases by the factor \(h/n\).
The extra acquisition cost is \(2(h-n)\) individual exposures.
The repository's short-interval theorem gives a constructible donor
with \(h-n\le 2^{C3^{\log^* n}}\) at every sufficiently large integer
\(n\). Thus the overhead fraction is \(n^{-1+o(1)}\) or smaller.
[Nearby orders](../../manuscripts/hadamard_orders_in_short_intervals.tex) ·
[Constructing the donor](constructing_short_interval_orders.md)

## Keeping both counts can save a binary mask pair

Normalize a row of \(H\) to be all positive by signing columns, then
retain \(n\) columns. In the full experiment this row measures the total
flux \(F\) in its positive exposure and zero in its negative exposure.
Assume pure Poisson detection, zero background, and both counts saved
for every pair.

Omit the all-positive row. Give each of the other \(h-1\) pairs exposure
time \(t\) per polarity. The full experiment at the same total time would
use \(t'=(h-1)t/h\). From each observed integer count \(Y\) retain
a binomial draw with parameters \(Y,t'/t\), independently across
exposures. The retained counts have exactly the joint law of the
corresponding full-scan counts at time \(t'\). Poisson splitting makes
the discarded counts independent of all retained counts. Pool the
discarded counts of both polarities over all the pairs. Every pair has
total rate \(F\), so this pool has law
\[
        \operatorname{Pois}((h-1)(t-t')F)=\operatorname{Pois}(t'F).
\]
Use it as the all-open count and supply zero for the all-dark count.
This reproduces the **entire joint distribution** of the padded scan
using only observed counts and independent random bits. It works for
each fixed scene, so any reconstruction from the padded scan can be
used with the same error distribution. On averaging the reconstructed
estimate over the artificial splitting, its squared-error risk can
only decrease by conditional Jensen. In the usual linear decoder this
amounts to replacing each binomial count by its conditional mean.
Complementary counts have previously been summed to estimate total
intensity in single-pixel imaging. The exact comparison above uses the
independence of the two Poisson streams after splitting.
[Complementary count sums, equations 14–16](https://pmc.ncbi.nlm.nih.gov/articles/PMC9920283/) ·
[Neufeld et al., data thinning](https://jmlr.org/papers/v25/23-0446.html)

At \(n=h-1\) this gives \(n\) binary pairs. The raw square matrix of
differences can be poorly conditioned. The additional information here
is the sum of the two complementary counts, which a difference-only
instrument discards. Read noise, unknown backgrounds and scene motion
require their own observation model. The reference scan is allowed to
use both counts as well. Both schedules above are charged for full
pairs, as on a simultaneous two-port instrument or a sequential scan
that records both polarities. If a sequential reference already skips
the all-dark exposure, its time budget is \((2h-1)t'\). The proof above
does not give the same comparison under that shorter budget.
[Sequential and two-port acquisition](https://pmc.ncbi.nlm.nih.gov/articles/PMC4926225/)

The replay also gives a direct unbiased decoder for \(n=h-1\). Let
\(C_0\) be the core obtained by deleting the all-positive row and column
from the normalized donor. Write \(P=I-J/n\), and let \(y_i\) and \(s_i\)
be the difference and the sum of the two counts, respectively, both
divided by the exposure per polarity \(t\). Reconstruct the spatial
contrast and the mean intensity separately by setting
\[
                 \hat x=P C_0^\mathsf T y/h+
                       \frac{\sum_i s_i}{n^2}\mathbf1.
\]
Since \(C_0^\mathsf TC_0=hI-J\), the first term has mean \(Px\). The
second has mean \((F/n)\mathbf1\). Their errors lie in orthogonal
subspaces for every realization, so the expected mean square error per
pixel is exactly
\[
           \frac Ft\left(\frac{1-1/n}{h}+\frac1{n^3}\right)
\]
under the pure Poisson model. This estimator uses the sum data directly.

## Exactly \(n\) differences with bounded grayscale masks

Let \(d=h-n<\sqrt h\). In the orthogonal matrix \(H/\sqrt h\) write
the blocks as \(\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)\)
with \(A\) of size \(d\). Then
\[
        U=D+C(I-A)^{-1}B,\qquad U^\mathsf T U=I,\qquad
        \|U\|_{\max}\le(\sqrt h-d)^{-1}.
\]
Here \(\|\cdot\|_{\max}\) is maximum absolute entry. Indeed,
\(\|A\|_2\le d/\sqrt h<1\). Given \(z\), solve \(u=Au+Bz\).
The orthogonal block matrix maps \((u,z)\) to \((u,Uz)\), proving
norm preservation. Each row of \(C\) and column of \(B\) has length
\(\sqrt{d/h}\), which bounds the correction to each entry by
\((d/h)/(1-d/\sqrt h)\). This is the orthogonalization of Alexeev,
Jasper and Mixon. [Lemmas 3 and 4](https://arxiv.org/html/2511.14653v2#S2)

Use \(S=U/\|U\|_{\max}\) as the sensing matrix. All scene directions
have exactly the same gain, and all mask levels fit in the prescribed
range. Its per-pixel variance divided by that of the exact square sign
reference at the same exposure is precisely \(n\|U\|_{\max}^2\).
Consequently this ratio lies between one and
\(n/(\sqrt h-d)^2=1+O(d/\sqrt n)\) when \(d=o(\sqrt n)\).
The short-interval donor gives a ratio \(1+O(n^{-1/2+o(1)})\) at
every sufficiently large integer width. This conclusion also controls
every linear contrast, since the covariance is a scalar matrix.

For \(h=n+1\), normalize the donor to have first row and column all
positive. Its \(n\)-square core \(C_0\) satisfies
\(C_0\mathbf1=C_0^\mathsf T\mathbf1=-\mathbf1\) and
\(C_0^\mathsf T C_0=hI-J\). Put \(a=1/(\sqrt h+1)\). The matrix
\(C_0-aJ\) has Gram \(hI\), since \(-1+2a+na^2=0\).
After division by \(1+a\) the two signed levels are \(-1\) and
\(\sqrt h/(\sqrt h+2)\). The variance ratio is \(n(1+a)^2/h\).
This two-level implementation avoids any random rounding.

## If both the square shape and the sign alphabet are required

For an invertible square sign matrix \(S\), write \(G=S^\mathsf T S/n\),
with condition number \(\kappa=\sigma_{\max}(S)/\sigma_{\min}(S)\).
The covariance of \(S^{-1}y\) is \(v(t)G^{-1}/n\). Each diagonal entry
of \(G\) is one. If \(u,L\) are its smallest and largest eigenvalues,
apply the upper secant bound for \(1/z\) on \([u,L]\) to the spectral
weights of a coordinate vector. Their mean eigenvalue is one, so
\[
         1\le(G^{-1})_{jj}
           \le (u+L-1)/(uL)
           \le (L+u)^2/(4Lu)
           =1+(\kappa-\kappa^{-1})^2/4.
\]
Jensen gives the lower bound, and the second upper bound follows
from \((u+L-2)^2\ge0\). In particular \(\kappa=1.05\) costs at most
0.239 percent in variance at any pixel. This quadratic estimate
uses the fixed energy of each binary column. The worst variance
over arbitrary unit contrasts is \(v(t)/(nu)\) and can have a
first-order excess in \(\kappa-1\).

Alexeev, Jasper and Mixon proved convergence of the optimal square
sign condition number to one in every dimension. Mark's short-gap
preprint and their independent-entry rounding give
\(\kappa\le 1+n^{-1/4+o(1)}\). Our short-interval bound also supplies
the required donor gap. The per-pixel variance excess is therefore
\(O(n^{-1/2+o(1)})\). These are existence bounds at large widths.
For a particular instrument the actual mask matrix supplies the
finite performance figure. [Alexeev, Jasper and Mixon](https://doi.org/10.1112/blms.70525)
· [Mark, Corollary 7.2](https://aixiv.online/pdf/2611.00465#page=10)

## A 67 by 113 pixel scan

There are \(7{,}571\) pixels. The repository's certified order-\(7{,}572\)
matrix is the smallest possible number of rows in a binary matrix with
this many orthogonal columns. Rank requires at least \(7{,}571\) rows,
and three orthogonal binary sign columns already require a multiple
of four rows. At a common total integration time the padded binary
scan matches the ideal photon variance and costs at most **0.01321
percent** extra variance from read noise. The square two-level option
costs **2.272 percent** extra variance and uses one fewer pair.
With both complementary photon counts available, the splitting
construction achieves the padded scan's law with the same \(7{,}571\)
binary pairs. [Exact donor, recipe and independent audits](../../artifacts/hadamard-7572/README.md)

Run the reproducible finite scan from the repository root with NumPy
installed. The masks are read in blocks from the packed donor.

~~~sh
python3 -m theory.code.full_scan_masks --pixels 7571
python3 -m theory.code.full_scan_masks --pixels 7570 --grayscale
~~~

To obtain the actual binary masks, read one block at a time. A row of
each returned intensity array is one exposure. Returning to the same
row order for decoding gives the pixel rates in their original order.

~~~python
from theory.code.full_scan_masks import FullScan, load_7572

scan = FullScan(load_7572(), pixels=7571, mode="binary")
for row_slice, signed_rows in scan.batches():
    positive = (1 + signed_rows) / 2
    negative = (1 - signed_rows) / 2
    # Each pair of rows gives the two masks for the same measurement.

# Given one measured difference in count rate for each of the 7572 rows:
# image = scan.reconstruct(differences).reshape(67, 113)
~~~

The numerical replay checks reconstruction of a nonconstant scene.
At 7,570 pixels the square grayscale scan had a variance factor of
1.04733. Keeping all the binary rows instead gives the shot-noise
factor one. These finite figures show why the modulation range and
the extra exposures matter even when both scans have condition number one.
For the 7,571-pair binary scan at 100 time units per polarity, a
seeded Poisson realization gave RMS error 0.07490 in pixel-rate units.
The square root of the predicted mean square error was 0.07457.
The variance comparisons follow from the observation model. Hardware
performance also depends on calibration, readout and switching time,
and whether the scene remains fixed for the scan. A detector that
has room for only a fraction of the measurements faces a separate
reconstruction problem. [Scan operators](../code/full_scan_masks.py) ·
[Finite tests](../tests/test_full_scan_masks.py)
