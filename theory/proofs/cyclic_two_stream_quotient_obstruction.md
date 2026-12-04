# Two binary circulants with no binary completion

For every sufficiently large \(m=11^{2k+1}\), there are two binary words
\(\sigma,\tau\) on \(C_m\) with the following properties.

- Two rational words \(C,D\) complete the periodic Gram to \(4m\).
- There are independent random binary words \(C,D\) completing all
  Gram entries in expectation. The four ordinary sums on every draw
  are \(11^k(3,5,1,3)\).
- No two binary words complete the periodic Gram exactly, even if their
  sums are left free.

This excludes the indicated pair of circulants from any four-circulant
Goethals–Seidel completion. Other choices of circulants or other
constructions can give Hadamard matrices at the same order.

## Prescribing the quotient

Let \(p=11,\ q=11^k,\ m=pq^2\). Write \(\alpha,\beta\) for the two
binary words of length \(p\) with negative entries marked by ones in
\[
                  00010010011,\qquad 00001001001 .
\]
Their sums are 3 and 5. At every nontrivial \(p\)-th root \(w\),
\(|\alpha(w)|^2+|\beta(w)|^2<44\). The [integer replay](../code/cyclic_rational_norm_completion.py)
certifies this by positive leading principal minors of the circulant
whose Fourier eigenvalues at those roots are
\(44-|\alpha(w)|^2-|\beta(w)|^2\). The eigenvalue at 1 is positive as well.

Use the [near-flat pair construction](cyclic_rational_norm_completion.md#choosing-the-two-binary-words)
at length \(m\), adjusting the signs in each of the eleven residue
classes modulo \(p\). Prescribe sums \(q\alpha_j,q\beta_j\) in class
\(j\), which has odd size \(q^2\). The initial sums are \(O(\sqrt m)\)
by Fourier inversion on \(C_p\); the targets have the same parity.
Each class needs \(O(\sqrt m)\) flips. At an \(m\)-th root \(w\) with
\(w^p\ne1\) the geometric sum of the class is zero. The initial signed
sum at \(w\) restricted to that class is \(O(\sqrt m)\) by the bounds
at the eleven frequencies \(w\zeta_p^j\). The same without-replacement
estimate therefore gives joint power \((2+o(1))m\) at every such \(w\).
At the \(p\)-th roots the resulting words evaluate exactly to
\(q\alpha(w),q\beta(w)\). The residual is strictly positive there,
including at 1, and
\(4m-q^2(3^2+5^2)=q^2(1^2+3^2)\). The cyclotomic quaternion norm
argument consequently gives rational completions with the stated
sums. [Rational interpolation](cyclic_rational_norm_completion.md#rational-completion-at-the-actual-order)

## An arithmetic restriction on every binary completion

Suppose \(C,D\) were binary completions, and write \(c_j,d_j\) for the
sums in class \(j\bmod p\). Put \(\zeta=\zeta_p,\ \pi=1-\zeta\). In
\(\mathbb Z[\zeta]\) the ideal \((p)\) is \((\pi)^{p-1}\), with
residue field \(\mathbb F_p\) at \(\pi\). Indeed each
\(1-\zeta^a\), \(1\le a<p\), is a unit times \(\pi\) and their
product is \(p\). For \(u,v\in\mathbb Z[\zeta]\) not both zero,
\[
 v_\pi(u\bar u+v\bar v)=2\min(v_\pi u,v_\pi v).
\]
After dividing both terms by the smaller power of \(\pi\), the lowest
coefficient of the norm sum is a common sign times a sum of two
squares modulo \(p\). Here \(\bar\pi=-\zeta^{-1}\pi\); cancellation is
impossible since \(-1\) is a quadratic nonresidue modulo 11.

Apply this to \(u=\sum c_j\zeta^j,\ v=\sum d_j\zeta^j\). Their norm
sum is \(q^2(44-|\alpha(\zeta)|^2-|\beta(\zeta)|^2)\), so \(u,v\)
belong to \(q\mathbb Z[\zeta]\). In the integral basis
\(1,\zeta,\ldots,\zeta^{p-2}\) the coefficients of \(u\) are
\(c_j-c_{p-1}\) and similarly for \(v\). All class sums are odd,
so every difference in either compressed word is divisible by \(2q\).
Consequently \(c_j/q=2a_j+\gamma,\ d_j/q=2b_j+\delta\), with
integral \(a_j,b_j\). Subtract a minimum from each integer word
and absorb it into its constant, so that both minima are zero.

Let \(x,y\) denote the two displayed masks and put
\[
   L_s(a)=\tfrac12\sum_{j\bmod11}(a_j-a_{j+s})^2,\qquad
   V(a)=11\sum a_j^2-\Big(\sum a_j\Big)^2.
\]
Projection of the entire Gram identity to \(C_{11}\) and division by
\(q^2\) produces residual words \(c/q,d/q\) of joint energy \(22\).
Subtracting the lag-\(s\) equation from the equation at zero cancels
both constants and gives
\[
   (L_s(a)+L_s(b))_{s=1}^5
      =(11-L_s(x)-L_s(y))_{s=1}^5=(5,4,8,6,6).
\]
Since \(V(a)=2\sum_{s=1}^5L_s(a)\), this forces \(V(a)+V(b)=58\).
Every entry is at most 3: a minimum of 0 and a maximum of at least 4
would give \(V(a)\ge11(4^2/2)>58\), by considering their two
deviations from the mean. Thus a finite calculation, independent of
\(k\), decides the obstruction.

Enumerate sorted eleven-tuples over \(\{0,1,2,3\}\) of minimum zero
and variance at most 58. Keep pairs of attainable variances summing
to 58. Permuting each multiset gives the following counts. A cyclic
translation can always put a minimum at index zero. The final three
columns count left profiles with at least one right partner matching
the target on the first one, two and three lags respectively.

| \(V(a),V(b)\) | Distinct left profiles | Distinct right profiles | First lag | First two | First three |
|---|---:|---:|---:|---:|---:|
| \(18,40\) | 5 | 56 | 5 | 2 | 0 |
| \(28,30\) | 20 | 26 | 20 | 6 | 0 |

These are all variance pairs up to interchange. The calculation
depends only on the joint Gram, so the contradiction also applies
when the two residual sums are unrestricted. The exact replay command
is given at the end of the [two-stream note](cyclic_rational_norm_completion.md#exact-finite-checks).

## Completing in expectation with the same heads

The normalized residual powers tend uniformly to 1 off the eleven
quotient characters, while some quotient powers stay a fixed distance
from 1. We give the modification to the [Gaussian and margin-adjustment
argument](cyclic_rational_norm_completion.md#a-sign-distribution-with-the-exact-expected-gram).

For one missing word let \(c\) be its prescribed sum. Consider
symmetric normalized powers \(\lambda_w\) for \(w\ne1\) in the affine
space \(\sum_{w\ne1}\lambda_w=m-c^2/m\). At nontrivial \(p\)-th roots
allow any powers in a fixed compact subinterval of \((0,\infty)\).
At all other roots take the powers in a small fixed neighborhood of 1.
For the initial Gaussian sign word set provisional powers at **all**
\(p\)-th roots to 1 and shift the remaining powers by a common
\(O(1/m)\) to restore total \(m\). The covariance and fourth-moment
bounds of the earlier proof apply.

To impose the quotient data, take the real vector \(v_j\) on \(C_p\)
whose Fourier values are \(c\) at 1 and
\(\sqrt{m\lambda_w}\) at its nontrivial characters. This gives
\(v_j=O(\sqrt m)\), with constants allowed to depend on \(p\).
Round to odd integers \(v'_j\) preserving the sum. Explicitly, write
\(b_j=(v_j-1)/2\) and \(B_j=\sum_{i<j}b_i\). For one uniform
\(u\in[0,1)\) set \(v'_j=1+2(\lfloor u+B_{j+1}\rfloor-\lfloor u+B_j\rfloor)\).
Then \(|v'_j-v_j|<2\), and the sum is \(c\) since \(B_p\) is an
integer. The finite rounding law depends continuously on \(v\): the
outputs are locally constant in \(v\) except for a null set of \(u\).
The corresponding quotient powers change by \(O(m^{-1/2})\) after
normalization.

Adjust the sums of the sampled sign word on the \(p\) classes to
these \(v'_j\). Each pool again has size \(\gg m\), and the
fourth moment of the number of flips in each class is \(O(m^2)\).
Away from the quotient the class geometric sums vanish. Exactly the
earlier second-moment estimate gives normalized power changes
\(O(m^{-1/4})\), uniformly in the allowed parameters. The sum of the
powers after adjustment is exact and its expectation is continuous.
The same fixed-point argument therefore realizes every interior
target of this kind in expectation while preserving \(c\) on every draw.

Split the given two-stream residual powers evenly at nontrivial
characters and add opposite common \(O(1/m)\) adjustments to reconcile
the individual target sums \(q,3q\). Before this adjustment the
quotient powers are the fixed positive numbers
\((44-|\alpha(w)|^2-|\beta(w)|^2)/22\). Apply the one-word result
to each target separately and draw independently. This proves the
claimed exact expected Gram for these same nonextendible heads.
