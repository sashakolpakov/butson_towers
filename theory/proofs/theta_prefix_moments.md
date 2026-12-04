# The arithmetic coordinate law before a frame is completed

At order \(n=4m\) consider the prefixes with \(t\) columns that have
Gram \(mI_t\). In this note we count all integral prefixes and all
prefixes with entries in \(\mathbb Z+1/2\), giving each equal weight.
In the second case the column norms force all entries to be half-signs.
At full degree this is precisely the boundary similarity count.
With fewer columns we impose no condition of extension to a square
frame. That distinction materially changes the proposed moment test.
[Full-degree identity and moment bound](theta_checkerboard_similitudes.md)

Let \(X\) be the upper left entry. For every sequence
\(1\le t=o(\sqrt n)\), its law tends to the discrete Gaussian
\[
  p(j)=Z^{-1}e^{-\beta j^2}\quad(j\in\mathbb Z),\qquad
  \sum_j j^2p(j)=1/4.
\]
The convergence holds in total variation, and
\(\mathbb E|X|\to\sum |j|p(j)<1/4\).
The proportion of half-sign prefixes is
\(\exp[-(H-\log2+o(1))nt]\), where \(H\) is the entropy of \(p\).
Thus the sufficient inequality at full degree has the *opposite*
strict sign throughout this growing range of degrees.
[Counting ordinary partial frames](ordinary_prefix_extension.md)

## Counting integral prefixes

Let \(H=\log Z+\beta/4\) be the entropy in natural units.
There is a unique \(\beta>0\) with the stated second moment: that
moment decreases continuously from infinity to zero, with derivative
\(-\operatorname{Var}_p(j^2)<0\). For the set \(\mathcal I_{n,t}\)
of ordered integral prefixes we prove
\[
                 \log |\mathcal I_{n,t}|=(H+o(1))nt.
\]
Under independent sampling from \(p\), every such matrix has the
same probability \(e^{-ntH}\). This gives the upper bound. For the
lower bound, reserve \(L=\lceil K\sqrt n(t+\log n)\rceil\) rows,
where \(K\) is a sufficiently large absolute constant, and sample
the other \(n-L\) rows independently. Write \(a_i\) for their columns.
For large \(n\), \(L=o(n)\). With probability tending to one, for every
column the following estimates hold simultaneously:
\[
 \left|\|a_i\|^2-(n-L)/4\right|\le L/8,\qquad
                    \sum_{j\ne i}|a_i\cdot a_j|\le L/8.
\]
For the first estimate, \(X^2\) has an exponential moment near zero
under \(p\). Applying the exponential Markov bound to its centered sum
gives a tail \(2\exp(-c\min(L^2/n,L))\).
For the second, \(p\) is sub-Gaussian. Its centered generating
function is bounded by \(\exp(C\lambda^2)\): near zero use its Taylor
expansion, and away from zero complete the square and bound the
shifted Gaussian sum uniformly in its shift. Given \(a_i\) with
\(\|a_i\|^2\le n\), the other columns are independent and
\(\mathbb E[\exp(|a_i\cdot a_j|/\sqrt n)\mid a_i]\le2e^C\).
The exponential tail of their sum is at most
\(e^{-L/(8\sqrt n)}(2e^C)^{t-1}\). These bounds permit a union
over all \(t\) columns.

Every prefix satisfying these inequalities can be completed in the
reserved rows over the integers. For a pair \(i,j\) put \(c=a_i\cdot a_j\)
and express \(|c|\) as four squares. For each square \(z^2\) use a row
supported on \(i,j\) with values \(z,-\operatorname{sgn}(c)z\).
These four rows remove \(c\) from the Gram and consume \(|c|\) of
each diagonal. The bounds leave every diagonal deficit nonnegative.
Use four squares separately in each column to fill it. This takes
at most \(4\binom t2+4t\le L\) rows. Fill unused rows with zeros.
Distinct initial arrays give distinct completed prefixes. Each good
initial array has probability at most
\(\exp(-(n-L)tH+\beta tL/8)\) by its total squared norm. This gives
\(\log|\mathcal I_{n,t}|\ge ntH-O(tL)\).

The discrete Gaussian maximizes entropy at fixed second moment, by
nonnegativity of relative entropy. Testing the distribution with
probabilities \(3/4,1/8,1/8\) on \(0,1,-1\) gives
\[
                H\ge \log 2+\tfrac14\log(32/27)>\log 2.
\]
Multiplication by two identifies the half-sign prefixes with the
ordinary sign arrays of column Gram \(nI_t\). The extension theorem
gives logarithm \((\log 2+o(1))nt\) for their number. Dividing
by the sum of the integral and half-sign counts proves the asserted
rate for their proportion. A more precise count is known in the cubic regime.
[Extension theorem](ordinary_prefix_extension.md) ·
[Davis, *Counting partial Hadamard matrices in the cubic regime*](https://arxiv.org/abs/2603.30013)

## What uniform sampling sees

For a uniform integral prefix the relative entropy of its full entry
law with respect to \(p^{\otimes nt}\) is
\(ntH-\log|\mathcal I_{n,t}|=O(tL)\). Subadditivity of entropy bounds
the sum of the single-entry relative entropies by this quantity.
Row and column permutations make all the marginals identical, so
each has relative entropy \(O(L/n)=o(1)\). Pinsker's inequality gives
the claimed total variation convergence, and the exponentially small
half-sign fraction preserves it. The coordinate second moment is
always \(1/4\) by row symmetry. It gives uniform integrability of
\(|X|\), proving convergence of the first absolute moment. Under
\(p\), the inequality \(|j|\le j^2\) is strict on \(|j|\ge2\), a
set of positive probability.

At fixed \(n\), the prefix marginal of the uniform *full* frame law
weights each prefix by its number of completions. Averaging these
weights under the two separate prefix laws gives \(e_H,e_I\), with
\(e_I>0\) by the quaternion construction. If the full half-sign
fraction is at least \(\eta\in(0,1)\), their ratio must satisfy
\[
           e_H/e_I\ \ge\ \frac{\eta}{1-\eta}\,
                       \exp[(H-\log2-o(1))nt].
\]
This follows by dividing the two full counts by the corresponding
prefix counts. Mere existence at full degree permits an arbitrarily
small positive fraction. The estimate quantifies the bias needed for
a positive fraction and explains why the unweighted prefixes cannot
be substituted in the full-degree sufficient inequality.
