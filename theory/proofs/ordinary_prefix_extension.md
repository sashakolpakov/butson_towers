# Completing prescribed sign rows to orthogonal columns

Suppose the first \(k\) rows of an \(n\)-by-\(t\) sign matrix have
already been written. Let \(A\) be those rows and put
\(D=A^{\mathsf T}A-kI_t\). Thus \(D\) records exactly the column inner
products still to be canceled. All norms of matrices below are
operator norms unless a different norm is indicated.

**Extension theorem.** There is an absolute constant \(K\) such that,
for every \(4\mid n\) and every prescribed sign array \(A\), the condition
\[
                  n-k\ \ge\ K\bigl(t^2+\|D\|\bigr)
\]
suffices to append exactly \(n-k\) sign rows and obtain a matrix
\(X\) with \(X^{\mathsf T}X=nI_t\). No permutations or changes to the
first \(k\) rows are needed.

For independent uniform signs and \(t=o(\sqrt n)\) we can prescribe
\(n-o(n)\) rows and still complete them with probability tending to
one. The deterministic statement also applies to signs from a curve
over a finite field, where the necessary input estimate follows by
counting its rational points.
[Function-field coefficient](theta_prescribed_rows.md)

## Canceling a defect in expectation

Consider a batch of \(L\) new rows when \(\|D\|\le\delta L\), with
\(\delta=1/4\). Write \(W=-D/L\) and let \(Q\) have diagonal one and
off-diagonal entries \(\sin(\pi W_{ij}/2)\). For each \(j\ge1\) the
entrywise power \(W^{\circ j}\) is the compression of \(W^{\otimes j}\)
to the isometric copy of the coordinate space spanned by
\(e_i^{\otimes j}\). Thus \(\|W^{\circ j}\|\le\|W\|^j\).
The sine series gives
\[
                      \|Q-I\|\le\sinh(\pi\delta/2)<1/2.
\]
Take a centered Gaussian vector with covariance \(Q\) and let \(v\)
be its vector of coordinate signs. Two unit Gaussian linear forms
with correlation \(q\) disagree in sign with probability
\(\arccos(q)/\pi\), by rotation invariance in their plane. Therefore
\(\mathbb E vv^{\mathsf T}=I+W\). After adding \(L\) independent
copies, the new defect \(D'\) has mean zero.

There is a uniform constant \(C_0\) such that, with probability at
least \(7/8\),
\[
                     \|D'\|\le C_0(\sqrt{Lt}+t).
\]
For the dimension-independent bound, split the underlying Gaussian
as \(U+Z/\sqrt2\), with \(Z\) standard and independent of \(U\),
and \(\|\operatorname{Cov}U\|\le1\). Conditional on \(U\), the signs are
independent, with means \(h(U_i)=2\Phi(\sqrt2 U_i)-1\). For unit
\(a\), the centered linear combination about its conditional mean
has moment generating function at most \(\exp(C\lambda^2)\) by
Hoeffding's inequality. Its conditional mean \(\sum_i a_ih(U_i)\)
is centered and Lipschitz with an absolute constant as a function of
a standard Gaussian vector. Gaussian concentration gives the same
type of bound for its moment generating function. Conditioning and
then integrating proves that \(a^{\mathsf T}v\) is uniformly
sub-Gaussian. Squaring gives a uniformly subexponential variable.
For independent copies, scalar Bernstein bounds
\(\Pr(|a^{\mathsf T}D'a|>x)\) by
\(2\exp[-c\min(x^2/L,x)]\). Take a \(1/4\)-net of the unit sphere
of size at most \(9^t\) and use
\(\|D'\|\le 2\max_{a\text{ in net}}|a^{\mathsf T}D'a|\).
[Vershynin on covariance estimates](https://arxiv.org/abs/1011.3027)

## Fitting the correction into the prescribed height

Width one is immediate. For \(t\ge2\), choose an integer \(B\) so
large that \(C_0(\sqrt{Lt}+t)\le\delta L/3\) for \(L\ge Bt\).
If \(Bt\le L\le4Bt\), the spectral bound is at most a constant
times \(t\). On such a batch Hoeffding's inequality entry by entry
also gives
\[
 \Pr\bigl(\max_{ij}|D'_{ij}|>C_1t^{3/4}\bigr)
       \le 2t^2\exp[-C_1^2\sqrt t/(8B)].
\]
Choose \(C_1\) so the right side is at most \(1/8\) at every
\(t\ge2\). Choose an absolute \(C\) large enough for both final
bounds, allowing a further \(t\) in operator norm and one in each
entry.

Reserve one parity row and \(R=3(t-1)P^2\) rows for the exact sign
correction, where \(P\) is the smallest power of two at least
\(16(C+1)\sqrt t\). Here \(R=O(t^2)\) and \(4\mid R\). Choose
\(K\) in the theorem so that \(F=n-k-R-1\) satisfies \(F\ge Bt\)
and \(F\ge 3\|D\|/\delta\). With \(q=F\) rows left, take a batch
of \(\lfloor q/2\rfloor\) while \(q>4Bt\), subtract it from
\(q\), and use the final \(q\) as a single batch. The first length
is at least \(F/3\), every length is at least \(Bt\), and each new
length is at least one third the preceding length. The final
length lies in \([Bt,4Bt]\).

The first batch is therefore feasible. Accept a draw satisfying
the spectral bound and, on the last batch, the entrywise bound.
At each stage the acceptance probability is at least \(3/4\)
conditional on the previously accepted rows. The spectral bound
ensures \(\|D'\|\le\delta L_{\rm next}\). This proves the existence
of a sequence of accepted draws. Independent retries also find one
almost surely, with an expected number of at most \(4/3\) proposals
at each stage.

At this point there are \(n-R-1\) rows. In the parity row place a
minus sign in each column that has had an odd number of minus
signs. All column weights are then even, so all pairwise Hamming
distances are even. The height \(n-R\) is divisible by four.
Consequently every off-diagonal inner product is divisible by four.
The change in the defect has norm at most \(t\) and each
off-diagonal entry changes by one. The negative \(E\) of the new
defect therefore satisfies \(\|E\|\le Ct\) and
\(\max|E_{ij}|\le Ct^{3/4}\). The explicit Walsh construction supplies
exactly \(R\) sign rows of Gram \(RI_t+E\). This finishes the proof.
[Exact sign correction](partial_sign_absorber.md)

## Independent starting rows and their count

For independent signs in \(A\), the scalar Bernstein and net argument
above applied to its \(k\) rows gives, for \(u\ge t\),
\[
       \Pr\{\|D\|>C_2(\sqrt{ku}+u)\}\le2e^{-c u}.
\]
For \(t\to\infty\) and \(t=o(\sqrt n)\), it is enough to leave
\(\lceil C_3(t^2+\sqrt{nt})\rceil\) rows free, with an absolute
\(C_3\). For bounded widths as well, taking \(u=t+\log n\) and
leaving \(\lceil C_3(t^2+\sqrt{nu}+u)\rceil=o(n)\) rows gives
success probability tending to one. Distinct starting arrays have
distinct extensions. If \(N_{n,t}\) counts labeled ordinary sign
arrays of column Gram \(nI_t\), this proves
\[
            \log_2 N_{n,t}=nt-o(nt)\qquad(t=o(\sqrt n)).
\]
Davis gives a more precise counting formula when the height is
sufficiently large on the scale of the cube of the width.
[Davis, *Counting partial Hadamard matrices in the cubic regime*](https://arxiv.org/abs/2603.30013)

There is a necessary lower bound on the reserve for random inputs.
Every completion has \((n-k)I_t-D\succeq0\), so
\(n-k\ge\lambda_{\max}(D)\). For \(t\to\infty\), \(t\le k\), this
requires \(n-k\ge c_1\sqrt{kt}\) with probability tending to one.
Indeed each off-diagonal inner product \(d_{ij}\) is a sum of \(k\)
independent signs. The variables for distinct unordered pairs are
pairwise independent, also when they share one column, as follows
by conditioning on that column. Since
\(\mathbb E d_{ij}^2=k\) and \(\operatorname{Var}(d_{ij}^2)=2k(k-1)\),
Chebyshev's inequality gives
\(\operatorname{tr}(D^2)=(1+o_{\Pr}(1))kt(t-1)\).
The covariance bound gives \(\|D\|=O(\sqrt{kt})\) with high
probability. A traceless symmetric matrix satisfies
\(\operatorname{tr}(D^2)/t\le\lambda_{\max}(D)(-\lambda_{\min}(D))\):
sum \((\lambda_{\max}-x)(x-\lambda_{\min})\ge0\) over its eigenvalues.
The lower bound follows. In particular, for \(k\sim n\) and
\(t^3\le n\), \(t\to\infty\), the sufficient and necessary reserves
for random data agree up to absolute constants.

At full width, even the necessary geometry changes. In any completed
array the missing rows have Gram \((n-k)I_t-D\) of rank at most
\(n-k\). When \(k+t>n\), the prescribed Gram \(A^{\mathsf T}A\) must
already have eigenvalue \(n\) with multiplicity at least \(k+t-n\).
At \(t=n\) this forces \(AA^{\mathsf T}=nI_k\). The present quadratic
reserve cannot reach this case. Positivity of the full theta
coefficient requires control of the remaining orthogonality conditions.

The bounded replay takes prescribed rows, batch lengths and an integer
target. Its Gaussian draws and spectral screens use floating point.
The output signs, preservation of the prescribed rows and the final
Gram are checked over the integers.
[Replay](../code/ordinary_prefix_extension.py) ·
[Independent Gram tests](../tests/test_ordinary_prefix_extension.py)
