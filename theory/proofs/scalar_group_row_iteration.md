# An extra orthogonal sign row at every large admissible order

Write \(r(n)\) for the greatest number of mutually orthogonal sign rows of
length \(n\). Fix \(\alpha>2\) and \(J>3\alpha+2\). For every sufficiently
large multiple of four \(n\), the construction below gives \(4\mid M\), a
dyadic \(t=\ell+1\asymp(\log n)^\alpha\), and \(M\sim n/t\), such that
\[
                         r(n)\ge\ell r(M)+1.                    \tag{1}
\]
In fact, take any \(u\times M\) sign matrix \(F\) with
\(FF^{\mathsf T}=MI_u\), \(1\le u\le M\). All \(u\) input rows, up to
sign, serve as tails for distinct groups of \(\ell\) new rows. A further
sign row is perpendicular to all \(\ell u\) of them. We choose the group
assignments and the additional row together. One trial succeeds with
probability \(1-O(M^{-1/2}(\log M)^C)\), uniformly in \(F\), for a
constant \(C\) depending on the fixed parameters. This extends the
[one-row matching theorem](scalar_group_extra_row.md) to rectangular inputs.

## Choosing the group sizes at a prescribed length

Put \(L=\log n\). Take \(t,g\) dyadic with \(t\asymp L^\alpha\) and
\(g\asymp\sqrt n\,L^\eta\), where \(2\eta>2\alpha+J\). The symmetric
Walsh matrix supplies the source at \(t\). Put
\[
 K=\lfloor g/L^{2\alpha+J}\rfloor,\qquad h_* = n/[t(g-K)].
\]
Choose \(h=p+1\le h_*\), with \(p\equiv3\bmod4\) prime and
\(h_*-h=O(h_*^\theta)\), for a fixed \(7/12<\theta<1\).
The prime-number estimate in the progression \(3\bmod4\) applies
to this interval at every sufficiently large \(h_*\). Here
\(h_*=n^{1/2+o(1)}\).
[Graham and Shparlinski, §3, equation (4)](https://arxiv.org/pdf/0709.2704#page=6)

Set \(a=\lfloor n/(th)\rfloor,\ c=(n-tah)/4,\ b=g-a-c\).
Writing \(a=g-K+i\) gives \(0\le i=O(g h_*^{\theta-1})=o(K)\).
Since \(th\sim n/g=o(K)\), we have \(0\le c<th/4=o(K)\) and
\(b\sim K>0\). These weights give the full three-variable orthogonal
design in the [scalar group construction](scalar_group_deficit.md).
With \(G=gh,\ M=n-\ell G,\ d=G-M\), its parameters satisfy
\[
 d=th(K-i)-4c\sim nK/g,\qquad G\sim M\sim n/t,\qquad
 k=\ell d,\qquad \delta=k/M\asymp L^{-J}.
\]
Both \(G\) and \(M\) are divisible by four. The matrix on group constants
has odd integer entries of absolute value at most \(\ell\) and
\(BB^{\mathsf T}=B^{\mathsf T}B=wI_G\), where \(w=M+k=n-\ell M\).
For the physical sign square \(X\) and the group incidence matrix \(P\),
the identities are \(XP=PB\) and \(XX^{\mathsf T}=nI-MPP^{\mathsf T}\).

## Matching all rows of a rectangular input

Use the biased sign word \(y\) of length \(G\) from the
[score-matching argument](scalar_group_extra_row.md#matching-the-row-sums).
Independently draw a fair sign word \(z\) of length \(M\), conditioned on
the weight parity that makes every entry of \(Fz\) equal to \(2\bmod4\).
This parity exists because two perpendicular sign rows of length divisible
by four differ in an even number of places. Use the corresponding
conditioning for \(By\).

For any sign vector \(v\) of length \(M\), Bessel's inequality gives
\[
                \sum_{i=1}^u|\langle F_i,v\rangle|^2\le M^2.
\]
For tuples of up to four distinct rows this bounds the exceptional choices
for which a projective column pattern occurs too seldom. Indeed, fixing
the other rows in any nonconstant even product leaves a correlation with
one sign vector \(v\). Only \(O(1)\) choices have absolute correlation
above a fixed positive multiple of \(M\). Thus the same count of
\(O(M^{j-1})\) exceptions holds for tuples of \(j\) distinct rows.
Their row Gram is \(MI_j\). Every single row has the same marginal
as one sign row of length \(M\), and before parity conditioning the
covariance on this side is \(MI_u\). All sums of moment bounds over row
labels have at most \(M\) choices per label. The fourth-moment proof
therefore gives, for every positive allowed level \(v\),
\[
       \mathbb E|N_F(v)-\mathbb E N_F(v)|^4\ll M(\log M)^C,\qquad
       N_F(v)=\#\{i:|(Fz)_i|=v\}.
\]

Among the available \(B\)-scores at least \(M\) have zero mean. Compare
\(u\) of them to the \(u\) required marginals and keep the extra grid of
means. The difference of expected counts still exceeds
\(c d/\sqrt{M\log M}\), uniformly up to \(v=\sqrt{4M\log M}\).
Beyond that cutoff the probability of any required row is \(O(M^{-1})\).
The fourth-moment bounds on both sides and a union bound over the lower
levels give failure probability \(O(M^{-1/2}(\log M)^C)\). On success
match all rows by absolute score, then choose the sign of each tail to
cancel its group's score in \(By\). Now \((Py,z)\) is perpendicular to
all \(\ell u\) lifted rows. Taking \(u=r(M)\) proves (1).
[Local probabilities and fourth moments](scalar_group_extra_row.md#local-probabilities-for-up-to-four-scores)

## Iterating the construction

Let \(n_0=n,n_1,\ldots,n_j=m\) be successive widths. Write \(\ell_i\)
for the multiplier at \(n_i\), \(P_0=1\), and
\(P_s=\prod_{i<s}\ell_i\). Starting with any \(u\) perpendicular sign
rows at \(m\), the construction gives
\[
                         P_j u+\sum_{s=0}^{j-1}P_s               \tag{2}
\]
mutually perpendicular sign rows at width \(n\). Each lift retains
all its input rows in distinct groups and adds one. Thus the descendants
of extra rows introduced at different levels are mutually perpendicular.

Uniformly for sufficiently large \(m\), the proportion accounted for by
the terminal copies satisfies
\[
             \frac{P_jm}{n}\ge
             1-O\!\left(\frac{(\log m)^{1-\alpha}}{\log\log m}\right).
                                                                  \tag{3}
\]
The factor at stage \(i\) is \(1-w_i/n_i=1-O((\log n_i)^{-\alpha})\).
For \(x_i=\log n_i\) we have \(x_i-x_{i+1}=\alpha\log x_i+O(1)\).
Each loss is at most a fixed multiple of
\(\int_{x_{i+1}}^{x_i}x^{-\alpha}/\log x\,dx\).
Summing these integrals from \(\log m\) and bounding the upper limit by
infinity proves (3).

One attempt at each successive lift from the terminal frame succeeds
throughout with probability \(1-O(m^{-1/2}(\log m)^C)\). Conditional on
all previous successes, failure at stage \(i\) has probability at most
\(O(n_{i+1}^{-1/2}(\log n_{i+1})^C)\). Consecutive widths differ by
a factor exceeding two once \(m\) is large. Summing in dyadic intervals
above \(m\) gives the stated bound. A failed stage is detectable by its
score counts and can also be repeated independently.

The width lost in (1) is exactly \(w-1+\ell(M-r(M))\) relative to the
stated lower bound. Even a full terminal frame leaves the positive
one-stage deficit \(w-1\). For a rectangular input, the remaining
columns before inserting the additional row need Gram
\(nI_M-\ell F^{\mathsf T}F\). This equals \(wI_M\) exactly when
\(u=M\). Consequently the scalar full-tail construction of the
[square-input proof](scalar_group_extra_row.md#keeping-the-extra-row-and-the-last-columns-together)
does not establish a full sign tail for arbitrary \(F\).
