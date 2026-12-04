# Prescribing sign rows from a finite field

Let \(4\mid n\), \(1\le k\le n\), and \(2\le t\le n\). Take the
least power of two \(q\ge\max(k,t)\). Choose distinct row labels
\(r_1,\ldots,r_k\) and distinct column labels \(c_1,\ldots,c_t\)
in \(\mathbb F_q\). At each point \(P\) of the affine line prescribe
the first \(k\) rows by
\[
 S(P)_{ij}=(-1)^{\operatorname{Tr}_{\mathbb F_q/\mathbb F_2}(P r_i c_j)}.
\]
For any \(\lambda\ge1\), all but at most \(q/\lambda^2\) points admit
an ordinary \(n\)-by-\(t\) sign completion with orthogonal columns if
\[
         n-k\ge K\bigl(t^2+\lambda\sqrt{k t(t-1)}\bigr),
\]
where \(K\) is the absolute constant of the
[prescribed-row extension theorem](ordinary_prefix_extension.md).

Indeed, put \(D(P)=S(P)^{\mathsf T}S(P)-kI_t\). For distinct
columns \(j,l\), the square of their inner product has \(k\) diagonal
terms equal to one. The term from distinct rows \(i,h\) averages to
zero over \(P\): its additive character has nonzero coefficient
\((r_i+r_h)(c_j+c_l)\). Thus the exact uniform average is
\[
                   \mathbb E_P\|D(P)\|_F^2=k t(t-1).
\]
Apply Markov's inequality and \(\|D\|_{\rm op}\le\|D\|_F\), then
use the extension theorem at each surviving point. For \(t=o(\sqrt n)\)
choose \(\lambda\to\infty\) with \(\lambda t=o(\sqrt n)\). A reserve
of \(\lceil K(t^2+\lambda t\sqrt n)\rceil=o(n)\) then allows us to
prescribe \(k=n-o(n)\) rows with success at a proportion tending to one.
Multiplying the array entrywise by any fixed sign mask leaves this
calculation intact. Each rectangle term then acquires a fixed sign,
and its nontrivial character still averages to zero.

## The coefficient and its support

Define \(w_P(X)\) on integer \(n\)-by-\(t\) matrices to be one when
\(X_{ij}\equiv S(P)_{ij}\pmod4\) in the first \(k\) rows and all
other entries are odd, and zero otherwise. The degree-\(t\) integer
theta series with this finite weight has coefficient at Gram \(nI_t\)
equal to
\[
       \sum_{X\in\mathbb Z^{n\times t}:\ X^{\mathsf T}X=nI_t} w_P(X).
\]
Every counted column has \(n\) odd entries and squared norm \(n\),
so every entry is a sign. Its residue modulo four in the prescribed
rows determines the sign uniquely. The coefficient therefore counts
exactly the labeled ordinary completions. Its degree here is \(t\);
a full Hadamard matrix would require \(t=n\).

There is a choice of the row labels for which **every nonzero** \(P\)
works with reserve
\[
     n-k\ \ge\ K'\bigl(t^2+\sqrt{kt\log(2qt)}+t\log(2qt)\bigr)
\]
for an absolute \(K'\). Fix the column labels and select each field
element independently with probability \(\rho=k/q\). For fixed
\(P\ne0\), let \(u_r\) be its full-field sign row, written as a column.
Additive-character orthogonality gives \(\sum_r u_ru_r^{\mathsf T}=qI_t\).
If \(B_r\) is the indicator of selection, the matrices
\((B_r-\rho)u_ru_r^{\mathsf T}\) have norm at most \(t\), mean zero
and sum of expected squares \((1-\rho)ktI_t\). Matrix Bernstein,
applied to both signs and then summed over the \(q-1\) points, bounds
all sums simultaneously by \(O(\sqrt{kt\log(2qt)}+t\log(2qt))\)
with failure probability less than \(1/(q+1)\). The binomial count
of selected labels equals \(k\) with probability at least \(1/(q+1)\),
since \(k\) is a mode. Some set of exactly \(k\) labels therefore has
the required estimate at every nonzero point. At \(P=0\) the prescribed
rows are all positive, so the remaining Gram must be \(nI_t-kJ_t\).
Its eigenvalue \(n-kt\) excludes a completion when \(kt>n\). In
particular, for \(t=o(\sqrt n)\) one can choose \(k=n-o(n)\) and
labels for which the exact support of this coefficient is
\(\mathbb F_q^\times\). [Tropp, Theorem 1.4](https://arxiv.org/pdf/1004.4389#page=4)

## A fixed twist with a completion at every point

The mask \((-1)^{\operatorname{Tr}(c_jr_i^3)}\) gives the family
\((-1)^{\operatorname{Tr}(c_j(r_i^3+Pr_i))}\). For every \(P\), a
full-field inner product of distinct columns is now
\(W(a,b)=\sum_r(-1)^{\operatorname{Tr}(ar^3+br)}\) with \(a\ne0\).
It has absolute value at most \(2\sqrt q\). In the square of the sum,
pair \(r\) with \(r+h\). The coefficient of \(r\) inside the trace
is \((ah)^{q/2}+ah^2\), since \(\operatorname{Tr}(v r^2)=
\operatorname{Tr}(v^{q/2}r)\). The inner sum vanishes unless this
coefficient is zero. Squaring the equation gives \(h=0\) or
\(ah^3=1\), at most four shifts altogether. Their absolute contribution
is at most \(4q\).

The full-field Gram \(G_P\) therefore satisfies
\(\|G_P-qI_t\|_{\rm op}\le2(t-1)\sqrt q\). For \(t\le\sqrt q\),
the same selection proof has variance matrix
\(\rho(1-\rho)tG_P\) of norm at most \(3kt\), uniformly over **all**
\(q\) points. The mean differs from \(kI_t\) by at most
\(2kt/\sqrt q\). A single set of \(k\) labels consequently gives
\[
 \max_{P\in\mathbb F_q}\|D(P)\|_{\rm op}
 \ll kt/\sqrt q+\sqrt{kt\log(2qt)}+t\log(2qt).
\]
When \(t=o(\sqrt n)\), we can again take \(k=n-o(n)\). The ordinary
completion coefficient of this twisted family is positive at every
rational point of the affine line.

One can also arrange that the normalized binary prefix has rank
\(t-1\) at every point. Write signs as \((-1)^{b_{ij}}\) and normalize
by adding the first row and column to make both zero. The contribution
of \(P\) in each remaining column is the vector with entries
\(\operatorname{Tr}(P(c_j+c_1)(r_i+r_1))\). These vectors belong
to a fixed space of dimension at most \(d=\log_2 q\). Whenever
\(k\ge t+d\), any fixed mask whose normalized columns are independent
modulo this space gives rank \(t-1\) for every \(P\). To impose this
on the all-point construction, use \(s=t+d\) of its selected rows,
including the reference row. On just these rows replace the fixed
masks by columns independent in the quotient, which has dimension
at least \(s-1-d=t-1\). Each row replacement changes the Gram by
at most \(2t\) in operator norm. The additional \(2t(t+d)\) fits
within the existing \(O(t^2+t\log(2qt))\) term of the reserve.

For a finite check of the untwisted family take \(\mathbb F_8=\mathbb F_2[x]/(x^3+x+1)\),
encoding polynomials by their binary coefficients starting with the
constant coefficient. For row labels \(0,1,2,3,4\) and column labels
\(0,1,2\), the values of \(\|D(P)\|_F^2\) are 6 at four points, 22
at three and 150 at one. Their sum is \(240=8\cdot5\cdot3\cdot2\).
At \(n=128\) the exact sign correction completed all eight prefixes,
and integer multiplication gave \(128 I_3\) each time.

For the twist take \(\mathbb F_{16}=\mathbb F_2[x]/(x^4+x+1)\),
row labels 0 through 8 and column labels 0 through 3. On rows 0
through 7 replace the cubic mask by the all-plus mask with negative
signs at \((1,1),(2,2),(3,3)\), using the field labels as indices.
The remaining row keeps its cubic mask. The normalized rank was three
for all 16 points, the sum of squared defects was
\(1728=16\cdot9\cdot4\cdot3\), and all 16 prefixes completed with
Gram \(256 I_4\). Direct enumeration of the full-field cubic sums
gave \(\max_{a\ne0,b}|W(a,b)|=8\).
[Sign completion replay](../code/partial_sign_absorber.py)
