# A threshold for games on unrestricted sign matrices

A position is any square sign matrix `H` of order `n`, with `4|n` and unrestricted row and column sums. Put

    D=HH^T-nI, D'=H^TH-nI, F=||D||_F^2=||D'||_F^2.

For every such order `n>=4`,

    F=0 or F>=8(n-1).

For \(n\ge64\) the possible energies below \(16n\) are zero, \(8(n-1)\) and \(16(n-2)\). They require zero, one and two sign changes, respectively, to obtain a Hadamard matrix. Both nonzero cases give an explicit repair.

At equality in the first gap there is a unique one-entry Hadamard repair. The latter is
Theorem 2.2 of Joshua Mark, *Phase geometry, discrete traps, and exact
rounding for Hadamard matrices*, 26 November 2026,
[primary manuscript](https://aixiv.online/pdf/2611.03103). The proof below
establishes the gap without a rank assumption and gives a direct proof
of the equality repair. No search is proved to reach the threshold.

## Support and modulus bound

Suppose `D,D'` are nonzero and every entry of both is a multiple of a
positive integer `q`. Let `s,s'` be their numbers of nonzero rows.
Choose a nonzero row `z` of `D` with `||z||_2^2<=F/s`. Integrality gives

    ||z||_1 <= ||z||_2^2/q,
    ||z||_1^2 <= [F/(q^2 s)] ||z||_2^2.

The identity `DH=HD'` says `zH` vanishes outside the `s'` active columns
of `D'`. Since the entries of `H` have absolute value one,

    (n-sqrt(F)) ||z||_2^2
       < ||zH||_2^2 <= s'||z||_1^2.

The strict inequality is essential. A nonzero symmetric zero-diagonal
matrix has trace zero and at least two nonzero eigenvalues, so
`||D||_op<||D||_F=sqrt(F)`. Apply the same argument
after transposition and take the smaller of `s'/s` and `s/s'`. This proves

    n < sqrt(F)+F/q^2.                                  (1)

No normalization, exact margins, invertibility, or Hadamard existence is
used. The argument also holds when the first displayed lower bound is
negative.

## Parity supplies the stronger modulus

Partition the rows by the parity of their numbers of negative entries.
If both parity classes occur, with sizes `a,n-a`, every cross-class inner
product is congruent to two modulo four. Their contribution to `F` is
at least

    8a(n-a) >= 8(n-1).

The same statement holds for columns because their Gram energy is equal.
Consequently, a hypothetical `0<F<8(n-1)` has a single row-parity class
and a single column-parity class. Both defects then have entries in `4Z`.
Since the squared off-diagonal entries occur twice, `F` is now a
multiple of 32. As `n` is a multiple of four, `F<8(n-1)` implies

    F <= 8n-32.

At `n=4` this already contradicts `F>0`. At `n>=8`, use `q=4` in
the strict inequality (1) to get

    n < sqrt(F)+F/16
      <= sqrt(8n-32)+n/2-2
      <= n.

The last inequality holds at every such order, because

    (n/2+2)^2-(8n-32) = (n-12)^2/4 >= 0.

This is a contradiction. In particular, the strict operator-norm bound
also settles the equality in the last comparison at `n=12`. No finite
classification or unverified small-order exception is needed.

If a Hadamard matrix exists at the order, flipping any one entry attains
`8(n-1)`. Thus the bound is attained whenever a Hadamard matrix exists at that order.

## Exact finish and probabilistic consequence

At `F=8(n-1)`, the energy is not a multiple of 32, so the row-parity
classes must split. Equality in the parity count forces a single
exceptional row `a`; the other `n-1` rows, assembled as `R`, are mutually
orthogonal and each has inner product `+2` or `-2` with `a`.
The residual `K=nI-R^T R` has rank one and diagonal one. Hence `K=hh^T`
for a sign row `h`, recovered from its first column. Parseval gives

    (a dot h)^2 = n^2-4(n-1) = (n-2)^2.

Orient `h` toward `a`. Its Hamming distance from `a` is one, giving the
repair. A change in any other row would leave at least one of the
exceptional row's nonzero correlations untouched; the missing row has
only two orientations, and only one is at distance one. Thus the repair
is unique. This proves the cited equality-case result directly. The
executable checks both final Gram products, including on unnormalized
inputs.

Therefore every position with `F<=8(n-1)` is finishable at every order
divisible by four.
Moreover `F` is a multiple of eight. For any actual law on full sign
matrices, the probability that this threshold algorithm succeeds is at
least

    1-E[F]/(8n).

Indeed failure has energy at least `8n`. A globally defined sampler with
`E[F]<8n` would give existence. Establishing that expectation bound is a
separate task; a Gibbs weight or a formal local moment tensor does not
by itself establish it.

The elementary move in this enlarged game is a single entry flip, which
is always defined. This lets a strategy temporarily leave the exact-margin
polytope while retaining a growing rigorous finish threshold. It does not
prove a universally winning strategy for the enlarged game.

## The gap above a one-entry error

Let \(4\mid n\) and \(n\ge64\). We prove that every sign square \(X\) with
\[
                         F=\|XX^{\mathsf T}-nI\|_F^2<16n
\]
has energy zero, \(8(n-1)\), or \(16(n-2)\). A matrix in the third case is two entries from a Hadamard matrix.

Write \(D=XX^{\mathsf T}-nI\) and \(D'=X^{\mathsf T}X-nI\). If both axes have constant sign product, all off-diagonal inner products are multiples of four. At a failure, the [pair-count bound](gram_pair_threshold.md) then gives \(F\ge16n\). Otherwise an axis has sign-product classes of sizes \(a,n-a\), where \(1\le a\le n/2\). The parity contribution \(8a(n-a)\) is at least \(24(n-3)>16n\) when \(a\ge3\). Thus the smaller mixed class has one or two labels. We first treat a singleton on either axis. The total product of the square is negative, so the other axis must also split with an odd smaller class, hence with one outlier. Move the exceptional row and column to position zero and make both all ones by sign changes. These changes preserve the class partitions.

Write \(u_i=D_{i0}\), \(v_j=D'_{j0}\) for \(i,j\ne0\). They are the
ordinary row and column sums and are congruent to two modulo four.
In the graph on the other \(n-1\) rows join a pair whose inner
product is nonzero. Define the column graph in the same way. Put
\[
 Q=\sum_{i,k\ne0}D_{ik}^2,\qquad
 E=F-8(n-1)=Q+2\sum_{i\ne0}(u_i^2-4).
\]
Every edge contributes at least 32 to \(Q\). Both \(Q\) and \(E\)
are multiples of 32, since same-class correlations are multiples of
four and \(u_i^2-4\) is a multiple of 32. The strict cutoff \(F<16n\) gives \(E<8n+8\). Since both \(E\) and \(8n\) are multiples of 32, \(0\le E\le8n\). At most \(Q/16\) bulk row vertices meet an edge. The same bound with the column Gram shows that both bulk graphs have at least \(n/2-1\) isolated vertices. At an isolated row \(i\) and an isolated column \(j\), the \((i,j)\) entry of \(DX=XD'\) gives \(u_i=v_j\). Call their common value \(\alpha\). If \(|\alpha|\ge6\), the isolated rows alone contribute at least \(64(n/2-1)>8n\) to \(E\). Thus \(|\alpha|=2\).

**Bounding the number of affected rows.** If a bulk row vertex \(i\) has only one neighbor \(h\), the same identity at every isolated column \(j\) gives \(u_i+D_{ih}X_{hj}=\alpha\). Hence row \(h\) is constant over the \(g\) isolated columns. If there are \(l\) distinct neighbors of such leaves, this rectangle has squared operator norm \(lg\), since each of its rows is constant up to sign. Now
\[
 lg\le\|X\|_{\rm op}^2\le n+\sqrt F<n+4\sqrt n
                   <4(n/2-1)\le4g .
\]
Thus \(l\le3\). Each tree component having an edge contains one of these neighbors. Every other component having an edge has at least as many edges as vertices. The number of nonisolated row vertices is therefore at most \(Q/32+3\). Transposing yields \(g\ge n-1-E/32-3\ge3n/4-4\).

Any row constant on those isolated columns would have absolute sum at least \(2g-n\ge n/2-8\). Every nonexceptional row sum has absolute value at most \(\sqrt{4+E/2}\le\sqrt{4+4n}< n/2-8\) for \(n\ge64\). Therefore neither bulk graph has a leaf. If \(k\) bulk row vertices meet edges, then \(k\le Q/32\), since every such vertex has degree at least two.

**Removing the bulk edges.** In a temporary integer matrix \(Y\), replace the corner \(X_{00}=1\) by \(1-\alpha\). Each bulk correlation with the corner line becomes \(u_i-\alpha\) or \(v_j-\alpha\). Thus the active columns of the new column defect occur only at the corner label and at nonisolated bulk columns. If the new column defect has \(c\) active labels, its other columns are mutually orthogonal signs of squared norm \(n\). Indeed the corner column, the only possible nonsign column, is active if the new entry is 3. The projector perpendicular to these inactive columns has constant diagonal \(c/n\). Every nonzero vector in its range must have at least \(n/c\) nonzero coordinates by Cauchy–Schwarz. Every column of the new row defect lies in this range by the Gram intertwining identity.

If either original bulk graph has no edges, then on that axis \(Q=0\) and all correlations with the exceptional label equal \(\alpha\). Hence \(E=0\). Otherwise let \(d\ge2\) be the least positive bulk degree over both axes. On an axis attaining the minimum, choose a vertex of degree \(d\). Its row of the new defect is nonzero and has at most \(d+1\) entries, including the corner. On the opposite axis there were at most \(E/(16d)\) nonisolated bulk labels, since every active label contributed at least \(16d\) to that axis's bulk energy. The projector inequality therefore gives
\[
                 n\le(d+1)\left(1+\frac{E}{16d}\right).
\]
Also \(16d(d+1)\le E\), because a graph of positive minimum degree \(d\) on its active labels has at least \(d+1\) such labels. Since \(E\le8n\) and \(d\ge2\), the right side is at most \(1+\sqrt{n/2}+3n/4<n\) for \(n\ge64\). This contradiction leaves only \(E=0\), or \(F=8(n-1)\), with the explicit one-entry repair above.

## Recovering the two entries at the next energy

Suppose some axis has two labels of minority sign product and \(F<16n\). Transpose to make these two labels rows. Their correlations with the other \(n-2\) rows cost at least \(16(n-2)\) in \(F\). Less than 32 remains. A single nonzero inner product within either class costs at least 32, and a cross-class correlation of magnitude at least six costs at least 64 more than a correlation of magnitude two. Thus both classes are internally perpendicular, all cross correlations have magnitude two, and \(F=16(n-2)\).

Let \(R\) contain the \(n-2\) majority rows. The residual \(K=nI-R^{\mathsf T}R\) has rank two, diagonal two and both nonzero eigenvalues equal to \(n\). Its off-diagonal entries are even integers of magnitude at most two. Consequently the length-\(\sqrt2\) vectors of a Gram representation of \(K\) lie on two perpendicular lines. The two lines partition the columns into groups of size \(n/2\), since each group contributes twice its size as an eigenvalue. The signs on each line can be recovered without a real factorization. Choose one pivot column per group. In its group the entries of that column of \(K\), divided by two, give a signed indicator; it vanishes in the other group. The two signed indicators are an orthogonal basis of the missing plane.

For either minority row \(x\), multiply its signs on each group by that group's signed indicator. Let \(t_1,t_2\le n/4\) count the mismatches from the respective majority signs. Projecting onto the missing plane averages independently on each group. Parseval in the \(n-2\) retained row directions therefore gives
\[
 4\sum_{j=1}^2 t_j\left(1-\frac{2t_j}{n}\right)
     =\operatorname{dist}(x,\ker R)^2
     =\frac{\|Rx^{\mathsf T}\|^2}{n}=\frac{4(n-2)}{n}.
\]
If \(t_1+t_2\ge2\), the sum on the left after division by four is at least one. If both vanish, it is zero. Thus \(t_1+t_2=1\). Correct this single discrepancy and undo the group signs. The result is a sign row in \(\ker R\). The two corrected rows must be perpendicular. In this plane two sign rows are either proportional or perpendicular, by the two equal group sizes. Proportionality would place the original two rows at distance at most two up to sign, whereas they were perpendicular and hence at distance \(n/2\). Both corrected Gram matrices now equal \(nI\). One change could only have repaired a matrix of energy \(8(n-1)\), so these two changes are necessary.

At every order admitting an ordinary Hadamard matrix the energy \(16(n-2)\) actually occurs. Flip two entries of one Hadamard row \(h\) and call the change vector \(z\). Then \(\|z\|^2=8\), \(z\cdot h=-4\), and Parseval in the original row basis gives \(F=2(n\|z\|^2-(z\cdot h)^2)=16(n-2)\).

For an arbitrary law on sign squares at these orders, compute \(F\), apply the indicated correction when \(F<16n\), and verify the resulting Gram. The probability of producing a Hadamard matrix is at least \(1-\mathbb E F/(16n)\). The argument gives a stopping and repair rule. It still requires a sampler to reach that range.

## Replay

    python -O -m theory.code.signed_gram_threshold --output /tmp/sign-threshold.json

The [replay](../code/signed_gram_threshold.py) checks one-entry perturbations at orders 4, 8, 16, 32 and 64 and two-entry repairs on both axes at order 64. Its two-entry decoder takes a second route to the same signs. A column position can correct a minority row only if flipping it cancels the dot product with *every* retained row. Intersecting these coordinate sets leaves precisely the one discrepancy proved above. The [independent test](../tests/test_signed_gram_threshold.py) uses an order-96 control with randomized row and column signs. It checks two flips in one line, two flips in different rows and columns with energy \(16(n-2)\), and the other rectangle parity where the energy is exactly \(16n\).

    python -m pytest -q theory/tests/test_signed_gram_threshold.py
