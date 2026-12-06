# Recovering missing quaternary rows from a panel of signs

Let \(P\) be a nonempty matrix of perpendicular fourth-root rows of width
\(N=2m\), with \(m\) odd. Suppose \(d\ge 1\) rows are missing. We seek
fourth-root rows perpendicular to \(P\), and identify two rows that differ
by a common fourth root. A short list of columns can sometimes determine
*all* these lines and decide whether the prefix completes.

## A test using at most d squared candidate lines

Let the rows of \(B\) span the orthogonal complement of the rows of
\(P\), with \(BB^*=NI_d\). The basis rows may have entries of arbitrary
magnitude. Suppose there is a set \(J\) of columns and a fourth root
\(g_j\) for each \(j\in J\) such that \(b_{ij}=g_j B_{ij}\) is a
real sign. Require that the following \(1+\binom d2\) real functions
of \(j\in J\) be linearly independent:
\[
                 1,\qquad b_{rj}b_{sj}\quad(1\le r<s\le d).
\]

**Theorem.** Check each basis row and, for each unordered pair of
basis rows \(r,s\), both rows
\[
 \frac{1+i}{2} B_r+\frac{1-i}{2} B_s,\qquad
 \frac{1-i}{2} B_r+\frac{1+i}{2} B_s.
\]
Keep the rows whose entries all belong to \(\{1,i,-1,-i\}\).
The survivors represent every eligible line exactly once. They are
mutually perpendicular. The prefix therefore completes if and only if
there are \(d\) survivors, in which case they give its unique completion
up to phases and reordering of the added rows. At \(d\ge3\), finding
\(d-3\) survivors already guarantees that all \(d\) will appear.
[Completion with three missing rows](quaternary_adjacent_column_completion.md#an-elementary-completion-for-the-last-three-rows)

To prove the list complete, write any eligible row as \(x=\sum_r c_r B_r\).
Its norm gives \(\sum_r |c_r|^2=1\). On the panel,
\[
        0=|g_j x_j|^2-1=2\sum_{r<s}\Re(c_r\overline{c_s})b_{rj}b_{sj}.
\]
The coefficients are therefore mutually perpendicular as vectors in
the real plane. At most two are nonzero. For a single coefficient,
the panel forces it to be a fourth root. With two nonzero coefficients
\(a,b\), the signs \(b_{rj}b_{sj}\) take both values on the panel by
independence. Thus both \(a+b\) and \(a-b\) are fourth roots. Multiply
the whole row by a fourth root to make \(a+b=1\). The possibilities
\(a-b=1,-1\) each set one coefficient to zero. The other two give the
displayed rows. Their coefficient vectors determine distinct lines.

The normalized Gram entry of any two listed rows belongs to
\(\mathbb Z[i,1/2]\), by orthogonality of \(B\). For any two *eligible*
rows, it also belongs to \(m^{-1}\mathbb Z[i]\). Indeed, dephase a row
of \(P\) to all ones by a common column operation. Each eligible row
has even numbers of imaginary and of real coordinates. Their coordinate
ratios likewise have even numbers of each, so both components of the
unnormalized Gram entry are even. Since \(m\) is odd, the two rings
of possible coefficients intersect here in the Gaussian integers.
A Gaussian integer of modulus at most one is zero or a unit, and a unit
would identify the two lines. This proves the orthogonality assertion.
[Divisibility of eligible row scores](quaternary_terminal_row_pools.md#a-determinant-test-at-any-deficiency)

This last calculation also explains a restriction on four-row Walsh
switches. Mix any subset of perpendicular *flat* rows using coefficients
in \(\mathbb Z[i,1/2]\), leaving at least one perpendicular flat row
outside the subset. A new flat row in their span has dyadic coefficients
which, as normalized Gram entries against the original rows, also lie
in \(m^{-1}\mathbb Z[i]\). Only one coefficient can be nonzero and it
is a unit. A global four-row Walsh reflection therefore produces only
the original lines in these widths. Local switches on selected columns
have a different hypothesis. Orrick, and later Crnković, Egan and Švob,
give examples of equivalent or inequivalent Hadamard matrices obtained
by local switching. [Orrick](https://doi.org/10.1137/050641727) ·
[Crnković–Egan–Švob](https://doi.org/10.1007/s10801-026-01548-1)

## Recovering the basis when only the panel is given

The theorem can be used without supplying the missing basis. Suppose its
hypotheses hold, with the panel and its phases supplied. The signs span
\(d\) rows on the panel: any real dependence, multiplied successively
by each sign row, would give a dependence among the listed functions.
The same holds over the complex numbers.

After applying the column phases on the panel, take a real row basis
\(S\) for the restriction of the residual row space to \(J\). Its
reduced row echelon form is real because the space has a real sign
basis. Write \(b=TS\) for the unknown sign basis. Compute the space of
real symmetric forms \(Q\) for which \(S_j^T Q S_j\) is constant in
\(j\), where \(S_j\) denotes a column. In sign coordinates this space
consists exactly of the diagonal matrices: independence forces every
off-diagonal entry to vanish. In the given coordinates it is therefore
\(\{T^T D T:D\text{ diagonal}\}\).

Choose two forms \(Q_0,Q_1\) in this computed space such that \(Q_0\)
is nonsingular and \(Q_1Q_0^{-1}\) has simple spectrum. The eigenlines
are the columns of \(T^T\). Scaling each corresponding row to have
first panel entry one recovers the sign rows up to individual signs.
Each extends uniquely through the restriction isomorphism to the
original residual space. Undo the panel phases and check the basis
Gram and the panel test before applying the theorem.

These choices of forms can be made by rational arithmetic. For a basis
\(Q_1',\ldots,Q_d'\) of the form space, use
\(Q(t)=\sum_{k=1}^d t^{k-1}Q_k'\). In the hidden diagonal coordinates
at most \(d(d-1)\) integer choices of \(t\) yield a singular form.
With \(Q_0\) fixed, at most \(\binom d2(d-1)\) choices give a repeated
eigenvalue. The forbidden polynomial for each pair is nonzero since the
basis spans the whole diagonal space. The eigenlines are rational since
each true sign row has rational coordinates in the rational echelon basis.

At odd \(d\), even the phases need not be supplied. Fix \(j_0\in J\)
and take the corresponding row of the residual Gram \(K=NI-P^*P=B^*B\).
Every entry \(K_{j_0,j}\) is a fourth root times a nonzero *odd* integer,
the signed sum of \(d\) units after gauging. The axis of each entry
therefore recovers the relative column phase modulo a sign. A common
fourth root is immaterial. The set \(J\) itself must still be identified.

## Arbitrary deletions from the symmetric Paley conference construction

Let \(q\equiv1\pmod4\) be an odd prime power and let \(H=C+iI\) be the
symmetric Paley conference construction of order \(q+1\). For *every*
choice of \(d\) deleted rows satisfying
\[
         q-d>\binom d2(3\sqrt q+d),
\]
the only constant-modulus-one rows perpendicular to the retained rows
are arbitrary unit multiples of the deleted rows. In particular this
holds uniformly for \(d=o(q^{1/4})\).

Use as the panel all finite field columns outside the deleted finite
labels. The infinity row on the panel is constant and the row labelled
\(r\) takes the values of the quadratic character \(\chi(x-r)\).
Consequently the pair products and the constant correspond to distinct
subsets of the deleted finite labels, each of size at most two. Two
different functions have inner product on the panel equal to the sum
of the character of the squarefree product indexed by their nonempty
symmetric difference. Its degree is at most four. The complete field
sum has magnitude at most \(3\sqrt q\) by Weil's bound, and omitting
the deleted finite labels costs at most \(d\). The Gram diagonal is
at least \(q-d\). The displayed inequality gives strict diagonal
dominance and independence. [Multiplicative character bound, Theorem A.1](https://link.springer.com/article/10.1007/s40879-021-00521-5)

The real-plane argument again permits only two nonzero coefficients,
and these would have purely imaginary relative product. At the column
bearing the first row's own label, that row takes the value \(i\) while
the other takes a real sign. Unit magnitude there forces the imaginary
part of the relative product to vanish as well. Thus exactly one
coefficient survives. This conclusion allows every complex phase, and
holds for every deletion in the stated range.

The [width-126 replay](../tests/test_quaternary_sign_panel_completion.py)
uses a different donor, the half-order quaternary restriction of a real
Paley matrix of order 252. Five rows are withheld. On a 14-column panel,
the product test has an 11-square minor with determinant \(65536\).
The recovered basis contains two rows with nonunit entries. Their two
mixtures, together with the other three basis rows, recover the whole
orthogonal square. This verifies the test at a known order. Its use at
a proposed order still requires a prefix with a qualifying panel and
enough surviving lines.
