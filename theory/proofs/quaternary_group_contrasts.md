# Which physical row patterns can extend a grouped frame?

The [row sampling theorem](quaternary_rows_with_shared_group_choices.md)
chooses donor positions by varying labels. Once all descendants of a
placement are present, the next row must be perpendicular to every
physical row in each occupied group. Here we characterize the linear
constraints this imposes on the changes *within* a group. At odd index
a single nonconstant physical word multiplied by a phase at each group
cannot give even one more row. Switching physical entries only in
selected groups can succeed. [Constructions with variable physical entries](quaternary_group_contrast_choices.md)

Use the [paired scalar-group construction](quaternary_scalar_group_frames.md)
at \(N=n/2=2m\) complex columns, \(m\) odd. Write \(n=\ell G+M\),
\(\ell=t-1,\ G=gh,\ t,h\) multiples of four. After compression there
are \(q=G/2\) labels with \(\ell\) physical columns per label, followed
by \(M/2\) tail columns. Let \(I\) be the set of \(s>0\) occupied
labels. The native frame includes all \(\ell s\) descendants.

Write a prospective row as a conjugated column in the native kernel.
Its bulk entries are an array with \(q\) physical words of length
\(\ell\). Center each such word by subtracting its own average. We call
the resulting rows the contrasts and write \(Z\) for their \(q\)-by-\(\ell\)
matrix. The tail has the same score at all \(\ell\) rows of a label
and therefore drops out of the contrast equation.

## The contrast equation

Let \(\widetilde U,\widetilde W\) be the Gaussian integer matrices of
the two paired outer design coefficients of weights \(a,c\). Here one
reads each real two-by-two block as complex multiplication, before
scaling signs to fourth roots. Set
\[
 A=\widetilde U\otimes H,\qquad D=\widetilde W\otimes I_h ,
\]
where \(H\) is the symmetric spatial Hadamard matrix. The normalized
symmetric Hadamard core \(S\) of size \(\ell\) has \(S^2=tI-J\).
On centered physical words, \(S^2=tI\). Subtracting the physical row
average in each occupied label from the [bulk equations](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)
gives exactly
\[
                         (A_I Z)S=2D_I Z .                         \tag{1}
\]
The common scalar from compression cancels. The coefficient identities give
\(AA^*=ahI,\ DD^*=cI,\ AD^*+DA^*=0\). In particular \(D\) is
invertible: \(n=tah+4c\equiv4\bmod8\) makes \(c\) odd.
Equation (1) handles equality of all scores within each occupied
label. The group means and the donor-tail cancellation remain to be checked.

**A pure product fails.** Suppose the prospective bulk word is
\(y_j v_\lambda\) at label \(j\) and physical position \(\lambda\),
where both factors are fourth roots. If \(v\) is nonconstant, let \(w\)
be its nonzero centered part. At any one occupied label (1) reads
\((Ay)_i wS=2(Dy)_i w\). Modulo \(\pi=1+i\), every fourth root
equals one, and a Gaussian integer agrees with its squared norm. Hence
\((Ay)_i=0\bmod\pi\), because \(h\) is even, and
\((Dy)_i=c=1\bmod\pi\). The latter coefficient is nonzero, forcing
\((Ay)_i\ne0\). Thus \(w\) is an eigenvector with eigenvalue
\(\lambda=2(Dy)_i/(Ay)_i\in\mathbb Q(i)\). The eigenvalue is real
and has square \(t\), hence is an even integer. But
\((Dy)_i=(\lambda/2)(Ay)_i\) contradicts the two residues.

There is also a dimension requirement independent of that parity
argument. Constant-bulk columns and unrestricted tails have dimension
\((G+M)/2\). Orthogonality to the native rows imposes exactly \(s\)
equations there, one per occupied label, independent by the donor row
Gram. A frame reaching \(N-3\) above the given \(\ell s\) rows
therefore needs at least \((\ell-1)(q-s)-3\) further rows with
nonconstant physical words. Each of those requires a bulk that does
not separate as the pure product above.

## Exact dimension for a prescribed space of physical patterns

Work over \(K=\mathbb Q(i)\). Let \(V\subseteq\mathbf1^\perp\) be a
fixed \(p\)-dimensional space of physical row patterns. Put
\[
 T=V\cap VS,\quad e=\dim T,\qquad
 \nu=\dim\ker\begin{pmatrix}A_I\\D_I\end{pmatrix}.
\]
Then the space of solutions of (1) with all rows of \(Z\) in \(V\) has
dimension
\[
                         (p-e)\nu+e(q-s).                          \tag{2}
\]
Indeed \(TS=T\) because \(S^2=tI\) on contrasts. Choose a
complement \(U\) of \(T\) in \(V\). The sum \(T+U+US\) is direct:
if \(uS\in V\) for \(u\in U\), then \(uS\in T\) and \(u\in T\).
The coefficients of a basis of \(U\) in (1) and those of its image
under \(S\) must vanish separately, giving \(\nu\) choices of
dimension for each basis pattern. On \(T\), extend scalars to include
\(\sqrt t\) and diagonalize \(S\). For an eigenvalue \(2r=\pm\sqrt t\),
\[
                   (D-rA)(D-rA)^*=(c+r^2ah)I=(n/4)I .
\]
The \(s\) selected rows are independent, leaving \(q-s\) dimensions
for each eigenvector. Extension of the ground field preserves nullity.
This proves (2). It is a count of linear constraints, before imposing
the fourth-root entries.

For a rank-one pattern, choose a nonconstant physical template and two
of its positions at which it differs. The difference at those positions
in each group gives its amplitude up to a fixed scale. Its possible
values are \(0,\ \pm2,\ \pm2i,\ \pm1\pm i\). For a fixed template
the amplitude space has dimension at most \(q-s\) by (2). Some
coordinates of that dimension determine the amplitude vector by
interpolation. Trying at most \(9^{q-s}\) assignments on them therefore
lists all possible differences before fitting the group offsets and tail.
Nonconstant rank-one patterns with some constant groups do occur.
At width 26 the direct check exhibits a seventh row of this kind on
six fixed rows, and a different choice achieves contrast rank two.
[Exact Gaussian ranks, roots and Grams](../tests/test_quaternary_group_contrasts.py)

## A placement that forces at least two physical patterns

Suppose \(a>0\) and \(s\ge 3q/4\) with \(q=gh/2\) as above. One can
place the \(s\) donors so that \(\nu=0\). To see this, partition the
\(h\) spatial positions into two equal sets \(L,R\). The submatrix
\(H_{R,L}\) has squared Frobenius norm \(h^2/4\) and operator norm at
most \(\sqrt h\), so it has at least \(h/4\) independent columns.
Choose \(h/4\) of their labels \(L_0\). All unused group labels fit
within the spatial positions \(L_0\), each of which has \(g/2\)
coarse labels. Make precisely such a placement.

If \(D_I y=A_I y=0\), then \(Dy\) vanishes off \(L_0\).
Invertibility of \(\widetilde W\) on each spatial fiber shows that
\(y\) itself is supported on \(L_0\). On the fully occupied positions
\(R\), the other equation acts by
\(\widetilde U\otimes H_{R,L_0}\), which has independent columns
because \(a>0\). Hence \(y=0\), as required. This choice is available
on the near-full frames when \(s/q\) approaches one. It can be made
before sampling labels whenever enough fixed donors occupy the
complement of \(L_0\).

For this placement take the *actual* span \(V\) of the physical
contrasts of an eligible row. Since the common kernel is zero, the
proof of (2) forces all its components on \(U\) to vanish; hence
\(V=VS\). If \(t\) is nonsquare, this gives \(V\) the structure of
a vector space over \(\mathbb Q(i,\sqrt t)\) via the action of \(S\).
Its dimension over \(\mathbb Q(i)\) is even. In particular every
nonconstant eligible row has contrast rank at least two. Nonsquare
dyadic \(t\) in the shared-label theorem may be chosen within a factor
four of the required lower bound, leaving all estimates unchanged.
This proves a requirement on continuation from a *fixed placement*.
Other placements admit the explicit rank-one choices above.

## A common equation for all physical position pairs

Put \(b=M/2\), so \(N=\ell q+b\). Write \(d=N-\ell s\) for the
number of missing rows and \(P_\ell=I_\ell-J_\ell/\ell\) for centering
on the physical positions. Keep the \(\ell s\) prescribed rows.
For each added row \(r\), let \(Z_r\) have as its \(q\) rows the
centered physical words of that row, written in row convention. If
the extension is a square of Gram \(NI\), then
\[
           \sum_{r=1}^d Z_r^* Z_r=N(q-s)P_\ell .                   \tag{3}
\]
In particular, for every \(\lambda\ne\eta\) separately, the original
uncentered entries \(z_{rj,\lambda}\) obey
\[
   \sum_{r=1}^d\sum_{j=1}^q |z_{rj,\lambda}-z_{rj,\eta}|^2
       =2N(q-s).
\]

To prove (3), fix a column \(v\perp\mathbf1_\ell\). Apply the full
column Gram to each input \(e_j\otimes v\), extended by zero on the
tail, and sum over \(j\). The result is \(Nq\|v\|^2\). On the physical
rows of a retained label \(i\), the output from \(j\) is
\((A_{ij}Sv-2D_{ij}v)/(1+i)\), by the compression above. Summing its
squared norm over \(j\) gives
\[
    \tfrac12(tah+4c)\|v\|^2=N\|v\|^2.
\]
Indeed \(\|Sv\|^2=t\|v\|^2\), the form \(v^*Sv\) is real, and
\(\operatorname{Re}(AD^*)_{ii}=0\). Subtract this contribution for
each of the \(s\) labels. The remaining quadratic form on contrasts
is \(N(q-s)\|v\|^2\), and both sides in (3) kill \(\mathbf1_\ell\).

This also counts physical entries that would have to change in a
construction based on words constant within each group. If \(k\)
entries of a fourth-root word differ from its nearest constant
fourth-root word, its centered squared norm is at most \(4k\).
Indeed subtracting the mean minimizes the squared distance over all constants.
Taking traces in (3) shows that the missing rows require at least
\(N(q-s)(\ell-1)/4\) such changes in total. If the frame reaches
height \(N-u\), the bound is \(N((q-s)(\ell-1)-u)/4\) whenever this
is positive. To see this, adjoin \(u\) ordinary complex rows of
squared norm \(N\) to complete the Gram. Each contributes at most
\(N\) to the missing centered energy.

## Sign patterns realizing the physical moment

One can satisfy (3) simultaneously on all position pairs using two
families of sign words. For the following construction use a full
terminal donor, so \(s=b\). Write \(c_0=N(q-s)\) and \(t=\ell+1\).
The order choice gives \(q=gh/2\equiv0\bmod4\), since \(4\mid g,h\),
and \(s\equiv N\equiv2\bmod4\), since \(n=\ell gh+M\equiv4\bmod8\).
Consequently \(c_0\equiv4\bmod8\).

The \(\ell\) centered rows of the normalized symmetric Hadamard core
\(S\) give a sum of outer products equal to \(tP_\ell\). If \(8\mid t\),
these words together with constant words cannot by themselves give
(3), even after arbitrary fourth-root phases on whole words. Indeed,
write their multiplicities as \(u_1,\dots,u_\ell\).
The core preserves the contrast space, and \(S/\sqrt t\) is
orthogonal on it. Conjugating (3) on that space would give
\[
      P_\ell\operatorname{diag}(u_1,\ldots,u_\ell)P_\ell
            =(c_0/t)P_\ell .
\]
Testing \(e_i-e_j\) yields \(u_i+u_j=2c_0/t\) for every pair.
As \(\ell\ge3\), all the \(u_i\) would equal \(c_0/t\), which is not
an integer. This applies when every word uses the same labeling of
the core's physical positions.

For the second family use \(w_\lambda=\mathbf1-2e_\lambda\), one
word for each physical position. Their centered outer products sum
to \(4P_\ell\). Write \(c_0=tL+R\) with \(0\le R<t\). Both \(t\)
and \(c_0\) are divisible by four. Take \(L\) copies of the entire
first family and \(R/4\) copies of the entire second family.
Fill the other slots with constant signs. This satisfies (3) exactly
whenever \(qd\ge\ell(L+R/4)\). The choice of any constant
fourth-root phase on any word, and the assignment of the words to
the \(qd\) row and group slots, leave (3) unchanged.

There is room at the [density-one widths](scalar_group_compatible_tail.md#which-tail-lengths-suffice).
In fact \(d=b+\ell(q-s)\) and
\[
     qd-\ell c_0/t
       = bq+\ell(q-s)(q-b)/t\ \ge bq .
\]
The second family costs at most \(\ell t/4\) slots beyond \(\ell c_0/t\).
At these widths \(b\asymp q\asymp n/t\), and \(t\) is a fixed
power of \(\log n\) up to constant factors, so \(bq\gg\ell t\).
The same density-one order choice permits \(8\mid t\) when the
first-family obstruction is wanted: choose its prime \(\ell\) in
the class \(7\bmod8\) in the prescribed dyadic interval, by the
prime number theorem at fixed modulus eight. The subsequent
representation estimates require only the size of \(\ell\), its
primality, and \(\ell\equiv3\bmod4\). [Choice and use of the prime](scalar_group_density_one.md#choosing-both-paley-inputs)

Equation (3) sums over group labels. To obtain actual extension rows
the same assignments must also solve (1) at every individual retained
label, match the tail scores and give mutual row orthogonality.
Finding an assignment with those properties remains open. A [separate choice of orthogonal
tail and contrast columns](quaternary_scalar_group_frames.md#choosing-the-tail-and-a-frame-for-the-missing-contrasts)
accounts for their dimensions.
