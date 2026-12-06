# How many donor banks does a large panel need?

Suppose a width-\(N\) frame has \(N-d\) mutually perpendicular rows
with fourth-root entries. On a specified set of \(w\) columns, each row
is a phase multiple of a row from one of a few local donors. Each donor
is a bank of mutually perpendicular flat words of length \(w\). A bank
may be rectangular. We allow arbitrary fourth roots on all other
columns. A row that fits several banks can be assigned to any of them.

When \(w\) does not divide \(N\), a single bank forces \(d\ge w\).
With two arbitrary banks, writing \(N=sw+r\), \(0<r<w\), gives
\[
                d\ \ge\ \max\{r,\lceil (w-r)/s\rceil\}.
\]
On a panel containing more than half the columns and fewer than all of
them, even three arbitrary banks force \(d\ge\lceil w/4\rceil\), with
one possible exception, \(N=3w/2\). At that ratio the remaining
columns themselves contain a frame at one third the original width,
with deficiency at most \(\lfloor d/3\rfloor\).

For example, if \(N=2\bmod4\), \(3\nmid N\), and a majority panel
currently uses three banks, any full completion must have at least
\(\lceil w/4\rceil\) rows whose restrictions to this panel lie outside
all three. More generally, deleting the \(h\) rows that leave the
banks replaces \(d\) by \(d+h\) in each lower bound. The
[local-bank binary rank test](quaternary_rows_from_local_banks.md)
gives complementary restrictions when the words on several even
panels are known.

## The residual on the chosen columns

Let \(Y\) be the full row frame, and \(X\) its restriction to the
panel. Since \(YY^*=NI_{N-d}\), the matrix \(NI_N-Y^*Y\) is
positive semidefinite of rank \(d\). Its principal submatrix
\(NI_w-X^*X\) is positive semidefinite of rank at most \(d\).

Normalize the local words of each bank to unit length and complete
them to an orthonormal basis of \(\mathbb C^w\). If \(m_j\) rows
use its \(j\)-th line, they contribute \(w m_j\) times its rank-one
projection to \(X^*X\). Unused lines have count zero. For a single
bank the residual eigenvalues are exactly \(N-wm_j\). If \(w\nmid N\)
they are all positive. This proves the one-bank bound. For a full
frame, every line of a single local bank must occur \(N/w\) times.

For two banks write \(X^*X=w(A+B)\). Both \(A\) and \(B\) are positive
semidefinite with nonnegative integer spectra given by the local line
counts. Put \(\theta=r/w\) and \(C=(s+\theta)I-B\). Then \(C-A\)
is positive semidefinite of rank at most \(d\). Also
\(\operatorname{tr}(C-A)=d\), because every row of \(X\) has squared
length \(w\). The spectrum of \(A\) lies in \(\{0,\ldots,s\}\) and
that of \(C\) in \(\{\theta,1+\theta,\ldots,s+\theta\}\). In increasing
order each eigenvalue of \(C\) exceeds the corresponding eigenvalue
of \(A\) by at least \(\theta\), since \(C\succeq A\). Summing gives
\(d\ge w\theta=r\).

For the second bound, for each \(j=0,\ldots,s\) let \(h_j\) be the
number of eigenvalues of \(A\) at most \(j\) minus the number of
eigenvalues of \(C\) at most \(j\), with multiplicity. The rank bound
gives \(h_j\le d\). To see this, intersect the first spectral subspace with
\(\ker(C-A)\), where the two quadratic forms agree, and apply the
min-max principle. An eigenvalue \(a\) of \(A\) contributes \(s+1-a\)
to the sum of the \(h_j\). An eigenvalue \(b+\theta\) of \(C\)
subtracts \(s-b\). Consequently
\[
       (s+1)d\ \ge\ \sum_{j=0}^s h_j
           = w+\operatorname{tr}(C-A)-w\theta=w+d-r.
\]
This proves the claimed bound without any assumption about inner
products between the banks.

## Three banks on a majority panel

Let \(\lambda=N/w\in(1,2)\). Each assigned local line has multiplicity
at most one, since two occurrences would exceed \(N\) on that line.
Hence \(X^*X/w=P+Q+R\) for three orthogonal projections,
each projecting onto the span of the chosen lines of one bank. Here
the ranges of the three projections may overlap. Write
\[
              S=P+Q,\qquad V=\lambda I-S .
\]
Because \(V-R\) has rank at most \(d\), the identity
\(V^2-V=(V-R)V+(R-I)(V-R)\) gives
\(\operatorname{rank}(V^2-V)\le2d\). All but at most \(2d\)
eigenvalues of \(S\), counted with multiplicity, are therefore in
\(\{\lambda,\lambda-1\}\).

The spectrum of \(S\) in \((0,2)\) is symmetric about one. Indeed
\(P-Q\) anticommutes with \(S-I\), and
\((P-Q)^2=I-(S-I)^2\). It therefore carries an eigenspace at
\(z\in(0,2)\) bijectively to the eigenspace at \(2-z\). When
\(\lambda\ne3/2\) the reflections of the two specified eigenvalues
lie outside their pair, so their combined multiplicity is at most
\(2d\) as well. This gives \(w\le4d\). At \(d=0\) the possible
scalar sums of projections belong to the classical classification of
Kruglyak, Rabanovich and Samoilenko. The rank argument here applies
also to an incomplete frame. [Decomposition of a scalar matrix into
a sum of orthogonal projections](https://doi.org/10.1016/S0024-3795(03)00390-2)

At the exception write \(N=3t,\ w=2t\). Within any bank the local
panel rows are mutually perpendicular, so the corresponding tails
of length \(t\) are also mutually perpendicular. Each bank can thus
contain at most \(t\) selected rows. Their counts sum to \(3t-d\),
so the three tail deficiencies sum to \(d\). At least one tail
has deficiency at most \(\lfloor d/3\rfloor\). A full square requires
three complete fourth-root tail donors of order \(t\). For
\(N=2\bmod4\), this smaller order is again \(2\bmod4\). If the same
three-bank structure is available on the resulting tails at consecutive
levels, one can iterate the bound until the deficiency reaches zero,
provided enough such levels are present.

## More mutually unbiased banks

Another common choice uses \(b\) pairwise mutually unbiased full
banks on the panel. The inner product of normalized words from
different banks then has squared modulus \(1/w\). For any \(w\nmid N\),
this layout forces \(bd\ge w\). In particular, even a large finite
set of such banks cannot supply a full frame on a nondivisor panel.

It suffices to consider \(d<w\). Write \(M_i\) for the count
assigned to bank \(i\) and \(m_{ij}\) for its counts on individual
lines. The panel residual tested on the normalized \(j\)-th line
of that bank equals \(d+M_i-wm_{ij}\), since every row assigned to
another bank contributes exactly one in this direction.
Thus \(w m_{ij}\le d+M_i\). If \(M_i\) is a multiple of \(w\),
all its line counts equal \(M_i/w\). Otherwise a largest count is at
least \(\lceil M_i/w\rceil\), so
\(e_i=w\lceil M_i/w\rceil-M_i\le d\). All counts are at most this
ceiling. Put \(e_i=0\) in the divisible case.

Fill the \(e_i\) missing occurrences in each bank to reach its uniform
ceiling. Write \(e=\sum_i e_i\) and let \(F\) be the sum of the
normalized rank-one projections of all \(e\) added occurrences.
In these terms the original panel residual is
\[
                     NI_w-X^*X=(d-e)I_w+wF .
\]
If \(e<d\) the right side has rank \(w>d\). If \(e=d\), then
\(\sum_i w\lceil M_i/w\rceil=N\), contrary to \(w\nmid N\).
So \(e>d\). Positive semidefiniteness now requires \(F\) to have
rank \(w\). Thus \(w\le e\le bd\).

## A four-bank model at every odd half-width

There is a majority panel that passes the scalar projection test at
every \(N=2m\) with \(m\ge3\) odd. Take \(w=m+1=2s\), so
\(\lambda=N/w=2-1/s\). To construct four projections in dimension
\(w\) summing to \(\lambda I\), start with
\[
                 S=\operatorname{diag}(0,1/s,\ldots,(2s-1)/s).
\]
Pair every diagonal value \(x\in(0,1)\) with \(2-x\). On these two
coordinates use the rank-one projections onto the two unit vectors
\((\sqrt{x/2},\,\pm\sqrt{1-x/2})\). Their sum is
\(\operatorname{diag}(x,2-x)\). At diagonal value zero take two zero
projections, and at value one take one identity and one zero.
This writes \(S=P_1+P_2\), of respective ranks \(s,s-1\).
The diagonal of \(\lambda I-S\) reverses that of \(S\), so reversing
the coordinate order supplies \(P_3,P_4\) of the same two ranks.
This realizes the required Gram using real unit vectors. Constructing a
fourth-root row would additionally require flat entries on the chosen
coordinates and on their complement.

## Testing candidate banks in pairs

Take \(w=2s\) and \(N=2w-2\). Choose four internally orthogonal
fourth-root row lists of width \(w\), with respective heights
\(r_i\) summing to \(N\). The column Gram of their vertical stack is
\(NI_w\) **if and only if** all six pairs pass the following test.
For a pair of lists \(i,j\), set \(b=r_i+r_j-(w-2)\). Require
\(b\in\{0,1,2\}\) and
\[
    \sum_{u\in i,\,v\in j}|uv^*|^2
        =\frac{4s(s-1)(s-2)}{3}+2s(s-1)b .
\]
Thus candidates for the four lists can be compared two at a time.
Each choice of four mutually compatible lists gives an exact panel.

For necessity let \(P_i\) be the orthogonal projection onto the
conjugate row span of list \(i\). Then \(\sum_iP_i=\lambda I\) for
\(\lambda=2-1/s\). Write \(S=P_i+P_j\); the other two projections
sum to \(\lambda I-S\). Eigenvalues of the sum of two projections
in \((0,2)\) pair with their reflections about one with equal
multiplicities, as proved above. The spectrum of \(S\) lies in
\([0,\lambda]\). A value strictly between zero and \(1/s\) would
reflect beyond \(\lambda\). For \(x>1/s\), reflecting first in the
spectrum of \(S\) and then in that of \(\lambda I-S\) gives
\(x-2/s\) with the same multiplicity. It follows that the eigenvalues
lie on the two lists
\[
       0,2/s,\ldots,(2s-2)/s,\qquad
       1/s,3/s,\ldots,(2s-1)/s ,
\]
with constant multiplicity along each list. Their multiplicities sum
to two by dimension. The lists sum respectively to \(s-1\) and \(s\),
so the odd list has multiplicity \(b\) by the trace of \(S\).
The stated formula follows by summing their squares and using
\(2\operatorname{tr}(P_iP_j)=\operatorname{tr}(S^2)-r_i-r_j\).
The eigenvalue grids also occur in Volčič's treatment of the
irreducible four-projection representations. [Volčič, Proposition 4.4](https://quantum-journal.org/papers/q-2024-03-21-1292/)

For sufficiency let \(K\) be the column Gram of the stack.
It has trace \(wN\). Within a single list only diagonal inner
products contribute to \(\operatorname{tr}(K^2)\), giving \(Nw^2\)
over all four lists. Twice the sum of the six displayed cross energies
supplies the rest. Since the six values of \(b\) sum to six, this
gives \(\operatorname{tr}(K^2)=wN^2\). Thus
\(\operatorname{tr}((K-NI)^2)=0\), proving the claim.

There is a fast parity test for any pair whose heights sum to \(w\).
Its square stack \(H\) has the odd grid twice, so
\(\lvert\det H\rvert^2=[2^s(2s-1)!!]^2\) and
\(v_{1+i}(\det H)=2s=w\). Dephase its first row and column, subtract
the first row from each other row, and divide the \((w-1)\)-square
interior by \(1+i\). The resulting determinant has valuation one.
Reduction modulo \(1+i\) therefore has rank \(w-2\), since exactly
one Smith factor is divisible by that prime. The reduced matrix
records precisely which entries of the dephased interior are imaginary.
Taking differences within each donor and then one difference between
donors shows that their two within-donor binary ranks sum to at least
\(w-3\). In particular the two donor lists cannot both be equivalent
to real ones for \(w\ge4\), even if they use different column phases.

These conditions certify the Gram of the chosen panel. A tight panel
can have no further flat column even when each of its four banks
belongs to a complete local donor. A ten-by-six example is checked
by enumerating every possible five-coordinate half of a new column
and finding no opposite score in the other half.
[Pair screening and library search](../code/quaternary_four_bank_profiles.py) · [Exact examples and nonextension test](../tests/test_quaternary_four_bank_profiles.py)

## An exact four-column increase from completed local banks

The following step retains the fourth-root alphabet. It produces an
orthogonal frame at the larger width and identifies the additional
completion needed to repeat the step.

Use an even integer \(t\ge2\) as the majority panel width at the old
order \(n=2t-2\). Suppose that \(A\) has \(n\) fourth-root rows on
that panel, \(A^*A=nI_t\), and that its rows, up to phase, are
assigned to four supplied square fourth-root Hadamard donors of order
\(t\). A majority panel from a full input frame with these local donors
meets all the hypotheses. A donor line can occur at most once, since
two occurrences would contribute \(2t>n\) in its normalized direction.

Remove the assigned lines from each donor and stack the remaining
rows in a matrix \(T\). There are \(4t-n=2t+2=N\) such rows and
\[
                          T^*T=4tI_t-A^*A=NI_t .
\]
Thus \(T^*\) already gives \(t=N/2-1\) mutually perpendicular
fourth-root rows at order \(n+4\). Each local donor can be chosen
independently from any of its completions containing the assigned
lines, since its contribution after subtraction is fixed.

To obtain a full square at the new order, one must fill the \(t+2\)
complementary columns with a fourth-root matrix \(Z\) satisfying
\[
                        ZZ^*=NI_N-TT^* .
\]
This condition is necessary and sufficient, since the concatenation
\([Z\mid T]\) then has row Gram \(NI_N\). Rows of \(Z\) from the same
donor group are mutually perpendicular because their rows in \(T\)
are perpendicular. Thus \(Z\) is again a majority panel using four
banks, now at width \(t+2\). To perform the next four-column increase
one must also complete those local banks to order \(t+2\). This
identifies both requirements for an induction from one exact order to
the next. A solution of the scalar projection equation alone does
not supply the two flat completions.

There is a bounded test when \(d\) rows of the old frame are missing.
Write \(A\) for its \((n-d)\)-row panel and \(E=nI_t-A^*A\), of rank
at most \(d\). Use the same four local donors. After removing the
assigned lines their remaining \(N+d\) rows have column Gram
\(NI_t+E\). To obtain the exact \(N\)-row tail by deleting \(d\) of
them, it suffices to inspect at most \(4d\) individual donor rows.
Indeed a deleted row \(v\) must have \(v^*\in\operatorname{ran}E\).
If the outer products of the deleted rows sum to \(E\), every vector
in \(\ker E\) is perpendicular to each such row. In each bank at most
\(\operatorname{rank} E\) unused lines can pass that test, by
orthogonality. Enumerate the size-\(d\) subsets of the surviving
labeled rows and check their sum of outer products against \(E\).
Success gives \(t\) exact rows at the larger width. Failure rules out
this deletion from these donors.

### What a column of the new complement must do

Take \(t=2s\ge4\) and let \(r_i\) count the old rows assigned to
bank \(i\). The projections onto the four used subspaces sum to
\((2-2/t)I\), so any two of the subspaces have zero intersection.
Therefore \(r_i+r_j\le t\). Applying this bound to the other two
banks and using \(\sum_i r_i=2t-2\) gives \(r_i+r_j\ge t-2\).
These bounds leave just three patterns, up to bank order:
\[
(s,s,s-1,s-1),\qquad (s,s,s,s-2),\qquad
(s+1,s-1,s-1,s-1).
\]
Indeed the largest and smallest counts differ by at most two.
If the largest exceeds \(s\), the other three are at most \(s-1\),
and the total forces the third pattern. If the largest is \(s\),
there are exactly two units of deficit from four copies of \(s\).

Write \(T_i\) for the unused rows of bank \(i\). A prospective
column \(z=(z_i)_{i=1}^4\) of the new wing needs
\(\sum_i v_i=0\), where \(v_i=T_i^*z_i\) and each entry of \(z_i\)
is a fourth root. Since \(T_iT_i^*=tI\),
\(\|v_i\|^2=t(t-r_i)>0\). The possible scores from banks \(i,j\)
lie in subspaces whose intersection has dimension \(t-r_i-r_j\),
the codimension of the sum of their used subspaces.

No proper nonempty subset of the four scores can sum to zero.
The only possible partition would be into two cancelling pairs.
For each such pair we need \(r_i=r_j\), by the norms, and
\(t-r_i-r_j>0\), by the intersection. The two positive intersection
dimensions would both be even, but their sum is two. In particular,
flipping or rotating an arbitrary proper subset of the four groups
cannot supply another eligible column.

For the middle pattern \((s,s,s,s-2)\), with \(s\ge3\), even allowing
different phases on all four groups gives only global multiples of
the original column. Two distinct phases would split the scores into
two vanishing sums. With three distinct phases, subtract the original
score relation multiplied by the repeated phase. The two singleton
scores must be proportional, and the ratio of their squared norms
must be \(1,2\), or \(1/2\), by the distances between fourth roots.
Two size-\(s\) used banks have zero score-space intersection. Pairing
a size-\(s\) bank with the size-\((s-2)\) bank gives squared-norm
ratio \((s+2)/s\) or its inverse, which excludes the other possibility.
Finally put four distinct phases in the order \(1,i,-1,-i\).
The two equations then give
\[
    v_1+v_3=-(v_2+v_4),\qquad v_1-v_3=-i(v_2-v_4).
\]
The parallelogram law requires \(r_1+r_3=r_2+r_4\), impossible for
this rank pattern. A new column in this case must vary entries within
a group.

## Two successive flat extensions

The same choice of order-ten matrix can both receive the first transfer
and supply the second. Encode a
projective four-word \((1,i^a,i^b,i^c)\) by \(16a+4b+c\). The first
four columns of the [Paley donor of order six](../code/quaternary_fiber_donors.py)
use the six lines \(63,18,4,33,40,10\). Take the four local banks
\[
 (0,10,34,40),\quad(2,8,37,47),\quad
 (4,18,44,58),\quad(9,23,33,63).
\]
Each quadruple is a complete orthogonal bank of width four. The ten
lines left after deletion are precisely the first four coordinates of
the order-ten square below, in exponent notation.

~~~text
0000000000
0002231123
0020123220
0021302312
0113223002
0202033211
0211021333
0230102132
0233211310
0322310131
~~~

Number its rows from zero. Its last six coordinates form four
orthogonal banks, with row indices \((0,5),(1,2,6,8),(7,9),(3,4)\).
To reach width fourteen, complete the four banks to order six.
The following matrix records the chosen completions and the resulting
order-fourteen square together.

~~~text
00212300000000
01230233331111
02013203210022
02132013130231
00002020322021
03121112002012
00000322010202
00321100223202
01233002312333
02312322232103
01020220102330
02211121310220
03103201122210
03330031130023
~~~

Split this array into consecutive groups of \(4,2,4,4\) rows. In each
group its first six columns are precisely the words to append to the
corresponding width-six bank above. Thus the four local Grams are
\(6I_6\), and the full matrices in the displays have Grams \(10I_{10}\)
and \(14I_{14}\). The last eight columns of the order-fourteen square
give the second flat Naimark complement. These two transitions verify
the mechanism at the stated widths. An existence proof on an unbounded
sequence still needs a rule producing the flat complements at each step.
