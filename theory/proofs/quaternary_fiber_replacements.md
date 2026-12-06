# Polynomially many extra quaternary rows at each prescribed odd index

Let \(\mu_4=\{1,\mathrm i,-1,-\mathrm i\}\). There is an absolute
\(\delta>0\) such that every sufficiently large odd \(m\) has the
following construction at width \(N=2m\). Choose quaternary Hadamard
matrices of orders \(a,b\), with \(a+b=N\) and
\(d=b-a\asymp N^{1-\delta}\). A fixed frame formed by joining all
\(a\) rows of the smaller matrix to \(a\) rows of the larger one
admits \(R\gg N^\delta\) further row positions. Each has at least
\[
           \exp(cN^{1-3\delta}\log N)
\]
distinct labeled candidate rows, for an absolute \(c>0\). Choosing
any one from each position gives \(a+R\) mutually orthogonal rows.
Cohn's doubling gives \(2(a+R)\) orthogonal sign rows of length
\(4m\). Here \(R\) is small compared with the width difference \(d\),
so the resulting height is below \(N/2\).
[Doubling map](quaternary_sources_at_odd_indices.md#cohns-doubling-map-and-its-inverse)

One explicit choice gives \(R\gg N^{1/5}\) and
\(d\asymp N^{99/100}\). More generally every exponent
\(\gamma<13/60\), \(\gamma>0\), can be obtained in \(R\gg N^\gamma\)
with \(d=O(N^{1-\beta})\) for some fixed \(\beta>0\).
The [choice of donors below](#an-explicit-exponent-for-every-odd-index)
uses only powers of two and three in the progression modulus. Taking
an odd number of pivots also makes *one common extension of the
imaginary supports* available to every choice of rows.

The previous construction assigns each pivot a separate column marker
and matches every smaller-panel row on all those columns. Here every
pivot uses the *same* marker. This leaves an inner product of size two
between each added row and the other old pivots. We remove these
inner products in pairs by replacing complete fibers of two different
sizes. [The construction with distinct markers](quaternary_tensor_row_families.md#matching-the-marker-columns)

## The two donor matrices

Use the [prescribed-width order split](quaternary_tensor_row_families.md#choosing-the-orders)
with \(\eta=2\delta\) sufficiently small. It gives
\(u,v\asymp N^\eta\), where \(u\) is dyadic, \(v=s_0^2+1\) for
an odd prime \(s_0\), and \(\gcd(u,v)=2\). The small matrix
is \(A=C+\mathrm i I\) for a symmetric Paley conference matrix
of order \(a\). The large matrix is
\[
               W_u\otimes V_v\otimes H_h,\qquad uvh=b,
\]
where \(W_u\) is Walsh, \(V_v\) is a quaternary Hadamard matrix and
\(H_h\) is a real Hadamard matrix. The argument that follows works
for any quaternary Hadamard matrix at the smaller order \(a\).

Fixing the last column index gives a slice with \(uv\) entries.
Fixing also the second index leaves a whole \(u\)-fiber. Fixing
instead the first index leaves a whole \(v\)-fiber. On a \(w\)-fiber
with \(w=u\) or \(v\), a donor row is a scalar from \(\mu_4\) times
its row of the varying factor. Restrictions of two rows with
different labels in that factor are orthogonal on the entire fiber.

Put \(T=b/u+b/v\) and take \(R=\lfloor d/(4T)\rfloor\). Then
\(R\asymp N^\delta\). Give each pivot a distinct label in each of
the first two factors, and reserve one more unused label in each
factor. For the \(a-R\) ordinary rows, avoid all these labels in
the respective factors. This excludes at most \((R+1)T<d/2\)
large-panel rows for large \(N\), so the required injection exists.
Each pivot is the only retained row using its label in either
factor. Write \(A_r,B_r\) for the matched rows.

## What the common marker leaves to correct

Fix one column \(c\) of \(A\) and a column \(j\) of the tail donor.
Phase the small rows to have \(A_r(c)=1\). Phase \(B_r\) so that
\(B_r(j)=1\) for pivots and \(B_r(j)=-\mathrm i\) for ordinary
rows. The fixed rows are \([A_r,-B_r]\) and are mutually orthogonal.

The mask \(S_i\) for an added row is a disjoint union of whole fibers
of size
\[
                s=d/2+1 .
\]
Here \(s\) is even, since \(d/2=m-a\) is odd. All masks contain
\(j\). We choose them below so their pairwise symmetric differences
are unions of whole \(u\)-fibers. For pivot \(i\), form \(x_i\) by
multiplying \(A_i(c)\) by \(\mathrm i\). Start its tail \(y_i^0\)
from \(B_i\), use multiplier \(-1\) on \(S_i\) and \(+1\) elsewhere,
and replace the multiplier at \(j\) by \(\mathrm i\).

Use the inner product linear in its first argument. The pivot's
own scores against the unsigned donor panels agree:
\[
 \langle x_i,A_i\rangle=a-1+\mathrm i,\qquad
 \langle y_i^0,B_i\rangle=b-2s+1+\mathrm i=a-1+\mathrm i .
\]
Against another native row \(r\), the head score is \(\mathrm i-1\).
The unrestricted tail score and the restriction to \(S_i\) vanish
by orthogonality. The tail marker alone contributes
\[
          (1+\mathrm i)B_i(j)\overline{B_r(j)}.
\]
This is \(\mathrm i-1\) at ordinary rows and \(1+\mathrm i\) at every
other pivot. Thus for every ordered pair of distinct pivots \(i,l\)
we must add exactly \(-2\) to \(\langle y_i^0,B_l\rangle\).
Between two prospective new rows the heads are already orthogonal,
since they used the same column phase on the small donor. Their
baseline tails are orthogonal as well: the common marker phase has
unit modulus and the sign masks differ on whole \(u\)-fibers.

## Correcting all ordered pairs

Choose integers \(e,f\) with \(eu+fv=-2\), \(|e|\le v\) and
\(|f|\le u\). They exist since \(u/2\) and \(v/2\) are coprime.
For each ordered pair \(i,l\), take \(|e|\) pairs of \(u\)-fibers
and \(|f|\) pairs of \(v\)-fibers, all disjoint across the ordered
pairs and away from the marker. In each fiber pair call one the
target and the other its companion. For \(i<l\), keep the targets
outside *every* mask and the companions inside. For \(i>l\), put
the targets inside every mask and the companions outside.

On a target of size \(w\), replace pivot \(i\)'s entire tail segment
by \(\sigma B_l\) restricted to that fiber. Set \(\sigma\) to
the sign of \(e\) at size \(u\) and the sign of \(f\) at size \(v\);
zero coefficients use no fibers. On each companion use a donor row
whose label in its varying factor is the reserved unused one.
All entries remain fourth roots. Only the tail of row \(i\) changes.

The old restricted score against \(B_l\) on either fiber was zero.
The new target contributes \(\sigma w\), the companion zero.
Against any retained row other than \(i,l\), both the old and new
scores are zero on both fibers. Against \(B_i\), the old scores on
the target and its companion were \(+w,-w\) in some order. The
new scores are both zero. Summing all pairs for this ordered pair
therefore changes only the score against \(B_l\), by \(eu+fv=-2\).
Every added row is now orthogonal to all the native joined rows.

To compare two modified tails \(y_i,y_l\), take \(i<l\). The edits
in different rows have disjoint support, so no product of two changes
occurs. In \(\langle y_i-y_i^0,y_l^0\rangle\), an edit made for
any pivot other than \(l\) contributes zero. For the edits aimed
at \(l\), its baseline is \(+B_l\) on the targets and \(-B_l\) on
the companions. The companions have zero score against \(B_l\);
the targets give a total of \(-2\). In the opposite direction,
\(\langle y_l-y_l^0,y_i^0\rangle\) equals \(+2\), because all
targets for the ordered pair \(l,i\) lie inside \(i\)'s mask.
Taking the conjugate in this second term preserves its real value.
The two changes sum to zero. This proves mutual orthogonality for
any choices of the masks having the stated fiber properties.

## Space for the replacements and for independent choices

Four distinct slices suffice per ordered pair, one for each choice
of fiber size and target or companion, since a slice holds \(v\)
parallel \(u\)-fibers or \(u\) parallel \(v\)-fibers. Reserve
separate slices this way for all ordered pairs, and one more for
the marker's whole \(u\)-fiber. Include the mandatory inside fibers
and the marker fiber in every mask. Leave all other columns of
the reserved slices outside. The selected size is even and the
number of reserved columns is
\[
            O((R^2+1)uv)=O(N^{6\delta})=o(d)
\]
for the small fixed \(\delta\) in the order split.

The remaining required size \(s'\asymp d\) is even. Choose
\(0\le V<u/2\) with \(s'-Vv\equiv0\bmod u\), and include \(V\)
whole \(v\)-fibers from a fresh slice in every mask. There remain
\(U=(s'-Vv)/u\asymp d/u\) whole \(u\)-fibers to select, since
\(uv=o(d)\). The unused slices have \(F\asymp b/u\) available
\(u\)-fibers. Each pivot independently chooses any \(U\) of them.
Their symmetric differences have the required form, and all edits
retain their assigned sides for every choice. Two different choices
change the tail on an entire unedited fiber and give distinct words
even up to row phase, since the head is fixed. The bound on the
pool size follows from
\[
   \log\binom FU\ge U\log(F/U),\quad
   U\asymp N^{1-3\delta},\quad F/U\asymp N^\delta .
\]

The heads \(x_i\) are orthogonal rows of a column-rephased copy of
\(A\). The proof imposes one column on the tail donor. It supplies
no embedding of these different heads as columns of the transposed
tail donor. Such an embedding would allow the symmetric completion
argument available for the separate-marker family.
[Reciprocal donor heads](quaternary_tensor_row_families.md#the-constructed-rows-already-fit-a-full-set-of-new-heads)

The upper limit for repeating this choice of heads has a short proof.
The new heads are distinct rows of one column-rephased order-\(a\)
matrix. Write \(E\) for any subset of them. Then \(E^*E\le aI\).
The old and new heads stacked together have column Gram
\(aI+E^*E\le 2aI<NI\). Subtracting their **row** Gram from \(NI\)
therefore leaves a positive definite matrix of size \(a+R\).
The tail has only \(b\) columns, so \(a+R\le b\), even if all its
entries may change. To go past \(b\), further rows must use new heads.

Take \(R\) to be the largest odd integer at most \(d/(4T)\). The
height \(a+R\) is odd. After dephasing, the number of nonfirst
imaginary masks is even, so their binary Gram \(I+J\) is invertible.
The masks are independent and extend to a square admissible support.
Every variable fiber flip is by a real sign, hence all choices give the
same masks, including after dephasing at the same native row and column.
On this common extension, the sign-parity equations can be filled
while preserving any given selection of the exact rows. At height
\(N-4\) such an orthogonal prefix would complete. The present
construction stops well before that height.
[Support extension and signs](quaternary_sign_lifts.md#extending-the-imaginary-supports)
· [The four-missing-row test](quaternary_sign_lifts.md#four-missing-rows-and-the-choice-of-signs)

## An explicit exponent for every odd index

Fix positive \(\alpha,\beta\) with \(\beta<\alpha\) and
\(2\alpha+\beta<13/30\). We construct the same frame using
\[
        u,v\asymp N^\alpha,\qquad d\asymp N^{1-\beta},
        \qquad R\asymp N^{\alpha-\beta}.
\]
The sizes \(u,v\) must have greatest common divisor two, so the
correction \(eu+fv=-2\) remains possible. Choose \(u\) dyadic and
\(v=2\cdot3^s\), of the indicated sizes. For even \(s\) this donor
also follows from Turyn's Williamson-type matrices of order \(9^{s/2}\)
and the complex Williamson construction.
[Seberry and Yamada, Corollary 9.5](https://documents.uow.edu.au/~jennie/WEBPDF/175_1992.pdf#page=88)
· [Lemma 11.16 and Corollary 11.17](https://documents.uow.edu.au/~jennie/WEBPDF/175_1992.pdf#page=103)

Here is a direct recipe for every \(s\). Start with \(P=T=[1]\).
Let \(J_3\) be the matrix of ones and \(K\) the skew circulant with
first row \((0,1,-1)\). At each of \(s\) steps replace
\((P,T)\) by \((J_3\otimes T,\ I_3\otimes P+K\otimes T)\).
All entries remain signs. Since \(J_3K=0\) and \(KK^{\mathsf T}=3I_3-J_3\),
induction gives \(PT^{\mathsf T}=TP^{\mathsf T}\) and
\(PP^{\mathsf T}+3TT^{\mathsf T}=4\cdot3^s I\). These identities
give Gram \(2\cdot3^s I\) for the following fourth-root array:
\[
 \frac{1}{1+\mathrm i}
 \begin{pmatrix}P+\mathrm iT&(1+\mathrm i)T\\
                 (-1+\mathrm i)T&P-\mathrm iT\end{pmatrix}.
\]
This uses the \(q=3\) sign recursion of Fender, Kharaghani and Suda.
[Recursion as stated in Theorem 2.5 of Heikoop et al.](https://bica.the-ica.org/Volumes/90/Reprints/BICA2019-21-Reprint.pdf#page=5)
· [Executable donor recipes](../code/quaternary_fiber_donors.py)

Let \(Q=N^{o(1)}\) be a power of two divisible by eight for which
every multiple of \(Q\) through \(2N\) is a real Hadamard order.
We need \(b\) divisible by \(M=uvQ\). Choose \(k=1\) if
\(N\not\equiv1\bmod3\), and \(k=2\) otherwise. Then
\(kN-1\) is coprime to \(kM\). Seek a prime \(p\equiv kN-1\bmod kM\)
such that \(a=(p+1)/k\) lies between \(N/2-2D\) and \(N/2-D\),
where \(D=N^{1-\beta}\).

The prime interval has lower endpoint \(x\asymp N\) and length
\(H=kD\). The modulus \(q=kM=N^{2\alpha+o(1)}\) has radical six.
Choose \(\epsilon>0\) smaller than a quarter of \(13/30-2\alpha-\beta\).
Then \(H/\varphi(q)>x^{17/30+\epsilon}\), and every prime divisor of
\(q\) is less than \(x^{13/30-\epsilon/2}/q\). The smooth-modulus part
of Chen, Gupta and Li's Corollary 1.4 gives prime-power weight
\((1+o(1))H/\varphi(q)\) in the required reduced class. For its
zero-free hypothesis, Iwaniec's bound (3.1) as used by Thorner and
Zaman for fixed radical gives a zero-free width
\(\gg(\log N\,\log\log N)^{-3/4}\) at heights through
\(x^{\epsilon/3}(x/H)^{1+o(1)}\); any primitive real character has
bounded conductor here, so there is no exceptional zero approaching
one. This width times \(\log x\) diverges. All proper prime powers
together contribute \(O(\sqrt N\log^2 N)\), which leaves a prime.
[Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1)
· [Thorner and Zaman, Section 3.1](https://arxiv.org/pdf/2108.10878#page=6)
· [Uniform dyadic order bound](friable_packet_orders.md#exact-orders-for-every-odd-part)

When \(k=1\), \(p\equiv1\bmod4\), and the small matrix is the usual
Paley \(C+\mathrm iI\). When \(k=2\), \(p\equiv3\bmod8\), and we need a
quaternary matrix of order \((p+1)/2\). It comes from the real Paley
matrix of order \(p+1\). To see this directly, choose one vector
\(v_L\ne0\) on each projective line over \(\mathbb F_p\) and put
\(C_{LM}=\chi(\det(v_L,v_M))\), with \(\chi(0)=0\). This is the
skew Paley conference matrix, and \(H=I+C\) is real Hadamard. The
determinant-one map \(g:(x,y)\mapsto(-y,x)\) sends
\(v_L\) to \(t_L v_{gL}\). The signed permutation
\(S e_L=\chi(t_L)e_{gL}\) satisfies \(SCS^{\mathsf T}=C\) by determinant
invariance, and \(S^2=\chi(-1)I=-I\). In particular \(SH=HS\).
On each signed coordinate pair \(S\) is the real action of \(\mathrm i\).
The blocks of \(H\) commuting with that action represent numbers
\(\pm1\pm\mathrm i\). Dividing each by \(1+\mathrm i\) produces the
quaternary matrix of order \((p+1)/2\) with the required Gram.
[Cohn's inverse in paired coordinates](quaternary_sources_at_odd_indices.md#cohns-doubling-map-and-its-inverse)

In either case \(b=N-a\) is divisible by \(uvQ\), so \(h=b/(uv)\)
is a real Hadamard order. For the same masks and ordered-pair
corrections the reserved columns now number
\(O(R^2uv)=O(N^{4\alpha-2\beta})=o(d)\), since \(2\alpha+\beta<13/30\).
The individual pool sizes satisfy
\(\log\binom FU\gg N^{1-\alpha-\beta}\log N\).
Taking \(\alpha=21/100,\ \beta=1/100\) gives \(R\gg N^{1/5}\).
For any prescribed \(0<\gamma<13/60\), take \(\gamma<\alpha<13/60\)
and then take \(\beta>0\) small enough that \(\alpha-\beta>\gamma\)
and \(2\alpha+\beta<13/30\).

## Exact check with three pivots

Take \(a=30\) from the Paley conference matrix over \(\mathbb F_{29}\).
Use \(u=8\), \(v=6\), \(h=64\), the quaternary Paley matrix over
\(\mathbb F_5\) at the second factor, and Walsh matrices for the other
two. This gives \(b=3072\), \(N=3102\) and \(s=1522\). The identity
\(-8+6=-2\) corrects all six ordered pairs among three pivots.
Give each pivot two masks differing by a private fiber exchange.
For each of the eight resulting \(33\times3102\) frames the integer
Gram calculation gives all 528 off-diagonal products zero and
every squared norm 3102. The constructor accepts the four donor squares as
fourth-root exponent matrices and the number of pivots. Its returned plan
gives the native rows, the number of optional fibers and how many to take.
Pass one selection of fiber indices per pivot to the plan's `frame` method
to obtain the complete rectangular exponent matrix.
[Constructor](../code/quaternary_fiber_replacements.py) · [Replay](../tests/test_quaternary_fiber_replacements.py)
