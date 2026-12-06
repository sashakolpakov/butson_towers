# Prescribing sign heads independently with a real tail

Fix \(N=2m\) with \(m\) odd. We want fixed rows whose only imaginary
entries lie on the diagonal of a small head panel, and further rows
whose heads can be prescribed independently. We build the fixed
tail from pairs of identical columns. A change on just one leg of
a pair lets a new row correct its score against the fixed rows
while preserving its orthogonality to the other new rows.

**Theorem.** Take a normalized symmetric real conference matrix \(C\)
of order \(6\le a\le N/1024\), with \(a\equiv N\bmod8\). At every
sufficiently large such \(N\) there is a real sign matrix \(B\) for
which \([C+iI_a\mid B]\) is an orthogonal frame of width \(N\).
There are \(t\asymp N/a\) further positions. At each position choose
any head \(e\in\{1,-1\}^a\) and any of at least \(4^a\) associated
tails. The \(a+t\) rows are orthogonal for *every* combination of
choices. In particular, repetitions of the same head are allowed.
The tail at a position is a function only of that position's choices.

The order of growth of \(t\) is best possible with this independence
requirement. The rows available at each position span a complex
space of dimension at least \(a\), since their projections include
all sign heads. The \(t\) spaces are orthogonal to each other and to
the fixed \(a\) rows, so \(at\le N-a\).

All sufficiently large \(N\equiv2\bmod4\) are covered. For fixed-size
heads one can use \(a=6\) at \(N\equiv6\bmod8\) and \(a=10\) at
\(N\equiv2\bmod8\), using the Paley conference matrices over
\(\mathbb F_5,\mathbb F_9\). This gives a linear number of positions.
For growing heads, primes \(p\equiv N-1\bmod8\) in fixed-ratio intervals
give Paley orders \(a=p+1\), for instance \(a\asymp\log N\) and hence
\(t\asymp N/\log N\). The native imaginary entries retain their
original locations. Every row of \(B^{\mathsf T}\) is among the
prescribable heads. Selecting compatible tails for \(N-a-3\) such
rows remains open. [Conference source and completion target](quaternary_sources_at_odd_indices.md)

There is a further restriction when the fixed rows already occupy
nearly half the width. At \(8\mid b=N-a\), **even one** position that
accepts every sign head would require \(2a\le b\). Indeed write the
tail of an extra row as \(x+iz\) with \(z\) real and integral.
Orthogonality gives \(Bz=e^{\mathsf T}\), viewing the head as a row.
Form \(B'\) by keeping the first row and replacing each subsequent
row \(B_j\) by \((B_j-B_1)/2\). If we can realize all heads whose
first sign is \(1\), the image of \(B'\) modulo two contains all
binary vectors with first bit one. These span \(\mathbb F_2^a\).
Yet the rows of \(B'\) are pairwise perpendicular modulo two,
including to themselves: their integer products are \(b,-b/2,b/2\)
or \(b/4\) by \(BB^{\mathsf T}=bI\). Thus their \(a\)-dimensional
span lies in its own perpendicular space in \(\mathbb F_2^b\), giving
\(2a\le b\). The congruence on \(a\) in the theorem gives \(8\mid b\).
For the original nearly half-height frame, a search must distinguish
the particular heads it needs.

## A diagonal change the other rows can absorb

Take \(t\) to be the largest power of two at most \(N/(128a)\), so
\(t\ge8\). Define fourth-root matrices by
\[
 Z_1=[1],\qquad Z_{2s}=
 \begin{pmatrix}Z_s&Z_s\\ i Z_s^*&-i Z_s^*\end{pmatrix}.
\]
Induction gives \(ZZ^*=tI\), diagonal entries \(1\) or \(-i\), and
\(Z_{ij}=i\overline{Z_{ji}}\) for \(i\ne j\). The off-diagonal
identity on the lower right follows because \(-iZ_s^*\) agrees
with \(-Z_s\) off its diagonal. Put \(\delta=i-1\). Adding \(\delta\)
to a diagonal entry changes \(1\) to \(i\), or \(-i\) to \(-1\).

Use pairs of physical columns with identical fixed entries. A pair
with vector of fixed signs \(h\) is said to have pattern \(h\).
Give position \(i\) the entries \((Z_{ij},-Z_{ij})\) on pair \(j\)
of a set of \(t\) pairs. Each row has zero product against the fixed
rows there, and two distinct new rows also have zero product on
this whole set. Add \(\delta\) to the first leg of pair \(i\) in
row \(i\), for every \(i\). Its product against the fixed rows gains
\(\delta\) times the pattern of pair \(i\). The change in the
product between distinct rows \(i,j\) is
\[
             \delta\overline{Z_{ji}}+\bar\delta Z_{ij}=0.
\]
We can instead supply *two copies* of the set. Each row independently
chooses on which copy to change its diagonal. The same cancellation
holds even when the two rows choose different copies, because every
off-diagonal partner entry is identical across copies.

## The fixed rows and the individual heads

Write \(U=C+I\), \(V=C-I\), and \(r=(a-2)/2\). Thus \(U,V\) are sign
matrices, \(r\) is even and \(U^{\mathsf T}U+V^{\mathsf T}V=2aI\).
Use one set of \(t\) pairs of pattern \(\mathbf1\) for a permanent
diagonal change. For each head coordinate \(s\) use two copies with
patterns \(U_s,V_s\), and a third set with pattern \(-U_s\). At the
first two sets row \(i\) chooses \(U_s\) for \(e_{is}=1\) and \(V_s\)
for \(e_{is}=-1\). On the third it always changes its diagonal.
Since \(V_s-U_s=-2\mathbf e_s\), the sum of patterns where row \(i\)
made changes is exactly \(e_i\). This uses \((1+3a)t\) pairs.

We give the fixed tail its required Gram by building its columns
in pairs before assigning these changes. First take \(t\) copies of
the \(4a\) patterns given by the rows of \(U,V,-U,-V\). At the
level of pairs these contribute \(4atI\). Let \(h\) be the least
power of two at least \(a\). Take \(u=5^j+1\) with \(5^j\) the
least power of five at least \(t\); since \(t\ge8\) is dyadic,
\(t<u\le5t\) and \(u\equiv2\bmod4\). Use \(t+u/2\) copies of an
\(a\)-row Walsh panel of width \(h\) with first column all positive.
The selected all-positive patterns provide the permanent changes
and, later, \(u/2\) pairs for a separate orthogonal block.

Allocate one more copy of the \(2a\) patterns in \(U,V\). Finally
take two \(a\)-row Walsh panels of width \(h\) with constant border
row \(-1\), negating all nonborder rows in the second panel relative
to the first. On the first \(r/2\) corresponding positions in these
two panels the sum of the \(r\) patterns is \(-r\mathbf e_{\rm border}\).
The pair columns used so far number
\[
              4at+h(t+u/2)+2a+2h\le11at+6a .
\]
Each complete panel contributes its width times the identity at the
pair level. The remaining number of pairs, out of \((N-a)/2\), is a
multiple of four and exceeds \(0.39N\). At this width the real partial
frame theorem supplies at least \(a\) orthogonal sign rows. Append
their columns as patterns. Duplicate each pattern to obtain \(B\)
with \(BB^{\mathsf T}=(N-a)I\).
[Real frames at every sufficiently large multiple of four](partial_row_join.md)

Start all other pairs in each proposed tail at \((1,-1)\). With the
head and the diagonal changes its score against the fixed rows is
\(e_i(C-iI)+\delta e_i=e_i(C-I)\). A flip of the positive leg
subtracts twice its pattern. The sum of patterns we need is
\[
          e_i(C-I)/2=-r\mathbf e_{\rm border}
                     +\sum_{s:e_{is}=1} V_s .
\]
Here the border row sum of \(C\) is \(a-1\), and the other row sums
are one by \(C^2=(a-1)I\) and the positive border. Make the \(r\)
fixed flips just described in the two Walsh panels, and flip the
reserved \(V_s\) leg exactly when \(e_{is}=1\). This makes each
proposed row individually perpendicular to every fixed row.

## Making every pair of proposed rows perpendicular

For the calculation, begin with the sign words formed from the heads,
the default pairs \((1,-1)\) and the fixed and conditional real flips.
Two sign words have score \(N-2d_{ij}\), where \(d_{ij}\) is their
Hamming distance. They differ only at the \(2a\) coordinates in the
heads and on the conditionally flipped legs. Each sign word is negative
at exactly \(a\) of these coordinates. Denote their negative bits by
\(x_i(c)\). We reserve \(r+a\) pairs from all subsequent changes for
the real flips.

Introducing the diagonal-change sets in place of default pairs
subtracts twice their number of pairs from every mutual score:
their new contributions are zero. On the reserved \(u/2\) all-positive
pairs, use \(t\) nonfirst rows of the quaternary Paley matrix of
order \(u\), normalized to have first row all ones. These are \(u\)
*physical entries* in each new row. Their sum is zero, preserving
orthogonality to the fixed rows, and distinct rows are orthogonal.
This subtracts \(u\) from every mutual score.

For each of the \(2a\) coordinates \(c\), take a further \(t\) pairs.
Use distinct rows \(W_i\) of the normalized Walsh matrix of order \(t\).
On these pairs row \(i\) uses \((z,-z)\), with the list of \(z\)'s
equal to \(\mathrm i^{x_i(c)}W_i\). Reset its first \(z\) to \(1\). The initial Walsh
rows were orthogonal, and resetting gives the pair \(i,j\) a gain
\[
                  2(1-\mathrm i^{\,x_i(c)-x_j(c)}).
\]
Summed over \(c\), the real part of the gain is \(2d_{ij}\), and
the imaginary part is zero since the two bit words have equal weight.
This removes all dependence of the mutual scores on the heads.
Use \(a\) more full \(t\)-pair Walsh panels, multiplying each row by
its own arbitrary fourth root on each panel. Their mutual scores vanish.
This is where the \(4^a\) distinct tails for each head arise.

We have used \(A=(1+3a)t+u/2+2at+at\) pairs on panels in place of
the default pairs. The off-diagonal score is now the common value \(2T\)
with \(T=N/2-A\). The number \(u/2\) is odd, so \(T\) is even.
Take \(D=2a+r+2\) normalized order-\(t\) Walsh panels with their first
columns deleted. Each one uses \(t-1\) pairs and subtracts \(2t\):
the off-diagonal sum of the shortened phase words is \(-1\).
Let \(L=T-Dt\). The bounds above give \(A\le7at\) and \(L>0.4N\).
The even width \(L\) supplies \(t\) orthogonal quaternary rows,
using a real partial frame when \(4\mid L\) and the quaternary
near-half theorem when \(L\equiv2\bmod4\). Normalize their first
column to ones and delete it. This final set of \(L-1\) pairs
subtracts \(2L\), leaving zero. There are enough columns:
\[
        A+D(t-1)+(L-1)=N/2-D-1\le (N-a)/2-(r+a).
\]
Any pairs still unused retain their default signs. The calculation works
for every head choice at every position, including repeated heads.
[Quaternary frames at even widths \(2\bmod4\)](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

At \(N=430\) the integer replay covers every one of 64 sign heads
at each of four positions. All 24,576 cross-position products vanish.
Another check covers all sixteen free-phase choices per position for
one repeated head. These are rectangular frames.
[Constructor](../code/active_marker_sections.py) · [Exact replay](../tests/test_active_marker_sections.py)
