# Orthogonal columns within panels and rows orthogonal to the whole square

Every sufficiently large multiple of four \(n\) admits an \(n\times n\)
sign matrix with seven column panels of comparable width. In each panel
the columns are mutually orthogonal in all \(n\) coordinates. At least
\(\lfloor n/160\rfloor\) rows are orthogonal to every other row of the
square. In two pairs of equal-width panels, columns from different
panels are also orthogonal whenever their labels differ.

A second construction makes all but \(O_\epsilon(n^{47/30+\epsilon})\)
column pairs orthogonal, while retaining
\(\asymp_\epsilon n^{17/30+\epsilon}\) rows orthogonal to every other
row. It works at every sufficiently large multiple of four for each fixed
\(0<\epsilon<13/30\). The two estimates concern the same square.

## Available rectangular sign arrays

We use the following consequence of the near-half decomposition. For all
sufficiently large \(s\equiv0\pmod4\), write \(s=u+v\), where \(u,v\)
are Hadamard orders with \(u,v=s/2+o(s)\). For any fixed \(\eta>0\)
and any \(k\le(1/2-\eta)s\), the first \(k\) columns of these two
Hadamard matrices can be stacked to form an \(s\times k\) sign array
with column Gram \(sI_k\). This allows its rows to be sign words
outside a preassigned Hadamard matrix of order \(k\).
[Near-half decomposition and its analytic inputs](partial_row_join.md)

We also use that for either \(c=0,4\bmod8\) and every sufficiently
large \(m\) there is a Hadamard order \(\ell\) satisfying
\[
              m/20\le\ell\le m/19,\qquad \ell\equiv c\pmod8.         \tag{1}
\]
The prime number theorem in the fixed progression \(c-1\bmod8\) gives
a prime \(p\) in \([m/20-1,m/19-1]\). Since \(p\equiv3\bmod4\),
Paley's construction gives \(\ell=p+1\).
[Prime progression estimate and Paley construction](matched_panel_lengths.md)

## Seven panels at a prescribed height

Let \(N\ge m\) be multiples of four, with \(N\equiv m\bmod8\) and
\(m\) sufficiently large. We construct an \(N\times m\) sign array
with column Gram \(NI\) inside every panel. Its first \(q\) rows are
pairwise orthogonal and are orthogonal to all remaining rows, where
\(q=\lfloor\ell/8\rfloor\) and (1) is used with \(c=N\bmod8\).
In particular \(q\ge\lfloor m/160\rfloor\).

The integer \(s=(m-3\ell)/2\) is a multiple of four. Split it into
Hadamard orders \(a,b=s/2+o(s)\) by the near-half decomposition.
The seven widths, counted with multiplicity, are
\[
                         a,\ a,\ b,\ b,\ \ell,\ \ell,\ \ell .
\]
They sum to \(m\). For large \(m\), \(m/6\le a,b\le m/4\), since
\(a,b=(m-3\ell)/4+o(m)\). We treat each equal pair first.

For \(k=a\) or \(b\), take an order-\(k\) Hadamard matrix \(H_k\)
and an \((N-k)\times k\) sign array \(V_k\) with mutually orthogonal
columns. The latter exists by the rectangular construction since
\(N-k\equiv0\bmod4\) and \(k\le(N-k)/3\). Use these two panels:
\[
                    \begin{pmatrix}H_k&H_k\\V_k&-V_k\end{pmatrix}.
\]
Each column Gram is \(NI_k\), and the cross Gram is \((2k-N)I_k\).
The top \(k\) rows are pairwise orthogonal over the two panels, and
their inner products with lower rows cancel. In particular the required
property holds for the first \(q\) rows.

It remains to construct three panels of width \(\ell\). Take an odd
integer \(t\) such that
\[
                     N/2\le t\ell\le 5N/8 .
\]
The interval for \(t\) has length \(N/(8\ell)\ge19/8>2\).
Set \(h=(N-t\ell)/2\). Since \(N\equiv\ell\bmod8\) and \(4\mid\ell\),
we have \(4\mid h\) and \(h\ge3N/16\). In particular
\(\ell/h\le16/57<1/3\). Take an \(h\times\ell\) sign array \(V\)
with column Gram \(hI_\ell\) by the rectangular construction.

Stack \(t\) copies of an order-\(\ell\) Hadamard matrix \(H_\ell\)
and two copies of \(V\). This reference panel has height \(N\) and
column Gram \(NI_\ell\). Choose \(q\) distinct rows from its first
\(H_\ell\), and place them in the first \(q\) positions of all three
panels, in the same order. Among the ordinary rows in the reference
panel, set aside the remaining \(t-1\) copies of each chosen row and
all rows of the two copies of \(V\). These rows come in identical
pairs, even when a row of \(V\) is also a row of \(H_\ell\). The other
ordinary rows are rows of \(H_\ell\) orthogonal to every chosen row.
The number set aside is
\[
 E=(t-1)q+N-t\ell\le N-\tfrac78 t\ell\le9N/16 .
\]
There is room for \(3E/2\) ordinary row positions since
\(q\le N/152\) and \(3E/2\le27N/32<N-q\).

For each identical pair with word \(x\), use three separate ordinary
row positions. Place \(x,-x\) in panels \(1,2\) of the first position,
in panels \(2,3\) of the second, and in panels \(3,1\) of the third.
Thus each panel receives its two copies, up to signs. Fill the vacant
positions of each panel with its remaining ordinary rows in any order.
Every panel is now a signed row permutation of the reference panel.
In any ordinary row, the two contributions of a pair cancel against
every chosen row. Each remaining contribution vanishes on its own.
The chosen rows are mutually orthogonal inside every panel of the
triple. This proves the claim for the \(N\times m\) array.

Taking \(N=m=n\) proves the seven-panel assertion. For example, the
number of unordered column pairs certified orthogonal is at least
\[
           \binom{2a}{2}-a+\binom{2b}{2}-b+3\binom{\ell}{2}.
\]
This counts all pairs within either doubled block except the matched
labels, and all pairs within the individual panels of the triple.

## Two large panels at square size

Fix \(0<\epsilon<13/30\) and write \(F=n^{17/30+\epsilon}\). For all
sufficiently large \(n\equiv0\bmod4\), choose Hadamard orders \(w<h\)
with
\[
           n=w+h,\qquad r=h-w\asymp F .
\]
For the lower as well as the upper bound on \(r\), use the translated
interval \((n/2-2F-1,n/2-F-1]\) in the near-half decomposition.
It has the same length \(F\), its endpoints are asymptotic to \(n/2\),
and the dyadic modulus \(Q=n^{o(1)}\) still gives
\(F/\phi(Q)\ge(n/2)^{17/30+\epsilon/2}\). A prime \(p\) in the class
\(n-1\bmod Q\) yields \(w=p+1\) and the complementary Hadamard order
\(h=n-w\). In particular \(2F\le r<4F\).
[Near-half prime estimate and dyadic existence bound](partial_row_join.md)

Take the first \(w\) columns \(J\) of an order-\(h\) Hadamard matrix.
Use the following \(n\times2w\) sign array as the first two panels:
\[
                  \begin{pmatrix}H_w&H_w\\J&-J\end{pmatrix}.
\]
Both column Grams are \(nI_w\), and their cross Gram is \(-rI_w\).
Exactly \(w\) pairs among these \(2w\) columns fail. Each of the top
\(w\) rows is orthogonal to every other row on this array.

Since \(r=n-2w\equiv n\bmod8\), apply the seven-panel construction with
\(N=n,\ m=r\) for the remaining \(r\) columns. Its first \(q\) rows,
with \(q\ge\lfloor r/160\rfloor\) and \(q\le r/152\), lie within the
top \(w\) rows of the first two panels for large \(n\). Those \(q\)
rows are therefore orthogonal to every other row of the full square,
and all nine individual panels have exact column Gram. Writing \(e_c\)
for the number of failed unordered column pairs gives
\[
 e_c\le w+2wr+\binom r2
      =w+nr-\frac{r(r+1)}2\le n(r+1).
\]
A uniformly chosen column pair thus fails with probability at most
\(2(r+1)/(n-1)=O_\epsilon(n^{-13/30+\epsilon})\).

The construction couples the chosen rows across equal panels. Two
columns with the same label in a doubled panel agree on all \(q\)
chosen rows. Their difference gives a two-coordinate vector in the
kernel of the chosen-row matrix. The remaining row pairs have no
corresponding failure estimate in this proof, so the mixed row-and-column
probability needed for a full Hadamard existence result remains open.
