# A linear number of complete sign rows and columns beside a near-full sign block

For every sufficiently large multiple \(n\) of four there is a rational matrix
\(Y\) with \(YY^{\mathsf T}=Y^{\mathsf T}Y=nI_n\) having all three properties
below, for an absolute constant \(\delta>0\).

- A principal square of side at least \(n-n^{6/7+o(1)}\) consists of signs.
- At least \(\delta n\) entire rows consist of signs.
- At least \(\delta n\) entire columns consist of signs.

We prove these statements for the same matrix. The [previous bound for
this size of principal square](sign_gram_star_correction.md) was
\(\Omega(n^{4/7}/\sqrt{\log n})\) on each axis. The choice made here
identifies a set of groups on which the missing Gram is exactly
diagonal. A partial Hadamard matrix then supplies all the required
inner products on that set at once.

## The two matrices at the inner order

Let \(s\) be a sufficiently large multiple of four admitting a
symmetric Hadamard matrix \(H_s\), and put \(h=2s\). Let \(k\) be
the largest \(3^{2j+1}+1\le s/5\), \(j\ge0\). Thus \(s/45<k\le s/5\)
for large \(s\) (successive available lengths are \(k'=9k-8\)).
There is a Paley skew conference matrix \(C_k\) of this order, with
zero diagonal, signs off the diagonal, and Gram \((k-1)I\).
Since \(4\mid s-k\) and \(s-k\ge4k\), there exists a \(k\)-by-\((s-k)\)
sign matrix \(W_0\) with orthogonal rows: the partial Hadamard bound
at length \(s-k\) is \((s-k)/2-o(s-k)\).
[Paley's construction](https://doi.org/10.1002/sapm1933121311) ·
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

On the first \(k\) positions \(T\) and their complement form the skew matrix
\[
       S=\begin{pmatrix}C_k&W_0\\-W_0^{\mathsf T}&C'\end{pmatrix}.
\]
Here \(C'\) is a principal submatrix of another Paley skew conference
matrix of order between \(s-k\) and \(9(s-k)\). Then \(S\) has zero
diagonal and signs elsewhere. Its operator norm is \(O(\sqrt s)\),
by the norms of its three pieces. Its selected row Gram is
\((SS^{\mathsf T})[T,T]=(s-1)I\); skew symmetry gives the same
column Gram.

Use the symmetric Hadamard \(H=H_2\otimes H_s\), where \(H_2\)
has first row and column positive and bottom-right entry \(-1\).
Define
\[
          Q=\begin{pmatrix} S&I-S\\-I-S&S\end{pmatrix},
          \qquad T'=\{0\}\times T .
\]
Again \(Q\) is skew with zero diagonal and all other entries signs,
and \(\|Q\|=O(\sqrt h)\). The upper-left block of \(QQ^{\mathsf T}\)
is \(I+2SS^{\mathsf T}\). Consequently both its row and column Grams
restricted to \(T'\) are \((h-1)I\). The upper-left blocks of
\(HQ^{\mathsf T}\) and \(QH^{\mathsf T}\) both equal \(H_s\):
the two summands from \(S\) have opposite signs. The corresponding
blocks of \(H^{\mathsf T}Q\) and \(Q^{\mathsf T}H\) both equal
\(-H_s\). In particular, for any real \(\alpha,\beta\), the two
matrices \(H\) and \(J_0=\alpha I+\beta Q\) have scalar Grams and
equal mixed Grams in the two possible orders on \(T'\), separately
on each axis.

## Filling the vacant positions at the outer order

Keep the parameters \(t,g,K\) of the
[rational core construction](sign_core_orthogonal_completion.md).
Choose \(s\) to be the symmetric Hadamard order at or just below
\(h_*/2=n/(2t(g-K))\) from the same uniform dyadic progression,
and take \(h=2s\). Doubling this gap keeps \(h_*-h=n^{o(1)}\).
Thus all the previous width and weight estimates hold, in particular
\[
 \begin{split}
  &t\asymp n^{1/7},\quad g\asymp n^{4/7},\quad
      h\asymp n^{2/7},\quad K=n^{2/7+o(1)},\\
  &n=tah+4bh+4c,\quad G=gh,\quad d=tG-n=n^{5/7+o(1)},\\
  &M=n-(t-1)G=G-d\sim G .
 \end{split}
\]
Use the [three-weight dyadic design](dyadic_two_weight_seed.md#three-weights-one-even)
of weights \(a,b,c\) on \(g\) positions. Let \(R=16^{14}\) be its
fixed auxiliary order. Its coefficient matrices are sums of blocks
\(T_i\otimes D_i\) on a dyadic coordinate of size \(g/R\) and an
auxiliary coordinate of size \(R\). The supports of the dyadic
matrices \(T_i\) partition the dyadic square. Their row weights are
\(w_0=1,\ w_i=2^{i-1}\) for \(i\ge1\). They satisfy
\[
    T_iT_i^{\mathsf T}=T_i^{\mathsf T}T_i=w_i I,\qquad
    T_iT_j^{\mathsf T}+T_jT_i^{\mathsf T}
    =T_i^{\mathsf T}T_j+T_j^{\mathsf T}T_i=0\quad(i\ne j).
\]
For the transposed mixed identity one can also expand
\((xT_i+yT_j)^{\mathsf T}(xT_i+yT_j)\): the row Gram of the
square \(xT_i+yT_j\) is scalar for every \(x,y\).

Use \(H\) on coefficients of weights \(a,b\) and \(I_h\) on the
coefficient of weight \(c\), as in the earlier core. For the vacant
positions make the following deterministic choice of signs, always
multiplying by the sign from \(T_i\).

- At an entirely vacant auxiliary entry fill the \(h\)-by-\(h\) square
  with \(H\).
- At a signed coefficient \(\sigma I_h\) of weight type \(c\), fill
  its off-diagonal entries with \(\sigma Q\).

In the full physical matrix \(X\) of side \((t-1)G\), a vacancy
sign multiplies the all-ones block of side \(t-1\). Thus these
choices leave the restriction of \(X\) to the within-group
zero-sum subspaces scaled orthogonal at squared scale \(n\).
On the group constants, its matrix \(B=\sum_i T_i\otimes A_i\) has
the following \(h\)-by-\(h\) blocks in each \(R\)-by-\(R\) array \(A_i\).

| Entry of the three-weight design in this layer | Block of \(A_i\) |
| --- | --- |
| Type \(a\) with sign \(\sigma\) | \(-\sigma H\) |
| Type \(b\) with sign \(\sigma\) | \((t-3)\sigma H\) |
| Type \(c\) with sign \(\sigma\) | \(\sigma J_0\), with \(J_0=(t-3)I+(t-1)Q\) |
| Vacant | \((t-1)H\) |

The norm condition for rational completion still holds. The layers
at the seed order \(K\) satisfy \(\|A_i\|=O_R(t\sqrt h)\), and
their \(\sqrt{w_i}\) sum is \(O(\sqrt{K/R})\) by the geometric
progression. The appended layers contain only the full type \(a\)
coefficient with auxiliary Hadamard \(E_*\); each has
\(\|A_i\|=\sqrt{Rh}\). This gives
\[
              \|B\|=O_R(t\sqrt{Kh}+\sqrt{gh})
                     =n^{3/7+o(1)}=o(\sqrt n).
\]

## A diagonal principal part of each deficit

Fix one auxiliary index \(v\). Mark the set \(\mathcal J\) of group
labels with this index, with their inner position in \(T'\), and
with arbitrary dyadic coordinate. Its size is \((g/R)k\), between
\(G/(90R)\) and \(G/(10R)\).

For each layer \(i\), the restriction of \(A_iA_i^{\mathsf T}\)
to \(\{v\}\times T'\) is scalar: its \(v,v\) block sums the Grams
of the entries from row \(v\) of the table. For two different layers
\(i,j\), the restriction of \(A_iA_j^{\mathsf T}\) equals that of
\(A_jA_i^{\mathsf T}\). Each summand uses \(H\) or \(J_0\) on
both sides, and the two mixed orders agree on \(T'\). Thus the
mixed terms in \(BB^{\mathsf T}\) cancel on \(\mathcal J\) by the
dyadic identities above. The diagonal terms are scalar there.
Using column \(v\) of the table and transposing all products proves
that \(B^{\mathsf T}B\) is scalar there as well.

In physical coordinates the column deficit is
\(nI-X^{\mathsf T}X=L_c\otimes J_{t-1}\), with
\((t-1)L_c=nI_G-B^{\mathsf T}B\). The analogous row deficit uses
\(L_r\) and \(BB^{\mathsf T}\). Both have group diagonal \(M\),
because every physical row and column consists of \((t-1)G\) signs.
It follows that
\[
                 L_c[\mathcal J,\mathcal J]
                 =L_r[\mathcal J,\mathcal J]=M I .
\]

Delete \(e=\lceil(d+3)/2\rceil=o(G)\) whole groups on each axis
from outside \(\mathcal J\). The near-full sign square of side
\((t-1)(G-e)\) has the rational orthogonal completion from the
previous proof, since \(\|B\|<\sqrt n\). As \(4\mid M\) and
\(|\mathcal J|<M/4\) eventually, the partial Hadamard theorem gives
an \(M\)-by-\(|\mathcal J|\) sign factor of the displayed Gram.
Repeat its columns within the marked groups and append the deleted
sign rows restricted to those groups. The resulting tails have the
required Gram and the precise missing height \(M+(t-1)e\).
Orthogonal rational reflections acting on the bottom rows can match
those tails. Applying the row argument on the last columns preserves
the completed columns and the entire core. The number of complete
sign rows and of complete sign columns is at least
\((t-1)G/(90R)\); for example any fixed \(\delta<1/(90R)\) works
eventually. The proof leaves entries elsewhere in the border rational.
