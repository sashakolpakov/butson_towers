# Completely orthogonal rows and sparse Gram matrices in the same square

For every sufficiently large multiple of four \(n\), a symmetric sign
matrix has at least \(c(n/\log n)^{1/3}\) completely orthogonal rows
and pair failure probability \(O((\log n/n)^{2/3})\). Both statements
also hold for its columns. A second choice gives at least \(c\sqrt n\)
completely orthogonal rows and columns, with pair failure probability
\(O(n^{-1/2})\). A completely orthogonal row is perpendicular to every
other row, including those outside the designated set.

## The smaller square

Let \(q\) be the largest power of two at most \(\sqrt n\), and take
\(k=2q\). Fix a sufficiently large absolute constant \(A\). Choose
\(m\equiv n\pmod{4q}\) between \(Aq\log n\) and \(2Aq\log n\).
The interval has length greater than \(4q\), and \(m<n\) for large
\(n\). Thus \(t=(n-m)/(2q)\) is a positive even integer.

Use the symmetric multiscale construction at order \(m\) with \(k\)
designated rows and columns. Its proof allows this choice because
\(m/k\) exceeds a sufficiently large constant times \(\log m\);
in particular its top multiplicities dominate the rounding error.
Order the designated indices first. The resulting sign square \(C\)
satisfies \(C^2e_i=me_i\) on those indices, and its leading \(k\)-square
is the symmetric Walsh matrix \(H_k\).
[Multiscale construction and class multiplicities](multiscale_anchors.md)

Write \(J_0,J_1:\mathbb R^q\longrightarrow\mathbb R^m\) for the
coordinate inclusions into the first and second groups of \(q\)
designated positions. Put
\[
 E=H_q,\qquad U=CJ_0,\qquad W=CJ_1,\qquad S=2J_0J_0^{\mathsf T}-I_m .
\]
Since \(H_{2q}\) has block rows \([E,E]\) and \([E,-E]\), we have
\(J_0^{\mathsf T}U=J_0^{\mathsf T}W=E\). Also \(CW=mJ_1\),
\(W^{\mathsf T}W=mI_q\), and \(E^2=qI_q\).

We will need a count of nonzero entries, denoted by \(\operatorname{nnz}\):
\[
               \operatorname{nnz}(UE)+\operatorname{nnz}(WE)
                             =O(m+q^2).                              \tag{1}
\]
Indeed, the entries of a row on the \(k\) designated coordinates are,
up to an overall sign, a column of one of the libraries in the
multiscale construction. An initial Walsh column, or a column from
the top scale, restricts on either group of \(q\) coordinates to a
signed Walsh word of length \(q\). Its transform has one nonzero
entry. All such rows together contribute \(O(m)\). At a lower dyadic
scale \(b\le q\) the library is \(T_{k/b}\otimes H_b\) or
\(-T_{k/b}^{\mathsf T}\otimes H_b\). Each aligned group of \(q\)
entries is \(u\otimes h\), with \(h\) a Walsh column of length \(b\).
Since \(E=H_{q/b}\otimes H_b\), its transform has at most \(q/b\)
nonzero entries. Each of the \(2k\) original columns at this scale
has a bounded multiplicity. Summing \(O(kq/b)\) over dyadic
\(b\le q\) gives \(O(kq)\). Finally the auxiliary library has width
less than \(5k\) and bounded multiplicity. Its contribution, allowing
all \(q\) transform coordinates, is \(O(kq)\). This gives (1).

## Enlarging the square

Arrange \(2t\) groups of \(q\) new coordinates, with \(t\) groups of
each type \(+\) and \(-\). Form the \(m\times 2tq\) matrix \(B\) with
block \(W\) in each positive group and \(SW\) in each negative group.
Choose \(v\in\{-1,1\}^{2t}\) balanced separately on both types and
let \(D_-\) be the diagonal indicator of the negative groups. Then
\(K=vv^{\mathsf T}-2D_-\) is a symmetric sign matrix. The sum in a
row of \(K\) over positive groups is zero. The sum over negative groups
is zero in a positive row and \(-2\) in a negative row. Set
\[
          X=\begin{pmatrix} C&B\\ B^{\mathsf T}&K\otimes E\end{pmatrix}.
\]
This is a symmetric sign square of order \(n\).

The leading block of \(X^2\) is
\(C^2+t(WW^{\mathsf T}+SWW^{\mathsf T}S)\). Applying the expression
in parentheses to \(J_0\) gives
\((I+S)WE=2J_0E^2=2qJ_0\). Thus the leading block applied to \(J_0\)
equals \(nJ_0\). The upper-right block has one of two forms for every
group, by the separate sums of \(K\):
\[
 \begin{aligned}
 G_+&=CW=mJ_1,\\
 G_-&=CSW-2SWE
      =2UE-mJ_1-4qJ_0+2WE .
 \end{aligned}                                                        \tag{2}
\]
In particular \(J_0^{\mathsf T}G_+=J_0^{\mathsf T}G_-=0\). The first
\(q\) rows and columns of \(X\) are therefore orthogonal to every
other row and column on their respective axes.

The off-diagonal support in the last \(2tq\) coordinates is confined
to pairs having the same within-group label. Indeed,
\[
 W^{\mathsf T}W=(SW)^{\mathsf T}(SW)=mI_q,\qquad
 W^{\mathsf T}SW=(2q-m)I_q ,
\]
and the contribution from the lower-right corner is \(qK^2\otimes I_q\).
There are at most \(q\binom{2t}{2}\) such pairs. The smaller square
contributes at most \(\binom m2\) pairs, and (1) and (2) bound the
number across the two parts by \(O(t(m+q^2))\). Together this gives
\[
             e\le \binom m2+O(t(m+q^2))+q\binom{2t}{2}
                     = O(n^{3/2}).
\]
Here \(q\asymp\sqrt n\), \(m=O(\sqrt n\log n)\) and
\(t=O(\sqrt n)\).

## The within-group labels

When \(4q\nmid n\), all \(q\binom{2t}{2}\) potential pairs in the
large block fail. This persists if \(K\) is replaced by any symmetric
sign matrix with the same two sums in each row. In fact a positive row
has \(t\) negative entries and a negative row has \(t+1\). The Hamming
distance between two rows has even parity for the same type and odd
parity for different types. Hence, off the diagonal,
\((K^2)_{ij}\equiv 2t\bmod4\) for the same type and
\((K^2)_{ij}\equiv2t-2\bmod4\) otherwise. The Gram entry at a common
label is correspondingly
\[
 \begin{cases}
  m+q(K^2)_{ij}\equiv n\pmod{4q},&\text{same type},\\
  2q-m+q(K^2)_{ij}\equiv -n\pmod{4q},&\text{different types}.
 \end{cases}
\]
Both residues are nonzero under the stated divisibility condition.
For this choice of \(q\) and \(m\) the resulting count is
\(\asymp n^{3/2}\). This obstruction concerns the prescribed outer
block and its row sums.

An unrestricted construction gives the smaller failure probability
\(O(n^{-2/3})\) on both axes. Its estimate concerns the number of
failed pairs. The result above also locates \(\asymp\sqrt n\) lines
on each axis with zero failures. [Unrestricted sparse Gram construction](sparse_gram_blocks.md)

## Several groups of designated columns

Every sufficiently large \(n\) divisible by four admits a symmetric sign
matrix with at least \(c(n/\log n)^{1/3}\) rows orthogonal to every other
row. The same indices give completely orthogonal columns. The probability
that a uniformly chosen pair of distinct rows has nonzero inner product
is \(O((\log n/n)^{2/3})\), and the column probability is equal to it.
We use several groups of designated columns in the smaller square.
This makes the Gram entries between most different groups vanish exactly.

**Dimensions.** Put \(M=n^{2/3}(\log n)^{1/3}\). Fix a sufficiently
small constant \(\gamma>0\) for the multiscale construction, and a
sufficiently large constant \(A\). Take \(k\) as the largest power of
two at most \(\gamma M/\log n\), and \(q\) as the smallest power of two
at least \(A(n/\log n)^{1/3}\). Then \(g=k/q\) is a power of two
and tends to infinity. Choose \(M\le m\le2M\) with
\(m\equiv n\pmod{4k}\), possible since \(M>4k\) for large \(n\).
Write \(h=(n-m)/k\). Both \(m\) and \(h\) are multiples of four,
and \(n=m+ghq\). We will use
\[
             h/2\ge m/q+2,\qquad k\le c_0m/\log m.                 \tag{3}
\]
Indeed \(h\ge n/(2k)\) for large \(n\), and \(mk/(nq)\le 2\gamma/A\).
The second inequality follows by choosing \(\gamma\le c_0\).
Here \(c_0\) is the constant in the smaller square construction.
[Multiscale construction and its column libraries](multiscale_anchors.md)

**Correcting the first group.** Take the symmetric square \(C\) of
order \(m\) with \(k\) designated coordinates from that construction.
Its leading \(k\)-square is \(H_k=H_g\otimes H_q\).
For \(0\le i<g\) let \(J_i\) include the \(i\)-th group of \(q\)
consecutive designated coordinates into \(\mathbb R^m\). Write
\(E=H_q,\ U=CJ_0\), and \(W_i=CJ_i\) for \(1\le i<g\).
Then \(CW_i=mJ_i\) for \(i>0\), and \(J_0^{\mathsf T}W_i=E\) for
each of these groups, as well as \(J_0^{\mathsf T}U=E\).

We construct another sign matrix \(W_0\) of size \(m\) by \(q\). Put
\[
                   \ell=2q\lfloor m/(2q)\rfloor .
\]
For each binary digit \(b\) occurring in \((m-\ell)/4\), and for each
column \(j<q\), take the aligned group of \(b\) designated coordinates
containing \(j\). Write \(a=\lfloor j/b\rfloor\) for its label. From
each of the two libraries \(T_{k/b}\otimes H_b\) and
\(-T_{k/b}^{\mathsf T}\otimes H_b\), select the \(b\) column classes
with outer label \(a\). Choose one physical row from each selected
class, using the same representatives for all \(j\) in the group.
These classes are outside the initial designated coordinates. Each
exists with positive multiplicity because \(b<q\le k\).
In column \(j\) of \(U\), reverse the signs at these \(2b\) rows.
Doing this for all the digits gives \(W_0\).

For any designated label \(l\), the sum of \(C_{xj}C_{xl}\) over
the \(2b\) rows just chosen equals \(2b\,\mathbf1_{j=l}\).
Indeed \(T+T^{\mathsf T}=2I\), so the two outer column words at label
\(a\) have opposite entries at \(a\) and identical entries elsewhere.
When \(l\) is outside the group, their two contributions cancel.
Inside it, the sum is twice the inner product of the corresponding
Walsh rows. Dephasing either library column preserves each product.
The sets of physical rows at one scale are identical or disjoint for
two choices of \(j\). Different scales use disjoint classes. In computing
the inner product of two distinct modified columns, the signs change
on the symmetric difference of their sets, where the sum of their
original products is zero by the same identity. Thus
\[
  W_i^{\mathsf T}W_r=m\mathbf1_{i=r}I_q,\qquad
  U^{\mathsf T}W_0=\ell I_q,\qquad J_0^{\mathsf T}W_0=E.           \tag{4}
\]
The first equation includes \(i,r=0\). In the second one each diagonal
loses \(4b\) at digit \(b\). We also have
\[
                     \operatorname{nnz}((U-W_0)E)=O(q^2).          \tag{5}
\]
At scale \(b\) there are \(2q\) affected rows. In any one of them the
column differences are supported on one aligned group of length \(b\)
and there equal twice a signed Walsh word. Multiplication by
\(H_q=H_{q/b}\otimes H_b\) leaves just \(q/b\) nonzero entries.
Sum \(2q^2/b\) over dyadic \(b\).

**The symmetric outer matrix.** We need a symmetric sign square \(V\)
of order \(h\) with two completely orthogonal rows. Write \(h=2d\),
where \(d\) is even. Form a symmetric \(d\)-square \(D\) with first
row and column all plus and every other row sum zero. In its last
\(d-1\) coordinates use a symmetric circulant of row sum \(-1\).
There are \(d/2\) negative shifts to choose in \(\mathbb Z/(d-1)\).
Choose opposite pairs of shifts and include zero when \(d/2\) is odd.
Set \(V=H_2\otimes D\) and \(v=(\mathbf1_d,-\mathbf1_d)^{\mathsf T}\).
Its first row is all plus, and \(V\mathbf1=he_0,\ Vv=he_d\).

Index the \(gh\) outer coordinates by \(\alpha=(i,j)\),
\(0\le i<g,\ 0\le j<h\), and abbreviate \(v_\alpha=v_j\).
Start with \(H_g\otimes V\). Replace its first row and column by the
signs \(v_\alpha\). Their common corner stays \(1\). The new sum of
row \(\alpha\) is \(v_\alpha-1\), including the first row, whose new
sum is zero. The row sums within the principal block \(i=0\) itself
are also \(v_j-1\), since the same replacement takes \(V\) to that block.
Put \(L=\ell/q\), an even integer. Replace just this principal block
so that its row sums become \(v_j-1-Lv_j\). To do so, split it into
the two signs of \(v_j\), each with \(d\) indices. Use a rectangular
sign block with all row and column sums zero between them (an outer
product of two balanced words), and its transpose. In the two diagonal
blocks use symmetric circulants of row sums \(-L\) and \(L-2\). Both
sums are even and lie in \([-d,d]\) by (3). On the even cyclic group
of size \(d\), an inversion-invariant set of any specified size can
be made from opposite pairs and the singleton shifts \(0,d/2\).
This realizes both circulants. Denote the finished outer square by
\(K\). Its row sums are
\[
    \sum_\beta K_{\beta\alpha}
        =v_\alpha-1-\mathbf1_{i=0}L v_\alpha.                       \tag{6}
\]

**Gram identities.** Put \(S=2J_0J_0^{\mathsf T}-I_m\). Above each
new group \(\alpha=(i,j)\) put the \(m\)-by-\(q\) block
\[
 B_\alpha=v_\alpha W_i+(1-v_\alpha)J_0E,\qquad
 X=\begin{pmatrix}C&B\\ B^{\mathsf T}&K\otimes E\end{pmatrix},
\]
where \(B\) is the concatenation of the \(B_\alpha\).
Each block is \(W_i\) or \(SW_i\), so \(X\) is a symmetric sign square.
For each \(i\) there are \(h/2\) copies of each sign. Since
\((I+S)W_iE=2qJ_0\), summing \(B_\alpha B_\alpha^{\mathsf T}J_0\)
over all \(\alpha\) gives \(ghqJ_0\). Thus the leading block of
\(X^2\), applied to \(J_0\), gives \(nJ_0\).

Let \(G_\alpha=CB_\alpha+\sum_\beta B_\beta E K_{\beta\alpha}\)
be the block of \(X^2\) from old rows to new group \(\alpha\).
By (4), \(J_0^{\mathsf T}CW_i=\mathbf1_{i=0}\ell I_q\).
Also \(J_0^{\mathsf T}B_\beta E=qI_q\) for every \(\beta\).
It follows from (6) that
\[
   J_0^{\mathsf T}G_\alpha=
   [\mathbf1_{i=0}\ell v_\alpha+
           q(1-v_\alpha)+q\textstyle\sum_\beta K_{\beta\alpha}]I_q=0.
\]
This proves complete orthogonality at the first \(q\) indices.

For \(\alpha=(i,j)\) with \(i\ne0\), the last edit to \(K\) does not
touch its column. Therefore
\[
 \sum_{l=0}^{h-1}v_l K_{(r,l),\alpha}
   =h(H_g)_{ri}\mathbf1_{j=d}+\mathbf1_{r=0}(v_\alpha-1).
\]
The first term uses \(Vv=he_d\), and the second comes from the change
in entry \(((0,0),\alpha)\). If also \(j\ne d\), comparison with
(6) gives \(\sum_\beta(1-v_\beta)K_{\beta\alpha}=0\). Substitution
into the formula for \(G_\alpha\) now gives
\[
          G_\alpha=v_\alpha mJ_i+(1-v_\alpha)(U-W_0)E.              \tag{7}
\]
By (5), these blocks have at most \(O(q^2)\) nonzero entries each.
There are at most \(h+g\) exceptional groups, each with at most \(mq\).

Finally, if \(\beta=(r,l)\), direct multiplication using (4) gives
\[
 B_\alpha^{\mathsf T}B_\beta
    =\big[m\mathbf1_{i=r}v_\alpha v_\beta+
                    q(1-v_\alpha v_\beta)\big]I_q .
\]
The other contribution to this block of \(X^2\) is
\(q(K^2)_{\alpha\beta}I_q\). When \(i,r\) are different and nonzero,
the corresponding rows of \(H_g\otimes V\) are orthogonal by the
outer Walsh factor. Each of the two rows changed only in column
\((0,0)\), where their original entries were both \(1\). Thus
\((K^2)_{\alpha\beta}=v_\alpha v_\beta-1\), and the entire block
vanishes. All remaining blocks are scalar multiples of \(I_q\).
At most \(O(gh^2)\) pairs of outer indices share a group label \(i\)
or touch \(i=0\).

**Counting pairs.** The seed contributes at most \(\binom m2\) failed
pairs. Equation (7) bounds the number between the seed and the new
coordinates, and each surviving pair of outer indices contributes at
most \(q\) failures. With \(e\) counting unordered pairs in all,
\[
  e=O\big(m^2+ghq^2+(h+g)mq+qgh^2\big).
\]
Since \(ghq=n-m\), this gives
\[
 \frac{e}{\binom n2}
  =O\left(\frac{m^2}{n^2}+\frac qn+
       \frac{m}{ng}+\frac{m}{nh}+\frac1k\right)
  =O\left(\left(\frac{\log n}{n}\right)^{2/3}\right).
\]
Indeed \(m\asymp n^{2/3}(\log n)^{1/3}\),
\(k\asymp(n/\log n)^{2/3}\), \(g\asymp(n/\log n)^{1/3}\),
and \(h\asymp n^{1/3}(\log n)^{2/3}\).

**Failures forced by repeated groups.** Suppose \(4q\nmid n\).
For any fixed \(i\ne0\), consider two different indices
\(\alpha=(i,j),\ \beta=(i,l)\). Equation (6) fixes the number of
negative entries in either row of \(K\) to be \(gh/2\) or \(gh/2+1\)
according as its sign \(v\) is positive or negative. Their Hamming
distance is therefore even if \(v_\alpha=v_\beta\) and odd otherwise.
It follows that \((K^2)_{\alpha\beta}\) is congruent modulo four to
\(gh\) or \(gh-2\), respectively. The Gram entry for each common
within-group label then satisfies
\[
\begin{array}{ll}
 m+q(K^2)_{\alpha\beta}\equiv n\pmod{4q},&v_\alpha=v_\beta,\\
 -m+2q+q(K^2)_{\alpha\beta}\equiv -n\pmod{4q},&v_\alpha\ne v_\beta.
\end{array}
\]
In the second line \(2qgh\) is a multiple of \(4q\). All these entries
are nonzero. The resulting lower count is
\[
             e\ge(g-1)q\binom h2
               \asymp n^{4/3}(\log n)^{2/3}.
\]
It matches the upper count at every order satisfying \(4q\nmid n\),
including every sufficiently large order \(n\equiv4\pmod8\).
This lower bound uses only the repeated groups, (4) and their row
sums in (6). Random choices preserving those conditions retain the
same failures. Full Hadamard existence remains open.
