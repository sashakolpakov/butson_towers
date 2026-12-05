# Orthogonal rows and columns in a quaternion sign square

Let \(p_r(X)\) be the fraction of unordered pairs of distinct rows of a
real sign square \(X\) whose inner product is nonzero. Define \(p_c(X)\)
on columns in the same way. Call a row or column *clean* if its inner
product with every other row or column on its axis is zero.

**Theorem.** For every sufficiently large odd \(m\), there is a real sign
square \(X\) of order \(n=4m\) with four clean rows and four clean columns
such that
\[
                  \max\{p_r(X),p_c(X)\}=O(n^{-12/25}).
\]
The square is the real expansion of an \(m\)-square matrix of unit
quaternions with coefficients \(\pm1/2\). The parity of the number of
minus signs in these four coefficients is odd exactly on the diagonal.
Thus its parity matrix is \(I_m\), which satisfies the necessary
Hurwitz residue Gram equations at two. The same pair bound and the clean
rows and columns hold at every sufficiently large multiple of four.
[Residue criterion and real expansion](quaternion_mixed_pairs.md#a-parity-restriction-for-odd-m)

### A nearby Williamson matrix

Put \(\theta=13/25\) and \(x=2m-1-2m^\theta\). For large odd \(m\),
Li's Theorem 3 gives a prime \(p\in(x-x^\theta,x]\) congruent to
\(2m-1\bmod 8\). The modulus is fixed, and both possible classes are
coprime to eight. In particular \(p\equiv1\bmod4\). Write
\[
                 M=(p+1)/2,\qquad s=m-M .
\]
Then \(M\) is odd, \(4\mid s\), and
\(m^\theta\le s<m^\theta+x^\theta/2\). The shift in \(x\) ensures
enough columns for the construction even if a prime lies at the top of
the interval. [Runbo Li, Theorem 3, p. 35, arXiv v8](https://arxiv.org/pdf/2308.04458v8#page=35)

Turyn's construction gives two symmetric circulants \(P,S\) on
\(\mathbb Z/M\mathbb Z\). The diagonal of \(P\) is zero, its other entries
are signs, \(S\) has sign entries throughout, and \(P^2+S^2=pI\).
Form the quaternion matrix
\[
              A=\tfrac12\big((P+I)+(P-I)i+Sj+Sk\big).
\]
The coefficient matrices commute and are symmetric, so the mixed
quaternion terms cancel in both Grams. The resulting scalar matrix is
\(((P+I)^2+(P-I)^2+2S^2)/4=MI\). Thus \(AA^*=A^*A=MI\), where
\(*\) denotes conjugate transpose. Off the diagonal the signs occur in
two equal pairs. On the diagonal they are \(+,-,\sigma,\sigma\), with
\(\sigma=S_{00}\). [Turyn, pp. 319–320](https://doi.org/10.1016/0097-3165(72)90095-7) · [Seberry and Balonin, p. 352](https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf#page=4) · [Williamson identities used here](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex)

### Choosing the added rows and columns

As \(s\) grows through multiples of four, there exist \(h\ge s/3\)
mutually orthogonal sign words of length \(s\). This follows from the
unconditional partial Hadamard bound \(h\ge s/2-o(s)\).
Multiplying each column by its entry in the first word makes that word
\(\mathbf1\), so the other words are balanced. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6) · [Local proof using two Hadamard orders](partial_row_join.md)

Distinguish the index \(0\) in the core. Since \(M\) is odd, the other
indices split into pairs \(\{a,-a\}\). Symmetry and circulancy give
\(A_{0a}=A_{0,-a}=A_{a0}=A_{-a,0}\). Assign an \(M\times s\) sign
matrix \(T\) by taking \(T_0=\mathbf1\) and, for each pair,
\(T_a=u,\ T_{-a}=-u\). Cycle through the \(h-1\) balanced words.
Each such word occurs up to sign at most
\(2\lceil(M-1)/(2(h-1))\rceil\) times.

Set \(w=(1+i+j+k)/2\). Complete the array in the form
\[
         Q=\begin{pmatrix} A & Tw\\ T^{\mathsf T}w & D\end{pmatrix}.
\]
Every entry in the two rectangular blocks has even parity, including
\(-w\). On either axis, index \(0\) remains perpendicular to all the
other core indices because their added words are balanced.

For an added index \(t\), the condition \((QQ^*)_{0,M+t}=0\) reads
\[
       \sum_a A_{0a}T_{at}\bar w+w\sum_\ell\bar D_{t\ell}=0 .
\]
Left multiplication by \(\bar w\) followed by conjugation prescribes
the \(t\)-th row sum of \(D\). The column condition
\((Q^*Q)_{0,M+t}=0\) reads
\[
       \sum_a\bar A_{a0}T_{at}w+\bar w\sum_\ell D_{\ell t}=0 .
\]
Left multiplication by \(w\) prescribes the same sum for column \(t\).
In both equations the indices \(a,-a\) cancel. Consequently all row
and column sums of \(D\) should be
\[
             R=-w\bar A_{00}w,\qquad A_{00}=(1-i+\sigma j+\sigma k)/2.
\]
Direct multiplication gives \(R=-i\) for \(\sigma=1\) and \(R=1\)
for \(\sigma=-1\).

Each signed coordinate unit \(R\) is a sum \(b+c\) of an odd-parity
half-unit \(b\) and an even-parity half-unit \(c\). Choose \(c\) with
its sign agreeing with \(R\) in the occupied coordinate and set
\(b=R-c\). The two half-units agree in that coordinate and have opposite
signs in the other three. An even-parity \(c\) with the required sign
exists in either case. Choose \(D\) circulant with \(b\) at lag zero,
\(c\) at lag one, and the other \(s-2\) entries of its first row split
into pairs \(w,-w\). All row and column sums are \(R\), and only the
diagonal entries have odd parity. This proves both orthogonality
conditions for the distinguished index and gives the parity matrix
\(I_m\) for \(Q\).

### Counting real pairs

In the basis \(1,i,j,k\), let \(L(q)\) denote real left multiplication
by \(q\). The real sign matrix is \(X=2L(Q)\), applying \(L\) blockwise.
Because \(L(\bar q)=L(q)^{\mathsf T}\), its two Grams are \(4L(QQ^*)\)
and \(4L(Q^*Q)\). Each quaternion entry has norm one, so every diagonal
Gram block equals \(4mI_4\). The clean quaternion index gives four clean
real rows and four clean real columns.

Between distinct core indices \(a,b\), either quaternion Gram entry
is the real scalar \(T_a\cdot T_b\). It vanishes unless the two indices
have the same word up to sign. There are \(O(M^2/s)\) such unordered
pairs because each word occurs \(O(M/s)\) times. Each nonzero scalar
block accounts for four failed real pairs. At most
\(Ms+\binom{s}{2}\) pairs of quaternion indices involve an added index,
and each accounts for at most sixteen real pairs. Dividing by
\(\binom{4m}{2}\) gives on both axes
\[
               p_r,\ p_c\ \ll\ \frac1s+\frac{s}{m}
                     \ \ll\ m^{-12/25}.
\]
Using instead Corollary 1.5 of Chen, Gupta and Li with modulus eight
gives \(s\asymp_\epsilon m^{17/30+\epsilon}\) and hence the bound
\(O_\epsilon(m^{-13/30+\epsilon})\) for each fixed sufficiently small
\(\epsilon>0\). In this application the corollary gives an asymptotic for
the von Mangoldt sum. Choose the interval length a sufficiently large
constant times \(m^{17/30+\epsilon}\) and place it that far below \(2m-1\).
Higher prime powers contribute \(O(\sqrt m\log^2m)\), so a prime remains
in the prescribed class. [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

Normalization at one clean row and column yields the exact margins of
the usual binary design formulation. Make the distinguished row and
column positive by sign changes, then delete them and replace each
remaining sign \(x\) by \((1+x)/2\). Every row and column of this
\((4m-1)\)-square binary matrix has sum \(2m-1\), since it comes from a
balanced real row or column with its leading \(+1\) removed.
The sign patterns on the four clean rows and columns also let a sequence
of margin-preserving switches make any fifth row clean while retaining
those eight labels. For any target row from the Williamson block, one
can also keep the \(O(n^{-12/25})\) pair bound on both axes throughout
the repair. [Protected rows and columns](fixed_margin_anchor_transport.md#a-fifth-clean-row-in-the-quaternion-construction) ·
[Pair count along the repair](fixed_margin_anchor_transport.md#keeping-the-sparse-pair-bound-while-cleaning-a-fifth-row)

### All sufficiently large multiples of four

Write \(m=du\) with \(u\) odd and \(d\) a power of two. For large \(u\),
tensor the order-\(4u\) construction with a Sylvester Hadamard matrix
of order \(d\). A real pair can fail only when its Sylvester labels
agree, and each failed pair at order \(4u\) gives exactly \(d\) failed
pairs on that axis. Thus the new failure fraction is the old one
multiplied by \((4u-1)/(4du-1)\), which gives \(O((4du)^{-12/25})\).
The clean rows and columns lift, and the quaternion parity matrix
becomes \(J_d\otimes I_u\). For each of the finitely many remaining
odd \(u\), a real Hadamard matrix \(H\) of order \(du\) exists for all
sufficiently large powers of two \(d\). Taking the quaternion matrix
\(Hw\) then gives a full real Hadamard matrix of order \(4du\).
[Sufficient dyadic orders](symmetric_hadamard_orders.md)

### What fixing the core costs

There is also a lower bound independent of the choice of \(T\) and \(D\).
Keep any real Hadamard matrix of order \(4M\) as the leading submatrix
of a sign square of order \(4(M+s)\). Normalize the \(4M\) row tails of
length \(4s\) to unit length and let \(G\) be their Gram matrix. Its
trace is \(4M\) and its rank is at most \(4s\). Cauchy's inequality on
the eigenvalues gives \(\operatorname{tr}(G^2)\ge(4M)^2/(4s)\).
Every off-diagonal entry has square at most one, and the retained core
contributes zero to inner products between distinct core rows. Hence the
number of failed unordered row pairs is at least \(2M(M/s-1)\). The
column tails give the same lower bound. In particular
\[
           (n-1)\min\{p_r,p_c\}\ \ge\ (M/m)(M/s-1).
\]
For the widths above, \(M\sim m\) and \(s=o(m)\), so the right side
diverges. To bring the pair failure fraction below \(1/(n-1)\) along
this sequence, one would have to change entries inside the retained
Hadamard core. [Pair stopping threshold](gram_pair_threshold.md)
