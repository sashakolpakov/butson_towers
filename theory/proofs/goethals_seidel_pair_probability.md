# Halving the number of failed row and column pairs

Fix a power of two \(q\ge2\) and put \(n=2qm\). At every sufficiently
large \(m\) there are explicit nonsingular sign matrices \(X,Y\) of
order \(n\), using the same Golay pairs and repetition signs, with
\[
             p(Y)\le\tfrac12 p(X),\qquad p(X)=O_q(n^{-1+1/q}).
\]
Here \(p\) is the probability that two distinct uniformly chosen rows
have nonzero inner product. The column probability is identical. At
odd \(m\) the comparison is exact:
\[
                (n-1)p(Y)=\frac{(n-1)p(X)-1}{2}.                 \tag{1}
\]
Taking \(q=4\) covers every sufficiently large multiple of eight.
The comparison uses the same lengths in both arrays.

## Four sequences on an abelian group

Use the [Walsh and Golay construction](golay_pair_probability.md) for
\(X\). Its labels \(\ell\) form \(V=\mathbb F_2^k\), with \(q=2^k\).
Chunk \(\ell\) has length \(N_\ell=b_\ell L_\ell\), a binary Golay
pair \((P_\ell,Q_\ell)\) of length \(b_\ell\), and a sign polynomial
\(S_\ell\) of length \(L_\ell\) giving the signs of successive copies.
The chunks partition \(0,\ldots,m-1\). Choose \(h\ne0\) in \(V\)
and set \(E=h^\perp\). Pair each label \(\ell\) with \(\ell+h\).
Their characters \((-1)^{\ell\cdot e}\) on \(E\) agree. Distinct
pairs give distinct characters.

Build four sign sequences as a vector \(f(t,e)\) on \(G=C_m\times E\).
At time \(t\) in chunk \(\ell\), read the signs \(P,Q\) at the
corresponding tap of the Golay pair. Use \((P,P,Q,Q)\) for the
first label of a pair and \((P,-P,Q,-Q)\) for the second. Multiply
all four entries by the sign of the copy and by \((-1)^{\ell\cdot e}\).

Let \(A_\ell(s)\) be the coefficient at \(z^s\) in
\(S_\ell(z^{b_\ell})S_\ell(z^{-b_\ell})\) modulo \(z^m-1\). Put
\[
        B_w(s)=\sum_{\ell\in V}(-1)^{w\cdot\ell}b_\ell A_\ell(s).
\]
The sum of the four periodic autocorrelations is
\[
 H(s,w)=\sum_{t,e}f(t,e)\cdot f(t+s,e+w)=2q B_w(s)
                                      \qquad(w\in E).              \tag{2}
\]
Indeed, the sum over \(e\) cancels terms between different pairs of
chunks. Within each pair the two templates lie in perpendicular planes.
Each surviving chunk contributes twice the Golay identity
\(P_\ell P_\ell^*+Q_\ell Q_\ell^*=2b_\ell\), multiplied by its
repetition autocorrelation and the character sum \(|E|=q/2\) with
the indicated sign.

Let \(A,B,C,D\) be the four group matrices of the sequences, with
\(A_{x,y}=f_1(y-x)\) and likewise for the other three. Use the
permutation \(R:x\mapsto -x\) in the Goethals–Seidel array
\[
 Y=\begin{pmatrix}
 A&BR&CR&DR\\
 -BR&A&D^TR&-C^TR\\
 -CR&-D^TR&A&B^TR\\
 -DR&C^TR&-B^TR&A
 \end{pmatrix}.
\]
The group matrices and their transposes commute, and \(RA=A^TR\).
In either Gram product the off-diagonal blocks cancel in pairs and
each diagonal block is the group matrix of \(H\). The abelian-group
array is classical. [Djoković, formula (4)](https://ajc.maths.uq.edu.au/pdf/10/ocr-ajc-v10-p259.pdf)

In each row of either old Gram, one slot is assigned \(2q B_w(s)\)
for each \((s,w)\) with \(w\in V\). All remaining slots vanish.
The new Gram keeps just the terms with \(w\in E\).
The term \((0,0)\) is the diagonal in both arrays. At each time
frequency \(z^m=1\), the old Gram eigenvalues are
\(2q^2 b_\ell |S_\ell(z^{b_\ell})|^2\), each twice.
Fourier transformation of (2) in \(w\) replaces each pair of
eigenvalues by their mean, now with multiplicity four. Thus full
rank is preserved and \(|\det Y|\ge |\det X|\).

## Separating displacements

For sufficiently large \(m\), take \(a=\lfloor\log_2m\rfloor\) and
places \(b_j=2^{\lfloor ja/q\rfloor}\) for \(0\le j<q\).
Reserve one copy at each place, which costs at most
\(q m^{1-1/q}\le m\) for sufficiently large \(m\). Expand the
remainder at those places by successive division and add one to each
digit. The resulting \(L_j\) are positive, each \(O_q(m^{1/q})\), and
\((L_j-1)b_j<b_{j+1}\) below the highest place. Thus possible
positive repetition displacements from different chunks are disjoint.
Replacing two copies by one Golay pair of twice the length deletes
the corresponding displacements.

A positive displacement from one chunk cannot coincide modulo \(m\)
with a negative displacement from another. Their absolute values
would have to sum to \(m\), but each is strictly less than its own
chunk length and the two lengths sum to at most \(m\). Therefore at
a nonzero cyclic displacement at most one chunk contributes, even
after combining terms that wrap within that chunk. Whenever a
contribution survives, all \(q\) values \(B_w(s)\) have the same
nonzero magnitude. Equation (2) retains exactly half of them.

At zero displacement, \(b_\ell A_\ell(0)=N_\ell\). If \(m\) is
odd then \(B_w(0)\equiv\sum N_\ell=m\pmod2\) for every \(w\).
All \(q-1\) off-diagonal labels survive in \(X\), and \(q/2-1\)
survive in \(Y\). This proves (1). For arbitrary \(m\), a fixed
nonzero \(w\) belongs to \(h^\perp\) for precisely \(q/2-1\) of
the \(q-1\) nonzero choices of \(h\). Averaging therefore retains at
most half of the nonzero off-diagonal labels at time zero. Choosing
the direction that minimizes their count proves the probability bound.

The same averaging, with squared entries as weights, gives a choice
for which the squared Frobenius Gram defect is at most half its
previous value. For odd \(m\) all choices attain (1), so both
improvements can be achieved together. For \(q=4\) this also holds
at even \(m\). Each hyperplane retains just one of the three
nontrivial labels at zero, and choosing the smallest magnitude
minimizes both quantities.

## An exact count for skew repetition signs

In each chunk absorb the largest power of two dividing \(L\) into
the Golay length \(b\) by repeated doubling. Write the resulting
odd \(L=2h+1\). For copy indices centered at zero take
\(c_{-i}=1,\ c_i=(-1)^i\) for \(0\le i\le h\). Let \(C_d\) be its
aperiodic autocorrelation at displacement \(d\), \(1\le d\le 2h\).
Reversing the index pair negates its contribution when \(d\) is odd.
When \(d\) is even, all \(L-d\) contributions are signs and there
are an odd number of them. More precisely,
\[
 C_d=0\ (d\text{ odd}),\qquad
 C_d=\begin{cases}
       L-2d & d\le h,\\
       (-1)^h & d>h
     \end{cases}
                  \quad(d\text{ even}).
\]
For \(d\le h\) the pairs within the two halves, including the
center, contribute \((h-d+1)(1+(-1)^d)\), and the remaining pairs
give \(\sum_{j=1}^{d-1}(-1)^j\). For \(d>h\) all pairs cross the
center, giving \(\sum_{j=d-h}^{h}(-1)^j\).

These signs still give full rank. With \(k=\lfloor h/2\rfloor\) and
\(r=\lceil h/2\rceil\), the centered polynomial on the unit circle has
real part \(\sin((2k+1)\theta)/\sin\theta\) and imaginary part
\(-2\sin^2(r\theta)/\sin\theta\), by summing the even and odd pairs
of exponents. Since \(\gcd(2k+1,r)=1\), both can vanish only where
\(\sin\theta=0\), and there the centered polynomial actually has real
part \(2k+1\). The constant word also has full rank in the construction.

The surviving positive displacements are all even as integers, and
moving powers of two from \(L\) into \(b\) only deletes possible
displacements from the separated ranges. For odd \(m\) a positive
and a negative one cannot coincide cyclically, even from the same
chunk, since two even integers cannot sum to \(m\). Each chunk
therefore contributes exactly \(L_\ell-1\) nonzero cyclic displacements,
where \(L_\ell\) now denotes its odd copy count. In particular
\[
  (n-1)p(Y)=\frac q2-1+\frac q2\sum_\ell(L_\ell-1)
                        \qquad(m\text{ odd}).                    \tag{3}
\]

## Distance from the existence threshold

At \(n=8m\) with \(m\) odd, the retained nontrivial label at time zero
gives a failed partner to every row and column for every choice of
lengths, signs and direction in this construction. Thus
\(p(Y)\ge1/(n-1)\) throughout this residue class, including after
averaging over those choices. The strict reverse inequality is the
[general existence criterion](gram_pair_threshold.md). Formula (3)
also counts exactly the failures at the other displacements for the
specified signs and lengths.

The [evaluator](../code/golay_pair_probability.py) computes the actual
probabilities without storing the square. Here \(m\ge q\) and \(q\ge2\)
is a power of two.

~~~python
from theory.code.golay_pair_probability import GolayGoethalsSeidelMatrix, GolaySignMatrix

compressed = GolayGoethalsSeidelMatrix.from_parameters(m, q, repetition_profile="skew")
original = GolaySignMatrix(compressed.chunks, repetition_profile="skew")
p_old = original.pair_failure_probability()
p_new = compressed.pair_failure_probability()
~~~
