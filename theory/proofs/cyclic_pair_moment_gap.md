# A logarithmic lower bound on the number of partners at a failure

For every sufficiently large \(n=4h\), there is a nonempty class of
four-sequence Goethals–Seidel matrices in which any failed matrix
has at least \(2(k+2)\) nonorthogonal partners per row and per column,
where \(k=\lfloor\log_2 u/40\rfloor\), \(u=h\) for odd \(h\), and
\(u=h/2\) for even \(h\). The class has members with at most
\(O(\sqrt n)\) partners per label, with an absolute constant. For any
law supported on the class, writing \(p_n\) for the chance a uniform
pair of distinct row labels fails (equally, a column pair),
\[
              \Pr(H)\ \ge\ 1-\frac{(n-1)p_n}{2(k+2)}.             \tag{1}
\]
The class is specified by its sequence construction and congruences
below. The existence threshold inside this class consequently grows
as a multiple of \(\log n/(n-1)\). The upper bound proved here on
\(p_n\) is \(O(n^{-1/2})\). These two estimates leave open whether
a Hadamard matrix occurs at every sufficiently large admissible order.

## Weighted sums of correlations

For four sign words of length \(u\), let \(v_x\) be their column of
four signs at time \(x\) and \(\sigma=\sum_x v_x\). Require
\(\|\sigma\|^2=4u\). Define the positive aperiodic correlations
\[
                  T(t)=\sum_{x=0}^{u-1-t}v_x\cdot v_{x+t}
                       \qquad(1\le t<u).
\]
The margin condition gives \(\sum_{t>0}T(t)=0\) on expanding the square.
Take a prime \(p\) between \(4u\) and \(8u\) by Bertrand's postulate.

When \(h=u\) is odd, use the four words directly on \(C_u\).
For \(1\le j\le k\) require
\[
             \sum_{t=1}^{u-1} [t(u-t)]^j T(t)=0 \pmod p.        \tag{2}
\]
Write \(S(t)=T(t)+T(u-t)\) for the cyclic correlation at \(t\).
The weights \(\lambda_t=t(u-t)\) agree at inverse displacements.
They are distinct modulo \(p\) for \(1\le t\le(u-1)/2\), since
\(\lambda_a-\lambda_b=(a-b)(u-a-b)\). The margin identity and (2)
therefore say \(\sum_{t=1}^{(u-1)/2}\lambda_t^j S(t)=0\bmod p\)
for \(0\le j\le k\). If only \(s\le k+1\) of these correlations were
nonzero, the first \(s\) equations would be an invertible Vandermonde
system on their support. Since \(|S(t)|\le4u<p\), vanishing modulo
\(p\) implies vanishing over the integers. Thus a failure has at
least \(k+2\) pairs of inverse displacements.

When \(h=2u\), require instead
\[
                     \sum_{t=1}^{u-1} t^{2j} T(t)=0 \pmod p
                         \qquad(1\le j\le k).                    \tag{3}
\]
The nodes \(t^2\), \(1\le t<u\), are distinct modulo \(p\). The
same argument shows that \(T\) vanishes at all positive displacements
or has support of size at least \(k+2\). On \(C_{2u}\) append
\(Jv_x\) to the four words, where \(J(a,b,c,d)=(-b,a,-d,c)\).
The half-period correlation is zero. At \(t\) and \(2u-t\) for
\(1\le t<u\), the correlation is \(2T(t)\): the within-half
contributions coincide and the cross terms cancel because \(J^T=-J\).
Also \(\|(I+J)\sigma\|^2=8u\).

On either cycle, the row and column Grams of the four-sequence
Goethals–Seidel array are direct sums of the same cyclic correlation
matrix. Each nonzero off-diagonal displacement gives exactly one
partner per label. This proves (1) by taking expectations of the
partner count, which equals \((n-1)p_n\) in expectation.
[Four-sequence Gram identity](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

## Choosing the words before imposing the congruences

Choose a dyadic \(b\) between \(8\sqrt u\) and \(16\sqrt u\). Let
\(L\) be the largest even integer with \(b(L+2)\le u-4\) and let
\(W=u-b(L+2)\), so \(4\le W<2b+4\). A binary Golay pair \(P,Q\) of
length \(b\) gives the column polynomial \(G=(P,P,Q,Q)^T\), with
\(G^*G=4b\). Here the star transposes and replaces \(z\) by \(z^{-1}\).
Let \(C\) be a column of four sign words of length \(b\), and
\(V=(H,-H,K,-K)^T\) with \(H,K\) sign words of length \(W\).
Put \(D(w)=\sum_{i=0}^{L-1}(-w)^i\) and take the words with column
polynomial
\[
 F(z)=D(z^b)G(z)+z^{bL}(1+z^b)C(z)+z^{bL+2b}V(z).
\]
These three stretches fill the full length \(u\) with signs. There
are \(O(L+b+W)\) possible positive displacements in \(F^*F\).
Indeed the first stretch alone gives only multiples of \(b\).
The last two stretches together have length \(2b+W\). The first
and last are perpendicular. In the remaining cross term,
\((1+w)D(w^{-1})=w(1-w^{-L})\), so it consists of two translates
of \(G^*C\) and their adjoints. Each translate has at most \(2b-1\)
displacements. This support bound holds for every choice of \(C,H,K\).

To set the margins choose a four-square representation of \(u\).
If \(u\) is even, double its vector to get \(\sigma\). The number
of coordinates congruent to 2 modulo 4 is even, so pair coordinates
of like residue modulo 4. If \(u\) is odd, apply the order-four
Walsh matrix to the representation vector. All four entries are
odd because their parities agree with \(u\); flip signs as needed
to arrange opposite residues modulo 4 in each pair. Either way
\(\|\sigma\|^2=4u\), \(|\sigma_i|\le2\sqrt u\), and the two target
entries in each pair are negatives modulo 4.

Choose sums \(a,c\) for \(H,K\) with \(|a|,|c|\le2\) so that
\((a,-a,c,-c)\equiv\sigma\bmod 4\). They have the parity of \(W\)
and are attainable. As \(D(1)=0\), each word of \(C\) now needs
an even sum, its coordinate of \((\sigma-(a,-a,c,-c))/2\).
This is at most \(\sqrt u+1\) in magnitude. Some coordinate
\(\sigma_i\ne0\), including for even \(u\), and its magnitude is
less than \(p\). In that word of \(C\) reserve the zero-sum blocks
described next. They use \(o(\sqrt u)\) positions and have even
length. The remaining positions realize the required even sum.
The other three words of \(C\) can be filled with their prescribed
sums directly.

## Setting one weighted sum at a time

For \(r=2j\) and a positive integer \(d\), the polynomial
\[
  B_{r,d}(z)=(1+z+\cdots+z^{d-1})
                      \prod_{\ell=0}^{r-1}(1-z^{d2^\ell})
\]
has a sign at each of its \(2^rd\) positions. It is the
length-\(2^r\) Thue–Morse word with each sign repeated \(d\) times.
It has a zero of multiplicity \(r\) at 1. Its moments
\(\sum_x x^s [z^x]B_{r,d}\) vanish for \(0\le s<r\), and its
moment of degree \(r\) is
\[
                  c_r d^{r+1},\qquad c_r=r!\,2^{r(r-1)/2}.
\]
Indeed the degree-\(r\) moment equals the \(r\)-th derivative at
1 since all lower derivatives vanish; \(r\) is even. Translating
the word preserves these moment values.

Install disjoint contiguous copies of these words in the chosen
coordinate of \(C\). The two copies of \(C\) in \(F\) carry identical
choices. Consider changing the sign of one entire \(B_{r,d}\) in
both. For a polynomial weight \(q(t)\) on positive displacements,
the sum to be changed is
\[
         \sum_{x<y} q(y-x) v_x\cdot v_y.
\]
Products between two changed signs are unaltered. Products between
two unchanged signs are also unaltered. Every other term has one
point inside a flipped interval and one in the same coordinate
strictly outside both intervals. For a fixed outside point \(y\),
\(q(|x-y|)\) is a polynomial in \(x\) on each flipped interval,
since \(y\) lies entirely to one side of it. All weights of degree
less than \(r\) therefore have zero change, regardless of any earlier
or later sign choices. When \(q\) has degree \(r\), the leading
coefficient is the same on both sides since \(r\) is even. The two
flipped words have zero sum, so the sum of the outside signs in that
coordinate is exactly \(\sigma_i\). Flipping from the displayed
orientation to its negative changes the weighted sum by
\[
                 -4\, [t^r]q(t)\ \sigma_i c_r d^{r+1}.          \tag{4}
\]
This accounts for all internal and cross terms, including the other
occurrence of \(C\). In (2) the leading coefficient is \((-1)^j\)
and in (3) it is 1. The coefficient multiplying \(d^{r+1}\) in
(4) is nonzero modulo \(p\) since \(p>4u\), \(r<p\), and
\(0<|\sigma_i|<p\).

Set \(B=2^{r+1}\). For each \(a=0,\ldots,\lfloor\log_B p\rfloor\),
install \(B-1\) disjoint words with \(d=2^a\). Starting them in the
displayed orientation allows any base-\(B\) digit at place \(a\) as
the number flipped. Formula (4) then covers every residue modulo \(p\):
the digits can represent every integer from 0 through \(p-1\), and the
common multiplier is invertible. Use them to set the weighted sum of
index \(j\) equal to zero modulo \(p\). Flips for a later \(j\)
preserve all earlier sums since their weights have lower degree.
All flips preserve the exact margins.

The number of positions required at \(r\) is at most
\(2^{2r+2}p^{1/(r+1)}\), by summing the geometric series of word
lengths. For \(2\le r\le2k\), \(2^{2r}\le u^{1/10}\) and
\(p^{1/(r+1)}\le(8u)^{1/3}\). Summing over the \(k\) choices gives
\(O((\log u)u^{13/30})=o(\sqrt u)\). This justifies the space
reserved in \(C\). The displacement bound remains \(O(\sqrt u)\)
under all these sign changes. Cyclic folding in (2) or the
half-extension in (3) then gives at most \(O(\sqrt n)\) partners.

The congruences define a class independently of this particular
way of filling it. At odd \(h\), equivalently they are congruences
on the cyclic Gram entries, and every exact cyclic four-sequence
solution satisfies them. At even \(h\), the definition using (3)
applies to the stated half-extension. Any exact output of this
extension satisfies (3). The result proves feasibility together with
an upper bound on the pair probability. The expected partner count
needed for positive success in (1) is strictly below \(2(k+2)\).
The alternating part used here has nonzero correlations at interior
multiples of \(b\) for every choice of switches. At \(5b\), the
terminal segments have total length less than \(5b\) for large \(u\),
and their second cross interval starts beyond \(bL\). The
[interior displacement calculation](alternating_bulk_pair_probability.md#a-surviving-displacement-and-full-rank)
thus applies with the two extra reserved positions here. The stopping
rule concerns the full class defined by the equations.
