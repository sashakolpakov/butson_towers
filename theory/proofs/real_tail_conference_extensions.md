# Extending a near-half conference frame with a real tail

Fix \(N=2m\) with \(m\) odd. In the frame \([C+iI_a\mid B]\), the
matrix \(C\) is a real symmetric conference matrix and \(B\) consists
of signed rows of a **real** Hadamard matrix. Thus the only imaginary
entry in native row \(i\) is on its diagonal. A random choice of donor
rows and relative signs usually prevents even one more row. Here we
choose the donor rows and signs together, with several additional rows
in mind. [Random choice at every prescribed width](quaternary_sources_at_odd_indices.md#random-relative-signs-at-every-prescribed-width)

**Theorem.** For every fixed \(0<\epsilon<1/2\) there is a constant
\(\delta>0\) such that the following holds for every sufficiently large
\(N\equiv2\bmod4\). There is a single frame \([C+iI_a\mid B]\) as
above, of width \(a+b=N\), with \(b-a\asymp N^{1-\delta}\). It has
\[
                t=\lfloor(1/2-\epsilon)\log_2 N\rfloor
\]
additional row positions. Each position admits at least
\(\exp(cN^{1-3\delta}\log N)\) distinct labeled rows. Any choice of
one row at each position gives \(a+t\) mutually orthogonal quaternary
rows. Each new row has a prescribed real head and
\(\asymp N^{4\delta}\) imaginary tail entries.

In particular, the real-tail requirement is compatible with several
simultaneous additions at every large width. Here \(a+t<N/2\).
Earlier extensions of a near-half frame used a quaternary tail donor
to supply two fiber sizes. We use its real doubling and put the
necessary imaginary phases in the **new** rows.
[Earlier construction and choice of orders](quaternary_tensor_row_families.md#choosing-the-orders)

## The donor and its marked columns

Use the order choice in the preceding reference with its additional
dyadic factor set to 2. For an arbitrarily small fixed \(\eta>0\)
within that lemma's range, it gives \(u,v\asymp N^\eta\), with \(u\)
dyadic and \(v=s^2+1\) for an odd prime \(s\), a Paley order \(a=p+1\),
and \(b=2uvh\) with a real Hadamard matrix \(H_h\) of order \(h\).
In detail, the lemma chooses \((v,N-1)=1\) uniformly in \(N\);
the progression \(p\equiv N-1\bmod 2uvQ\) is consequently reduced,
where the dyadic grid modulus \(Q\) supplies \(H_h\).
Thorner and Zaman's short-interval theorem, including its
exceptional-zero case, places \(p\) at distance \(\asymp N^{1-\eta/2}\)
below \(N/2\). We therefore have \(a+b=N\) and
\(d=b-a\asymp N^{1-\eta/2}\). Take \(\delta=\eta/2\) sufficiently
small that \(3\delta<\epsilon\) and \(5\delta<1\).
[Uniform choice of \(u,v,p\)](quaternary_tensor_row_families.md#choosing-the-orders) · [Thorner–Zaman, Theorem 1.1 and equation (1.8)](https://arxiv.org/pdf/2108.10878#page=2)

Put \(L=u,\ U=2v\), so \(\gcd(2L,U)=4\). The symmetric Paley
conference matrix over \(\mathbb F_{s^2}\) supplies a quaternary
Hadamard matrix of order \(v\); Cohn's doubling gives a real
Hadamard matrix \(H_U\) of order \(U\). Use the real square donor
\[
                     W_L\otimes H_U\otimes H_h ,
\]
with first columns normalized to ones. A whole \(L\)-fiber varies
only the first column index. A whole \(U\)-fiber varies only the
second. [Cohn's doubling](quaternary_sources_at_odd_indices.md#cohns-doubling-map-and-its-inverse)

Write \(X=C+I_a\). Choose \(t\) distinct indices \(i_1,\ldots,i_t\)
of \(X\), called the pivots. In \(H_h\) choose \(t\) distinct column
indices \(z_1,\ldots,z_t\). The marked donor columns are
\(k_j=(0,0,z_j)\). We will choose and sign the retained rows of the
donor so that
\[
                      B_{r,k_j}=X_{r,i_j}\quad(1\le r\le a).
\]
In particular, \(B_{i_j,k_j}=1\). We also want the donor row for
pivot \(i_j\) to have its own first and second factor labels
\(\alpha_j,\beta_j\), each used by no other retained row. Take all
\(\alpha_j\) distinct and all \(\beta_j\) distinct. Set aside \(t\)
further distinct second-factor labels \(\beta'_j\), used by no
retained row.

Here is how to meet these requirements. A list of \(t\) signs has
\(T=2^{t-1}\) possible patterns up to simultaneous negation. In
\(X\) one can choose \(t\) columns so that each pattern occurs
\(a/T+O(\sqrt a)\) times. Indeed distinct rows of \(X\) have inner
product \(\pm2\), since \(XX^{\mathsf T}=aI+2C\). On \(t\) independent
uniform columns, the probability that two fixed rows agree up to sign
is at most \(T^{-1}(1+2/a)^t\). If \(n_f\) counts rows of pattern
\(f\), this bounds \(\mathbb E\sum_f(n_f-a/T)^2\) by
\(a+O(at/T)=O(a)\). Markov's inequality gives this order of total
squared deviation with probability at least \(3/4\) after enlarging
the constant. The probability of a repeated column is \(O(t^2/a)\).
The same calculation for \(H_h\), whose distinct rows have inner
product zero, supplies distinct marked columns with all pattern
counts \(h/T+O(\sqrt h)\).

Each pivot can use its assigned \(\alpha_j,\beta_j\), since every
pattern occurs in \(H_h\). Changing the sign of that donor row gives
the required orientation. For the nonpivot rows the capacity per
pattern is at least
\[
                   (L-t)(U-2t)\big(h/T-O(\sqrt h)\big).
\]
This exceeds \(a/T+O(\sqrt a)\). Indeed the unused margin \(d/T\)
dominates the costs \(O(bt/(LT)+bt/(UT))\), since \(L,U\asymp
N^{2\delta}\) and \(d\asymp N^{1-\delta}\). It also dominates
\(LU\sqrt h=O(N^{1/2+2\delta})\) and \(\sqrt a\), since
\(T\le N^{1/2-\epsilon}\) and \(\epsilon>3\delta\). Thus we can
assign distinct donor rows of each pattern and orient them to obtain
all the required equalities on the marked columns.

## Writing the additional rows

Divide the \(h\) third-factor column indices into halves, putting
all \(z_j\) in the first half. Reserve this half for changes on
whole \(L\)-fibers and the other for changes on whole \(U\)-fibers.
Choose the numbers \(n_F,n_I\) of the respective fibers from
\[
                   2L n_F+U n_I=d+2 .
\]
Here \(4\mid d+2\). Since \(U/4\) is odd and \(L/2\) is dyadic, we
can take the unique \(L/2\le n_I<L\) in the required residue class
modulo \(L/2\). Then \(U n_I=O(N^{4\delta})=o(d)\) and
\(n_F\asymp N^{1-3\delta}\). Both counts fit in their respective
halves, and \(n_F>t\).

At each position choose a union \(F\) of \(n_F\) first-half \(L\)-fibers
containing *all* marked columns, and a union \(I\) of \(n_I\) second-half
\(U\)-fibers. These choices may be made independently at each position.
For the pivot \(i=i_j\), put
\[
          \sigma_j(u)=H_U(\beta_j,u)H_U(\beta'_j,u).
\]
Use \(X_{i*}\) for the new head. Begin its tail with \(-B_{i*}\). On \(F\)
use \(+B_{i*}\), and on \(I\) use \(+i_{\mathbb C}\sigma_j B_{i*}\),
where \(i_{\mathbb C}=\sqrt{-1}\) and \(u\) is the second column
coordinate. Finally replace its \(+1\) entry at \(k_j\) by
\(+i_{\mathbb C}\). Thus the imaginary support has \(U n_I+1\) entries.

To check perpendicularity to native row \(r\), use the Hermitian
product linear in the new row. If \(r\ne i\), the real flip on each
\(L\)-fiber contributes zero, by the private label \(\alpha_j\). On
each \(U\)-fiber both the old row product and the product after
multiplication by \(\sigma_j\) sum to zero. Indeed the pivot uses
\(\beta_j\) before that change and \(\beta'_j\) afterwards, and both
differ from the label of \(r\). The only remaining tail product is
\((i_{\mathbb C}-1)B_{r,k_j}=(i_{\mathbb C}-1)C_{ri}\). This cancels
the head product \((1-i_{\mathbb C})C_{ri}\). When \(r=i\), the
\(\sigma_j\) sum on a whole \(U\)-fiber is zero. The tail product is
\[
          -b+2|F|+|I|+i_{\mathbb C}-1
                       =-(a-1)+i_{\mathbb C},
\]
which cancels the head product \(a-1-i_{\mathbb C}\).

Consider two different new rows before changing their marked entries.
On the first half, changing their signs on different choices of whole
\(L\)-fibers preserves their mutual product, as their first-factor
labels differ. On the second half the two \(U\)-labels at any whole
fiber belong to disjoint pairs \(\{\beta_j,\beta'_j\}\). Their product
still sums to zero there, including the fibers changed in only one
row. Together these facts preserve the original zero tail product.
At their two marked sites, both rows used \(+B_{i*}\) on the first
half. The two marker changes contribute
\(((i_{\mathbb C}-1)+(-i_{\mathbb C}-1))C_{i\ell}=-2C_{i\ell}\).
Their real heads have product \(2C_{i\ell}\), as required.

For any fixed \(I\), different \(F\) produce different words with
the same head. The \(t\) markers lie on distinct \(L\)-fibers, so
the number per position is at least
\[
             \binom{b/(2L)-t}{n_F-t}.
\]
The logarithm of this binomial coefficient is
\(\gg N^{1-3\delta}\log N\), because \(n_F\asymp d/L\) and
\(b/d\asymp N^\delta\). This proves the claimed number of independent
choices. The constructive step uses actual tail words and exact Gram
equations.

## A finite check with independent choices at two positions

Take the normalized Paley conference matrix \(C\) over \(\mathbb F_5\),
indexed by the border and then \(0,1,2,3,4\). Take \(L=4,\ U=12,\ h=4\).
For \(H_U\) use the real Cohn double of \(C+iI_6\) in the block
convention of Lampio, Östergård and Szöllősi's Theorem 4.2, normalizing
its first column and then its first row to \(+1\). Use the Sylvester
matrices on both order-four factors, with entries
\((-1)^{\langle r,c\rangle}\) in binary order. The native rows of the
order-192 donor, listed in the same order as \(C\), have labels
\[
 (0,0,0),\ (1,1,0),\ (2,4,0),\ (2,4,1),\ (2,4,3),\ (2,4,2).
\]
No row sign changes are needed. Take the first two native rows as pivots,
\(z_1=0,\ z_2=1\), and fresh second labels 2 and 3.
[Lampio, Östergård and Szöllősi, Theorem 4.2](https://www.ams.org/mcom/2020-89-321/S0025-5718-2019-03453-1/S0025-5718-2019-03453-1.pdf)

Here \(d+2=188=2\cdot4\cdot22+12\). Use 22 of the 24 first-half
\(L\)-fibers, retaining both marked fibers, and one of the eight
second-half \(U\)-fibers. This gives
\(8\binom{22}{2}=1848\) distinct words per pivot. Each has 13
imaginary entries. An exact evaluation of all 3,415,104 cross-pivot
products gives zero in every case, as do all products with the six
native rows. The Gram diagonal is 198. This finite check uses a wider
split than the asymptotic theorem. The regression replay checks both
integer parts and uses the independence of the two fiber choices to
verify all cross-products by bilinearity.
[Width-198 Gram replay](../tests/test_real_tail_conference_extensions.py)
