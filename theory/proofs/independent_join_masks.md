# Independent changes to the smaller panel of a Hadamard join

There is an absolute \(\delta>0\) with the following property. Every sufficiently
large \(4\mid n\) has real Hadamard orders \(a+b=n\), with
\(d=b-a\asymp n/\log n\), and a join of all \(a\) rows of the smaller matrix
to distinct signed rows of the larger matrix. This join extends by
\(t\ge n^\delta\) mutually orthogonal sign rows. The head of each added row
comes from its own pivot row in the smaller matrix by flipping just one
entry. The \(t\) flipped coordinates are distinct. Thus each head has
correlation \(a-2\) with its pivot and the \(t\) change masks have affine
rank \(t-1\) over \(\mathbb F_2\). The suffix differs from its own pivot
in \(d/2+1\) entries.

The affine rank stays \(t-1\) even if each head is compared to an
arbitrary signed native row, with choices and repetitions allowed
independently across heads.

The proof has two parts. We first choose marked columns of the smaller
matrix whose joint sign patterns fit into the larger matrix. We then use
the unused columns of the larger matrix to adjust the inner products.
The latter calculation is simplest for \(n\equiv4\pmod8\).

## Source orders

All logarithms in the parameter choices are natural. Write \(n=4gu\)
with \(g\) a power of two and \(u\) odd. The following finite choice of
primes fixes the constants in the proof. For each odd residue \(u\bmod16\)
choose two distinct fixed primes \(p_1,p_2>2^{20}\), both congruent to
\(18u-1\bmod32\), such that the product of the two integers
\(h_j=(p_j+1)/2\) is not a square. To do so, choose \(p_1\) first and
take an odd prime \(v\nmid p_1+1\). In addition to the dyadic condition
impose \(p_2\equiv v-1\bmod v^2\). Dirichlet's theorem gives the
required primes. In particular \(p_j\equiv1\bmod4\) and
\(h_j\equiv9u\bmod16\).

Let \(P_*\) be the largest of the primes chosen for these eight residues.
Set
\[
 c=\frac{1}{2000\log(2P_*)},\qquad
 k=4\left\lfloor\frac{c\log n}{4}\right\rfloor,\qquad
 r=\lfloor k/40\rfloor,\qquad T=2^r.
\]
We will take \(t=T\). In particular \(n^{c\log 2/100}\le T\le n^{1/1000}\)
for all sufficiently large \(n\).

For the pair attached to \(u\bmod16\), choose a prime
\(5\le\ell\ll\log n\) not dividing \(np_1p_2h_1h_2\), with
\((h_1h_2\mid\ell)=-1\), using the Legendre symbol. Indeed the nonsquare
\(h_1h_2\) defines a nonprincipal quadratic character. A fixed reduced
residue class of primes has character value \(-1\). By the prime number
theorem in this fixed progression, their log weights up to \(C\log n\)
sum to more than \(2\log n\) for sufficiently large fixed \(C\). The
primes dividing \(np_1p_2h_1h_2\) account for at most \(\log n+O(1)\).
One of \(p=p_1,p_2\) therefore satisfies \((u/h\mid\ell)=1\), where
\(h=(p+1)p^k/2<n^{1/1000}\). Here \(4\mid k\), so \(p^k\) is a square
modulo \(\ell\) and is \(1\bmod16\).

Take \(L\) the largest dyadic integer at most \(n^{1/50}\) and \(K\) the
largest integer of the form \(4\ell^{4j}\) at most \(n^{1/50}\).
Then \(L,K=n^{1/50+o(1)}\), \(\gcd(L,K)=4\), and both are real
Hadamard orders. Take a dyadic \(Q=n^{o(1)}\) for which every multiple
of \(Q\) through \(n\) is a Hadamard order, and set \(M=LKTQ\).
In particular \(M\le n^{0.041+o(1)}\).
[Muzychuk and Xiang, the orders \(4m^4\) for odd \(m\)](https://arxiv.org/abs/math/0501026)
and [the uniform dyadic order bound](symmetric_hadamard_orders.md)

Suppose first that \(g\le n^{1/10}\). The class \(u/h\) has a square
root modulo \(M\) that is \(3\bmod8\). At the odd prime \(\ell\) this is
the usual lift of a nonzero square root. At two we have \(u/h\equiv9\bmod16\).
Starting from \(3\bmod8\), a root modulo \(2^e\), \(e\ge4\), can be
adjusted by \(2^{e-1}\) to supply the next bit of its square. Combine
the two roots by the Chinese remainder theorem.

Put \(x=\sqrt{n/(8gh)}\). In this reduced class modulo \(M\) there is
a prime \(s\) between \(x(1-2/\log n)\) and \(x(1-1/\log n)\).
Here \(x\ge n^{0.449}\) eventually, the interval length is \(x/\log n\),
and its length divided by \(\varphi(M)\) exceeds \(x^{0.89}\).
To see uniformity for the varying radical \(D=2\ell\ll\log n\), use
Thorner and Zaman's Corollary 3.1. Their bound following that corollary
excludes an exceptional zero when \(\log M>C_0\sqrt D(\log D)^2\),
as holds here. Thus their \(\lambda=1,\theta=7/12\). In the error term
of Corollary 3.1 itself the denominator is \(o(\log x)\) since
\(\log D=O(\log\log n)\) and the remaining logarithmic powers are
strictly below one. The relative error tends to zero and the sum
counts primes directly.
[Thorner and Zaman, Corollary 3.1 and the following zero bound](https://arxiv.org/pdf/2108.10878#page=6)

Set \(a=4g s^2h,\ b=n-a\). These choices give \(M\mid b\) and
\(b-a\asymp n/\log n\). Write \(H_g\) for a Walsh matrix. For the
smaller source use
\[
            A=H_g\otimes\sum_{\nu=0}^3 X_\nu\otimes A_\nu.
\]
The four disjoint signed \(X_\nu\) form an orthogonal design of order
\(4s^2\) and type \((s^2,s^2,s^2,s^2)\), available for primes
\(s\equiv3\bmod8\). The \(A_\nu\) are Turyn's Williamson quadruple at
\(p\) after \(k\) Spence steps. They are symmetric, commute, and
\(\sum_\nu A_\nu^2=4hI\), so Cooper–Wallis substitution gives a
Hadamard matrix of order \(a\).
[Design source, Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16),
[Cooper and Wallis](https://doi.org/10.1017/S0004972700045019),
[Turyn’s starter](https://doi.org/10.1016/0097-3165(72)90095-7),
[Spence, Theorem 4](https://doi.org/10.1017/S1446788700020255), and
[the Spence entry formula and its Gram proof](spence_pair_reduction.md#a-set-of-columns-in-the-spence-construction)

If \(g>n^{1/10}\), choose any multiple \(b\) of \(M\) in
\([n/2+n/\log n,n/2+2n/\log n]\). Its length exceeds \(M\). Now
\(TQ\mid n\), hence \(A=W_T\otimes H_{a/T}\) exists for \(a=n-b\).
This gives the same gap. In either branch \(Z=b/(LKT)\) is divisible
by \(Q\), so there is a Hadamard matrix \(H_Z\).

## The patterns on the marked columns

Choose an injective linear map \(G:\mathbb F_2^r\longrightarrow\mathbb
F_2^k\) for which each nonzero image has Hamming weight at least \(k/4\).
For a random binary \(k\times r\) matrix, each fixed nonzero input has
a uniform image. The union bound \(2^r2^{-k(1-H_2(1/4))}<1\) proves
existence, where \(H_2\) is binary entropy. Index the \(T\) markers by
\(v\in\mathbb F_2^r\). In the Spence source fix one column label in
each of the outer factors and the starter. In the \(k\) field coordinates
of \(c_v\), use zero or one according to \(\alpha=Gv\). These columns
are distinct. In the large-\(g\) branch just take the \(T\) Walsh columns
at one fixed second-factor column.

Consider sign patterns on these markers up to multiplication of the
entire pattern by \(-1\). Let \(\mathcal W\) be the group of the \(T\)
Walsh patterns \(v\mapsto(-1)^{w\cdot v}\) in this quotient. If
\(N_f\) denotes the number of rows of \(A\) of projective pattern \(f\),
we will use the estimate
\[
       \sum_{\mathcal O}T\max_{f\in\mathcal O}N_f
              \le a\bigl(1+O(e^{-c_1 k})\bigr).                \tag{1}
\]
Here \(\mathcal O\) ranges over the cosets of \(\mathcal W\), \(c_1>0\)
is absolute, and at most \(4h\) cosets occur in the Spence branch. For
\(A=W_T\otimes H_{a/T}\) there is only one coset and (1) is equality.

To prove (1), sample a uniform source row in the Spence branch. Its field
labels \(x_1,\ldots,x_k\) are independent and uniform in \(\mathbb F_p\).
Call a position exceptional if \(x_j\in\{0,1\}\), and let \(e\) count
those positions. Call \(j\) free when \(j\ge2\) and neither \(j-1\) nor
\(j\) is exceptional. There are at most \(2e+1\) nonfree positions.
Condition on the set of exceptional indices, on the labels at all
nonfree positions, and on the outer and starter row labels. The labels
at free positions are still independent and uniform outside \(\{0,1\}\).

At a nonexceptional position the two outputs of a Spence pair agree
pointwise, since the two terms \(K+I\) and \(K-I\) agree away from the
diagonal. Thus the inputs at a free position agree for every choice of
the preceding marker bits. Both outputs acquire the same sign
\(\chi(x_j-\alpha_j)\), where \(\chi\) is the quadratic character.
This factor pulls through all subsequent steps by homogeneity of the
pair recurrence. Up to a global sign, its contribution is
\((-1)^{\beta_j\alpha_j}\), with
\[
  (-1)^{\beta_j}=\chi(x_j(x_j-1)),\qquad
  \mathbb E(-1)^{\beta_j}=-1/(p-2).
\]
The last identity is the quadratic-character sum \(-1\) over the full
field, with the two zero terms removed. After extracting all these
factors, the remaining pattern is fixed by the conditioning. The
random pattern is therefore in one Walsh coset. Its Walsh index is a
fixed shift of \(\sum_{j\ {\rm free}}\beta_j G_{j,:}\).

If \(e\le k/16\), each nonzero \(y\in\mathbb F_2^r\) has at least
\(k/4-2e-1\ge k/9\) nonzero components of \(Gy\) at free positions
for sufficiently large \(k\). Independence bounds the corresponding
Fourier coefficient of the Walsh index by \((p-2)^{-k/9}\).
Fourier inversion on \(\mathbb F_2^r\) gives point masses bounded by
\((1+T(p-2)^{-k/9})/T\). In the other strata use the bound one.
Since \(e\sim{\rm Bin}(k,2/p)\),
\[
  T\Pr(e>k/16)
      \le 2^{k/40}(32\mathrm e/p)^{k/16}
      \le e^{-c_1 k},
\]
and \(T(p-2)^{-k/9}\le e^{-c_1 k}\) as well for \(p>2^{20}\),
decreasing \(c_1\) if necessary. Sum these bounds weighted by the
stratum probabilities; the maximum of a sum on a coset is at most
the sum of the stratum maxima. This proves (1). At the chosen outer
column the outer row selects one of the four \(A_\nu\), up to sign.
Each has \(h\) rows, so there are at most \(4h\) projective patterns
and hence at most \(4h\) occupied cosets.

## A single matching for all markers

Use normalized Walsh matrices and take
\[
 H=W_L\otimes H_K\otimes H',\qquad
 H'_{(w,z),(v,y)}=(-1)^{w\cdot v}\lambda_z(v)H_Z(z,y).
                                                               \tag{2}
\]
Each of the \(Z\) functions \(\lambda_z:\mathbb F_2^r\to\{\pm1\}\)
can be chosen independently. Rows with different \(z\) are orthogonal
by summation in \(y\). At a common \(z\) the factors \(\lambda_z\) cancel
and Walsh orthogonality applies. Thus \(H\) is a real Hadamard matrix.
In \(H\) fix its first two column labels and one \(y\), and let its
marked columns \(j_v\) vary in \(v\). The block of \(LKT\) rows at a
given \(z\) contains \(LK\) copies of each projective pattern in
\(\lambda_z\mathcal W\).

Designate any \(T\) distinct rows of \(A\) as pivots, one per marker.
Give each a private \(z\)-block in \(H\), with its own first row label
in \(W_L\) and its own second row label in \(H_K\); the first labels
are all distinct, as are the second. Set \(\lambda_z\) so the pivot
has its desired pattern. The desired pattern is that of its \(A\)-row,
with the sign at its own marker reversed if \(n\equiv4\bmod8\).
Do not use the other rows in the private blocks. For the ordinary
rows exclude the first and second pivot labels and one auxiliary label
in each factor. Each remaining \(z\)-block then supplies
\(m=(L-T-1)(K-T-1)\) copies of every pattern in its coset.

For a coset \(\mathcal O\) allocate
\(\lceil\max_{f\in\mathcal O}N_f/m\rceil\) blocks with that pattern
coset. Counting whole blocks, including the \(T\) private ones, costs
at most
\[
     (LK/m)\sum_{\mathcal O}T\max_{f\in\mathcal O}N_f
                  + LKT(4h+T)                                 \tag{3}
\]
physical rows in the Spence case. Use \(1\) instead of \(4h\) in
the large-\(g\) case. We have \(LK/m=1+O(T/L+T/K)=1+o(1/\log n)\),
\(e^{-c_1k}=o(1/\log n)\), and \(LKT(4h+T)=o(n/\log n)\).
Hence (3) is at most \(a+o(d)<b\). Every remaining row of \(A\)
can be paired with a distinct available row of its type. A single
orientation for each retained row \(B_r\) of \(H\) now gives
\[
    B_r(j_v)=\sigma_{rv} A_r(c_v),\qquad
    \sigma_{rv}=
    \begin{cases}
      -1 & n\equiv4\pmod8\ \text{and }r\text{ is pivot }v,\\
      +1 & \text{otherwise}.
    \end{cases}                                                \tag{4}
\]
The joined rows \([A_r,-B_r]\) are mutually orthogonal.

## The sign rows and their inner products

A whole \(L\)-fiber means all columns obtained by varying the first
factor label at fixed other labels. Define a whole \(K\)-fiber in the
same way. For a pivot \(i\) and every other retained row \(r\), the
restricted product \(B_iB_r\) sums to zero on every whole fiber of
either kind: their labels differ in both factors. Write \(H_{ir}(V)\)
for this sum on a column set \(V\).

We will choose a union \(S\) of disjoint whole fibers. If \(n\equiv4\bmod8\)
put \(|S|=d/2+2\) and include every marker \(j_i\) in \(S\). If \(8\mid n\)
put \(|S|=d/2\) and keep all markers outside \(S\). These required
sizes are divisible by four because \(4\mid a,b\) and \(d\equiv n\bmod8\).
Reserve the entire \(L\)-fiber of each marker with the required status.
In the second case make the following additional reservations.

For \(i<l\) put
\[
 P_v=A_i(c_v)A_l(c_v),\qquad s_{il}=-(P_i+P_l)\in\{0,2,-2\}.
\]
Reserve for the later pivot \(l\) two sets of the same size, \(O_{li}\)
outside \(S\) and \(I_{li}\) inside \(S\), with
\[
 H_{li}(O_{li})=H_{li}(I_{li})=s_{il},\qquad
 H_{lr}(O_{li})=H_{lr}(I_{li})=0\quad(r\ne l,i\text{ retained}). \tag{5}
\]
All supporting fibers are mutually disjoint and avoid the marker
slices. Here is the construction. In a full fiber of either factor,
of width \(w=L\) or \(K\), let \(u,v\) denote the labels of \(l,i\)
in that order. Select the half where the product of the two factor
rows \(F_uF_v\) has sign \(\epsilon\). Against a row of factor label
\(u'\), the restricted product with \(F_u\) sums to
\[
 \frac w2\bigl(\mathbf1_{u'=u}+\epsilon\mathbf1_{u'=v}\bigr).
\]
The other factors give a single constant sign. Only \(i\) among the
other retained rows contributes, and either sign of \(w/2\) is available.
Choose \(eL/4+fK/4=1\) with \(0\le e<K/4\) and \(|f|\le L/4\);
this uses \(\gcd(L/4,K/4)=1\). With \(e\) half-fibers of width \(L\)
and \(|f|\) of width \(K\) we can therefore prescribe \(+2\) or \(-2\).
For value zero use the same sizes with the auxiliary label instead of
\(v\). Use two disjoint copies of the prescription, one on each side
of \(S\). This proves (5) and fixes the membership of their full
supporting fibers in \(S\).

For completeness a slice fixing the third tensor column label has
\(LK\) entries. Distinct marker slices cost at most \(TLK\). Four
private slices per pair suffice for (5), since a slice can hold \(K\)
disjoint \(L\)-fibers or \(L\) disjoint \(K\)-fibers. The total reserved
volume is \(O((T^2+T)LK)=o(d)\). Choose the other columns of those
slices outside \(S\). The size still needed is divisible by four,
is comparable to \(d\), and exceeds \(LK\). Call it \(m_0\).
Choose \(0\le v<L/4\) solving \(vK\equiv m_0\bmod L\), then
\(u=(m_0-vK)/L>0\). In fresh slices add \(u\) whole \(L\)-fibers and
\(v\) whole \(K\)-fibers using disjoint slices for the two families.
They need at most \(m_0/(LK)+2\) slices; this fits because \(d=o(b)\).

Flip \(c_i\) in \(A_i\) to form \(x_i\). If \(n\equiv4\bmod8\), form
\(y_i\) from \(B_i\) by flipping \(S\setminus\{j_i\}\). The two scores
against native row \(i\) agree since \(b-2(|S|-1)=a-2\). Against
native row \(r\ne i\) the scores are \(-2A_i(c_i)A_r(c_i)\) and
\(2B_i(j_i)B_r(j_i)\). They agree by (4), so \([x_i,y_i]\) is
orthogonal to \([A_r,-B_r]\). For two distinct pivots \(i,l\), the
common \(S\)-flip cancels from their suffix product. Their full inner
product is
\[
     -2\sum_{v\in\{i,l\}}\left(P_v+B_i(j_v)B_l(j_v)\right)=0
\]
by the single reversal at each pivot.

If \(8\mid n\), let \(U_l\) be the union, over \(i<l\), of the two
sets in (5). Flip \((S\cup\{j_l\})\mathbin\triangle U_l\) in \(B_l\).
Its size is \(d/2+1\), because equal numbers are removed and added.
The scores against the native pivot again equal \(a-2\). At any other
native row \(r\), the uncorrected suffix score equals
\(-2B_l(j_l)B_r(j_l)=-2A_l(c_l)A_r(c_l)\). Every correction has zero
net effect on this score by subtraction of its inside and outside
overlaps in (5). For two added rows \(i<l\), the common \(S\) cancels
and their uncorrected full inner product is \(-4(P_i+P_l)\) by (4).
The two private masks are disjoint and avoid all marked coordinates.
Only the correction belonging to \((l,i)\) contributes to their
product. It changes it by \(-2(2s_{il})=4(P_i+P_l)\). This proves all
the required inner products in the second case.

Each new word differs from its own source pivots in \(1\) and \(d/2+1\)
entries respectively, both positive and smaller than half of the
corresponding source width. Distinct signed source rows on different
labels are half a width apart. Finally the masks \(e_{c_i}\) are
distinct coordinate vectors, so their differences from the first have
rank \(T-1\). This proves the theorem with \(\delta=c\log 2/100\).

## Changing the reference pivots

The same \(t\) heads still have affine mask rank \(t-1\) if each is
measured against **any signed row of the smaller source**, independently
for each head. Repeated reference rows are allowed. First suppose
\(n\equiv4\bmod8\). To see the role of the binary row code,
normalize \(A\) to have first row and first column all \(+1\), absorbing
row sign changes in the freely chosen reference signs. Common column
sign changes leave every comparison mask unchanged. Let \(M=(J-A)/2\)
over \(\mathbb F_2\), and use \(\mathbf1\) for the all-ones vector.

Here \(g=1\) and \(a\equiv4\bmod8\). Each nonfirst row has even weight
\(a/2\); two different nonfirst rows have \(a/4\) common negative entries,
an odd number. The same holds for columns. The first row and column of
both binary Gram matrices are zero, and their remaining square block
is \(I+J\). In particular \(M\mathbf1=0\) and, for every even vector \(v\),
\[
        M^{\mathsf T}Mv=MM^{\mathsf T}v=v+v_1\mathbf1.          \tag{6}
\]

An affine dependence would give a nonempty even subset of the heads
whose reassigned masks sum to zero. Let \(z\) be the indicator of their
marked columns. It is nonempty, even, and a proper subset of all columns.
Writing each reassigned mask as its singleton plus the binary original
and reassigned native rows, with a possible constant for its sign, gives
\[
                   z=M^{\mathsf T}\alpha+\epsilon\mathbf1.
\]
The vector \(\alpha\) is even and has weight at most \(2t\), since each
selected head contributes two row labels, counted modulo two. It follows
from (6) that \(Mz=\alpha+\alpha_1\mathbf1\). One of the two binary
values therefore occurs at most \(2t\) times in \(Mz\). Both values must
occur: if \(Mz\) were constant its zero first entry would make it zero,
and (6) would make \(z\) constant.

In fact each value occurs at least \(s^2\) times. All marked columns
use the same outer design column. For any \(\nu\) its coefficient
matrix \(X_\nu\) has exactly \(s^2\) nonzeros in that column, since
\(X_\nu^{\mathsf T}X_\nu=s^2I\). For a fixed inner row, those \(s^2\)
outer labels give the same projective pattern on the markers. Every
observed projective pattern has at least that multiplicity. Because \(z\)
is even, the corresponding bit of \(Mz\) depends only on the projective
pattern. Normalizing columns adds the same bit to every such evaluation.
But \(s^2=a/(4h)\gg 2t\), by the source bounds. This contradiction proves
affine independence for all the reassigned masks.

At \(8\mid n\) the same conclusion follows from the tensor factors. An
affine dependence would again express a nonempty even set \(z\) of
marked coordinates as the sum of binary source rows and a constant.
Normalize the factors separately. In an ordinary tensor product of
sign matrices each such binary sum, as a function of the two column
labels \(v,y\), has the form \(F(v)+G(y)\) over \(\mathbb F_2\).

If \(1<g\le n^{1/10}\), the smaller source is \(H_g\otimes A_0\), and
all markers have one common first label \(v_0\) and use a proper subset
of the second labels. Vanishing on any other \(v\)-slice would force
\(G\) to be constant, making the support on the \(v_0\)-slice either
empty or the full slice. Neither possibility gives \(z\).

If \(g>n^{1/10}\), use \(A=W_T\otimes H_{a/T}\). All the markers now
lie on one second-factor slice \(y=y_0\). Vanishing at another \(y\)
forces \(F\) to be constant. The only possible nonempty support is
the entire \(y_0\)-slice. This would make \(G\), up to a constant,
the indicator of one second-factor column. But \(G\) is a binary sum
of rows of the normalized \(H_{a/T}\). Its order is divisible by
four since \(Q\mid a/T\). All its binary rows have even weight, as
does the constant vector, ruling out a singleton. This covers all
the source orders in the theorem.

## A choice of head at each pivot

The same matching can offer a choice at each step. Divide the \(T\)
markers into pairs and assign one pair to each of \(T/2\) pivots. In
(4) reverse both markers of that pivot when \(n\equiv4\bmod8\).
Each pivot may use either of them. The formulas just proved still
apply because different pivots have disjoint marker pairs. When
\(8\mid n\), reserve the supporting fibers in (5) in advance, then
choose their halves for the later pivot using the two actual marker
choices. Both copies can realize \(0,\pm2\) with the same sizes.
Earlier words are unchanged. Every sequence of choices is therefore
feasible, with affine rank \(T/2-1\) for the heads it selects.

The construction preserves all \(a\) native rows in one join. It gives
\(a+t<n/2\) for the split above. Whether these rows extend to a full
Hadamard matrix, or yield the mixed row/column pair-failure probability
below \(1/(n-1)\), remains open. [Full-square stopping criterion](gram_pair_threshold.md)

## Choosing the new rows during a continuous diffusion

Use the two-marker version with \(t=T/2\) pivots. At every sufficiently
large admissible order a controlled diffusion can install all \(a+t\)
rows while keeping \(q\asymp\sqrt d\) complete sign columns fixed.
The Brownian motion can select the heads and suffixes as the process
runs. Every realization installs the stated number of rows. Both
\(XX^{\mathsf T}\) and \(X^{\mathsf T}X\) increase in positive
semidefinite order along the path. Here \(X\) is the normalized
fractional square with entries in \([-1,1]\) and norm at most \(\sqrt n\).

Reserve the \(T\) smaller-panel markers and every larger-panel slice
used for markers or corrections in (5). Also reserve one fresh slice for
the fewer than \(L/4\) whole \(K\)-fibers that fix the size modulo \(L\).
This excludes \(O((T^2+T)LK)=o(\sqrt d)\) column labels. On the other
larger-panel slices there are \(F\asymp n/L\) whole \(L\)-fibers.
Each pivot may use any \(u\) of these to fill out its suffix flip set,
where \(uL=(1-o(1))d/2\). Begin with the same \(u\) fibers at every
pivot. Changing this choice separately at each pivot preserves every
inner product calculated above. On these fibers the marker and pair
corrections vanish, and the extra term for pivots \(i,l\) is minus
twice the sum of \(B_i B_l\) on the symmetric difference of their
selections. This sum vanishes on each whole fiber.

Choose a first column in the smaller panel outside its markers.
Normalize the reference frame on this column and a native first row.
All variants use the same normalization. Apply the simultaneous column
selection to the reference frame of \(a+t\) rows, with the native rows
first and \(n-2(a+t)=d-2t\asymp d\). Discard the reserved labels from
the selected columns. The bounds used in the selection hold on every
subset containing the first column, so \(q\asymp\sqrt d\) labels remain
and their complete sign columns can be installed before the rows.
Fix the reference membership of the at most \(q\) variable fibers
meeting these columns. The free choice is now a uniform-size subset
of \(F'=F-O(q)\) fibers, of size \(u'=u-O(q)\). Since
\(qL=o(d)\), we still have \(u'L=(1-o(1))d/2\) and
\(F'/u'\asymp n/d\). At each pivot and either head there are at least
\(\exp(c_2(d/L)\log(n/d))\) suffix choices with the prescribed column
entries, for an absolute \(c_2>0\). The choices made at earlier pivots
only affect the private corrections. [Column selection and updates](diffusion_from_extendible_join.md#keeping-complete-columns-fixed)

Install the new rows in groups of two or three. At the start of a group,
select its marker and fiber choices and compute (5) in pivot order.
The chosen rows have the same entries on the fixed columns as the
reference rows. The one-row update costs \(O(q/n)\) in each remaining
free cell. Since \(tq=o(d)\), the initial slack, at least
\((d-2t)/(2n)\), suffices through the last group. For each group let
\(\Delta\) be the difference between its two endpoint squares. The
path \(X(r)=X(0)+r O_{\theta_r}\Delta\), \(0\le r\le1\), uses a
planar rotation on two dimensions of the new left range. Take
\(\theta_r=\epsilon(1-r)\tanh W_r\) with a fresh standard Brownian
motion \(W\) and \(0<\epsilon\le(d-2t)/(8n\sqrt n)\). The rotation
preserves both Gram increments, which grow as \(r^2\), and its
entrywise size fits within the slack of the straight path. This
is the controlled diffusion of the prefix construction. If \(R\) squared
singular values are already \(n\) and the group installs \(h\) rows,
the other squared singular values along the segment are \(nr^2\)
with multiplicity \(h\) and zero with multiplicity \(n-R-h\). Thus on
every path
\[
   \|nI-X(r)^{\mathsf T}X(r)\|_F^2
     =n^2\bigl(n-R-h+h(1-r^2)^2\bigr).
\]
The energy falls by \(hn^2\) over the group, even though the entries
inside the group fluctuate. [Interpolation inside the sign cube](prefix_gram_diffusion.md#keeping-the-same-columns-through-successive-row-contacts)

The randomness need not be chosen before the diffusion starts. For
the next group use \(\Phi(W_1)\) from the preceding group, where
\(\Phi\) is the standard normal distribution function. The final
native group supplies the first draw. Each draw is conditionally
uniform given the past at the start of its Brownian segment, and its
angle returns to zero at the end. Partition \([0,1]\) into equal
intervals indexed by the product of the finite choices in the next
group. This realizes independent fair marker choices and independent
uniform \(u'\)-subsets of the \(F'\) fibers at all pivots. The
interpolation is continuous at every change of group.

Under this law the suffix flip sets \(M_i\) spread out in a sense that
is uniform in the comparison set. With probability tending to one,
\[
       \min_{S\subseteq [b]} \frac1t\sum_{i=1}^t
                    |M_i\mathbin{\triangle}S|
                      =(1+o(1))\,d/2 .
\]
In fact the number of pivots using any given free fiber has law
\({\rm Bin}(t,u'/F')\). The probability that some fiber occurs at
least \(t/2\) times is at most \(F'2^t(u'/F')^{t/2}=o(1)\), since
\(t\) grows as a positive power and \(u'/F'=O(1/\log n)\). On the
complement of this event, omitting every free cell minimizes the
total number of disagreements on those cells. Their contribution
alone is \(tu'L\). The empty set gives the matching upper bound
\(t(d/2+1)\) on all cells. This quantifies the diversity of the
rows reached by the diffusion. The shared zero sums on whole fibers
still limit this construction to fewer than \(d/2\) extra rows.
[Bound for a common vanishing set](diffusion_from_extendible_join.md#how-far-the-suffix-masks-must-move-to-reach-half-the-order)

### Why the Brownian rotation uses two rows

There is a general restriction on any Itô matrix diffusion whose two
Grams increase in positive semidefinite order. Let \(V\) be the matrix
coefficient of one independent Brownian driver at \(X\). For almost
every time on almost every path,
\[
       X^{\mathsf T}V+V^{\mathsf T}X=0,\qquad
       XV^{\mathsf T}+VX^{\mathsf T}=0.
\]
Indeed, every quadratic form of either Gram is increasing, so its
continuous martingale part vanishes. Apply Itô's formula and polarize,
using the coordinate vectors and their pairwise sums. In singular
coordinates write \(X=U\Sigma Q^{\mathsf T}\), \(Y=U^{\mathsf T}VQ\).
At indices \(i,j\) these identities give
\(\sigma_iY_{ij}+\sigma_jY_{ji}=0\) and
\(\sigma_jY_{ij}+\sigma_iY_{ji}=0\). Distinct singular values force
both entries to vanish. On a block of equal positive singular values
\(Y\) is skew-symmetric. The zero block also has zero noise almost
everywhere. To see this, fix a rational time \(s\) and let \(P_s\)
project onto \(\ker X_s\). The kernels are nested by monotonicity of
\(X^{\mathsf T}X\), so \(X_tP_s=0\) until the rank first increases,
including that stopping time by continuity. The stopped process has
zero quadratic variation, forcing \(V_tP_s=0\) almost everywhere on
that interval. Rational starting times cover all but the finitely
many rank changes and the initial time. Thus Brownian variation can
occur only within a repeated positive singular value. During the
interpolation above, the new singular value \(r\sqrt n\) occurs two
or three times. The skew
rotation in its block supplies real Brownian variation while the
increase of its squared value is deterministic. This restriction uses
monotonicity of both full Grams, a stronger hypothesis than decreasing
scalar energy.

## Polynomially many changes to each head

The same orders and marked columns give a second choice of join. Put
\(s_0=\lfloor r/2\rfloor\), \(t=2^{s_0}\), and \(T=2^r\) as above.
This join admits \(t\) successive sign rows whose heads each have
Hamming distance **exactly \(1+T/4\)** from the nearest signed native
row. At each pivot there are \(\exp(\Omega(\sqrt T))\) distinct head
choices, regardless of the choices at earlier pivots. Every sequence
preserves affine mask rank \(t-1\) under arbitrary independent
reassignments of the signed native reference rows. In particular,
with \(\delta=c\log(2)/300\) and \(n\) sufficiently large, there are
at least \(n^\delta\) new rows and the nearest signed native row is
at least \(n^{2\delta}\) coordinates away from each head.

Index the \(T\) pairs of marked columns in the two panels by
\(v=(e,u,z)\in\mathbb F_2\times\mathbb F_2^{s_0}
\times\mathbb F_2^{r-1-s_0}\). Select \(t\) pivots with projective
marker patterns \(f(v)(-1)^{w_i\cdot v}\) in one coset, with all
\(u\)-parts of the characters \(w_i\) distinct. The Walsh source
supplies every character. For the Spence source fix the outer and
starter labels, take no exceptional positions, and fix \(x_1\).
All positions \(2,\ldots,k\) are then free. Each \(\beta_j\) takes
both values, since its sign has mean \(-1/(p-2)\), and their choices
are independent. The last \(k-1\) rows of \(G\) span
\(\mathbb F_2^r\), since otherwise some nonzero codeword would
have weight at most one. Thus every character in this coset occurs.

Give each pivot two private active markers, all distinct, chosen from
the \(e=0\) half. There are enough since \(2t\le T/2\). Use the
two-marker matching above on these pairs. At every passive marker
(\(e=1\)) require the positive sign in (4) for **all** retained rows,
keep the entire marker slice outside \(S\) in both congruence classes,
and keep all pair corrections away from it. This costs at most the
same \(TLK\) entries already reserved for marker slices. In the
\(4\bmod8\) construction include the required whole fibers of the
active markers in \(S\). The size still needed is divisible by four,
so the same whole-fiber fill works. Before further flips, both entries
of every added word at a passive marker pair equal the corresponding
entry of its native smaller pivot. On the native join the two entries
at each such pair are opposite.

There are \(m_0=2^{r-1-s_0}\) passive fibers of marked columns, each
consisting of all \((1,u,z)\) for a fixed \(z\). For pivot \(i\)
choose any \(m_0/2\) of these fibers and reverse its sign at the
corresponding marked columns **in both panels**. The two changes cancel
pointwise in the inner product with every native word. In the inner
product of new words \(i,l\), each fiber at which just one reverses
adds
\[
             -4\sum_{u\in\mathbb F_2^{s_0}}
                         A_i(c_{1,u,z})A_l(c_{1,u,z})=0 .
\]
The common factor \(f\) squares to one, and the product of the two
characters is nonconstant in \(u\). Different fibers may therefore
be chosen independently across pivots. Each choice reverses
\(2^{s_0}m_0/2=T/4\) passive head entries, in addition to the
chosen active singleton. Its distance to a different signed native
row is at least \(a/2-(1+T/4)>1+T/4\), and to the negative of its
pivot it is \(a-(1+T/4)\). There are
\(\binom{m_0}{m_0/2}\ge 2^{m_0}/(m_0+1)\) passive choices, with
\(m_0\asymp\sqrt T\).

For affine independence, sum the original masks over any nonempty
even set of selected heads. The result is supported on marked
coordinates and contains each selected private active singleton.
It is nonempty, proper, and even, since every mask has the same
weight. These are exactly the conditions on the sum used in the
[reference-pivot proof](#changing-the-reference-pivots). Its parity
and multiplicity argument at \(n\equiv4\bmod8\), and its tensor
argument at \(8\mid n\), apply to every choice here.

The [continuous diffusion](#choosing-the-new-rows-during-a-continuous-diffusion)
can install these rows while keeping \(q\asymp\sqrt d\) complete
columns. Apply the column selection to a reference frame of this
second join. Its fixed columns avoid the reserved marker coordinates
and slices, and its normalization uses an unmarked first column.
Thus every passive choice keeps the prescribed column traces. The
number of pivots has decreased, so the earlier slack and Gram bounds
still apply. Include each finite half-subset choice in the Brownian
draw for its group. Under independent uniform choices, if \(F_i\)
denotes the resulting head mask relative to the original pivot, then
with probability tending to one
\[
       \min_{U\subseteq[a]}\frac1t\sum_{i=1}^t
                     |F_i\triangle U|=(1+o(1))T/4 .
\]
Indeed, for each passive fiber the number of pivots choosing it has
law \({\rm Bin}(t,1/2)\). A Chernoff bound and a union bound over
the \(m_0=O(t)\) fibers put all these counts within
\(O(\sqrt{t\log t})\) of \(t/2\) with probability tending to one.
Even optimizing \(U\) at every coordinate separately, the \(T/2\)
passive coordinates therefore contribute at least
\((1-o(1))T/4\) per pivot. Taking \(U\) empty costs \(1+T/4\).
The row count remains below \(n/2\) at this split.
