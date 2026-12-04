# A symmetric sign matrix with \(O(n^{4/3})\) nonorthogonal pairs

For every multiple of four \(n\), there is a symmetric dephased sign
matrix of order \(n\) with at most \(O(n^{4/3})\) nonorthogonal unordered
pairs of distinct rows. Its columns have the same inner products. Every
off-diagonal inner product is divisible by eight, so the matrix belongs
to the binary theta source. Thus the proportion of pairs with nonzero
ordinary inner product is \(O(n^{-2/3})\). In the same matrix the largest
absolute off-diagonal inner product can be kept below
\(O_\epsilon(n^{2/3+\epsilon})\) for every fixed \(\epsilon>0\).
Full orthogonality at every sufficiently large admissible order remains open.
[Source when \(n=4\bmod 8\)](normalized_theta_kernels.md) ·
[Source when \(8\mid n\)](theta_even_source.md)

## A rectangular sign matrix with a prescribed involution

Let \(d\equiv4\pmod8\) be sufficiently large, and let \(k\le d/8\)
be even and at least four. Let \(U\) be a permutation matrix on \(k\)
labels with two fixed points and \((k-2)/2\) two-cycles. There is a
sign matrix \(R\) of size \(k\times d\) and an involutive coordinate
permutation \(V\) with
\[
              RR^{\mathsf T}=dI_k,\qquad R\mathbf1=0,\qquad UR=RV.
\]

Choose a prime \(d/6<p\le d/5\) in the class \(d/2-1\pmod Q\), where
\(Q=2^{\lceil C\log d/\log\log d\rceil}\) and \(C\) is a sufficiently
large absolute constant. This class is odd. Corollary 1.5 of Chen,
Gupta and Li applies because \(Q=d^{o(1)}\) and the interval length
divided by \(\phi(Q)\) is \(d^{1-o(1)}\). The contribution of higher
prime powers is \(O(\sqrt d\log^2d)\). Write \(a=2(p+1)\), \(b=d-a\).
Then \(p\equiv1\pmod4\), \(2Q\mid b\), and \(b/4\) is a Hadamard
order by the dyadic sufficient theorem. Both summands have size
comparable to \(d\), with \(a-4\ge k\), \(b/4\ge k/2\).
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1) ·
[Dyadic sufficient theorem](symmetric_hadamard_orders.md)

Use the symmetric Paley conference matrix \(C_p\) on indices
\(\{\infty\}\cup\mathbb F_p\). Its border entries are one, its diagonal
entries are zero, and its field entries off the diagonal are
\(\chi(x-y)\), where \(\chi\) is the quadratic character. Negation of
the field labels, fixing \(\infty\), preserves \(C_p\) since
\(\chi(-1)=1\). Its action on both copies in the Paley matrix
\[
       H_a=\begin{pmatrix}C_p+I&C_p-I\\ C_p-I&-C_p-I\end{pmatrix}
\]
preserves \(H_a\) and has four fixed labels. Here \(C_p^2=pI\), hence
\(H_a^2=aI\). Dephase \(H_a\) at the infinity label of the first copy.
The fixed row and column make dephasing commute with the involution.
Each of its \((a-4)/2\) pairs consists of balanced rows, interchanged
by applying the same coordinate permutation to the columns. Three
of the four fixed rows are balanced as well.
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

For the order \(b\), tensor the Walsh matrix of order four with any
dephased \(H_{b/4}\). Interchanging the two bit coordinates in the
Walsh factor on both axes preserves this tensor, even when the second
factor is asymmetric. It produces \(b/4\) pairs of balanced rows.
There are also \(b/2-1\) balanced fixed rows. In each array select
two balanced fixed rows and \((k-2)/2\) full pairs, ordering them
to match the fixed labels and pairs of \(U\). Joining the two lists
horizontally gives \(R\). Their Grams add and their column involutions
give \(V\) by disjoint union.

## The square matrix

First take large \(n\equiv4\pmod8\). Choose a prime
\(q\equiv7\pmod8\) with \(n^{2/3}\le q\le2n^{2/3}\), which exists
by the prime number theorem in a fixed arithmetic progression.
Put \(k=q+1\) and \(s=8\lfloor(n-8k)/(8k)\rfloor\).
Then \(8k\le d=n-sk<16k\) and \(s\asymp n^{1/3}\). Take a balanced
sign vector \(v\) of length \(s\) and let \(A=vv^{\mathsf T}\).
Thus \(A\mathbf1=0\) and every diagonal entry of \(A\) is positive.

Write \(T=I+C_q\) for the skew Paley Hadamard matrix indexed by
\(\{\infty\}\cup\mathbb F_q\). The field part of \(C_q\) is
\(\chi(x-y)\), where \(\chi(0)=0\). Its infinity row is positive
off the diagonal, its infinity column is negative there, and its
diagonal is zero. Thus \(TT^{\mathsf T}=kI\) and \(T+T^{\mathsf T}=2I\).
Field negation induces an involution \(U\) with fixed labels
\(\infty,0\). It reverses the signs of the field part of \(C_q\)
since \(\chi(-1)=-1\). If \(E\) has entry \(-1\) at infinity
and \(+1\) on each field label on its diagonal, \(S=EU\) satisfies
\(STS=T^{\mathsf T}\). The sign at infinity accounts for the border.
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

The extra sign can be implemented by a permutation on the \(sk\)
main indices. Pair the \(+\) entries of \(v\) arbitrarily with its
\(-\) entries and write \(\sigma\) for the resulting outer involution.
Let \(L\) permute \((i,\infty)\) to \((\sigma i,\infty)\), and
\((i,x)\) to \((i,-x)\) at field labels. For each \((i,x)\), the
outer sign after applying \(L\) is \(E_{xx}v_i\). Hence
\[
        L(A\otimes T)L=A\otimes T^{\mathsf T},\qquad
        L(\mathbf1_s\otimes R)=\mathbf1_s\otimes UR.
\]
The second identity uses that the rectangular block has identical
outer rows. With \(B=\mathbf1_s\otimes R\), form
\[
  X=\begin{pmatrix}A\otimes T-2I&B\\B^{\mathsf T}&2I_d-J_d\end{pmatrix},
  \qquad Y=X\operatorname{diag}(L,V).
\]
Subtracting two from the positive diagonal leaves sign entries
throughout \(X\). Since \(L=L^{\mathsf T}=L^{-1}\), the first displayed
identity makes the top left block of \(Y\) symmetric. The bottom
right block is symmetric since \(V\) commutes with \(J_d\).
The two rectangular blocks are transposes by the second identity
and \(UR=RV\).

Right multiplication by a permutation preserves the row Gram. In
\(XX^{\mathsf T}\), both cross blocks vanish since \(A\mathbf1=0\),
\(R\mathbf1=0\) and the terms \(-2B\) and \(2B\) cancel. The two
diagonal blocks are
\[
 (kA^2-4A+4I_s+dJ_s)\otimes I_k,
 \qquad sR^{\mathsf T}R+(d-4)J_d+4I_d.
\]
Their diagonals are \(n\), and every off-diagonal entry is divisible
by eight since \(8\mid k,s\) and \(d\equiv4\pmod8\).
Only pairs with the same internal index in the main part, and pairs
within the last \(d\) labels, can fail orthogonality. Together these
number at most
\[
             k\binom{s}{2}+\binom{d}{2}=O(n^{4/3}).
\]
Finally, dephasing \(Y\) at a common row and column index preserves
symmetry and the positions of Gram zeros. Explicitly at index \(i\),
replace \(Y_{uv}\) by \(Y_{ii}Y_{iu}Y_{iv}Y_{uv}\).

For arbitrary \(n=2^e n_0\), \(n_0\equiv4\pmod8\), take the tensor
with the symmetric Sylvester array of order \(2^e\). Each defective
pair at order \(n_0\) produces exactly \(2^e\) defective pairs.
The finitely many small \(n_0\) allow a larger absolute constant. Here
one may start from the symmetrically dephased \(2I_{n_0}-J_{n_0}\),
whose off-diagonal Gram entries before dephasing are \(n_0-4\).
Thus the count is \(O(2^e n_0^{4/3})=O(n^{4/3})\) uniformly.

The formula also shows which changes a completion would require.
For \(i\ne j\) the main Gram entry at the same internal index is
congruent to \(n-4A_{ij}\pmod k\). When \(n\not\equiv\pm4\pmod k\),
all \(k\binom{s}{2}\) such pairs fail for any choice of \(v\), regardless
of the chosen bottom right block. A completion must then change at
least one other block. With the displayed rank-one choice, any two
distinct outer labels of the same sign and the same internal index
give inner product \(n-4\) before dephasing. Thus a small number of
defective pairs coexists with nearly parallel rows.

## Controlling every nonzero inner product in the same symmetric matrix

We now impose the same pair bound and the additional bound
\(n^{2/3+o(1)}\) on the largest absolute off-diagonal inner product.
First take \(n\equiv4\pmod8\). Choose \(q,k\) as above and take
\(s=32\lfloor(n-8k)/(32k)\rfloor\), so \(8k\le d=n-sk<40k\).

For the rectangular matrix \(R\) we can impose the further condition
\(\max_{j\ne l}|(R^{\mathsf T}R)_{jl}|=O(\sqrt{k\log d})\).
To do so, express \(d\) as the sum of three orders \(2(p_i+1)\)
with \(p_i\equiv1\pmod4\), each between \(N/4\) and \(5N/12\),
where \(N=d/2-3\) and the interval refers to the primes.
Indeed the three affine forms \(4x+1,4y+1,N-2-4x-4y\) have
complexity one. Restrict to the convex polygon where all three
values lie in that interval. Its area is comparable to \(N^2\).
The local factor at 2 is eight. At an odd prime \(\ell\), the first
two residues range independently. Counting the pairs for which all
three residues are nonzero gives \(1-(\ell-1)^{-2}\) if \(\ell\mid N\)
and \(1+(\ell-1)^{-3}\) otherwise, after normalizing the density.
Their product is bounded below by a positive absolute constant.
The linear coefficients are fixed, and the constant terms divided by
\(N\) are bounded. Green and Tao's uniform asymptotic applies. The
contribution from triples with a higher prime power is
\(O(N^{3/2}\log^4N)\) in the von Mangoldt weighted sum, so genuine
prime triples occur for every sufficiently large \(N\) here.
All three orders exceed \(k+4\). [Green and Tao, Corollary 1.7](https://arxiv.org/pdf/math/0606088#page=10)

Use the Paley II array with its four fixed labels at each summand.
Choose two balanced fixed rows. Choose the other \((k-2)/2\)
row pairs by uniform sampling without replacement, independently
in each summand. Multiply each selected pair by its own independent
random sign in each summand, applying the same sign to both members.
The resulting joined matrix retains \(RR^{\mathsf T}=dI\),
\(UR=RV\), and \(R\mathbf1=0\). For two distinct columns in the
same summand the full sum over the population of pairs has absolute
value at most four, by orthogonality of the full columns and the
four omitted fixed rows. Each pair contributes at most two.
The sample sum has mean of absolute value at most four and tails
bounded by \(2\exp(-c t^2/k)\) at distance \(t\) from its mean.
For columns in different summands, conditioning on the chosen rows
leaves independent pair signs and the same tail bound. The two
chosen fixed rows contribute at most two in both cases. A union
bound over the column pairs gives the asserted maximum.
[Hoeffding, §6](https://doi.org/10.1080/01621459.1963.10500830)

Choose a symmetric sign matrix \(C\) of order \(s/4\) with positive
diagonal, zero row sums and off-diagonal row correlations bounded
by \(s^{o(1)}\). The near-Hadamard crop with exact degree correction
provides such \(C\) since \(8\mid s/4\). Let \(H_4=J_4-2P\) for a
permutation \(P\) that interchanges two disjoint pairs, and put
\(A=C\otimes H_4\). It is symmetric, has positive diagonal and zero
row sums, and \(A^2=4C^2\otimes I_4\). The restriction of any row
of \(A\) to any one group of four consecutive columns has an odd
number of negative entries and sum \(2\) or \(-2\).
[Symmetric degree correction](modular_transversal.md#exact-margins-with-few-symmetric-edits)

Use the signed reversal \(S=EU\) of \(T\) directly. With
\(W=\mathbf1_s\otimes RV\) form the symmetric array
\[
  Y_0=\begin{pmatrix}
  A\otimes TS-2I_s\otimes S&W\\ W^{\mathsf T}&(2I_d-J_d)V
  \end{pmatrix}.
\]
The two diagonal Gram blocks are the same as those displayed for
\(X\) above. For the lower block use
\(V R^{\mathsf T}R V=R^{\mathsf T}R\). The cross-block correlations
vanish except for the \(s\) rows with field label \(\infty\). At each
such row the cross block is \(4R_{\infty,*}\), since \(S RV=ER\).
Denote this set of \(s\) indices by \(M\). The principal square on
\(M\) is \(P_0=-A+2I_s\).

Partition the outer labels into their groups of four and match the
groups in pairs. On \(M\times M\) flip the signs between the two
groups in each matched pair. These four flips per row replace \(P_0\)
by \(P_0+2F\), where \(F\) equals \(A\) on the matched pairs of
groups and is zero elsewhere. The sums of the rows of \(F\) are
\(\pm2\). Thus all \(M\)-to-tail Gram entries change by \(\pm4\)
and become divisible by eight. For any non-infinity main label, its
row restricted to \(M\) is a row of \(A\) up to sign. Each entry of
\(FA\) is the dot product of two length-four restrictions of rows of
\(A\). Their numbers of negative signs are odd, so their distance is
even and their dot product is divisible by four. This verifies the
main Gram entries with one label in \(M\). Within \(M\) the Gram
changes by \(2(P_0F+FP_0)+4F^2\), divisible by eight because \(FA\)
and \(AF\) vanish modulo four and \((F^2)_{ij}\) is even. Indeed
the supports of any two rows of \(F\) are identical or disjoint
and have size four. These checks prove membership in the binary
theta source after symmetric dephasing.

Only pairs meeting \(M\) can change. There are at most \(sn=O(n^{4/3})\)
of these, and the change in any one inner product has absolute value
at most 16, since each affected row changes in four positions.
The main Gram peak before the flips is \(O(ks^{o(1)}+d)\), and the
tail peak is \(O(s\sqrt{k\log d}+d)\). The four-sign correction
therefore proves both asserted bounds on the same square.

At \(8\mid n\) take dyadic \(k\asymp n^{2/3}\), \(8\mid s\) and
\(8k\le d=n-sk<16k\). Use the symmetric, balanced low-correlation
array of order \(s\) directly for \(A\), and take the symmetric
Sylvester matrix \(H_k\). Choose \(R\) with balanced orthogonal
rows and low column correlations by sampling individual rows from
the two Hadamard summands at width \(d\). Then
\[
 \begin{pmatrix}
 A\otimes H_k &\mathbf1_s\otimes R\\
 \mathbf1_s^{\mathsf T}\otimes R^{\mathsf T}&J_d
 \end{pmatrix}
\]
is symmetric. Its cross Gram vanishes, and the two remaining blocks
are \((kA^2+dJ_s)\otimes I_k\) and \(sR^{\mathsf T}R+dJ_d\).
All their off-diagonal entries are divisible by eight. They give
the same bounds for the count and the peak.
[Two-summand sampling proof](sparse_gram_blocks.md#controlling-the-size-of-the-individual-correlations)

## Exact checks

The finite replay uses skew Paley orders 8 and 24 for the main
factor. It checks the joined row Gram and its column involution,
forms the permuted square, and compares the entire integer Gram with
both displayed blocks.

| Order | Main and remaining indices | Nonorthogonal unordered pairs | All unordered pairs |
|---:|---:|---:|---:|
| 132 | 64 + 68 | 2,491 | 8,646 |
| 252 | 128 + 124 | 8,074 | 31,626 |
| 404 | 192 + 212 | 23,038 | 81,406 |

Run `python -m theory.code.theta_symmetric_sparse_block` from the repository
root to reproduce the counts. [Finite construction](../code/theta_symmetric_sparse_block.py)

The three-Paley construction checks the preliminary \(4R_{\infty,*}\)
on the entire cross block and the two final Gram congruences after the
four flips per infinity row. With primes \((17,29,37)\), \(k=s=24\)
and sampling seed zero, order 748 gives 28,770 nonorthogonal pairs
and peak 600. With \((29,41,53)\), \(k=24,s=32\) and the same seed,
order 1020 gives 57,482 and peak 760. The finite checks use symmetric
circulants for \(C\). The asymptotic proof uses the degree-corrected
crops described above.
