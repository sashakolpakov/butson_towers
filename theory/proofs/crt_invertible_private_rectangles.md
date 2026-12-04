# An invertible sign square from rectangular blocks

For every sufficiently large \(n\) divisible by \(2^{28}\) there is a
nonsingular ordinary sign square with
\[
            p_r,\ p_c=O\!\left(
                 \frac{(\log n)^3(\log\log n)^7}{n}\right).       \tag{1}
\]
Each probability concerns uniform distinct labels. The two Gram
matrices can differ. In the [private-rectangle construction](crt_private_rectangles.md),
a rectangular block with unequal sides leaves unused directions.
Here the diagonal blocks act on those directions as well.

## Private matrices on the same labels

Let \(U,V\) be large multiples of four, with \(U/V\asymp1\), and
\(m=\min(U,V)\). We need a \(U\times V\) sign matrix \(B\) and
invertible sign squares \(P_1,P_2\) of orders \(U,V\), respectively.
They have the following two properties.

* The entries of \(2^8P_i^{-1}\) have odd denominators in lowest terms.
* In each of \(BB^{\mathsf T},B^{\mathsf T}B,P_iP_i^{\mathsf T},
  P_i^{\mathsf T}P_i,P_1B,P_1^{\mathsf T}B,BP_2,BP_2^{\mathsf T}\),
  the proportion of nonzero entries is at most \(C(1+\log m)^{10}/m\),
  counting independent positions including the diagonal.

Use the groups of the rectangular lemma at scale \(m\). Their odd
sizes \(d_j\) have product \(\Pi\asymp m/R'\) and sum \(O(R')\),
where \(R'=(\log m)^5/\log\log m\). For each \(w=U,V\), choose
\(d_j<c_j\le2d_j\) with \(c_j\Pi/d_j\equiv w/4\bmod d_j\), and
give the unspent height to a full type of size \(4\Pi\) omitting
nothing. All multiplicities exceed 24 for large \(m\); the smallest
factor is \(3^4\), and the full type has \(w-o(w)\) labels. The mean
omitted size on either axis is bounded by \(1+8\Pi\sum_jd_j/w=O(1)\).
Use the same labels on the corresponding axes of \(B,P_1,P_2\).
In each spatial block use the symmetric Hadamard kernel on the
common group, with signs depending only on the two copy indices.
Each product above sums over identical label systems on its inner
index. The marginal identity forces the two outside positions to
agree on the Klein coordinate and all odd coordinates retained by
all three types. The union over summation types and independent
averaging over outside labels give at most
\((1+\sum_jd_j)O(1)/(4\Pi)\), proving the probability bound.
[Spatial kernels and the marginal identity](crt_pair_probability.md)

For \(B\) take positive copy signs. In \(P_i\) do the same between
different types. Within a type of multiplicity \(a\) use the
[copy matrix \(A_a=J-2C\)](crt_nested_pair_bound.md#choosing-invertible-blocks-with-an-exact-pair-count).
That construction gives integral unimodular \(C\) with
\(\mathbf1^{\mathsf T}C^{-1}\mathbf1=0\). Consequently
\[
 A_a^{-1}=-\tfrac12 C^{-1}
           -\tfrac14 C^{-1}\mathbf1\mathbf1^{\mathsf T}C^{-1},
 \qquad \mathbf1^{\mathsf T}A_a^{-1}\mathbf1=0 .
\]
Write \(P_i=D+E\) with \(D\) its diagonal of type blocks. Each is
\(A_a\otimes H\) with \(H\) Hadamard of order four times an odd
integer; hence \(2^4D^{-1}\) has odd denominators. Every summand
in \(ED^{-1}E\) contains the zero copy contraction above. Thus
\(P_i^{-1}=D^{-1}-D^{-1}ED^{-1}\), proving the denominator bound.
The same square construction works when no rectangle is required.

## Fitting the order

Put \(N=n/4,\ x=\log N,\ y=\log x,\ k_0=x/y\). Choose the
pairwise coprime odd fourth powers \(d_1,\ldots,d_k\) as in the
private-rectangle construction, with product target
\(N/(C_0 k_0^4)\) for a sufficiently large absolute constant \(C_0\).
Their product \(L\) satisfies \(C_0 k_0^4\le N/L<5^4C_0 k_0^4\),
\(k\sim x/(4y)\), and \(\max_i d_i=O(x^4)\).

Take the least dyadic \(t_A\ge k+1\) and the least
\(t_B=2^{10}(3^{2j+1}+1)\ge k+1,\ j\ge0\). Both are Hadamard
orders by Walsh, Paley and tensor product; \(t_A,t_B\asymp k\).
For all large \(k\) their gcd is \(2^{12}\), because
\(3^{2j+1}+1\equiv4\bmod8\). Assign each \(t_i\) one of the two
values, with \(\asymp k\) assignments per value and
\(\gcd(t_i,d_i)=1\). Only \(O(\log k)\) of the coprime \(d_i\)
can share a prime with \(t_B\); assign \(t_A\) to these.
Set \(T_i=t_i^2,\ G_0=\gcd(t_A^2,t_B^2)=2^{24}\).

Choose \(k d_i\le c_i<(k+1)d_i\) with
\(4T_i c_i(L/d_i)\equiv N\bmod d_i\). The residual
\(\Delta=N/L-\sum_i4T_i c_i/d_i\) is an integer divisible by
\(4G_0\), since \(16G_0\mid n\) and \(L\) is odd. The subtracted
sum is \(O(k^4)\) with an absolute constant independent of \(C_0\)
for sufficiently large \(n\). Choose \(C_0\) so that
\(\Delta/(4G_0)>(t_A^2/G_0)(t_B^2/G_0)\). Also \(\Delta=O(k^4)\).
The coprime denominations \(t_A^2/G_0,t_B^2/G_0\) represent
\(\Delta/(4G_0)\) with nonnegative coefficients \(O(k^2)\): solve
for one coefficient in its least nonnegative residue class modulo
the other denomination, then subtract its contribution. Distribute
the indicated increments \(c_i\gets c_i+d_i\) evenly over their
respective classes. Thus \(b_i=4c_i\) gives
\[
         n=\sum_i t_i^2 b_i\,4L/d_i,\qquad
             4\mid b_i,\qquad b_i/d_i\asymp k                 \tag{2}
\]
uniformly in \(i\).

## Entries and invertibility

Let \(G_i\) be the spatial group omitting coordinate \(i\), and
\(G_{ij}\) the group omitting both \(i,j\). Both retain the Klein
coordinate. Their symmetric Hadamard kernels are \(H_i,H_{ij}=H_{ji}\).
For \(i\ne j\) the private sizes are \(U=b_i d_j,\ V=b_j d_i\).
By (2) their ratio stays bounded above and away from zero, their
minimum tends uniformly to infinity, and their maximum is \(O(kx^8)\).
For each unordered pair take the aligned matrices above, denoted
by \(B_{ij}=B_{ji}^{\mathsf T},P_{ij},P_{ji}\).

A label at \(i\) consists of \(a,b\in\mathbb Z/t_i\) and a position
\(\xi\) among the remaining \(b_i|G_i|\) labels. Choose a Hadamard
matrix \(K_i\) of order \(t_i\), with cyclic indices. At tag
\((a,b)\) define \(w_{ir}(a,b)=K_i(r-a,b)\) for each index \(r\).
The words are orthogonal, all of norm \(t_i\). Assign distinct
indices \(r(i,j)\) to the other types \(j\) and denote their words
by \(w_{ij}\) when referring to that assignment. For \(i\ne j\) use
\[
             w_{ij}w_{ji}^{\mathsf T}\otimes H_{ij}\otimes B_{ij},
\]
ordering each position by its common and private coordinates.
For the \(i,i\) block the entry at \(((a,b),\xi),((c,d),\eta)\)
is
\[
                     K_i(a,d)K_i(c,b)V_{i,a+c}(\xi,\eta).
\]
Take \(V_{i,r(i,j)}=H_{ij}\otimes P_{ij}\), in the same coordinate
order. For each unused \(r\) take \(V_{ir}=H_i\otimes P_i\)
with an invertible local square of order \(b_i\). All entries are
signs and all \(V_{ir}\) are invertible.

For fixed \(i,r\), the vectors \(e_c\otimes K_i(r-c,\cdot)\)
span a tag subspace. These spaces are mutually orthogonal as
\(r\) varies and exhaust the tag coordinates. On the vector at
\(c\) tensored with \(z\), the diagonal block gives the vector at
\(r-c\) in the same space tensored with \(t_iV_{ir}z\): summing
over \(d\) forces \(a=r-c\). The tag permutation preserves the
equal-sum line \(w_{ir}\) and its orthogonal complement. The block
is invertible on that complement, where all off-diagonal blocks
vanish. Unassigned tag spaces are entirely invertible as well.

For each pair \(i\ne j\), its two assigned word lines interact only
with one another. With unit tag words, their block is, up to order
of coordinates, the tensor product of \(H_{ij}\) with
\[
 \begin{pmatrix}
       t_iP_{ij}&t_it_j B_{ij}\\
       t_it_j B_{ij}^{\mathsf T}&t_jP_{ji}
 \end{pmatrix}.
\]
Its Schur complement is invertible if
\(I-t_it_jP_{ij}^{-1}B_{ij}P_{ji}^{-1}B_{ij}^{\mathsf T}\)
is invertible. The product subtracted from \(I\) is zero modulo two
over the ring of rationals with odd denominator. Indeed the two
inverse matrices cost at most \(2^{16}\) in their denominator and
\(2^{24}\mid t_it_j\). The determinant reduces to one, proving
invertibility over the rationals. All tag spaces are accounted for.

## Counting the failed pairs

For two rows of the same type \(i\) through type \(j\ne i\), the
common-coordinate Hadamard factor forces agreement. At each common
position there are \(t_i^2 U\) candidate partners, and the private
Gram is \(B_{ij}B_{ij}^{\mathsf T}\). Averaging over the two
positions leaves \(O(t_i^2 y^{10})\) partners through \(j\).

Let \(D_i\) denote the physical \(i,i\) block. In \(D_iD_i^{\mathsf T}\)
the sum over \(d\) vanishes unless the two first tag indices agree.
For that common \(a\) the Gram is a signed sum over \(c\) of
\(t_iV_{i,a+c}V_{i,a+c}^{\mathsf T}\). Each summand forces
spatial agreement on its common group and tests the private Gram
of \(P_{ij}\) or \(P_i\). There are only \(t_i\) choices for the
partner's second tag index. Each of the \(t_i\) summands thus gives
\(O(t_i y^{10})\) partners on average. The transposed calculation
uses the same tag test and \(V_{ir}^{\mathsf T}V_{ir}\).

For different row types \(i,j\), all summation types other than
\(i,j\) cancel by their orthogonal tag words. Through \(i\) its
diagonal block acts on the indicated word as \(t_iV_{i,r(i,j)}\).
The analogous transposed action applies through \(j\). The common
factor in each product is the Gram of \(H_{ij}\); the private
products are \(P_{ij}B_{ij}\) and \(B_{ij}P_{ji}^{\mathsf T}\).
For columns the private products are \(P_{ij}^{\mathsf T}B_{ij}\)
and \(B_{ij}P_{ji}\). At a fixed common position there are
\(t_j^2 V\) potential partners of type \(j\). Since \(U/V\asymp1\),
the mixed private bounds leave \(O(t_j^2 y^{10})\) for each product,
including coincident private labels in the counts.

Summing over the \(k\) types gives \(O(k^3y^{10})=O(x^3y^7)\)
partners per row or column on average. Dividing by \(n-1\) proves (1).
