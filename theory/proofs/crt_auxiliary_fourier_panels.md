# Fewer shared partners on the auxiliary coordinates

Write \(x=\log(n/4),\ y=\log x\). At every sufficiently large multiple
of four \(n\) there is a symmetric sign square of rank \(n-o(n)\) whose
probability of a nonzero inner product for a uniform distinct pair on
either axis is
\[
            O\!\left(\frac{x^{5/2}y^{3/2}}{n\sqrt{\log y}}\right).
\]
The [earlier transfer](crt_pair_transfer.md) used all \(p^4\) positions
of an omitted auxiliary coordinate of characteristic \(p\) as possible
partners of an exceptional label. A different choice of the sign rows
reduces this count to \(4p^3\).

## Local signs and their Fourier support

Use the [compatible Hadamard kernels](crt_pair_probability.md#hadamard-matrices-with-compatible-coordinate-sums).
For an odd prime \(p\) let \(W=\mathbb F_p^4\), with native two-by-two
sign table \(A(x)\) and \(F_{rs}=(-1)^{rs}\), \(0\le r,s\le1\).
The unnormalized transform at zero is \(p^2F\). At each nonzero
frequency it is a signed matrix unit times \(2p^2\). For each table
position \(h=(r,s)\), Parseval applied to its sign function gives
exactly \((p^4-1)/4\) nonzero frequencies supported at that position.
Every nonzero scalar multiple of one such frequency has the same
transform: it is a Galois conjugate of a rational matrix. Choose a
nonzero linear form \(\xi_h\) on one such line for each \(h\).

Fix a dyadic \(T\ge p\). Choose \(p\) distinct columns of its Walsh
matrix, indexed by \(z\in\mathbb F_p\), and write \(\phi_v(z)\) for
their entries at row \(v\). A bank of \(D_p=T p^2\) local tables is
indexed by \(c=(v,a,b)\) with \(a,b\in\mathbb F_p\). Choose four
pairwise independent uniform shifts \(s_h(a,b)\) when \((a,b)\) is
uniform. For example, use \(a,b,a+b,a-b\), which work for every odd
\(p\). The new table is
\[
        A_c(z)_h= F_h\,\phi_v(\xi_h(z)+s_h(a,b)),\qquad z\in W .
                                                                    \tag{1}
\]
Each entry is a sign. Its Fourier transform satisfies
\(\widehat A_c(\chi)=\lambda_c(\chi)\widehat A(\chi)\) for some
scalar at every frequency. At zero all four entries have the common
mean of \(\phi_v\) times their signs in \(F\). Away from zero the
entry \(h\) is supported in the line spanned by \(\xi_h\); on that
line the native transform uses exactly the same matrix unit. This
identity includes translation of the local table by any element of
\(W\), which just multiplies the scalar by a character value.

Put \(f_i= (1,(-1)^i)^{\mathsf T}\) for \(i=0,1\). For all four
choices \(u,v'\in\{0,1\}\), define the real scalar
\[
           C_c(z)=\tfrac12 f_u^{\mathsf T} A_c(z) f_{v'} .
\]
For the uniform bank index \(c\) its second moment at two positions is
\[
 \mathbb E_c C_c(z)C_c(z')=
       \frac14\sum_h {\bf1}_{\xi_h(z-z')=0}.                       \tag{2}
\]
In the expansion the four coefficient signs are
\(\epsilon_h=(f_u)_r F_{rs}(f_{v'})_s\).
Walsh column orthogonality gives the displayed indicators for
the four same-entry products. For two different entries the shifts
are independent. The expected product of the two unsigned entries
is the mean square of the row average of \(\phi_v\), hence \(1/p\)
by Walsh column orthogonality. These terms cancel since
\((\sum_h\epsilon_h)^2=(f_u^{\mathsf T}F f_{v'})^2=4\).
The right side of (2) is independent of the chosen two bits.

For \(p\ge5\) one can use only \(Tp\) local tables. Take four
distinct slopes \(\alpha_h\in\mathbb F_p\) and set
\(s_h=\alpha_h a\), with \(a\) uniform. Averaging in the Walsh
row first, the cross term for distinct entries is the probability
that their two arguments coincide. Their difference is uniform
because the slopes differ, so this probability is again \(1/p\).
Using the larger bank at every prime gives the uniform multiplicity
rule below.

## How a complete bank enters the square

Let the full spatial group be the Klein group \(K=\mathbb F_2^2\)
times the product of the odd coordinate groups. The native sign
table on a product is \((\prod_i S_i)F\), with \(S_i=A_i F/2\) in
a fixed order. Each row of each \(S_i\) is one signed matrix unit
row. The same holds when (1) replaces a local table, so the new
product is still a sign table.

Consider a secondary type omitting a primary coordinate \(i\) and
an auxiliary coordinate \(j\) of characteristic \(p\).
Its labels translate the native factors on retained odd coordinates
and translate the Klein index. At \(i\) use the constant matrix
\(I_2\) in place of \(S_i\), as in the projected native rows.
At \(j\) use \(A_c F/2\) at the exceptional position (with its
original sign convention for differences), with no translation from
the secondary label. Use every \(c\) equally often. The other types
are the original complete copies which omit just one auxiliary
coordinate or none.

First compare two secondary rows on the whole exceptional group.
At every full Fourier frequency the new row has the native Hadamard
multiplier times its translation character times scalars depending
only on omitted odd coordinates. This follows by multiplying the
local transforms in order. At \(i\) the constant has transform zero
away from zero and a scalar multiple of the native transform there.
At \(j\) the same scalar proportionality holds by (1), also after
the Klein transform. The native Hadamard multiplier has constant
absolute value. Inverting the cross product thus forces equality of
the Klein positions and of every odd position retained by both rows.
The same calculation includes a native row of the exceptional corner.
Consequently the [earlier count of at most \(4L\) ordered spatial pairs per pair of copies](crt_pair_transfer.md#the-block-matrix-and-the-upper-bound)
still holds, where \(4L\) is the order of the full spatial group.

Now compare two exceptional columns on a whole bank of the type
\((i,j)\). Fourier transform only in the common group of regular
translations, namely \(K\) times all the retained odd coordinates.
For fixed values \(z,z'\) of the auxiliary position at \(j\), each
multiplier has the form \(c_0 C_c(z)\), with the same \(u,v'\) for
both columns at this common frequency. Here \(|c_0|\) is independent
of the frequency. Indeed the nontrivial transforms of the other
native \(S\) factors are signed \(p_i^{1/2} E_{ab}F\), where
\(p_i\) denotes that factor's size, and the trivial transforms are
\(p_i^{1/2}I_2\). On the left of the modified factor, contraction
with the Klein character gives a signed Walsh row times the product
of the square roots of the left factor sizes. On the right, applying
the factors to a coordinate vector gives a signed coordinate vector
times the corresponding product. These assertions follow from
\(f_l^{\mathsf T}E_{ab}F=\pm f_b^{\mathsf T}\) and
\(E_{ab}F e_l=\pm e_a\). The final Klein transform uses \(F^2=2I_2\).
Changing the retained position just translates the column function
on the common group. Its remaining local coefficient depends on
\(z\) as written (replacing both \(z,z'\) by their negatives makes
no change to (2)).

After summing over the bank, (2) makes the cross multiplier constant
over all common frequencies up to the two translation characters.
Inverting forces equality on the full common group. It also requires
\(\xi_h(z-z')=0\) for some \(h\), allowing at most \(4p^3\) target
auxiliary positions per starting position. The omitted primary
position remains unrestricted.

## Multiplicities at a prescribed order

Put \(N=n/4\). Take auxiliary prime bases \(r_j\le4y\), odd and
different from five, and let \(F_0=\prod_j r_j^2,\ F_1=F_0^2\).
Let \(s\) count them and choose one common dyadic \(T\) between
\(4y\) and \(8y\). Use the usual primary fourth powers \(p_i\)
of consecutive larger primes and the possible tuning power
\(5^{4b}\). With \(P=\prod_i p_i\) choose the product \(L=P F_1\)
just as in the [transfer proof](crt_pair_transfer.md#choosing-the-core-order),
this time with
\[
            R_*=x^{5/2}y^{3/2}/\sqrt{\log y},\qquad R=N/L\asymp R_* .
\]
The prime number theorem gives \(F_0=x^{8+o(1)}\), exceeding the
largest \(p_i=O(x^4)\). The number \(k\) of primary factors is
\(O(x/y)\), with \(\sum_i p_i=O(x^5/y)\).

Choose \(0\le e<16\) so that \(n_R=4(N-eL)\) is divisible by 64.
Use the [regular block with a reserved word](crt_pair_transfer.md#reserving-one-word-and-retaining-n-on-independent-rows)
at \(n_R\). It has rank \(n_R-o(n_R)\) and mean failed degree
\(O(x^2y^8)\). Its two tag lengths have size \(q\asymp x/y\).
For each tag length \(t\) separately, let \(4m\) be the number
of labels before repeating their \(t\) tag positions. Thus
\(m/L\asymp R/q\). We need the exact secondary width
\[
     m=b_0L+\sum_j b_j L/r_j^4+
                 \sum_{i,j} b_{ij} L/(p_i r_j^4),\qquad
                  T r_j^2\mid b_{ij}.                            \tag{3}
\]
For each \(i\), choose \(z_i\in[2sF_0,2sF_0+p_i)\) so that
\[
                  (P/p_i)T F_0 z_i\equiv m\pmod {p_i}.
\]
All factors on the left of \(z_i\) are units modulo \(p_i\).
Choose \(1\le c_{ij}\le r_j^2\) with
\(c_{ij}F_0/r_j^2\equiv z_i\pmod{r_j^2}\).
The difference \(z_i-\sum_j c_{ij}F_0/r_j^2\) is a nonnegative
multiple of \(F_0\) of size at most \((2s+1)F_0\).
Increase \(c_{i1}\) by \(r_1^2\) times that quotient.
Then \(b_{ij}=T r_j^2 c_{ij}\) gives the required divisibility
and its terms in (3) for this \(i\) total \((P/p_i)T F_0 z_i\).
After subtracting all double-omission terms the remainder is
divisible by \(P\). Against that quotient choose the ordinary
\(1\le b_j\le r_j^4\) by CRT on the coprime moduli \(r_j^4\).
The remaining coefficient \(b_0\) is an integer. Before the full
type, the total width in units of \(L\) is at most
\(T(2s+1)\sum_i1/p_i+s=o(R/q)\), so \(b_0>0\).

The double-omission copy count is
\(O(Tk(\sum_j r_j^4+s r_1^4))=O(xy^5)\).
The single-omission count is at most \(\sum_jr_j^4\).
Together with \(b_0\le m/L\), each pool uses \(O(R/q)\) copies,
and accounting for tag repetitions gives \(O(R)\) physical copies
in total. Fixed absolute factors cover the two pools.

## Counting failed pairs

As in the reserved-word construction multiply each regular-to-exceptional
entry by the reserved tag sign, put its transpose in the opposite block,
and put the original symmetric Hadamard on every exceptional corner
block. Regular to exceptional pairs are orthogonal on the regular block
by tag orthogonality. Through exceptional columns the common-position
test proved above bounds the overall mean contribution from all pairs
by \(O(R^2/R)=O(R)\). For two exceptional rows compared on regular
columns, each bank is repeated with a fixed multiplicity \(t\) at
each spatial position because the tag signs square to one. The
number of possible exceptional partners per exceptional row is at most
\(eQ'\), where
\[
         Q'=1+\sum_j r_j^4 +4\sum_i p_i\sum_j r_j^3
              =O\!\left(x^5 y^3/\log y\right).
\]
Indeed \(\sum_{r\le4y,\ r\ {\rm prime}}r^3=O(y^4/\log y)\).
The overall mean contribution from these pairs is at most
\(e^2Q'/R=O(R)\). The regular block contributes \(O(x^2y^8)=o(R)\).
The argument also covers \(e=0\), when only that regular block is
needed. The full square is symmetric and has rank at least the rank
of its principal regular block. Division of the mean count by \(n-1\)
proves the stated estimate.

When \(n\equiv4\pmod8\), the congruence for \(e\) forces it to be
positive. In this construction the exceptional pairs already attain
the order of magnitude in the upper bound. Fix an exceptional row,
change just one primary coordinate \(i\) to a different value, and
change one auxiliary coordinate \(j\) by a nonzero element of the
kernel of any one chosen \(\xi_h\) at that coordinate. For every
target exceptional copy, every complete bank for \((i,j)\) contributes
a positive inner product by (2). There is at least one in each pool.
The other types contribute zero because they retain at least one
coordinate that changed. The corner
Gram also vanishes at distinct positions. These choices give at least
\[
             e\sum_i(p_i-1)\sum_j(r_j^3-1)
\]
failed partners of each exceptional row. The prime number theorem,
applied on the upper half of each prime range, bounds the two sums
below by constant multiples of \(x^5/y\) and \(y^4/\log y\).
Since the exceptional fraction is \(e/R\), their contribution to
the overall mean is \(\Omega(e^2 R_*^2/R)=\Omega(R_*)\).
Reaching the strict stopping inequality on these orders requires
a change to the panels or to their assembly.
