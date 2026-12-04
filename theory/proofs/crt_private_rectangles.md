# A sign rectangle on the coordinates private to each pair of types

For every sufficiently large \(n\) divisible by \(64\), there is a
symmetric \(n\times n\) sign matrix for which the probability of a
nonzero inner product between two uniformly chosen distinct rows is
\[
       p_r=p_c=O\!\left(
          \frac{(\log n)^2(\log\log n)^8}{n}\right).
\]
The equality is by symmetry. Rows come in \(k\asymp\log n/\log\log n\)
types. A short orthogonal sign word distinguishes the types. Within
one type the two rows must agree on their shared spatial coordinates
to give a nonzero inner product through a given column type. Their
remaining inner product is computed by a much smaller sign rectangle.
We need bounds for both axes of that rectangle.

## A rectangular version of the compatible-product bound

Let \(u,v\) be positive multiples of four, and \(m=\min(u,v)\).
There is a \(u\times v\) sign matrix \(B\) such that for two uniform
**independent** rows, and likewise for two independent columns,
\[
   \Pr(\text{nonzero inner product})\le
                      C(1+\log m)^{10}/m.                         \tag{1}
\]
The draws may coincide. At \(u=v\) the matrix can be chosen symmetric.

Here are the changes to the [compatible-product construction](crt_pair_probability.md).
For large \(m\) take its coprime odd fourth powers \(d_j\) at scale
\(m/4\), including \(d_1=81\). Put \(P=\prod_j d_j\),
\(D=\sum_jd_j\), and \(R=(\log m)^5/\log\log m\).
The construction gives \(P\asymp m/R,\ D=O(R)\) and
\(\#\{j\}=o(R)\). Use the same product for both axes.
For either side \(w\in\{u,v\}\), choose its own multiplicities
\(c_j\) so that
\[
                         w/4=\sum_j c_j P/d_j.
\]
Indeed, solve \(c_j(P/d_j)\equiv w/4\bmod d_j\) first with
\(d_j<c_j\le2d_j\). The initial sum is less than \(w/4\) for
large \(m\), and its difference from \(w/4\) is divisible by \(P\).
Increase \(c_1\) in multiples of \(d_1\) to make up this difference.
The type probabilities on this side are
\(\pi_j=4c_jP/(wd_j)\). Their mean omitted size is bounded by
\[
               \sum_j\pi_jd_j\le 8PD/w+d_1=O(1).
\]
All constants are independent of the larger side.

Use the symmetric Hadamard kernel on the product of the common
coordinates in each block, with all copy signs positive. For two
rows of types \(i,\ell\), a contribution through a column type \(j\)
requires agreement on the Klein coordinate and on the odd coordinates
outside \(\{i,j,\ell\}\). This follows by summing the two kernels
over the coordinates seen by only one of them and then using row
orthogonality on the common product. The agreement probability is
at most \(d_i d_\ell d_j/(4P)\), also for repeated type indices.
Taking a union over \(j\) and averaging gives at most
\(D(\sum_i\pi_i d_i)^2/(4P)=O(R^2/m)\). The transposed calculation
uses the multiplicities on the other axis. For \(u=v\) use the same
multiplicities on both sides. Increasing \(C\) covers bounded \(m\)
by the trivial probability bound.

## Choosing balanced widths at the target order

Write \(N=n/4,\ X=\log N,\ Y=\log X,\ k_0=X/Y\), so \(16\mid N\).
Fix a sufficiently large absolute constant \(C_0\), and set
\(L_*=N/(C_0 k_0^2)\). Start with \(3^4\) and multiply by fourth
powers of successive primes at least seven until the next one would
exceed \(L_*\). Include the largest power \(5^{4b}\) fitting the
remaining ratio if \(b>0\). Call the resulting coordinate sizes
\(d_1,\ldots,d_k\) and their product \(L\). Then
\[
    L_*/5^4<L\le L_*,\qquad
    k\sim X/(4Y),\qquad \max_i d_i=O(X^4).                       \tag{2}
\]
Indeed, for each fixed \(c>0\), the log of the product of the ordinary
fourth powers through the prime bound \(cX\) is \(4cX+o(X)\), by the
prime number theorem. The largest ordinary prime is therefore
\((1/4+o(1))X\). The tuning power is smaller than the next unused
ordinary fourth power.

Take \(T_A\) the least power of two at least \(k+1\) and \(T_B\)
the least \(3^{2j+1}+1\) at least \(k+1\), with \(j\ge0\).
These are Hadamard orders, by the Walsh and Paley constructions.
Both lie between \(k+1\) and \(10(k+1)\); their greatest common
divisor is four, since \(T_B\equiv4\bmod8\).
Assign \(T_i=T_A\) or \(T_B\) to every type \(i\), giving
\(\asymp k\) types to each and ensuring \(\gcd(T_i,d_i)=1\).
Only \(O(\log k)\) of the pairwise coprime \(d_i\) can share a
prime with \(T_B\), and each of those may use \(T_A\).
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

We require \(a_i=T_i b_i\) copies of type \(i\), where \(4\mid b_i\)
and \(b_i\asymp d_i\) uniformly. First take \(b_i=4c_i\), with
\(d_i\le c_i<2d_i\) determined by
\[
                   4T_i c_i(L/d_i)\equiv N\pmod{d_i}.
\]
Then \(\Delta=(N-\sum_i4T_i c_iL/d_i)/L\) is an integer. It is a
multiple of sixteen, since \(16\mid N,\ 4\mid T_i\), and \(L\) is
odd. The subtracted sum in units of \(L\) is at most \(8\sum_iT_i\).
By (2) we can fix \(C_0\) so that
\[
               \Delta/16>(T_A/4)(T_B/4),\qquad \Delta=O(k^2).
\]
Write \(\Delta/16=x(T_A/4)+y(T_B/4)\) with \(x,y\ge0\). To see
this directly, first fix \(0\le y<T_A/4\) in the required residue
class modulo \(T_A/4\); the bound on \(\Delta\) leaves a positive
multiple of \(T_A/4\). Both \(x\) and \(y\) are \(O(k)\). Distribute
\(x\) increments \(c_i\gets c_i+d_i\) among the types assigned
\(T_A\), and \(y\) increments among those assigned \(T_B\), as
evenly as possible. Each type gets \(O(1)\) increments. We now have
\[
          n=\sum_i a_i\,4L/d_i,\qquad
          a_i=T_i b_i,\qquad 4\mid b_i,\qquad b_i\asymp d_i.      \tag{3}
\]

## The matrix and the pair count

Use the spatial groups of the compatible-product construction.
Write \(W_i\) for the odd coordinate of size \(d_i\), and \(G_i\)
for the Klein group times all the \(W\)'s except \(W_i\). A label
of type \(i\) is \((s,u,x)\) with \(1\le s\le T_i,\ 1\le u\le b_i\)
and \(x\in G_i\). Choose distinct orthogonal sign rows \(w_{ij}\)
of length \(T_i\), one for each type \(j\). Let \(G_{ij}\) retain
the Klein coordinate and exactly the odd coordinates present in
both \(G_i,G_j\). Denote the restriction of \(x\) to \(G_{ij}\)
by \(x_c\), and the remaining part by \(x_p\). It has
\(h_{ij}=d_j/\gcd(d_i,d_j)\) possible values, including \(h_{ii}=1\).

For \(i\ne j\), apply (1) to a matrix \(B_{ij}\) with
\[
           U_{ij}=b_i h_{ij}\ \text{rows},\qquad
           V_{ij}=b_j h_{ji}\ \text{columns}.
\]
Use \(B_{ji}=B_{ij}^{\mathsf T}\); take a symmetric private matrix
of size \(b_i\) when \(i=j\). All private dimensions are divisible
by four. By (2) and (3) they are \(O(X^8)\), and
\[
              \frac{U_{ij}}{V_{ij}}
                   =\frac{b_i/d_i}{b_j/d_j}\asymp1.              \tag{4}
\]
Let \(H_{ij}=H_{ji}\) be the symmetric Hadamard matrix on \(G_{ij}\).
The entry from the preceding row to \((t,v,y)\) of type \(j\) is
\[
       w_{ij}(s)w_{ji}(t)\;H_{ij}(x_c,y_c)\;
                              B_{ij}((u,x_p),(v,y_p)).           \tag{5}
\]
Each factor is a sign and (5) is symmetric. This outer step uses only
orthogonality of \(H_{ij}\); the compatibility of spatial kernels was
used earlier to prove the rectangular bound (1).

Two rows of different types are orthogonal through each column type
\(j\), since summing over \(t\) pairs two distinct words in bank
\(j\). For two rows of type \(i\), the contribution through \(j\)
factors into an overall signed factor \(T_j\), the inner product of
the two common-coordinate rows of \(H_{ij}\), and the inner product
of the two private rows of \(B_{ij}\). The first spatial test forces
\(x_c=x'_c\). At that fixed common position there are \(T_iU_{ij}\)
candidate row labels. Their private labels run over all \(U_{ij}\)
choices, each \(T_i\) times. Averaging also over the first type-\(i\)
row, (1) and (4) therefore bound the mean number of contributing
partners through \(j\) by
\[
 T_i U_{ij}\,\frac{C(1+\log\min(U_{ij},V_{ij}))^{10}}
                         {\min(U_{ij},V_{ij})}
                     =O(T_i Y^{10}).
\]
This includes repeated private labels and the diagonal. Summing over
the \(k\) possible \(j\) and averaging the row types gives at most
\(O(k^2Y^{10})=O(X^2Y^8)\) failed partners per row on average.
Dividing by \(n-1\) proves the claim.

The estimate is for ordinary sign squares. The copies at any fixed
\((i,u,x)\) span at most \(k\) row directions, since \(s\) enters
only through its \(k\) word values in (5). We chose \(T_i>k\), so
these matrices have dependent rows.

## Keeping \(n-o(n)\) independent rows

For every sufficiently large \(64\mid n\) the square can be chosen
to have rank \(n-o(n)\) and \(p_r=p_c\le(\log n)^{2+o(1)}/n\)
simultaneously. We first give the private rectangles enough
independent rows and columns. We then choose their heights and
widths to agree up to a relative error tending to zero.

In (1), retain the initial multiplicities \(d_j<c_j\le2d_j\) on
each axis and give the remaining copies to a new type which omits
no coordinate. Each such copy has \(4P\) positions. For a side of
length \(w\), the other types occupy at most \(8P\#\{j\}=o(w)\)
positions, uniformly for \(w\ge m\) as \(m\to\infty\). The mean
omitted size stays at most \(1+8PD/w\), taking the empty product
to be one. The proof of (1) still applies with \(D+1\) in place
of \(D\). Each block may be multiplied by a sign depending on its
two copy indices, since the spatial agreement test holds within
each copy separately.

On the full-type block take a copy matrix with full rectangular
rank. If its smaller side is \(z\), put \(J_z-2I_z\) in a leading
square and fill the other entries with plus signs. Here \(z\to\infty\),
and the square has eigenvalues \(z-2\) and \(-2\). This block is
the tensor product of the copy matrix and the full spatial Hadamard
matrix, so its rank is \(4Pz\ge(1-o(1))m\). The entire rectangle
has at least this rank. For equal dimensions the construction is
symmetric with identical allocations on both axes.

For the outer widths change the product target to
\(L_*=N/(C_0 k_0^2Y)\). The estimates for \(k\) and \(\max d_i\)
in (2) still hold. Pad the list of \(k\) coordinates to exactly \(q\)
types, where \(q\) is the least power of two at least \(k\). Each
coordinate is omitted by one or two types. Set \(T_A=q\) and
\(T_B=p+1\) where \(p>q\) is the least prime congruent to three
modulo eight. The prime number theorem in that fixed progression
gives \(p/q\to1\): for every fixed \(\varepsilon>0\), the interval
\((q,(1+\varepsilon)q]\) contains such primes for all sufficiently
large \(q\). Both tag lengths admit Hadamard matrices and
\(\gcd(T_A,T_B)=4\). Assign each length to \(\asymp q\) types,
assigning \(T_A\) wherever \(T_B\) is not coprime to the omitted
size. There are only \(O(\log q)\) such types even with duplication.
[Prime number theorem in progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html)

Write \(d(i)\) for the size omitted by type \(i\), and set
\(g=N/(L\sum_iT_i)\asymp Y\). To meet a given coordinate modulus,
assign the target residue of \(N\) to its first type and zero to
its second type, if present. Solve the resulting congruences
\(4T_i c_i L/d(i)\) equal to their assigned residues modulo
\(d(i)\), choosing the unique \(c_i\) in
\[
                [(g/4-4)d(i),\ (g/4-3)d(i)).
\]
These integers are positive for all sufficiently large \(n\).
By the choice of \(g\), the residual \(\Delta\) in units of \(L\)
lies between \(12\sum_i T_i\) and \(16\sum_iT_i\), and it is a
multiple of sixteen. In particular \(\Delta/16>(T_A/4)(T_B/4)\).
Distribute increments as in (3); again there are \(O(q)\) increments
and \(O(1)\) per type. The exact width holds with \(b_i=4c_i\) and
\[
                           b_i/d(i)=g+O(1)
\]
uniformly. With \(h_{ij}\) defined from the omitted coordinates as
before, \(U_{ij}/V_{ij}=1+O(1/g)\), including two different types
omitting the same coordinate. The smallest private dimension tends
to infinity and the largest is \(O(YX^8)\). Consequently the inner
rank bound applies uniformly, and the pair count for (5) is still
\(O(q^2Y^{10})\) per row on average.

To count rank, at type \(j\) split the tag coordinate into the \(q\)
orthogonal lines spanned by \(w_{ji}\) and their common complement.
The block \(i,j\) uses only line \(w_{ji}\) in its domain and only
line \(w_{ij}\) in its image. These domain spaces are disjoint
orthogonal summands as \((i,j)\) varies, and the same holds for
the image spaces. In the indicated lines the block acts, up to a
nonzero scalar and reordering, as \(H_{ij}\otimes B_{ij}\). Its
rank is therefore \(|G_{ij}|\operatorname{rank}B_{ij}\), and
these ranks add over ordered pairs. Uniformly
\(\operatorname{rank}B_{ij}\ge(1-o(1))U_{ij}\), since the two
private dimensions have ratio tending to one. Finally
\(|G_{ij}|U_{ij}=b_i|G_i|\) for each \(j\), which gives
\[
 \operatorname{rank}S\ge(1-o(1))\sum_i q b_i|G_i|
              =(1-o(1))n
\]
by \(q/T_i\to1\) uniformly. The types of tag length \(T_B>q\)
still have unused tag directions.
