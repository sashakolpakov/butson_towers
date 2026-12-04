# An independent choice of rows for the exceptional columns

For every sufficiently large multiple \(n\) of four, there is a symmetric
ordinary sign square whose failure probabilities on the two axes satisfy
\[
       p_r=p_c\le\frac{(\log n)^{4+o(1)}}{n}.
\]
We count pairs of distinct rows or columns drawn uniformly. The previous
[coordinate-partition construction](crt_partitioned_pair_bound.md)
attained this estimate when \(16\mid n\). Its exceptional columns used
the same labels as the rest of the square. Here pairs of regular rows
agree in the regular columns and are opposite in the exceptional columns.
This lets us choose the entries in the exceptional columns independently
of the regular spatial labels. The resulting squares have rank \(o(n)\).
A [second use of the independent labels](crt_pair_transfer.md) gives
the exponent \(5/2+o(1)\) at all the same orders and retains
\(n-o(n)\) independent rows.

## The regular columns

Use the notation of the coordinate-partition construction.
Write \(N=n/4,\ X=\log N,\ Y=\log X\). The auxiliary fourth powers
\(r_j\) are those of the odd primes up to \(4Y\) other than five,
with \(r_1=81\). The primary fourth powers \(p_i\) come from
successive primes above \(4Y\), followed by a possible tuning power
\(5^{4b}\). Write \(F=\prod_jr_j,\ P=\prod_ip_i,\ L=PF,\ R=N/L\).
As before the product is chosen within a factor \(5^4\) of \(N/(XY)\),
so \(R\asymp XY\). The previous estimates give
\[
 k=O(X/Y),\quad s=O(Y/\log Y),\quad F\ge\max_i p_i,\quad
 p_{\max}=O(X^4),\quad U=\sum_jr_j=X^{o(1)},\quad
 \sum_i p_i^{-1/2}+\sum_j r_j^{-1/2}=O(1).
\]
Here \(k,s\) count the two sets of factors. For a regular type \(\alpha\)
omit one primary and one auxiliary coordinate, only an auxiliary
coordinate, or no coordinates. Call the last type \(D\), write
\(d_\alpha\) for the product of the omitted sizes, and \(a_\alpha\)
for its multiplicity. There are \(M=ks+s+1=O(X)\) regular types.
Write \(K=\lceil X\rceil\).

Choose all regular multiplicities divisible by eight. Explicitly, in
the first allocation of the [preceding proof](crt_partitioned_pair_bound.md)
take \(\delta=1/2\), replace the multiplier four in the two congruences
and all copy counts by eight, and set \(e=A\bmod8,\ a_D=A-e\).
All moduli are odd, so the same residue representatives exist. Thus
\[
 a_{ij}\asymp X+\sqrt{p_i},\quad a_j\asymp X,\quad
 a_D=R-O(X)\sim R,\qquad 0\le e\le7.
\]
The extra type \(E\), when \(e>0\), has \(e\) copies of the full spatial
group, of size \(4L\). The total number of labels is
\(4L(e+\sum_\alpha a_\alpha/d_\alpha)=n\).

Put the \(a_\alpha\) copies into consecutive pairs at each spatial
position. Use the sign words in the [preceding construction](crt_partitioned_pair_bound.md)
at length \(a_\alpha/2\), and repeat every coordinate of each word
twice. This length is a multiple of four. The original floors ensure
\(a_\alpha/2\ge12(M+1)\), so the orthogonal families exist. In the
allocation of private-coordinate parts replace the available word
length \(a_\beta\) by \(a_\beta/2\), keeping the physical weights
\(w_\alpha=a_\alpha/\sqrt{d_\alpha}\). Fill the regular square with
the same product of the two sign words and the Hadamard entry on the
common coordinates. In this square the two rows in any pair agree,
as do the two columns.

The proof for regular rows summed over regular columns now gives the
following upper bound for the mean number of failed partners, weighted
by their proportions in the whole square:
\[
  \frac M R\sum_\alpha\frac{a_\alpha^2}{d_\alpha}
      +\frac{24S_1^2}{R}\sum_\beta\frac{d_\beta}{a_\beta},
  \qquad S_1=\sum_\alpha a_\alpha/\sqrt{d_\alpha}.            \tag{1}
\]
The only change in the count is the factor two in the second term.
Rows of different types still have orthogonal words. Within a type,
each private part now has at most
\(1+24d_\beta S_1/(a_\beta w_\alpha)\) possible positions after
testing the shared coordinates. The estimates
\(S_1=O(R)\), \(\sum_\beta d_\beta/a_\beta\le X^{3+o(1)}\) give
\(X^{4+o(1)}\) for (1). If \(e=0\), this proves the result.

## A second decomposition of the paired rows

There are \(h=(n-4Le)/2\) regular row pairs. Put \(T=h/4\).
This is an integer, since each \(a_\alpha\) is divisible by eight,
and \(T/L=(R-e)/2\). We express \(h\) using the same spatial groups
but different copy counts \(b_{ij}, b_j,b_D\). These counts have no
constraints from orthogonal sign words.

For each \(i\) choose
\[
  2sF\le m_i<2sF+p_i,\qquad (P/p_i)m_i\equiv T\pmod {p_i}.
\]
For each \(j\), choose \(1\le b_{ij}\le r_j\) with
\(b_{ij}F/r_j\equiv m_i\bmod r_j\). The difference
\(m_i-\sum_jb_{ij}F/r_j\) is a nonnegative multiple of \(F\) at most
\((2s+1)F\). Increase \(b_{i1}\) by \(r_1\) times its quotient by
\(F\). Then \(\sum_jb_{ij}F/r_j=m_i\), and
\(\sum_jb_{ij}=O(U+s r_1)=O(U)\).

Now \(Z=(T-\sum_i(P/p_i)m_i)/P\) is integral. Take \(1\le b_j\le r_j\)
with \(b_jF/r_j\equiv Z\bmod r_j\) and put
\(b_D=(Z-\sum_j b_jF/r_j)/F\). In units of \(L\), the double-omission
cost is at most \((2s+1)\sum_i1/p_i=O(s)\), and the single-omission
cost is at most \(s\). Since \(T/L\asymp R\gg s\), \(b_D>0\). We have
proved the exact identity and the bound
\[
       h=\sum_\alpha b_\alpha\frac{4L}{d_\alpha},\qquad
       B_0=\sum_\alpha b_\alpha=O(R+kU+U)=X^{1+o(1)}.          \tag{2}
\]
Choose any bijection from the regular row pairs to the labels on the
right of (2). A label specifies a type \(\alpha\), one of its \(b_\alpha\)
copies, and a spatial position \(x\).

Let \(y\) index a full spatial position in an exceptional column.
For the positive member of the pair assigned to \((\alpha,x)\),
use \(H_\alpha(x,\pi_\alpha y)\) in every exceptional copy. Here
\(H_\alpha\) is the Hadamard matrix on the coordinates retained by
\(\alpha\), and \(\pi_\alpha\) drops the other coordinates. For the
negative member use the opposite entry. Fill the transposed block
by symmetry. In every exceptional-by-exceptional block use the
full spatial Hadamard matrix. All these matrices are the symmetric
[compatible subproduct matrices](crt_pair_probability.md).

## Contributions to the Gram matrix

Through the **regular columns**, regular row pairs have already been
counted in (1). A regular row and an exceptional row have inner
product zero on these columns: the regular row takes equal entries
on both members of each column pair, and the exceptional row takes
opposite entries. For two exceptional rows, the two columns in each
regular pair make identical contributions. Summing the \(b_\alpha\)
complete spatial copies from (2) requires the exceptional
positions to agree on all coordinates retained by \(\alpha\) for
that type to contribute. Thus a fixed exceptional row has at most
\(eQ\) possible exceptional partners on these columns, where
\[
        Q=\sum_\alpha d_\alpha=1+U+U\sum_i p_i\le X^{5+o(1)} .
\]
The exceptional rows occupy a fraction \(e/R\) of the square. Their
contribution to the overall mean degree is at most
\(e^2Q/R\le X^{4+o(1)}\).

Through the **exceptional columns**, use the second labels for every
regular row. Up to an overall sign, the two members of each row pair
have the same projected spatial row. Consequently each type in (2)
occurs with physical copy count \(2b_\alpha\); add \(e\) further
copies of the full group for the exceptional rows. For any two such
types, the spatial marginal identity requires agreement on every
common coordinate, including the Klein coordinate. This covers two
regular rows, one row of each kind, and two exceptional rows. Given
omitted sizes \(d_\alpha,d_\gamma\), the fraction of two independent
positions agreeing there is at most \(d_\alpha d_\gamma/(4L)\).
Weighting by the physical type proportions and multiplying by \(n\)
gives at most \((2B_0+e)^2/R=X^{1+o(1)}\) additional partners on
average. This bound allows a diagonal or a pair already counted.

The sum of the three bounds on the mean degree is \(X^{4+o(1)}\).
Dividing by \(n-1\) gives the stated distinct-pair probability.
Symmetry gives the identical probability on the column axis.

## Scale and rank

Changing the widths can move cost between the terms in (1). For the
second term, Cauchy–Schwarz gives
\[
     S_1\sum_\beta d_\beta/a_\beta
             \ \ge\ \left(\sum_\beta d_\beta^{1/4}\right)^2 .
\]
Also \(S_1\ge \sum_\alpha a_\alpha/d_\alpha=R-e\). For this family
of types, the right side is at least \(X^{4+o(1)}\): the ordinary
primary primes in a fixed-ratio interval ending at the largest one
already have sum \(X^{2+o(1)}\). Indeed that largest prime is
asymptotic to \(X/4\) by the prime number theorem and the product
size \(L\asymp N/(XY)\). Thus exponent four is the smallest power
obtainable by tuning the multiplicities in (1), with the same
types and \(R=X^{O(1)}\), \(e=O(1)\), \(R\to\infty\). This is a
limit of this upper estimate; the actual number of failures can be
smaller.

One can attain the scale of that Cauchy bound up to a constant factor.
Set \(R_*=X^2Y/\log Y\) and choose the product \(L\) with target
\(N/R_*\) in place of \(N/(XY)\). Then \(R\asymp R_*\). Put
\(W=\sum_\alpha d_\alpha^{1/4}\). The primary fourth roots are
primes up to order \(X\), apart from the tuning factor whose fourth
root is \(O(X)\). The auxiliary fourth roots are the primes up to
\(4Y\) apart from two exclusions. Summing primes in each range gives
\[
   W=1+\left(1+\sum_i p_i^{1/4}\right)\sum_j r_j^{1/4}
     \asymp \frac{X^2}{Y}\frac{Y^2}{\log Y}\asymp R.
\]
In the first allocation choose the lower bound for \(a_{ij}/8\) as
\(\lceil16(K+M+(p_i r_j)^{3/4})\rceil\), and for \(a_j/8\) as
\(\lceil16(K+M+r_j^{3/4})\rceil\). The primary floor becomes the
sum of the corresponding \(j\)-dependent upper bounds times \(F/r_j\),
as in the original residue argument. The difference raised through
the first coordinate is still at most \((s+1)F\), since the allowed
interval for each coefficient still has length \(r_j\). Consequently
\(a_\alpha\asymp K+d_\alpha^{3/4}\) outside \(D\).
Their total width in units of \(L\) is \(O(K+M)=O(X)\), by the
bounded reciprocal sums and \(d_\alpha^{-1/4}\le1\). Thus \(a_D\sim R\).

It follows that \(S_1=O(R+W)=O(R)\) and
\(\sum_\beta d_\beta/a_\beta=O(W)\). Since \(M=O(X)=o(R)\), (1)
costs \(O(W^2)\). Also \(Q=O(X^5Y^4/\log Y)\) by summing the primary
and auxiliary fourth powers, hence \(Q/R=o(W^2)\), and \(kU=o(R)\)
gives \(B_0=O(R)\). We obtain the uniform upper bound
\[
               p_r=p_c=O\!\left(
                   \frac{X^4Y^2}{n(\log Y)^2}\right).
\]
This explicit choice of widths attains the best order of magnitude
for the second term of (1) under this choice of coordinate sets.

On the regular square the full-type rows at one spatial position
span at most \(M\) dimensions, as in the preceding construction.
There are \(O(XL)\) remaining regular rows. Adding the \(4Le\)
exceptional rows and columns increases rank by at most \(8Le\).
The rank is therefore \(O(XL)\), which is \(O(n/\log\log n)\) for
both choices of \(R\).
