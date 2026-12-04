# Decomposing a width into comparable Hadamard orders

For every sufficiently large multiple of four \(n\), there is a power of
two \(B\asymp n/\log n\) and a list \(w=(w_1,\ldots,w_D)\) of real
Hadamard orders in \([B,2B]\) with \(\sum_i w_i=n\). In particular
\(D\asymp\log n\). The real hyperplane \(w^\perp\) has a basis with
entries in \(\{0,1,-1\}\). Repeated orders have separate coordinates.
Each summand supplies a square Hadamard matrix of its own order.

Take \(B\) to be the largest power of two at most \(n/(100\log_2 n)\),
and set \(T=2^k\), where \(k=\lceil C\log n/\log\log n\rceil\). Choose
the absolute constant \(C\) large enough that every multiple of \(T\) in
\([B,2B]\) is a Hadamard order. The dyadic existence bound gives this
uniformly since each odd part is at most \(n\). For sufficiently large
\(n\), we have \(T=B^{o(1)}\) and \(J=\log_2(B/T)\) is a positive
integer. [Dyadic existence bound](symmetric_hadamard_orders.md)

## Choosing the lengths

Let \(r\equiv-n\pmod T\). For each \(0\le j\le k\), choose an order
\(b_j=p_j+1\in[13B/10,14B/10]\) with \(b_j\equiv 2^j r\pmod T\).
Indeed, the class \(2^jr-1\pmod T\) is three modulo four and coprime
to \(T\). Take \(x=13B/10-1\) and \(h=B/10\). The von Mangoldt weight
in this class in \((x,x+h]\) is asymptotic to \(h/\phi(T)=B^{1-o(1)}\),
since the latter exceeds \(x^{17/30+1/10}\) for large \(B\). The total
weight of prime powers of exponent at least two is \(O(\sqrt B\log^2 B)\).
Hence each required class contains a prime in the interval and Paley's
construction supplies the asserted order. [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1) · [Paley, *On Orthogonal Matrices*](https://doi.org/10.1002/sapm1933121311)

For \(0\le j<k\) set \(c_j=2b_j-b_{j+1}\). Each \(c_j\) lies in
\([12B/10,15B/10]\) and is divisible by \(T\), as is \(b_k\). Start
with three copies of \(b_0\) and two of each \(b_j\) for \(1\le j\le k\).
Their sum modulo \(T\) is
\[
  \left(3+2\sum_{j=1}^k 2^j\right)r=(4T-1)r\equiv n\pmod T.
\]
Add two copies of each \(c_j\), two of each \(B+2^jT\) for
\(0\le j\le J\), and \(J+2\) copies of \(B\). These additions are
multiples of \(T\). There are now \(7+4k+3J\le8\log_2 n\) panels for
all sufficiently large \(n\). Their total length is at most
\(16B\log_2 n\le 16n/100\).

The remaining length \(R\) is a multiple of \(T\). Let \(u\in[0,B)\)
be its residue modulo \(B\). For each term \(2^jT\) in the binary
expansion of \(u\), append one copy of \(B+2^jT\). Their sum is
\(u+\ell B\), where \(\ell\le J\) counts the terms. The remainder
\(R-u-\ell B\) is divisible by \(B\) and positive, since
\(R\ge84n/100\) and \((J+1)B\le 2n/100\) for large \(n\). Fill it
with copies of \(B\). The sum is now exactly \(n\), which gives
\(n/(2B)\le D\le n/B\).

## The ternary relations

Suppose \(y\in\mathbb R^D\) annihilates every ternary relation among
the lengths. Two equal lengths give the relation \(e_i-e_j\), so write
\(F(w)\) for their common coordinate in \(y\). Put \(a=F(B)/B\). Each
equality below between two sums of panel lengths gives the corresponding
equality of sums of their \(F\)-values by using separate copies for
repeated terms. Equal terms on opposite sides may first be cancelled.

From \(2B=B+B\) we get \(F(2B)=2aB\). Now \(B+2^JT=2B\). Descending
from \(j=J-1\) to zero in the identities
\[
       (B+2^jT)+(B+2^jT)=B+(B+2^{j+1}T)
\]
gives \(F(B+2^jT)=a(B+2^jT)\), using the two copies on the left.
For any \(d\) among \(c_0,\ldots,c_{k-1},b_k\), write
\(d-B=\sum_{j\in S}2^jT\). If \(S\) is empty then \(d=B\). Otherwise
use
\[
              d+(|S|-1)B=\sum_{j\in S}(B+2^jT).
\]
The terms on the right have distinct widths and there are enough copies
of \(B\) on the left. They may be reused in proving relations for other
values of \(d\). This gives \(F(d)=ad\) in every case. Finally
\(b_j+b_j=b_{j+1}+c_j\) gives \(F(b_j)=ab_j\) successively down to
\(j=0\). Thus \(y=aw\), including the coordinates added when filling
the remainder. Taking real orthogonal complements gives the claimed
span, from which we may select a basis.

## How many orthogonal rows can the panels supply?

In each panel fix one Hadamard matrix of order \(w_i\). Form a row of
width \(n=4m\) by choosing one signed source row in each panel. If
\(t\) such rows are mutually orthogonal, then for every prime \(p\nmid m\),
\[
     t\le R_p(w),\qquad
     R_p(w)=\sum_{i:\,p\nmid w_i/4}w_i \quad (p\text{ odd}).
\]
For \(m\) odd, let \(I=\{i: w_i\equiv4\bmod8\}\) and \(s=|I|\). Then
\[
                   R_2(w)=\sum_{i\in I}w_i-2(s-1).
\]
These bounds allow arbitrary choices of labels and signs, including
different choices for every row.

Write each choice in panel \(i\) as a signed coordinate vector of
length \(w_i\), and concatenate these vectors to make the \(t\)-by-\(n\)
matrix \(C\). Orthogonality of the source rows gives the integer identity
\[
       C\,\operatorname{diag}\big((w_i/4)I_{w_i}\big)\,C^{\mathsf T}
                          =mI_t .
\]
Reduction modulo \(p\nmid m\) proves the odd-prime bound by rank. In
characteristic two the signs disappear. On the surviving blocks each
row has one nonzero entry per block. It lies in the subspace \(W\)
where all \(s\) block sums agree. This subspace has codimension \(s-1\).
Its orthogonal complement for the usual dot product consists of
block-constant masks supported on an even number of blocks. Every
such mask belongs to \(W\), since each block has even length.
The dot product on \(W\) therefore has rank
\(\sum_{i\in I}w_i-2(s-1)\). The rows have Gram \(I_t\) in this
space. Here \(s\) is odd and positive because \(m\) is odd.

In the first choice of lengths, if \(n\equiv4\bmod8\), precisely the
three copies of \(b_0\) survive at two. Thus \(t\le K=3b_0-4\).
For any square filled from those same signed source rows, let \(e\)
count its unordered nonorthogonal row pairs. Order its \(n\) rows
uniformly at random and keep each row that precedes every one of its
nonorthogonal partners. The kept rows are mutually orthogonal.
A row of degree \(d\) survives with probability \(1/(1+d)\).
Cauchy–Schwarz gives \(K\ge n^2/(n+2e)\). In particular
\[
       \frac{e}{\binom n2}\ge\frac{n/K-1}{n-1}
                       \gg \frac{\log n}{n}.
\]
The nonsingular filling with prescribed orthogonal rows attains the
matching upper bound \(O(\log n/n)\). This determines the order of the
best row-pair failure rate for these lengths at \(n\equiv4\bmod8\).
[Construction of the filling](matched_frame_completion.md#filling-the-entire-perpendicular-space)

## Choosing widths that pass the rank bounds at every prime

Fix \(0<\varepsilon<1/2\). At every sufficiently large multiple of
four \(n=4m\) one can choose \(D=\Theta_\varepsilon(\log n)\) Hadamard
widths in \([B,2B]\), with sum \(n\) and the same ternary spanning
property, such that
\[
                 R_p(w)\ge(1-\varepsilon)n
                       \qquad\text{for every prime }p\nmid m.
\]
This gives room in each rank bound for more than \(n/2\) rows.
Finding that many simultaneously orthogonal sign rows remains open.

Take \(B\) as above with \(100\) replaced by \(K_\varepsilon=200/\varepsilon\),
and retain \(T=2^k\) and \(J=\log_2(B/T)\). Fix an integer
\(L>8/\varepsilon\) and set \(Q=T\prod_{3\le p\le L}p\), with the
product over primes. Let \(u\) be the least positive integer congruent
to \(1\bmod Q\) for which \(4u^4\ge13B/10\). Put
\[
           u_i=u+iQ,\qquad v_i=4u_i^4\qquad (0\le i<L).
\]
Since \(Q=B^{o(1)}\), all \(v_i=(13/10+o(1))B\), in particular they
belong to \([13B/10,14B/10]\). They are all \(4\bmod T\). The \(u_i\)
are pairwise coprime. A prime common to \(u_i,u_j\) would divide
\((j-i)Q\), and every prime factor of \(j-i\) divides \(Q\), whereas
\(u_i\equiv1\bmod Q\). Each \(v_i\) is an ordinary Hadamard order
by the theorem of Muzychuk and Xiang for every odd \(u_i\).
[Muzychuk and Xiang, *Symmetric Bush-type Hadamard matrices of order \(4m^4\) exist for all odd \(m\)*](https://arxiv.org/abs/math/0501026)

Put \(M=\lfloor(1-\varepsilon/3)n/\sum_{i<L}v_i\rfloor\) and take
\(M\) copies of each \(v_i\). Their total is
\((1-\varepsilon/3)n+O_\varepsilon(B)\) and does not exceed
\((1-\varepsilon/3)n\). In particular \(M\ge2\) for large \(n\).
The following additions ensure both the exact total and the ternary
relations.

1. Choose two copies of each Paley width
   \(g_j\equiv 2^j\cdot4\bmod T\), \(1\le j\le k\), in
   \([13B/10,14B/10]\) by the prime estimate above. Add the widths
   \(2v_i-g_1\) for all \(i<L\) and \(2g_j-g_{j+1}\) for \(1\le j<k\).
   These latter widths lie in \([12B/10,15B/10]\) and are multiples
   of \(T\). The sum so far is \(4ML-16\bmod T\), since
   \(2\sum_{j=1}^k 2^j\cdot4=16(T-1)\).
2. Set \(r\equiv4ML-16-n\bmod T\). Add three copies of a Paley
   width \(b_0\equiv r\bmod T\), two of \(b_j\equiv2^jr\bmod T\)
   for \(1\le j\le k\), and the widths \(2b_j-b_{j+1}\) for \(0\le j<k\),
   in the same intervals as before. These choices exist because
   \(4\mid r\), and their total is \(-r\bmod T\).
3. Include two copies of \(B+2^jT\) for \(0\le j\le J\) and
   \(J+2\) copies of \(B\). Use the binary expansion of the remaining
   length modulo \(B\), followed by copies of \(B\), exactly as in
   the first construction. To check the budget, the first two steps
   use \(6k+L+2\) panels beyond the \(ML\) already chosen. Step 3
   requires at most \(4J+4\) panels before the final copies of \(B\).
   Their combined width is at most \(24B\log_2 n<\varepsilon n/3\)
   for sufficiently large \(n\). Before the binary correction the
   remainder is divisible by \(T\), and after it the remainder is
   divisible by \(B\).

The proof of the ternary relations first gives \(F(d)=ad\) for all
the multiples of \(T\) used here. This includes \(g_k,b_k\) and every
width formed as twice one width minus another. Descend the \(g_j\)
and \(b_j\) chains as before. Then \(v_i+v_i=g_1+(2v_i-g_1)\)
also gives \(F(v_i)=av_i\). The number of panels is between
\(n/(2B)\) and \(n/B\).

At every odd prime \(p\), at most one \(u_i\) is divisible by \(p\).
The copies of any one \(v_i\) occupy at most \(2n/L\) positions
for large \(n\). The other \(v_i\) already contribute at least
\((1-\varepsilon/3)n-O_\varepsilon(B)-2n/L\) to the surviving
width, which exceeds \((1-\varepsilon)n\). At two all the \(v_i\)
survive. When \(m\) is odd the correction \(2(s-1)\) is at most
\(2D=O_\varepsilon(\log n)\), proving the stated bound there as well.

The [prescribed-row construction](matched_frame_completion.md#filling-the-entire-perpendicular-space)
uses only comparability of the widths, their number, and the spanning
property proved above. It therefore also gives a nonsingular filling
for these revised widths with \(q=\lfloor B/2\rfloor\) rows
orthogonal to every other row and row-pair failure \(O_\varepsilon(\log n/n)\).
The rank calculation leaves open whether one can lower this rate here.
