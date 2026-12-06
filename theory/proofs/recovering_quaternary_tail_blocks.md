# Recovering a quaternary panel from blocks of equal donor columns

Let \(A\) be a quaternary Hadamard matrix of order \(a\). Take \(a\) rows
of a quaternary Hadamard matrix of larger order \(b\), arrange them in
any order, and multiply each by any fourth root of unity. Write \(B\)
for the resulting panel and \(N=a+b\). We ask whether there is a
fourth-root panel \(Y\) for which
\[
                  H=\begin{pmatrix}A&B\\ B^*&Y\end{pmatrix},
                  \qquad HH^*=NI .                                      \tag{1}
\]

At every sufficiently large prescribed \(N=2m\) with \(m\) odd, there
is a choice of donor and omitted rows for which **every** fixed \(A\),
pairing, and set of row phases has at most one such \(Y\). Exact linear
equations recover that candidate in polynomial time or certify failure.
The calculation ends by checking its alphabet and Gram matrix. Existence
of a pairing that passes is open. The omitted rows here differ from those
used to construct [independently variable rows](quaternary_tensor_row_families.md).

## What the missing rows determine

Write \(b=ht\), \(d=b-a\), and divide the \(b\) column positions into
\(h\) fibers \(F_w\) of size \(t\). Suppose the omitted rows have the
form \(D=V\otimes\mathbf 1_t^{\mathsf T}\), where \(V\) has \(d\)
rows and \(VV^*=hI_d\). Thus every omitted donor row is constant on
each fiber. Define
\[
                  G=-B^*A^*B/b,\qquad P=D^*D/b=I_b-B^*B/b .
\]
The upper-right Gram equations for the rows and columns of a square
solution give \((Y-G)B^*=0\) and \(B(Y-G)=0\). Hence
\(Y-G=P(Y-G)P\). In particular \(Y-G\) is constant on every rectangle
\(F_w\times F_z\). Write its value there as \(c_{wz}\). Every row
of the resulting \(h\)-by-\(h\) matrix \(C=(c_{wz})\) belongs to the
complex row space of \(V\). The possible translations on a rectangle
are explicitly
\[
          L_{wz}=\bigcap_{j\in F_w,\ k\in F_z}(\mu_4-G_{jk}),
          \qquad \mu_4=\{1,\mathrm i,-1,-\mathrm i\}.                      \tag{2}
\]
An empty list rules out (1). Each of the other lists has at most four
entries. These lists describe possible blocks of a full completion. An
individual row tested only against \([A\mid B]\) satisfies the right
kernel condition. Such a test alone does not identify translations shared
by different rows.

## How many blocks can have two choices?

Assume that all lists are nonempty. For each fixed \(w\), the number
\(u_w\) of its lists with at least two entries satisfies
\[
                       u_w\le 2\left(\frac d t+\frac a{t^2}\right).       \tag{3}
\]
Indeed, \(GG^*=(a/b)B^*B\). For distinct \(j,j'\) in \(F_w\), the
two corresponding columns of \(D\) agree. Since \(B^*B+D^*D=bI\),
\(\|G_j-G_{j'}\|^2=2a\), where \(G_j\) denotes row \(j\). The sum
of squared deviations of these \(t\) rows from their mean is therefore
\((t-1)a\).

Translation preserves this sum within each column. If a rectangle admits
one translation into \(\mu_4\), each column contributes at most \(t\)
there, by subtracting the squared norm of its mean from the sum of
\(t\) squared moduli. If it admits two translations differing by
\(s\ne0\), the translated entries lie in \(\mu_4\cap(\mu_4+s)\).
This intersection is a single point or two adjacent fourth roots.
The latter points are at squared distance two, so a column supported
on them contributes at most \(t/2\). Summing over rectangles gives
\((t-1)a\le(h-u_w/2)t^2\), which is (3).

## Recovering the candidate

Put \(k=\lfloor2(d/t+a/t^2)\rfloor\). Suppose the row space of \(V\)
contains no nonzero vector supported on at most \(k\) coordinates.
All singleton lists in row \(w\) give known entries of \(C_w\). Two
vectors in the row space that agree there would differ on at most
\(k\) coordinates, so at most one is possible. Solve for a linear
combination of the rows of \(V\) with these known entries. If every
row has a solution, fill (2), construct \(Y\), and check (1) directly.
All arithmetic takes place in the Gaussian rationals. Forming the lists,
solving the systems, and checking the result take polynomial time.

A finite run can certify precisely the ranks it needs. For each \(w\),
check that \(V\) restricted to its singleton columns has rank \(d\).
If this holds at every row, the reconstruction decides (1) even without
a uniform lower bound on support. A rank failure leaves those choices
unresolved unless an independent inconsistency is found.

## Choosing the donor at every large odd index

Take \(t\) to be the largest power of two at most \(N^{1/5}\). Choose
the dyadic \(Q\ge8\), \(Q=N^{o(1)}\), for which all its positive
multiples through \(2N\) are real Hadamard orders. Choose a prime
\[
 \frac N2-\frac{N}{8t}<p\le\frac N2-\frac{N}{16t},\qquad
 p\equiv N-1\pmod{tQ}.
\]
The class is odd, the modulus is dyadic, and the interval length
divided by \(\varphi(tQ)\) is \(N^{3/5+o(1)}\). This exceeds
\(N^{17/30+\epsilon}\) for a fixed positive \(\epsilon\), so the
prime-power asymptotic supplies a prime after subtracting the
\(O(\sqrt N\log^2 N)\) total weight of higher powers.
[Dyadic order bound](friable_packet_orders.md#exact-orders-for-every-odd-part) ·
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

Set \(a=p+1\), \(b=N-a\), \(h=b/t\), and \(d=b-a\). The prime is
\(1\bmod4\), so a symmetric real Paley conference matrix \(C_a\)
gives the available head \(A=C_a+\mathrm iI\). The integer \(h\) is
a multiple of \(Q\). Take a real Hadamard matrix \(H_h\) and use
\(H_h\otimes W_t\) as the donor, where \(W_t\) is the Walsh matrix
with first row all ones. Here \(d<h/2\), \(h\asymp N^{4/5}\), and
\(k=O(h/t)\). [Paley head construction](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

Draw \(\lfloor h/3\rfloor\) rows of \(H_h\) independently and uniformly
with replacement. Under uniform measure on the row labels the columns
form an orthonormal system bounded by one. The restricted isometry
estimate of Rauhut and Ward shows that, with probability tending to one,
the sampled matrix has no nonzero \(k\)-sparse vector in its kernel:
\(k\log^3(k)\log h=o(h)\). Choose any \(d\) distinct unsampled labels
and take those rows as \(V\). Every one is orthogonal to all sampled
rows, so their span has the required minimum support. Omit the donor
rows obtained by tensoring \(V\) with the all-ones Walsh row. This
choice works simultaneously for every allowable \(A\), pairing and
individual phase on the retained rows. The probability statement
concerns uniqueness and recovery for these panels. It supplies no
success probability for their final Gram test.
[Rauhut and Ward, Theorem 4.3](https://www.mathc.rwth-aachen.de/~rauhut/files/SparseLegendre.pdf#page=8)

The same sampling argument gives a distance bound for *individual*
tails. Take \(s=\lfloor c h/(\log h)^4\rfloor\) with a sufficiently small
absolute \(c>0\); then \(s\ge k\) and the restricted isometry estimate
still applies. Two eligible tails at the same head differ by an element
of the row space of \(D\), since both satisfy the same cross equation
against \(B\). Their difference is constant on each fiber and its coarse
word lies in the row space of \(V\). Distinct tails therefore differ on
at least \(t(s+1)\gg b/(\log b)^4\) coordinates. The earlier marker
pools contain pairs differing on only \(O(d)\) coordinates, so those
pools cannot be retained with this choice of omitted rows.

## The restriction on real donors

Suppose \(A=C_a+\mathrm iI\) and \(B\) is real. For any completion
\(\operatorname{Im}G=I-P\). Thus \(\operatorname{Im}Y-I\) is constant
on the same rectangles and its coarse rows lie in the real row space
of \(V\). On an off-diagonal rectangle, \(\operatorname{Im}G\) is
constant. If the real part of \(G\) varies there, any admissible
translation must give real entries throughout: the only distinct
fourth roots sharing their imaginary part are \(1,-1\). A constant
rectangle has four candidate translations. Only constant off-diagonal
rectangles and the diagonal rectangle can therefore support a coarse
row of \(\operatorname{Im}Y-I\).

For completeness, the number of these rectangles is at most
\(1+(d+1)/t+(a-1)/t^2\). Apply the same row variance argument to
\(\operatorname{Re}G=-B^{\mathsf T}C_a B/b\), using \(C_a^2=(a-1)I\).
Its within-fiber sum of squares is \((t-1)(a-1)\); each rectangle
contributes at most \(t^2\) and a constant rectangle contributes zero.
Allow one additional rectangle for the diagonal. This bound is below
\(k\) for the chosen widths. The minimum support condition now forces
\(\operatorname{Im}Y=I\). Consequently \(H=C_N+\mathrm i I\); its Gram
identity makes \(C_N\) a real symmetric conference matrix. Its necessary
condition that \(N-1\) be a sum of two squares fails for a relative
density-one set of odd \(m\). Complex phases on \(B\) change the imaginary
part of \(G\) and the real-donor argument no longer applies.
[Conference obstruction and density](imaginary_entries_in_quaternary_sources.md)

## Finite checks

At width \(62\), take \(a=30,b=32,h=4,t=8\). Omit Walsh rows labeled
\(0,8\) in \(W_{32}=W_4\otimes W_8\). Then \(V\) consists of the first
two Walsh rows of length four. Its nonzero words have support at least
two, while (3) gives \(u_w\le1\). This is an explicit donor for which
the uniqueness and recovery theorem applies to every pairing and every
choice of row phases. For the Paley head \(C_{30}+\mathrm iI\) with
border first and the retained Walsh rows in natural order, the first
block already fails. At zero-based positions \((0,1)\) and \((0,2)\),
the fixed entries of \(G\) differ by \(7/4\), which cannot be the
difference of fourth roots.

At width eight a balanced complex example recovers the entire square.
At width fourteen the two missing donor rows give two possible
completions for the chosen Paley panels. Prescribing the imaginary
diagonal distinguishes one; exact row-space interpolation then recovers
its remaining entries. These controls test recovery, rejection, and the
effect of a rank failure. [Integer and Gaussian-rational replay](../tests/test_recovering_quaternary_tail_blocks.py)
