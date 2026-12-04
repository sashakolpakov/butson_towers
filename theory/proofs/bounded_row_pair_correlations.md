# Bounding almost every row inner product by an absolute constant

For every sufficiently large multiple of four there is a nonsingular sign square of order \(n\) satisfying
\[
 (n-1)p_c\le 1+o(1),\qquad p_r\le \tfrac14+o(1),\qquad
 \Pr_{r}(|\langle Y_i,Y_j\rangle|>76)=o(1).
\]
Both probabilities of nonorthogonality use uniformly chosen distinct labels of the same square. The absolute bound comes from using a complete quadratic-character word in the last Spence coordinate.

## Choice of orders

Write \(n=4gu_0\), where \(u_0\) is odd and \(g\) is a power of two. Put \(u=gu_0\). Take \(Q=2^{\lceil C\log n/\log\log n\rceil}\) large enough that every multiple of \(Q\) up to \(n\) is a Hadamard order, by the [dyadic existence bound](symmetric_hadamard_orders.md). If \(g\ge Q\), use an exact Hadamard matrix. Otherwise \(g=n^{o(1)}\).

At stage \(j\) put \(k=20j\), \(w=2^k\) and \(v=4\cdot5^{4j}\). Choose \(-16\le\lambda\le15\) by \(-u-\lambda\equiv18u_0-1\pmod{32}\). We need a prime \(q\) with
\[
 q\equiv-u-\lambda\pmod w,\qquad
 h(q)\sigma^2\equiv u_0\pmod{5^{4j}},\qquad h(X)=(X+1)X^k/2,
\]
where \(\sigma\) equals 1 or 2. The dyadic residue is 1 modulo 4. Choose \(\sigma\) so that \(2u_0\sigma^{-2}-1\) is a unit modulo 5. This unit solves the second congruence modulo 5 since \(4\mid k\). The derivative of \(h\) there is \(1/2\) modulo 5 since \(5\mid k\). Lift the root and apply Dirichlet's theorem to the combined reduced class. Require \(q>k^3wv\). At each stage finitely many classes occur. Choose one prime per class and let \(j=j(n)\to\infty\) sufficiently slowly that \(w,v,h=h(q)\) are \(n^{o(1)}\) uniformly. Stage cutoffs exceeding the \(j\)-th powers of the largest stage constants suffice.

Take a power of two \(q^2\le S<2q^2\) and put \(M=wvSQ\). Our choices give \(h\equiv9u_0\pmod{16}\). The unit \(u_0/h\equiv9\pmod{16}\) has a square root congruent to 3 modulo 8 at every higher power of two. Starting at modulus 16, adding \(2^{e-1}\) to an odd root changes its square by \(2^e\) modulo \(2^{e+1}\) for \(e\ge4\). Combine this root with \(s\equiv\sigma\pmod{5^{4j}}\) to obtain a reduced residue class modulo \(M\) with \(s^2h\equiv u_0\pmod M\).

Put \(x=\sqrt{n/(8gh)}\). Choose a prime \(s\) in this class between \(x-2x^{9/10}\) and \(x-x^{9/10}\). Here \(M=x^{o(1)}\). In the short-interval progression estimate the possible exceptional-zero factor is at least \(x^{-o(1)}\) by Siegel's bound. The main term is \(x^{9/10-o(1)}\), exceeding \(x^{32/37+1/100}\) even in the exceptional case. The error relative to that main term tends to zero since \(\log M=o(\log x)\). The estimate counts primes directly. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/html/2108.10878#S1)

Set \(a=4g s^2h\), \(b=n-a\), \(d=b-a\), and \(r=4(q+\lambda)\). Then \(a,b\sim n/2\), \(d=n^{19/20+o(1)}\), and \(M\mid b\). Thus \(d\equiv-n\equiv r\pmod w\). Use the Hadamard matrices
\[
 H=H_g\otimes\sum_{i=0}^3 X_i\otimes A_i,\qquad
 B=W\otimes V\otimes U\otimes F
\]
of orders \(a,b\), respectively. The disjoint \(X_i\) give a full orthogonal design of order \(4s^2\) and type \((s^2,s^2,s^2,s^2)\) as \(s\equiv3\pmod8\). The \(A_i\) come from the Turyn starter after \(k\) Spence steps over \(\mathbb F_q\). The matrices \(W,U\) are Walsh matrices of orders \(w,S\). The odd fourth-power construction supplies an order-\(v\) matrix \(V\), and the order \(b/(wvS)\) of \(F\) is a multiple of \(Q\). [Spence entry formula](spence_pair_reduction.md#a-set-of-columns-in-the-spence-construction) · [Xia, Xia, Seberry and Zuo, Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16) · [Muzychuk and Xiang](https://arxiv.org/abs/math/0501026)

## The extra columns

A full \(w\)-fiber of \(B\) contains every \(W\)-column at fixed values of the other three labels. Define a full \(v\)-fiber likewise. Reserve \(d-r\) native columns in full \(w\)-fibers. Reserve a further \(r\) columns at a single separate \(F\)-column \(f\), in disjoint full \(w\)- and \(v\)-fibers. For this last reservation take the unique \(0\le e<w/4\) with \(ev\equiv r\pmod w\), and take \((r-ev)/w\) fibers of length \(w\). These counts are nonnegative by the lower bound on \(q\). A distinct \(U\)-label for each of these fibers suffices since \(S\ge q^2\). Bulk fibers can use separate \(F\)-labels since \(d=o(b/(wvS))\). Denote the remaining \(a\) native columns by \(J\). Form
\[
 Y=\begin{pmatrix}H&H&D\\ J&-J&K\end{pmatrix}.
\]

The first \(d-r\) columns of \(K\) are the reserved bulk columns in fiber order. For each fiber choose a fresh outer design column of \(H\), always using the same \(H_g\)-column and starter column. Vary all \(k\) field labels independently over \(\{0,1\}\) in Walsh column order. These are the corresponding columns of \(D\).

Index the last \(r\) columns by \(\alpha\in\mathbb F_2^2\) and \(q+\lambda\) positions. Begin with \(q\) field positions using one further outer design column, the same two choices at each of the first two field coordinates indexed by \(\alpha\), fixed zeros up to the last field coordinate, and all \(y\in\mathbb F_q\) there. If \(\lambda<0\), discard a fixed \(|\lambda|\) field positions. If \(\lambda\ge0\), add \(\lambda\) positions, each using a new outer design column, the same two free coordinates, and zeros on the remaining coordinates. All top columns of \(D\) are distinct actual columns of \(H\). There are enough outer labels since \(4s^2=n^{1-o(1)}\) and \(d=n^{19/20+o(1)}\).

For the last \(r\) bottom columns first construct signs on the \(N_0=wvS\) row labels of \(W\otimes V\otimes U\), then multiply by the same \(F\)-column \(f\). Let \(\gamma\) be the first two bits of the \(W\)-row. Distribute the \(S\) row labels of \(U\) over \(\mathbb F_q\) as evenly as possible by a map \(\tau\). For a row of \(U\)-label \(z\) use the entries
\[
 (-1)^{\gamma\cdot\alpha}
       (\chi(\tau(z)-y)+{\bf1}_{\tau(z)=y})
\]
at each retained field position \(y\), and \((-1)^{\gamma\cdot\alpha}\) at any appended positions. Here \(\chi\) is the quadratic character and \(\chi(0)=0\).

To give \(Y\) full rank we may alter the table on at most \(r\) of its \(N_0\) row labels. Let \(C\) be the \(N_0\)-by-\(r\) table of the reserved native directions at \(f\) before tensoring with \(f\). Its columns are orthogonal. Choose distinct labels \(z_1,\ldots,z_r\) for which the row minor is invertible. In virtual column \(i\), multiply the sign at \(z_i\) by a variable \(t_i\in\{-1,1\}\). For the resulting table \(T\), the coefficient of \(\prod_i t_i\) in \(\det(C^{\mathsf T}T)\) is the determinant of that minor times a sign. A multilinear polynomial with a nonzero coefficient cannot vanish on the entire sign cube, by orthogonality of the characters. Choose an assignment with nonzero determinant. Sums and differences of matched columns of the first two panels span the upper space and lower \(J\)-space. The native bulk columns supply the next \(d-r\) missing lower directions. The new columns project invertibly onto the remaining \(r\) directions.

## The two pair counts

Among the first \(2a\) columns exactly the \(a\) matched pairs have nonzero inner product. Each new top column has one direction among the old upper columns. Each bulk bottom column is distinct and perpendicular to \(J\). Every adjusted bottom column is perpendicular to all native columns outside its single \(F\)-label, so its support in the native basis has size at most \(N_0\). Counting also every pair of virtual columns gives
\[
 a\le e_c\le a+O(d+rN_0+r^2)=n/2+o(n).
\]
Since \((n-1)p_c=2e_c/n\), this proves the column bound. The high-valuation branch has \(e_c=0\).

Omit top rows hitting the starter diagonal or either distinguished field label at any of the \(k\) levels. Their proportion is \(O((k+1)/q)\). On each remaining row the entries at a bulk fiber form a Walsh row of type \(\beta\in\mathbb F_2^k\) times a sign that may depend on the outer column. The conditional law of \(\beta\) is within \(k/(2(q-2))\) in total variation of uniform. Indeed the sign of each type bit has mean \(-1/(q-2)\), and the field coordinates are independent. Omit also the bottom rows affected by the rank adjustment, of proportion at most \(r/N_0=o(1)\). [Spence entries and the character sum](spence_pair_reduction.md#a-set-of-columns-in-the-spence-construction)

For all but \(o(1)\) of row pairs the first two panels and the bulk give total inner product zero. For two distinct top rows the old panels are orthogonal, and unequal types kill every bulk fiber. For a mixed pair the old panels cancel, and each bulk fiber vanishes unless the lower \(W\)-label equals the upper type. For distinct bottom rows the old contribution equals minus twice the dot product on the reserved native columns since \(BB^{\mathsf T}=bI\). If the rows differ in both \(W\)- and \(V\)-labels, every reserved fiber has zero dot product. This also kills each native bulk fiber of \(K\). The probability of an equality in either lower label is at most \(1/w+1/v+O(1/n)\).

On a good top row the full field coordinates before any deletion, at each fixed \(\alpha\), form the word
\[
 e(-1)^{\beta_{1:2}\cdot\alpha}
       (\chi(x-y)+\epsilon{\bf1}_{x=y})_{y\in\mathbb F_q}.
\]
Indeed the two entries of the chosen Spence pair agree up to the last step. Its plus or minus output depends only on the fixed outer indices, giving one \(\epsilon\) for the four copies. The overall sign \(e\) is independent of \(\alpha\) and \(y\). Each appended four-column word is the same two-bit Walsh word up to a sign. On a good bottom row the formula uses \(x=\tau(z)\), \(\epsilon=1\) and type \(\gamma\).

Distinct two-bit types cancel the entire residual. Their collision probability is \(1/4+o(1)\) for each pairing of the two row blocks. Independently of whether types agree, the chance of equal field labels is \(O(1/q+1/S+1/n)\) by the unrestricted uniform top label and the maximum bottom atom \(\lceil S/q\rceil/S\). These counts can first use independent rows and then discard the diagonal of probability \(O(1/n)\). For distinct field labels the inner product of two filled character words has absolute value at most three. The unfilled dot product is \(-1\), and the two filled positions each change it by a sign. Deleting or appending a position changes the dot product of one copy by at most one. The entire residual therefore has absolute value at most \(4(3+|\lambda|)\le76\) outside the discarded pairs.

When \(n\equiv4\pmod8\), the bound on the failure fraction is sharp for this assignment. Here \(q+\lambda=r/4\) is odd because \(r\equiv-n\pmod w\). For a typical pair with the same two-bit type, the other columns cancel, and the residual gives four times a sum of an odd number of signs. This is nonzero, so \(p_r=1/4+o(1)\) on that congruence class.

The [stopping rule](gram_pair_threshold.md#a-one-pair-target-for-a-distribution-on-full-sign-matrices) counts every nonzero inner product as a failure. The absolute bound alone cannot give the required mixed probability.
