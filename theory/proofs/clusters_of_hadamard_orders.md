# Clusters of Hadamard orders

Write \(H(n)\) for the existence of a real Hadamard matrix of order \(n\). We study orders \(4m\) with \(m\) odd, so there are exactly two factors of two in the order. Fix a run length \(r\). Every sufficiently large interval \((X,X+X^{21/40}]\) contains \(r\) consecutive primes \(p\) with \(H(4p)\). The same interval contains \(r\) pairwise coprime composite indices in a window of bounded length, even when each index must have many distinct prime factors. We first prove both results on longer intervals by applying a theorem of Maynard directly. The last section proves the shorter bound.

## Consecutive prime indices

The short-interval paper and Miyamoto's theorem supply \(H(4p)\) for every prime \(p\) in a suitable progression whose modulus grows with the search range. These primes include long runs with no intervening ordinary primes.

**Theorem.** Fix \(r\ge2\), \(0<\delta<5/12\), an odd positive integer \(M\), and a reduced residue \(a\bmod M\). For every sufficiently large \(X\), uniformly in \(X^{7/12+\delta}\le H\le X\), the interval \((X,X+H]\) contains \(r\) consecutive primes \(p_j,\ldots,p_{j+r-1}\), each congruent to \(a\bmod M\), such that every \(H(4p_i)\) exists. Their span satisfies
\[
 p_{j+r-1}-p_j\ \ll_{r,\delta,M}\ Q(X),\qquad
 Q(X)=2^{\max(2,\,\lceil C3^{\log^*(2X)}\rceil)}
 \tag{1}
\]
for an absolute constant \(C\). In particular, their span is smaller than any fixed iterate of the logarithm of \(X\) for large \(X\). For some fixed \(k=k(r,\delta)\) and every \(\gamma>0\), there are \(\gg_{r,\delta,M,\gamma}H/(\log X)^{k+\gamma}\) pairwise disjoint such runs. All their orders can be taken outside the explicit seed families and completed-matrix products in the density appendix of *New Hadamard orders via multiplicative functions*, even after including the Scarpis orders.

Consecutivity refers to the full sequence of primes. The theorem leaves existence of \(H(4p)\) for a prescribed large prime open.

## A progression producing the exact order

Let \(T=\log_2 Q(X)\). The short-interval paper proves that for every positive odd \(u\le2X\), the least exponent \(e\) for which \(H(2^e u)\) exists satisfies \(e\le T\), for a suitable absolute \(C\). Doubling supplies every greater exponent. For any prime \(p\in(X,2X]\) with \(p\equiv1\bmod Q(X)\), applying this result to the odd part of \(p-1\) gives \(H(p-1)\). Miyamoto's theorem then gives \(H(4p)\). This argument needs the existence theorem for each odd part. A bound on gaps alone gives no matrix at the prescribed order \(p-1\). [Short-interval manuscript, Theorem 1](../../manuscripts/hadamard_orders_in_short_intervals.tex) · [Miyamoto, *A construction of Hadamard matrices*](https://www.sciencedirect.com/science/article/pii/0097316591900085)

Choose four distinct odd primes outside \(M\). In addition to \(p\equiv a\bmod M\), impose \(2p\equiv1\) at the first two primes and \(4p\equiv1\) at the other two. All four congruences are reduced. For example, if \(M=1\), the single class \(p\equiv443\bmod1155\) makes \(15\mid2p-1\) and \(77\mid4p-1\). Let \(M_0\) be the product of \(M\) and the four primes. The Chinese remainder theorem gives a reduced class \(c\bmod R\), where \(R=M_0Q(X)\), meeting these requirements and \(c\equiv1\bmod Q(X)\).

Each prime in the run also gives a block of three adjacent multiples of four. Doubling the matrix of order \(p-1\) twice gives \(H(4(p-1))\). On the other side, \(p\equiv1\bmod4\) gives a Paley conference matrix and hence \(H(2(p+1))\), which doubles to \(H(4(p+1))\). [Construction of the three orders](miyamoto_williamson_coverage.md#three-consecutive-admissible-orders)

## Forcing consecutivity

Maynard's Theorem 3.4 gives the following result. For fixed \(r\) and \(\eta>0\) there is a fixed \(k\) such that an admissible \(k\)-tuple \(A_i z+B_i\) has at least \(r\) prime values for \(\gg_{r,\eta} V/(\log Y)^k\) choices of \(z\in[Y,Y+V]\). The theorem is uniform over tuples with \(1\le A_i\ll(\log Y)^{1/\eta}\) and \(0\le B_i\ll Y\), for \(Y\) sufficiently large in terms of \(r,\eta\) and \(Y^{7/12+\eta}\le V\le Y\). This uniformity allows the slope to change as \(X\) varies. Take \(\eta=\delta/2\). [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)

Put \(P=\prod_{\ell\le k,\,\ell\ {\rm prime}}\ell\) and designate the \(k\) offsets
\[
 d_i=iRP\quad(0\le i<k),\qquad L=(k-1)RP .
\]
For every other integer \(h\in[0,L]\), choose a distinct prime \(\ell_h>L\). The prime number theorem permits all these primes to be \(\ll L\log(2L)\). Prescribe \(N\equiv c\bmod R\) and \(N\equiv-h\bmod\ell_h\) for all such \(h\). The moduli are pairwise coprime, so \(N=Sz+b\) with \(S=R\prod_h\ell_h\) and \(0<b<S\). Every undesignated \(N+h\) in the range under consideration exceeds its assigned prime divisor and is composite. We have
\[
 L\ll_{r,\delta,M} Q(X),\qquad
 \log S=O(L\log(2L))=o(\log\log X).
\]
Indeed \(Q(X)\) grows more slowly than every fixed iterated logarithm, by the estimate following the short-interval theorem. Thus \(S=(\log X)^{o(1)}\).

The forms \(Sz+b+d_i\) are admissible. At every prime dividing \(R\), all values reduce to the nonzero class of \(c\). At \(\ell_h\), their residues \(d_i-h\) are nonzero since \(0<|d_i-h|\le L<\ell_h\). At a prime \(\ell\le k\) outside \(S\), all \(d_i\) are zero modulo \(\ell\), so only one residue of \(z\) is forbidden. A prime \(\ell>k\) outside \(S\) has at most \(k\) forbidden residues.

Set \(Y=\lceil(X+1-b)/S\rceil\) and \(V=\lfloor H/(2S)\rfloor\). Every window \([Sz+b,Sz+b+L]\) for \(Y\le z\le Y+V\) lies in \((X,X+H]\) for large \(X\), since \(H\) dominates \(S+L\). We have \(Y\sim X/S\), and \(Y^{7/12+\eta}\le V\le Y\) follows from \(H\ge X^{7/12+\delta}\) and \(S=(\log X)^{o(1)}\). The common slope \(S\) satisfies Maynard's bound and all intercepts are \(O(S+L)=o(Y)\).

Maynard's theorem gives \(\gg H/[S(\log X)^k]\) successful \(z\). Every prime in the corresponding window is at a designated offset, hence congruent to \(c\bmod R\) and eligible for \(H(4p)\). The first \(r\) are consecutive ordinary primes. The windows are pairwise disjoint because \(S>L\). Since \(S\le(\log X)^\gamma\) eventually for every fixed \(\gamma>0\), this proves the multiplicity and span estimates. For the use of congruences to force consecutivity in a fixed progression, see [Banks, Freiberg and Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003).

## Comparison with the earlier manuscript

Every nontrivial product or doubling of seed orders \(4u\) in the earlier manuscript has two-adic valuation at least three. An order \(4p\) with \(p\) odd can thus occur in this closure only as a seed. We check the explicit list in its density appendix.

- The two possible Paley parameters, \(4p-1\) and \(2p-1\), each have at least two distinct prime divisors by construction.
- The two families from the fixed design at \(631\) have orders divisible by \(631\), excluding every \(4p\) with \(p>631\).
- The plain Turyn–Spence seed \(2(q+1)q^s\), for a prime power \(q\equiv1\bmod4\), would require \(q=2p-1\) at \(s=0\). At \(s\ge1\) it would require the prime \(p\) to equal the composite \((q+1)q^s/2\).
- A finite list of additional seeds and a fixed finite collection of geometric seed families with ratios greater than one supply \(O(\log X)\) orders up to \(8X\). Removing each disjoint window containing an index of such an order loses at most \(O(\log X)\) runs, negligible in the theorem's range.

If the Scarpis seeds \(q(q+1)\) for odd prime powers \(q\) are included, equality with \(4p\) forces \(q=p=3\), since \(q\) is an odd divisor greater than one of \(4p\). The exclusions concern these specified rules. [Density appendix and leaf bound](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) · [Scarpis orders](scarpis_extension.md)

For fixed \(\delta,M,a\), there is consequently a single window length \(Q(X)^2\) for which the maximum run length in every interval of the stated size tends to infinity. For each fixed \(r\) the implicit constant in (1) is eventually smaller than \(Q(X)\). This deduction gives no rate for the increase in run length.

## Finding a run and certifying its orders

For fixed \(r,\delta\), there is a randomized algorithm that finds \(r\) consecutive primes in the stated interval and returns a proof of \(H(4p)\) for each one. Its expected cost on sufficiently large integer inputs \(X,H\) is
\[
                 \exp\!\bigl(O_{r,\delta}(\sqrt{\log X\,\log\log X})\bigr)
\]
bit operations. All accepted outputs can be checked without knowing how large \(X\) has to be for the time bound.

Draw an integer uniformly from \((X,X+H]\). If it is prime, test successive integers for primality until \(r\) primes have appeared, up to a distance \(D=\lceil\log_2 X\rceil\) and within the given interval. Restart if the scan falls short or if a prime found in it is not \(1\bmod4\). For each prime \(p\) in a surviving run, write \(p-1=2^v u\) with \(u\) odd. Construct an exact packet for \(u\) and read its log-width \(w\). Accept the run if \(w\le v\) at every prime. The certificate consists of the primes, the packets, and the \(v-w\) doublings at each prime. The packet identities give \(H(p-1)\), and Miyamoto then gives \(H(4p)\). A verifier checks the integer dimensions at each packet operation and tests primality throughout the reported span. Both the packet trees and these checks have size or running time polynomial in \(\log X\). [Exact-packet algorithm and size bound](constructing_short_interval_orders.md) · [Agrawal, Kayal and Saxena, deterministic primality testing](https://annals.math.princeton.edu/2004/160-2/p12)

To bound the search time, increase the absolute constant in \(Q(X)\) to cover the algorithm's worst possible log-width. Each of the disjoint runs counted above supplies a starting integer that succeeds for every choice made by the packet algorithm. Its span is at most \(D\) for large \(X\). The success probability per draw is therefore \(\gg(\log X)^{-k-\gamma}\). A draw calls the packet algorithm at most \(r\) times. The expected cost of a draw, multiplied by the reciprocal success probability, gives the asserted bound by independence between successive draws. The same proof works if \(D\) is any fixed iterate of the base-two logarithm, rounded up, since (1) is smaller than each such iterate. If the initial class and exclusions in the theorem are desired, check the four fixed congruences and the residue modulo \(M\) at every prime, and discard the listed finite and geometric seeds. These checks preserve the counted starting points.

One can also compute a scan limit of size \(2^{O(3^{\log^*X})}\) within the same time bound. Let \(t\) be the bit length of \(2X\) and \(b=130+\lceil\sqrt{t\lceil\log_2(2t)\rceil}\rceil\). For every \(n<2^b\) compute the least packet log-width in the two-operation construction. Start at \(d(1)=1\). For \(n=2uv\) the candidate is \(\max(d(u),d(v))\), and for \(n=2u+v\) it is \(1+d(u)+d(v)\). Take the minimum over positive inputs and retain a minimizing pair. All inputs are smaller than \(n\), so filling the table takes \(2^{O(b)}\) bit operations. If \(B\) is the largest entry, the packet-width theorem in the short-interval manuscript gives \(B=O(3^{\log^*X})\).

Use this table for all targets with at most \(b\) bits. The larger weak targets use a single smooth split from the exact-packet algorithm. All factor groups fit in the table and hence have exact length at log-width at most \(B\). Above the finite threshold for the three-summand theorem all the required products fit their length allowances. Since \(b\) tends to infinity, this holds for all larger targets once \(X\) is sufficiently large. Thus a weak packet needs log-width at most \(3B+2\). The two low-bit steps use at most twice this log-width, the exact log-width of a small residue, and four further doublings of the width. The resulting explicit bound is \(E=7B+8\). Repeat the progression proof with modulus \(2^E\), using these table-assisted packets when checking a candidate run. A scan limit of \(\min(\lceil\log_2 X\rceil,(1+\log^* X)2^E)\) eventually exceeds the span bound, including its fixed multiplicative constant. Exhaustive enumeration and the elementary packet handle finite inputs in the same way as in the exact-packet algorithm. Its tree-size estimate also applies to the minimizing pairs stored in the table. [Packet-width bound](../../manuscripts/hadamard_orders_in_short_intervals.tex) · [Exact-length steps and tree-size estimate](constructing_short_interval_orders.md)

## Pairwise coprime composite indices in bounded intervals

The span can be bounded independently of \(X\) if the odd indices are allowed to be composite. We can also prescribe how many distinct prime factors each index must have and keep all of those factors large.

**Theorem.** Fix integers \(r\ge2\), \(s\ge1\), \(A\ge1\), and \(0<\delta<5/12\). There are constants \(L_0=L_0(r,s,A,\delta)\) and \(k=k(r,\delta)\) with the following property. For every \(\gamma>0\), every sufficiently large \(X\), and every \(X^{7/12+\delta}\le H\le X\), the interval \((X,X+H]\) contains \(\gg_{r,s,A,\delta,\gamma}H/(\log X)^{k+\gamma}\) disjoint windows of length \(L_0\). Each window contains \(r\) pairwise coprime odd composite integers \(m\) such that \(H(4m)\) exists. Each \(m\) has at least \(s\) distinct prime factors, and every prime divisor of \(m\) is \(1\bmod 2^A\). The orders can all be taken outside the earlier manuscript's named sources and completed-matrix products, even after including the Scarpis orders, any fixed finite list of extra seeds and any fixed finite collection of geometric seed families.

### Multipliers with many prime factors

Put \(\eta=\delta/2\), and take \(k\) from Maynard's Theorem 3.4 for \(r,\eta\). Let \(I\) consist of \(k\) consecutive integers starting at \(\max(2,A)\). Write \(J=5^s\) and set
\[
             g_i=2^{2^iJ},\qquad b_i=g_i+1\qquad(i\in I).
\]
The \(b_i\) are fixed odd integers. For \(i<j\), we have \(g_j=g_i^{2^{j-i}}\equiv1\bmod b_i\). Thus \(\gcd(b_i,b_j)=1\).

To count prime factors of \(b_i\), put \(x=2^{2^i}\), so \(x\equiv1\bmod5\). Factor
\[
 x^{5^s}+1=(x+1)\prod_{j=1}^{s}
    (y_j^4-y_j^3+y_j^2-y_j+1),\qquad y_j=x^{5^{j-1}}.
\]
Each factor exceeds one. A prime dividing an earlier factor has \(y_j\equiv-1\) when it reaches a later factor, since \(y_j+1\) is the product of all the preceding factors. That later factor is therefore \(5\) modulo the prime. The prime \(5\) does not divide \(x^{5^s}+1\), so the displayed factors are pairwise coprime. This gives at least \(s+1\) distinct prime factors of \(b_i\). Moreover, for every prime \(\ell\mid b_i\) we have \(2^{2^iJ}\equiv-1\bmod\ell\). The order of \(2\bmod\ell\) divides \(2^{i+1}J\) and does not divide \(2^iJ\), so \(2^{i+1}\mid\ell-1\).

Each \(b_i\) supplies the four sequences used in the matrix construction. For a real polynomial \(U\), write \(U^*(z)=U(z^{-1})\). Start with \(U=V=1\). From a pair of sign polynomials of length \(d\) satisfying \(UU^*+VV^*=2d\), the polynomials \(U+z^dV\) and \(U-z^dV\) form a sign pair of length \(2d\) whose squared norms sum to \(4d\). Iteration gives a binary Golay pair \(U,V\) of length \(g=g_i\). Take the four length-\(g+1\) sequences with polynomials
\[
 T_1=(U+V)/2,\qquad T_2=(U-V)/2,\qquad T_3=z^g,\qquad T_4=0.
\]
At each position below \(g\), exactly one of \(T_1,T_2\) has a sign. At position \(g\) the sign belongs to \(T_3\). Their squared norms sum to \((UU^*+VV^*)/2+1=g+1\). These are the two defining conditions for \(T\)-sequences, which allow a component to vanish. Evaluating the polynomials at the cyclic shift of order \(b_i\) gives four circulant \(T\)-matrices \(C_j\) with disjoint supports covering the square and \(\sum_j C_j C_j^{\mathsf T}=b_iI\). [Definition of \(T\)-sequences and their orthogonal designs](https://documents.uow.edu.au/~jennie/WEBPDF/175_1992.pdf#page=21)

### Finding the varying prime factors

Use the symmetric bound from the short-interval paper and put
\[
 E_{\rm sym}=\left\lceil 2^{C_{\rm sym}3^{\log^*(2X)}}\right\rceil,\qquad
 Q_{\rm sym}=2^{E_{\rm sym}+1},
\]
where \(C_{\rm sym}\) is the absolute constant in the symmetric bound. For a prime \(p\le2X\) with \(p\equiv1\bmod Q_{\rm sym}\), apply the bound to the odd part of \((p-1)/2\) and double to obtain a symmetric real Hadamard matrix at that half-order. This is also a symmetric quaternary Hadamard matrix. Miyamoto's Williamson-type construction therefore gives a quadruple of order \(p\). Substitution into the Cooper–Wallis orthogonal design from the \(T\)-matrices at \(b_i\) gives \(H(4b_i p)\). Also \(Q_{\rm sym}=(\log X)^{o(1)}\), since \(3^{\log^*(2X)}=o(\log^{(3)}X)\) implies \(E_{\rm sym}=o(\log\log X)\). Here \(\log^{(3)}\) denotes three successive logarithms. [Symmetric order bound](../../manuscripts/hadamard_orders_in_short_intervals.tex) · [Miyamoto's construction](https://doi.org/10.1016/0097-3165(91)90008-5) · [Seberry and Yamada, Corollary 29(ii)](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf#page=24) · [Williamson-type block identities](miyamoto_williamson_coverage.md#the-matrix-input-and-its-symmetry) · [Cooper and Wallis, Theorem 3](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/construction-for-hadamard-arrays/8842ACA441F6CBF1272F7D4B58E84D11)

Let \(b_-=\min_i b_i\), \(b_+=\max_i b_i\), and \(L_0=b_+-b_-\). Write \(B=\prod_i b_i\) and let \(D\) be the product of the distinct primes dividing the differences \(b_j-b_i\) for \(i<j\). We shall take the common translate \(N\) to be a multiple of
\[
                         C_X=631DBQ_{\rm sym} .
\]
Then \(m_i=N+b_i=b_i(1+N/b_i)\), and the cofactor \(1+N/b_i\) is \(1\bmod Q_{\rm sym}\). Any prime shared by \(m_i,m_j\) would divide their difference and hence \(D\). It would then divide \(N,b_i,b_j\), contrary to the coprimality of the multipliers.

We can exclude direct Paley constructions at every divisor of \(m_i=b_ip_i\) that contains its growing prime \(p_i\). Each such divisor is \(dp_i\) for some \(d\mid b_i\), once \(p_i>b_+\). For every \(i\), every \(d\mid b_i\), and each \(c\in\{2,4\}\), choose two distinct primes and impose at both of them
\[
                         cd(N+b_i)\equiv b_i .
\]
Choose the primes for different congruences to be distinct, greater than \(4b_+^2+b_+\), and coprime to \(631DB\). Then \(cdp_i-1\) has at least two distinct prime divisors. The number of congruences depends only on the fixed multipliers. If \(F\) is the product of the chosen primes, the Chinese remainder theorem gives \(N=C_X(Fz+t_0)\) with \(0\le t_0<F\).

Consider the \(k\) affine forms
\[
                 p_i(z)=1+(C_X/b_i)(Fz+t_0).
\]
They have distinct positive slopes. At a prime \(\ell\nmid F\), choose \(z\) with \(Fz+t_0\equiv0\bmod\ell\). This makes every form \(1\bmod\ell\), including at all primes \(\ell\le k\). At a prime \(\lambda\mid F\) assigned to \(i,c,d\), the residue of \(cd(N+b_j)\) is \(b_i+cd(b_j-b_i)\). This integer is odd and has absolute value below \(\lambda\). Since \(\lambda\nmid cdb_j\), every \(p_j(z)\) is nonzero there. The tuple is admissible.

Put \(S=C_XF\),
\(Y=\lceil(X+1-C_Xt_0-b_-)/S\rceil\) and \(V=\lfloor H/(2S)\rfloor\). For \(Y\le z\le Y+V\), the whole window \([N+b_-,N+b_+]\) lies in \((X,X+H]\) for large \(X\). Its first possible start is at most \(X+1+S\), and \(S+L_0=o(H)\). Distinct windows are disjoint since \(S>L_0\). We have \(S=(\log X)^{o(1)}\), \(Y\sim X/S\) and \(Y^{7/12+\eta}\le V\le Y\). Every slope is at most \(S\), and every intercept is nonnegative and \(O(S)\). Maynard's theorem gives at least \(r\) prime values for \(\gg V/(\log Y)^k\) distinct \(z\), which is \(\gg H/(\log X)^{k+\gamma}\) for any fixed \(\gamma>0\). Each successful cofactor \(p_i\) exceeds \(b_+\) for large \(X\) and is at most \(2X\). It adds one new prime divisor to \(m_i\). All remaining prime divisors divide \(b_i\), and \(2^A\mid Q_{\rm sym}\) eventually. This proves the factor and span assertions. [Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)

### Comparison with the earlier orders

Since \(m_i\) is odd, a nontrivial completed-matrix product or doubling of the earlier seeds cannot have order \(4m_i\). The congruences modulo the primes dividing \(F\) exclude both direct Paley parameters \(2m_i-1\) and \(4m_i-1\), as well as \(2p_i-1\) and \(4p_i-1\) at the growing prime cofactor. The two fixed-\(631\) families give orders divisible by \(631\). Here \(N\equiv0\bmod631\) and \(631\nmid b_i\). Indeed \(631\equiv7\bmod8\), so \(2\) is a square modulo \(631\) and has odd order dividing \(315\). No power of \(2\) is \(-1\bmod631\).

A plain seed with field size \(q\equiv1\bmod4\) would require \(m_i=q^e(q+1)/2\). At \(e=0\) this would make \(2m_i-1\) a prime power. At \(e\ge1\), let \(\ell\) be the prime below \(q\). If \(\ell\mid b_i\), then \(q^e\mid b_i\) since \(p_i>b_+\). In that case \(m_i\le b_+(b_++1)/2\). Otherwise \(\ell=p_i\), and \(p_i\) occurs in \(m_i\) exactly once. It follows that \(q=p_i\), \(e=1\), and \(p_i+1=2b_i\), again impossible for large \(X\).

Every prime divisor of \(m_i\) is \(1\bmod4\) for large \(X\), since \(i\ge2\) and \(4\mid Q_{\rm sym}\). A Scarpis order \(q(q+1)=4m_i\) with odd \(q\) would require \(q\mid m_i\) and \(q\equiv3\bmod4\), which is impossible. A fixed finite list of extra orders and a fixed finite collection of geometric seed families account for \(O(\log X)\) orders through \(8X\). Discarding every window containing an index from these lists costs at most \(O(\log X)\) windows by disjointness. [Earlier source list and product rules](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) · [Scarpis orders](scarpis_extension.md)

In particular, fix \(\delta\) and let \(f(X)\) be any function tending to infinity, however slowly. In every sufficiently large interval of the stated size one can select a window of length at most \(f(X)\) in which both the number of certified composite indices and the minimum number of distinct prime factors among them tend to infinity. To see this, apply the theorem with \(r=s=A=j\) for each \(j\ge2\). Beyond a threshold \(X_j\), it applies and \(f(X)\ge L_0(j,j,j,\delta)\) for all \(X\ge X_j\). Choose the thresholds increasing and unbounded, and use the largest \(j\) with \(X_j\le X\). The indices are still pairwise coprime, and even their least prime factor tends to infinity. No rate for \(j\) is required.

## Shortening the ambient interval

**Theorem.** Write \(\theta=21/40\). Fix \(r\ge2\) and \(B\ge0\). For every sufficiently large \(X\) and
\[
                 X^\theta/(\log X)^B\le H\le X ,
\]
the conclusions about the prime and composite indices above both hold in \((X,X+H]\). For some \(K'\) depending only on \(r\), each construction gives \(\gg H/(\log X)^{K'}\) disjoint windows. The implicit constant and starting threshold can depend on the prescribed congruence, factor conditions and \(B\). The prime runs retain the span bound (1). The composite windows have fixed length. The earlier-source exclusions and the expected time bound for finding a prime run still hold.

The sieve has to work with coefficients varying with \(X\). Alweiss and Luo state their prime-cluster theorem for a fixed tuple. The estimate below derives the uniformity we need from their prime distribution bound. It gives a weaker power of the logarithm in the count than Maynard's direct theorem on the longer intervals.

### Uniform estimate for linear forms

**Lemma.** Put \(\theta=21/40\). For each fixed \(r\ge2\) there are integers \(k,K\) depending only on \(r\) with the following property. Fix \(B\ge0\) and take \(Y\) sufficiently large in terms of \(r,B\). Suppose
\[
 Y^\theta/(\log Y)^B\le V\le Y/3,\qquad D_0=\lfloor\log\log\log Y\rfloor .
\]
Let \(L_i(n)=a_i n+b_i\) be an admissible tuple of \(k\) integral linear forms. Assume \(1\le a_i\le D_0\), \(|b_i|\le D_0\), and \(0<|a_i b_j-a_j b_i|\le D_0\) for all \(i\ne j\). For \(\gg_{r,B} V/(\log Y)^K\) integers \(n\in(Y,Y+V]\), at least \(r\) of the \(L_i(n)\) are prime. The bound is uniform over these tuples.

**Proof.** Let \(\epsilon_0>0\) be the absolute constant in Alweiss and Luo's Theorem 2.3(iii). Take \(\kappa=\min(\epsilon_0/8,\theta/8)\), \(R=Y^\kappa\) and \(W=\prod_{p\le D_0}p\). Then \(W\ll(\log\log Y)^2\). Admissibility gives a class \(v\bmod W\) on which every form is coprime to \(W\). Use the weights of Maynard's Proposition 4.1 on that class. For a fixed smooth real function \(F\) supported on \(\{\boldsymbol t\ge0:\sum t_i\le1\}\), they are \(w_n=(\sum_{d_i\mid L_i(n)}\lambda_{\boldsymbol d})^2\), zero off the class. A nonzero coefficient has squarefree \(\prod d_i\le R\) coprime to \(W\), and \(\max |\lambda_{\boldsymbol d}|\ll_{F,k}(\log R)^k\). Write \(I=\int F^2\) and \(J_m=\int(\int F\,dt_m)^2\,d\boldsymbol t_{\ne m}\), over the corresponding unit cubes with \(F\) extended by zero. The choice of \(k,F\) is made below. [Maynard, Proposition 4.1 and Lemma 5.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p07-p.pdf#page=9)

For tuples \(\boldsymbol d,\boldsymbol e\), put \(D=\prod_i[d_i,e_i]\). The congruences contribute precisely when the coordinatewise least common multiples are pairwise coprime. Indeed, a prime outside \(W\) divides no slope and no determinant, so the roots of different forms are distinct modulo that prime. A compatible pair specifies one residue class modulo \(WD\), with \(D\le R^2\) squarefree. Put \(T=(\phi(W)/W)\log R\). The two pure divisor sums over compatible pairs are
\[
 \sum'\frac{\lambda_{\boldsymbol d}\lambda_{\boldsymbol e}}{D}
       =T^k(I+o(1)),\qquad
 \sum'_{d_m=e_m=1}\frac{\lambda_{\boldsymbol d}\lambda_{\boldsymbol e}}{\phi(D)}
       =T^{k+1}(J_m+o(1)).
\]
These are the sums in the proofs of Alweiss and Luo's Propositions 3.1–3.2. After the congruences have been removed they contain no coefficients of the forms. Maynard evaluates them with precisely this growing cutoff in §§5–6. The common-prime errors are relative \(O_{k,F}(1/D_0)\) on the displayed scales, and the smooth summation errors tend to zero since \(\log D_0=o(\log R)\). Each congruence count has rounding error at most one. There are at most \((3k)^{\omega(D)}\) compatible assignments per \(D\), since each prime selects a coordinate and occurs on the left, the right, or both. Thus the total rounding error is \(\ll R^2(\log Y)^{O_k(1)}\). It follows that \(S_1=\sum w_n=(V/W)T^k(I+o(1))\), with the sum over \((Y,Y+V]\). [Maynard, §§5–6, in particular Lemmas 6.2–6.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p07-p.pdf#page=18) · [Alweiss and Luo, §3](https://arxiv.org/pdf/1707.05437#page=9)

Fix \(m\) and write \(a=a_m\). Let \(y=L_m(Y+V)\), \(x=\lceil y\rceil+1\), \(h=aV\) and \(z=\max(h,x^\theta)\). Then \(x\asymp aY\), \(x/2\le y<x\) and \(z/h\ll(\log Y)^B+1\). Apply Alweiss and Luo's Theorem 2.3 at scale \(x\), with its prime minorant \(\rho\). By (ii), the mean \(\nu\) of \(\rho\) over the comparison interval of length \(x\exp(-3(\log x)^{1/3})\) ending at \(y\) is at least \(c/\log Y\) for an absolute \(c>0\). It is also \(O(1/\log Y)\), by (i) and the prime number theorem with its classical error on that comparison interval. For primes \(L_m(n)\) we may restrict the weights to \(d_m=1\), since \(L_m(n)>R\). The resulting square is nonnegative at every \(n\), so replacing the prime indicator by \(\rho\) gives a lower bound.

A compatible pair with \(d_m=e_m=1\) now gives a reduced class modulo \(q=aWD\) for \(L_m(n)\). Primes in \(W\) are excluded by the choice of \(v\); every prime in \(D\) selects a different form's root. All primes of \(a\) divide \(W\), giving \(\phi(q)=a\phi(W)\phi(D)\). Its main term is therefore \(h\nu/\phi(q)=V\nu/[\phi(W)\phi(D)]\).

For clarity, write \(E_q\) for the supremum over reduced classes of the absolute discrepancy for this **particular** \(y,h\) against \(h\nu/\phi(q)\). Theorem 2.3(iii) bounds \(\sum_{q\le aWR^2}E_q\ll_A z/(\log x)^A\) for every fixed \(A\). Indeed \(aWR^2\le x^{\epsilon_0}\le z x^{-\theta+\epsilon_0}\), and the theorem takes the maximum over every length up to \(z\). Only \(z\) must exceed \(x^\theta\). Also \(E_q\ll h/\phi(q)\) for these moduli, since \(q\le h\) and \(|\rho|\ll1\) on the intervals used. For the latter point, the summands defining the signed minorant in §5 satisfy both a fixed divisor bound and a support condition that every prime factor is at least \(x^{2\delta-1}\) for a fixed \(\delta>0.524\). The total number of prime factors with multiplicity on that support is bounded, hence so is the divisor function. These properties are given in Definition 1 following (5.1). [Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8) · [Definition 1 and the minorant](https://arxiv.org/pdf/1707.05437#page=17)

Using the coefficient and multiplicity bounds, the error in the weighted prime sum is at most a constant times
\[
 (\log R)^{2k}
 \left(\sum_{D\le R^2}^{*}
       \frac{(3k)^{2\omega(D)}V}{\phi(W)\phi(D)}\right)^{1/2}
 \left(\sum_{q\le aWR^2} E_q\right)^{1/2}.
\]
Here the star restricts to squarefree \(D\) coprime to \(W\). This is Cauchy–Schwarz applied to \(\sum_D(3k)^{\omega(D)} E_{aWD}\), as in (3.2). The first sum is \(\ll V(\log Y)^{O_k(1)}\) by its Euler product. The second is \(\ll_A aV(\log Y)^{B-A}\). Thus the error is \(O_{k,B,L}(V/(\log Y)^L)\) for any fixed \(L\), uniformly over the slopes. Combining this with the second pure divisor sum yields
\[
 \frac{\sum_n\sum_{m=1}^k {\bf1}_{\mathbb P}(L_m(n))w_n}{S_1}
 \ \ge\ c\kappa\,\frac{\sum_m J_m}{I}+o(1).
\]
Choose \(k\) sufficiently large and a fixed smooth \(F\) with \(I>0\) so that the right-hand main term exceeds \(r+1\). Maynard's Proposition 4.3 bounds the supremum of \(\sum J_m/I\) below by \(\log k-2\log\log k-2\) for large \(k\), and the proof of Proposition 4.2 gives smooth approximants. Neither choice uses \(B\). If \(G\) denotes the set of \(n\) with at least \(r\) prime values, subtraction of \((r-1)S_1\) gives \(\sum_{n\in G}w_n\gg S_1\). [Maynard, Propositions 4.2–4.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p07-p.pdf#page=10) · [Alweiss and Luo, (3.2)–(3.3)](https://arxiv.org/pdf/1707.05437#page=12)

Finally expand \(w_n^2\) into four coefficient tuples and take absolute values. The union of their prime factors has squarefree product \(d\le R^4\le V\). There are at most \(C_k^{\omega(d)}\) assignments for a given \(d\), with \(C_k=2^{4k}\). Each compatible assignment selects a single class modulo \(d\), containing at most \(V/d+1\le2V/d\) integers. Hence
\[
 \sum_n w_n^2\ll_{F,k} V(\log Y)^{4k}
     \prod_{p\le R^4}(1+C_k/p)
 \ll_{F,k} V(\log Y)^{4k+C_k}.
\]
Since \(W\ll(\log\log Y)^2\), we have \(S_1\gg V\) for all sufficiently large \(Y\). Cauchy–Schwarz on \(G\) proves the lemma with \(K=4k+2^{4k}\). The increased exponent in this count allows us to discard the weights without any assumption on the least prime factors of the remaining forms.

### Applying the estimate to the two constructions

Use the tuple size \(k\) from the lemma in each of the two congruence constructions. In each case \(Y\sim X/S\). Take \(V=\lfloor H/(4S)\rfloor\), so that the windows are still contained in the original interval and \(V\le Y/3\). For the prime runs the spacing \(Q(X)\) is smaller than every fixed iterated logarithm of \(X\). This property persists for \(S=\exp(O(Q\log(2Q)))\). Indeed one may apply the estimate for \(Q\) two logarithms further down the iteration. For the composite construction the same reasoning applies to its modulus \(Q_{\rm sym}\), with all other factors in \(S\) fixed. Both the slopes and the intercepts of the two tuples are \(O(S)\), so their absolute values and their nonzero pairwise determinants, which are \(O(S^2)\), are eventually below \(\lfloor\log\log\log Y\rfloor\).

As \(S=(\log X)^{o(1)}\), the hypothesis on \(H\) gives \(V\ge Y^\theta/(\log Y)^{B+2}\) for large \(X\). The lemma therefore gives \(\gg V/(\log Y)^K\gg H/(\log X)^{K+1}\) successful windows in either construction. Each excluded finite or geometric seed list costs only \(O(\log X)\) windows. The prime and composite arguments already excluded Scarpis individually. This proves the theorem with \(K'=K+1\). The randomized prime-run search only used a lower bound by a fixed negative power of the logarithm on the proportion of successful starts, which also follows from this count.
