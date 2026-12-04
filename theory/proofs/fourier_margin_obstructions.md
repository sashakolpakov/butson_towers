# A first-moment obstruction to prescribed residue sums

The Fourier construction needs four words whose powers add to the prescribed
value on a set of roots. One possible approach is to choose their residue
sums on each grid and then fit each word separately. Even for one word,
small integral residue sums can be incompatible with binary entries on the
given interval.

For a subset \(A\subseteq\{0,\ldots,m-1\}\), let \(c_{q,j}\) count its
members congruent to \(j\bmod q\). If \(A\) is the set of positive entries
of a sign word, the signed margin in class \(j\) is \(2c_{q,j}-n_{q,j}\),
where \(n_{q,j}\) is the number of available sites in that class.
The same first moment must account for every modulus:
\[
      M(A)=\sum_{a\in A}a
           \equiv \sum_{j=0}^{q-1} j c_{q,j}\pmod q.
\]
For two \(k\)-element subsets of the interval,
\[
                   |M(A)-M(A')|\le k(m-k)\le m^2/4.             \tag{1}
\]
The first bound is sharp. The bottom \(k\) sites and the top \(k\) sites
attain it.

## One unit transfer on one grid

Fix an integer \(B\ge3\) and a prime \(B/2<p\le B\). Set
\[
 L_-=\operatorname{lcm}\{q:1\le q\le B,\ q\ne p\},\qquad
 h=L_-\bmod p,\qquad D=\sum_{d=1}^B\varphi(d).
\]
Here \(h\ne0\), since \(p\) has no other multiple in the list. Let \(H\)
be the least power of two at least \(B\). Start with the sign word
\(s_j=(-1)^{\lfloor j/H\rfloor}\) on the given interval. Each residue
class of step \(q\le B\) has signed sum of magnitude at most \(2H\).
Indeed its positions modulo \(2H\) form a coset modulo
\(\gcd(q,2H)\), which divides \(H\). Translation by \(H\) pairs the
two signs within each full period, and the unfinished period has length
at most \(2H\).

At modulus \(p\) take one positive count from class zero and put it
in class \(h\). Keep the other counts. All signed margins now have
magnitude at most \(2H+2\) and the required class parity. They lie
strictly inside the individual capacities if
\(\lfloor m/B\rfloor>2H+2\).

These counts also satisfy the simultaneous **integer** margin equations
on the same interval whenever \(m\ge D\). To see this, form
\(V_B(x)=\prod_{d=1}^B\Phi_d(x)\) and divide \(x^{L_-}-1\) by the
monic polynomial \(V_B\). The remainder has integral coefficients and
degree below \(D\). Its coefficients add zero on every residue class
of every \(q\ne p\) on the list, since \(x^q-1\) divides both
\(V_B\) and \(x^{L_-}-1\). Modulo \(x^p-1\) the remainder is
\(x^h-1\). Adding it to the original indicator polynomial realizes
all the new counts with integer coefficients on the same \(m\) sites.

A binary realization would have the original number \(k\) of positive
sites. The change of its first moment would be divisible by \(L_-\)
and congruent to \(h\ne0\bmod p\). Its magnitude would therefore be at
least \(L_-\), contradicting (1) whenever
\[
                           k(m-k)<L_- .
\]
In particular, \(m<2\sqrt{L_-}\) suffices to exclude a binary word.
The exponential scale follows from
\(\log L_-=\log\operatorname{lcm}(1,\ldots,B)-\log p=(1+o(1))B\).
For each fixed \(0<\epsilon<1/2\), lengths
\(m=\lfloor\exp((1/2-\epsilon)B)\rfloor\) therefore give examples for
all sufficiently large \(B\). The same obstruction applies to a switch
confined to a shorter interval, since translation preserves the
difference of first moments for sets of the same size.
[Prime number theorem in its log-lcm form](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/LSeries/WeakPNT.html#Nat.isEquivalent_log_lcmUpto_id)

For a numerical check take \(B=p=19\), \(H=32\), and \(m=2048\).
Here \(L_-=12{,}252{,}240\), \(h=14\), and \(k=1024\). The signed
margins at classes \(0,14\bmod19\) change from \(0,0\) to \(-2,2\).
Every signed margin in the new list has magnitude at most six. The
largest possible first-moment change is \(1{,}048{,}576\).

## A switch on the same exponential scale

There are two binary words whose positive counts differ by just one transfer
\(0\to r\bmod p\), for any \(1\le r<p\), on an interval of length
\(\exp((1/2+o(1))B)\). This specifies the difference of the two words and
allows us to choose their entries on the switch.

Let \(W\) be the product of the maximal powers in \(L_-\) of the primes
at most \(\sqrt B\). Then \(\log W\le\sqrt B\log B=o(B)\). Divide the
remaining primes of \(L_-\) between two groups, putting each new factor
in the group with smaller product. The final group products have ratio
at most \(B\). Multiply both products by \(W\) to obtain \(P,Q\).
Each \(q\le B\) other than \(p\) divides \(P\) or \(Q\), since it
contains at most one prime greater than \(\sqrt B\). Also
\(\max(P,Q)\le\sqrt{BWL_-}\) and \(p\nmid PQ\).

Choose multiples \(P'\le pP,\ Q'\le pQ\) of the respective periods with
\(P'\equiv r,\ Q'\equiv1\bmod p\). The polynomial
\[
           (x^{P'}-1)(1+x+\cdots+x^{Q'-1})
\]
is the difference of two translated interval indicators. For \(q\mid P\)
its first factor vanishes modulo \(x^q-1\). For \(q\mid Q\) its second
factor has constant residue sums, so the translated interval again gives
zero difference. On the \(p\)-grid the second factor is one plus a
constant multiple of \(1+x+\cdots+x^{p-1}\). The product therefore
reduces to \(x^r-1\). Taking the positive and negative coefficient
supports gives equal-size subsets on at most \(P'+Q'\) consecutive
sites. Together with (1), this determines the exponential scale of
the shortest isolated transfer.

The construction excludes a specified family of margins. The four
words in the Fourier problem can choose their margins jointly, so its
power equations may admit other choices at the same length.
[Fourier interpolation theorem](fixed_fourier_interpolation.md)
