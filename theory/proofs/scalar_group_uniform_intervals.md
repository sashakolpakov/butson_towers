# Near-full orthogonal sign rows in every long interval

Let \(r(n)\) be the maximum number of mutually orthogonal sign rows of
length \(n\). There are absolute constants \(C,H_0\) such that for every
real \(x\ge0\) and \(H\ge H_0\),
\[
 \#\left\{n\in[x,x+H]: n>0,\ 4\mid n,\quad
              r(n)<n\bigl(1-C(\log H)^{-1/80}\bigr)\right\}
       \ \le\ C H(\log H)^{-1/5}.                              \tag{1}
\]
The interval may lie arbitrarily far from the origin. The same exception
bound allows us to require a rational square of Gram \(nI_n\) with at
least \(n(1-C(\log H)^{-1/80})\) entire sign rows and as many entire
sign columns.

In fact, for each sufficiently large power of two \(Q\) one can mark at
most \(C Q(\log Q)^{-1/5}\) residue classes modulo \(Q\). In every
unmarked class \(a\equiv0\bmod4\), **every positive**
\(n\equiv a\bmod Q\) has the two conclusions above with \(Q\) in place
of \(H\). Thus for every fixed \(\epsilon>0\) the orders with
\(4\mid n\) and \(r(n)<(1-\epsilon)n\) have upper Banach density zero:
the supremum over locations of their proportion in an interval of
length \(H\) tends to zero. This also holds relative to any fixed
admissible residue class modulo a power of two, since its proportion
in every long interval tends uniformly to the reciprocal of its modulus.
The statements concern partial sign frames. They give no guarantee of a
full sign square with Gram \(nI_n\).

## A smaller order in the prescribed residue class

Write \(n=Qy\), where \(4\mid n\), \(Q\) is a power of two, and
\(y\) is real. There are absolute constants \(y_0,C_0\) such that for
every \(y\ge y_0\) the [scalar group construction](scalar_group_deficit.md)
supplies integers \(M,\ell\) with
\[
 \begin{gathered}
  4\mid M,\qquad M\equiv n\pmod Q,\qquad
  M/Q\asymp y^{63/68},\qquad M/Q\le y^{15/16},\\
  r(n)\ge\ell r(M),\qquad \ell M/n\ge1-C_0y^{-1/16}.
 \end{gathered}                                                  \tag{2}
\]
All constants are independent of \(Q\). In the same construction one
rational square of Gram \(nI_n\) has at least \(\ell r(M)\) entire sign
rows and columns.

To see the uniformity, take dyadic \(t\asymp y^{5/68}\),
\(g_0\asymp y^{39/68}\), fix \(\eta=1/200\), and put
\(K_0=\lceil y^{29/68+\eta}\rceil\).
For \(h_*=y/(t(g_0-K_0))\), take \(h=p+1\le h_*\) with \(p\) prime
and \(p\equiv3\bmod4\) from the short-interval estimate in the
scalar group proof. With
\[
              u_0=(g_0-K_0)(h_*-h)/h
\]
that argument gives \(h\asymp y^{24/68}\) and
\(u_0=O(y^{29/68+(24/68)\eta})=o(K_0)\).
These choices depend only on the real scale \(y\).
[Prime interval used for the scalar construction](scalar_group_deficit.md#parameters-for-every-sufficiently-large-multiple-of-four)

Now take the dyadic order \(g=Qg_0\) and set
\[
 a=\lfloor n/(th)\rfloor,\qquad c=(n-tah)/4,\qquad b=g-a-c .
\]
Here \(c\) is integral because \(4\mid n,t\); it satisfies
\(0\le c<th/4=O(y^{29/68})\). Since
\(n/(th)=Q(g_0-K_0+u_0)\), we have
\(g-a=Q(K_0-u_0)+O(1)\). Thus the three weights are nonnegative
uniformly in \(Q\). Write \(G=gh\), \(\ell=t-1\), and as in the
construction put \(d=tG-n\), \(M=G-d=n-\ell G\). Then
\[
 G\asymp Qy^{63/68},\qquad d=Qth(K_0-u_0)
       =O(Qy^{58/68+\eta})=o(G).
\]
In particular \(M\equiv n\bmod Q\), \(4\mid M\), and \(d\ge3\) for
all large \(y\). The number of rows lost when lifting \(M\) full
rows would be \(w=n-\ell M=M+\ell d=O(Qy^{63/68+\eta})\).
Our choice of \(\eta\) gives \(w/n=O(y^{-1/16})\). The group-row
construction and its rational completion with marked rows and columns
now give (2).

## Iteration and the exceptional classes

Let \(B=(\log Q)^{1/5}\), and take \(Q\) large enough that \(B\ge y_0\).
Start at any admissible \(n\), applying (2) while the current length
divided by \(Q\) exceeds \(B\). Each new length is smaller and has
the same residue modulo \(Q\). The terminal length \(m\) therefore
satisfies \(m\le QB\), including when no step was needed.

Put \(\rho=15/16\). Read backwards from the last scale on which a
step was taken. That scale exceeds \(B\); the scale \(j\) steps
earlier exceeds \(B^{\rho^{-j}}\). The total fractional loss from
all steps is bounded by
\[
 C_0\sum_{j\ge0} B^{-\rho^{-j}/16}=O(B^{-1/16}).
\]
Indeed \(\rho^{-j}\ge1+j(\rho^{-1}-1)\), which bounds the sum by a
geometric series. Multiplying (2) and using
\(\prod_i(1-e_i)\ge1-\sum_i e_i\) for \(0\le e_i\le1\) gives
\[
                 r(n)/n\ge (1-O(B^{-1/16}))\,r(m)/m .            \tag{3}
\]

Mark the residues of all admissible terminal lengths below \(\sqrt Q\).
On \([\sqrt Q,QB]\), mark the residues of those admissible lengths
where the [density-one theorem](scalar_group_density_one.md) with
exponent \(A=1\) fails to supply its rational square. Wherever the
theorem supplies this square at length \(m\), at least
\(m(1-1/\log m)\) full rows and columns consist of signs.
The lower range costs at most \(\sqrt Q\) classes. Covering the upper
range by dyadic intervals and summing their exceptional counts gives
\[
       O\!\left(\frac{QB}{(\log Q)^{2/5}}\right)
          =O\!\left(\frac{Q}{(\log Q)^{1/5}}\right)
\]
classes, since all relevant logarithms are comparable to \(\log Q\).
Marking a length excludes its entire residue class; coincident residues
can only decrease this count.

In an unmarked admissible class the terminal \(m\) satisfies
\(r(m)/m\ge1-2/\log Q\). Substitution into (3) gives the claimed
bound with \(B^{-1/16}=(\log Q)^{-1/80}\).
If any step was taken, apply the simultaneous rational conclusion of
(2) at the initial step, using the row bound of the rest of the chain
at its input. When no step was taken, the terminal rational square
already gives the result.

Finally choose the dyadic \(Q\) with \(H/2<Q\le H\). Each marked class
has at most three representatives in any closed interval of length
\(H\). Since \(\log Q=\log H+O(1)\), the bound for the marked classes
proves (1) uniformly in \(x\).
