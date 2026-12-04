# An interval of zero correlations at every sufficiently large even half-length

Let \(h=2t\), \(m=2h+1\), and \(b=\lfloor t/32\rfloor=\lfloor h/64\rfloor\). For all
sufficiently large \(t\) there is a word of length \(m\) on signed
coordinate vectors of \(\mathbb Z^4\) with squared total norm \(m\)
and scalar periodic correlations satisfying
\[
   4\mid R(s)\quad(1\le s\le h),\qquad
   R(s)=0\quad(h-b\le s\le h).
\]
The four coordinates have disjoint supports covering the cycle. The
correlations at negative shifts follow by reflection. This is an exact
window of linearly many lags at the prescribed length. A Hadamard
matrix from these words requires zero at the remaining lags as well.

## Clearing both ends of the longer block

Use a long block \(B_0,\dots,B_h\) on two axes, with endpoints \(+1\)
on distinct axes, and a short block \(X_0,\dots,X_{h-1}\) on a third
axis. Their concatenation has length \(m\). We use the folded mask
criterion from the [even-half construction](cyclic_four_lift_even.md).
In its notation \(P_i\) is the interior axis bit and \(\rho_i\) the
sign difference between positions \(i,h-i\). Both masks are symmetric
on \(C_h\) and vanish at \(0,t\).

Put \(d=\lfloor t/15\rfloor\). In \(C_t\) remove all positions within
distance \(b\) of the seven centers
\[
              cd,\qquad c\in\{-4,-3,-1,0,1,3,4\},
\]
and let \(p\) be the indicator of the remaining positions. For large
\(t\), \(2b<d\) since \(1/16<1/15\). The intervals of radius \(b\)
at centers \(cd\), \(-7\le c\le7\), are pairwise disjoint: the
distance between successive centers is \(d\), and the remaining gap
around the cycle is \(t-14d\ge d\).
Let \(S\) indicate the four positions \(\pm d,\pm3d\). In
\(\mathbb F_2[C_t]\), \(w=pS\) is the indicator of the eight intervals
of radius \(b\) at \(\pm2d,\pm5d,\pm6d,\pm7d\). Indeed the all-one
word times \(S\) vanishes, and the ordinary integer sums of one of
\(-4,-3,-1,0,1,3,4\) and one of \(-3,-1,1,3\) have odd multiplicity
precisely at \(-7,-6,-5,-2,2,5,6,7\). Thickening every center
convolves this identity with an interval.

Lift \(p\) periodically to \(P\) on \(C_{2t}\). Define \(K=w\)
periodically on the support of \(P\); on its complement put \(K=1\)
at the four signed positions \(\pm d,\pm3d\) of \(C_{2t}\).
Adding the two halves of \(K\) gives \(S\) on \(C_t\), and \(w\) is
supported where \(p=1\). Hence \(PK=w=P\odot K\) on \(C_{2t}\),
where \(\odot\) is coordinatewise multiplication and \(w\) denotes its
periodic lift. Since \(P^2=0\) and \(|P|\) is even, \(\rho=P+K\)
satisfies the folded criterion
\[
    P\rho+P\odot\rho=P^2+P+|P|J .
\]
The two long-block axes have respectively \(7(2b+1)-3\) and \(8(2b+1)\)
aligned interior reflection pairs. The first count omits the fixed
positions \(0,t\) and the two opposed pairs at \(\pm d,\pm3d\).

## Choosing signs and verifying the window

Write \(q_i=(-1)^{a(i)}\), where \(a(i)\) counts adjacent pairs
of ones in the binary expansion of \(i\), including overlaps. Give
the long block sign \(q_i\) at positions \(i,h-i\) for
\(1\le i\le b\). All these positions lie on the first axis and
\(\rho_i=0\). The endpoint has sign \(q_0=1\). The short-block
ends take the signs
\[
       X_i=\operatorname{sgn}(B_i),\qquad
       X_{h-1-i}=-\operatorname{sgn}(B_{h-1-i})
                   \quad(0\le i<b).
\]
Their total is \(\sum_{i=0}^{b-1}(q_i-q_{i+1})=q_0-q_b\), of
absolute value at most two. For \(s=h-j\) with \(0\le j\le b\), the
long aperiodic correlation has \(j+1\) edges. Its last edge ends at
the second-axis endpoint \(B_h\) and starts on the first axis, so it
contributes zero. The other \(j\) edges cancel term for term with the
\(j\) short-block edges at the same indices. There are no other
cyclic contributions because the two blocks use disjoint axes and
the complementary displacement exceeds the available internal lengths.

For the remaining lags use the prefix parity
\[
 S(j)=(h-j+C_B(j))/2\bmod2\quad(0<j<h),\qquad S(0)=S(h)=0 .
\]
The folded criterion gives \(S(j)=S(h-j)\); the short-block reflection
differences are \(S(i)+S(i+1)\). The exact cancellation just shown
therefore ensures compatibility with the independently prescribed
short-block ends. Changing the orientation of the long pair \(j,h-j\)
toggles just \(S(j)\) among \(1,\ldots,t-1\). This follows because
interior edge changes occur in reflected pairs and exactly one
matching endpoint edge changes at lag \(j\). Let
\(L=\lceil\sqrt m/2\rceil+3\). Outside the window, orient long pairs
to make \(S(b+1),\ldots,S(b+L)\) all zero. This leaves at least \(L-1\)
freely signable aligned short pairs away from the prescribed ends.

By the three-square theorem \(m=x^2+y^2+z^2\) with \(x,y\) even and
\(z\) odd. Assign \(x\) to the short block. Change the sign of \(z\)
to match the available residue modulo four on the second long axis
(one positive endpoint), and use the free center sign to match \(y\)
on the first (one positive endpoint and the center). At most \(b+L\)
long pairs on either axis were reserved. At the boundary the \(b\)
fixed pairs contribute \(2\sum_{i=1}^b q_i=O(\sqrt b)\) on the
first axis, by the prefix estimate below. The next \(L\) pairs
contribute at most \(2L\) in absolute value on each axis. Thus each
remaining sum has magnitude \(O(\sqrt m)\). Each axis started with
at least \(14b\) aligned pairs and has at least \(13b-L\) left.
These pairs can attain each integer in the required residue class
between minus and plus twice their number. Their orientations
preserve the reserved prefix parities.

Finally the short-block sum has the residue \(x\bmod4\), since all lag
congruences give squared total norm \(m\bmod8\) and the two long sums
are now exactly \(y,z\). Each free aligned short pair contributes
\(+2\) or \(-2\). After subtracting the fixed boundary sum from
\(x\), the absolute value is at most \(\sqrt m+2\), within the
capacity of the \(L-1\) reserved pairs. Assigning all available
aligned pairs now gives the exact sum \(x\).

## Why the boundary signs matter

For a word with all nonzero-lag correlations zero, let \(D_a\)
be cyclic convolution by its entries on axis \(a\). The correlation
identity gives \(\sum_a D_a^*D_a=mI\). Every submatrix of every
\(D_a\) must therefore have operator norm at most \(\sqrt m\).
A run of \(r\) consecutive positive entries on the same axis yields
an all-ones submatrix on \(u=\lfloor(r+1)/2\rfloor\) consecutive
rows and \(v=\lceil(r+1)/2\rceil\) consecutive columns. Its
\(u+v-1=r\) diagonals belong to the run. Its norm \(\sqrt{uv}\)
would exceed the allowed norm for our linear-size boundary at large
\(m\).

For the chosen signs put \(P_1=Q_1=1\) and, for dyadic \(n\), put
\[
 P_{2n}=P_n+z^nQ_n,\qquad Q_{2n}=P_n-z^nQ_n .
\]
The coefficients of \(P_n\) are \(q_0,\ldots,q_{n-1}\). Indeed
prepending a leading binary one to a fixed-width index introduces
one adjacent pair precisely when its previous leading bit was one.
Thus the upper half of \(P_{2n}\) has the signs of \(P_n\) with
its upper half negated, which is \(Q_n\) for \(n\ge2\). The
initial pair gives \(P_2=1+z\), \(Q_2=1-z\).
On the unit circle the recursion gives
\( |P_n|^2+|Q_n|^2=2n\).
Take \(n\) to be the least power of two at least \(b+1\). Any
ordinary Toeplitz submatrix whose diagonals all lie in the prescribed
prefix coincides with a submatrix of convolution by the *full*
polynomial \(P_n\) on \(\ell^2(\mathbb Z)\). Fourier transformation
bounds its norm by \(\sup_{|z|=1}|P_n(z)|\le\sqrt{2n}<2\sqrt{b+1}\).
Reflection, a global sign change and taking subintervals preserve
this bound for the three other boundary stretches. Since
\(b=\lfloor h/64\rfloor\), each of these local bounds is below
\(\sqrt m\) for large \(m\).

To bound the margin, decompose the prefix of length \(b+1\) into
aligned dyadic intervals of distinct lengths in descending order.
Repeated bisection in the same recursion identifies each length-\(s\)
block with a signed copy of \(P_s\) or \(Q_s\). At \(z=1\) this gives
\[
 \left|\sum_{i=0}^{b}q_i\right|
 \le \frac{\sqrt{2(b+1)}}{1-2^{-1/2}}.
\]

## What solving every lag would require

Write \(N(f)=f(z)f(z^{-1})\). In the present even-half model
let \(U,V\) be the ternary words of length \(h+1\) recording the
two long-block axes. At each position exactly one is a sign. The
short block is the binary word \(X\) of length \(h\). Since the
blocks use disjoint axes, vanishing of every nonzero periodic lag
is equivalent to \(N(U)+N(V)+N(X)=2h+1\) as Laurent polynomials.
Setting \(A=U+V\) and \(B=U-V\) gives binary words and
\[
             N(A)+N(B)+2N(X)=4h+2 .
\]
Conversely any binary solution recovers the disjoint long axes as
\((A+B)/2,(A-B)/2\). Thus before fixing a mask, the exact
three-axis problem is precisely the part of the classical base
sequence problem \(BS(h+1,h)\) in which the two short sequences
coincide. Allowing two disjoint short axes gives the full base
sequence problem by the same change of variables on the short block.
[Đoković, *Classification of base sequences*](https://arxiv.org/html/1002.1414)

In the [odd-half model](cyclic_four_lift.md) there is a singleton
on a fourth axis, and \(X,U,V\) all have length \(h\). The singleton
contributes only at lag zero. The corresponding identity is
\(2N(X)+N(U+V)+N(U-V)=4h\). Appending opposite signs to two copies
of \(X\) turns them into the long binary words \(X+z^h,X-z^h\).
Their norms sum to \(2N(X)+2\). The resulting quadruple is exactly
a normal base sequence in \(NS(h)\), where the first \(h\) entries
of the two long words agree. Conversely the lag-\(h\) equation
forces their final signs to be opposite. Dropping those signs and
recovering the two ternary axes reverses the construction. This
equivalence concerns unrestricted axis masks within that block
shape. In particular the exact odd-half model fails already at
\(h=17,21,23,27,31,33\) by the published classifications. Those
exclusions concern normal sequences at the listed lengths and leave
Hadamard existence at the corresponding orders untouched.
[Đoković, *A new Yang number and consequences*, §1](https://arxiv.org/html/1007.5434)

The [generator](../code/cyclic_four_lift_even.py) takes an explicit
window length and recomputes the Gram data from the signed word.

~~~sh
python -m theory.code.cyclic_four_lift_even 2000 --window 31 --seed 7
./scripts/run_tests.sh theory/tests/test_cyclic_four_lift_even.py
~~~
