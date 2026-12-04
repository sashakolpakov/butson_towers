# Choosing deleted groups that pass the contrast-lattice test

At a relative-density-one set of orders divisible by four, the prescribed
row construction admits a deletion of exactly \(d\) groups for which
every nonzero vector of its contrast lattice has squared norm greater
than \(w/k\), where \(k=\ell d\) and \(w=M+k\). For any fixed \(C>0\)
the parameters can also make this minimum exceed \((\log n)^C\).
For every fixed \(D_0>0\), the random choice of groups described below
attains this bound with probability at least \(1-n^{-D_0}\) at each
covered order, for all sufficiently large \(n\).
These orders retain the near-full orthogonal sign rows and the compatible
tail frame. The lattice minimum is one necessary condition for their
completion. The integer matrix and congruence equations for the full
square remain open. [One-sided completion criterion](scalar_group_one_wing.md#an-integer-criterion-for-the-full-sign-square) · [Compatible tail frame](scalar_group_compatible_tail.md)

## Integer relations supplied by the two coefficients

Use the [scalar group construction](scalar_group_deficit.md). It has
\(G=gh\) row groups labelled \((i,x)\in[g]\times[h]\). The order-\(g\)
orthogonal design has coefficients \(U,W\) of respective positive weights
\(a,c\). Write \(H_h\) for the symmetric Hadamard matrix at order \(h\).
Let \(L_0\) be the integer vectors of length \(\ell=t-1\) with sum zero.
On this space \(F=S/2\), where \(S\) is the normalized symmetric
Hadamard core of order \(\ell\), is integral, symmetric, and satisfies
\(F^2=(t/4)I\). Integrality follows by applying \(S/2\) to a difference
of two coordinate vectors. Write \(b_0=n/4=(t/4)ah+c\).

The full contrast map on \(\mathbb Z^G\otimes L_0\) is
\[
       \Phi=(U\otimes H_h)\otimes F-(W\otimes I_h)\otimes I.
\]
Indeed this is \(X/2\) on contrasts, since the constant inner blocks
of \(X\) vanish there. For \(D\subseteq[g]\times[h]\), the contrast
lattice \(\Lambda_D\) is the projection of the integer image of \(\Phi\)
onto the rows in \(D\). When evaluating an inner product, extend a
vector \(\lambda\in\Lambda_D\) by zero off \(D\), writing
\(\lambda_{ix}\in L_0\) for each group.

For \(z\in\mathbb Z^g\) and \(\xi\in\mathbb Z^h\), put
\[
       u=(Uz)\otimes\xi,\qquad v=(Wz)\otimes H_h\xi .
\]
For every \(y\in L_0\) one has
\[
       \Phi^{\mathsf T}(v\otimes y-hu\otimes Fy)
                   =-b_0 z\otimes H_h\xi\otimes y.              \tag{1}
\]
The two mixed terms cancel by \(U^{\mathsf T}W+W^{\mathsf T}U=0\).
The other two terms have coefficients \(-c\) and \(-ha(t/4)\).
Whenever \(u,v\) are supported on \(D\), (1) shows that the vector
\[
        A=\sum_{i,x}v_{ix}\lambda_{ix}-hF\sum_{i,x}u_{ix}\lambda_{ix}
                                                               \tag{2}
\]
has \(\langle A,y\rangle\in b_0\mathbb Z\) for all \(y\in L_0\).
In particular its coordinates are congruent modulo \(b_0\). They sum
to zero, so if all their differences have magnitude less than \(b_0\),
then \(A=0\).

## Choosing exactly \(d\) groups

Let \(\tau\ge1\) be an integer, the proposed bound on squared length,
and put \(s=\lceil C_1(\tau+1)^2\log n\rceil\) for a sufficiently
large absolute constant \(C_1\). The following argument applies along
any parameter sequence with
\[
 \begin{gathered}
 a\ge g/2,\quad c\ge1,\quad d=o(gh),\quad
 sc h=o(d),\quad h^2=o(d),\quad d/g\gg s,\\
 h>\tau,\qquad (h+2)\tau<b_0,\qquad 4c\tau<b_0 .
 \end{gathered}                                                  \tag{3}
\]
Here the constant in \(d/g\gg s\) may be taken sufficiently large.
The schedules below have \(d/(gs)\to\infty\).

We first choose columns which detect short integer vectors. If \(A_0\)
is a square ternary matrix of order \(N\) with row Gram \(a_0I\) and
\(a_0\ge N/2\), an integer vector \(v\ne0\) of support at most \(r\)
has at least \(a_0/r\) nonzero entries in \(A_0^{\mathsf T}v\).
Its squared norm is \(a_0\|v\|^2\), while each squared entry is at
most \(r\|v\|^2\). Uniformly sampling \(s\) distinct columns thus
misses a given vector of support at most \(\tau+1\) with probability
at most \(\exp(-s/(2(\tau+1)))\). The number of such nonzero vectors
with entries bounded by \(2\tau+1\) is at most
\((C_2 N(\tau+1))^{\tau+1}\) for an absolute \(C_2\).
The union bound gives a set of \(s\) columns detecting every one, for
\(N\le n,\ \tau\le n\). Increasing \(C_1\) in terms of \(D_0\)
makes the failure probability at most \(n^{-D_0}/2\), since the
logarithm of the vector count is at most \(3(\tau+1)\log n\) for
large \(n\). If \(s>N\), take all columns instead.

Apply this to \(U\) to choose the outer column set \(E\), of size at
most \(s\). Let \(T_0\) be the union of the supports of the columns
\(W[:,b]\), \(b\in E\), so \(|T_0|\le sc\). Choose an inner set
\(V\subseteq[h]\) of size \(p=\lfloor d/(2g)\rfloor\) that detects
the same class of short integer vectors for \(H_h\). This is possible
since \(s\le p<h\) eventually. Choose \(T\supseteq T_0\) of size
\[
                    j=\left\lceil\frac{d-gp}{h-p}\right\rceil .
\]
Here \(p=o(h)\), \(j\sim d/(2h)=o(g)\), and (3) gives
\(|T_0|+h=o(j)\). Begin with
\(([g]\times V)\cup(T\times[h])\), of size \(gp+j(h-p)\). Its excess
over \(d\) is less than \(h-p\). Remove one point \((i,y_i)\) from
each of that many distinct rows \(i\in T\setminus T_0\), with
\(y_i\notin V\). This gives exactly \(d\) labels. Every row in \(T_0\)
is complete, and every row in \(T\) has at most one missing label.
For the probability statement, sample \(E\) uniformly without
replacement (or take all columns if \(s>g\)), and independently
take \(V\) uniformly among the \(p\)-element sets. Since \(p\ge s\)
on this schedule, the same failure bound applies to \(V\). All the
remaining choices can use fixed label order. A union bound for the
two sampled sets gives the asserted probability.

## Excluding every short contrast

Suppose \(\lambda\in\Lambda_D\) has \(\|\lambda\|^2\le\tau\). Its total
sum of absolute entries is at most \(\tau\), since its entries are
integers. In (2) take \(z=e_b\), \(b\in E\), and \(\xi=e_x\), \(x\in V\).
Both \(u,v\) are supported on \(D\). The first sum in (2) has each
entry bounded by \(\tau\) and the second, before multiplication by
\(hF\), has total absolute entries at most \(\tau\). As the entries of
\(F=S/2\) have magnitude \(1/2\), coordinate differences in (2) are
at most \((h+2)\tau<b_0\). Thus (2) vanishes. Its second term is
divisible by \(h\) in each coordinate and \(h>\tau\). Both terms
vanish separately. Inverting \(F\) gives
\(\sum_i U_{ib}\lambda_{ix}=0\). For each physical coordinate this
is an outer vector of support at most \(\tau\) annihilated by all
sampled columns. The choice of \(E\) forces \(\lambda_{ix}=0\) for
all \(i\in[g],\ x\in V\).

Fix \(i\in T\). Now take \(z=W^{\mathsf T}e_i\), so \(Wz=ce_i\).
For every \(\xi\) supported on \(V\), \(u\) is supported on a part
of \(D\) where \(\lambda\) already vanishes. If row \(i\) is complete,
take each \(\xi=e_x\) for \(x\in V\). If that row is missing \(y_i\),
fix \(x_0\in V\) and take for each \(x\in V\)
\[
          \xi=H_h[y_i,x_0]e_x-H_h[y_i,x]e_{x_0}.
\]
Then \((H_h\xi)_{y_i}=0\), so \(v\) is supported on \(D\) as well.
In both cases \(\|H_h\xi\|_\infty\le2\). The coordinate differences
in (2) are at most \(4c\tau<b_0\), so
\(\sum_y (H_h\xi)_y\lambda_{iy}=0\), using \(c>0\).

For each physical coordinate let \(f(y)\) be the corresponding
entry of \(\lambda_{iy}\). On a complete row the last equations say
that \((H_h^{\mathsf T}f)|_V=0\), so \(f=0\) by the choice of \(V\).
On a row with a missing label they give
\[
       (H_h^{\mathsf T}f)|_V=\gamma H_h[y_i,V],\qquad
       \gamma=H_h[y_i,x_0](H_h^{\mathsf T}f)_{x_0}\in\mathbb Z,
       \qquad |\gamma|\le\tau.
\]
Thus the sampled columns annihilate \(f-\gamma e_{y_i}\), whose
support is at most \(\tau+1\) and whose entries are bounded by
\(2\tau\). The choice of \(V\) gives \(f=\gamma e_{y_i}\). Its value
at \(y_i\) is zero by extension off \(D\), hence \(f=0\) here too.
This proves \(\lambda=0\) and therefore \(\min_{0\ne x\in\Lambda_D}
\|x\|^2>\tau\).

## Parameters at almost every admissible order

On \([X,2X]\) put \(L=\log X\), fix the desired deficit exponent
\(A>0\), set \(a_*=A+2\), and fix \(J>0\). The compatible-tail
construction uses \(\ell\asymp L^{a_*}\), \(t=\ell+1\) and a dyadic
\(g\asymp X^{1/2}L^\eta\). Its two prime intervals give
\[
 h\asymp X^{1/2}L^{-a_*-\eta},\quad d\asymp X L^{-2a_*-J},
 \quad M\asymp w\asymp X L^{-a_*},\quad w/k\asymp L^J.
\]
We may ensure \(1\le c\le th/4\). If the original remainder \(c\)
is zero, decrease \(a\) by one, set \(c=th/4\), and decrease \(b\)
by \(th/4-1\). This preserves both \(a+b+c=g\) and \(n=tah+4c\).
The weight \(b\) was of order \(g L^{-2a_*-J}\gg th\) for the choices
of \(\eta\) below. Also \(a\sim g\).

Take \(\tau=\lceil\max((\log n)^C,w/k)\rceil\) and
\(C_*=\max(C,J)\). Then \(s=O(L^{2C_*+1})\), and
\[
            sch/d=O(L^{2C_*+1+a_*+J-2\eta}).
\]
It suffices to take
\[
        \eta>\max\big(a_*+J/2,\ (2C_*+1+a_*+J)/2\big).
\]
Indeed \(h^2/d\asymp L^{J-2\eta}=o(1)\), while \(d/g\) exceeds
every fixed power of \(L\). The three bounds involving \(h,c,b_0\)
in (3) follow from \(h=X^{1/2+o(1)}\), \(c=O(X^{1/2+o(1)})\),
and \(b_0\asymp X\). For \(J=C=2\), the existing choice
\(\eta=a_*+4\) already suffices.

Increasing \(\eta\) by a fixed amount preserves the counting proof.
The short prime interval and its location both scale by the same
factor \(L^{-\Delta\eta}\). The modulus remains \(X^{1/2+o(1)}\)
with the same radical since \(g\) is dyadic. The interval lengths in
the fixed-tail sieve still satisfy \((B/g)/(B/(\ell g))=\ell\),
where \(B=X/L^{2a_*+J}\). Thus the two smaller frames are available
on the relative-density-one set proved there. Choosing the deleted
groups does not change either smaller order. To meet the mixed-pair
stopping rule, one still needs a full sign square on which both axes
are tested. The lattice bound supplies no success probability for
the remaining completion equations. [Density estimate](scalar_group_density_one.md) · [Tail-length sieve](scalar_group_compatible_tail.md) · [Mixed-pair stopping rule](gram_pair_threshold.md)
