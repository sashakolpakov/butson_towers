# A linear number of fully orthogonal rows and columns at every large order

There is an absolute \(c>0\) such that, for every sufficiently large multiple
of four \(n\), a single \(n\)-by-\(n\) sign matrix has at least \(cn\) rows
orthogonal to every other row and at least \(cn\) columns orthogonal to every
other column. The construction prescribes both sets of indices. Signs of
whole rows and columns can subsequently normalize a prescribed row and column.
Every other row or column has a failed pair within its own class for the
margins we choose.

The construction assigns the same number of ordinary indices to every class.
It then prescribes the row and column sum of each ordinary block. The same
integer determines both sums, so the two sets of orthogonality equations
have to hold simultaneously.

## Choosing the number of classes

Fix a sufficiently large power \(M=3^m\), put \(T=\exp(M^{1/5})\), and let
\(A=64(1+\lceil\log_2(16T)\rceil)\). In particular we can require
\(2000(1+A)^2<M\). All three numbers stay fixed as \(n\) grows. Choose the
integer \(a\) so that
\[
8MAT2^a\le n<16MAT2^a .
\]
We need a skew Hadamard order \(t\in[T,5T]\) with \(2^at\equiv n\bmod M\).
Write \(\rho=n2^{-a}\bmod M\). For some \(\ell\in\{1,2\}\), the residue
\(\rho\ell^{-1}-1\) is nonzero modulo three. Impose this residue modulo
\(M\) on \(p\), together with \(p\equiv3\bmod4\). The resulting class
is coprime to \(4M\). The Siegel–Walfisz theorem gives a prime in this class
in \([T,2T]\) for every sufficiently large \(M\), uniformly over the
classes, since \(4M\le(\log T)^6\) and the main term dominates the error.
Thus \(t=\ell(p+1)\) works. The Paley construction supplies a skew Hadamard
matrix \(H_t\), with one skew doubling when \(\ell=2\). In general, from a
skew Hadamard \(S\), the block rows \([S,S]\), \([-S^{\mathsf T},S^{\mathsf T}]\)
give a skew Hadamard of twice the order.
[Walfisz, Zur additiven Zahlentheorie II](https://doi.org/10.1007/BF01218882). [Paley, On orthogonal matrices](https://doi.org/10.1002/sapm1933121311)

Set \(k=2^at,\ q=(n-k)/M\), so \(q\in4\mathbb Z\), and \(A<q/k<16A\).
In particular \(k\ge n/(1+16MA)\). Fix a power of two \(s\in[5T,10T]\).
For all the orders under consideration \(a\) is large enough that
\(k=k_0st\) with \(k_0=2^a/s\) a sufficiently large power of two.
Put
\[
 q_0=8k\lfloor q/(8k)\rfloor,\qquad
 (q-q_0)/4=2w+\varepsilon,\quad 0\le w<k,\quad \varepsilon\in\{0,1\}.
\]
Expand \(w=st\beta+tu+v\) with \(0\le\beta<k_0,\ 0\le u<s,\ 0\le v<t\).
Form a list \(\mathcal B\) containing \(st\beta\) if nonzero,
\(t2^j\) for each set bit of \(u\), and \(2^j\) for each set bit of \(v\).
Occurrences are indexed separately. Then
\[
 q=q_0+8\sum_{b\in\mathcal B}b+4\varepsilon,\qquad
 |\mathcal B|\le1+\log_2 s+\lceil\log_2t\rceil.
\]

## Two libraries and their common crossing

Robinson's full orthogonal design of order \(k_0=2^h\) has type
\((1,1,1,1,2,2,4,4,\ldots,2^{h-2},2^{h-2})\). These weights sum to
\(k_0\) and their subset sums cover every integer between zero and \(k_0\).
Assign one variable \(x\) to a subset of weight \(\beta\), and another \(y\)
to its complement. The coefficients \(D_0,K_0\) have disjoint supports
covering the square, and \(xD_0+yK_0\) times its transpose equals
\((\beta x^2+(k_0-\beta)y^2)I\). The transpose identity holds as well.
In particular \(H_0=D_0+K_0\) is Hadamard.
[Robinson, Using product designs to construct orthogonal designs, Lemma 3.2](https://doi.org/10.1017/S0004972700023327)

Let \(H_s\) be the Walsh matrix and put
\(E_*=H_0\otimes H_s\otimes H_t\). Choose diagonal sign matrices \(L,R\)
so that \(E=L E_*R\) has its first row and column all plus.
Our two libraries \(W_C,W_R\), each of size \(k\times q\), start with
the \(k\) columns of \(E,E^{\mathsf T}\), respectively.
Their \(q\times k\) inclusion matrices \(Z_C,Z_R\) select these first
coordinates. Each remaining panel will be a Hadamard matrix of order \(k\),
apart from the rectangular filler at the end.

For each \(b\in\mathcal B\), on each axis \(\sigma=C,R\) we append two
Hadamard panels and define a \(q\times k\) matrix \(P_{\sigma,b}\) on
their coordinates. It takes their difference, so
\[
 W_\sigma P_{\sigma,b}=2D_{\sigma,b},\qquad
 D_{\sigma,b}D_{\sigma,b}^{\mathsf T}=bI .
\]
Each row of \(P_{\sigma,b}\) has at most one nonzero entry, a sign.
Each \(D_{\sigma,b}\) has entries in \(\{0,1,-1\}\). The distinguishing
condition on the pair of libraries is that
\[
 b^{-1}D_{C,b}^{\mathsf T}E D_{R,b}\quad\hbox{has all entries in }\{1,-1\}.
 \tag{1}
\]
Here are the panels, initially before the gauges \(L,R\).

- For \(b=st\beta>0\) let \(D=D_0\otimes H_s\otimes H_t\) and
  \(K=K_0\otimes H_s\otimes H_t\). Take the panels \(D+K,K-D\) on
  the column axis and their transposes on the row axis. The two difference
  halves are \(D,D^{\mathsf T}\). Indeed
  \(D_0^{\mathsf T}H_0D_0^{\mathsf T}=\beta(D_0-K_0)^{\mathsf T}\)
  by the design identities. The other tensor factors contribute
  \(sH_s^{\mathsf T},tH_t^{\mathsf T}\), proving (1).
- For \(b=tb'\) with \(b'\) a power of two dividing \(s\), factor
  \(E_*=E_{\rm out}\otimes F\), with \(F=H_{b'}\otimes H_t\).
  For \(b=b'\) use \(F=H_{b'}\), placing this Walsh factor last by
  a common permutation of the row and column coordinates. In either case
  the difference halves are \(I_{k/b}\otimes F,I_{k/b}\otimes F^{\mathsf T}\).
  For the former, take the panels \(S\otimes F,-S^{\mathsf T}\otimes F\)
  with \(S\) skew Hadamard of order \(k/b\). Replace \(F\) by
  \(F^{\mathsf T}\) for the latter. The needed orders \(k/b\) are dyadic
  or dyadic multiples of \(t\), available by skew doubling. Undo any common
  permutation when placing the panels. The matrix in (1) in the factored
  coordinates is \(E_{\rm out}\otimes F^{\mathsf T}\).

Premultiply the raw panels by \(L\) on the column axis and \(R\) on the
row axis. The gauges cancel out of (1). Append a fresh weight-one pair
on each axis *after* gauging, with difference half \(I_k\), using
\(S,-S^{\mathsf T}\) of order \(k\). This pair satisfies (1) with matrix
\(E\). Append a separate pair with difference half
\(I_4\otimes H_{k/4}\) on each axis, using a skew matrix of order four.
An \(H_{k/4}\) exists by tensoring \(H_t\) with a Walsh matrix.
This last pair supplies only a vector in the next section and needs no
condition (1). Column signs on each panel now make its first row all plus.
In the selectors \(P_{\sigma,b}\) reverse those individual column signs,
so all the displayed difference identities still hold. We denote the two
fresh occurrences by labels \(*\) and \(\dagger\), distinct from all labels
in \(\mathcal B\).

The libraries have used \(Jk\) columns with \(J=5+2|\mathcal B|\).
Their remaining width \(r=q-Jk\) is divisible by four and exceeds \(4k\)
by the choice of \(A\). For all sufficiently large \(r\), the almost-equal
three-primes theorem writes \(r/2-3=p_1+p_2+p_3\) with primes
\(p_i=(1+o(1))r/6\). Each \(2(p_i+1)\) is a Hadamard order by Paley's
constructions and doubling. These three orders sum to \(r\) and each
exceeds \(k\). Concatenate \(k\) rows from each matrix, and normalize the
first row by column signs. This rectangular sign filler has row Gram \(rI\).
Writing \(e_0\) for the first coordinate vector and \({\bf1}\) for the
all-ones vector of the indicated dimension, we now have
\[
 W_\sigma W_\sigma^{\mathsf T}=qI,\quad W_\sigma{\bf1}=qe_0,\quad
 W_\sigma Z_\sigma{\bf1}=ke_0 .
\]
On each axis the first crossing column is \({\bf1}\), so its coordinate
vector \(\delta_\sigma\) satisfies \(W_\sigma\delta_\sigma={\bf1}\).
[Matomäki, Maynard and Shao, Vinogradov's theorem with almost equal summands, Theorem 1.1](https://arxiv.org/pdf/1610.02017#page=1)

## Solving both ordinary block sum equations

We seek a \(q\times q\) odd integer matrix \(G\), with entries of absolute
value at most \(M\), such that
\[
 W_C G=-E W_R,\qquad G W_R^{\mathsf T}=-W_C^{\mathsf T} E. \tag{2}
\]
Rows of \(G\) index column classes, columns index row classes. Start with
\[
 G=-Z_C W_R-W_C^{\mathsf T} Z_R^{\mathsf T}
       +(q_0/k) Z_C E^{\mathsf T} Z_R^{\mathsf T}.
\]
Subtracting the desired right-hand sides gives the left and right residuals
\(-(q-q_0)Z_R^{\mathsf T}\) and \(-(q-q_0)Z_C\), respectively. For
each \(b\in\mathcal B\) abbreviate
\(U_\sigma=P_{\sigma,b}D_{\sigma,b}^{\mathsf T}/(2b)\), so
\(W_\sigma U_\sigma=I\). Add
\[
 \lambda\big(U_C Z_R^{\mathsf T}+Z_C U_R^{\mathsf T}
                    -U_C E U_R^{\mathsf T}\big),\quad \lambda=8b. \tag{3}
\]
Its left and right products are \(\lambda Z_R^{\mathsf T}\) and
\(\lambda Z_C\). The first two terms of (3) are four times signed
submatrices of the two difference halves, embedded with possible
repetitions. The last is minus twice the matrix (1) selected by
\(P_{C,b},P_{R,b}\). In particular all entries are even and each update
is bounded by ten entrywise.

If \(\varepsilon=1\), use (3) once more on the fresh pair \(*\), with
\(b=1,\lambda=4\). Its parity is the outer product of
\(P_{C,*}{\bf1}\) and \(P_{R,*}{\bf1}\) modulo two, since \(E\) is sign.
Add \(\eta_C\eta_R^{\mathsf T}\) with
\(\eta_\sigma=P_{\sigma,*}{\bf1}-2\delta_\sigma\).
These null vectors have the required parity and absolute entries at most
three. Equation (2) now holds, and the parity of \(G\) is
\(\alpha_C{\bf1}^{\mathsf T}+{\bf1}\alpha_R^{\mathsf T}\), where
\(\alpha_\sigma=Z_\sigma{\bf1}\).

It remains to adjust parity without changing (2).
For every pair, including the fresh pairs, put
\(y_{\sigma,b}=P_{\sigma,b}D_{\sigma,b}^{\mathsf T}e_0\).
Its entries have absolute value at most one and
\(W_\sigma y_{\sigma,b}=2b e_0\), taking \(b=k/4\) at \(\dagger\).
Define
\[
 h_\sigma=(q_0/k)y_{\sigma,\dagger}
              +2\sum_{b\in\mathcal B}y_{\sigma,b}
              +\varepsilon y_{\sigma,*}.
\]
Thus \(W_\sigma h_\sigma=(q/2)e_0\). The supports in this expression
are disjoint, so \(\|h_\sigma\|_\infty\le\max(q_0/k,2)\). Both
\(\xi_{\sigma,a}=\alpha_\sigma-2y_{\sigma,\dagger}\) and
\(\xi_{\sigma,1}={\bf1}-2h_\sigma\) lie in the integer kernel of
\(W_\sigma\). Add the three outer products
\[
 \xi_{C,1}\xi_{R,1}^{\mathsf T}
 +\xi_{C,a}\xi_{R,1}^{\mathsf T}
 +\xi_{C,1}\xi_{R,a}^{\mathsf T}.
\]
Every entry of the resulting \(G\) is odd and (2) still holds.
An entrywise bound for its absolute value is
\[
 2+16A+10|\mathcal B|+5+9+(1+32A)^2+6(1+32A)
 \;<\;2000(1+A)^2\;<\;M .
\]

## Filling the square

On each axis create \(q\) classes, each with \(M\) ordinary positions.
Give each of the first \(k\) classes one designated position as well.
A designated row \(i\) has entry \(W_C(i,c)\) throughout column class
\(c\). A designated column \(j\) has entry \(W_R(j,r)\) throughout
row class \(r\). The two prescriptions coincide at their crossing by
\(W_C Z_C=E,\ W_R Z_R=E^{\mathsf T}\). The Gram of designated rows is
\(M W_CW_C^{\mathsf T}+EE^{\mathsf T}=(Mq+k)I=nI\), and the corresponding
column calculation gives the same result.

Fill the ordinary \(M\times M\) part of block \((r,c)\) by a circulant
sign matrix with \((M+G_{c,r})/2\) plus entries in each row and column.
This number is an integer between zero and \(M\). Dotting an ordinary row
of class \(r\) with all designated rows now gives the \(r\)-th column of
\(E W_R+W_CG\). The analogous vector for an ordinary column of class \(c\)
is the \(c\)-th column of \(E^{\mathsf T}W_C+W_RG^{\mathsf T}\).
Both vanish by (2), proving the assertion with \(c=(1+16MA)^{-1}\).

This argument chooses a particular profile \(G\). It does not require a
bounded rounding error for every real vector in the kernel of a library,
the stronger property considered in [the multiscale construction](multiscale_anchors.md).

## What a diffusion preserving these block sums can reach

Start the ordinary block \((r,c)\) with every entry equal to \(G_{c,r}/M\).
It has the prescribed signed row and column sums. To round it continuously,
map its entries by \(x\mapsto(x+1)/2\), so its row and column sums are
integers. If fractional cells remain, every nonisolated vertex of their
bipartite row–column graph has degree at least two, by its integer sum.
Choose a simple cycle in this graph, put alternating signs on its edges,
and run a scalar Brownian motion in this direction until one of those
cells first reaches zero or one. The motion exits a bounded interval
almost surely, preserves the margins and fixes at least one new cell.
Continue along new cycles. After at most \(M^2\) stops the block is
binary. Perform this in all ordinary blocks and return to signed entries.
Every designated line remains orthogonal to every other line on its axis
along the path, including its sign endpoint.

The margins also determine how far *any* such endpoint can go. For a row
class \(r\), let \(u_r\) be the indicator of its \(M\) ordinary rows divided
by \(\sqrt M\). Write \(X\) for any square with these margins and designated
entries. On each designated column \(j\), the vector \(u_r^{\mathsf T}X\)
takes value \(\sqrt M W_R(j,r)\). On every ordinary column in class \(c\)
it takes value \(G_{c,r}/\sqrt M\). The Gram of these \(q\) vectors is
\[
 M W_R^{\mathsf T}W_R+G^{\mathsf T}G.
\]
The analogous column-class Gram is \(M W_C^{\mathsf T}W_C+GG^{\mathsf T}\).
Full orthogonality would require both matrices to equal \(nI_q\). In
fact each diagonal entry is at most \(Mk+q\,2000^2(1+A)^4\).
Dividing by \(n=Mq+k\) bounds the resulting ratio by
\(1/A+2000^2(1+A)^4/M=O(M^{-1/5})\), below \(1/2\) for our sufficiently
large fixed \(M\).

For an individual ordinary row \(i\) in class \(r\), the sum of its dot
products with the \(M\) ordinary rows in the same class is exactly
\(Mk+\sum_cG_{c,r}^2\). This follows by multiplying the constant column
sums above by the prescribed row sums of row \(i\). At a sign endpoint
its self-dot is \(n\), so at least one other row of the class fails to
be orthogonal to it. An odd class of size \(M\) therefore contains at
least \((M+1)/2\) failing unordered row pairs. The same proof works for
columns. The \(k\) designated lines on each axis are exactly its fully
orthogonal lines. For a uniform unordered pair on either axis, and hence
for a fair choice of axis, the failure probability satisfies
\[
 p\ \ge\ \frac{q(M+1)}{n(n-1)}
      =\frac{1+(q-k)/n}{n-1}>\frac1{n-1}.
\]
In particular, a process seeking the strict pair threshold from this
starting profile would have to change the individual block margins.

In this particular profile the rectangular filler even gives an explicit
nullspace. Let \(v\) be supported on the \(r=q-Jk\) filler labels of the
column library and satisfy \(W_Cv=0\). Then \({\bf1}^{\mathsf T}v=0\)
by the first row of \(W_C\). Every \(Z_C,P_{C,b},\delta_C\) has support
outside those labels. Inspection of (3) and the outer products in the parity
adjustments therefore gives \(G^{\mathsf T}v=0\). Assign value \(v_c\)
to each ordinary column of class \(c\) and zero to the designated columns.
Multiplication by \(X\) yields zero on designated rows because \(W_Cv=0\),
and on ordinary rows because \(G^{\mathsf T}v=0\). This embeds a space of
dimension \(r-k\) in the kernel of \(X\), since the filler alone has row
Gram \(rI\). It applies to the whole path and every filling with these
margins.


There is also a uniform positive lower bound on the fraction of failed
pairs for this specific formula. Write \(f=q-Jk\) for its filler width.
On the filler labels the profile submatrix \(G_{F,F}\) is the all-ones
matrix, because only the last all-ones-parity outer product contributes there.
The normalized ordinary class means on those labels thus compress \(X\)
to an \(f\times f\) all-ones matrix. Hence \(\|X\|_{\rm op}\ge f\).
At a sign endpoint the diagonal of \(XX^{\mathsf T}-nI\) vanishes and
each entry has absolute value at most \(n\). For large \(n\), the uniform
distinct-row failure probability therefore satisfies
\[
 p\ge\frac{\|XX^{\mathsf T}-nI\|_F^2}{n^3(n-1)}
   \ge\frac{(f^2-n)^2}{n^3(n-1)} .
\]
The column estimate is identical. Here \(f>4k\) and \(k\ge cn\), so
the lower bound stays positive as \(n\) grows.
