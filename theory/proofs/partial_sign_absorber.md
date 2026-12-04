# Correcting all column inner products with a fixed number of sign rows

Let \(t\ge2\) and \(C\ge1\). Let \(E\) be a symmetric \(t\)-by-\(t\)
matrix with zero diagonal and off-diagonal entries in \(4\mathbb Z\).
Suppose
\[
                 \|E\|_{\rm op}\le Ct,\qquad
                 \max_{i,j}|E_{ij}|\le Ct^{3/4}.
\]
There is a sign matrix \(Y\) with exactly \(R=3(t-1)P^2\) rows and
\[
               Y^{\mathsf T}Y=RI_t+E,\qquad
               P=2^{\lceil\log_2(16(C+1)\sqrt t)\rceil}.
\]
In particular \(R=O_C(t^2)\), is divisible by four, and can be
reserved before \(E\) is known. The second hypothesis follows from
\(\max |E_{ij}|\le C\sqrt{t\log n}\) whenever \(t\ge(\log n)^2\).

The construction treats one column \(i\) at a time. Its block of rows
contributes \(E_{ij}\) to the inner product with column \(j>i\) and
zero with \(j<i\). All pairs avoiding \(i\) are orthogonal in that
block. Stacking the blocks for \(i=1,\ldots,t-1\) gives the claimed
Gram matrix.

Fix \(i\). Write \(e_j=E_{ij}\) for \(j>i\) and \(e_j=0\) for
\(j<i\). Truncating \(e_j/P\) toward zero gives
\[
                 e_j=P a_j+r_j,\qquad
                 |r_j|<P,\quad r_j\in4\mathbb Z .
\]
Here \(P\) is divisible by four. Since \(\sum e_j^2\le C^2t^2\),
\[
 \sum a_j^2\le t/256,\qquad \max |a_j|\le t^{1/4}/16.
\]

## Assigning the multiples of \(P\)

Put \(k=\log_2 P\), and use all pairs
\((x,y)\in\mathbb F_2^k\times\mathbb F_2^k\) as row positions.
Choose a map \(\pi:\mathbb F_2^k\to\mathbb F_2^k\), and put
\(f(x,y)=(-1)^{x\cdot\pi(y)}\) in column \(i\). All other columns
will be distinct Walsh characters up to sign. They are pairwise
orthogonal. A character indexed by \((p,q)\) has inner product with
\(f\) equal to
\[
                     P\sum_{y:\,\pi(y)=p}(-1)^{q\cdot y}.
\]

For a positive integer \(a\) occurring among the \(|a_j|\), let
\(d_a\) be its multiplicity. Allocate
\(h_a=\lceil 2a d_a/P\rceil\) fibers, each at a different \(p\).
For each fiber choose exactly \(a\) points inside its own binary
cube of size \(2^{\lceil\log_2 a\rceil}\le2a\). The cubes can be
taken disjoint. Indeed their total size is at most
\[
 \sum_{a:d_a>0}2a h_a
 \le \frac4P\sum_j a_j^2+A(A+1)<P/2,\qquad
 A=\max_j |a_j|.
\]
For the last inequality use \(A\le t^{1/4}/16\) and
\(P\ge16\sqrt t\). To pack the cubes, identify the \(P\) points
with binary integers and allocate consecutive intervals in descending
order of size. Each starts at a multiple of its size and so is an
affine subspace. Map the selected \(a\) points in each cube to its
assigned \(p\), and all unselected points to one further value of \(p\).

Every character constant on a chosen cube has inner product of
absolute value \(Pa\) at that fiber. There are at least \(P/(2a)\)
choices of \(q\), obtained by annihilating the direction space of the
cube. Thus the \(h_a\) fibers supply at least \(d_a\) distinct
characters of the required magnitude. Fewer than \(P/2\) fibers were
allocated, so even after reserving the further value of \(p\) there
are at least \(P/2-1\) empty fibers, each with \(P\) zero
coefficients. This supplies more than \(t\) zero choices. Negating
individual columns gives their desired signs. This block has \(P^2\)
rows and contributes exactly \(P a_j\) at each pair \((i,j)\).

## Assigning the remainders

Two further blocks of \(P^2\) rows suffice for any list of
multiples of four \(r_j\) with \(|r_j|<P\). Write \(b=k-1\) and
index each block by \((x,y)\in\mathbb F_2^{2b+1}\times\mathbb F_2\).
For \(0\le h\le b\) put
\[
 Q_h(z)=\sum_{\ell=1}^h z_{2\ell-1}z_{2\ell},
 \qquad
 S_h=\{\big((z,1,0,\ldots,0),Q_h(z)\big):z\in\mathbb F_2^{2h}\}.
\]
The last nonzero position of the first coordinate vector is \(2h+1\),
so the sets \(S_h\) are disjoint. Put \(f=1-2\,\mathbf1_{\cup_h S_h}\).
Use \(f\) in column \(i\) of the first block and \(-f\) in the second.

Consider Walsh characters indexed by \((\lambda,1)\). Their inner
products with \(f\) are
\[
 -2\sum_{h=0}^{b}2^h
            (-1)^{\lambda_{2h+1}+Q_h(\lambda_1,\ldots,\lambda_{2h})}.
\]
Indeed \(\sum_{u,v\in\mathbb F_2}(-1)^{uv+cu+dv}=2(-1)^{cd}\).
Multiplication over the \(h\) pairs gives the \(h\)-th term. The
constant function has zero coefficient at these characters. With
the even-indexed components of \(\lambda\) fixed, each successive
sign in the sum determines the new component \(\lambda_{2h+1}\).
Thus every pattern of signs occurs exactly \(2^b=P/2\) times.
The coefficient values form an arithmetic progression of length \(P\)
and step four, with that same multiplicity at every value.

For a prescribed \(r_j=4d\), pair a character in the first block with
a character in the second whose coefficient for \(f\) is \(4d\) less.
Matching one progression with its translate supplies
\((P-|d|)P/2>3P^2/8\) pairs with no repeated character in either
block. When assigning the next column, each previously assigned
column rules out at most two pairs in this matching. Since
\(3P^2/8>2t\), we can choose distinct characters in each block for
all \(t-1\) columns. These columns remain pairwise orthogonal within
each block. Their combined inner products with column \(i\) equal
the requested \(r_j\). Adding the three blocks completes the proof.

In an extension at order \(n\equiv0\bmod4\), one extra sign row
puts the current defect in \(4\mathbb Z\) before these \(R\) rows are
chosen. With \(n-R-1\) rows present, take the new sign in column \(j\)
to be \((-1)^{\alpha_j}\), where \(\alpha_j\) is the number of minus
signs in that column. The disagreement count for a pair of columns
has parity \(\alpha_i+\alpha_j\bmod2\). After this new row it is
even. There are then \(n-R\equiv0\bmod4\) rows, so every off-diagonal
inner product is divisible by four. Apply the theorem to the
negative of the resulting off-diagonal Gram matrix.

## A row norm bound alone suffices

Suppose only that \(\sum_j E_{ij}^2\le C^2t^2\) in each row, with
\(C\ge1\). A reserve of \(O_C(t^2)\) sign rows still suffices. Its
length depends only on \(t,C\). For \(t=1\) the empty reserve works.
For \(t\ge2\) put
\[
 H=\max\{4,2^{\lfloor\log_2(Ct^{3/4})\rfloor}\}.
\]
Truncate each signed entry toward zero to a multiple of \(H\). The
remainder has weakly smaller row norm and magnitude at most \(Ct^{3/4}\).
Indeed the remainder is zero when \(H=4\), since all entries are in
\(4\mathbb Z\). The three-block construction above only uses the row
norm bound, so it realizes this remainder in \(3(t-1)P^2\) rows.

For each dyadic digit \(w=H,2H,\ldots\) up to \(Ct\), form the graph
on the columns whose edges carry that digit in \(|E_{ij}|\), retaining
the sign of \(E_{ij}\). Its maximum degree is at most
\(d=\min(t-1,\lfloor C^2t^2/w^2\rfloor)\). For \(d>0\), greedy
edge coloring gives at most \(2d-1\) matchings, since at most \(2d-2\)
colors have already appeared at the ends of an edge. Split each matching
into batches of at most \(B=w/4\) edges. There are at most \(td/2\)
edges in total. Including empty batches, reserve exactly
\[
                    2d-1+\left\lceil td/(2B)\right\rceil
\]
batches at this digit. Skip a digit if \(d=0\).

One batch uses \(L=SK\) rows, where \(S=w/2\) and \(K\) is the least
power of two with \(K\ge2\) and \(SK\ge2t\). On row positions
\((x,y)\in\mathbb F_2^{\log_2 S}\times\mathbb F_2^{\log_2 K}\),
give each active pair its own Walsh character \(\chi_p(x)\). Use
\(\chi_p(x)\) in its first column and \(\pm\chi_p(x)b(y)\) in its
second, choosing a sign function \(b\) positive at exactly \((K+2)/2\)
positions. Their inner product is \(\pm2S=\pm w\). At most \(S/2\)
labels \(p\) were used. The other labels supply at least \(SK/2\ge t\)
distinct product characters \(\chi_q(x)\chi_z(y)\) for the unpaired
columns. Walsh orthogonality makes every other inner product zero.
This also covers an empty batch. Each \(L\) is a multiple of four
and \(L\le\max(4t,w)\).

The batches at weight \(w\) cost \(O(d(1+t/w)(t+w))\) rows. Summing
over dyadic weights and substituting \(d\le C^2t^2/w^2\) gives an
additional \(O_C(t^4/H^3+t^3/H^2+t^2/H)=O_C(t^{7/4})\) rows. Their
off-diagonal Grams sum to the truncated part of \(E\), proving the claim.

For an exact check take \(t=20,C=1\). For \(0\le k<10\), place
\(16(-1)^k\) on the undirected edge \((2k,2k+1)\) and \(12(-1)^k\)
on \((2k+1,2k+2\bmod20)\), with all other entries zero. Each squared
row norm is 400. The two digits 8 and 16 use five and three nonempty
batches respectively. Padding to the fixed budgets of 41 and four
batches gives 2,880 rows. Direct integer multiplication gives diagonal
2,880 and the requested entries truncated toward zero to multiples
of eight. The [replay module](../code/partial_sign_absorber.py)
implements the three-block remainder construction. The additional
large-entry batches are specified here.
