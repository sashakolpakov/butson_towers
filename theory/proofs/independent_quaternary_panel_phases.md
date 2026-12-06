# How many orthogonal row positions can have independent phase choices?

Consider a quaternary frame of width $N=2m$, with $m$ odd. At each position we want several possible rows, any one of which is perpendicular to every choice at every other position. Count rows differing by an overall fourth root of unity as one line. With sixteen lines per position, the number of positions is at most $N/3$. At every sufficiently large such width we can attain $N/3-O(N^{21/40})$. Any three resulting rows may be fixed at the start and all remaining choices are still independent. A separate construction with $2N/7-O_\epsilon(N^{11/20+\epsilon})$ additional positions accommodates an *arbitrarily prescribed* orthogonal triple. [The prescribed-triple theorem](quarter_width_from_a_quaternary_triple.md)

## Equal numbers of choices

Let $k\ge2$ be an integer and put $x=N/k$. Once $x$ exceeds an absolute constant, there exist at least
\[
             x-O(x^{21/40})
\]
row positions with $4^{k-1}$ different lines each. All choices across positions are mutually orthogonal. The implied constant is absolute, even when $k$ grows with $N$. Any construction with this many choices per position has at most $\lfloor N/k\rfloor$ positions.

For the upper bound let $V$ be the complex span of a pool and $d=\dim V$. There are $d$ coordinates on which restriction is injective. Normalize the first of these coordinates to one. Each remaining coordinate can take four values, so the pool has at most $4^{d-1}$ lines. Spans of different pools are perpendicular, hence their dimensions sum to at most $N$. This is also the one-coordinate case of the [fixed-head dimension bound](sections_of_sign_tensors.md#phase-rotations-and-the-dimension-available-to-independent-row-choices).

When a $d$-dimensional pool attains $4^{d-1}$ lines, its choices have a concrete form. Restoring all overall phases realizes every word in $\mu_4^d$ on the chosen coordinates. Each other coordinate is a linear form $f(z)=\sum_j c_j z_j$ in those coordinates, of magnitude one for every such word. In the Fourier expansion of $|f|^2$, the coefficient of the character $z_j\overline{z_l}$ is $c_j\overline{c_l}$ for $j\ne l$. These are distinct nonconstant characters on $\mu_4^d$, so all those coefficients vanish. Exactly one $c_j$ is nonzero, and its value is a fourth root. The coordinates therefore split into $d$ nonempty sets. Within each set a common phase multiplies a fixed word. The construction below uses exactly this freedom.

Take the dyadic modulus $Q=Q(2x)\ge8$ such that every positive multiple of $Q$ through $2x$ is a real Hadamard order. The short-interval theorem gives $Q=(\log x)^{o(1)}$. Use the short-prime-interval estimate in the odd class $N-1\bmod Q$, with upper endpoint just below $x-1$, to obtain a prime $p$ such that
\[
        x-O(x^{21/40})\le a=p+1<x-Q,\qquad Q\mid N-a .
\]
For example seek $x-2x^{21/40}-2 < p \le x-x^{21/40}-2$. The prime estimate depends on $x$ and holds uniformly in the reduced residue $N-1$. Since $p=1\bmod4$, the symmetric Paley conference matrix $C$ gives the quaternary Hadamard matrix $A=C+iI_a$. [Dyadic order and prime-interval estimates](partial_row_join.md) · [Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8) · [Paley donor construction](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

Divide $(N-a)/Q$ as equally as possible among $k-1$ integers, and multiply each by $Q$. The resulting widths $b_j$ sum to $N-a$. Their mean is $x+(x-a)/(k-1)$, so every $b_j$ is at least $x-Q>a$ and at most $2x$ for sufficiently large $x$. Choose a real Hadamard matrix at each width and retain its first $a$ rows. Write $B_{j,s}$ for its row $s$. At position $s$ take all rows
\[
       (A_s,z_1 B_{1,s},\ldots,z_{k-1} B_{k-1,s}),
            \qquad z_j\in\mu_4 .
\]
Two distinct positions are perpendicular separately on every panel. The unchanged nonempty head fixes the overall phase. This gives the stated number of distinct lines.

Each panel here has even width. Two choices at the *same* position have inner product twice a sum of Gaussian units with odd total multiplicity $m$. Reduction of the latter sum modulo $1+i$ gives one. Thus same-position choices always conflict. Even allowing arbitrary linear combinations across all the pools has a limit. On a panel of maximum width $b$, all the rows restrict to a subspace of dimension $a$. Every normalized flat row puts squared norm $b/N$ there. Taking the trace of the projection onto this subspace along any orthonormal set in the combined span bounds its size by $Na/b$. A full square would need directions beyond this span.

## Mixing four-choice and sixteen-choice positions

There is an absolute $C$ such that every pair of nonnegative integers $u,v$ with
\[
                 2u+3v\le N-CN^{21/40}
\]
can be realized simultaneously at all sufficiently large $N=2m$, $m$ odd. Here $u$ positions have four lines and $v$ positions have sixteen. The upper bound $2u+3v\le N$ follows from the same dimension count.

Put $r=u+v$. If $r<N/6$, increase $u$ until $r=\lceil N/6\rceil$, then discard the extra positions at the end. The enlarged budget is at most $N/2+3$ in that case. Consequently we may take $r\asymp N$. Use $Q=Q(2N)$ and choose $a=p+1\ge r$ within $O(N^{21/40})$ *above* $r$ in the class $a\equiv N\bmod 2Q$, by the same prime estimate just above $r$. This gives a Paley head of width $a$ and a real Hadamard matrix of order $h=(N-a)/2$. Increasing $C$ once ensures $v+\lceil u/2\rceil\le h$.

Use distinct head rows in all $r$ positions. A sixteen-choice position receives a private real donor row $b$ and has tail $(z b,w b)$, with $z,w\in\mu_4$ independent. Give each pair of four-choice positions one further donor row $b$, with tails $(z b,z b)$ and $(w b,-w b)$. If $u$ is odd use only the first tail in the last pair. Different donor labels are perpendicular on both halves. A shared label contributes zero between its two positions since their two inner products cancel. Distinct heads contribute zero, and anchor each row's overall phase.

At every sufficiently large width we can also choose the counts to **fill the entire ambient dimension exactly**. Prescribe any real $y$ between $N/3$ and $N/2$. Choose the prime just above $y$ if $y\le5N/12$ and just below it otherwise, in the same class modulo $2Q$. Then $N/3\le a\le N/2$ and $|a-y|=O(N^{21/40})$, uniformly in $y$. Set
\[
        u=3a-N,\qquad v=N-2a .
\]
These counts are nonnegative, $u$ is even, $u+v=a$, and $v+u/2=(N-a)/2=h$. Use all the head and tail donor labels. The pool spans have dimensions two and three respectively because the independently phased pieces have disjoint supports. Since $2u+3v=N$, they form an orthogonal direct sum of $\mathbb C^N$. Every pair of lines within any one summand still conflicts by the odd-multiplicity argument. Thus a full quaternary square must use at least $N-a$ rows outside the union of the individual summands, since the equality case in the projective bound shows that the listed lines exhaust all flat lines in each summand.

At width $14=6+4+4$ the order-six Paley donor and the order-four Walsh donor attain $u=4$, $v=2$, saturating the dimension bound exactly. At width $22=6+8+8$ all six positions can instead have sixteen choices. The replay checks every pair of alternatives in distinct positions, all projective counts and the same-position obstruction. [Exact replay](../tests/test_independent_quaternary_panel_phases.py)

## A full square with at most two conflicts per row

Use the counts that exhaust the dimension. In each two-dimensional summand choose the two sign patterns $(1,1)$ and $(1,-1)$ on its fixed pieces. In each three-dimensional summand choose $(1,1,1),(1,1,-1),(1,-1,1)$. Both sign tables are invertible. Stacking the chosen words gives an invertible quaternary square. Its row conflict graph splits as $u$ disjoint edges and $v$ disjoint triangles. Indeed all words from distinct summands are perpendicular, and those within the same summand have a nonzero, real product. In particular taking $a$ near $N/2$ makes all but $3v=O(N^{21/40})$ rows conflict with just one partner.

Apply Cohn's entrywise realification, multiplying by $1+i$ before replacing each Gaussian unit times $1+i$ by its two-by-two real multiplication matrix. Each real off-diagonal Gram entry of the original square now contributes a scalar multiple of $I_2$ to the real Gram. Thus at real order $n=2N=4m$ the graph consists of two disjoint copies of the quaternary row graph. A uniformly sampled distinct row pair then fails with probability
\[
                \frac{1+3v/N}{n-1}
                      =\frac{1+O(n^{-19/40})}{n-1}.
\]

The same row bound with exponent $19/40$ holds **directly at every sufficiently large multiple of four**. In the mixed construction use the real width $n$ in place of $N$ and choose the prime just below $n/2$, in the class $n-1$ modulo $2Q$. This time $p=3\bmod4$ supplies a real Paley Hadamard head of order $a=p+1$. The tail donor of order $h=(n-a)/2$ is real as before. Use the same two sign tables. In each two-dimensional summand the two rows have product $a-2h=-v\ne0$. The three pair products in a three-dimensional summand are $a,a,-v$. All other products vanish. Thus the undoubled real square has maximum row degree two, and its average number of conflicting partners is $1+3v/n=1+O(n^{-19/40})$.

The column side shows why this does not reach the [two-axis stopping rule](gram_pair_threshold.md). In *any* square formed from a basis in each summand using its flat lines, the head Gram is $2aI_a+D^*D$, where $D$ consists of the $v$ head rows belonging to the triangles. Each such row occurs three times up to phase, while all others occur twice. The Gram $D^*D$ has diagonal $v$, rank $v$, and all its nonzero eigenvalues equal $a$. Its squared Frobenius norm off the diagonal is $av(a-v)$. An entry has magnitude at most $v$, so there are at least $a(a-v)/v$ nonzero ordered off-diagonal entries in the head Gram whenever $v>0$. At the near-half choice $a\asymp N$ and $v=O(N^{21/40})$, these alone give $\gg N^{59/40}$ conflicting ordered complex column pairs. Each yields at least two conflicting real ordered pairs after doubling. Changing just the phase patterns within the individual summands leaves this column bound intact.

The Paley head sharpens the count. If exactly one of two column indices belongs to the set of $v$ selected head indices, exactly one summand in the corresponding entry of $D^*D$ is imaginary. That contribution has magnitude one, while all the others are real. This supplies $2v(a-v)$ ordered conflicts. Combining the two bounds gives $(a-v)\max(2v,a/v)\ge(a-v)\sqrt{2a}$. If the prime is chosen at distance comparable to $N^{21/40}$ below $N/2$ as in the displayed prime interval, then $v\asymp N^{21/40}$ and the cut alone contributes $\gg N^{61/40}$ ordered conflicts.

## How many summands must a repair involve?

Use this last choice, with $a$ near $N/2$. There is an absolute $c>0$ such that **any orthogonal collection of flat quaternary rows, each lying in the sum of at most $K=\lfloor cN^{1/4}\rfloor$ of these summands, has size at most $a$.** Each row may use a different selection of summands. In particular, in a full quaternary square at least $N-a$ rows would have to involve more than $K$ summands.

First consider the heads. Take any set $S$ of at most $K$ rows of $A=C+iI$. On finite columns outside $S$ these are real signs $f_s(j)$. Use the usual Paley labeling where $f_\infty=1$ and $f_s(j)=\chi(j-s)$ for a finite row $s$, with $\chi$ the quadratic character on $\mathbb F_p$. The constant function and all pair products $f_s f_t$, $s<t$ in $S$, are linearly independent on these columns for $K\le p^{1/4}/4$ and sufficiently large $p$. Their Gram has diagonal at least $p-K$. The product of any two distinct functions agrees there with the character of a nonconstant squarefree polynomial of degree at most four: take the symmetric difference of their finite label sets. The labels of a pair involving infinity give a singleton, and the constant has an empty set. The quadratic character sum on the whole field has absolute value at most $3\sqrt p$. Removing the at most $K$ selected finite columns costs at most $K$. Each Gram row consequently has off-diagonal absolute sum at most $\binom K2(3\sqrt p+K)<p-K$, proving invertibility. [Weil, *On Some Exponential Sums*](https://doi.org/10.1073/pnas.34.5.204)

Suppose that a linear combination $\sum_{s\in S}c_s A_s$ has magnitude one in every head coordinate. Expanding its squared magnitude on the unselected finite columns and using the independence just proved gives $\sum_s|c_s|^2=1$ and $\Re(c_s\overline{c_t})=0$ for every distinct $s,t$. At most two coefficients can be nonzero since the complex plane has real dimension two. If two remain, examine the column indexed by the first. Its entry in the first row is $i$ and that in the second is a real sign. Their mixed term is nonzero because $c_s\overline{c_t}$ is nonzero and purely imaginary. This contradicts flatness. Thus every flat head in the span of these rows lies on one of their original lines.

Two perpendicular candidate rows with the same head line can now be phased to have identical heads. Write their tails as $T_1,T_2$, each of length $2h$. Their inner product is $-a$, so $\|T_1+T_2\|^2=2(2h-a)=2v>0$. A nonzero sum of two fourth roots has squared magnitude at least two. There are at most $v$ nonzero coordinates. On each half the sum belongs to the span of at most $2K$ rows of the real Hadamard matrix at order $h$. Every nonzero word in that span has at least $h/(2K)$ nonzero coordinates: the projection onto the span of $s$ different normalized donor rows has constant diagonal $s/h$, and bounds the squared magnitude of every coordinate of a unit vector by $s/h$. But $h/(2K)>v$ eventually since $h\asymp N$ and $v=O(N^{21/40})$. This contradiction allows at most one row at each of the $a$ possible head lines. The claimed bound follows.

At width $62=30+16+16$ every triple of the thirty Paley head rows passes the independence test directly, and $16/(2\cdot3)>2=v$. Thus the conclusion already holds for sums of three summands at that width. [Check of all 4,060 triples](../tests/test_independent_quaternary_panel_phases.py)
