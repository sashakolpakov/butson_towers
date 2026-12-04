# Linear-energy basins for fixed-margin two-switch descent

1 December 2026. For every power of two n>=8192 there is a binary
regular core of order v=n-1, with row and column sum r=n/2-1, whose
energy is positive and from which **no nonincreasing sequence of legal
two-by-two switches can reach energy zero**, including sequences with
neutral moves. The proof is self-contained below.

These orders have Hadamard matrices by Sylvester doubling. The result is
a restriction on a universal descent guarantee, not a nonexistence
statement. It gives no probability that a specified initializer enters
one of these basins. Uphill moves, annealing, larger coordinated moves,
and other global methods remain outside its conclusion. No publication
priority is claimed for the obstruction.

For a sign matrix H of order n write

    F(H)=||HH^T-nI||_F^2.

For binary fixed-margin cores at n=4m, use the energy E in the
[walk proof](signed_birkhoff_walk.md). Border 2G-J by ones; then

    HH^T-nI=diag(0,4D), F(H)=16E.                 (1)

## An explicit sign family with paired Gram defect

Use a separate parameter s, a power of two with s>=2, and put n=4s.
There is a symmetric sign Hadamard S of order s by the recursion

    S_1=(1), S_(2s)=[[S_s,S_s],[S_s,-S_s]].

Independently define

    K_1=(1), K_(2s)=[[K_s,K_s],[-K_s^T,K_s^T]].

Block multiplication proves inductively that both Grams of K_s are sI
and `K_s+K_s^T=2I`. Thus C=K_s-I has zero diagonal, sign off-diagonal
entries, and both Grams `(s-1)I`. Define matrices of order 2s by

    A=[[I,S],[S,-I]], B=[[C,0],[0,C]].

Their supports partition every cell, their nonzero entries are signs,
and both Grams of A and B are respectively `(s+1)I` and `(s-1)I`.
Put

    X=A+B, Y=A-B,
    H0=[[X,Y],[Y,X]], P=[[0,I_(2s)],[I_(2s),0]].

Every entry of H0 is a sign. Cross terms cancel without requiring any
commutation between S and C. For example,

    XX^T+YY^T=2(AA^T+BB^T)=nI,
    XY^T+YX^T=2(AA^T-BB^T)=4I.

The column calculation is the same. Consequently

    H0 H0^T=H0^T H0=nI+4P, F(H0)=16n.           (2)

In particular `||H0||_op=sqrt(n+4)` and its smallest squared singular
value is n-4.

## A uniform Hamming-ball energy barrier

Let H'=H0+Z be any sign matrix differing in exactly k entries. Each
nonzero entry of Z has magnitude two, so `||Z||_F^2=4k`. With

    D0=4P, L=H0 Z^T+Z H0^T, Q=ZZ^T,

the exact expansion is

    F(H')-16n
      =2<D0,L>+2<D0,Q>+||L||_F^2+2<L,Q>+||Q||_F^2. (3)

Every entry of D0 H0 has magnitude four, so
`2<D0,L> = 4<D0 H0,Z> >= -32k`. Since Q is positive semidefinite,
`||D0||_op=4` and `tr(Q)=4k`, also `2<D0,Q> >= -32k`.

Let f_i count flips in row i, with `sum f_i=k`. The spectral lower
bound in (2) and `|(H0 Z^T)_ij|<=2f_j` give

    ||L||_F^2
      =2tr(Z H0^T H0 Z^T)+2tr((H0 Z^T)^2)
      >=8k(n-4)-8k^2.

Moreover `|L_ij|<=2(f_i+f_j)` and `|Q_ij|<=4min(f_i,f_j)`.
Using `(f_i+f_j)min(f_i,f_j)<=2f_i f_j` proves
`|<L,Q>|<=16k^2`. Dropping the last nonnegative term in (3) yields

    F(H')-16n >= 8k(n-12-5k).                    (4)

This bound applies to arbitrary simultaneous changes of k entries.
It is preserved by row and column sign gauges and permutations, which
preserve both energy and Hamming distances.

## Dephasing leaves two equal margin defects

Negate columns and then rows to make the first row and first column of
H0 all ones; call the result H. Its row and column defects still have
exactly one off-diagonal entry of magnitude four in every row. Therefore
all nonfirst row sums are zero except one, whose sum is delta=+4 or -4.
Likewise there is one exceptional nonfirst column. The exceptional row
and column sums have the same sign: summing all entries by either
direction gives n+delta.

Delete the first row and column, obtaining a sign core C0, and put
`G0=(1+C0)/2`. At `v=n-1`, `r=n/2-1`, its margins are r except for
one row a and one column b, each of margin `r+delta/2`. Thus there are
two equal defects +2,+2 or -2,-2. The all-one border stays fixed in
the following repair.

## At most six core-entry changes repair the margins

First consider exceptional margins r+2. If `(G0)_ab=1`, delete that
entry. This leaves equal defects +1,+1 and makes the ab entry zero.
If it was already zero, retain defects +2,+2. Now let e be the remaining
defect, either one or two, with the ab entry zero.

Let A be the neighbor columns of a and B the neighbor rows of b.
Both sets have r+e>r elements and avoid b and a respectively. Some entry
G_dc with d in B and c in A is zero: otherwise a nonexceptional row d
of degree r would contain all r+e columns in A. Change the three entries

    G_ac:1->0, G_dc:0->1, G_db:1->0.

Only the exceptional margins decrease, each by one. The ab entry stays
zero. Repeat if e was two. There are at most six changes in total,
or four if the ab entry was first deleted. Repeated cells only decrease
the final Hamming distance.

For exceptional margins r-2, apply the same argument to the complement.
Its ordinary margin is v-r and its two exceptional margins are v-r+2.
The argument only uses that the ordinary margins are equal and the two
defects are positive, so it applies with r replaced by v-r. Complement
back after the repair.

We have constructed an all-one-bordered fixed-margin state Hbar at
distance k<=6 from H. Its sign core corresponds to a valid regular
binary matrix at every order in the family.

## The repaired state still has only linear energy

Write Hbar=H+Z. From `||H||_op=sqrt(n+4)`, `||Z||_F<=2sqrt(6)` and
`||ZZ^T||_F<=||Z||_F^2<=24`,

    sqrt(F(Hbar)) <= 4sqrt(n)+4sqrt(6(n+4))+24.

For n>=144, `sqrt(6(n+4))<=(5/2)sqrt(n)` and `24<=2sqrt(n)`.
Consequently

    F(Hbar)<=256n.                                (5)

## A positive-energy minimum inside the regular ball

Let R=floor(n/100), and consider the finite set of all all-one-bordered
fixed-margin states within Hamming distance R from H. It is nonempty
by the six-change repair. For n>=1000 and `R-4<=k<=R`,

    k>=n/200, n-12-5k>=9n/10.

By (4), every state in this boundary annulus has

    F >= 16n+(9/250)n^2.                           (6)

For every power of two n>=8192 the right side exceeds 256n. Choose a
minimum-energy state Hmin in the finite regular ball. Equations (5)-(6)
place Hmin at distance strictly less than R-4 from H. Every legal
two-switch changes four core entries, so all its switch neighbors remain
in the ball; none can have lower energy than Hmin.

Furthermore every state in the ball has positive energy, because
`n-12-5k>0` for `0<=k<=R` and (4) gives F>=16n. By (1),

    n <= E(Hmin) <= 16n.                           (7)

This is linear energy, at orders with genuine zero-energy competitors.

Neutral moves do not circumvent the obstruction. A nonincreasing path
from Hmin has energy at most 256n and cannot visit the annulus (6).
A change in four entries cannot jump from distance below R-4 to a
distance above R. Such a path therefore remains inside the ball, which
contains no zero-energy state. This proves the stated obstruction to
every nonincreasing two-switch path.

The [bounded walk implementation](../code/signed_birkhoff_walk.py) is not
claimed to initialize in, locate, or materialize these basins. The proof
needs no large matrix allocation or numerical campaign. It also does not
exclude a high-probability guarantee under a particular initializer that
provably avoids these basins; such an avoidance or escape theorem would
be an additional substantive requirement.

## An energy barrier for updating three entire rows or columns

Take the repaired starting matrix `Hbar` in (5), at a power of two
`n>=2^18`. Allow a move to rewrite up to three core rows or up to three
core columns, subject only to the original margins. The move can change
as many as `3n` entries and can increase energy. Every path from
`Hbar` to a Hadamard matrix still passes through a state with

    F >= n^2/1000, or equivalently E >= n^2/16000.    (8)

To see this, consider a row move with both endpoint energies below the
bound in (8). Include untouched core rows if necessary to select exactly
three. The column sums of the selected triple are fixed. A column of sum
`+3` or `-3` is forced. In each remaining column multiply the triple by
its sum, so it has two plus signs and one minus sign. Label that column
by the position of the minus sign. The same multiplier works before and
after the move.

Write `n_i` for the number of columns with old label `i`. Two selected
rows `i,j` have Hamming distance `n_i+n_j=(n-h_ij)/2`, where `h_ij`
is their inner product. Solving the three equations gives
`n_i=(n-h_ij-h_ik+h_jk)/4 >= (n-3 sqrt(F))/4 >= n/5`.
For a pair of active columns their triple inner product, after the
column multipliers, is 3 if their labels agree and -1 otherwise.
If the equality of the two labels changes, the full column Gram entry
therefore changes by four in absolute value. Since both endpoint column
Grams have Frobenius distance less than `n/sqrt(1000)` from `nI`,
at most `n^2/4000` ordered pairs change their label equality.

Let `N_ab` count columns of old label `a` and new label `b`.
The number of ordered pairs split within old classes is

    sum_a (n_a^2 - sum_b N_ab^2)
       >= (n/5) sum_a (n_a - max_b N_ab).

In total at most `n/800` columns lie outside the largest new group
in their old class. The three largest groups have distinct new labels.
Otherwise two of them produce at least `2(n/5-n/800)^2 > n^2/4000`
ordered pairs merged across old classes. Relabel the three output rows
by the resulting permutation. The two matrices now differ in at most
two entries per exceptional column, hence in at most `n/400` entries.
Transposition proves the same assertion for column moves.

Measure distance to the orbit of the dephased form `H` of (2) under
row and column permutations fixing the border indices. Distance to this
orbit is invariant under the relabelings just used. Along a path below
(8) it changes by at most `n/400` per move, including when the move
type alternates. It starts at most six. To exceed `R=floor(n/100)`
it must visit a distance `R-n/400 <= k <= R`. Throughout this interval
`k>=n/200` and `n-12-5k>=9n/10`. Inequality (4) holds about each
permuted center and gives `F >= 16n+(9/250)n^2`, contradicting the
energy cap. All states at distance at most `R` have positive energy
by (4). Finally, `F(Hbar)<=256n<n^2/1000` in the stated range. This
proves (8).

For the ideal Metropolis walk at a fixed temperature `T>0`, (8) bounds
the probability of success from this starting matrix. Suppose the
proposal kernel is symmetric and every step changes at most three
rows or at most three columns. Invalid proposals can hold. For its
unabsorbed transition matrix `P`, detailed balance for the weights
`exp(-F/(16T))` also holds for every power of `P`. Consequently

    P^t(x,y) <= exp((F(x)-F(y))/(16T)).

Let `B_n` be the number of sign matrices within Hamming distance
`R+3n` of any of the permuted centers. Counting all entry-flip sets,
even those that violate the margins, gives

    B_n <= (n!)^2 sum_{k=0}^{R+3n} binom(n^2,k)
        <= exp(C n log n)

for an absolute constant `C`.

Before first reaching the energy in (8) the path remains within distance
`R` of the orbit. The first high-energy state therefore belongs to the
set counted by `B_n`, even if this last move changes `3n` entries.
A union bound over these states and times gives, for the first visit
`tau_0` to a Hadamard matrix and every integer `s>=0`,

    Pr_Hbar(tau_0 <= s)
      <= (s+1) B_n exp(-(n^2/1000-256n)/(16T)).     (9)

Stopping on success has the same first-visit law. In particular if
`T=T_n=o(n/log n)` is held constant during each walk, and
`s<=exp(c n^2/T_n)` for a fixed `c<1/16000`, the bound in (9)
tends to zero along these orders. This includes every constant positive
temperature. The starting state is the specific six-entry margin repair
above. The probability of reaching its basin from a different
initializer and the behavior of time-dependent temperatures remain open.

## A simultaneous repair across all rows

There is a move from this particular basin to a Hadamard matrix. In the
blocks of (2), let `J=diag(I_s,-I_s)` and transfer its entries from A to B.
The new blocks are

    A' = A-J = [[0,S],[S,0]],       B' = B+J = diag(C+I,C-I).

Both have weight s, since C is skew and has Gram `(s-1)I`. Their
supports still partition the square. In the assembly (2) the new X
equals X and the new Y equals `Y-2J`. The diagonal Gram blocks are now
`4sI` and the off-diagonal blocks vanish. This produces a Hadamard
matrix differing from the raw center in exactly one entry of every row
and every column.

One can find the center and the required entries from the observed
matrix alone. Let Z be a sign matrix at Hamming distance `k<(n-8)/4` from
a signed and permuted raw center H. Since `HH^T=nI+4P` for a signed
matching P, `nH^(-T)=(I-4P/n)H/(1-16/n^2)`. Its largest entry in
absolute value is at most `n/(n-4)`, and its largest entrywise error
from H is at most `4/(n-4)`. Put `V=H^(-T)(Z-H)^T`. Its induced
maximum row-sum norm is at most `x=2k/(n-4)`. The identity
`Z^(-T)=(I+V)^(-1) H^(-T)` and the geometric series give

    max_ij |n(Z^(-T))_ij-H_ij| <= 4/(n-4) + n/(n-4) * x/(1-x) < 1.

Thus the entrywise signs of the exact inverse transpose recover H.
The radius includes the entire ball of radius R in (8). Check both
Gram defects of the recovered center. Each gives four times a signed
matching. Reorder its pairs and change signs so its nonzero entries are
+1 after division by four. Use the row matching on the left and the
column matching on the right. The identity `(HH^T-nI)H=H(H^TH-nI)`
then forces the two-by-two block form in (2), giving `A=(X+Y)/2`
and `B=(X-Y)/2`.

For `s>=4`, the bipartite support graph of B has two connected
components, each a complete bipartite graph on s rows and s columns
with one perfect matching deleted. Each row's unique missing neighbor
within its component gives the position of J. Take its sign from A.
Check `AJ^T+JA^T=2I`. The orientations of the recovered pairs also
matter. Swapping the two members of one row pair negates that row
of B and fixes A. With `M=BJ^T`, choose row signs by solving
`t_i t_j=-M_ji/M_ij` on each support edge. A traversal of each
connected component suffices. Symmetric support and consistent signs
follow for this family because the original orientations make M skew.
Now `diag(t) BJ^T` is skew. Make these row-pair swaps, transfer J,
undo the gauges and permutations, and check both full Grams. When
dephasing the output, choose the free sign of the component meeting
the first row so the corner stays fixed. If the corner would change,
reversing this sign exchanges the two changed positions in its paired
column block with the other two. Only one further row and one further
column need negating to restore the border of a dephased center. Thus
the normalized output differs from the six-change start in at most
`3n+6` entries. Bounded checks at orders 32 and 64 started with
independently permuted rows and columns, dephased the center and
changed four or six entries to restore the margins. The signs of the
exact inverse transpose recovered the center. Both Grams of every output
equaled `nI`. The order-64 checks included a six-entry repair and
a separate run requiring the free sign change at the corner.

There is an arithmetic limit on this transfer. For complementary
weighing matrices of order 2s and weights `s+1,s-1`, moving entries
only from A to B to make the weights equal requires precisely one
move in every row and column. Write J for the signed permutation
removed from A and K for the signed permutation placed at the same
positions in B. Copying the signs gives K=J. Expanding the two new
Grams gives `AJ^T+JA^T=2I` and `BK^T+KB^T=0`. Conversely these
identities suffice when J takes its signs from A and the common support
was disjoint from B. The integral skew matrices `(A-J)J^T` and `BK^T` have weights
s and `s-1`. Their determinants, `s^s` and `(s-1)^s`, are
squares of integer Pfaffians. For odd `s>1` this would make the
consecutive positive integers `s-1,s` both squares. Hence this
one-way transfer cannot cover any of those parameters. Even if
movement in both directions is allowed, a folded solution needs a
weighing matrix W of order 2s and weight s. For `s=3 mod 4` its
invertible reduction modulo two would permute binary vectors with
`wt(Wv mod 2)=s wt(v) mod 4`, by taking squared norms. Summing
`i^wt` over those vectors would give `(1+i)^(2s)=(1-i)^(2s)`,
whose two sides have ratio `i^(2s)=-1`. These obstructions concern
the indicated block and transfer rules.
