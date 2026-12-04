# Signed Hadamard designs with distinct blocks

Put \(n=4m,\ v=n-1,\ k=2m-1,\ \lambda=m-1\). In a Hadamard design
there are \(v\) blocks of size \(k\), each point lies in \(k\) blocks
and each pair lies in \(\lambda\) blocks. We allow distinct blocks to
carry weights \(+1\) or \(-1\), retaining each of these equations as
an equality of integers. For every sufficiently large \(m\), there is
such a signed design with \(3n+o(n)\) positive and \(2n+o(n)\) negative
blocks. The proof uses five Paley designs and the theorem on three
almost equal primes. A single nearby Hadamard parent gives
\(O_\epsilon(v(\log v)^\epsilon)\) blocks for each fixed \(\epsilon>0\);
an elementary cyclic initialization uses \(O(v^{3/2}\sqrt{\log v})\).
The weight
sum is exactly \(v\) in both cases. A solution using only positive
weights would give the full Hadamard matrix at order \(4m\).

## Correcting a regular starting family

Start with \(v\) distinct \(k\)-subsets and assume that every point
occurs \(k\) times. Write \(d_{ij}=\lambda-\#\{B:i,j\in B\}\) for
\(i\ne j\), and set \(d_{ii}=0,\ M=\max|d_{ij}|\).
The symmetric matrix \(d\) has zero row sums, since
\((v-1)\lambda=k(k-1)\). At most \(O(vM)\) new signed blocks
correct all the pair counts, and all the blocks can be kept distinct.
If \(M=0\) the starting family is already a design.

Fix an anchor point \(p\). For the other points write
\(d_{ij}=a_{ij}+a_{ji}\) with integer \(a_{ij}\), \(a_{ii}=0\).
At an even entry take the two halves. At an odd entry distribute
the floor and ceiling of \(d_{ij}/2\) according to an orientation of
the graph of odd entries. This graph admits an orientation with
imbalance at most one per vertex: add a dummy vertex joined to its
odd-degree vertices, orient Euler tours, and delete the added edges.
Then
\[
      \left|\sum_{j\ne p}a_{ij}\right|\le (|d_{ip}|+1)/2.
\]
These sums add to zero because the sum of \(d_{ij}\) over unordered
pairs avoiding \(p\) is zero. Pair units of positive row sum with
units of negative row sum. Transfer each unit by subtracting one
from \(a_{ij}\) and adding one to \(a_{ji}\) when sending from \(i\)
to \(j\). Each ordered pair carries at most \((M+1)/2\) units in one
direction. We now have zero row sums, the same \(a_{ij}+a_{ji}\), and
\(|a_{ij}|\le M+1\).

For a nonzero row \(a_i\), take \(L=\max_j|a_{ij}|\) bins. List the
positive coordinates with their multiplicities, keeping the copies
of each coordinate consecutive. Deal the list round-robin to the
bins. No coordinate repeats within a bin since it has at most \(L\)
copies. Deal the negative list the same way starting from the same
bin. The two lists have equal lengths, so the positive and negative
sets \(P,N\) in each bin have equal sizes. Their indicator differences
sum to \(a_i\), and neither the anchor nor \(i\) occurs.
Split a large bin into two paired layers so that each has size
\(s=|P|=|N|\le\lfloor k/2\rfloor\). This is
possible since a bin initially has size at most
\(\lfloor(v-2)/2\rfloor=k-1\).

For this layer choose a set \(C\) of \(k-1-s\) points outside
\(\{i,p\}\cup P\cup N\). In the following display juxtaposition
denotes union. Add the two left blocks with positive weight and
the two right blocks with negative weight:
\[
  (CiP,\ CpN)\quad\text{and}\quad(CpP,\ CiN).
\]
All blocks have size \(k\). Their net cardinality and every point
replication are zero. Their nonzero pair counts join \(i\) to
\(1_P-1_N\), and \(p\) to its negative. On nonanchor pairs, summing
all rows of layers therefore gives \(a_{ij}+a_{ji}=d_{ij}\). The
remaining anchor entries agree because every row sum is zero.

For a fixed nonempty layer there are
\(\binom{2k-1-2s}{k-1-s}\) possible fillers. This is exponential
in \(v\), uniformly for \(s\le\lfloor k/2\rfloor\). Each previously
used block forbids at most four fillers, as each of its four possible
roles fixes \(C\). The four new blocks are mutually distinct since
\(P,N\) are nonempty. There are \(O(vM)\) layers and \(M\le v\);
successive choices avoiding every old block, including the starting
family, consequently work for all sufficiently large \(v\).

## Two ways to start

For the elementary bound, take all \(v\) cyclic translates of a
uniform random \(k\)-subset. The translates are distinct since
\(\gcd(k,v)=1\): a nontrivial translation stabilizer has an order
dividing both numbers. Every point occurs \(k\) times. At a nonzero
lag \(s\) the pair count is \(|B\cap(B+s)|\), with mean
\(k(k-1)/(v-1)=\lambda\). Exchanging a chosen and unchosen point
changes this count by at most four, since each endpoint occurs in
two lag edges. Exposing the \(k\) sampled positions in order gives
bounded martingale differences by coupling two choices with a
transposition of the remaining permutation. A union bound over the
lags yields \(M=O(\sqrt{v\log v})\) with positive probability.

For the smaller bound take a normalized Hadamard parent of order
\(n+g\) with \(g=O_\epsilon((\log n)^\epsilon)\). Its existence is
the [short-interval theorem](friable_packet_orders.md). Here \(4\mid g\).
If \(g=0\) take the parent design. Otherwise delete \(g\) points and
\(g\) blocks from its Hadamard design. The remaining square incidence
table has point and block weights \(k+O(g)\), and pair counts
\(\lambda+O(g)\) on each side. Consequently for any two distinct
columns there are \(v/4+O(g)\) rows of each of the patterns \(10,01\),
and the same statement holds on transposing the table.

First repair each row weight to \(k\). Each row needs \(O(g)\) flips.
Cap the number of these flips per column at \(C g\). For \(C\) large
enough at most \(v/10\) columns can reach the cap, by the total
\(O(vg)\) flips needed. At every step the row contains at least
\(v/3\) entries of the required kind, so the cap can be respected.
All columns now need \(O(g)\) more edits. Pair a surplus column
and a deficit column, and choose one row with a 1 in the former and
0 in the latter. Exchanging these entries preserves the row weight.
The column corrections are monotone, so each participating column
has undergone only \(O(g)\) edits throughout both stages. There are
still at least \(v/5\) eligible rows for every such pair. Limit each
row to \(C'g\) exchanges; as there are \(O(vg)\) exchanges in total,
at most \(v/10\) rows can reach this limit for large enough \(C'\).
The resulting table has both margins \(k\), with \(O(g)\) edits per
line. Its point pair counts miss by \(O(g)\), and its blocks remain
distinct since their initial Hamming distances were \(\gg v\).
The layer construction now applies with \(M=O(g)\).

## Linear support from five Paley designs

Put \(D=n^{3/5}\) in this paragraph. Choose a prime
\(p_0=n/2+2D+O(n^{23/40})\), for example by writing the odd integer
nearest \(3(n/2+2D)\) as a sum of three almost equal primes.
Apply the same theorem to \(n/2+2p_0-1\), obtaining primes \(p_1,p_2,p_3\)
within \(O(n^{23/40})\) of one third of that number. The exponent
\(23/40\) exceeds \(11/20\). Put \(N_i=2(p_i+1)\) for \(1\le i\le3\),
and \(N_4=N_5=2(p_0+1)\). All five are Hadamard orders: Paley's
second construction gives this order for \(p\equiv1\bmod4\), and
doubling his first gives it for \(p\equiv3\bmod4\).
They lie between \(n\) and \(n+O(n^{3/5})\), and
\(N_1+N_2+N_3-N_4-N_5=n\).
[Matomäki, Maynard and Shao, Theorem 1.1](https://doi.org/10.1112/plms.12040)

Set \(w=\lceil n^{1/3}\rceil,\ u=v-w\). In each of the five Hadamard
designs embed the same \(u\) labeled points by an independent uniformly
random injection. Keep every parent block, using signs \(+,+,+,-,-\)
by parent. There are \(v\) blocks counted with signs, each of the \(u\)
points has signed replication \(k\), and each of their pairs has count
\(\lambda\): these follow from the signed order sum \(n\) and the sum
one of the five signs.

For projected block \(B\), set \(h_B=k-|B|\). It must receive that many
points from the remaining set of size \(w\). Its expectation is
\(w/2+O(1)\), since a parent block occupies a fraction
\(1/2-O(1/n)\) of the parent points. The omitted part is a sample of
size \(O(n^{3/5})\) without replacement. Concentration and a union
bound over \(O(n)\) blocks give deviations
\(O(n^{3/10}\sqrt{\log n})=o(w)\). In particular all \(h_B\) lie
between \(w/4\) and \(3w/4\). Blocks within a single parent remain
distinct since omitting \(o(n)\) points preserves their positive
distances of order \(n\). Across two parents the masks on the common
points, conditional on their sizes, are independent uniform subsets.
Their sizes are \(u/2+o(n)\) with probability tending to one, so the
chance of an equal pair in different parents tends to zero by the
binomial coefficient bound and a union bound. Fix such injections.

Independently append a uniform \(h_B\)-subset of the \(w\) points to
each block. Write \(\omega_B\) for its sign. We have
\(\sum_B\omega_B h_B=wk\) and, at each fixed bulk point \(i\),
\[
    \sum_{B\ni i}\omega_B h_B=k^2-k-(u-1)\lambda=w\lambda .
\]
Subtracting bulk pairs and cross pairs from
\(v\binom k2=\binom v2\lambda\) also gives
\(\sum_B\omega_B\binom{h_B}2=\binom w2\lambda\). Thus every new point
and pair has the exact desired count in expectation. By independence
across blocks and a union bound the discrepancies are simultaneously
\(O(\sqrt{n\log n})\). For every ordered pair of added points there
are \(\gg n\) positive blocks containing the first but not the second:
the expected fraction is bounded away from zero since
\(w/4\le h_B\le3w/4\), and the same concentration argument applies.
Transfer single incidences in positive blocks from a surplus added
point to a deficit added point until all replications are \(k\).
Each added point takes part in \(O(\sqrt{n\log n})\) transfers, so the
donor bound persists, and every pair defect is still at most
\(M=O(\sqrt{n\log n})\) in absolute value. All blocks retain their
distinct masks on the bulk points.

Only pairs meeting an added point now have a defect. In this situation
the layer argument needs \(O(wM)\) new blocks. Choose the anchor among
the added points. Put every directed entry in a bulk row equal to
zero and direct its entire pair defect into the other row. Split
the entries between the \(l=w-1\) remaining added points into
integer halves as before. The row imbalances \(r_i\) on those \(l\)
points add to zero and are \(O(wM)\), since the original full row
sum was zero and only the anchor edge and the \(l-1\) internal edges
have been changed in each such row. Add the antisymmetric fractional
flow \((r_j-r_i)/l\) on these internal edges. Its divergence is
\(-r_i\) and each edge has size \(O(M)\). Round to integers preserving
divergence within one per edge: on a fixed orientation the fractional
edges cannot have a degree-one vertex because all divergences are
integral. Push a circulation along a cycle until an edge reaches its
floor or ceiling and repeat. This gives the required integer directed
rows, all bounded by \(O(M)\), with bulk rows still zero.

There are only \(O(wM)=O(n^{5/6}\sqrt{\log n})=o(n)\) layers. The
earlier distinct-filler argument applies unchanged to these signed
starting blocks. Initially the three positive parents contributed
\(3n+O(n^{3/5})\) blocks and the two negative parents contributed
\(2n+O(n^{3/5})\). This proves the stated linear bounds.

## What would remove the negative blocks?

If the two negatively signed blocks of a proposed layer are already
available in a positive family, that layer amounts to an ordinary
incidence switch: exchange the points \(i,p\) between the two blocks.
The two donors must have symmetric difference exactly
\(\{i,p\}\cup P\cup N\), and the prescribed orientation on that
difference. The filler freedom in the signed proof does not provide
these donors. A family of \(v\) blocks offers at most \(\binom v2\)
candidate pairs for exponentially many possible layer patterns.
This counting observation explains why the proof of the signed
bound does not establish a positive realization of its layers. It
does not preclude a different choice of the layers or of their order.
One can absorb the negative blocks into a positive design of higher
index containing them, but its index is then added to the target.

There is an exact test when only one negative block remains. Associate
to a block \(S\) the balanced sign column
\(h_S=(1,2\,1_S-\mathbf1_v)^{\mathsf T}\), and include one all-positive
column on the positive side. Expanding the three design equations
gives
\[
                   AA^{\mathsf T}-BB^{\mathsf T}=nI.
\]
Here \(B\) consists of all negative columns. Suppose \(B=u\) is a
single column. The \(n+1\) positive columns \(a_j\) form a rank-\(n\)
matrix. Put \(b_j=u^{\mathsf T}a_j\). The projection onto the
one-dimensional kernel of \(A\) is \(I-A^{\mathsf T}(nI+uu^{\mathsf T})^{-1}A\).
Using \((nI+uu^{\mathsf T})^{-1}=n^{-1}(I-uu^{\mathsf T}/(2n))\)
in its diagonal entries gives a unit kernel vector with coordinates
\(\epsilon_j b_j/(\sqrt2 n)\) for signs \(\epsilon_j\). Its
off-diagonal entries and its orthogonality to \(A^{\mathsf T}u\) give
\[
 a_i^{\mathsf T}a_j=\frac{(1-\epsilon_i\epsilon_j)b_i b_j}{2n}
 \quad(i\ne j),\qquad
 \sum_{\epsilon_j=+1}b_j^2=\sum_{\epsilon_j=-1}b_j^2=n^2.
\]
In the second equality the total is \(u^{\mathsf T}AA^{\mathsf T}u=2n^2\).
All zero-\(b_j\) columns are perpendicular to the others. The nonzero
ones fall into two internally orthogonal families. All column inner
products involved are multiples of four, as balanced signs of length
\(4m\) have pairwise distances even and the all-positive column is
perpendicular to balanced signs. Write \(s_i=b_i/4\). Then
\[
            m\mid s_i s_j\text{ across families},\qquad
            \sum_{\text{each family}}s_i^2=m^2 .
\]
The product of the two family gcds is divisible by \(m\), so the
larger gcd is at least \(\sqrt m\). Its family has at most \(m\)
columns. Dropping that family leaves at least \(3m+1\) mutually
orthogonal sign columns in a single order-\(4m\) frame. More precisely,
for every prime \(p\mid m\) one family consists entirely of multiples
of \(p\) in the \(s_i\)'s, so it has at most \((m/p)^2\) members.

When \(m\) is prime this family has just one column, necessarily
\(\pm u\). It cancels directly and yields a Hadamard matrix; in
particular a signed design on distinct blocks cannot have exactly
one negative block in this case. When \(m=2p\) the family has at
most four columns, leaving deficiency at most three. In general any
family of size at most eight leaves deficiency at most seven and
therefore gives a Hadamard completion. [Verheiden's small-deficiency
theorem](https://thesis.caltech.edu/2899/)

For \(m=3p\) with \(p\) an odd prime, the bound leaves one further
possibility, a family of size nine. Then all its bias magnitudes are
\(n/3\). Change column signs so they are positive. The squared biases
sum to \(n^2\) in this orthogonal family, so the projection of \(u\)
onto its span has squared norm \(n\) and \(\sum_{j\ {\rm in\ family}}
a_j=3u\). Multiplying each physical row by its entry of \(u\) leaves
nine signs of sum three, hence three negatives. The componentwise
product of these columns is therefore \(\pm u\) in the original
orientation. The componentwise product of all \(n+1\) positive columns
is also \(\pm u\), since the distance between two distinct rows of
\(A\) is \((n+1-u_i u_j)/2\), odd exactly when \(u_i\ne u_j\).
Thus the retained \(n-8\) columns have constant product. At
\(n\equiv4\bmod8\) such a frame cannot be extended by even one sign
column. Other choices of the frame are unaffected. [The eight-column
test](theta_lattice_completion.md#eight-missing-rows-at-every-order-4bmod-8)

Direct deletion really can fail. Given Hadamard matrices of orders
\(a,b\ge4\), take the uniform product of their row sets \(X,Y\).
Normalize each matrix to have an all-positive column. Multiply its
rows by a sign function with exactly one negative. The resulting
basis functions on each factor have nonzero means: the sums are
the corresponding order minus two for the constant column and
\(\pm2\) for the others. Lift the two changed bases separately to
\(X\times Y\). Also take all \((a-1)(b-1)\) products of nonconstant
columns of the **original** normalized matrices. These three
collections represent the spaces of functions of \(X\), functions of
\(Y\), and products of mean-zero functions. Their normalized frame
operators sum to the identity plus the projection onto constants,
because constants occur in both of the first two spaces. Subtracting
one all-positive column gives the signed Gram at order \(n=ab\).
To put it into block form, multiply all physical rows by any one of
the product columns. That column becomes all-positive and all remaining
columns, including the negative one, become balanced. Orient every
column to have first entry positive. The columns are distinct even up
to sign: columns from the two separate bases have nonzero mutual
inner product but neither can be constant, and the product columns
are perpendicular to both bases. Every mutually orthogonal subset
of the positive columns omits one entire separate basis, so the
largest has \(n+1-\min(a,b)<n\) members. These signed designs have
one negative block and cannot be turned into a Hadamard matrix simply
by keeping \(n\) of their positive columns.

## How large a trade can a signed design require?

For every sufficiently large order \(n\) admitting a Hadamard matrix,
there is a signed design with \(2(n-1)\) positive and \(n-1\) negative
blocks in which any trade that reduces the total negative weight has
volume at least \(c\sqrt{n/\log n}\), for an absolute \(c>0\).
Here a trade of volume \(t\) subtracts and adds \(t\) blocks apiece,
counting multiplicities, and preserves all point and pair incidences.

Take three copies of a Hadamard matrix whose first row and first column
are positive. In each copy, independently permute the other \(n-1\)
rows uniformly. Omit the constant column from each copy and give the
copies weights \(+1,+1,-1\). Each supplies a Hadamard design on the
same labeled points, so their signed sum has the required incidences.
Every block column in the sign representation is balanced and starts
with \(+1\).

Columns in one copy are orthogonal. For two columns from different
copies, their positive positions outside the first row are independent
uniform sets of size \(n/2-1\). Their intersection size has a
hypergeometric distribution, and their inner product has mean
\(1+1/(n-1)\). The sampling-without-replacement bound and a union
bound over fewer than \(3n^2\) such pairs give a choice with every
absolute inner product at most \(C\sqrt{n\log n}\) for an absolute
\(C\). In particular all the blocks are distinct. Any \(s\) of their
columns are linearly independent when
\((s-1)C\sqrt{n\log n}<n\), by strict diagonal dominance of their
Gram matrix.

Write \(D,A\) for the columns subtracted and added in a trade, after
canceling any common blocks. Its moment equations give
\(DD^{\mathsf T}=AA^{\mathsf T}\). Both column spans therefore equal
the image of this common matrix, of dimension at most \(t\).
Of the \(t\) subtractions, one unit is absorbed for each distinct
original positive block in \(D\). Each remaining unit increases the
negative weight by one. Each distinct original negative block in
\(A\) decreases it by one. Thus a strict decrease requires at least
\(t+1\) distinct original columns in the common span. Their linear
dependence gives \(tC\sqrt{n\log n}\ge n\), as claimed. The argument
concerns descent from this starting design. A sequence of moves can
also pass through designs of equal or greater negative weight.

For ordinary binary orthogonal arrays of strength two, the same bound
holds at **every** sufficiently large \(n=4m\). Here a column
\((1,x)^{\mathsf T}\) represents one run with factor levels
\(x\in\{\pm1\}^{n-1}\). The signed Gram \(nI_n\) prescribes total
weight \(n\), zero first moments and zero pair correlations. Individual
runs may have any number of positive levels. If all weights were
positive, the \(n\) columns would form a Hadamard matrix.

Use the [five Paley orders](#linear-support-from-five-paley-designs)
with \(N_1+N_2+N_3-N_4-N_5=n\). In each parent matrix of order
\(N_i\ge n\), choose \(n\) distinct rows uniformly. Multiply each
chosen row by an independent random sign, independently across
parents, and orient each column so that its first entry is positive.
The resulting columns in parent \(i\) have outer products summing to
\(N_i I_n\), so the five parents with their indicated signs give the
required signed array. Within one parent a column pair has absolute
inner product equal to the absolute sum of \(n\) samples without
replacement from a balanced sign vector of length \(N_i\). Across two
parents, conditional on the chosen rows and before column orientation,
the inner product is a sum of \(n\) independent uniform signs. Since
each \(N_i=n+O(n^{3/5})\), the same concentration and union bounds
give absolute inner products at most \(C\sqrt{n\log n}\) for all
distinct columns simultaneously. Orientation preserves these absolute
values. The columns are therefore distinct, and the preceding rank
argument gives the claimed bound for all trades preserving the first
and second moments.

## Counting positive designs in this range

Wilson's and Keevash's asymptotic existence theorems fix the block
size and index while the number of points grows. Here both grow
linearly and the number of blocks attains Fisher's lower bound \(v\).
The general local counting theorem of Kuperberg, Lovett and Peled
requires a sample size at least a constant times the sixth power of
the test-space dimension, before logarithmic factors; for pair
incidences that dimension is \(\binom v2\). Davis's more specialized
count for \(r\)-row partial Hadamards of width \(4t\) reaches the
regime \(t/r^3\) bounded below by a sufficiently large constant.
[Keevash, introduction](https://people.maths.ox.ac.uk/keevash/papers/designs.pdf)
· [Kuperberg–Lovett–Peled, Theorem 2.4](https://arxiv.org/pdf/1302.4295)
· [Davis, Theorem 1](https://arxiv.org/pdf/2603.30013)

In the positive design model, take \(v\) independent uniform
\(k\)-subsets. An exact pair count of \(\lambda\) forces all
replications to be \(k\) by summing at a point. The incidence matrix
then has Gram \(mI+\lambda J\), so its \(v\) columns are independent
and the blocks are distinct. One solution thus contributes at least
\(v!\) ordered lists. By comparison, extrapolating the central
Gaussian lattice term to this sample size would predict
\(\exp(-v^2\log(v)/4+O(v^2))\) ordered lists.

For the calculation let \(d=\binom v2\) and \(p_j=(k)_j/(v)_j\),
using falling factorials. The pair indicators of one sampled block
have fixed sum \(\binom k2\). Their covariance on the orthogonal
space to the constants has eigenvalues
\(p_2-p_4+(v-4)(p_3-p_4)\sim v/16\) and
\(p_2-2p_3+p_4\sim1/16\) with multiplicities \(v-1,d-v\).
Indeed that covariance is \((p_2-p_4)I+(p_3-p_4)A\) on this space,
where \(A\) joins edges of \(K_v\) sharing a vertex. If \(U\) is the
point-edge incidence matrix then \(A=U^{\mathsf T}U-2I\) and
\(UU^{\mathsf T}=(v-2)I+J\). The centered lattice of pair counts
has covolume \(\sqrt d(k-1)^{v-1}\): the full inclusion lattice has
index \(\binom k2(k-1)^{v-1}\) by Wilson's diagonal form, and the
spacing of its constant-sum layers is \(\binom k2/\sqrt d\).
Multiplying its covolume by the central Gaussian density of the
\(v\)-sample sum and by the \(\binom vk^v\) possible lists gives the
displayed exponent. Thus even the correct covariance and lattice
spacing miss an exponentially large factor whenever the design
exists. [Inclusion-matrix diagonal form](https://doi.org/10.1016/j.ejc.2013.06.032)

## Finite replay

Run the [exact construction](../code/signed_symmetric_designs.py) from
the repository root.

~~~sh
.venv/bin/python -m theory.code.signed_symmetric_designs
~~~

It starts with four cyclic families and audits every signed point and
pair count, the size of every block and the absence of repetitions
across both signs.

| Points | Initial maximum pair error | Positive blocks | Negative blocks |
|---:|---:|---:|---:|
| 35 | 3 | 169 | 134 |
| 63 | 5 | 423 | 360 |
| 99 | 6 | 693 | 594 |
| 159 | 8 | 1477 | 1318 |

For the one-negative product, the replay audits the signed designs at
orders 16, 32 and 64 and tests all inner products in the three positive
families. Their largest orthogonal positive subsets have respectively
13, 29 and 57 columns.
