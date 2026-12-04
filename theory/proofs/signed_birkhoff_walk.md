# Exact drift and bounded walks on regular binary cores

1 December 2026. This note concerns the full fixed-margin state space. It
proves a high-probability hitting bound for a cubic-energy region, not for
Hadamard matrices. The [separate trap proof](signed_birkhoff_traps.md)
constructs positive-energy basins at unbounded orders that no nonincreasing
two-switch path can escape. No general existence theorem is claimed.

Let

    m >= 2, v=4m-1, r=2m-1, lambda=m-1, h=binom(v,2).

A state is a binary v-by-v matrix G with every row and column sum r.
Define

    D=GG^T-mI-lambda J, P=G^TG-mI-lambda J,
    E=||D||_F^2=||P||_F^2.

Both defects are symmetric, have diagonal zero and satisfy D1=P1=0.
The two energies agree by the spectra of GG^T and G^TG and their common
all-one eigenvector. The initializer `G_ij=1_{(j-i) mod v < r}` is a
regular binary matrix at every m; no Hadamard input is needed.

The proposal kernel chooses independently an unordered row pair and an
unordered column pair, each uniformly. It flips all four entries when
the selected rectangle is alternating, and otherwise holds. There are
h^2 equally likely proposals. The downhill policy additionally rejects
positive energy increments and accepts neutral increments.
The Metropolis policy requires an explicit finite temperature T>0,
accepts every nonpositive increment and accepts positive delta with
probability exp(-delta/T).

Uniform row-pair selection followed by a uniformly chosen legal rectangle
on those rows is a different kernel. None of the global formulas below
silently substitutes that kernel. Uniform selection among *all* legal
rectangles has the same drift sign, because it conditions this proposal
kernel on legality.

## One switch and its second moment

Orient a legal rectangle by `G_ax=G_by=1`, `G_ay=G_bx=0`. For k other
than a,b put

    w_k=D_ak-D_bk, z_k=G_ky-G_kx.

The intersection of rows a,b is unchanged; their intersections with row
k change by z_k and -z_k. Hence the exact increment is

    delta=4 sum_(k != a,b) (w_k z_k+z_k^2).             (1)

Let A and B be the two row-disagreement sets and let s=|A|=|B|.
Let t=r-(G^TG)_xy be the column-disagreement size. Exactly 2(t-1) of the
displayed z_k are nonzero. When z_k=1, the selected coordinates force
`-s <= w_k <= s-2`; the analogous assertion holds with signs reversed
when z_k=-1. Thus each nonzero summand in (1) lies between -(s-1) and
s-1. In particular,

    |delta| <= 8(s-1)(t-1) <= Bmax=8(r-1)^2.          (2)

There is an exact matrix expression for the second moment. Restrict G to
the rows other than a,b and columns A,B, obtaining X,Y. With the vector
w above put alpha=X^T w, beta=Y^T w. Each restricted column has r-1
ones, so the table of all legal increments on this row pair is 4U, where

    U=2(r-1)J+1 beta^T-alpha 1^T-2X^T Y.

Consequently, under uniform pair proposals,

    E[delta^2 | G] = (16/h^2) sum_(a<b) ||U_ab||_F^2. (3)

Subtracting the square of the drift gives the exact conditional variance.
The implementation can also enumerate legal increments directly at its
small enumeration budget.

For rows a,b write `s_ab=r-(GG^T)_ab=m-D_ab`. The number of legal
rectangles is

    M=sum_(a<b) s_ab^2=h m^2+E/2.                    (4)

The linear term vanishes because the defect row sums vanish. Equations
(2)-(4) give the inexpensive bound

    Var(delta | G) <= Bmax^2 M/h^2 - mu(G)^2,         (5)

where mu(G) denotes the unbiased proposal drift. For either modified kernel,
the raw second moment is also at most Bmax^2 M/h^2, but its variance is
not obtained by subtracting the *unbiased* mean squared. The executable
labels the exact drift/variance audit as unbiased for this reason.

## Exact global drift

For a row pair let

    Z_ab=sum_(k != a,b)(D_ak-D_bk)^2,
    T_ab=sum_(k != a,b) a_k b_k,

where a_k and b_k count the ones of row k in A and B. Summing (1) over
x in A and y in B uses

    sum z_k = -s_ab(a_k-b_k),
    sum z_k^2 = s_ab(a_k+b_k)-2a_k b_k.

Column regularity gives `sum_(k != a,b)(a_k+b_k)=2s_ab(r-1)`.
Therefore the legal increment sum for this row pair, divided by four, is

    -s_ab Z_ab + 2s_ab^2(r-1) - 2T_ab.              (6)

The following identities close the full sum:

    sum_(a<b) Z_ab=(v-1)E,

    sum_(a<b) D_ab Z_ab
       = -tr(D^3)-sum_(a != b)D_ab^3,

    sum_(a<b) T_ab
       = h lambda m^2 -(m+1)E/2
         +(1/2)sum_(x != y)P_xy^3.                 (7)

For the first two, expand
`Z_ab=||D_a-D_b||^2-2D_ab^2` and use D1=0. For the last, count by
column pairs. If `C_xy=(G^TG)_xy`, then

    sum_(a<b)T_ab=sum_(x<y) C_xy(r-C_xy)^2.

Every row counted in C_xy has ones in both columns, so is distinct from
the two alternating rows. Expanding `C_xy=lambda+P_xy`, and using the
zero sum and squared sum of P, gives (7).

Substituting (4) and (7) into (6) proves

    mu(G)=4/h^2 [C-v lambda E-tr(D^3)
                -sum_(a != b)D_ab^3-sum_(x != y)P_xy^3],
    C=v(v-1)m^2 lambda.                             (8)

No independence, random-row approximation or Hadamard existence assumption
enters this identity.

## A uniform drift bound above cubic energy

On the all-one orthogonal complement, D is GG^T-mI, so all its
eigenvalues are at least -m. Thus `tr(D^3)>=-mE`. The off-diagonal
entries of D and P are at least -lambda, giving each entrywise cubic
sum at least -lambda E. Since

    v lambda-m-2lambda=(2m-1)(2m-3)=K>0,

equation (8) implies

    E[delta | G] <= a-bE,
    a=4C/h^2, b=4K/h^2, E_star=a/b=C/K.            (9)

Here `0<b<1`, `b~1/(4m^2)` and `E_star~4m^3`. Every two-switch local
minimum therefore has energy at most E_star. Replacing positive
increments by zero can only reduce the expected increment, so (9) holds
also for the downhill kernel, including its neutral moves. The same
argument applies to Metropolis: only positive increments are attenuated.

There is also a uniform state bound. Each off-diagonal entry d lies in
[-lambda,m], and `(d+lambda)(m-d)>=0` gives `d^2<=d+m lambda`.
Summing and using the zero defect sums proves

    E <= E_max=v(v-1)m lambda.                      (10)

## High-probability entrance to a cubic-energy region

For each implemented policy, conditional (9) and iteration give

    E[E_t | G_0] <= (1-b)^t E_0+E_star.

Choose any integer T satisfying `(1-b)^T E_max<=E_star`. Then from
every starting state the expected energy after T proposals is at most
2E_star. Markov's inequality gives probability at least 1/2 of energy
at most 4E_star at that time, hence of hitting that region during the
block. The same statement holds conditional on every preceding history.
For its first hitting time tau,

    P(tau>sT) <= 2^(-s).                            (11)

The executable gives an integer-only sufficient budget. Let

    L=ceil(log_2(E_max/E_star)), T=ceil(L/b),
    s=ceil(log_2(1/epsilon)).

For m>=2 the ratio is `K/m>1`. Since
`(1-b)^T<=exp(-bT)<=2^(-bT)<=2^(-L)`, this T suffices.
Moreover `E_max/E_star=K/m=O(m)`, so

    sT=O(m^2 log(m) log(1/epsilon)).

The theorem applies at every m>=2. It reaches only a region with energy
of order m^3. It does not state that a default short CLI run executes this
budget, and it does not identify that region with the terminal threshold.

## The remaining terminal gap and the near-solution drift

For a regular core, border `2G-J` by an all-one row and column to obtain
a sign matrix H of order n=4m. Direct multiplication gives

    HH^T-nI = diag(0,4D), F(H)=16E.

Its zero states are exactly real Hadamard matrices. The support/modulus
argument in [the signed Gram threshold proof](signed_gram_threshold.md)
with modulus four gives, for E>0,

    4m < E+4sqrt(E),
    E > Delta_m=4(sqrt(m+1)-1)^2.                   (12)

Thus `E<=Delta_m` forces E=0, but this is a linear-energy region. The
fourth-moment note [records the corresponding sampling precision](signed_birkhoff_moments.md).
The cubic hitting bound (11) does not bridge this gap.

The unmodified walk has the opposite mean drift near zero. Each of the
three cubic terms in (8) has absolute value at most E^(3/2), so

    mu(G) >= 4/h^2 [C-v lambda E-3E^(3/2)].        (13)

For each fixed 0<eta<4, the right side is uniformly positive at every
state with `E<=(4-eta)m^3` for all sufficiently large m. At E=0 every
legal switch has increment 8lambda>0. Uphill rejection consequently
makes solutions absorbing; the unbiased walk would leave them.

There is a sharper final-step diagnostic. Perform one legal switch on
any zero-energy core. The new state has E=8lambda; each defect is a
two-star matrix with entries 0,+1,-1. Its entrywise cubic sum and trace
cube vanish, so the legal-switch drift is

    [8lambda h m^2-32v lambda^2]/[h m^2+4lambda]
       ~8m > 0.                                   (14)

A decreasing second switch must meet both original rows and both
original columns in the following sense: it must intersect the original
row pair and intersect the original column pair. Indeed, if its row pair
avoids the original pair, the bilinear term in (1) has absolute value at
most four, while its column defect has absolute value at most one. Hence
its increment is at least `8lambda-24>0` when m>=5. Apply the same
argument after transposition. There are at most `(2v-3)^2` rectangles
meeting both pairs. The legal walk's descent probability at this state
is therefore at most

    (2v-3)^2/[h m^2+4lambda] = O(m^(-2)).           (15)

Every path first reaching zero has a one-switch perturbation as its
penultimate state. This diagnostic does not exclude a polynomial search
for its rare downward move, and does not by itself prove a trapping
basin. The [separate self-contained construction](signed_birkhoff_traps.md)
does prove positive-energy fixed-margin basins at all powers of two
n>=8192, including neutral paths. It rules out a universal zero-hitting
claim for nonincreasing two-switch walks, without making any claim about
the probability that a specified initializer enters those basins.

There is a deterministic repair for a supplied actual one-switch
perturbation, avoiding the rare final random proposal. For m>=3, precisely
the two switched rows of D have squared row norm 2lambda; all other rows
have squared norm zero or two. Indeed, the two changed rows have opposite
unit defects at exactly 2lambda other rows. Each of those other rows has
just two opposite unit entries in its defect row. The column defect has
the identical signature at the two switched columns. Since 2lambda>2,
the signatures identify one candidate rectangle using O(v^2) work.
`repair_one_switch` checks its exact increment is -E before changing the
state, then audits the repaired state and both full Hadamard Grams. At
m=2 the signature values coincide, so the function tests the bounded
menu of at most 441 pair proposals instead. It returns None without
mutation if the energy gate E=8lambda, either signature, or the candidate
increment check fails. The guarantee is for actual one-switch states;
E=8lambda alone is not asserted to characterize them. This optional
standalone repair changes neither the default walk nor its counters,
and does not escape the other basins proved in the trap note.

## What the Metropolis policy adds

The symmetric pair-proposal probabilities, including invalid holds,
allow the usual direct detailed-balance calculation. For two states
joined by one legal switch and energies E,E',

    exp(-E/T) min(1,exp(-(E'-E)/T))
      = exp(-E'/T) min(1,exp(-(E-E')/T)).

Thus the ideal unabsorbed real-probability kernel is reversible for the
finite Gibbs law proportional to exp(-E/T). The implementation evaluates
its acceptance probabilities with a floating exponential and seeded
pseudorandom draws; all matrices, increments, margins, energies and
solution certificates remain exact integers. Its upper drift bound (9)
uses only that nonpositive increments are accepted and positive ones are
attenuated, so does not require an exact machine Gibbs law.

Stopping at E=0 makes recognized solutions absorbing and changes that
stationary-law statement. Neither reversibility, finite-state recurrence
nor permission to take uphill steps establishes that zero-energy states
exist at a given order. No estimate here makes their Gibbs mass large or
proves their high-probability hitting. The policy supplies a concrete
bounded walk that allows uphill escape while retaining the cubic-energy
upper drift theorem.

## Implementation and verification scope

`theory/code/signed_birkhoff_walk.py` provides exact bitset states,
incremental integer defect/energy updates, all three policies and
finite seeded runs. All executable policies stop when they recognize
E=0. The reported `final_exact_unbiased_drift` audits the unabsorbed
proposal kernel, even at that stopping state. Absorbing at zero only
reduces its drift from a to zero, so the upper bound (9) and hitting
theorem remain valid. The program audits all margins and tracked defects at bounded
checkpoints and at termination. Energy-zero outputs include the literal
sign matrix encoded by row masks; both complete integer Gram products
are independently checked before a certificate is returned.

Walking, cubic trace audits and exhaustive variance audits have separate
explicit resource caps. The default command runs only 2000 proposals at
m=4 from the cyclic initializer:

```sh
python -m theory.code.signed_birkhoff_walk
python -m pytest -q theory/tests/test_signed_birkhoff_walk.py
```

The tests compare all proposals at m=2 against independent dense energy
recomputation, audit complete drift/variance sums on additional regular
controls at m=3,4, replay seeded walks and validate certificate, parameter
and resource boundaries. Known zero-energy controls verify the certificate
and near-solution formulas; their existence is not assumed by the walk
or the high-energy theorem. No large-order numerical campaign, new matrix
order, classification or Lean theorem is claimed.

## How a legal switch changes the number of failed pairs

Fix any regular core above, with \(n=4m\) and \(m\ge2\). Let
\(e_r,e_c\) count unordered pairs with a nonzero row or column defect,
and let \(S=e_r+e_c\). After adding the all-one border these are exactly
the failed pairs of the normalized sign square. Thus
\(p=S/[n(n-1)]\) is the failure probability for a uniform pair on a
uniformly chosen axis. Every non-Hadamard square satisfies
\(p\ge1/(n-1)\) by the [mixed pair bound](gram_pair_threshold.md).

Choose uniformly among all legal rectangles of the current state and
always make the switch. Denote the new count by \(S'\). Then
\[
 \mathbb E|S'-S-8(m-1)|\le C_m S,\qquad
 C_m=\frac4m+\frac{4(v-1)}{m^2}.
 \tag{16}
\]
In particular, \(\mathbb E S'\ge 8(m-1)+(1-C_m)S\). For \(m\ge20\)
we have \(C_m<1\). Even starting from a perfect square, one such
switch gives exactly \(8(m-1)>n\) failed pairs. Every imperfect input
has strictly larger expected output count. The same bound averaged over
any starting law rules out reaching the strict threshold
\(\mathbb ES'<n\) by an unconditional uniform legal switch.

To prove (16), write \(d_a,d_b\) for the degrees of the chosen rows in
the row defect graph, and \(f_x,f_y\) for the column degrees. Set
\(s=m-D_{ab}\), \(t=m-P_{xy}\). The two orientations of a disagreement
have \(s\) columns each on the chosen rows and \(t\) rows each on the
chosen columns. For each of the \(2(t-1)\) other rows that distinguish
\(x,y\), the switch changes its intersections with \(a,b\) by opposite
units. Each changed zero defect creates an edge. Each changed nonzero
defect either stays nonzero or disappears. It follows that
\[
 4(t-1)-2(d_a+d_b)\le\Delta e_r\le4(t-1).
 \tag{17}
\]
Transposition gives the column bounds with \(s,f_x,f_y\). In particular
every nonincreasing rectangle passes the filter
\[
             2(s+t-2)\le d_a+d_b+f_x+f_y.
 \tag{18}
\]
The absolute deviation in (16) is at most
\(4(|D_{ab}|+|P_{xy}|)+2(d_a+d_b+f_x+f_y)\). For independently
chosen uniform row and column pairs, the expected absolute defect sum
is at most \(mS/h\), since each nonzero defect has magnitude at most
\(m\). The expected degree sum is \(4S/v\). By (4), the probability of
legality is at least \(m^2/h\). Conditioning these nonnegative bounds
on legality proves (16).

The chance to preserve or decrease \(S\) admits the stronger estimate
\[
               \Pr(S'\le S) = O(p^2)
               \tag{19}
\]
with an absolute constant. For a changed third row, if either of its
two old defects is zero, their combined edge count cannot decrease.
Otherwise it can fall by at most two. Thus
\(\Delta e_r\ge-2\min(d_a,d_b)\). Combine this with the column version
of (17) to see that every nonincreasing rectangle satisfies
\[
      2(s-1)\le\min(d_a,d_b)+f_x+f_y.
      \tag{20}
\]
The transposed inequality holds as well.

First count rectangles on a pair with \(D_{ab}\ne0\). There are \(s^2\)
legal rectangles on these rows, so pairs with \(s\le1\) contribute at
most \(e_r\). For \(s\ge2\), (20) forces at least one of
\(\min(d_a,d_b),f_x,f_y\) to be at least \(s/3\). If the first is that
large, the total count is bounded by
\(9\sum_{a<b}d_a d_b\le18 e_r^2\). Otherwise a chosen column has
degree at least \(s/3\). There are at most \(6e_c/s\) such columns,
and each belongs to at most \(s\) legal rectangles on this row pair.
These choices contribute at most \(6e_r e_c\) in total. Interchanging
rows and columns bounds the contribution from \(P_{xy}\ne0\).

It remains to count rectangles with \(D_{ab}=P_{xy}=0\), for which
\(s=t=m\). At least two of the four chosen vertices must have degree
at least \(2(m-1)/3\). If only one did, take its axis as the row axis.
All three terms on the right of (20) would then be below \(2(m-1)/3\).
The same contradiction applies if none does. Both graphs together have
at most \(3S/(m-1)\) vertices of that degree. Each choice of two such
vertices specifies at most \(v^2\) rectangles. This gives \(O(S^2)\)
rectangles, since \(v/(m-1)\le7\). The preceding counts also sum to
\(O(S^2)\) for integer \(S\ge1\). When \(S=0\), every switch
increases it. Dividing by the at least \(hm^2\) legal rectangles
proves (19).

At states with \(p=O(1/n)\), finding even one nonincreasing rectangle
by independent uniform legal draws from the same state takes
\(\Omega(n^2)\) draws in expectation. If another proposal assigns
every rectangle at most \(L\) times its uniform legal probability, its
chance of nonincrease is at most \(O(Lp^2)\), even conditional on a
past search history when that bound holds conditionally. A proposal
chosen directly from the defect graphs can concentrate on the
rectangles allowed by (18) and (20).

Given the core and its defect graphs, the counting proof lists a set
of \(O(S^2)\) candidates containing every nonincreasing rectangle
in \(O(n^2+S^2)\) time. First record all defective pairs and bucket
the columns by degree. On each defective row pair, scan the columns
once to form the two disagreement lists and their membership flags.
If \(s\le1\) or \(\min(d_a,d_b)\ge s/3\), list all legal rectangles
on that pair. Otherwise scan the columns in decreasing degree down to
\(s/3\). For each that belongs to a disagreement list, take every
partner from the opposite list. Transpose this procedure, then
enumerate rectangles containing two vertices of degree at least
\(2(m-1)/3\), keeping legal rectangles with two clean pairs.
These lists may repeat a rectangle a bounded number of times. Their
total length is bounded by the count above. Scanning the disagreement
lists costs \(O(nS)\), which is \(O(S^2)\) at any imperfect square
since \(S\ge n\). At a perfect square the candidate list is empty.
Computing the exact change from the affected defect entries takes
\(O(n)\) per listed rectangle.

### The walk that holds on invalid rectangles

Return to independent, uniform row and column pairs. Switch whenever
their rectangle is legal and hold otherwise. Let \(S_j\) be the total
number of failed pairs after \(j\) such proposals. Write
\[
   B=8(m-1),\qquad \rho_0=m^2/h,\qquad
   a_m=4m/h+8/v=\rho_0 C_m.
\]
By (4), the actual acceptance probability is at least \(\rho_0\).
On a legal rectangle (17) bounds the difference between the increment
and \(B\). Averaging its nonnegative error bound over *all* rectangles
costs at most \(a_m S_j\), as in the proof of (16). On an invalid
rectangle the increment is zero. Consequently
\[
     \mathbb E[S_{j+1}\mid G_j]\ge (1-a_m)S_j+\rho_0 B .
\]
For all sufficiently large \(m\) the multiplier is positive. Iteration
from any starting law gives
\[
     \mathbb E S_t\ge (1-a_m)^t\mathbb E S_0+
             \rho_0B\sum_{j=0}^{t-1}(1-a_m)^j .
\]
Here \(\rho_0\to1/8\), \(B/n\to2\), and \(a_m=\Theta(1/n)\).
Thus **five unbiased proposals** at the end of any sampler give
\(\mathbb E S_5\ge(5/4-o(1))n\), above the target even when the
initial square is exact. More generally the resulting pair failure
probability is \(\Omega(\min\{t/n,1\})\) for integer \(t\ge1\).
For the chain that takes a uniform legal switch at every step the same
iteration uses \(C_m\) and \(B\) in place of \(a_m\) and \(\rho_0B\).
Both conclusions concern fixed observation times. Selecting proposals
by their defects or stopping at a verified matrix changes the law.
