# Recovering row labels and phases from anchor columns

Suppose the left panel \(A\) of a proposed square is already fixed. Take
\(k\ge1\) prescribed physical columns \(Z\) for its right panel. A full
transfer requires \(A^*Z=0\) and \(Z^*Z=NI_k\) at physical order \(N\).
These equations involve all physical rows. The restriction of \(Z\) to
one bank can have arbitrary row and column inner products.

Consider a full proposed donor \(H\) of order \(w\) for this bank. We
want to use distinct donor rows in specified physical slots, allowing
independent row phases, and to realize the \(k\) anchors by distinct
donor columns up to permutation and column phases. All entries and phases
are fourth roots. In this model one anchor removes all unknown row phases
when the row labels are known. Several anchors can determine the missing
row labels too.

### Matching one bank

Write entries as exponents of \(i\), with differences taken modulo four.
Let \(z_{p\ell}\) be the prescribed anchor entries for physical slot \(p\).
Guess distinct donor columns \(j_1,\ldots,j_k\). For a donor row \(s\)
and a physical slot \(p\), form the ordered differences
\[
 u_s=(H_{s j_\ell}-H_{s j_1})_{\ell=2}^k,\qquad
 v_p=(z_{p\ell}-z_{p1})_{\ell=2}^k .
\]
Here and in these formulas \(H_{sj}\) denotes the exponent. Absorb the
first column phase into the row phases and put \(\beta_1=0\). The
remaining column phases form a vector \(\beta\). A row injection
\(\sigma\) realizes the prescribed entries exactly when
\[
 u_{\sigma(p)}=v_p-\beta\quad\text{for every }p.
\]
Indeed, the necessary row phase is
\(\rho_{\sigma(p)}=z_{p1}-H_{\sigma(p)j_1}\). Substitution gives the
desired entries in every other anchor. Unselected rows may be left in
their original gauges. Apply the row phases to the whole donor, move the
ordered anchor columns to the front, and add their column phases. This
preserves the donor's full Gram.

One physical slot suffices to list the possible \(\beta\)'s. Assign that
slot to each permissible donor label \(s\) in turn and keep the distinct
differences \(v_p-u_s\). There are at most \(\min(w,4^{k-1})\), and
only one if any row label has been pinned. Once \(\beta\) is fixed, group
the donor rows by \(u_s\) and the slots by \(v_p-\beta\). If one class
has \(n\) donor labels, \(m\) physical slots and \(f\) valid fixed
matches, it contributes \((n-f)_{m-f}\) injections, where the falling
factorial is zero if \(m>n\). Distinct classes impose independent
constraints, so their counts multiply. An inconsistent fixed match
contributes no solutions.

At \(k=1\) all signatures are empty. With fixed row labels the only
guess is \(j_1\), giving \(w\) possibilities per nonempty bank and at
most \(w^4\) across four banks. With unknown labels, when all \(u_s\)
are distinct a fixed column tuple and \(\beta\) admit at most one
injection. Different \(\beta\)'s may still shift every row label together,
as happens in a Fourier matrix. One pinned label removes this residual
choice.

### How many anchor columns separate every row?

Suppose an exact four-bank transfer already uses the full donor columns
up to permutations and phases. Its \(w\) physical right column positions
then give a common indexing of the four donors. Choose a first physical
position and \(k-1\) further positions uniformly without replacement.
For any two distinct rows of one donor their coordinatewise quotient
has equally many \(1,-1\) entries and equally many \(i,-i\) entries,
by orthogonality. Each of the four values therefore occurs at most
\(w/2\) times. The two signatures agree if all \(k\) sampled quotients
have the same value. Conditional on agreement at the first \(a\) chosen
positions, the probability of preserving it is at most
\((w/2-a)/(w-a)\le1/2\) while any further agreement remains possible.
The collision probability for this pair is at most \(2^{1-k}\).

There are \(4\binom w2\) pairs across the four donors. Hence the
expected number of collisions is at most \(4w(w-1)2^{-k}\), strictly
less than one at \(k=\lceil2\log_2 w\rceil+2\). The full \(w\)
positions always separate the rows. Some set of at most
\[
     \min\{w,\lceil2\log_2 w\rceil+2\}
\]
physical positions thus separates all four donors at once. This
choice can be deterministic when the donors have been aligned. After
each chosen position, count the remaining colliding row pairs for each
unused candidate position. Their average is at most half the previous
count, so choosing a minimum gives the same bound.

One can restrict the correspondence search to separating donor-column
tuples. It then tests at most \((w)_k\) column tuples and \(w\) relative
phase vectors per tuple per bank. Each row matching is a signature lookup.
The logarithmic anchor bound gives \(w^{O(\log w)}\) labeled guesses for
four banks combined. This conditional bound assumes the physical anchors
are supplied and separate the donors in a transfer. Finding suitable
orthogonal columns in the left nullspace is a separate requirement. A
construction that repeats donor column labels can produce a different
completed donor; the bound on distinct original labels applies to the
column-permutation model above.

The finite replay compares literal labeled correspondences with direct
enumeration at order four, then scrambles the four donors used on the
right of the known order-14 transfer. Its anchor columns recover each
row matching once one row per bank is pinned.
[Code](../code/quaternary_donor_anchors.py) ·
[Tests](../tests/test_quaternary_donor_anchors.py)
