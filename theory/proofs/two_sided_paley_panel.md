# Recovering both sides of a corner from one square of sign entries

Fix $0<\varepsilon<13/30$. At every sufficiently large order $4\mid n$,
one can prescribe $a$ entire sign rows and $a$ entire sign columns
in the same real orthogonal square of squared scale $n$, with

$$
 n=a+b,\qquad a<b,\qquad d=b-a=O_\varepsilon(n^{17/30+\varepsilon}).
$$

In its remaining $b$-square corner, specify a square of side $b/2$.
**Every real orthogonal completion whose entries on this smaller
square are signs is an ordinary Hadamard matrix.** The smaller square
uses $n^2/16+O_\varepsilon(n^{47/30+\varepsilon})$ entries. Which
signs can occur together on it is the remaining existence question.
For each prescribed exterior there is at most one sign completion.
An exact polynomial-time test recovers it whenever it exists.
[Near-half source orders](partial_row_join.md) ·
[The lattice criterion for ordinary signs](pair_cover_sign_completion.md)

## Choosing the same exterior on both axes

Take $b=p+1$ just above $n/2$, with $p\equiv3\pmod4$ prime and
$a=n-b$ on the uniform dyadic grid of Hadamard orders. The near-half
prime estimate gives the displayed bound on $d$. It applies on this
side of $n/2$ in the same invertible residue class $p\equiv n-1$
modulo the grid step at all admissible $n$. It supplies more than
$O(\log n)$ primes in a window of the indicated size, so one may
also require $b$ to have an odd prime divisor.

Let $A$ be an order-$a$ Hadamard matrix. Form $a\times b$ sign
arrays $B,C$ by retaining rows of the normalized order-$b$ Paley
matrix. For $B$, choose $S$ consisting of the infinity column and
$(p-1)/2$ consecutive finite columns. Delete $d$ finite rows indexed
within that interval. There is room since $d=o(b)$. Keep the
infinity row. Do the same for $C$ with an independently chosen set
$T$. The cropped Paley calculation gives

$$
 2\mathbb Z^{|S|}\subseteq\operatorname{row}_{\mathbb Z}(B_{:,S}),
 \qquad
 2\mathbb Z^{|T|}\subseteq\operatorname{row}_{\mathbb Z}(C_{:,T}),
 \qquad |S|=|T|=b/2 .
$$

The assertion survives row permutations and row sign switches within
either array. The restrictions on the *omitted* rows are important.
[Proof over every prime field](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel)

The specified rows are $[A\ B]$, the specified columns are
$[A^{\mathsf T}\ C]^{\mathsf T}$, and they agree on $A$. The rows
are mutually orthogonal since $AA^{\mathsf T}+BB^{\mathsf T}=nI_a$.
The columns are mutually orthogonal by $A^{\mathsf T}A+CC^{\mathsf T}=nI_a$.
Write $D,E$ for the deleted rows of the corresponding two Paley
matrices, with switches on retained rows incorporated if necessary.
Every scaled orthogonal completion has the form

$$
 Y=\begin{pmatrix}A&B\\ C^{\mathsf T}&Z\end{pmatrix},\qquad
 Z=\frac{-C^{\mathsf T}A^{\mathsf T}B+E^{\mathsf T} W D}{b},
 \qquad W^{\mathsf T}W=nI_d .
$$

Indeed $[B;D]/\sqrt b$ and $[C;E]/\sqrt b$ are orthogonal bases.
In these coordinates the cross-Gram equations fix the leading block
of the corner to $-A^{\mathsf T}$ and both off-diagonal blocks to
zero. The remaining squared scale on the final block is $n$. This
also proves existence of a rational completion: $4\mid d$, and an
integral four-square quaternion block of squared scale $n$ can be
repeated to supply $W$.
[Parametrization of the join](partial_row_join.md#what-is-required-to-complete-the-join)

## Why the smaller square suffices

Consider any such $Y$ for which $Z_{T^c,S^c}$ consists of signs.
For a row of $Z$ indexed by $T^c$, every entry in its full row of
$Y$ outside $S$ is now a sign. Temporarily fill $S$ with any signs
so that the resulting row has the same parity of the number of minus
signs as the $a$ prescribed rows. They have a common parity because
their mutual Hamming distances are $n/2$. The temporary row has dot
products divisible by four with every one of them. The true row of
$Y$ has zero dot products there. If $y$ and $z$ are the temporary
and true entries on $S$, this gives $B_{:,S}(z-y)\in4\mathbb Z^a$.
The first lattice inclusion forces each entry of $z$ to be an odd
integer. The row norm is exactly $n$, so every entry in the row is a sign.

Every entry of $Y$ outside the row set $T$ is now a sign. Apply
the same argument to each column, using the retained columns
and the second lattice inclusion. The column norms force signs
everywhere in $T$ as well. Both passes use the same completion.
The transpose of the first pass alone would leave the block
$T\times S$ undecided.

## The unique possible sign completion

The exact sign constraints in this parametrization are

$$
   (E_{:,T^c})^{\mathsf T} W D_{:,S^c}
    -(C_{:,T^c})^{\mathsf T} A^{\mathsf T} B_{:,S^c}
        \ \in\ \{-b,b\}^{(b/2)\times(b/2)} .
$$

In fact no choices of signs need be enumerated. Put
$D_0=D_{:,S^c}$ and $E_0=E_{:,T^c}$, and similarly $B_0,C_0$ for
the retained rows in those columns. These two deleted-row panels
have integer column spans containing $2\mathbb Z^d$. For $D_0$, its rows
are indexed by a subset of the finite interval defining $S$, and its
columns by the complementary finite interval. The square augmented
zero-one matrix on these intervals is unimodular. Project its
columns to the constant coordinate and the $d$ deleted labels. The
resulting integer rows generate $\mathbb Z^{d+1}$. Transposing the
crossing of the two disjoint intervals reverses the quadratic
character sign. Complementing the binary incidence coordinates in
the presence of the constant coordinate is a unimodular change of
columns. Hence the sign vectors of $D_0$, of the form $\mathbf1-2v$
for the corresponding binary rows $v$, give the claimed generators.
The same proof gives the generators for
$E_0$. The square determinant behind this argument was evaluated
by Chapman.
[Interval lattice proof](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel) ·
[Chapman, Theorem 5](https://doi.org/10.4064/aa115-3-4)

Compute integral matrices $U,V$ with $E_0 U=D_0 V=2I_d$.
Since all entries of $E_0,D_0$ are signs, every column of $U$ and
$V$ has even sum. Thus $C_0U$ and $B_0V$ are even integral matrices.
Define the integer matrix
$$
     G=(C_0 U/2)^{\mathsf T} A^{\mathsf T}(B_0 V/2).
$$
If the residual block $Z_0=Z_{T^c,S^c}$ consists of odd integers,
the parametrization gives
$$
  4W=4G+bU^{\mathsf T}Z_0V,\qquad
  U^{\mathsf T}Z_0V\equiv0\pmod2 .
$$
Consequently $W$ is integral and $W\equiv G\pmod{b/2}$ entrywise.
Each entry of $W$ has magnitude at most $\sqrt n$. Since
$b/2>2\sqrt n$ for every sufficiently large target, there is at most
one possible value per entry. Form $W_*$ by centered modular
reduction of $G$ modulo $b/2$, rejecting immediately if any entry
has square exceeding $n$ (a tie in centered reduction also fails).

It suffices to check
$$
  W_*^{\mathsf T}W_*=nI_d,\qquad
  E_0^{\mathsf T}W_*D_0-C_0^{\mathsf T}A^{\mathsf T}B_0
      \equiv bJ\pmod{2b}.
$$
The first equation produces a real orthogonal completion. The second
makes every residual entry an odd integer. In the two passes above
an odd integer outside $S$ can be replaced temporarily by the sign
congruent to it modulo four. At least one temporary sign in $S$
is free to set the row parity. Thus the same proof makes the entire
row odd integral, and its squared norm $n$ forces signs. The column
pass gives the full result. Conversely, a Hadamard completion
necessarily gives precisely this candidate and passes both checks.
This is an exact decision and recovery procedure for the fixed three
blocks. Integer right inverses can be computed directly by inverting
the augmented unimodular interval matrix and projecting as above.
Its cofactors have $O(b\log b)$ bits by Hadamard's determinant bound.
The remaining matrix operations also use polynomially many bit
operations in $n$.

The congruence also determines the parity of every entry of $W$.
In the normalized Paley source the finite columns have sum zero.
Adding back the omitted rows gives
$\mathbf1^{\mathsf T} C_0 U/2=-\mathbf1^{\mathsf T}E_0U/2
=-\mathbf1^{\mathsf T}$, and likewise for $B_0V/2$. A switch on a
retained row changes the sum by an even integer in every coordinate,
because each column of $U,V$ has even sum. Since $A$ is all ones
modulo two and $b/2$ is even, $W\equiv G\equiv J\bmod2$.
Thus a block-diagonal quaternion input with $d>4$, though exactly
orthogonal at scale $n$, cannot give a sign corner for this exterior.

### Constructing an odd residual matrix of the prescribed norm

There is an exact threshold for a rank-four change. Let $n=4m$ and
$d=4s$, with $m,s$ positive and odd. There exist two integral
$d$-square matrices of Gram $nI_d$, one even in every entry and the
other odd in every entry, whose difference has rank at most four,
**if and only if $d\le4\sqrt n$**. The proof gives their entries
explicitly. The rank bound below supplies the converse.

For every positive odd
integer $h$ with $s\le h\sqrt n$, there is a rational $d$-square
matrix $W$ such that $W W^{\mathsf T}=nI_d$ and every entry of $hW$
is an odd integer. In particular, **$W$ can be integral for every
$d\le4\sqrt n$** in this parity class. The denominator in the
physical corner $Z$ still involves $b$.

Indeed, $nh^2-s^2$ is positive and congruent to three modulo
eight. By the three-square theorem it equals $y_1^2+y_2^2+y_3^2$,
with all three $y_i$ odd. Choose their signs so that
$s+y_1+y_2+y_3$ is divisible by four. Apply the symmetric
order-four Walsh matrix, with first row all ones, to
$(s,y_1,y_2,y_3)^{\mathsf T}$ and divide by four. The other three
Walsh rows reverse two odd entries, so all four resulting numbers
$x_i$ are integers. They satisfy
\[
             \sum_{i=1}^4 x_i=s,\qquad \sum_{i=1}^4 x_i^2=mh^2 .
\]
[Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html)

Take $L_i=2x_i I_s-J_s$. These four symmetric matrices commute,
and every entry is odd. Since $J_s^2=sJ_s$, we have
\[
 \sum_{i=1}^4 L_i^2=4mh^2I_s+4\Bigl(s-\sum_i x_i\Bigr)J_s
                    =nh^2I_s .
\]
Set
\[
 hW=\begin{pmatrix}
 L_1&-L_2&-L_3&-L_4\\
 L_2& L_1&-L_4& L_3\\
 L_3& L_4& L_1&-L_2\\
 L_4&-L_3& L_2& L_1
 \end{pmatrix}.
\]
The commutativity cancels the off-diagonal Gram blocks. This proves
both Gram identities. For $s>1$ the off-diagonal entries of each
$L_i$ are $-1$, so $h$ is the least common denominator of this $W$.

For every sufficiently large $n\equiv4\pmod8$, take the prime just
above $n/2$ in the near-half split. This gives $d=O(n^{21/40})$
with $8\mid a$ and $b\equiv4\pmod8$. For any fixed odd prime
$\ell$, the first power $h=\ell^k$, $k\ge0$, with $h\sqrt n\ge s$
satisfies $h=O_\ell(n^{1/40})$. With the normalized donor arrays,
the row and column sign choices in the parity calculation make
the entries of $(hb/4)Z$ odd integers. In $[X,2X]$, outside
$O_A(X/(\log X)^A)$ exceptional targets for every fixed $A>0$,
the sharper split has $d=O_\epsilon(n^{1/15+\epsilon})$.
Fix $0<\epsilon<1/2-1/15$ there and take $h=1$. At those targets
the residual satisfies the exact norm and entry parity tests
simultaneously over the integers. For an ordinary Hadamard matrix
one must still meet the exterior-dependent congruence modulo $2b$.
[Uniform and almost-everywhere splits](partial_row_join.md) ·
[Parity calculation for normalized arrays](partial_row_join.md#three-sign-blocks-at-every-sufficiently-large-order)

The parity calculation permits orientations of $A$ that avoid the
shared all-ones row obstruction. Starting from normalized $A$, change
the signs of an even number of rows and an even number of columns.
For the new binary array $N=(J-A)/2$, every row and column still has
even weight, and the total weight is divisible by four. Indeed all
these weights were multiples of four initially. Switching rows first
changes the total by a multiple of four and preserves evenness of
the column weights after the last row switch. The column switches
then preserve the total modulo four and restore even row weights.
For arbitrary sign columns $c,f$, expansion in their negative bits
now gives $c^{\mathsf T}N^{\mathsf T}f\equiv0\pmod4$, the identity
needed for the corner parity. Under independent uniform even row and
column switches, any specified row agrees up to sign with any fixed
head with probability at most $2^{2-a}$, and the same holds on the
other axis. The union bound over $2ab$ comparisons is less than one
for large $a\sim b$. Thus the norm and parity results can be realized
with no column of $C$ proportional to a row of $A$ and no column of
$B$ proportional to a column of $A$.
[Paley obstruction from a proportional head](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions)

There is simultaneous control of the size of the correction to the
corner. Start with $W$ in that row and column orientation and write
$K=C^{\mathsf T}A^{\mathsf T}B/b$. Negate an even number of rows of
$W$, using a diagonal sign matrix $S$. This keeps its row and column
sums zero modulo four over the rationals with odd denominator, so
the same parity calculation applies. For some such $S$, the
corresponding $Z$ satisfies
\[
           \max_{i,j}|Z_{ij}+K_{ij}|
              \le \frac{\sqrt{2nd\log(8b^2)}}{b},
\]
where the logarithm is natural. To see this, first use independent
uniform row signs. For fixed columns $e,f$ of $E,D$, the sum
$e^{\mathsf T}SWf$ has independent signs with squared coefficients
summing to $\|Wf\|^2=nd$. Its exponential moment at $t$ is at most
$\exp(t^2nd/2)$ by $\cosh u\le\exp(u^2/2)$. The two-sided tail at
$x$ is at most $2\exp(-x^2/(2nd))$. Conditioning on an even number
of sign changes costs at most a factor of two. At the displayed
threshold the union bound over the $b^2$ entries costs at most one
half. On the uniform split the upper bound is
$O(n^{-19/80}\sqrt{\log n})$. Its centre $-K$ depends on the
prescribed exterior and can itself be far from a sign.

**Four directions suffice for the extra denominator.** We can arrange
that $W$ differs from an integral matrix $W_0$ with the same two Grams by
a matrix of rank four. This holds on the uniform split. In fact the
following argument works for arbitrary odd $s$ with $1\le s\le m$
when $n=4m$ is sufficiently large. If $s\le\sqrt n$, use $h=1$,
$t=s$ and $v=\mathbf1_s$. Otherwise choose the least power $h$ of
a fixed odd prime $\ell$ with $s/h\le\sqrt n-8$. Choose the least
integer $t\ge s/h$ with $ht\equiv s\pmod8$. Then $t<\sqrt n$ is
odd, $h=O_\ell(1+s/\sqrt n)$ and $0\le (ht-s)/8<h<s$ for large $n$.
Take $v\in\mathbb Z^s$ with $(ht-s)/8$ coordinates equal to three and
all others equal to one. It has a unit coordinate and $v^{\mathsf T}v=ht$.

Use the four-square calculation above with prescribed sum $t$
and squared norm $m$ to obtain integers $x_i$. In the same block array
use $2x_i I_s-P$ in place of $L_i$, with $P=vv^{\mathsf T}/h$.
Now $P^2=tP$, so the Gram is $nI_d$. All entries of $hW$ are odd.
Deleting $P$ from all four blocks gives $W_0$, also of Gram $nI_d$.
More precisely,
\[
             W-W_0=-L(1,1,1,1)\otimes vv^{\mathsf T}/h ,
\]
where $L$ denotes the displayed four-by-four quaternion array on
scalar inputs. Its value at $(1,1,1,1)$ has determinant $16$.
Consequently, for $h>1$ the image of $hW$ modulo $h$ is isomorphic
to $(\mathbb Z/h\mathbb Z)^4$. This follows since one entry of $v$
is one and $16$ is invertible modulo $h$. Signing rows or columns
preserves that image size and the two Gram identities. The change it
induces in the physical corner relative to the same orientation of
$W_0$ has rank exactly four, since $D$ and $E$ have full row rank.

This denominator is asymptotically optimal among rank-four changes
of even integral orthogonal matrices. More generally, let $V_0$ be
any even integral $d$-square matrix with Gram $nI_d$. Suppose $V$
has the same Gram, $hV$ is odd integral, $h$ is odd and
$\operatorname{rank}(V-V_0)=r$. Every entry of $h(V-V_0)$ has
absolute value at least one. On the other hand its largest singular
value is at most $2h\sqrt n$, by the triangle inequality. Therefore
\[
            d^2\le h^2\|V-V_0\|_F^2\le 4r h^2 n .
\]
For $r\le4$ this forces $h\ge s/\sqrt n$. If the prime divisors of
$h$ are free, the preceding construction may take the least odd
$h\ge s/(\sqrt n-8)$ when $s>\sqrt n$. As $n\to\infty$ with
$s/\sqrt n\to\infty$, this upper bound divided by the lower bound
tends to one. With $h=1$, every even integral base instead requires
rank at least $\lceil d^2/(4n)\rceil$. In particular the splits
$d\asymp n^{21/40}$ require rank $\gg n^{1/20}$ to reach an odd
integral residual by this route.

The dimension threshold in the integral construction reflects a
restriction of this formula. Suppose one substitutes any symmetric
integral matrix $P$ of odd entries with $P^2=tP$ and $t>0$.
Reduction modulo two gives $J_s^2=J_s$, so $t$ is odd. The idempotent
$P/t$ over $\mathbb Z_{(2)}$ splits the free module as its image
plus its kernel. Both are free. Reducing this direct sum modulo two
shows that the rational rank of $P$ equals the binary rank of $J_s$,
which is one. Since $P$ is positive semidefinite and its diagonal
entries are odd, $t=\operatorname{tr}P\ge s$. The four-square
condition $\sum x_i=t$, $\sum x_i^2=m$ gives $t\le 2\sqrt m=\sqrt n$.
Thus this entire class of integral substitutions requires $s\le\sqrt n$.

The finite replay checks both full Grams after inserting the new
residual into rational squares of orders 20, 60, 100, 140 and 188,
including denominators $1,3,5,9$ in the residual. It uses integer
arithmetic after clearing the common denominator.
[Exact join tests](../tests/test_odd_denominator_frames.py)

To see the limitation of the two linear passes, let $q$ be an odd
prime dividing $b$, as allowed above. The full Paley matrix modulo
$q$ has self-orthogonal row span, of dimension at most $b/2$.
Thus $\dim\ker B,\dim\ker C\ge b/2$ over $\mathbb F_q$.
The homogeneous cross equations $B\Delta^{\mathsf T}=C\Delta=0$
allow a space of corner variations of dimension
$(\dim\ker B)(\dim\ker C)\ge b^2/4$. Fixing fewer than $b^2/4$
individual entries leaves a nonzero variation compatible with these
linear equations over $\mathbb F_q$. The real quadratic norm
conditions and the bounded lift of the modular residue give much stronger constraints on actual completions.

The construction gives a compatible orthogonal exterior at each
target order and enforces both parity-lattice conditions without a
randomness hypothesis. An ordinary sign square of the required Gram
still needs an exterior whose computed $W_*$ passes both checks.
For example, if a column of $C$ coincides up to sign with a row of
$A$, the near-half Paley support bound rules out completion for
large $n$. This excludes the shared all-ones normalization.
[Prescribed-line obstruction](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions)

## A gap for the norm of a congruence-compatible corner

Keep the same three sign blocks. Suppose an integer matrix $W$ satisfies the
corner congruence modulo $2b$ above. Form $Y$ by the displayed block formula,
with no norm restriction on $W$. The first $a$ rows are still orthogonal to
every other row, and the same holds for the first $a$ columns. Indeed
$BD^{\mathsf T}=CE^{\mathsf T}=0$. The congruence makes the smaller square
odd integral. In the first parity pass, replace each already known odd
integer by its representative in $\{-1,1\}$ modulo four. This proves that
the entire row is odd integral. Applying the column pass in the same way
proves that every entry of $Y$ is odd integral. Neither pass uses a norm.

In fact the two Gram defects are

$$
 YY^{\mathsf T}-nI=0_a\oplus E^{\mathsf T}K E,\qquad
 Y^{\mathsf T}Y-nI=0_a\oplus D^{\mathsf T}K'D,\qquad
 K=\frac{WW^{\mathsf T}-nI_d}{b},\quad
 K'=\frac{W^{\mathsf T}W-nI_d}{b}.
$$

For the first identity, the mixed terms in $ZZ^{\mathsf T}$ vanish by
$BD^{\mathsf T}=0$. The two remaining terms are
$aC^{\mathsf T}C/b$ and $E^{\mathsf T}WW^{\mathsf T}E/b$. Use
$C^{\mathsf T}C+E^{\mathsf T}E=bI$. Transposition gives the other identity.
The diagonal of either defect is divisible by eight since odd squares
are one modulo eight. All off-diagonal entries are divisible by four.
Indeed each row, read as signs modulo four, has the same parity of minus
signs as a retained sign row, by orthogonality to that row. This gives a
common parity for all rows and similarly for all columns.

Write $\Delta_0=E_0^{\mathsf T} K E_0$. From $E_0 U=2I_d$ we obtain
$4K=U^{\mathsf T}\Delta_0 U$. The preceding divisibilities show that
$K$ is integral and its diagonal is even. The same holds for $K'$.
Moreover $K+2I=(WW^{\mathsf T}+dI)/b$ is positive definite. Hence all
diagonal entries of $K$ are nonnegative. If one is positive,
$\lambda_{\max}(K)\ge2$. If they all vanish but $K\ne0$, a two-coordinate
principal submatrix with a nonzero off-diagonal gives $\lambda_{\max}(K)\ge1$.
In particular the relative squared Frobenius defect satisfies

$$
 \|WW^{\mathsf T}-nI_d\|_F^2=0
 \quad\text{or}\quad
 \|WW^{\mathsf T}-nI_d\|_F^2\ge 2b^2 .
$$

There is a separate trace test for signs. Since $EE^{\mathsf T}=bI_d$,
$\|Y\|_F^2-n^2=b\operatorname{tr}K=\|W\|_F^2-nd$.
It is either zero or at least $2b$. At zero, all $n^2$ odd entries of
$Y$ have absolute value one. Orthogonality then depends on the
off-diagonal entries of $K$.

## A gap proportional to the order for the squared operator norm

The smaller square also rules out a defect supported on disjoint pairs.
Suppose $\lambda_{\max}(K)<2$. The trace test gives a sign square
because every diagonal entry of $K$ must be zero. Every off-diagonal
entry belongs to $\{0,1,-1\}$, by positivity of the two-coordinate
submatrices of $K+2I$. For each column of $E_0$ write its sign vector as
$e=\mathbf1-2v$. The corresponding row of $Y$ has squared norm $n$,
so $\sum_{i<j}K_{ij}e_i e_j=0$. Put
$h_i=\sum_{j\ne i}K_{ij}$ and $h=\sum_{i<j}K_{ij}$. Reduction gives

$$
 h-2\sum_i h_i v_i\equiv0\pmod4 .
$$

Thus $h$ is even, and the binary affine function
$h/2-\sum_i h_i v_i$ vanishes on all these columns. The augmented
vectors $(1,v)$ span $\mathbb F_2^{d+1}$ by the unimodular interval
calculation above. Therefore each $h_i$ is even. Every nonisolated
vertex of the graph of the nonzero entries of $K$ has degree at least two.
Pick such a vertex and two neighbors. If the neighbors are adjacent, their
signed triangle has an eigenvalue $2$ or $-2$, contrary to
$-2<\lambda_{\min}(K)\le\lambda_{\max}(K)<2$ by interlacing.
Otherwise the three vertices induce a path, with largest eigenvalue
$\sqrt2$. This proves the gap

$$
  YY^{\mathsf T}=nI\ \text{and }Y\text{ is Hadamard},\qquad\text{or}\qquad
                 \|W\|_{\rm op}^2\ge n+\sqrt2\,b .
$$

For any law supported on congruence-compatible exteriors and corners at
this order, taking expectations now gives

$$
 \Pr(Y\text{ is Hadamard})\ \ge\
 1-\frac{\mathbb E\|W\|_{\rm op}^2-n}{\sqrt2\,b}.
$$

The right-hand side is positive if the excess in the expected squared
norm is less than $\sqrt2\,b$. Both the congruence support and this upper
estimate would have to be established for the same law. The orientation
equations can recover the last group of row switches for a consecutive
deletion at every sufficiently large order.
[Row orientations of the exterior](paley_orientation_codes.md)

## How often a uniform pair sees a defect

Fix a near-half split at the target order, and put $L=b/2-d$. Allow
the exterior and $W$ to vary. For each draw assume only that its
corner satisfies the congruence modulo $2b$. Let $p_n$ be the
probability that two distinct labels, chosen uniformly on an
independently chosen axis, have nonzero inner product. Either axis
may be used, including a fair choice between the two. Then

$$
 \Pr(Y\text{ is Hadamard})\ \ge\
 1-\frac{n(n-1)}{L(L-1)}\,p_n,\qquad
 \frac{L(L-1)}{n(n-1)}=\frac1{16}+o(1).
$$

Here the draws can have odd entries larger than one. If every draw is
already a sign square, the denominator $L(L-1)$ can be replaced by
$L^2$. In particular, an upper bound $\limsup p_n<1/16$ gives a positive
success probability bounded away from zero at all sufficiently large
orders. A bound $p_n=o(1)$ gives success probability tending to one.

To prove the claim, take a nonzero real vector in the row span of $E$.
It is the transpose of the full Paley matrix applied to a vector
supported on the $d$ deleted finite positions. Its finite output has
at least $b/2-d=L$ nonzero coordinates. Indeed if $f$ denotes the finite
input and $g$ the finite output, the prime-field Paley support inequality
gives $|\operatorname{supp} f|+|\operatorname{supp}g|\ge(p+1)/2$.
Transposition reverses the sign of the character term in the finite
convolution and interchanges the two frequency classes in that proof.
This support bound holds for real linear combinations and on both sides.
[Paley support calculation](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions) ·
[Tao's uncertainty principle, Theorem 1.1](https://arxiv.org/abs/math/0308286)

If $K\ne0$, then $E^{\mathsf T} K E\ne0$ because $E$ has full row
rank. A nonzero column has at least $L$ nonzero coordinates. Each of
the corresponding rows has at least $L$ nonzero entries, at most one
of them on the diagonal. Hence at least $L(L-1)$ ordered pairs of
different rows fail. For a sign square the diagonal vanishes, so at
least $L^2$ ordered pairs fail. The column defect is also nonzero
and has the same lower bound using $D$. If $K=0$, the odd entries of
$Y$ and its row norms force every entry to be a sign. Averaging this
dichotomy proves the probability bound.

To apply the statement to trials on arbitrary exteriors, let $Q$ be the
event that the computed candidate passes the congruence. If $\Pr(Q)>0$,
the bound on the probability of success per original trial is
$\Pr(Q)[1-n(n-1)p_{n\mid Q}/(L(L-1))]$, where $p_{n\mid Q}$ is the
pair failure rate among accepted trials. An unconditional estimate of
these two quantities for some choice of exterior is still needed.

## Recovering a single sign row

There is also a test that only needs $A$, $B$ and one column $c$ of $C$.
The required right half of this row is a sign vector $z$ with $Bz=r$,
where $r=-Ac$. Since $A^{\mathsf T}A=aI_a$, we have $\|r\|^2=a^2$.
Writing $t=Dz$, the full source identity gives

$$
 bz=B^{\mathsf T}r+D^{\mathsf T}t,\qquad
 \|t\|^2=b^2-a^2=nd .
$$

Use the integral matrix $V$ above, with $D_0 V=2I_d$ and each column
sum even. Restrict the first equation to $S^c$ and multiply by
$V^{\mathsf T}/2$. The signs of $z$ give

$$
 t\equiv -(B_0V/2)^{\mathsf T}r\pmod b .
$$

Since $\sqrt{nd}=o(b)$, a sign solution forces each entry of $t$ to
be its centered residue. Substitution gives the only possible $z$.
Testing for signs decides existence (the displayed formula already
gives $Bz=r$). The calculation works for any specified sign prefix $c$,
without knowing the other columns of $C$. It can rule out an exterior
after just one incompatible prefix. Even when every row passes, the
remaining mutual orthogonality equations must be checked.

Uniformly sampling the left half $c$ is costly even for one row. Choose
the split with an odd prime $q\mid b$ and $q\nmid n$, as in the
[orientation proof](paley_orientation_codes.md). A solution requires
$c\in A^{-1}\operatorname{im} B$ over $\mathbb F_q$. Here $A$ is invertible
since $AA^{\mathsf T}=aI$ and $q\nmid a$, and $B$ has rank exactly $b/2$
by the Paley half-width minor and self-orthogonality. In this subspace,
$b/2$ coordinates determine the vector. A uniform sign prefix therefore
passes with probability at most $2^{-(b/2-d)}$, since $1$ and $-1$ are
distinct modulo $q$. The bound holds for every fixed orientation of the
retained rows. It leaves open correlated choices of the prefix and exterior.

For a complementary test one can start with an exactly orthogonal
rational corner at every order and sample an entry for odd integrality.
[Entry probabilities and conversion to the sign-pair target](paley_join_integrality_probability.md)

## A smaller nonadaptive test of the corner entries

Fix one exterior from the two-sided Paley construction at a sufficiently large order. For any \(0<\delta<1\), select
\[
 O\!\left(d^2\log^2(2d)+b\log(1/\delta)+1\right)
\]
corner positions. The selection uses the two deleted-row panels and independent randomness. With probability at least \(1-\delta\) over this *one choice of positions*, every real orthogonal completion taking sign values on all selected positions is Hadamard. The positions are chosen before inspecting a completion. The estimate holds for each fixed exterior, and allows the completion to be chosen after the positions are announced. For the stated near-half range and fixed \(\delta\), the count is \(o(n^2)\).

**Selecting the positions.** From \(E_0\) retain a column subset \(I\) generating the same integer lattice as all its columns. Start with \(d\) independent columns. Their absolute determinant is at most \(d^{d/2}\). As long as some panel column lies outside the generated lattice, add it. Its addition divides the index of the lattice in \(\mathbb Z^d\) by an integer of at least two. Thus
\[
                 |I|\le d+\lfloor(d/2)\log_2 d\rfloor .
\]
Use the same rule to select \(J\) from \(D_0\). Lattice membership and the required integer combinations can be computed in polynomial bit complexity by Hermite normal form. Index the two sets by their original physical corner labels. Include all positions \(I\times J\). Independently add \(m\) uniformly chosen distinct corner positions, allowing overlap with this first set.

**Why the grid leaves at most one candidate.** The two sublattices contain \(2\mathbb Z^d\), by the [interval lattice calculation above](#the-unique-possible-sign-completion). Choose integer matrices \(U,V\) with \(E_{:,I}U=D_{:,J}V=2I_d\). Each column of \(U,V\) has even sum, since the entries of the two panels are odd. If a real orthogonal completion has signs on \(I\times J\), its corner formula gives
\[
 4W=4G+bU^{\mathsf T}Z_{I,J}V,\qquad
 G=(C_{:,I}U/2)^{\mathsf T}A^{\mathsf T}(B_{:,J}V/2)\in\mathbb Z^{d\times d}.
\]
Reduction of the sign block modulo two shows that \(U^{\mathsf T}Z_{I,J}V\) is even. Hence \(W\) is integral and \(W\equiv G\pmod{b/2}\). Its entries have magnitude at most \(\sqrt n\), and \(b/2>2\sqrt n\) at these orders. Each entry therefore has at most one possible value. These conclusions apply to all real completions that pass the grid, even when their unknown entries were initially allowed to be irrational.

**What the random positions detect.** Let
\[
             L=\left\lceil\sqrt p-\frac{2d}{\sqrt p+1}\right\rceil,
              \qquad p=b-1 .
\]
For an integral \(W\) with \(W^{\mathsf T}W=nI_d\), the [Paley entry-support theorem](paley_join_integrality_probability.md#the-entry-test-and-its-probability) says that either the completion is Hadamard or at least \(L^2\) entries in its physical \(b\)-square corner fail to be odd integers. Indeed, all odd entries with the given row norms must be signs. Otherwise a nonzero leading residue of \(b(Z-\mathbf1\mathbf1^{\mathsf T})\) at a prime divisor of \(2b\) has at least \(L\) nonzero positions on each nonzero row and column. Its support consists of non-odd entries, each of which also fails the sign test.

If the grid admits an imperfect candidate, it is the only candidate. The additional positions miss its nonsigns with probability at most
\[
        \frac{\binom{b^2-L^2}{m}}{\binom{b^2}{m}}
                \le (1-L^2/b^2)^m\le e^{-mL^2/b^2}.
\]
Use the entire corner if necessary, and otherwise take \(m=\lceil(b^2/L^2)\log(1/\delta)\rceil\). Since \(d=o(b)\), we have \(L^2/b\to1\). The resulting test has the asserted size. The same random positions serve every orthogonal parameter over the given exterior, with no enumeration of parameters or search for a failing cell.

For a law on exteriors and real orthogonal completions sampled independently of the extra positions, write \(s\) for the probability that every selected cell is a sign. Then the actual probability of a Hadamard completion is at least \((s-\delta)/(1-\delta)\), since a Hadamard completion always passes and an imperfect one passes with probability at most \(\delta\). This gives no positive lower bound on \(s\) for the current exterior constructions. A passing candidate can be verified exactly by checking its full corner.

## When the linear equations already suffice for a sign corner

Let \(4\mid n\), \(n=a+b\), \(a<b\), and \(d=b-a\). Fix an
order-\(a\) Hadamard matrix \(A\) and two \(a\times b\) sign panels
\(B,C\) with \(BB^{\mathsf T}=CC^{\mathsf T}=bI_a\). Suppose the
rows of \(C\), followed by \(d\) rows \(E\), form an order-\(b\)
Hadamard matrix. We need two properties of \(E\).

1. The integer span of its columns contains \(2\mathbb Z^d\).
2. The \(\binom d2\) coordinatewise products \(E_i\circ E_j\),
   \(i<j\), are linearly independent over the reals. Each is
   perpendicular to the all-ones vector, so this is Schur
   independence of the omitted rows.

Under these hypotheses the sign corners \(Z\) completing the
prescribed panels to a Hadamard matrix are **exactly the binary
solutions of the following linear system**.
\[
       ZB^{\mathsf T}=-C^{\mathsf T}A^{\mathsf T},\qquad
       CZ=-A^{\mathsf T}B,\qquad Z_{ij}\in\{-1,1\}.
\]
This holds for every orientation of \(A\). Only the panel \(C\) needs
a prescribed set of omitted rows.

**Proof.** The equations are necessary by orthogonality. Conversely,
take a sign solution and write \(L=[C^{\mathsf T},Z]\) for the \(b\)
bottom rows of the square. Their Gram defect \(K=LL^{\mathsf T}-nI_b\)
annihilates \(C^{\mathsf T}\). Indeed
\[
       LL^{\mathsf T}C^{\mathsf T}
       =bC^{\mathsf T}-ZB^{\mathsf T}A=nC^{\mathsf T}.
\]
The columns of \(E^{\mathsf T}/\sqrt b\) are an orthonormal basis
of \(\ker C\). Hence \(K=E^{\mathsf T}GE/b\) for a symmetric \(G\)
of size \(d\), with \(G\succeq-nI_d\). The sign rows of \(L\) all
have squared norm \(n\), so \(K\) has zero diagonal. In particular
\(\operatorname{tr}G=\operatorname{tr}K=0\).

For each \(i\), take an integer vector \(u\) with \(Eu=2e_i\).
Its coordinate sum is even since every entry of \(E\) is odd.
Switch signs of the physical columns to make one of the first \(a\)
rows all ones. The first equation makes every bottom row
perpendicular to it, so in these coordinates \(L^{\mathsf T}u\)
has sum zero. Its entries are even. After division by two we have
an integer vector of even squared norm, since an integer and its
square agree modulo two. Column switches preserve the squared norm.
We conclude that \(8\mid\|L^{\mathsf T}u\|^2\). Also \(8\mid
n\|u\|^2\) because \(4\mid n\) and \(\|u\|^2\) is even. Thus
\[
       \frac{4G_{ii}}b
          = u^{\mathsf T}Ku
          = \|L^{\mathsf T}u\|^2-n\|u\|^2\ \in\ 8\mathbb Z .
\]
Each \(G_{ii}\) is a multiple of \(2b\) and is at least \(-n>-2b\).
Consequently all are nonnegative. Their sum is zero, so each one
vanishes. The diagonal equations for \(K\) now read
\(\sum_{i<j}G_{ij}(E_i\circ E_j)=0\). By the second hypothesis
the off-diagonal entries vanish as well. Thus \(LL^{\mathsf T}=nI_b\).
The top rows already have Gram \(nI_a\) and are perpendicular to
the bottom rows, proving the assertion.

**Placing the panel at almost every admissible order.** Fix
\(0<\varepsilon<4/15\) and \(M>0\). Apart from
\(O_{\varepsilon,M}(X/(\log X)^M)\) multiples of four in \([X,2X]\),
one can choose these panels with \(d=O_\varepsilon(n^{1/15+\varepsilon})\).
To see this, take the uniform dyadic grid step \(Q=(\log X)^{o(1)}\)
for Hadamard orders through \(2X\), enlarging it to at least eight.
Put \(h=\lceil X^{1/15+\varepsilon}\rceil\) and \(j=n/2+h\).
Koukoulopoulos's Theorem 1.3, applied with exponent \(\varepsilon/2\)
and scale \(2X\), supplies a prime \(p\equiv n-1\bmod Q\) in
\((j,j+h]\) apart from the stated exceptional set. Here
\(Q^2\le h/(2X)^{1/15+\varepsilon/2}\) eventually. The starts \(j\)
are distinct, and the theorem's logarithmic saving absorbs the
factor \(Q\) when we restrict to this one modulus. Thus \(b=p+1\)
is a Paley order, \(a=n-b\) is a positive grid order, and
\(2h<d\le4h+2=o(b^{1/3})\).
[Uniform dyadic grid](friable_packet_orders.md#exact-orders-for-every-odd-part) ·
[Koukoulopoulos, Theorem 1.3](https://arxiv.org/pdf/1405.6592#page=3)

In the normalized order-\(b\) Paley matrix, choose the \(b/2\)
finite rows in the square panel from Chapman's determinant formula.
The determinant has magnitude \(2^{b/2-1}\). Its columns therefore
generate the full lattice of vectors whose coordinates all have the
same parity, as this lattice has that index in \(\mathbb Z^{b/2}\).
Projecting onto any \(d\) of the chosen rows supplies \(2\mathbb Z^d\)
in their column span.
[Identification of the Paley panel](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel) ·
[Chapman, Theorem 5](https://www.impan.pl/shop/publication/transaction/download/product/83684#page=9)

Choose the \(d\) rows greedily from this pool. Given \(t\) chosen
rows, let \(V\) be the span of the all-ones vector and their pair
products. For each row \(h'\) of the full donor let \(U_{h'}\) be
the span of its entrywise products with the \(t\) rows. These
products are mutually perpendicular for fixed \(h'\). For a fixed
chosen row, its products with all donor rows form a full orthogonal
basis. Therefore \(\sum_{h'}P_{U_{h'}}=tI_b\), where \(P\) denotes
orthogonal projection. Each \(U_{h'}\) meeting \(V\) nontrivially
contributes at least one to the trace after projecting onto \(V\).
At most \(t(1+\binom t2)\) donor rows are excluded. This includes
each previously selected row, whose product with itself is one.
For \(0\le t<d=o(b^{1/3})\) the bound is smaller than \(b/2\).
An available row from the pool thus preserves independence at each
step. Take \(E\) to be the selected rows and \(C\) the rest. Any
\(a\) rows of an order-\(b\) Hadamard matrix give a suitable \(B\).
These choices supply the hypotheses. Existence of a binary solution
for some choice of the panels at each such \(n\) remains open.
[Greedy selection of Schur-independent rows](theta_schur_completion.md#selecting-the-missing-rows)

**Exact check.** In the order-12 example with \(a=4,b=8\), use the
two signed Sylvester row orders given in the join construction. The
matrix of the six pair products of \(E\) and the all-ones vector has
rank seven. The maximal minors of \(E\) have greatest common divisor
eight, the index of the parity lattice in \(\mathbb Z^4\). Enumerating
the \(2^8\) possible rows leaves four at each of the eight positions
after the first linear equation. Of the \(4^8\) choices, eight pass
the second equation. All eight have row Gram \(12I_{12}\).
[Signed source labels and an explicit completion](partial_row_join.md#what-is-required-to-complete-the-join)

## Odd residual squares with a correction of growing rank

The [odd residual norm condition](#constructing-an-odd-residual-matrix-of-the-prescribed-norm)
asks for an odd integral square \(W\) of side \(d=4s\) with
\(WW^{\mathsf T}=nI_d\), where \(n=4m\). The following construction
gives infinitely many coprime pairs \(s,m\) at each scale
\(d\asymp n^\delta\), \(1/2<\delta<1\), including \(\delta=21/40\).

**Extending an integral pair.** Let \(K,L\) be integral squares of side
\(h\), both with row Gram \(nI_h\). Suppose the entries of \(L\) are
even and \(B=(K-L)/t\) has odd integral entries, for a positive integer
\(t\). With \(J_t\) the all-ones square, put
\[
 W=L\otimes I_t+B\otimes J_t.
\]
Every entry is odd. On the constant direction in the second factor,
\(W\) acts by \(K\). On its orthogonal complement it acts by \(L\),
with multiplicity \(t-1\). Thus \(WW^{\mathsf T}=nI_{ht}\).
The nonzero singular values of \(W-L\otimes I_t\) are \(t\) times
those of \(B\). Its rank is at most \(h\) and at least \((ht)^2/(4n)\).
Indeed each entry of the difference has absolute value at least one,
so its squared Frobenius norm is at least \((ht)^2\). Its operator
norm is at most \(2\sqrt n\) by the triangle inequality.

**An explicit pair.** Suppose \(k,t\) are positive odd integers and
there is a skew Hadamard matrix \(H\) of order \(h=4k\), so
\(H+H^{\mathsf T}=2I\). Set \(r=(t+1)/2\). If integers \(x,y,z,w\)
satisfy
\[
 k-x-r^2=y^2+z^2+w^2,
 \qquad m=x^2+tx+kt^2,
\]
take \(R\) block diagonal with \(k\) copies of left multiplication by
the quaternion \(r+yi+zj+w\,ij\) in the basis \(1,i,j,ij\).
Then \(R+R^{\mathsf T}=2rI\) and
\(RR^{\mathsf T}=(k-x)I\). The matrices
\[
 K=2xI+tH,\qquad L=2(xI+tR),\qquad B=H-2R
\]
meet the hypotheses with \(n=4m\). For \(L\), expand its Gram divided
by four as \(x^2+2rtx+t^2(k-x)=m\). For \(K\) the same identity
follows from the two defining equations for \(H\). At a prescribed
pair \(m,s\), the recipe requires an odd divisor \(t\mid s\),
\(k=s/t\), and the square test
\[
 4m-(4k-1)t^2=(2x+t)^2
\]
in addition to the skew source and three-square condition.

To obtain the stated scales, take primes \(p\equiv11\bmod16\) and
\(k=(p+1)/4\equiv3\bmod4\). The ordinary skew Paley construction
supplies \(H\) of order \(p+1\). For fixed \(0<\theta\le1/2\), take
the largest \(t=2^\ell-1\le k^\theta\). For large \(k\), the integer
\(r\) is even and \(k-1-r^2\) is positive and \(2\bmod4\), hence a
sum of three squares by Legendre's theorem. Take \(x=1\). Now
\(m=kt^2+t+1\) is coprime to \(s=kt\), since \(m\equiv1\bmod t\)
and \(m\equiv2^\ell\bmod k\). This gives
\(\delta=(1+\theta)/(1+2\theta)\) throughout \([3/4,1)\).
The rank bounds above are both of order \(k\).

For \(1/2<\delta<3/4\), keep \(\theta=1/2\) and put
\(X=s^{1/(2\delta)}\). Choose \(x\equiv1\bmod4\) with
\(-2X\le x\le-X\). Then \(k-x-r^2\) is again positive and
\(2\bmod4\). Since \(X\gg\sqrt{k}\,t\) with ratio tending to
infinity, \(m\asymp X^2\), as required. We can impose
\(\gcd(m,s)=1\) in this choice. At each odd prime dividing \(t\),
exclude \(x=0\) modulo that prime. At each odd prime dividing \(k\),
exclude \(x=0,-t\). If \(\nu_p\le2\) distinct residues are excluded,
inclusion–exclusion and the Chinese remainder theorem give the count
\[
 \frac X4\prod_{p\mid s}(1-\nu_p/p)+O(3^{\omega(s)}).
\]
Here \(\omega(s)\) counts distinct prime factors. The product is at
least \(3^{-\omega(s)}\) and \(\omega(s)=o(\log s)\), since
\(s\ge\omega(s)!\). The count is positive for large \(s\). Throughout
these examples \(m\) is odd, as is required for an odd residual of
this width.

**A second independent square.** Let \(q=2k-1\) be a prime
\(5\bmod8\). A quartic character \(\chi\) of \(\mathbb F_q^\times\)
has \(\chi(-1)=-1\). Extend it by \(\chi(0)=0\) and define a skew
matrix \(S\) indexed by \(\{\infty\}\cup\mathbb F_q\) by
\(S_{uv}=\chi(v-u)\) at finite indices, \(S_{\infty v}=1\),
\(S_{v\infty}=-1\) and \(S_{\infty\infty}=0\). Then
\(SS^*=qI\). For two different finite rows the finite sum is \(-1\),
since the ratios \((v-u)/(v-u')\) for \(v\ne u'\) run once over
\(\mathbb F_q\setminus\{1\}\). Write \((1+i)S=X+iY\).
The real skew matrices \(X,Y\) commute and satisfy
\(XX^{\mathsf T}+YY^{\mathsf T}=2qI\). Every off-diagonal entry
of each is a sign. Put
\[
 P=\begin{pmatrix}0&I\\-I&0\end{pmatrix},\qquad
 T=\begin{pmatrix}X&Y\\Y&-X\end{pmatrix}.
\]
Then \(P,T\) are skew, \(PT+TP=0\), and \(TT^{\mathsf T}=2qI\).
The supports of \(I,P,T\) partition the square. Consequently
\(H=I+P+T\) is a skew Hadamard matrix of order \(4k\), and
\(PH^{\mathsf T}+HP^{\mathsf T}=2I\).

For integer \(x,y\) set \(M=xI+yP\). The Gram of \(K=2M+tH\)
is \(4mI\) with
\[
 m=x^2+y^2+t(x+y)+kt^2,\qquad
 4m=(2x+t)^2+(2y+t)^2+(4k-2)t^2.
\]
An even companion exists whenever \(k-x-y-2r^2=z^2+w^2\), with
\(r=(t+1)/2\) as before. To see this, choose a skew signed permutation
\(D\) anticommuting with \(P\). Explicitly take
\(D=\operatorname{diag}(D_0,-D_0)\), with \(D_0\) a direct sum
of \(2\)-by-\(2\) skew signed permutation matrices. Now \(I,P,D,PD\)
obey the quaternion identities. For \(R=rI+rP+zD+wPD\),
\(RR^{\mathsf T}=(k-x-y)I\) and
\(MR^{\mathsf T}+RM^{\mathsf T}=2r(x+y)I\).
It follows that \(L=2(M+tR)\) has the required Gram, and
\((K-L)/t=H-2R\) is odd. The two-square representation in this
construction still restricts the prescribed pair.

For a direct check of the first construction take \(p=43,t=3,x=1\)
and \((y,z,w)=(1,1,2)\). The resulting odd square has side \(132\)
and both Gram products \(412I\). For the quartic construction take
\(q=5,t=3,(x,y)=(-4,-2),(z,w)=(1,0)\). The side is \(36\)
and both Gram products are \(116I\). These identities were also
checked by integer multiplication of the two displayed constructions.
At the pairs covered here, use of the residual to complete a Hadamard
matrix still requires compatible source orders \(a,b\) with \(b-a=d\)
and the congruences for their chosen panels.

### An odd integral square at every target scale, with two marked entries per row

For every fixed \(B>0\) and every sufficiently large \(n=4m\), there
is a side \(d\) and an odd integral \(d\)-square \(W\) such that
\[
 n-d\asymp_B\frac{n}{(\log n)^B},\qquad
 WW^{\mathsf T}=W^{\mathsf T}W=nI_d .
\]
Outside two disjoint signed permutation matrices every entry is a
sign. In each row, the squares of the two marked entries sum to
\(n-d+2\), so each has absolute value at most \(\sqrt{n-d+1}\).
The same holds in each column. The construction admits
\(n^{1-o(1)}\) distinct choices of \(d\) in the stated range.

Put \(N=n/2\). We first find an odd prime \(q\) just below \(N\) and
integers \(u,v\) with \(N-q=u^2+v^2\). For odd \(m\) we impose
\(q\equiv5\bmod8\). For even \(m\) every such odd prime satisfies
\(q\equiv3\bmod4\), since \(N\equiv0\bmod4\) and an odd sum of two
squares is \(1\bmod4\).

Here are the details of the prime estimate, including the extra
condition for odd \(m\). Write \(r_2(j)\) for the number of ordered
signed representations of \(j\) by two squares. Let \(\chi_{-4}\),
\(\chi_8\), and \(\chi_{-8}\) be the primitive quadratic characters
of the indicated discriminants. Jacobi's identity and complete
multiplicativity give the Dirichlet convolutions
\[
 \frac{r_2}{4}=\mathbf1*\chi_{-4},\qquad
 \frac{\chi_8r_2}{4}=\chi_8*\chi_{-8}.
\]
For odd \(j\) represented by two squares, the only residues modulo eight
are \(1\), where \(\chi_8(j)=1\), and \(5\), where \(\chi_8(j)=-1\).

Set \(H=N/(\log N)^B\), \(Y=N-H\), and \(X=N-H/2\). Apply the
convolution theorem of Assing, Blomer and Li with shift \(f=N\) and
sign \(-1\), so \(Y<X<f\) and \(X+f\asymp X\). For each fixed \(A>0\)
their theorem gives
\[
 \begin{aligned}
 \sum_{Y<j\le X}\Lambda(j)\,\frac{r_2(N-j)}4
   &=C_N(X-Y)+O_A\bigl(N(\log N)^{-A}\bigr),\\
 \sum_{Y<j\le X}\Lambda(j)\,\frac{\chi_8(N-j)r_2(N-j)}4
   &=O_A\bigl(N(\log N)^{-A}\bigr).
 \end{aligned}
\]
For the first convolution the main coefficient is
\[
 C_N=L(1,\chi_{-4})
  \prod_{p\nmid N}\left(1+\frac{\chi_{-4}(p)}{p(p-1)}\right)
  \prod_{p\mid N}\left(1-\frac{\chi_{-4}(p)}{p}\right).
\]
Its first product is bounded below by a positive absolute constant
by absolute convergence, and its second is at least
\(\varphi(N)/N\gg1/\log\log(3N)\). For the second convolution the
two characters are distinct, both have conductor eight, and the
Möbius factors in both main terms are \(\mu(8)=0\).
[Assing, Blomer and Li, Theorem 2.2 and equation (2.1)](https://arxiv.org/pdf/2005.13915#page=4)

Prime powers of exponent at least two contribute at most
\(N^{1/2+o(1)}\) to either sum, since \(r_2(j)\le4\tau(j)=N^{o(1)}\)
for \(1\le j\le N\). The remaining \(j=q\) are odd primes, so
\(N-q\) is odd. For odd \(m\) take the half-sum or half-difference
which keeps \(N-q\equiv N-5\bmod8\). For even \(m\) take the full
first sum. With \(A>B+2\), each retained total is
\(\gg H/\log\log(3N)\). A single prime contributes \(N^{o(1)}\),
which proves the asserted count of distinct primes.

The estimate also supplies a direct sampler at a prescribed \(n\).
Draw \(u,v\) independently and uniformly from the integers between
\(-\lfloor\sqrt H\rfloor\) and \(\lfloor\sqrt H\rfloor\).
Test whether \(q=N-u^2-v^2\) is prime in \((Y,X]\) and satisfies the
required congruence. Each represented pair counted above lies in
this square and has weight at most \(\log N\). Hence the probability
of success on one draw is \(\gg_B1/(\log N\log\log N)\). For any fixed
\(a>0\), independent repetition returns a valid triple with failure
probability at most \(n^{-a}\) after \(O_{a,B}((\log n)^2\log\log n)\)
draws. These bounds count triples tested before writing the matrix.

For each prime found, take the conference matrix \(S\) used in the
preceding construction. At \(q\equiv5\bmod8\) use the quartic
character as above. At \(q\equiv3\bmod4\) use the quadratic character
in the same formula. It too takes the value \(-1\) at \(-1\), and now
the real and imaginary parts of \((1+i)S\) both equal \(S\).
In both cases the resulting \(P,T\) are skew, anticommute, satisfy
\(PP^{\mathsf T}=I\), \(TT^{\mathsf T}=2qI\), and have the stated
supports. Hence
\[
 W=(u+v)I+(u-v)P+T,\qquad d=2(q+1)
\]
has row and column Gram \(\bigl(2u^2+2v^2+2q\bigr)I=nI\).
The integers \(u,v\) have opposite parity, making both marked
coefficients odd. Finally \(n-d=2(N-q)-2\) lies between \(H-2\)
and \(2H-2\). This proves the bounds on the side and the entries.

The theorem chooses the side as a function of the target norm.
A prescribed side \(2(q+1)\) in this construction still requires
\(N-q\) to be a sum of two squares and \(q\) to meet its character
condition. The signs outside the two marked positions already form
a weighing matrix on their support. In this range, constructing an
order-\(n\) Hadamard matrix must also change some of those signs.
Indeed, filling the marked positions arbitrarily with signs gives a
matrix \(A\) with \(\|A-(I+P+T)\|_{\mathrm{op}}\le4\), since each
of the two changes has operator norm at most two. Thus
\(\|A\|_{\mathrm{op}}\le\sqrt d+4\). If \(A\) were a corner of an
order-\(n\) Hadamard matrix with adjacent \(d\)-by-\((n-d)\) panel
\(E\), then \(AA^{\mathsf T}=nI_d-EE^{\mathsf T}\) would have
eigenvalue \(n\) with multiplicity at least \(2d-n>0\). This would
force \(n-d\le8\sqrt d+16\), whereas the widths just proved satisfy
\((n-d)/\sqrt d\to\infty\).

## A full rational square with few exceptions on every row and column

For every sufficiently large multiple \(n\) of four there is a rational
\(n\)-square \(Y\) with both Gram products \(nI_n\) and at most
\(n^{2/3+o(1)}\) entries outside \(\{-1,1\}\) on **each** row and column.
All denominators divide one integer \(\ell\asymp n^{1/3}\).
An earlier integral frame concentrates its exceptional entries on a
small number of lines. The change of basis below gives more signs on
each of these lines, at the cost of allowing rational entries.
[Earlier integral frame](integral_near_sign_frames.md) ·
[Integral changes giving signs on half of each line](redistributing_integral_exceptions.md)

Take \(\ell=4\cdot3^{4j}\asymp n^{1/3}\) and \(q=\ell/4\).
Muzychuk and Xiang give a symmetric Hadamard matrix \(S\) of order
\(\ell\). A Paley conference matrix of order \(q+1\), tensored with
an order-four Hadamard matrix, gives a square \(C\) of side \(\ell+4\)
with entries \(0,\pm1\) and both Grams \(\ell I\). Every line of
\(C\) has exactly four zeros. Write \(C=[C_0\ C_1]\), where \(C_0\)
has \(\ell\) columns. The rational orthogonal matrix
\[
        U=\ell^{-1}C\,\operatorname{diag}(S^{\mathsf T},
                                         \sqrt\ell\,I_4)
\]
sends \(\binom S0\) to \(C_0\). Here \(\sqrt\ell=2\cdot3^{2j}\)
is an integer. Thus four formerly empty positions can share the
\(\ell\) sign columns, while each resulting row loses at most four
signs among them.
[Muzychuk and Xiang, symmetric Bush-type Hadamard matrices](https://arxiv.org/abs/math/0501026)

Let \(Q=n^{o(1)}\) be the dyadic step for which every positive multiple
of \(Q\) through \(n\) is a Hadamard order. Put
\[
 b=Q\left\lfloor\frac{n}{8\ell Q}\right\rfloor,\quad
 N=8\ell b,\quad r=n-N<8\ell Q .
\]
Start with the integral frame of order \(n\) and squared scale \(n\)
from the eight-sheet construction, using the donor \(H_b\otimes S\).
The first \(N\) coordinates are \(8b\) groups of size \(\ell\),
indexed by a sheet and an index of \(H_b\). Between any two groups
the sign part is a scalar sign times \(S\), since \(S\) is symmetric.
Only groups with equal \(H_b\) indices have an additional term, an
integer scalar times \(I_\ell\). The last \(r\) coordinates consist
of \(r/4\) disjoint quaternion blocks of size four and have zero
cross terms with the first \(N\) coordinates.
[Eight-sheet construction and dyadic step](integral_near_sign_frames.md#choosing-the-smaller-order)

Pair each four-coordinate block with a different one of the \(8b\)
groups. This is possible since \(r=O(\ell Q)\) and \(8b\asymp n/\ell\).
On each enlarged group of \(\ell+4\) coordinates apply \(U\), on
the rows and on the columns. Use the identity on unpaired groups.
The resulting square \(Y\) has both required Grams.

Fix a row. Count every position in the paired column groups as a
possible exception. These cost at most \(r(\ell+4)/4\). Among the
unpaired column groups, at most eight have the same \(H_b\) index as
the row group and cost at most \(8\ell\). At each other unpaired
column group an unpaired row has all signs. A paired row sees a row
of \(\pm C_0\) and loses at most four signs. This gives the bound
\[
           \frac r4(\ell+4)+8\ell+32b=n^{2/3+o(1)}.
\]
Transposition gives the same count on columns. In fact on an
unpaired line each paired group with different \(H_b\) index costs
at most four positions, so these lines have \(O(r+\ell)\) exceptions.

To check the common denominator, single-sided changes have denominator
dividing \(\ell\). A sign block changed on both sides becomes
\(\pm C_0S^{\mathsf T}C_0^{\mathsf T}/\ell\). A diagonal correction
on such a block becomes an integer multiple of
\(C_0C_0^{\mathsf T}/\ell\). Each quaternion block \(L\) contributes
\(C_1LC_1^{\mathsf T}/\ell\), since the last four columns of \(U\)
equal \(C_1/\sqrt\ell\). This accounts for every term. As a finite
check, the symmetric Paley matrix of order 36 and the conference
matrix over \(\mathbb F_9\) give the same local change at \(\ell=36\).
For \(b=1\) and \(r=4,8,12\), integer multiplication of
\(\ell Y\) verifies both Gram products \(\ell^2nI_n\).

### Using different coordinates for the row and column changes

The same maximum \(n^{2/3+o(1)}\) can be achieved with at most
\(n^{1/3+o(1)}\) entries **outside \(\{0,1,-1\}\)** on each row and
column. Thus almost all of the possible exceptions permitted on an
individual line can be restricted to zeros. The resulting matrices
are full rational squares of side \(n\), with both Grams \(nI_n\).

Keep \(S,C_0,C_1,U\) from the construction above. Choose the largest
\(\ell=4\cdot3^{4j}\) satisfying \(\ell^3Q\le n/100\). This gives
\(\ell\asymp(n/Q)^{1/3}\). Use
\[
 b=Q\left\lfloor\frac{n}{8\ell^2Q}\right\rfloor,\qquad
 N=8b\ell^2,\qquad 0\le r=n-N<8\ell^2Q .
\]
In the eight-sheet frame take donor \(H_b\otimes S\otimes S\).
Index the core by \((a,i,x,y)\), where \(a\) is the sheet,
\(1\le i\le b\) and \(1\le x,y\le\ell\). A row group fixes \(a,i,y\)
and varies \(x\). A column group fixes \(c,j,x'\) and varies \(y'\).
The uncorrected sign block at their intersection has rank one and is
\[
          \varepsilon\, S_{\bullet,x'} S_{y,\bullet}
\]
for a sign \(\varepsilon\) depending on the sheets and \(i,j\).
Symmetry of \(S\) gives the same expression on the transposed donor
sheets.

Partition the \(b\) spatial indices into two sets of sizes differing
by at most one. Choose \(r/4\) row groups from the first set, and
\(r/4\) column groups from the second. Each set allows at least
\(8\ell\lfloor b/2\rfloor\) choices, exceeding \(r/4\) for all large
\(n\) by \(\ell^3 Q\le n/100\). Assign each padding quaternion to one
chosen group on each axis, using all chosen groups once. Apply \(U\)
within each enlarged row group and \(U^{\mathsf T}\) on the right
within each enlarged column group. These orthogonal operations
preserve both Grams.

First keep only the sign part of the core and extend it by zeros
on the padding. In the resulting matrix each block is still the
displayed outer product up to sign, with either factor replaced
by the corresponding column of \(C_0\), or its transpose, on a
changed axis. Every entry therefore belongs to \(\{0,1,-1\}\).
In a given changed row at most four labels \(x'\) make the left
factor zero. Each such label occurs in \(8b\) column groups of
size at most \(\ell+4\). At the other labels the right factor has
at most four zeros per changed column group, and none in an
unchanged group. This bounds the zeros on every row by
\(32b(\ell+4)+r\). The same bound holds for columns.

Now restore the eight-sheet correction. In the block indexed above,
it vanishes unless \(i=j\), in which case it is an integer scalar
times \(e_{x'}e_y^{\mathsf T}\). The disjoint spatial sets ensure
that at most one side of a nonzero such block was changed. In a
changed row, the correction is therefore confined to one column
of each of the \(8\ell\) column groups with \(j=i\). In an unchanged
row, only the groups with its own \(x'=x\) and \(j=i\) contribute,
at most eight groups of size \(\ell+4\). Apply the transposed
argument to the columns. Finally, each padding quaternion \(L\)
contributes \(C_1LC_1^{\mathsf T}/\ell\) in its one matched block.
These blocks are disjoint on both axes. It follows that on any
line at most \(9(\ell+4)\) positions can lie outside
\(\{0,1,-1\}\). Each correction has denominator dividing \(\ell\).
Together the two counts prove the claim.

There is also a bound independent of \(n\) for a fixed accuracy.
For any \(0<\varepsilon<1\) choose the first
\(\ell=4\cdot3^{4j}\ge 16/\varepsilon\). For all sufficiently large
\(n\) the same construction applies. Dividing its two exception
counts by \(n\), and using \(8b\ell^2\le n\), bounds the fraction of
nonsigns on each line by
\[
          4(\ell+4)/\ell^2+o_\varepsilon(1)<\varepsilon .
\]
Hence each line contains at least \((1-\varepsilon)n\) signs and
has \(O(1/\varepsilon)\) entries outside \(\{0,1,-1\}\). The common
denominator divides \(\ell=O(1/\varepsilon)\), independently of \(n\).
More generally, let \(F(n)\) tend to infinity as slowly as desired.
Choose the largest admissible \(\ell\) with \(9(\ell+4)\le F(n)\)
and \(\ell^3Q\le n/100\). Then \(\ell\to\infty\) and
\(r/n<8\ell^2Q/n\le 8/(100\ell)\). The fraction of signs on
every line tends to one, at most \(F(n)\) entries per line can fall
outside the ternary alphabet, and the common denominator is at most
\(F(n)\). The remaining entries can include zeros, so these Gram
and alphabet estimates leave the ordinary Hadamard existence
question open.
