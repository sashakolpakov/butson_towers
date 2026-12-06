# Reading forced quaternary rows from two columns

Let $P$ be a fourth-root prefix consisting of $N-d$ mutually perpendicular rows at even width $N$. Put $K=NI-P^*P$. For columns $i\ne j$ and a fourth root $u$, suppose

$$
                  K_{ij}=u(d-1+i)\quad\text{or}\quad u(d-1-i),
$$

where the $i$ in the scalar formula denotes the imaginary unit. Then

$$
                  h=\frac{K_{:,j}-uK_{:,i}}{1+i}
$$

has fourth-root entries and $Ph=0$. Every full completion must contain $h^*$ up to a fourth-root phase. All distinct projective lines obtained in this way are mutually perpendicular, even if no completion is known. The same calculation gives an elementary proof that every fourth-root prefix at even width completes when at most three rows are missing. Thus $d-3$ such lines suffice at general deficiency. At $N\equiv2\bmod4$, $N\ge6$, with exactly three missing rows, this formula recovers all three from $K$.

## The Gaussian integer calculation

We have $PK=0$, $K^2=NK$ and $K_{jj}=d$. For the two indicated entries the squared length of the numerator is $N(2d-2\operatorname{Re}(\bar uK_{ij}))=2N$. To see why every coordinate is nonzero, work modulo $2$ in $\mathbb Z[i]$ and write $\pi=1+i$. Conjugation fixes the residue of every fourth root, and a fourth root with imaginary indicator $a$ reduces to $1+\pi a$. Since $\pi^2=0$ in the quotient, writing $s_j$ for the parity of the number of imaginary entries in prefix column $j$ gives

$$
                  K_{rj}\equiv (N-d)+\pi(s_r+s_j)\pmod 2.
$$

Consequently $K_{rj}-uK_{ri}$ is the same residue for every $r$. At $r=i$ it is $u(\pm i-1)\equiv\pi\bmod2$. Every coordinate of $h$ is therefore a Gaussian integer nonzero modulo $\pi$. Their squared moduli are positive integers summing to $N$, so each equals one.

For another qualifying pair $k,l$ with phase $v$, the normalized inner product of the two resulting columns is

$$
 \frac12(e_j-u e_i)^*K(e_l-v e_k).
$$

All entries of $K(e_l-v e_k)$ are congruent to $\pi\bmod2$, so its indicated difference is zero modulo two. The inner product is a Gaussian integer of absolute value at most one. It vanishes unless the two lines coincide. If a full completion has missing rows $Y$, then $K=Y^*Y$. The $d$ fourth roots $\bar u\,\overline{Y_{ri}}Y_{rj}$ sum to $d-1\pm i$. Their real parts force exactly $d-1$ entries to equal $1$, with the remaining entry equal to $\pm i$. Thus $Y_{:,j}-uY_{:,i}$ is nonzero in just one row. Multiplying by $Y^*$ in the formula for $h$ extracts precisely this line. The earlier real sign criterion uses an opposite-sign difference in the missing columns. Here a quarter-turn supplies the divisibility by $1+i$. [Real column-pair recovery](theta_lattice_completion.md#recovering-a-logarithmic-number-of-missing-rows-from-column-pairs)

## A lattice containing other forced lines

The two-coordinate calculation belongs to a larger exact criterion. Choose a complex $d\times N$ matrix $Y$ with $Y^*Y=K$ and $YY^*=NI_d$, using the eigenspace of $K$ of eigenvalue $N$. Write $y_j$ for its columns. Define

$$
 D=\{z\in\mathbb Z[i]^N:\ \sum_jz_j=0\bmod\pi\},
 \qquad \Lambda=YD/\pi .
$$

The inner products in $\Lambda$ are Gaussian integers. Indeed $Pz$ is divisible by $\pi$ for $z\in D$, since all entries of $P$ are one modulo $\pi$. Thus

$$
 \left\langle\frac{Yz}{\pi},\frac{Yz'}{\pi}\right\rangle
   =\frac N2 z^*z'-(Pz/\pi)^*(Pz'/\pi).
$$

For $v=Yz/\pi$, every coordinate of $Y^*v$ satisfies $y_j^*v\equiv\|v\|^2\bmod\pi$. To check this, put $q=Pz/\pi$. The coordinate $(Kz)_j/\pi$ is congruent to $\sum_k q_k$ because $N/\pi$ is zero modulo $\pi$. The preceding norm formula gives the same residue, since $\|z\|^2$ is even for $z\in D$, and $|q_k|^2\equiv q_k\bmod\pi$.

If $\|v\|=1$, the $N$ Gaussian coordinates of $Y^*v$ are all odd modulo $\pi$ and their squared lengths sum to $N$. Hence they are fourth roots. They give an eligible row $(Y^*v)^*$, and distinct projective unit lines in $\Lambda$ are perpendicular by integrality. In every full completion we can take $Y$ to be the matrix of missing rows: any other Gram factor differs by a unitary change of basis. Then $Yz/\pi$ is integral, so a unit must be a coordinate vector times a fourth root, proving forcedness. These vectors can be sought directly in the Gaussian lattice $KD/\pi$ at squared norm $N$. The adjacent pair corresponds to $z=e_j-u e_i$, for which the norm condition can be read from one entry of $K$.

## An elementary completion for the last three rows

For every $i,j$, the Gaussian integer $K_{ij}$ has modulus at most $d$ by positive semidefiniteness. Modulo $\pi$ it agrees with $d\bmod2$. The possibilities at small deficiency give the following construction, including at widths divisible by four.

* At $d=1$ the rank-one Gram has diagonal one. Every entry has absolute value one and is a Gaussian unit, so its first row fills the deficit.
* At $d=2$ the squared magnitudes can only be $0,2,4$. A squared magnitude of $2$ is an adjacent pair and supplies an eligible row. Otherwise $|K_{ij}|$ is either zero or two, with the latter identifying parallel columns differing by a fourth-root phase. In each row of $K$, the identity $(K^2)_{ii}=2N$ gives $N/2$ parallel coordinates. There are two classes, and representatives from different classes are perpendicular. The Gram on representatives is $2I_2$. Repeat and rephase the two columns of the real order-two Walsh matrix to fill both rows.
* At $d=3$ the squared magnitudes can only be $1,5,9$. An entry of squared magnitude five is $u(2\pm i)$ and supplies an eligible row. If none exists, every off-diagonal magnitude is $1$ or $3$. The only Gaussian integers of magnitude three are three times a unit. The [simplex construction](quaternary_simplex_completion.md#a-direct-construction-at-arbitrary-deficiency) fills all three rows using the real order-four Walsh donor. This last case forces $4\mid N$.

These reductions give existence and an explicit completion without classifying any lattices. The seven-row theorem for real sign matrices supplies a prior proof of this quaternary existence result by realification. [Earlier quaternary reduction](quaternary_prefix_completion.md#how-to-add-a-pair) · [Verheiden, Chapter IV](https://thesis.caltech.edu/2899/)

## Three simultaneous readouts at odd half-width

Take three completing rows supplied by the preceding argument. Fix one as the target $y$. Rephase the columns so that one of the other rows is all ones and call the remaining row $x$. This preserves existence of a projective column pair differing at the target by $\pm i$. If no such pair existed, the imaginary bit of $y_j$ would be the same whenever $x_j$ is the same, hence would be a function $f(x_j)$ of the four possible values of $x_j$.

Write $N=2m$ with $m$ odd. The counts of $1,i,-1,-i$ in $x$ are $a,b,a,b$ with $a+b=m$. The imaginary masks of $x$ and $y$ have even weights and odd overlap. For the latter identity, write a phase as $i^{p+2q}$ with binary entries $p,q$. In each balanced word the sum of the sign bits $q$ is $m\bmod2$. The sign bit of $x\bar y$ equals $q_x+q_y+p_y(1+p_x)$ modulo two. Summing and using balance of all three words proves that $\sum_j p_xp_y$ is odd.

Now imaginary overlap would have parity $b(f(i)+f(-i))$. It can be odd only when $b$ is odd and $f(i)\ne f(-i)$. Then $a$ is even, so the total imaginary weight of $y$, of parity $a(f(1)+f(-1))+b(f(i)+f(-i))$, is odd as well. This contradicts balance. Every target row therefore has the required pair, and the Gaussian calculation extracts it. Since every eligible single row leaves a two-row deficit and therefore belongs to a completion, these three forced lines exhaust the eligible lines. This also proves the [known uniqueness for this prefix](quaternary_terminal_row_pools.md#why-the-three-missing-lines-are-unique) directly from the column calculation. No general existence assertion for higher deficiencies is needed for the pair test itself.

## Recovering a random set of deleted rows

Fix any full fourth-root Hadamard matrix of width $N\equiv2\bmod4$, $N\ge6$. Delete a uniformly random set of $d\ge2$ rows and retain the other rows as $P$. If $4^{d-2}<N-1$, the probability that the adjacent pairs of the original residual expose all $d$ deleted lines is at least

$$
       1-\frac{d(4^{d-2}-d+1)}{N-d+1}.
$$

In particular the recovery probability tends to one whenever $d4^d=o(N)$, uniformly over the choice of the full matrix. Before considering how to find such a prefix at a new width, we prove the bound for the stated deletion experiment.

Distinguish one of the $d$ deleted rows as the target and condition on the identities of the other $d-1$. Rephase columns to make one of the fixed rows all ones, then rephase rows to make the first column all ones. An imaginary mask now has zero at the first column. The $N-1$ masks of the nonconstant rows have even weight, and any two have odd overlap by the preceding sign-bit calculation. Their binary Gram is $I+J$, which has rank $N-2$ and kernel spanned by the all-ones word. Every proper subcollection of masks is therefore linearly independent. All masks lie in the $(N-2)$-dimensional space of even words with zero first coordinate, so their full collection has rank exactly $N-2$.

Partition the columns by the tuple of entries in the $d-2$ other fixed nonconstant rows. There are $t\le4^{d-2}$ nonempty cells. Two columns in the same cell agree in all the fixed deleted rows. If their target entries have different imaginary bits, they differ there by a quarter-turn, and their residual pair exposes the target. Conversely, a pair exposing the target agrees in every other deleted row up to a common phase. The all-ones row makes this common phase one, so the columns belong to the same cell.

Thus the target fails precisely when its mask is constant on each cell. These cell-constant binary words, with zero first coordinate, form a space of dimension $t-1$. It already contains the masks of the $d-2$ fixed nonconstant rows. Since $t-1<N-2$, it omits at least one of the $N-1$ masks. All masks it contains are consequently independent. At most $t-d+1$ of the $N-d+1$ possible target rows can fail. Averaging over the fixed rows and taking the union bound over the $d$ target positions proves the assertion.

Whenever the displayed bound is positive, existence at that width is equivalent to existence of an orthogonal $(N-d)$-row prefix whose residual exposes $d$ lines. In one direction the random deletion gives such a prefix. In the other, the exposed lines complete it. Finding the prefix at an unproved width remains the existence problem.

## One unknown row before a simplex residual

There is also an exact test for a particular shape of completion at $d\ge5$. Supply a $\mathrm{BH}(d,4)$ donor. Ask whether there is one eligible row $x$ such that $K-x^*x$ passes the [simplex test at deficiency $d-1$](quaternary_simplex_completion.md#a-direct-construction-at-arbitrary-deficiency). This test recovers all $d$ rows from the prefix when it succeeds.

If some pair satisfies $2<|K_{ij}|<d$, the sought decomposition would require

$$
             K_{ij}=(d-1)u+z,\qquad u,z\in\mu_4,\quad u\ne z .
$$

Indeed an entry of magnitude one in the reduced residual produces total magnitude at most two. The possible centers $(d-1)u$ are farther than two apart, so $u$ is uniquely determined if it exists. It is the proportionality factor for columns $i,j$ of the reduced residual. Their difference in the original matrix must therefore be

$$
                 K_{:,j}-uK_{:,i}=(x_j-u x_i)\,x^* .
$$

It is nonzero. Divide by its first entry and conjugate to obtain the only possible dephased candidate row. Reject this decomposition if the coefficients $u,z$ do not exist, if the normalized entries are not fourth roots, or if subtracting the candidate's Gram does not pass the simplex test. A candidate whose normalized values are fourth roots is eligible since the difference of columns lies in $\ker P$. This checks only one pair and admits both adjacent and opposite defects.

If there is no such pair, every large parallel class of the putative reduced residual must already be parallel in $K$. In fact within such a class $|K_{ij}|\ge d-2>2$, and entries between classes have magnitude at most two. The classes therefore have size $N/d$, with $d$ distinct directions. Their phase ratios must be fourth roots. The Gram on representatives then has rank $d$ and square equal to $d$ times itself, so it is $dI$. Conversely, this condition gives a completion by repeating and rephasing the $d$ columns of the supplied donor. Any one of its rows can serve as the row before the simplex residual. Failure of the test excludes the specified decomposition.

The [exact routines](../code/quaternary_simplex_completion.py) take exponents in $\{0,1,2,3\}$. The adjacent test returns the dephased forced rows, the last-three routine completes every valid input in that range, and the hidden-simplex routine returns a full matrix when it recognizes the decomposition. In the pair scan, a previously found row $r$ belongs to the line of the candidate $h$ exactly when $r_j-u r_i\ne0$, by $rK=Nr$ and the mutual orthogonality of distinct extracted lines. This identifies duplicates before expanding a full column difference. Once $K$ is available, fixed $d$ therefore requires only $O_d(N^2)$ arithmetic operations. [Integer regression tests](../tests/test_quaternary_simplex_completion.py)
