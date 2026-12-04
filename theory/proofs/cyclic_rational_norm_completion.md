# Completing two binary circulants over the rationals

Let \(m\) be sufficiently large, and fix any \(z\in\mathbb Z^4\) with
\(\sum z_i^2=m\). Write \(W\) for the order-four Walsh matrix, with rows
\((1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1)\), and put \(g=Wz\).
There exist two binary words \(\sigma,\tau\) and two rational words
\(C,D\), all on the same cycle of length \(m\), such that their sums
are \(g_0,g_1,g_2,g_3\) and
\[
  \sigma\sigma^*+\tau\tau^*+CC^*+DD^*=4m.
  \tag{1}
\]
Here multiplication is in \(\mathbb Q[X]/(X^m-1)\), and \(X^*=X^{-1}\).
The constant on the right has every coefficient away from zero equal
to zero. The four circulants in the Goethals–Seidel array therefore
give a rational square of order \(4m\) and Gram \(4mI\), with signs in
the two prescribed families of blocks. This uses the usual circulant
identity, which allows rational coefficients. [Goethals–Seidel array
and row convention](quaternion_composition.md#a-periodic-yang-product-at-the-exact-order)

There is a numerical threshold for obtaining a sign square from (1).
If the **sum** of all excursions of \(C,D\) beyond \([-1,1]\) is at most
\(2/5\), rounding their entries to signs gives a Hadamard matrix of
order \(4m\). The construction below proves (1) for all sufficiently
large \(m\). A bound of \(2/5\) on those excursions remains open.

## Choosing the two binary words

First choose \(L=2^a10^b\le m\) with \(L/m\to1\). To see why this is
possible, fix \(\epsilon>0\). The irrational rotation by
\(\log_2 10\) has a finite initial segment meeting every interval
of length \(\epsilon\) modulo one. For all sufficiently large \(m\)
this gives \(b\) in that segment and a nonnegative integer \(a\) with
\(0\le\log_2 m-a-b\log_2 10<\epsilon\). Binary Golay pairs exist at
all these lengths by multiplication of the length-two and length-ten
seeds. Write \(A,B\) for the pair. On the unit circle,
\(|A|^2+|B|^2=2L\). [Turyn's multiplication](https://doi.org/10.1016/0097-3165(74)90056-9)

Append to each word a length-\(r=m-L\) Rudin–Shapiro prefix. Its
polynomial has sup norm \(O(\sqrt r)\) on the circle. Indeed, the
dyadic recursion produces two polynomials at length \(2^j\) with
sum of squared magnitudes \(2^{j+1}\). Every aligned dyadic block of
the prefix is a signed copy of one of these polynomials up to a shift.
Decompose the prefix into aligned blocks of distinct dyadic lengths
and sum their square-root bounds. The resulting length-\(m\) pair
\(U,V\) satisfies
\[
 \sup_{|w|=1} (|U(w)|^2+|V(w)|^2)^{1/2}
              \le \sqrt{2L}+O(\sqrt r)=(\sqrt2+o(1))\sqrt m.
\]
[Dyadic recursion and prefix decomposition](cyclic_exact_window.md#why-the-boundary-signs-matter)

For odd \(m\) prescribe \(U(1),V(1)\) to be \(g_0,g_1\). Each has
the required parity since \(g_i\equiv\sum z_j^2\equiv m\bmod2\).
Each target and initial sum is \(O(\sqrt m)\). For each word, flip
\(k=O(\sqrt m)\) sites sampled uniformly without replacement from
the sign class that moves its sum toward the target. This reaches
the required sum exactly.

For even \(m\) we also prescribe the values at \(-1\). If \(4\mid m\),
take \(z'=z\). If \(m\equiv2\bmod4\), exactly two coordinates of \(z\)
are odd. Reverse the sign of one of them to obtain \(z'\). Set \(g'=Wz'\).
In both cases \(g_i+g'_i\equiv g_i-g'_i\equiv m\bmod4\), since
\(g_i\) is even, and the reversal changes every Walsh sum by two
modulo four. The target sums on even and odd sites of word \(i\)
are \((g_i+g'_i)/2\) and \((g_i-g'_i)/2\). Both have parity \(m/2\).
Adjust them by separate samples in the corresponding site classes.
The initial sums there are \(O(\sqrt m)\) by the bounds at \(1,-1\).

For either parity of \(m\), each sampling pool has size \(\gg m\).
At a nonreal \(m\)-th root \(w\) the sum of \(w^j\) over its underlying
positions (the whole cycle, or a full parity class) is zero. The sum
over the positive or negative signs on those positions is consequently
\(O(\sqrt m)\). For a full parity class this uses the original bounds
at both \(w\) and \(-w\), via its indicator \((1\pm(-1)^j)/2\).
The expected change at \(w\) is \(O(k/\sqrt m)=O(1)\). Replacing one
sampled site changes the Fourier sum by at most four. In a sequential
exposure, two choices at a step can be coupled by transposing the two
possible sites in the remaining permutation. The bounded-differences
inequality applied to real and imaginary parts, followed by a union
bound over the roots and the at most four samples, gives simultaneous
changes \(O(m^{1/4}\sqrt{\log m})\) with positive probability. For
the adjusted words \(\sigma,\tau\) this proves
\[
   |\sigma(w)|^2+|\tau(w)|^2\le(2+o(1))m
   \quad(w^m=1,\ w\notin\{1,-1\}).
   \tag{2}
\]
All estimates are uniform over the given four-square representations.
The same comparison with the original Golay pair gives the lower
bound \((2-o(1))m\) in (2), by the reverse triangle inequality.

## Rational completion at the actual order

Factor \(X^m-1=\prod_{d\mid m}\Phi_d(X)\) over \(\mathbb Q\). Evaluation
at one primitive root for each \(d\) identifies the ring in (1) with
the product of \(\mathbb Q(\zeta_d)\) by the Chinese remainder theorem.
Inversion acts as conjugation in each factor. At \(d=1\) take \(C,D\)
equal to \(g_2,g_3\), since \(\lVert Wz\rVert^2=4m\). When \(2\mid m\),
take \(g'_2,g'_3\) at \(d=2\).

For \(d>2\), put \(E=\mathbb Q(\zeta_d)\), \(K=E^+\) and
\[
       a=4m-\sigma(\zeta_d)\overline{\sigma(\zeta_d)}
             -\tau(\zeta_d)\overline{\tau(\zeta_d)}.
\]
Every real embedding of \(K\) extends to \(E\) and sends these norms
to norms at primitive \(d\)-th roots. Thus \(a\) is totally positive
by (2). In the quaternion algebra \(E\oplus Ej\) over \(K\), with
\(j^2=-1\), \(ju=\bar u j\), the reduced norm of \(u+vj\) is
\(u\bar u+v\bar v\). The algebra ramifies at every real place because
the resulting norm is positive definite there. Hasse–Schilling says
that an element of \(K^\times\) positive at every ramified real place
is a reduced norm. There is no additional condition on \(a\) at finite
places. Choose \(u,v\in E\) with norm sum \(a\) and use them for the
two missing components. The inverse Chinese remainder map produces
two rational polynomials of degree below \(m\) with (1). The values
at conjugate roots come from these same field elements. Their
denominators and individual real coefficients have no bound in this
argument. [Voight, *Quaternion algebras*, Main Theorem 14.7.4](https://doi.org/10.1007/978-3-030-56694-4_14)

## Rounding the two remaining words

This part works with real coefficients. Put
\[
     P=\sum_{u\text{ in }C,D} (|u|-1)_+ .
\]
The coefficient at zero in (1) gives \(\sum u^2=2m\), so the total
squared deficit below one equals the total squared excess above one.
The latter is at most \((2+P)P\), by writing each excess as
\((1+p)^2-1=2p+p^2\). Since \(1-|u|\le1-u^2\) for \(|u|\le1\),
the total distance to the coordinatewise nearest signs is at most
\((3+P)P\). Either sign works at a tie.

At any cyclic shift the sum of the two autocorrelations changes by at
most \((2+P)(3+P)P\), by expanding the difference in two terms and
using the coordinate bounds \(1\) and \(1+P\). Each length-\(m\) sign
word has periodic correlation \(m\bmod4\) at every shift, since the
number of disagreements with a cyclic translate is even. The four
rounded correlations therefore sum to a multiple of four. For
\(P\le2/5\) the change is less than four, forcing the sum to vanish at
every nonzero shift. The ordinary sums of both words are preserved since
they change by less than two and their target parity is \(m\). For even
\(m\) the alternating sums are preserved by the same argument.

## A signed-axis version and a smaller finite search

Let \(F=W(\sigma,\tau,C,D)^{\mathsf T}/4\). Its coordinate sums are
\(z\), its scalar periodic Gram is \(m\), and its four coefficients
at site \(x\) sum to \(\sigma_x\). A signed-axis word is obtained if
\[
       N=\sum_{x,i}(-\sigma_x F_i(x))_+\le 1/16 .
\]
Indeed, write \(u_i=\sigma_xF_i(x)\), \(s_x=\sum_i(-u_i)_+\), and
\(a_x=\max_i u_i\). Then \(\sum u_i=1\), \(a_x\le1+s_x\), and
\(\sum u_i^2\le a_x(1+s_x)+s_x^2\le a_x+s_x+2s_x^2\).
The total squared norm is \(m\), whence
\(\sum_x(1-a_x)\le N+2N^2\) and
\(\sum_x(1-a_x)_+\le2N+2N^2\). Round at \(x\) to the signed axis
with sign \(\sigma_x\) at an index attaining \(a_x\). The entrywise
distance at this site is \(2s_x+2(1-a_x)_+\). The total distance is
at most \(6N+4N^2\), and the change of each scalar periodic
correlation is at most \((2+N)(6N+4N^2)<1\). The rounded correlations
and sums are integers, so they equal their targets. The rounded second
Walsh stream also remains \(\tau\): its signed change at any site has
absolute value at most the total entrywise distance, which is less
than one.

For a signed-axis solution the last Walsh stream is
\(D=(\sigma\tau)C\) **pointwise**. Conversely any binary \(C\) with
this choice of \(D\) gives Walsh sign columns of positive product,
each of which inverts to one signed axis. Write \(A=\{x:\sigma_x=\tau_x\}\)
and \(B=A^c\), and put \(R_f(s)=\sum_x f_x f_{x+s}\). The exact
residual problem becomes
\[
 R_{C1_A}(s)+R_{C1_B}(s)
       =-R_{\sigma1_A}(s)-R_{\sigma1_B}(s)\qquad(s\ne0).
 \tag{3}
\]
It suffices to match two lists of full periodic correlation vectors,
one for each part of the partition. To obtain the prescribed sums for
\(C,D\), keep sign assignments with respective sums
\((g_2+g_3)/2,(g_2-g_3)/2\) on \(A,B\). Their parities match the sizes
of \(A,B\): \(|A|\equiv(g_0+g_1)/2\equiv(g_2+g_3)/2\bmod2\)
follows from \(Wg=4z\). The statement for \(B\) follows by subtraction.
For odd \(m\) a translate of \(\tau\) makes both parts have size
\(m/2+O(\sqrt m)\). Indeed Parseval and the Fourier bound
\(\max_k|\widehat\sigma(k)|^2\le4m\) give mean squared cross-correlation
at most \(4m\) over all translates. Translation preserves its norm at
every root and its sum. For even \(m\) one can use the even translates,
which have mean square at most \(8m\) and also preserve the alternating
sum. Thus each list has size at most \(2^{m/2+O(\sqrt m)}\). For the
even case, impose alternating sums on the two parts as well if those
are to be retained. An empty match rules out this pair in (3) with
the constraints tested. General Goethals–Seidel completion permits
independent \(C,D\).

For odd \(m\) the same balanced spectral pair can be chosen to pass the
parity test for (3). Set \(t=1_B\), \(a=(1-\sigma)/2\) and \(b=(1-C)/2\).
At lag \(s\ne0\), count edges \(x,x+s\) whose two ends have equal \(t\).
There are an odd number, since the number of changes in a binary word
under translation is even. Equation (3) says that the numbers of sign
changes of \(\sigma,C\) along these edges sum to their total number.
Modulo two the contribution of a vertex is its degree, which equals
\(t_{x+s}+t_{x-s}\) modulo two. This gives the linear system
\[
  \sum_x(a_x+b_x)(t_{x+s}+t_{x-s})=1 \pmod2
        \qquad(1\le s\le (m-1)/2).
\]
Its rows have full rank and it is consistent if
\(\gcd(t,t^*,1+X+\cdots+X^{m-1})=1\) over \(\mathbb F_2\).
The protected-edit argument can enforce this condition while changing
only \(O(\log m)\) coefficients. In detail, take
\(k=\lceil3\log_2 m\rceil\) pairs of positions \((i,i+D_0)\),
\(0\le i<k\), where \(D_0\) is the least power of two at least \(k\).
Put opposite signs of \(\tau\) in each pair and restore its total by
changing \(O(k)\) other signs. Both signs occur \(\gg m\) times.
Randomly swapping signs in these pairs adds \((1+X^{D_0})Q(X)\)
to \(t\), where \(Q\) is uniform of degree below \(k\) (including zero).
The multiplier is a unit at all nontrivial \(m\)-th roots in
characteristic two. For any orbit of those roots under Frobenius and
inversion, of size \(2e\), the bad congruence has probability at most
\(2^{-\min(k,2e)}\). Such an orbit maps two-to-one to a degree-\(e\)
orbit under \(x\mapsto x+x^{-1}\); its image omits zero. For \(2e\le k\)
the sum of the bad probabilities is therefore at most
\(\sum_{e\ge1}2^e/(e4^e)-1/4=\log 2-1/4\), using the bound \(2^e/e\)
on the number of degree-\(e\) irreducibles and removing the zero
orbit of degree one. The larger orbits contribute at most \(m2^{-k}\).
Some choice avoids them all. These edits preserve the balance to
\(O(\sqrt m)\), the prescribed sums and (2). Full rank of the
parity equations does not itself impose the required integer sums on
their solutions. [Cyclic support parity and the protected-edit test](cyclic_support_parity.md)

Once this test has full rank, one may instead enumerate the affine
solution space for \(a+b\). It has dimension \((m+1)/2\). Translating
by \(a\), checking the two required sums, and then checking (3) gives
an exact search with \(2^{(m+1)/2}\operatorname{poly}(m)\) operations
and polynomial space. This covers precisely the signed-axis
completions of the fixed pair at odd length.

## A sign distribution with the exact expected Gram

For every pair \(\sigma,\tau\) just constructed there are independent
random **binary** words \(C,D\) for which (1) holds in expectation.
Every sample has the four prescribed sums. At even length every sample
also has the prescribed alternating sums. This gives an exact first
moment for every Gram entry. It gives no upper bound on the expected
square of the off-diagonal error and does not ensure that any single
sample has zero error.

We prove a statement for one word first. Let \(S\) be the one or two
real characters of \(C_m\), and prescribe feasible word sums \(c_j\)
at \(j\in S\), with \(|c_j|\le2\sqrt m\). A power spectrum is normalized
here as \(|\widehat C(k)|^2/m\), so its entries sum to \(m\). At the
nonreal characters prescribe symmetric real numbers
\(\lambda^*_k=\lambda^*_{-k}=1+o(1)\) uniformly, with sum
\(m-\sum_{j\in S}c_j^2/m\). We will realize every one of these powers
in expectation with the specified sums on every draw.

Let \(\lambda\) range over a small fixed sup-norm neighborhood of
\(\lambda^*\) in this symmetric affine space. Put provisional powers
equal to 1 on \(S\) and add a common \(O(1/m)\) to the nonreal
entries to restore total \(m\). The circulant \(R\) with these Fourier
eigenvalues has real kernel \(r_s\) with \(r_0=1\). By choosing the
neighborhood small, the eigenvalues of \(R-I\) have absolute value
at most a fixed small \(\epsilon\). Parseval gives
\(\sum_{s\ne0}|r_s|^2\le\epsilon^2\). Define a second circulant \(K\)
by \(K_0=1\) and \(K_s=\sin(\pi r_s/2)\) for \(s\ne0\). The operator
norm of its difference from \(I+(\pi/2)(R-I)\) is bounded by the
sum of the absolute kernel errors, \(O(\sum_{s\ne0}|r_s|^3)=O(\epsilon^3)\).
In particular \(\tfrac12I<K<2I\). Take signs of a centered real
Gaussian with covariance \(K\). Their pairwise products have expectation
\((2/\pi)\arcsin(K_s)=r_s\), including \(s=0\). For a bivariate
standard Gaussian this formula follows by projecting a rotationally
invariant planar Gaussian onto two unit directions: the signs disagree
on a fraction \(\arccos(K_s)/\pi\) of the angles. Thus the initial
sign word \(V\) realizes the provisional power spectrum.

We need the uniform bound
\(\mathbb E|\sum v_j V_j|^4=O(\lVert v\rVert_2^4)\) for real \(v\).
Write the Gaussian as \(Y+Z/\sqrt2\), with \(Z\) independent standard
white noise and \(Y\) Gaussian of covariance \(K-I/2\). Given \(Y\),
the signs are independent and bounded, so the conditional fourth
centered moment is \(O(\lVert v\rVert_2^4)\) by expanding the fourth
power. Their weighted conditional mean is \(\sum_j v_j h(Y_j)\), where
\(h(y)=2\Phi(\sqrt2 y)-1\) has bounded derivative. This is a centered
\(O(\lVert v\rVert_2)\)-Lipschitz function of a standard Gaussian
vector because \(\lVert K-I/2\rVert<2\). Gaussian concentration
gives the same fourth-moment bound for the conditional mean. Applying
the result to real and imaginary parts covers Fourier coefficients.

Adjust the actual sums of \(V\) by uniformly flipping signs as in
the initial construction, splitting into parity classes for even \(m\).
On each class the number \(k\) of flips has \(\mathbb E k^4=O(m^2)\)
by the moment bound. When a flip is needed the pool size is
\(\gg m\) deterministically: if positive signs must be removed, the
initial sum exceeds the target, which is at least \(-O(\sqrt m)\);
the other direction is symmetric. At a nonreal root \(w\) write
\(V_H(w)=\sum_{j\in H}V_jw^j\) for this class. Its geometric sum
is zero, so the pool has phase sum \(\pm V_H(w)/2\). Conditional on
\(V\), sampling without replacement has variance at most \(O(k)\)
for the Fourier change and squared mean \(O(k^2|V_H(w)|^2/m^2)\).
Cauchy–Schwarz and the fourth-moment bound yield expected squared
change \(O(\sqrt m)\), also after adding the at most two classes.
Since \(\mathbb E|\widehat V(w)|^2=O(m)\), the normalized expected
power changes by \(O(m^{-1/4})\) uniformly in \(w\) and \(\lambda\).

The adjusted power map \(f(\lambda)\) is continuous: the nonsingular
Gaussian sign probabilities vary continuously with \(K\), and the
finite conditional flip rule does not depend on \(K\). Its values
lie in the original affine space because the final margins are exact.
The estimate just proved gives \(\|f(\lambda)-\lambda\|_\infty\le
L m^{-1/4}\) with an absolute \(L\). The continuous map
\(\lambda\mapsto\lambda^*+\lambda-f(\lambda)\) takes the closed
sup-norm ball of this radius about \(\lambda^*\) in the affine space
into itself. Brouwer's fixed point theorem gives \(f(\lambda)=\lambda^*\).

Finally split the residual powers from (1) at each nonreal \(w\)
as \(\Lambda(w)+d,\Lambda(w)-d\), where
\(\Lambda(w)=(4m-|\sigma(w)|^2-|\tau(w)|^2)/(2m)=1+o(1)\).
There is a unique common \(d=O(1/m)\) making the first sum of powers
equal to \(m\) after its prescribed real powers are included, since
each change at a real character is \(O(1)\). The second sum is then
also \(m\) by Parseval. Apply the one-word result separately to the
two spectra. The integer lag identities in expectation also admit a
finite mixture with rational weights: these are rational linear
constraints on the probabilities of a finite set of sign outputs.
Replicating the corresponding Goethals–Seidel arrays according to
these weights gives a rectangular sign matrix with orthogonal rows.
The number of copies is not controlled.

### How far an integral target can be from a pair of sign words

At every sufficiently large odd \(m=2h+1\) there are integral, symmetric
lag targets \(T\) with \(T(0)=2m\), \(\sum_sT(s)=2\) and
\(T(s)\equiv2\bmod4\) for \(s\ne0\), whose nonreal powers are
\((2+o(1))m\). Two random binary words of sum one realize \(T\) exactly
in expectation. Yet the minimum of
\(\sum_{s=1}^h(T(s)-R_C(s)-R_D(s))^2\) over **all** binary pairs is
\(\Theta(m)\).

Start from an actual pair of binary words with sums \(1,1\) and joint
nonreal powers \((2+o(1))m\), using the Golay construction and its two
sum adjustments above. On each independent lag add \(4u_s\) to its
autocorrelation, with \(u_s\in\{-16,\ldots,16\}\), \(\sum_su_s=0\).
Reflect and keep lag zero fixed. At least \(33^h/(32h+1)\) choices
have sum zero: the sum distribution of independent uniform digits is
symmetric and unimodal (convolution with a symmetric interval preserves
unimodality). For unconditioned digits, bounded differences and a union
bound give Fourier perturbations \(O(\sqrt{m\log m})\) at all roots
with probability \(1-O(m^{-3})\). Conditioning on sum zero still
leaves a fraction tending to one. The preceding one-word result
realizes half this target in expectation with sum one, so two
independent draws realize its full expectation.

Fix a binary pair. The number of targets agreeing with its profile
except in at most \(h/10\) positions is at most
\(\sum_{j\le h/10}\binom hj33^j\). Across all \(4^m\) binary pairs the
fraction this covers is exponentially small, even after conditioning
on the sum: \(\log16+H(1/10)+(\log33)/10<\log33\), where
\(H(t)=-t\log t-(1-t)\log(1-t)\).
Every remaining target differs at more than \(h/10\) lags by at least
four. Its squared distance from the starting pair is at most \(64^2h\).
This proves both bounds. These perturbations need not be the residual
spectra left by two specified binary words.

An arithmetic obstruction gives actual nonextendible head pairs at
every sufficiently large length \(11^{2k+1}\). Each such pair has an
exact rational completion and an exact sign completion in expectation
with the prescribed sums in every draw. Ten quotient powers stay a
fixed distance from the flat limit. [Projection to eleven residue
classes](cyclic_two_stream_quotient_obstruction.md)

## Exact finite checks

Run the following from the repository root.

~~~sh
.venv/bin/python -m theory.code.cyclic_rational_norm_completion
~~~

At lengths \(33,34,37,40\) the [replay](../code/cyclic_rational_norm_completion.py)
checks the prescribed sums and certifies strict positivity of the nonreal
spectral residual by integer leading principal minors. At the even
lengths it also checks the prescribed alternating sums, and at the odd
lengths it solves the parity system and checks its dimension. A separate
length-three example reconstructs the rational residual words from
their values at \(1,\zeta_3\). Finally, exact rational rotations at
lengths eight and eleven keep the real-character values fixed. Both
rounding tests recover the seed signs. All periodic sums are checked
in rational arithmetic and the order-44 control also checks every pair
of rows in the full Goethals–Seidel array. These rotations start from
known solutions and test the stated bounds; they do not supply general
control over the overshoot of a cyclotomic norm solution.
