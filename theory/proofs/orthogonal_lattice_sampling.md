# How many sign rows does a random self-dual code select?

Let \(n=4m\) with \(m\) odd. A self-dual code can select several sign
rows at once. The rows it selects are automatically orthogonal. When
\(m\) is prime we can calculate the expected number of rows after
prescribing a partial Hadamard matrix. Without a prescribed seed, the
probability of selecting even one row tends to zero.

## The lattice and its shortest odd vectors

Let \(D=\{z\in\mathbb Z^n:\sum_i z_i\in2\mathbb Z\}\) and put
\(L=D\cup(\tfrac12\mathbf1+D)\). This is the integral unimodular
lattice \(D_n^+\). Indeed \(D\) has index two in \(\mathbb Z^n\),
the added coset has order two, and its representative pairs
integrally with \(D\) and has squared norm \(m\). Vectors in \(D\)
have even squared norm. Every vector of odd squared norm belongs to
the half-integral coset, with squared norm at least \(n/4=m\).
Equality holds precisely for \(x=\varepsilon/2\), where \(\varepsilon\)
is a sign word with an even number of minus signs. There are
\(2^{n-2}\) such pairs \(\{x,-x\}\). We count pairs throughout.

An ordinary Hadamard matrix of order \(n\) is equivalent to an
\(m\)-frame in \(L\), meaning \(n\) mutually orthogonal vectors of squared
norm \(m\). Negate columns to give the first Hadamard row all plus
signs. Each other row has \(2m\) minus signs, so half of every row
belongs to \(L\). The reverse follows from the norm calculation.
Self-dual codes from Hadamard rows and applications of frames of
\(D_n^+\) appear in earlier work. [Munemasa and Tamura, section 2](https://arxiv.org/pdf/1006.2414#page=2)
and [Harada and Munemasa, section 2](https://arxiv.org/pdf/1509.03731#page=2).

At each odd prime dividing \(m\), the lattice has the ordinary
sum-of-squares form over the local integers. Its reduction is split
because in rank \(2s=n\) its determinant has square class
\((-1)^s=1\). Hyperbolic bases lift through odd prime powers by lifting
a primitive zero using a unit partial derivative, choosing an
isotropic dual, and splitting off their plane. For a self-dual
submodule \(C\) of \(L/mL\), put
\[
 K_C=\{x\in L:x\bmod mL\in C\},\qquad M_C=m^{-1/2}K_C.
\]
The lattice \(M_C\) is integral by isotropy and unimodular since
\([L:K_C]=m^{n/2}\). Its unit vectors are precisely the selected
half-sign vectors divided by \(\sqrt m\). Distinct unit vectors of an
integral positive definite lattice are orthogonal unless they differ
by a sign. Thus if \(B(C)\) is the number of selected pairs, they give
exactly \(B(C)\) ordinary orthogonal sign rows. In particular
\[
 B(C)=n\quad\Longleftrightarrow\quad M_C\cong\mathbb Z^n .
\]
Every full frame occurs in some \(C\). Its integral span \(F\subset L\)
contains \(mL\), since for \(z\in L\) expansion in the frame \(x_i\)
gives \(mz=\sum_i(z,x_i)x_i\). The index of \(F\) in \(L\) is
\(m^{n/2}\) and \(F/mL\) is self-dual. At repeated prime factors this
argument does not require the module to be free.

Every partial frame likewise belongs to at least one self-dual
submodule. It suffices to extend its isotropic span \(W\) over
\(\mathbb Z/\ell^a\). A primitive \(x\in W\) splits off a hyperbolic
plane. The image of \(W\) in \(x^\perp/\langle x\rangle\) lies in a
split module of rank two less, and an extension there pulls back to
the requested one. If all of \(W\) is divisible by \(\ell\) and
\(a\ge2\), divide its elements by \(\ell\) and reduce modulo
\(\ell^{a-2}\). Their span is isotropic. Extend it there to \(C'\);
the elements \(\ell z\) with \(z\bmod\ell^{a-2}\in C'\) form an
isotropic subgroup of size \(\ell^{an/2}\) containing \(W\), hence a
self-dual one. At exponent zero the group is trivial; at exponent
one the ordinary hyperbolic extension over a field applies.

## The first moment

Let \(m=p\) be an odd prime and \(s=n/2\). Choose \(C\) uniformly from
the maximal totally isotropic subspaces of \(L/pL\), including both
families. A fixed nonzero isotropic vector belongs to \(C\) with
probability \(1/(p^{s-1}+1)\). In hyperbolic coordinates \((u,v)\) the
equation is \(u\cdot v=0\). Counting \(u=0\) separately gives
\((p^s-1)(p^{s-1}+1)\) nonzero isotropic vectors, of which \(p^s-1\)
belong to each \(C\). Each can be extended to a hyperbolic basis and
hence occurs equally often. Half-sign vectors have nonzero reduction.
Consequently
\[
 \mathbb E B(C)=\frac{2^{n-2}}{p^{s-1}+1}.
\]
This also bounds the probability of producing even one row.

For any odd \(m>1\), choose a uniform free self-dual direct summand in
each prime-power component independently. For \(\ell^a\Vert m\), each
nonzero isotropic vector modulo \(\ell\) has
\(\ell^{(a-1)(2s-1)}\) isotropic lifts. Each nonzero vector in the
reduction of a free maximal summand has \(\ell^{(a-1)s}\) lifts within
that summand. Transitivity on primitive isotropic vectors follows by
extending to a hyperbolic basis over the local ring. The expected
number of selected pairs is therefore
\[
 2^{n-2}m^{1-s}\prod_{\ell\mid m}(1+\ell^{1-s})^{-1}.
\]
This tends to zero along all odd \(m\). This sampler includes all
self-dual submodules when \(m\) is squarefree.

## Conditioning on a prescribed partial Hadamard matrix

Take \(m=p\) prime again. Normalize \(t\) orthogonal sign rows as above.
Their halves span a totally isotropic subspace \(W\) modulo \(p\).
Write \(w=\dim W\), \(r=s-w\), and let \(b\) count half-sign pairs
whose reduction belongs to \(W\). These include the \(t\) prescribed
rows and any further sign rows forced by their span. Let \(a\) count
pairs reducing to \(W^\perp\setminus W\). The numbers \(a,b\) are
determined by the seed.

Choose \(C\) uniformly among maximal isotropics containing \(W\).
The quotient \(W^\perp/W\) is split of dimension \(2r\). For \(r>0\)
each of the \(a\) outside pairs projects to a nonzero isotropic vector.
The incidence calculation gives
\[
                      \mathbb E B(C)=b+\frac{a}{p^{r-1}+1}.
\]
For \(r=0\) there is just one \(C=W\) and \(B(C)=b\).
The exact number of codes to examine is \(T_0=1\) and
\(T_r=2\prod_{i=1}^{r-1}(p^i+1)\) for \(r\ge1\).
Double-counting incident isotropic lines and maximal subspaces gives
\(T_r=(p^{r-1}+1)T_{r-1}\). Each completed frame determines its unique
maximal code by the index calculation. Thus the number of complete
frames extending the seed, up to signs and permutation of the rows
with column coordinates fixed, equals the number of these \(T_r\)
codes with \(B(C)=n\). At \(r=1\) there are just two choices.

There is a gap in the possible values of \(B(C)\). The unit vectors
split off \(\mathbb Z^{B(C)}\) integrally. Its orthogonal complement
is unimodular and has no unit vector. The only positive definite
integral unimodular lattice of rank at most seven is the standard
one, so \(B(C)=n\) or \(B(C)\le n-8\).
[Griess, classification in ranks at most eight](https://sites.lsa.umich.edu/rlg/wp-content/uploads/sites/1335/2024/09/uniqe8.pdf).
The general seven-row completion theorem predates this argument.
[Verheiden's thesis](https://thesis.caltech.edu/2899/).
For this sampler, writing \(\mu=\mathbb E B(C)\), we obtain
\[
 \Pr(B(C)=n)\ \ge\ \max\{0,(\mu-n+8)/8\}.
\]
In particular \(b+a/(p^{r-1}+1)>n-8\) certifies existence of a
completion. If \(b<n\) and \(r>0\), the upper bound is
\(a/((n-b)(p^{r-1}+1))\), by counting outside pairs required for
success.

For every seed, \(a\le 2^{n-t-1}\). The outside words are
orthogonal over the reals to every prescribed row. Their inner
products as half-signs are integral multiples of \(p\) of absolute
value at most \(p\), and equality gives a prescribed antipodal pair.
Projection onto \(n-t\) suitable coordinates is injective on the
common real perpendicular space. The general estimate rules out
frequent gains if \(p^{r-1}/2^{n-t-1}\to\infty\). It gives no useful
upper bound at \(t=w=n/2-O(n^{0.6})\). A count of the actual
orthogonal sign extensions is needed there.

When the first moment is too small for the lower bound, a second
test takes account of which extensions occur together. Assume
\(r>0\) and \(b\le n-8\). Let \(h_j=(p^{j-1}+1)^{-1}\) for
\(j\ge1\). Among unordered pairs of distinct outside candidates,
let \(A_1\) count pairs projecting to the same line in \(W^\perp/W\),
and \(A_2\) those projecting to distinct orthogonal lines. For
\(D_C=B(C)-b\),
\[
 \mathbb E D_C^2=h_r(a+2A_1)+2h_rh_{r-1}A_2 ,
\]
where the last term is zero at \(r=1\). Indeed the probability of
selecting two distinct orthogonal lines is the probability of the
first times the incidence probability in its perpendicular quotient.
Two nonorthogonal lines cannot be selected together. On failure,
\(D_C(D_C-n+8+b)\le0\), whereas on success it equals \(8(n-b)\).
Consequently the explicit pair count gives a second lower bound
\[
 \Pr(B(C)=n)\ \ge\
 \frac{\mathbb E D_C^2-(n-8-b)h_ra}{8(n-b)}.
\]
It can be applied to a seed using only its sign extensions and their
reductions. A positive bound for a seed at each large prime would
suffice for those prime parameters.

## A seed with two possible codes at order 20

Index the Paley matrix of order 20 by a first row and column numbered
0, followed by the residues \(0,\ldots,18\). Give row 0 all plus
signs, put minus signs below it in column 0, and set the field block
to \(+1\) on the diagonal and where \(j-i\) is a nonzero square,
\(-1\) elsewhere. Take rows \(0,5,7,8,10,11,12,16,19\). Their rank
modulo five is 9, with \(b=10\) and \(a=12\). The complete Paley matrix
supplies one code with 20 pairs. Since the conditional mean is
\(10+12/2=16\), the second code has 12 pairs. A uniform choice
between the two succeeds with probability one half here.

To replay the counts, enumerate the \(2^{18}\) length-20 sign words
with first sign plus and an even number of minus signs. Row-reduce the
nine specified Paley rows modulo five. Count a word towards \(b\) if
it belongs to their row span, or towards \(a\) if it is outside the
span and has all nine dot products zero modulo five. Multiplying all
reductions by \(1/2\) does not alter either test.
