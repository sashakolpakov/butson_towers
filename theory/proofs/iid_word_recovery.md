# Recovering a Hadamard matrix from independent sign words

Fix \(4\mid n\), \(n>8\), and suppose we can sample independent words
from a law \(\mu\) on \(\{\pm1\}^n\). Write \(k=n-8\). Assume
\[
              q=\Pr_{u,v\sim\mu}(\langle u,v\rangle\ne0)<1/k.
\]
Then some Hadamard matrix carries \(1-O(1/n)\) of the law on its row
directions, with opposite signs counted together. An algorithm can
recover a verified matrix with probability at least \(1-\eta\) using
\(O(n\log n\log(2/\eta))\) independent samples and polynomial time.
The bounds are uniform in the difference \(1/k-q\). The recovered
matrix may include rows of zero probability. The first algorithm below
uses more samples, \(O(n^2\log(2/\eta))\), and searches complements
of dimension at most 32. The shorter sample bound has a much larger
search constant. Both are conditional on the displayed word-law estimate.
[Existence criterion for independent words](gram_pair_threshold.md#drawing-two-independent-sign-words)

We identify opposite sign words as a single ray. This preserves every
event in the definition of \(q\). Orders \(n\le16\) can be handled by
enumerating sign words and checking possible frames, at constant cost.
For the rest of the proof \(n\ge20\).

## The sample and its partition

Put \(\delta=10^{-8}/k^2\). One trial draws \(N=\lceil Cn^2\rceil\)
words for a sufficiently large absolute \(C\). Let \(\nu\) be their
empirical law and \(q_\nu\) its probability of a nonorthogonal pair,
including collisions. With probability at least \(3/4\),

1. \(q_\nu\le 1/k+\delta\),
2. every ray with empirical mass at least \(0.6/k\) has true mass
   greater than \(1/(2k)\).

For the first claim normalize each word \(X\) to unit length and write
\(M=\mathbb E XX^{\mathsf T}\). The trace equals one and
\[
   1/n\le \operatorname{tr}(M^2)
     =\mathbb E\langle X,X'\rangle^2\le q.
\]
Thus \(\|M-I/n\|_F^2\le1/k-1/n=O(n^{-2})\), giving
\(x^{\mathsf T}Mx=O(1/n)\) for any unit \(x\). Let \(p(x)\) be
the conditional probability that an independent word conflicts with
\(x\), meaning their inner product is nonzero. For a sampled word,
\(p(x)=x^{\mathsf T}Mx+d(x)\) with \(0\le d(x)\le1\) and
\(\mathbb E d(X)=q-\operatorname{tr}(M^2)=O(n^{-2})\). Consequently
\(\mathbb E p(X)^2=O(n^{-2})\). Average the conflict indicators over
distinct sample indices to obtain the unbiased estimator \(U\) for
\(q\). Indicators on disjoint index pairs are independent, and pairs
sharing one index have product expectation \(\mathbb E p(X)^2\).
Counting these pairs gives
\[
        \operatorname{Var}(U)=O(n^{-2}/N+n^{-1}/N^2).
\]
Since \(q_\nu=(1-1/N)U+1/N\), Chebyshev's inequality proves the
first claim with failure probability below \(1/8\) for large \(C\).
For the second, a fixed ray of mass at most \(0.5/k\) reaches empirical
mass \(0.6/k\) with probability at most \(\exp(-cN/k)\) by the
binomial Chernoff bound. There are at most \(2^n\) rays, so increasing
\(C\) makes this failure probability below \(1/8\) as well.

Join perpendicular empirical rays by an edge. Among the remaining
rays choose one with the greatest total mass of neighbors. Put its
nonneighbors, including itself, in the next part \(P_i\) and remove
that part. Continue until the empirical support is exhausted. The
chosen representatives are mutually orthogonal. If there are at
least \(k+1\), keep \(k+1\) of them and proceed to completion.

For each part let \(s_i=\nu(P_i)\), \(f_i\) be the product mass of
nonedges from \(P_i\) to later parts, counted once, and \(h_i\) the
ordered internal edge mass. When \(P_i\) is chosen its representative
is adjacent to all remaining later mass. By maximality, the average
degree of \(P_i\) in the remaining graph is no larger than that later
mass. Therefore \(h_i\le f_i\), and
\[
           q_\nu=\sum_i(s_i^2-h_i+2f_i)
                     \ge\sum_i s_i^2+\sum_i f_i.                 \tag{1}
\]
Cauchy's inequality and \(q_\nu\le1/k+\delta<1/(k-1)\) force at
least \(k\) parts. It remains to deal with exactly \(k\). Then (1)
implies \(\sum_i(s_i-1/k)^2+\sum_i f_i\le\delta\), so
\(s_i\ge0.9999/k\).

## Directions with substantial probability

At most eight parts can lack a ray of empirical mass \(0.6/k\) or
greater. Suppose nine such parts exist. Independently choose two
representatives from the normalized empirical law in each of these
parts and one from every other part. In each designated part the
chance of a nonparallel pair is at least \(1-0.6/0.9999>0.39\),
since the repeat probability is at most the largest conditional
ray mass. All nine pairs are nonparallel with probability at least
\(0.39^9\). The probability of any conflict between different parts
is at most
\[
           4(\min_i s_i)^{-2}\sum_i f_i < 4.01\cdot10^{-8}.
\]
Some choice therefore has nine nonparallel pairs and all cross
products zero. The spans belonging to distinct parts are mutually
orthogonal, giving dimension at least \(k+9>n\).

Choose one such heavy ray from every part that has one. These rays
are mutually orthogonal, since one conflict between two would
contribute at least \(0.36/k^2>\delta\) to \(\sum f_i\). Denote
their set by \(C_0\), and let \(V=(\operatorname{span}C_0)^\perp\).
Its dimension \(d\) is at most \(16\) since \(|C_0|\ge k-8\).
Each ray in \(C_0\) has true mass greater than \(1/(2k)\).

Consider all sign words that conflict with at most one member of
\(C_0\), and call this set \(G\). The heavy rays themselves belong
to \(G\). Let \(r=\mu(G^{\mathrm c})\). Every word outside \(G\)
conflicts with at least two heavy rays, of combined true mass
greater than \(1/k\). If the conditional law on \(G\) had conflict
probability at least \(1/k\), then
\[
             q\ \ge\ (1-r)^2/k+2r/k=(1+r^2)/k.
\]
Thus the conditional conflict probability is below \(1/k\). By the
[independent-word criterion's clique argument](gram_pair_threshold.md#drawing-two-independent-sign-words),
\(G\) contains a set of at least \(k+1\) mutually orthogonal words.

## Finding the remaining directions

Each word in \(G\) outside \(V\) has the form \(\alpha c+v\), where
\(c\in C_0\) is its unique conflicting ray and \(v\in V\). In an
orthogonal set, words belonging to different \(c\)'s have mutually
orthogonal residuals \(v\). Thus in the set of \(k+1\) just obtained,
nonzero residuals can occur at at most \(d\) distinct heavy labels
(choose one nonzero residual at each such label). All other heavy
labels are perpendicular to all words of the set except for their
own parallel representative, if present. They may all be used.

Enumerate the subsets \(J\subset C_0\) with \(|J|\le d\). Keep all
heavy labels outside \(J\), then search their orthogonal complement
for enough sign words to reach \(k+1\). That complement has dimension
\(d+|J|\le32\). In a rational subspace of dimension \(b\), choose
\(b\) coordinates for which restriction is injective by Gaussian
elimination. The \(2^b\) possible projected signs determine every
possible sign vector in the subspace, and direct substitution
tests each. Testing the mutually orthogonal subsets takes bounded
work in dimension \(32\), apart from polynomial-length arithmetic.
There are \(O(n^{16})\) guesses for \(J\). The witness above ensures
that one succeeds.

The resulting \(k+1=n-7\) words can be completed by Verheiden's
theorem. Enumerate the possible sign vectors in their seven-dimensional
orthogonal complement by the same procedure and check the Gram
matrix. Each trial takes polynomial time and succeeds on the two
stated sample events. Independent trials give the claimed confidence
bound. Without a prescribed cutoff the expected number of trials
until a verified output is bounded by an absolute constant.
[Verheiden, *Arithmetical Properties of Combinatorial Matrices*](https://thesis.caltech.edu/2899/)

## Recovery with \(O(n\log n)\) samples

One trial needs only \(T=\lceil n\log n\rceil\) independent words. It
returns a verified Hadamard matrix with probability at least \(1/2\)
in polynomial time, independently of \(1/(n-8)-q\). Repetition gives
failure probability at most \(\eta\) with
\(O(n\log n\log(2/\eta))\) samples. The polynomial degree in this
argument is larger than in the preceding algorithm.

There is also a restriction on the law itself. Some Hadamard matrix
\(H\) of order \(n\) has
\[
 \mu\{\text{row rays of }H\}=1-O(1/n),\qquad
 d_{\mathrm{TV}}(\mu,\operatorname{Unif}(\text{row rays of }H))
      =O(n^{-1/2}).
\]
Here and throughout this proof the law is on rays, so that a word and
its negative count together. All implicit constants are absolute.

**Sampling a frame.** Keep a draw if it is perpendicular to *every*
preceding draw. This comparison includes the preceding discarded words.
The retained rays form an orthogonal set \(F\). Write \(p_x=\mu(x)\)
and \(d_x=\mu\{z:\langle x,z\rangle\ne0\}\) for a ray of positive
mass. The probability that \(x\) enters \(F\) is
\(p_x\sum_{j=0}^{T-1}(1-d_x)^j\). The polynomial
\(\sum_{j=0}^{T-1}(1-u)^j\) is convex on \([0,1]\), and
\(\sum_x p_x d_x=q\). Consequently
\[
 \mathbb E|F|\ge\frac{1-(1-q)^T}{q}
     \ge\frac1q-ne^{-T/n},\qquad
 \mathbb E\sum_{f\in F}d_f
     =\sum_xp_x[1-(1-d_x)^T]\le1 .                              \tag{2}
\]
The first estimate uses \(q\ge1/n\). In particular the deficit
\(d=n-|F|\) has expectation at most nine.

Use unit representatives \(u_x=x/\sqrt n\) for sign words \(x\), and
let \(M=\mathbb E u_xu_x^{\mathsf T}\). We may take \(n\ge32\),
since there are finitely many smaller orders. The trace estimate
in the first proof gives \(\|M-I/n\|_F\le4/n\). Put
\(V=(\operatorname{span} F)^\perp\). For every realization,
\[
 \int\|\operatorname{proj}_V u_x\|^2\,d\mu(x)
    =\operatorname{tr}(\operatorname{proj}_V M)
    \le(d+4\sqrt d)/n .                                         \tag{3}
\]
Write \(s_F(x)\) for the number of nonorthogonal members of \(F\).
Words with \(s_F(x)=0\) have full squared projection onto \(V\).
By (3) and \(\mathbb E d\le9\), their expected mass is at most
\(21/n\). Since
\[
 \int(s_F(x)-1)_+\,d\mu(x)=\sum_{f\in F}d_f-1+\mu\{s_F=0\},
\]
(2) bounds the expectation of this integral by \(21/n\). Markov's
inequality now gives, with probability at least \(1/2\), both \(d\le36\)
and \(\mu\{s_F\ge2\}\le84/n\).

**Concentration on that frame.** Suppose \(s_F(x)=1\) and let \(f\)
be its unique conflict. If \(x\) is a different ray, both sign
vectors \(x-f\) and \(x+f\) are nonzero and perpendicular to
\(F\setminus\{f\}\). The orthogonal projector onto this complement
has every diagonal entry equal to \((d+1)/n\), since each normalized
frame word has squared coordinates \(1/n\). For any vector \(v\) in
the complement, \(|v_j|^2\le(d+1)\|v\|^2/n\) on every coordinate.
Applied to \(x-f\) and \(x+f\), this puts their support sizes between
\(n/(d+1)\) and \(n-n/(d+1)\). Such a ray cannot occur if \(d=0\).
Otherwise
\[
 |\langle u_x,u_f\rangle|\le1-2/(d+1),\qquad
 \|\operatorname{proj}_V u_x\|^2
     =1-|\langle u_x,u_f\rangle|^2\ge1/(d+1).
\]
On the event just obtained, (3) thus bounds the mass of these
single-conflict rays by \(37(36+24)/n\). Adding the zero-conflict
mass and the mass with at least two conflicts gives
\[
                         \mu(F)\ge1-2500/n.                      \tag{4}
\]

**Bounded deletions and completion.** On the same event,
\[
 \sum_{f\in F}(p_f-1/n)^2
  \le q-\frac{2\mu(F)}n+\frac{|F|}{n^2}
  \le\frac{5016}{n^2}.                                          \tag{5}
\]
Here \(\sum p_f^2\le q\) counts repeated rays. Any frame ray with
\(p_f\le1/[2(n-8)]\) differs from \(1/n\) by at least \(1/(3n)\)
when \(n\ge32\). Thus after deleting at most \(B=9\cdot5016\)
rays from \(F\), the remaining frame \(C_0\) has every ray of mass
greater than \(1/[2(n-8)]\). Its complement has dimension
\(d_0\le B+36\).

Apply the preceding heavy-ray argument to this \(C_0\). For clarity,
if the words conflicting with at least two anchors have mass \(r\),
their conflicts with the anchors contribute more than \(2r/(n-8)\)
to the ordered pair probability when \(r>0\). Thus the conditional
law of the other words has conflict probability below \(1/(n-8)\).
It has \(n-7\) mutually orthogonal words by the clique argument.
Their nonparallel residuals at different single anchors are orthogonal
in \(C_0^\perp\). At most \(d_0\) distinct anchors can therefore require
replacement. Keeping all the other anchors allows a frame of at least
\(n-7\) words, as in the preceding completion proof.

The algorithm does not need the masses \(p_f\). If \(d>36\) it may
end the trial immediately. Otherwise try all deletions of at most
\(B\) rays and, for each candidate \(C_0\), the at most \(d_0\)
additional deletions allowed above. In the remaining complement of
dimension at most \(2(B+36)\), the coordinate-pivot enumeration finds
and checks every sign word. Search the resulting fixed-size list
for enough perpendicular words and complete by Verheiden's theorem.
These are absolute bounds, so this is polynomial in \(n\), though
the constants make it a theoretical sample bound. Every frame
satisfying (4) and the deficit bound has a successful choice.

Finally this completion retains all but an absolute number of rays
from \(F\). By (5) each removed ray has mass at most
\((1+\sqrt{5016})/n\). Hence (4) proves the asserted mass on the
row rays of some \(H\). On those rays
\(\sum_{f\in H}(p_f-1/n)^2=O(n^{-2})\) by the same calculation as
(5). Cauchy's inequality on the \(n\) rays and the \(O(1/n)\) mass
outside give the total variation estimate.
