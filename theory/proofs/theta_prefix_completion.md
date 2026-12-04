# Recovering missing rows from pairs of columns

Let \(n\) be a multiple of four, let \(2\le c<n\), and put \(g=n-c\).
There is an exact test on a \(g\times n\) sign matrix that recovers the last
\(c\) rows of a Hadamard matrix. Every Hadamard matrix of order \(n\)
has a choice of rows passing the test whenever \(2^{c-1}\le n\).
The test uses the Gram matrix of the given columns. It therefore gives
a degree-\(g\) coefficient for the [function-field theta kernel](function_field_theta_kernel.md).

## Reading the missing rows

Suppose \(RR^{\mathsf T}=nI_g\). Write
\[
 K=nI_n-R^{\mathsf T}R=Y^{\mathsf T}Y .
\]
Here \(K/n\) is the orthogonal projection onto the nullspace of \(R\).
We may take \(Y\) real of size \(c\times n\). Its columns \(y_j\)
have squared norm \(c\). If \(d_{ij}\) is the Hamming distance between
columns \(i,j\) of \(R\), then \(K_{ij}\equiv c+2d_{ij}\pmod4\),
including \(i=j\).

Take two distinct columns and allow either sign on each. If
\(\langle\alpha y_p,\beta y_q\rangle=c-2\), then
\(w=(\alpha y_p-\beta y_q)/2\) is a unit vector. For every \(j\),
\[
             \langle w,y_j\rangle
                  =(\alpha K_{pj}-\beta K_{qj})/2
                   \quad\hbox{is an odd integer}.
\]
Indeed, apply the same sign changes to the corresponding columns of \(R\).
The two signed columns now have odd Hamming distance, by the congruence
above. Their distances to any given column have opposite parity.
Undoing the sign on that last column preserves oddness.

The inner product of any two such unit vectors is an integer, since it
is half the difference or sum of two odd integers. Their lines therefore
coincide or are orthogonal. The test succeeds when there are \(c\)
distinct lines. To run it, scan the signed column pairs with inner
product \(c-2\) in \(K\) and collect the row vectors
\((\alpha K_{p*}-\beta K_{q*})/2\) up to sign. Distinct lines give distinct
rows up to sign because the \(y_j\) span the residual space.

On success, the \(c\) unit directions form an orthonormal basis. Every
\(y_j\) has \(c\) odd integer coordinates in this basis and squared
norm \(c\), so every coordinate is a sign. Appending the \(c\) collected
rows to \(R\) gives column Gram \(R^{\mathsf T}R+K=nI_n\).
In any sign completion two signed columns of the missing block with
inner product \(c-2\) differ in just one entry. Their half-difference is
then a signed coordinate vector. Hence every completion uses the same
recovered basis up to signs and order. The number of ordered completions
of a passing prefix is exactly \(2^c c!\).

## How many prefixes does the test see?

Fix any Hadamard matrix of order \(n\), delete \(c\) rows uniformly
without replacement, and retain the other \(g\) rows. The words in the
deleted part of each column belong to the binary cube of dimension
\(c\). Identify each word with its negative. This leaves \(M=2^{c-1}\)
classes. If more than half are occupied, every coordinate direction
occurs as a difference between two suitably signed columns. In fact
flipping that coordinate pairs the classes without fixed points. An
occupied set larger than half must contain both members of some pair.
Doing this for each coordinate supplies all \(c\) unit directions.

Let \(N_v\) count columns in class \(v\), and put
\(Z=\sum_v N_v^2-n^2/M\). If at most \(M/2\) classes occur,
Cauchy–Schwarz gives \(Z\ge n^2/M\). Two distinct columns of the
original matrix agree in precisely \(n/2\) rows. The probability that
they belong to the same class after deletion is
\(2\binom{n/2}{c}/\binom nc\le 1/M\), with the numerator taken as
zero for \(c>n/2\). Counting pairs of columns now gives
\(\mathbb E Z\le n(1-1/M)\). Consequently
\[
      \Pr(\text{the retained rows pass})\ \ge\ 1-\frac{2^{c-1}-1}{n}.
\]
In particular, some choice works at \(c=1+\lfloor\log_2 n\rfloor\),
and the proportion tends to one whenever \(2^c=o(n)\). The probability
is conditional on the given full matrix.

The upper limit on \(c\) is attained as a uniform guarantee for this
test. In a Sylvester matrix of order \(2^d\), restricting the columns
to any \(c\) rows gives binary words in a linear space of dimension
at most \(d\). Including their negatives increases the dimension by
at most one. Finding every coordinate vector as a difference in
this space requires \(c\le d+1\).

## The theta coefficient

For a sign prefix \(S\), let \(b_c(S)\) indicate that its
\(K=nI-S^{\mathsf T}S\) has at least \(c\) distinct collected rows
up to sign in the scan above. This finite test is defined on every
sign prefix. For the sign evaluations \(S(P)\) of a function-field
source on \(U(k)\), use the degree-\(g\) series
\[
 \sum_{P\in U(k)} b_c(S(P))
 \sum_{X\in\mathbb Z^{g\times n},\ X\equiv S(P)\ (4)}
    \exp\!\big(\pi i\,\operatorname{tr}(XX^{\mathsf T}Z)\big).
\]
Its coefficient at \(nI_g\) counts exactly the passing orthogonal
prefixes sampled, with their source multiplicities. Indeed a row of
\(n\) odd integers with squared norm \(n\) consists of signs, and
reduction modulo four singles out \(S(P)\).

For the uniform count in which every sign prefix has weight one,
write \(A_{n,c}\) for this coefficient and \(h_n\) for the number of
ordered Hadamard sign arrays. Row permutation preserves the set of
full arrays, so the random-deletion bound and the exact number of
completions give
\[
 \left(1-\frac{2^{c-1}-1}{n}\right) h_n
       \ \le\ 2^c c!\,A_{n,c}\ \le\ h_n .
\]
For \(2^{c-1}\le n\), positivity of this coefficient is equivalent to
existence at order \(n\). For a specified function-field source,
positivity still requires that its evaluations reach a passing
orthogonal prefix.

A portion of such a prefix can be built at every sufficiently large
order. Start with \(a\) orthogonal sign columns of length \(n\). The
[partial-row theorem](partial_row_join.md) supplies \(a=(1/2-o(1))n\)
after transposition. Repeating the occupancy calculation on these
\(a\) columns gives failure probability at most \((M-1)/a\). For
\(M\le a\), choose \(c\) rows exhibiting all coordinate directions
and remove them. These rows can also be found deterministically.
Choose the first row arbitrarily. After \(t\ge1\) choices, retain the
column pairs that agree up to sign on all \(t\) rows. Each surviving
pair will survive exactly \(n/2-t\) of the \(n-t\) choices for the
next row. Choose the row leaving the fewest pairs. Iterating gives
at most the mean pair count used in the proof, and hence more than
\(M/2\) occupied classes when \(M\le a\).
This leaves a \((n-c)\times a\) sign block with the
required pairs already among its columns. The remaining task is to
fill the other \(n-a\) columns so that the \(n-c\) rows are mutually
orthogonal. The occupancy argument supplies no such filling.
