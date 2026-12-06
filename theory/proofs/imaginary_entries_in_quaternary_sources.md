# How few imaginary entries can a quaternary Hadamard matrix have?

Let \(N\equiv2\pmod4\), and let \(H\) be an \(N\times N\) matrix over
\(\{1,-1,i,-i\}\) satisfying \(HH^*=NI\). Count the entries equal to
\(i\) or \(-i\) in the given matrix, and call their number \(T\).
Signed permutations of rows and columns preserve \(T\). Multiplication
of one row by \(i\) can change it.

**Theorem.** For \(N\ge10\) the count satisfies
\[
             T=N\qquad\text{or}\qquad T\ge N+2\lceil\sqrt N\rceil .
\]
Equality \(T=N\) holds precisely for the signed row and column
permutations of \(C+iI\), where \(C\) is a symmetric real conference
matrix of order \(N\). For a set of relative density one among
\(N\equiv2\pmod4\), every such \(H\), if one exists, satisfies the
second bound.

The gap concerns full quaternary matrices. Its proof uses both row and
column orthogonality. The support identity below already applies to
three rows of a partial matrix.

## The imaginary supports of three rows

For a row \(u\), let \(x_u\in\mathbb F_2^N\) indicate the positions
where \(u\) is imaginary. Write \(d(x,y)=|x+y|\) for the Hamming
distance, where \(|x|\) counts the ones in \(x\). For any three
distinct, mutually orthogonal quaternary rows \(u,v,w\) of width \(N\),
\[
        (x_u+x_w)\mathbin{\cdot}(x_v+x_w)=1
        \qquad \text{in }\mathbb F_2 .
\]

To see this, let \(\sigma_u\) be the sum modulo four of the exponents
in \(u_j=i^{a_j}\). In the coordinatewise ratios \(u_j\bar v_j\),
orthogonality gives equal numbers of \(1\) and \(-1\), say \(k\)
of each, and equal numbers of \(i\) and \(-i\), say \(\ell\) of
each. Thus \(d(x_u,x_v)=2\ell\) is even and
\[
       \sigma_u-\sigma_v\equiv 2k+4\ell
                    \equiv N-d(x_u,x_v)\pmod4 .
\]
Sum this congruence around the three ordered pairs \((u,v),(v,w),(w,u)\).
The three distances sum to \(3N\equiv2\pmod4\). For \(a=x_u+x_w\)
and \(b=x_v+x_w\), the sum is also
\(2(|a|+|b|-|\operatorname{supp}(a)\cap\operatorname{supp}(b)|)\).
Since both weights are even, the intersection has odd size, as claimed.

Two rows in such a triple cannot have equal imaginary supports, since
the dot product would be the parity of an even weight. Complementary
supports would give dot product zero as well. In particular, rows with
just one imaginary entry have distinct pivots. If two such rows have
pivots \(j,k\), any third row \(w\) satisfies \((x_w)_j=(x_w)_k\)
by the same identity. Thus a new row extending a frame with several
singleton pivots is real on all those pivots or imaginary on all of them.
All the corresponding column statements follow by transposition.

## The gap above \(N\)

We prove a bound that also covers \(N=6\). For \(N\ge6\), either
\(T=N\) or
\[
                T\ge \min\{\,2N-2,\ N+2\lceil\sqrt N\rceil\,\}.
\]
The minimum gives the stated theorem for \(N\ge10\).

Let \(M\) be the zero-one matrix of imaginary positions. All its row
weights have the same parity, since every two rows have even Hamming
distance. The same holds separately for the columns. If the row
weights are even, at most one row has weight zero by the triple
identity, and the others each contribute at least two. This gives
\(T\ge2N-2\). Even column weights give the same bound. We can
therefore assume all row and column weights are odd. In particular
\(T\ge N\). If \(T=N\), each row and column has weight one. Move the
pivots to the diagonal and change row signs to make them \(+i\).
Writing \(H=C+iI\), its Gram equations are
\(CC^{\mathsf T}=(N-1)I\) and \(C=C^{\mathsf T}\). The off-diagonal
entries of \(C\) are signs and its diagonal is zero. Conversely, those
conditions on \(C\) give \(HH^*=NI\) and \(T=N\).

Suppose \(e=T-N>0\). If \(e\ge N\), the bound holds already. Take
\(e<N\). At most \(e/2\) rows have weight greater than one, and
the same is true for the columns. The singleton rows have distinct
pivots. Hence at least \(N-e>0\) of them have pivots in singleton
columns. Call each of these an isolated pair.

One isolated pair suffices to show \(MM^{\mathsf T}=I\) over
\(\mathbb F_2\). Let the corresponding row mask be the unit vector
\(e_j\). For any two other row masks \(x,y\), isolation gives
\(x_j=y_j=0\). The triple identity gives
\((x+e_j)\cdot(y+e_j)=1\), so \(x\cdot y=0\). All rows have odd
weight, and \(e_j\) is perpendicular to every other row. Since \(M\)
is square, also \(M^{\mathsf T}M=I\). It follows that *every*
singleton row and *every* singleton column belongs to an isolated
pair.

Remove all these pairs. The remaining square block has size \(s>0\).
Each remaining row has at least three imaginary entries, so
\(2s\le e\). After permuting rows and columns and changing signs on
the isolated rows, write
\[
 H=\begin{pmatrix} A+iI & B\\ E & D\end{pmatrix},
 \qquad D=F+iG ,
\]
where \(D\) is the \(s\times s\) block, \(A,F,G\) are real, and \(B,E\)
are sign matrices. The off-diagonal blocks of \(HH^*\) and \(H^*H\)
have vanishing imaginary parts. They give
\[
           E^{\mathsf T}=BG^{\mathsf T},\qquad
           B=E^{\mathsf T}G,\qquad
           B(G^{\mathsf T}G-I_s)=0.
\]
The last \(s\) columns have Gram
\(B^{\mathsf T}B+D^*D=NI_s\). If \(s^2<N\), the operator norm
satisfies \(\|D\|_{\rm op}^2\le\|D\|_F^2=s^2<N\), so
\(B^{\mathsf T}B\) is positive definite. Full column rank of \(B\)
now forces \(G^{\mathsf T}G=I_s\). An integral orthogonal matrix is a
signed permutation, while every row of \(G\) has at least three
nonzero entries. This contradiction proves \(s\ge\lceil\sqrt N\rceil\).
Together with \(e\ge2s\), this proves the bound.

At order six the conclusion is \(T=6\) or \(T\ge10\). Both endpoints
occur. Start with the Paley conference matrix of order six and form
\(C+iI\). Multiplying one row by \(i\) changes its number of imaginary
entries from one to five. The same construction at order ten gives
\(T=10\) and \(T=18\), attaining both endpoints there too. In the
broader complex alphabet, Liang, Hu, Sun and Chen determined all
possible counts of real entries at order six. Their Theorem 9(v)
also excludes \(T=7,8,9\) in that dimension.
[Liang, Hu, Sun and Chen, Theorem 9(v)](https://arxiv.org/pdf/1904.10181#page=10)

## Which widths allow the equality case?

The symmetric conference condition requires \(N-1\) to be a sum of
two integer squares. Thus at any width \(N\ge10\) where \(N-1\) fails
this test, every full quaternary matrix satisfies the larger bound.
[Goethals and Seidel, Theorem 3.1](https://doi.org/10.4153/CJM-1967-091-8)

For completeness, sums of two squares have natural density zero.
Every prime \(p\equiv3\pmod4\) dividing \(x^2+y^2\) divides both
\(x\) and \(y\), so its valuation in a positive sum of two squares
is even. For any finite set of these primes, the fraction of integers
avoiding valuation one at all of them tends to
\(\prod_p(1-(p-1)/p^2)\) by the Chinese remainder theorem. This
product tends to zero as the set grows, since the reciprocals of
primes \(3\bmod4\) have divergent sum. A translate of a density-zero
set still has density zero, also relative to the positive-density
progression \(N\equiv2\pmod4\). This proves the density assertion.
