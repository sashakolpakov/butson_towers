# Which clean rows and columns can be protected by their sign patterns?

Let \(X\) be a sign square of order \(n\). Choose \(k\) clean rows and
\(c\) clean columns, where a clean label is perpendicular to every other
label on its axis. Normalize at one of the chosen rows and one of the
chosen columns, so that both are all ones, and keep this normalization
for all enlargements. The counts \(k,c\) include these two border
labels on their respective axes.

Group the remaining columns according to their signs on the \(k\) rows.
A hypothesis of the [protected row repair](fixed_margin_anchor_transport.md#preserving-clean-rows-and-columns)
places every group indicator in the span of those rows restricted to the
remaining columns. There is a transposed hypothesis on the remaining
rows. Removing the all-one border recovers exactly the binary conditions,
since changing a sign vector to its binary pattern preserves its span
together with the constant vector.

At every \(n\equiv12\pmod {16}\), a square with four protected rows
and four protected columns satisfying these hypotheses cannot extend
the chosen sets to any larger pair of sets of sizes \(K,C\) that again
satisfy both hypotheses and
\[
                      n>2KC.
\]
Here the originally protected entries stay fixed and the rest of the
square may be changed. In particular the obstruction also applies if the
initial and final squares are Hadamard. It limits induction by this
particular sufficient condition.

## Sizes of the pattern classes

Let \(B\) be the \(k\)-by-\(c\) crossing of the chosen rows and columns,
and \(F\) the remaining part of the chosen rows. Write \(p_i\) for the
distinct column patterns of \(F\) and \(N_i\) for their multiplicities.
The row space of \(F\) lies in the space of functions constant on each
class. The indicator hypothesis says that the two spaces are equal.
If \(kc<n\), then
\[
             nI-FF^{\mathsf T}=BB^{\mathsf T},\qquad
             \|BB^{\mathsf T}\|\le \|B\|_F^2=kc .
\]
Thus \(F\) has row rank \(k\), there are exactly \(k\) classes, and
\(P=[p_1\ \cdots\ p_k]\) is invertible. The square matrix
\(U=P\operatorname{diag}(\sqrt{N_i})\) has
\(UU^{\mathsf T}=FF^{\mathsf T}\), so the eigenvalues of
\(U^{\mathsf T}U\) belong to \([n-kc,n]\). Its diagonal gives
\[
                   n/k-c\le N_i\le n/k.                     \tag{1}
\]
The deficits \(n/k-N_i\) are nonnegative and sum to \(c\). For two
distinct rows \(a,b\) of the square pattern matrix,
\[
       (n/k)(PP^{\mathsf T})_{ab}
       =\sum_i(n/k-N_i)p_{ai}p_{bi}-(BB^{\mathsf T})_{ab}.
\]
Both terms on the right have magnitude at most \(c\). When \(n>2kc\)
the off-diagonal integer on the left before scaling has magnitude
less than one, proving that \(P\) is Hadamard. If \(k\) is even the
integer is even, and \(n>kc\) already suffices. Applying this argument
to the protected columns similarly gives a \(c\)-square Hadamard
pattern matrix \(Q\) when \(n>2kc\). Its columns \(q_j\) are the
free row patterns on the chosen columns written vertically. Denote
their multiplicities by \(E_j\).

## How a new perpendicular row splits the classes

Let \(y\) be a sign row perpendicular to the chosen rows, and let
\(t_i\) be its sum on class \(i\). Let \(y_C\) consist of its entries
in the protected columns, written as a column vector. Orthogonality
gives \(Pt=-B y_C\), whence
\[
             \sum_i t_i^2/N_i
              =(B y_C)^{\mathsf T}(FF^{\mathsf T})^{-1}B y_C
              \le kc^2/(n-kc).
\]
By (1), \(|t_i|/N_i\le kc/(n-kc)\). For \(n>2kc\) each sign thereby
occurs at least \(n/(2k)-c\) times in each class. In particular if
\(n>2k(c+d)\), deleting any \(d\) more columns still leaves both
signs in every class. Adding just \(y\) therefore produces \(2k\)
distinct classes. Their indicators cannot lie in the span of \(k+1\)
rows when \(k>1\). The lower bound \(n/(2k)-c\) is sharp already
with one all-one protected row, by putting all deleted columns on one
side of a balanced new row whenever the setup permits.

For a larger enlargement suppose that both the old and new row
indicator hypotheses hold, the old protected entries are retained, and
\(n>2KC\). Here \(K\ge k\) and \(C\ge c\) count the final protected
labels. The new pattern matrix \(P'\) is Hadamard. Restrict its rows
to the old row labels. Each resulting column equals one old pattern
\(p_i\). Let \(g_i\) count its occurrences, provisionally allowing
zero. The restricted rows of \(P'\) are mutually perpendicular, so
\[
                      P\operatorname{diag}(g_i)P^{\mathsf T}=KI_k.
\]
Since \(P\) is Hadamard, \(g_i=K/k\) for each \(i\), and in particular
\(k\mid K\). If \(K>k\), any new row of \(P'\) has signs
\(\eta_h\) perpendicular to every old row. For each old class let
\(u_i\) be the sum of the \(\eta_h\) over its children. Then \(Pu=0\),
so every \(u_i\) vanishes. The number \(K/k\) of children must be
even. The transposed proof gives an even \(C/c\) whenever \(C>c\).
These statements allow changes anywhere outside the originally protected
rows and columns.

## Arithmetic imposed by both axes

Assume \(n>2kc\) and both indicator hypotheses. The
crossing has Gram eigenvalues
\[
   BB^{\mathsf T}p_i=(n-kN_i)p_i,\qquad
   B^{\mathsf T}Bq_j=(n-cE_j)q_j .
\]
If \(k>c\), the first matrix has a zero eigenvalue and hence \(k\mid n\).
If \(c>k\), the second forces \(c\mid n\).

Now let \(c=k\) and put \(M=P^{\mathsf T}BQ/k\). For any free row
of class \(j\), perpendicularity to the protected rows forces its
sum on free column class \(i\) to be \(-M_{ij}\). For any free
column of class \(i\), perpendicularity to the protected columns gives
the same sum on free row class \(j\). Thus
\[
 M_{ij}\in\mathbb Z,\qquad M_{ij}\equiv N_i\equiv E_j\pmod2.
\]
Also \(MM^{\mathsf T}=\operatorname{diag}(n-kN_i)\),
\(M^{\mathsf T}M=\operatorname{diag}(n-kE_j)\), and
\(\|M\|_F^2=k^2\). If the common parity is odd, all its entries must
be signs. Each row squared norm is then \(k\), so \(k\mid n\).
If the parity is even, every row squared norm is nonnegative and is
congruent to \(n\bmod 2k\). Their mean is \(k\). In both cases the
least nonnegative residue of \(n\) modulo \(2k\) is at most \(k\).

At \(n=4m\equiv12\pmod {16}\) the obstruction is stronger. Suppose
\(8\mid k\). Since \(k\nmid n\), the class sizes must all be even.
Write \(L_i=N_i/2\) and \(W=M/2\). Its row squared norms are
\[
                   h_i=m-(k/2)L_i\equiv3\pmod4.
\]
The column squared norms have the same congruence. By
\((WW^{\mathsf T})W=W(W^{\mathsf T}W)\), a nonzero entry of \(W\)
can only connect a row and a column of the same norm. Each norm \(h\)
is positive. The corresponding block \(V\) has full row and column
rank because both its Grams are \(hI\). In particular it is a square
of order \(d_h\).

Its reduction modulo two is invertible. For every binary vector \(x\),
viewed also as an integer vector, the squared norm identity gives
\(\operatorname{wt}(Vx\bmod2)\equiv h\operatorname{wt}(x)\bmod4\),
since an integer square is its parity modulo four. Summing the powers
of \(i=\sqrt{-1}\) over all such vectors therefore gives
\[
                   (1+i)^{d_h}=(1-i)^{d_h}.
\]
It follows that \(4\mid d_h\). The value of \(L_i\) depends only on
\(h_i\), so \(4\mid\sum_i L_i\). On the other hand
\(\sum_i L_i=(n-k)/2\equiv2\pmod4\). This contradiction excludes
every such \(k\).

Start now with four clean rows and four clean columns satisfying the
indicator conditions. Every width that increases in a nested
enlargement under the displayed bound on \(n\) must become a multiple
of eight. If the new widths are unequal the larger one must divide
\(n\), impossible at \(n\equiv12\pmod {16}\). Equal increased widths
were excluded by the squared norm calculation. This proves the initial
claim.

## When a dyadic sequence of protected sets exists

There is a matching construction for the dyadic schedule itself.
Let \(n\equiv4\pmod8\), let \(k\ge4\) be a power of two, and assume
\(n>2k^2\). Nested clean rows and columns with the two indicator
properties at all equal widths \(4,8,\ldots,k\) exist in a single
sign square if and only if
\[
                             n\equiv4\pmod {2k}.
\]
Indeed at each width \(j\) the least residue modulo \(2j\) must be
at most \(j\). Starting with \(n\equiv4\pmod8\), induction excludes
the alternative \(n\equiv j+4\pmod{2j}\) at each \(j\ge8\).

For the converse let \(H\) be the symmetric Sylvester matrix of
order \(k\) with all-one first row and column, and put \(B=J-2I_k\).
Use \(B\) on the first \(k\) rows and columns. In the remaining
columns use each column pattern \(h_i\) of \(H\) on the first \(k\)
rows. Use the same patterns and multiplicities on the other axis,
with the all-one pattern indexed by zero. Set
\[
    N_0=(n-(k-2)^2)/k,\qquad N_i=(n-4)/k\quad(i>0).
\]
These even integers sum to \(n-k\) and exceed \(k-2\) under the
size hypothesis. The eigenvalues of \(B\) in the Walsh basis are
\(k-2,-2,\ldots,-2\), so
\(BB^{\mathsf T}+H\operatorname{diag}(N_i)H^{\mathsf T}=nI\).
The restricted column Gram on the protected labels has the same value.

Between two distinct free classes choose a rectangular checkerboard
of signs, with all row and column sums zero. Inside class \(i\) use
a circulant sign square with row and column sums \(-(k-2)\) for
\(i=0\), or \(+2\) otherwise. The even class sizes and their lower
bounds allow these sums. They are precisely the negatives of the
diagonal entries of \(H^{\mathsf T}BH/k\). Thus every free label
is perpendicular to every protected label on its axis.

Normalize at the first protected row and column. On free columns
this changes the protected patterns only by fixed row signs, since
the first row there is positive. The same assertion up to fixed signs
holds on free rows after normalization. For an earlier dyadic prefix
of size \(j\), restriction of the columns of \(H\) to its first
\(j\) coordinates gives the \(j\) columns of the Sylvester matrix
of order \(j\). The columns of \(B\) beyond that prefix restrict to
the all-one pattern, already present. Dephasing introduces the same
fixed sign changes on all these patterns. The resulting \(j\) patterns
are independent, so their class indicators belong to the protected span.
The transposed argument gives the column condition. The uncontrolled
pairs lie between the free labels. The construction proves existence
of the stated clean frames at these widths and gives no bound below
the Hadamard stopping threshold.
