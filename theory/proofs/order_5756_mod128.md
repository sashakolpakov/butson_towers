# A 128-modular Hadamard matrix of order 5756

Write \(p=1439\). We construct four symmetric sign matrices of order \(p\)
and insert them in the array
\[
 L(a,b,c,d)=\begin{pmatrix}
 a&b&c&d\\-b&a&-d&c\\-c&d&a&-b\\-d&-c&b&a
 \end{pmatrix}.
\]
The resulting sign matrix \(Y\) has order \(4p=5756\). We show directly
that its row and column Grams are \(5756 I\) modulo 128.

## The four coefficient matrices

Partition the \(p\) positions into twelve ordinary sites and one field
site. The ordinary widths are ten copies of 39, one 295, and one 423.
Their sum is 1108. The field site has width \(s=331\).

For each ordinary width \(r\), take a symmetric normalized real Hadamard
matrix of order \(r+1\) and delete its first row and column to get \(C_r\).
At orders 40 and 424 use the Sylvester double of a symmetric Paley I
matrix with parameter 19 and 211, respectively. At order 296 use the
Sylvester double of the symmetric Paley II matrix with parameter 73.
On this site the four diagonal blocks are
\[
                 (-C_r,-C_r,-C_r,J_r-2I_r).
\]
Between two ordinary sites, fill the four rectangles with constant signs
\((1,1,1,-1)\). Between an ordinary site and the field site use
\((1,1,1,1)\). Use the same signs in the transposed rectangles.

On \(\mathbb F_{331}\), take four circulants with coefficients given by
the vector \(f(x)\) below. Write \(D_1,D_2,D_3\) for the three cosets of
the cube subgroup in \(\mathbb F_{331}^{\times}\). For the stored witness
order them by their least positive representatives.

| \(x\) | \(f(x)\) |
| --- | --- |
| \(0\) | \((-1,-1,-1,1)\) |
| \(D_1\) | \((1,-1,1,-1)\) |
| \(D_2\) | \((1,1,-1,-1)\) |
| \(D_3\) | \((-1,1,1,-1)\) |

The four entries in position \((x,y)\) are \(f(y-x)\). These circulants
are symmetric because \(-1\) is a cube. Their line sums are
\((109,109,109,-329)\).

## The Gram calculation

At any one site the four diagonal blocks are symmetric and commute.
This holds for the core since \(C_r J=JC_r=-J\), and for the field site
by circulant multiplication. Within such a site the two Grams of the
quaternion array have the sum of the four squares on their block
diagonals and zero in the other blocks. Each outer sign pattern has
orthogonal rows and columns of square norm four. The other sites
therefore add \(4(p-r)\) to inner products in the same quaternion
coordinate and zero between different coordinates.

For an ordinary site the sum of squares is
\((3r+7)I+(r-7)J\), using \(C_r^2=(r+1)I-J\).
The off-diagonal product for two positions in the same coordinate is
therefore \(4p-3r-7\). The three possible values are 5632, 4864 and
4480, all multiples of 128.

For a nonzero field shift \(h\), count \(x\) for which \(x\) and
\(x+h\) belong to the same nonzero coset. The map
\(x\mapsto(x+h)/x\) bijects these \(x\) with the cubes other than
one, giving 109. Their coefficient vectors have dot product four.
Different nonzero cosets give zero, while \(x=0,-h\) each gives \(-2\).
Thus the sum of the four autocorrelations is \(4\cdot109-4=432\)
for every nonzero shift. Adding \(4\cdot1108\) gives \(4864\).

It remains to compare different sites. In the following products all
ordinary widths can be represented by 39 modulo 128. Put
\[
 P=L(1,1,1,-1),\quad Q=L(1,1,1,1),\quad
 T=L(1,1,1,37),\quad S=L(-19,-19,-19,55).
\]
Here \(T,S\) give the four-by-four matrices of line sums at ordinary
and field sites modulo 128. Between distinct ordinary sites the matrix
of row products is congruent to
\[
                  TP^{\mathsf T}+PT^{\mathsf T}+4(p-78)I=5376I .
\]
For columns the first two terms are \(T^{\mathsf T}P+P^{\mathsf T}T\),
with the same value for the sum. Between an ordinary site and the
field site the two product matrices are congruent respectively to
\[
 TQ^{\mathsf T}+QS^{\mathsf T}+1069 P Q^{\mathsf T},
 \qquad
 T^{\mathsf T}Q+Q^{\mathsf T}S+1069 P^{\mathsf T}Q .
\]
The coefficient \(1069=p-39-331\) counts the remaining ordinary
positions modulo 128. Every entry of each displayed matrix is
\(\pm2176=\pm17\cdot128\). This exhausts distinct row and column
pairs. Each diagonal entry is \(5756\), since every matrix entry is a sign.

The [sign generator](../code/final_mod128.py) builds the same array.
The [portable certificate](../certificates/mod128/README.md) includes
the rows and an independent standard-library verifier. Its exact maximum
absolute inner product is 5632 on both sides. This is the last finite
case of the [all-orders theorem](finite_mod128.md).
