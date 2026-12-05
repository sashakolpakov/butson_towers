# A Williamson-type construction from a dyadic multiple of the half order

Let $q$ be any odd prime power and $h=(q-1)/2$. If a symmetric real
Hadamard matrix of order $gh$ exists for a power of two $g$, then there
are four Williamson-type matrices of order $g^2q$. In particular there
is a real Hadamard matrix of order $4g^2q$. Both congruence classes of
$q$ modulo four are allowed. For $q\equiv1\pmod4$ and $g=1$ this
recovers the symmetric-half-order hypothesis in Miyamoto's construction.
The result at general $g$ asserts pairwise amicability of the four
matrices. [Seberry and Yamada, Lemma 26 and Corollary 29](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf#page=21)

We first give a more general input condition. Suppose $B$ and $H$ are
real Hadamard matrices of orders $d$ and $hd$, respectively, such that

$$
               H(I_h\otimes B)^T=(I_h\otimes B)H^T.               \tag{1}
$$

Then there are Williamson-type matrices $X_1,\ldots,X_4$ of order
$dq$. This means that their entries are signs, $X_iX_j^T=X_jX_i^T$,
and $\sum_i X_iX_i^T=4dq I_{dq}$. The usual four-block Williamson
array consequently has order $4dq$ and Gram matrix $4dq I_{4dq}$.
We prove this condition in the cases $d=g^2$ above and $d=4k$ when
a width-$k$ packet of length $h$ is given.

## Two matrices from the field

Work in $\mathbb F_q$, let $\chi$ be the quadratic character extended
by $\chi(0)=0$, and let $R$ be the subgroup of nonzero squares. Its order
is $h$. Choose a nonsquare $\gamma$, taking $\gamma=-1$ when
$q\equiv3\pmod4$. Define matrices on $R$ by
$$
       P_{xy}=\chi(x-y),\qquad T_{xy}=\chi(x-\gamma y),\qquad
       S_{xy}=\mathbf1_{y=x^{-1}} .
$$
Both $P$ and $T$ depend only on $y/x$, since $x$ is a square. They act
by convolution on the abelian group $R$. For any such convolution matrix
$L$, $SLS=L^T$ and $LS$ is symmetric. A symmetric convolution matrix
commutes both with $S$ and with every other convolution matrix on $R$.

As $y$ ranges over $R$, the two arguments $y,\gamma y$ together run
over $\mathbb F_q^\times$. Hence
$$
                  PP^T+TT^T=qI_h-2J_h.                             \tag{2}
$$
Indeed, over the whole field $\sum_z\chi(x-z)\chi(w-z)$ is $q-1$ for
$x=w$ and $-1$ for $x\ne w$. In the latter case
$z\mapsto(x-z)/(w-z)$ sends $\mathbb F_q\setminus\{w\}$ bijectively
onto $\mathbb F_q\setminus\{1\}$. Omitting $z=0$ subtracts one in
either case. The row sum of $P$ is
$$
 \sum_{y\in R}\chi(1-y)
  =\tfrac12\left(\sum_{y\ne0}\chi(1-y)+\sum_y\chi(y)\chi(1-y)\right)
  =\frac{-1-\chi(-1)}2.
$$
The second sum follows from the same distinct-shift identity. The two
row sums together equal $-1$.

We need four scalar blocks $U_i$, three of row sum zero and one of row
sum one. In the following table $j$ indexes the block whose zeros will be
filled. The permutation matrix $F$ records precisely those positions.
In both rows $U_3=U_4=0$.

| Field order | $U_1$ | $U_2$ | $j$ | $F$ |
|---|---|---|---|---|
| $q\equiv1\pmod4$ | $-P$ | $TS$ | $1$ | $I_h$ |
| $q\equiv3\pmod4$ | $-T$ | $PS$ | $2$ | $S$ |

In the first row $P$ is symmetric. In the second row $T_{xy}=\chi(x+y)$
is symmetric. Thus $U_1,U_2$ are symmetric and commute in both rows.
Multiplication on the right by $S$ preserves row sums and row Grams.
The row sums are $r_1=1$, $r_2=r_3=r_4=0$, and (2) gives
$\sum_i U_iU_i^T=qI_h-2J_h$. The matrix $T$ has a sign everywhere,
since $R$ and $\gamma R$ are disjoint. The zeros of $P$ are precisely
on its diagonal. The zeros of $PS$ are therefore precisely where $S$
equals one. This also covers $q=3$, for which $R$ has one element.

## The bordered array in sign units

Put $\mathcal U_i=U_i\otimes B$, $\mathcal V_j=F\otimes B$,
$\mathcal V_{3-j}=0$ and
$$
                  \mathcal V_3=\mathcal V_4=H(F\otimes I_d).
$$
Here $j=1$ or $2$ as in the table. Each $\mathcal U_i\pm\mathcal V_i$
is a sign matrix. At index $j$ the copies of $B$ fill exactly the
missing blocks. At indices $3,4$ a column permutation preserves
the signs of $H$.

The $\mathcal U_i$ are pairwise amicable. For the $\mathcal V_i$, the
only mixed product to check is that of $\mathcal V_3$ with
$\mathcal V_j$. Since $FF^T=I_h$,
$$
 \mathcal V_3\mathcal V_j^T=H(I_h\otimes B^T),\qquad
 \mathcal V_j\mathcal V_3^T=(I_h\otimes B)H^T.
$$
These are equal by (1), including when $\mathcal V_3$ is nonsymmetric.
The sums of the row Grams are
$$
 \sum_i\mathcal U_i\mathcal U_i^T
     =d(qI_h-2J_h)\otimes I_d,\qquad
 \sum_i\mathcal V_i\mathcal V_i^T=(d+2hd)I_{hd}=qdI_{hd}.         \tag{3}
$$

Let $J_2$ have all entries one, $K_2=2I_2-J_2$, and
$C_i=J_2\otimes\mathcal U_i+K_2\otimes\mathcal V_i$.
In this two-block arrangement its entries are precisely those of
$\mathcal U_i+\mathcal V_i$ and $\mathcal U_i-\mathcal V_i$.
The identities $J_2K_2=0$, $J_2^2=2J_2$, $K_2^2=2K_2$ show
that $C_iC_j^T=C_jC_i^T$ and that
$$
     \sum_i C_iC_i^T=4dq I_{2hd}-4d(J_{2h}\otimes I_d).          \tag{4}
$$

Put $e=\mathbf1_{2h}$, $E=e\otimes I_d$, and take
$\sigma_1=-1$, $\sigma_2=\sigma_3=\sigma_4=1$. Use the following border
on each matrix:
$$
 X_i=\begin{pmatrix}
       B & \sigma_i(e^T\otimes B)\\
       \sigma_i(e\otimes B) & C_i
     \end{pmatrix}.                                                \tag{5}
$$
Every entry is a sign. For clarity, the same $B$ occurs in both borders
even when $B$ is nonsymmetric. The row-sum condition on $U_i$ gives
$C_i(e\otimes B^T)=2d r_i E$. Thus the top left, top right and bottom
right blocks of $X_iX_j^T$ are respectively
$$
 d(1+2h\sigma_i\sigma_j)I_d,\qquad
 d(\sigma_j+2\sigma_i r_j)E^T,\qquad
 d\sigma_i\sigma_j EE^T+C_iC_j^T .
$$
The bottom left block is $d(\sigma_i+2\sigma_jr_i)E$.
Since $r_i=(1-\sigma_i)/2$, the coefficient in the top right block is
$\sigma_i+\sigma_j-\sigma_i\sigma_j$, which is symmetric in $i,j$.
This proves pairwise amicability. In the sum of the four self-products
the off-diagonal blocks vanish because $\sum_i\sigma_i(1+2r_i)=0$.
The top block is $4dqI_d$ and the bottom block is $4dqI_{2hd}$ by
(4) and $EE^T=J_{2h}\otimes I_d$. This proves the stated norm
identity, with no symmetry hypothesis on either of the sign inputs
in (1). The two constant matrices $J_2,K_2$ and the signs of the
four borders are the mechanism of the scalar lemma. [Seberry and Yamada,
proof of Lemma 26, printed pp. 117–118](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf#page=22)

## Starting with a symmetric Hadamard matrix

Let $A$ be symmetric Hadamard of order $hg$. Use the vector space
$G=\mathbb F_2^{\log_2 g}$, its standard dot product, and the normalized
Walsh matrix $W_{uv}=g^{-1/2}(-1)^{u\cdot v}$. On two copies of $G$
put
$$
 M_{(u,v),(x,z)}=g^{-1/2}(-1)^{v\cdot x}\mathbf1_{z=x+u}.
$$
Rows with different $u$ have disjoint supports. For equal $u$, Walsh
orthogonality in $v$ shows $MM^T=I_{g^2}$. Write
$M_h=I_h\otimes M$ and define
$$
      H=\sqrt g\, M_h(A\otimes I_g),\qquad
      B=gM(I_g\otimes W).
$$
The entry of $H$ on group indices $i,j$ and internal row $(u,v)$,
column $(y,z)$ equals
$(-1)^{v\cdot(z+u)}A_{(i,z+u),(j,y)}$. The corresponding entry of
$B$ is $(-1)^{v\cdot y+(y+u)\cdot z}$. Both matrices have entries in $\{-1,1\}$.
Orthogonality gives $HH^T=hg^2 I$ and $BB^T=g^2 I$. Finally
$$
 H(I_h\otimes B)^T=g\sqrt g\,M_h(A\otimes W^T)M_h^T
$$
is symmetric. This supplies (1) with $d=g^2$.

For instance, suppose $T$ is a sufficient symmetric Hadamard exponent
for every odd part through $X$, including all larger exponents by
doubling. Fix $0\le j<T$. For every odd prime power $q\le2X$ with
$q\equiv1\pmod{2^{T-j+1}}$, the order $2^j(q-1)/2$ has two-adic
valuation at least $T$ and odd part at most $X$. The construction gives
Williamson-type matrices of order $2^{2j}q$. This quantifies the trade
between divisibility of the half order and the output power of two.
[Symmetric order bound](complementary_matrix_orders.md#symmetric-orders-from-the-same-polynomial-matrices)

## Starting with a packet

Let $V(z)$ be a width-$k$ packet of length $h$ in the sense of the
[polynomial-matrix construction](complementary_matrix_orders.md#polynomial-matrices-with-two-signs-per-row),
where $k$ is a power of two. Evaluating at the cyclic shift of order
$h$ gives a $kh$-square matrix $V$ with both Grams $2hI$.
Each time coefficient occurs once in each block row of the cyclic
array. In each coefficient every row and every column has two signed
entries at opposite colours. Form the symmetric matrix
$$
 P_0=\begin{pmatrix}0&V\\V^T&0\end{pmatrix}
$$
and reorder both indices by their position on the cyclic group first.
It has $h$ block rows of width $w=2k$, $P_0^2=2hI$, and each spatial
block has two signed neighbours of opposite colour in every row.
Both halves inherit the original colouring $\chi$.

Let $W_2=((1,1),(1,-1))$, put $N=(P_0\otimes W_2)/2$, and let $Q_w$
be a sign Walsh matrix of order $w$. Define the $2w$-square sign matrix
$$
 B_{(i,e),(j,f)}=(-1)^{e(\chi(i)+f)}(Q_w)_{ij},
 \qquad e,f\in\{0,1\}.
$$
It is a row signing of $Q_w\otimes W_2$, so $BB^T=2wI$.
Put $H=N(I_h\otimes B)$. In an entry of $H$, the two neighbours
$i_1,i_2$ of a row of the corresponding block of $P_0$ supply four
signs before division by two. The two signs from a given neighbour
$i$ have product $(-1)^{e+\chi(i)+f}$ for row bit $e$ and column bit
$f$. The products for the two neighbours are opposite. Thus all four
signs together have product $-1$ and their sum is $2$ or $-2$. This
proves that every entry of $H$ is a sign. Since $N=N^T$ and $N^2=hI$, we obtain
$HH^T=2whI$ and $H(I_h\otimes B)^T=2wN$. Condition (1) now holds
with $d=2w=4k$.

The exact-length theorem gives a packet with
$\log k=O((1+\log\log(3h))^3)$ at every $h$. We therefore obtain
Williamson-type matrices of order $4kq$ and an ordinary Hadamard
matrix of order $16kq$ at every odd prime power $q$. The new output
structure permits substitution in any available four-variable
orthogonal design of type $(t,t,t,t)$, giving order $16tkq$. The
unrestricted cubic upper bound for the dyadic exponent of an ordinary
Hadamard order remains the one in the packet theorem.
[Packet width and symmetric orders](complementary_matrix_orders.md) ·
[Four-variable design substitution](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex)
