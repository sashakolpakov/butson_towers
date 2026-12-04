# A correlated Paley join and its missing row

The real test in the [partial join](partial_row_join.md) compares
$K=C^TA^TB/b$ with a sign corner. Each row and column of $K$ has
squared norm $a^2/b$, and its scalar product with the corresponding
row or column of $-Z$ must equal that norm. Thus every row and column
must have sum of absolute values at least $a^2/b$.

There are explicit joins satisfying all these inequalities with
$a/b\to1$. Even so, none of the joins below admits a single sign
row completing one of its prescribed border rows. The obstruction
comes from the individual column norms after a Hadamard transform.

## The three prescribed blocks

Take any prime power $q\equiv3\pmod4$ and put $d=q+1$, $a=qd$,
$b=d^2$. Let $T$ be the skew Paley conference matrix with first row
$(0,1,\ldots,1)$, first column its negative transpose, and lower
core $Q$. Thus $T^2=-qI$, $Q\mathbf1=0$ and $QQ^T=qI-J$. Write
$R=I+T$ and $M=I+Q$. Use the ordinary order-$a$ Spence matrix
\[
                  A=I_d\otimes J_q+T\otimes M.
\]
Indeed $MM^T=dI-J$ and $M\mathbf1=M^T\mathbf1=\mathbf1$, which
give $AA^T=aI$. Index the $d$ outer coordinates from $0$ to $q$.
Take $C=R^T\otimes (R^T)_{1:q,:}$, where $1:q$ includes both
endpoints. Its columns with second index $1,\ldots,q$ give
$S=R^T\otimes M^T$. Its remaining $d$ columns give
$C_0=R^T\otimes\mathbf1_q$. [Paley and Spence identities](scarpis_extension.md)

The other source uses $R\otimes R$. Independently in each outer row
$r$, omit any one inner row $\pi(r)$ and list the other $q$ rows in
any order $\lambda(r,1),\ldots,\lambda(r,q)$. Give a retained row
with inner label $h$ the sign $R_{h,r}$. Thus
\[
          B_{(r,k),(u,v)}
             =R_{r,u}R_{\lambda(r,k),r}R_{\lambda(r,k),v}.
\]
This permits $[d(q!)]^d$ choices of omission and ordered list; no
inequivalence claim is needed.

## A sign certificate for every row and column of the real test

The rows of $K$ are indexed by columns of $C$. Define a sign matrix
$X$ as follows. On the interior rows take $X=B$ in the same order.
On the $d$ border rows put
\[
 G=(qI+T)R^T=2qI-(q-1)T,\qquad
 X_{t,(u,v)}=\operatorname{sgn}(G_{v,t})R_{v,u}.
\]
The columns of $G$ have sum of absolute values $a$, and
$\operatorname{sgn}(G)=R^T$. From $AC_0=G\otimes\mathbf1_q$ the
border entries of $K$ are
\[
 K_{t,(u,v)}
   =\frac{dG_{v,t}R_{v,u}-
       \sum_rG_{r,t} R_{r,u}R_{\pi(r),r}R_{\pi(r),v}}{d^2}.
 \tag{1}
\]
Here we used $\sum_k R_{\lambda(r,k),r}R_{\lambda(r,k),v}
=d\delta_{rv}-R_{\pi(r),r}R_{\pi(r),v}$.

For an interior row $i$, the scalar product of $X_i$ with $K_i$ is
$(AS)_{ii}$ by $BB^T=bI$. Direct multiplication gives
\[
 AS=d(qI+T)\otimes I+\bigl((1-q)I-2T\bigr)\otimes J .
\]
Its diagonal equals $q^2+1$. For a border row $t$, multiply (1) by
$X_{t,(u,v)}$ and sum over $u,v$. Orthogonality of the rows of $R$
leaves $(1-1/d)\sum_v|G_{v,t}|=q^2$.

For a column $(u,v)$ put $x=B_{:,(u,v)}$. Its interior contribution
to the scalar product of the corresponding columns of $K$ and $X$
equals $x^T ASx/b$. The skew terms vanish. Write $x_r$ for the
length-$q$ piece at $r$. Then $\sum_r(\mathbf1^T x_r)^2=q^2+q=a$,
because those sums have magnitude $q$ at $r=v$ and one elsewhere.
The interior contribution is therefore $q(q^2+1)/d$. For the border
contribution use $GR=aI+dT$ in (1). It gives $(q^2-L_{uv})/d$,
where
\[
       L_{uv}=R_{v,u}\sum_{r\ne v}T_{rv}R_{r,u}R_{\pi(r),r}R_{\pi(r),v}.
\]
The sum has $q$ sign terms. The whole column pairing is
$q^2+(q-L_{uv})/d\ge q^2$. Thus every row and every column passes
the threshold $a^2/b=q^2$, and summing the row pairings gives
$\sum_{ij}|K_{ij}|\ge a^2+a$.

## Why the same inputs cannot complete a border row

Fix a border row $t$ of the prescribed block $C^T$. Its first $a$
entries are $c^T$, where $c$ is column $t$ of $C_0$. If $z$ supplies
the other $b$ signs, then $Bz=-Ac$ when $z$ is written as a column.
Reshape these signs as $z_{uv}$ and put $Y_{rv}=\sum_uR_{ru}z_{uv}$.
The equations just stated and the $q$ retained rows of $R$ force
\[
             Y_{rv}=-G_{r,t}\delta_{rv}+ w_r R_{\pi(r),v}
\]
for some $w_r$. Indeed, $Y_{r,:}+G_{r,t}e_r^T$ is orthogonal to
every retained row, leaving the omitted row as its only direction.
All entries of $Y$ are even integers because $d$ is even. In particular
$w_r$ is an even integer by reading any $v\ne r$.

Every column of $Y$ has squared norm $d^2$. Set
$h=d^2-\sum_r w_r^2$. The equation in column $v$ reads
\[
 h=G_{v,t}^2-2G_{v,t}w_vR_{\pi(v),v}.
\]
For $v\ne t$ the magnitude of $G_{v,t}$ is $q-1$, so the even
integers $\operatorname{sgn}(G_{v,t})w_vR_{\pi(v),v}$ have one
common value $y$. At $v=t$ put $x=w_tR_{\pi(t),t}$. Comparing the
two expressions for $h$ and using the norm of column $t$ now gives
\[
  4q x-2(q-1)y=(3q-1)(q+1),\qquad (x-2q)^2+q y^2=(q+1)^2 .
\]
The first equation entails $2y\equiv-1\pmod q$. Its least absolute
even solution has magnitude $(q+1)/2$ because $q\equiv3\pmod4$.
The second equation gives $|y|\le(q+1)/\sqrt q$, ruling out $q>4$.
For $q=3$ the only admissible $y$ is $-2$, and the first equation
then forces $x=2$, which fails the second. This rules out all the
prescribed border rows for all choices of $\pi$ and $\lambda$. The
argument concerns these specific three sign blocks. The order
$(q+1)(2q+1)$ itself can admit ordinary matrices from other inputs.
[Exact controls](../tests/test_correlated_paley_join.py)

For a gap $b-a=4$ there is a separate way to recognize which orders
admit *some* successful join. An ordinary $H(a+b)$ containing $H(a)$
as a submatrix has two other boundary blocks $B$ and $C^T$ with
$BB^T=CC^T=bI_a$. Vijayan's Theorem 3 extends each of the two
$(b-4)$-by-$b$ partial matrices to an ordinary $H(b)$. Thus an
embedding gives all the sources needed for the join. Conversely a
completed join contains its prescribed $H(a)$. In particular the
published embedding of $H(12)$ in $H(28)$ gives a successful join
at the very order ruled out for our prescribed inputs at $q=3$.
[Vijayan, Theorem 3](https://doi.org/10.1017/S1446788700016335) ·
[Christou, Mitrouli and Seberry, p. 164](https://d-nb.info/1385324384/34#page=10)
