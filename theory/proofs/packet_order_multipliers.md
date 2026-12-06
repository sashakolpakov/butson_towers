# Multiplying an exact packet length by a completed order or a Williamson order

Write \(\tau(b)\) for the least nonnegative \(e\) such that a real
Hadamard matrix of order \(2^e b\) exists, for \(b\) odd; thus
\(\tau(1)=0\). Write \(f(a)\) for the least log-width of a dyadic
two-colour packet of exact length \(a\). The packet construction gives
\(f(a)\le C3^{\log^* a}\), with a harmless constant for small inputs.
The following two choices of the matrix used to spread the packet
give exact orders.
[Packet construction](friable_packet_orders.md#three-recursive-widths-with-a-proportional-length-allowance)

1. For all positive odd \(a,b\),
   \[
                   \tau(ab)\le \max\{f(a),1+\tau(b)\}.
   \tag{1}
   \]
2. A packet of length \(a\) and dyadic width \(k\ge8\) gives a full
   \(OD(ka;ka/4,ka/4,ka/4,ka/4)\). In particular,
   \[
                   \tau(au^4)\le\max\{3,f(a)\}
                   \qquad(a,u\text{ positive odd}).
   \tag{2}
   \]
   The same bound holds with \(u^4\) replaced by the order of any
   available Williamson-type quadruple satisfying the row identities
   below.

## Spreading with an arbitrary ordinary Hadamard matrix

Let \(V(z)=\sum_{j=0}^{a-1}V_j z^j\) be a packet of width \(k\).
Its two-colour property says that each \(V_j\) selects one signed
entry of each column colour in every row, with the analogous condition
on columns. Its Laurent Gram is \(V^*V=VV^*=2aI\). Pad a dyadic
width by taking direct sums of copies if necessary.

Suppose \(T\) is any ordinary Hadamard matrix of order \(kb/2\).
Replace \(V_j\) by \(V_j\otimes I_b\), and give each new index the
colour of its old index. The row-selection property and Laurent Gram
identity persist. Group the indices by colour, and let \(D\) be
block diagonal on the two colour classes with both blocks equal to
\(T\). In fact the two blocks can be chosen independently. Each row of
\((V_j\otimes I_b)D\) contains one entire signed row from each block,
on disjoint columns. Thus every coefficient entry is a sign, and
\[
          [(V\otimes I_b)D]^*[(V\otimes I_b)D]=kabI .
\]
Evaluate \(z\) at the cyclic shift on \(a\) positions. Each scalar
entry now sees each of the \(a\) tap positions exactly once, giving an
ordinary \(kab\)-square sign matrix with Gram \(kabI\).
For (1), choose \(k=2^{\max(f(a),1+\tau(b))}\). The tail of order
\(kb/2\) exists by Sylvester doubling. This construction works already
at \(k=2\) or \(4\) when the required tail exists. For \(b>1\) odd
neither \(b\) nor \(2b\) is an admissible real Hadamard order.

## Four variables in the same width

For \(8\mid k\) dyadic, take the quaternion design
\[
 O=\begin{pmatrix}
 x_1&x_2&x_3&x_4\\
 -x_2&x_1&-x_4&x_3\\
 -x_3&x_4&x_1&-x_2\\
 -x_4&-x_3&x_2&x_1
 \end{pmatrix}.
\]
It has both Grams \((\sum_i x_i^2)I_4\). Put \(D_0=H_{k/8}\otimes O\),
where \(H_{k/8}\) is Sylvester, and spread \(V\) by \(D_0\) in both
colour blocks. Each tap entry is a single signed variable. The cyclic
evaluation \(L(x)\) then has order \(ka\) and satisfies
\[
                  L(x)L(x)^{\mathsf T}
                  =(ka/4)(x_1^2+x_2^2+x_3^2+x_4^2)I .
\]
In particular each variable occurs \(ka/4\) times per row and per
column. At widths two and four one may first pad the packet to width
eight; the formula makes no width-four assertion for this design.

Write \(L(x)=\sum_i E_i x_i\). Its coefficient matrices have disjoint
supports covering the square. They satisfy \(E_iE_i^{\mathsf T}=(ka/4)I\)
and \(E_iE_j^{\mathsf T}=-E_jE_i^{\mathsf T}\) for \(i\ne j\).
If \(W_1,\ldots,W_4\) are \(b\)-square signs with
\[
 W_iW_j^{\mathsf T}=W_jW_i^{\mathsf T},\qquad
 \sum_i W_iW_i^{\mathsf T}=4bI,
\]
then \(\sum_i E_i\otimes W_i\) is a sign matrix and its row Gram is
\(kabI\). The cross terms cancel by these two transpose identities.
Since the matrix is square, the column Gram follows. Commuting
symmetric Williamson matrices satisfy the identities. This is the
classical substitution of Williamson-type matrices into a full
orthogonal design. [Substitution and sources](fourth_power_orders.md#the-input-to-the-design)

## Which factors can be removed?

Muzychuk and Xiang supply a reversible Hadamard difference set on
\(C_2^2\times G\), \(|G|=u^4\), for each odd \(u\). Its four sign
fibres in the abelian group \(G\) give commuting symmetric Williamson
matrices. Substitution proves (2). For
\[
           a=\prod_{p\mid m}p^{\,v_p(m)\bmod4}
\]
this bounds \(\tau(m)\) by \(O(3^{\log^*a})\), uniformly in the
fourth-power factor. The order-36 reversible difference set also
makes \(9u^4\) available. Thus one can use \(v_3(m)\bmod2\) in the
definition of \(a\), leaving the other exponents reduced modulo four.
[Muzychuk and Xiang, Theorems 3.3 and 3.5](https://arxiv.org/pdf/math/0501026#page=4) ·
[The order-36 input and its four fibres](fourth_power_orders.md#a-second-family-at-the-same-power-of-two)

This gives a bound in terms of the largest prime left in the core.
Suppose every prime \(p>y\) dividing \(m\) has exponent divisible by
four, for \(y\ge3\). The residual exponents are at most three, so
\(a\le\prod_{p\le y}p^3\le y^{3y}\). Thus
\(\tau(m)\le C'3^{\log^*y}\) with an absolute constant, uniformly in
the size of \(m\). Indeed \(y^{3y}\le2^{2^y}\) for large \(y\), which
adds at most two iterated logarithms. In particular the same exponent
suffices for all odd integers whose prime factors belong to a given
finite set, however often those primes occur.

A single \(q^2\), for any prime power \(q\equiv1\bmod4\), also gives
a Williamson substitution. These donors have four symmetric difference
sets of type H. Turyn's reversible-difference-set product has a stronger
input: a full reversible Hadamard difference set on the product with a
Klein group, with the indicated three-small/one-large fibre sizes.
For any multiplicative family of donors actually satisfying Turyn's
hypotheses, the entire multiplicative product can be substituted at the
same packet width.
[Xia, Xia and Seberry](https://documents.uow.edu.au/~jennie/WEBPDF/2005_07.pdf) ·
[Leung and Momihara, Theorems 1.4 and 4.1](https://arxiv.org/pdf/1809.05253) ·
[Turyn's hypotheses](https://arxiv.org/pdf/math/0501026#page=4)

There is an arithmetic distinction already at a single prime square.
Let \(p\ge5\) be prime and \(|G|=p^2\); such a group is abelian.
A reversible Hadamard difference set on \(C_2^2\times G\) would give
a real sign function whose autocorrelation is zero off the identity.
Its Fourier coefficients are real by reversibility and have absolute
value \(2p\). Thus all are rational. In particular the sign function
is invariant under the action of every unit power in \(G\): apply the
corresponding cyclotomic Galois automorphism to its Fourier coefficients
and invert the transform. One can choose the powering integer odd by
the Chinese remainder theorem, so it fixes the Klein coordinate.
Every orbit of nonidentity elements in \(G\) has size \(p-1\) or
\(p(p-1)\). The negative-set size of each fibre must therefore be zero
or one modulo \(p-1\). On the other hand the four principal fibre
sign sums are the inverse Klein Walsh transform of four values
\(\pm2p\). They are odd since \(|G|=p^2\), so each is \(\pm p\).
The fibre sizes \((p^2\pm p)/2\) are \((p\pm1)/2\bmod(p-1)\),
neither zero nor one. This excludes that reversible Menon input at
\(p^2\). The ordinary Williamson-square construction above only needs
the four row identities.

There is an unconditional way to use several independently known
square donors. Write \(m=a\prod_{i=1}^j b_i\), where each \(H(4b_i)\)
is available. For instance, \(b_i\) may consist of several prime
squares \(p_i^2\), \(p_i\equiv1\bmod4\), plus one combined factor
\(u^4\) or \(9u^4\). For \(j\ge1\) the two-, four- and twelve-input
products of completed matrices and (1) give
\[
          \tau(m)\le
          \max\{f(a),\,3+\lceil 7(j-1)/11\rceil\}.
\tag{3}
\]
Indeed with \(c=\lceil7(j-1)/11\rceil\) the completed products
fit \(1+\lfloor11c/7\rfloor\ge j\) inputs at exponent \(2+c\).
One may pad the input list with copies of \(H(4)\). Use that
output as the tail in (1). For example, one may strip a square
from every \(p\equiv1\bmod4\) whose original exponent was two or
three modulo four, along with the single combined fourth-power
factor. The cost in (3) depends on the number of separately supplied
square donors. The remaining packet length satisfies the uniform bound
\(f(a)=O(3^{\log^* a})\).
[Classical completed products and their exact budget](fixed_dyadic_coverage.md#how-many-inputs-fit-at-valuation-v)

The literal checks use different packet and tail widths, change the
signs on the donor axes independently, and evaluate every coefficient
at the cyclic shift. They also verify the symbolic coefficient
identities and a Williamson substitution with nonsymmetric input
blocks. [Tests](../tests/test_packet_order_multipliers.py)
