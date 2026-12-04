# Which cores can be completed at the prescribed order?

Suppose a real square \(A\) of order \(r=n-w>w\) is to be kept as a
submatrix of a real square \(Y\) with \(YY^{\mathsf T}=nI\).
Permute the prescribed rows and columns to the front. Writing \(Z\)
for the \(r\)-by-\(w\) upper-right block gives
\[
             nI_r-AA^{\mathsf T}=ZZ^{\mathsf T}.
\]
Thus at least \(r-w\) singular values of \(A\) must equal \(\sqrt n\),
and all singular values must be at most \(\sqrt n\). The scale is the
order of the desired completion, even when \(A\) has another order.

In the [reserved-word transfer](crt_pair_transfer.md#reserving-one-word-and-retaining-n-on-independent-rows)
the core has \(r=n-o(n)\). When \(64\nmid n\), none of its singular
values equals \(\sqrt n\). This rules out every choice of real border
at these orders for all sufficiently large \(n\).

Indeed, in the [construction of the core](crt_private_rectangles.md#keeping-n-on-independent-rows)
every directed block acts on a separate tag line in its domain and
range. Using unit vectors on these lines, its matrix is
\(\sqrt{T_iT_j}\,H_{ij}\otimes B_{ij}\). The nonzero eigenvalues
of \(AA^{\mathsf T}\) are therefore the union, with multiplicities,
of the nonzero eigenvalues of
\[
        T_iT_j |G_{ij}|\, I_{|G_{ij}|}\otimes
                   (B_{ij}B_{ij}^{\mathsf T}).
\]
Both tag lengths and the common spatial order \(|G_{ij}|\) are
multiples of four. The private Gram matrix is integral, so its
eigenvalues are algebraic integers. If one of the displayed
eigenvalues equals the integer \(n\), the rational number
\(n/(T_iT_j|G_{ij}|)\) must be an integer. This requires \(64\mid n\).

There is also a lower bound on repairs that change the core itself.
If \(A'=A+D\) could be completed at the target order, its Gram deficit
would have rank at most \(w\). The old deficit has rank \(r\).
Since \(A'A'^{\mathsf T}-AA^{\mathsf T}=DA'^{\mathsf T}+AD^{\mathsf T}\),
\[
                   \operatorname{rank}D\ge (r-w)/2 .
\]
In particular a repair must change entries in at least \(n/2-w\) core
rows and at least as many core columns. At these orders the failure
probability of any law retaining this fixed core is at least
\(1/(n-1)\) by the [two-axis pair bound](gram_pair_threshold.md).

The first, signed-twin transfer has a separate obstruction. Allow
arbitrary sign matrices \(A,Z\) and any lower border in a square with
top block rows \([A,A,Z]\) and \([A,A,-Z]\). Write \(a\) for the
order of \(A\) and \(b\) for the width of \(Z\). The inner product
of corresponding twins is \(2a-b\), so orthogonality requires
\(b=2a\) and \(n=4a\). For distinct source rows \(u,v\), both
\(2(AA^{\mathsf T})_{uv}\pm(ZZ^{\mathsf T})_{uv}\) must vanish.
Thus \(A\) itself must be Hadamard. For \(n\equiv4\bmod8\), \(a>1\)
would be odd, when two sign rows cannot be orthogonal.

One can in fact make **all exceptional pairs** orthogonal at every
sufficiently large \(4\mid n\) in the twin construction. Choose a prime
\(p\asymp\sqrt n\) congruent to \(n-1\bmod128\). The prime number
theorem in the finitely many relevant reduced classes permits this.
Then \(w=p+1\) is a Paley order and \(a=(n-w)/2\) is divisible by 64.
Use a Hadamard \(H\) of order \(w\) as the corner. Only
\(HH^{\mathsf T}=H^{\mathsf T}H=wI\) is needed. Take
\(j=\lfloor a/w\rfloor-3\), \(m=a-jw\in[3w,4w)\).
Build \(Z\) by stacking \(j\) copies of \(H\) and an \(m\)-by-\(w\)
sign matrix with orthogonal columns. Such columns exist since
\(4\mid m\) and the partial Hadamard bound gives \(m/2-o(m)>w\).
Then \(Z^{\mathsf T}Z=aI\). Take a second wing \(W\) constructed
like \(Z\) with repeated rows from \(H^{\mathsf T}\). The lower-left
blocks are \(W^{\mathsf T},-W^{\mathsf T}\), so both exceptional Grams
are \(nI_w\), including when \(H\) is nonsymmetric.
[Partial Hadamard bound](https://arxiv.org/pdf/0709.2704#page=6)

For the regular core take the sign rectangle construction at order \(a\).
In each wing the repeated rows have at most \(j\) partners among other
repeated rows through the border, and every regular row can meet the
\(m\) residual rows. Pairs with at least one residual row add \(O(m)\)
to the overall mean degree even if all comparisons fail. The mixed
products through the corner have at most one nonzero per repeated
row by the choice of orientations. This gives mean degree
\(O(j+w+m+(\log a)^2(\log\log a)^8)=O(\sqrt n)\) on either axis.
The unavoidable twin partners remain. This establishes exact
exceptional orthogonality at the cost of a weaker global estimate.

For a core that passes the singular-value test at every sufficiently
large multiple of four, see the
[rational orthogonal completion](sign_core_orthogonal_completion.md).
