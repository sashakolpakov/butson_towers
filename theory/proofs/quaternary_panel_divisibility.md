# When the missing panel entries are automatically fourth roots

Suppose the left panel \(T\) has \(n\) rows, \(t\) columns, fourth-root entries, and \(T^*T=nI_t\). Let \(D\) index \(k\ge1\) mutually perpendicular rows of \(T\), and \(G\) the other rows. Put \(w=n-t>0\), with \(n,t\) even. Assume we already have fourth-root right rows \(B_G\), of width \(w\), such that \([T_G\mid B_G]\) has row Gram \(nI\). This hypothesis includes the relative phases of the retained rows. The missing rows on the right need no proposals if the following two tests pass.

1. The \(k\) rows of \(T_D\) are independent modulo every odd Gaussian prime dividing \(t\).
2. Multiply each row of \(T_D\) by the conjugate of its first entry. Record the positions of its imaginary entries as a binary vector. The \(k\) resulting vectors are affinely independent over \(\mathbb F_2\). Equivalently, adjoining one leading bit equal to one gives \(k\) independent vectors.

Then there is exactly one right block \(Z\) that completes the square with \(T\) fixed. Every entry of \(Z\) is a fourth root of unity. In particular the conclusion holds for **every** assignment of phases on \(G\) giving the prescribed Gram. The tests depend only on \(T_D\). A failure leaves open whether the right block calculated from the specific \(B_G\) has the required alphabet.

## The forced entries and their denominators

Write \(A=T_G^*T_G\), \(E=nI_t-A=T_D^*T_D\). Since \(T_DT_D^*=tI_k\), \(E/t\) projects onto the range of \(T_D^*\). The columns of \(T_G^*B_G\) lie in that range, since
\[
 (T_G^*B_G)(T_G^*B_G)^*=nA-A^2=E(nI_t-E).
\]
The equation \(T_D^*Z=-T_G^*B_G\) therefore has the unique solution
\[
                 Z=-T_D T_G^*B_G/t.
\]
The identity just displayed gives \(ZZ^*=wI_k\). Multiplying the formula for \(Z\) by \(B_G^*\) gives \(ZB_G^*=-T_DET_G^*/t=-T_DT_G^*\). Thus the joined square has row Gram \(nI\), and consequently column Gram \(nI\). Each column of \(Z\) has squared norm \(k\).

A denominator of \(Z\) can occur only at a Gaussian prime dividing \(t\). At an odd prime \(\rho\) dividing \(t\), some \(k\)-row minor of \(T_D^*\) is invertible modulo \(\rho\) by the first test. Conjugation can interchange the two primes over a split rational prime, which is why the test includes both. Solving those \(k\) equations makes \(Z\) integral at \(\rho\).

For \(\lambda=1+i\), first normalize the initial column of the entire \(T\) by row phases. Apply the same phases to the corresponding rows of \(B_G\), and to the unknown rows in \(D\). Next multiply left columns by phases to make one chosen row of \(D\) all ones. This column operation leaves the right panel alone. All operations preserve the Gram conditions and the fourth-root alphabet, and the binary mask differences within \(D\) stay independent.

Fix any right column. Denote its known entries by \(b_r\) and its unknown entries by \(z_r\). The first-column equation is \(\sum_{r\in D}z_r=-\sum_{r\in G}b_r\). Subtract it from each other left-column equation and divide by \(\lambda\), obtaining
\[
  \sum_{r\in D}\frac{\overline{T_{rj}}-1}{\lambda}z_r
       =-\sum_{r\in G}\frac{\overline{T_{rj}}-1}{\lambda}b_r .
\]
Every coefficient on either side is integral. Modulo \(\lambda\), the quotient is zero for a real entry and one for an imaginary entry. Also each \(b_r\equiv1\), regardless of its value in the chosen column. The first equation reduces to \(\sum_D z_r=|G|\bmod2\). Because \(n\) is even, the all-ones vector on \(D\) satisfies it. It satisfies all the difference equations too. Indeed column \(j\ne0\) of the normalized \(T\) sums to zero by perpendicularity to the first column, so its counts of \(i\) and \(-i\) agree. Its total imaginary count on \(D\cup G\) is even.

The coefficient matrix of these equations has rank \(k\) modulo \(\lambda\) by the second test. Choosing an invertible minor gives a solution integral at \(\lambda\), whose unique residue is the all-ones vector. This argument applies to each right column separately. We have proved that every entry of \(Z\) is a Gaussian integer nonzero modulo \(\lambda\). Its norm is at least one, and the \(k\) norms in each column sum to \(k\). Thus each entry is a Gaussian unit.

## Choosing a single group at every transfer width

Now take \(n=2t+2\) and suppose the rows of \(T\) are partitioned into four internally perpendicular groups, as in the [four-bank transfer](quaternary_donor_banks_on_one_panel.md#an-exact-four-column-increase-from-completed-local-banks). Before seeing any right rows, we can choose a group and a subset \(D\) in it that passes both tests. At all sufficiently large even \(t\) we can arrange
\[
                     |D|\ge \log_4 t-O(\log\log t).
\]
This is an unconditional choice within the given left panel. To obtain a square one still needs a coherent flat join on its remaining \(n-|D|\) rows.

To see the available binary rank, dephase \(T\) at one row and one column. Its transpose consists of \(t\) perpendicular fourth-root rows at width \(2t+2\equiv2\bmod4\). The binary Gram of the \(t-1\) nonfirst imaginary masks is \(I+J\) over \(\mathbb F_2\), so the rank of the mask matrix is at least \(t-2\). Transposition preserves this rank. If the row masks in the nonempty groups have affine dimensions \(a_g\), their total span is generated by the within-group differences and at most three group representatives, since one group contains the all-zero mask. Hence \(\sum_g a_g\ge t-5\). Some group has an affinely independent set of
\[
              h\ \ge\ \max\{1,\ 1+\lceil(t-5)/4\rceil\}
\]
rows. Every subset of that set passes the second test. In particular at dyadic \(t\) we may take all \(h\) rows. The argument uses the actual mask Gram of the transposed panel and allows each original bank its own phases. [Binary Gram calculation](quaternary_sign_lifts.md#extending-the-imaginary-supports)

Let \(v\) count odd Gaussian prime factors of \(t\) up to associates, with both primes over a split factor counted. Suppose \(\ell\ge1\) rows have been selected independently modulo each of these primes. In any one of the residue fields, choose \(\ell\) coordinate pivots for their span including the first coordinate, normalized to one. Every row of the \(h\)-set lying in this span is determined by its fourth-root entries on the other \(\ell-1\) pivots. The four units stay distinct at an odd prime, and the original perpendicular, dephased rows are distinct. At most \(4^{\ell-1}\) of the \(h\) rows lie in that span. Whenever \(v4^{\ell-1}<h\), there is a further row outside all the spans. Since \(v\le2\log_2t\), greedy selection gives the logarithmic bound.

If the odd prime exponents in \(t\) are bounded by \(E\), the stronger modular span bound \(F_E(\ell)=\sum_{j=0}^E\binom{\ell+2j}{2j+1}\) gives \(|D|\gg_E(t/\max(1,v))^{1/(2E+1)}\). Its proof uses only the Gram \(tI\) of the selected orthogonal rows at those odd primes. At \(t=2p\) with \(p\equiv3\bmod4\) prime, a group of \(h\) rows from a completed local donor has modular rank at least \(h/2\), by the inert-prime bound at exponent one. Every proper subset of that full donor has affinely independent dephased masks: normalize one of its own rows to all ones and use the circuit of all nonfirst masks. In a four-bank transfer a largest group has at least \(\lceil(2t+2)/4\rceil\) rows and is proper at the widths \(t\ge6\) in this case, by the pairwise bank-height bounds. An independent subset modulo \(p\) from that group therefore gives \(|D|\ge t/4\). [Odd-prime span bounds](quaternary_projected_lattice_deletions.md#how-many-rows-can-lie-in-a-small-modular-span) · [Mask circuit](quaternary_sign_lifts.md#extending-the-imaginary-supports)

## A larger block from the determinant of two old banks

For a transfer coming from **four complete local donors at the preceding step**, the preceding logarithmic bound can always be strengthened to
\[
        |D|\ \ge\ t^{\,c/(1+\log\log\log t)}
\]
for some absolute \(c>0\) and all sufficiently large even \(t\). Many widths permit a linear number of rows. These bounds still require a coherent join on the unremoved rows to give the full square.

Put \(s=t/2\). The old bank height patterns give a pair whose old lists have \(t\) rows in total. Their unused lists therefore also have \(t\) rows in total. Let \(S\) be the square stack of these two unused lists. Its Gram is \(2tI\) minus the Gram of the corresponding old stack. The eigenvalues of the old Gram are \(2,6,\ldots,2t-2\), twice each. Reflection about \(t\) preserves this list. In particular
\[
             |\det S|^2=\bigl[2^s(t-1)!!\bigr]^2 .
\]
Its determinant has valuation \(t\) at \(\lambda\). Dephase \(S\) and subtract its first row from all other rows. Divide the resulting \((t-1)\)-square interior by \(\lambda\). Its determinant has valuation one; hence exactly one invariant factor vanishes on reduction modulo \(\lambda\). The reduced interior is the binary mask matrix, of rank \(t-2\). The augmented row masks consequently have rank \(t-1\). [Saturated-pair spectrum and determinant](quaternary_donor_banks_on_one_panel.md)

For any field, the sum of the row rank deficiencies of two disjoint lists cannot exceed that of their stack: their respective left kernels have disjoint coordinate supports. Thus keeping a basis of augmented masks in each group discards at most one row in total. One group contains an affinely independent list of size \(h\ge t/2\). At any odd Gaussian prime \(\rho\mid t\), the rank deficiency of \(S\bmod\rho\) is at most \(v_\rho(\det S)\) by the Smith form. If greedy selection in the two mask bases rejects a row, assign it to one prime at which it was dependent on the earlier retained rows. At a fixed prime these failures together use at most the rank deficiency of \(S\), again by disjoint supports in the two groups. Write
\[
 V=\sum_{\rho\mid t,\ \rho\nmid 2}v_\rho(\det S)
    =\sum_{p\mid t,\ p\ {\rm odd}} c_p\,v_p((t-1)!!),
 \qquad c_p=\begin{cases}1&p\equiv3\bmod4,\\2&p\equiv1\bmod4.\end{cases}
\]
The norm identity gives the last equality even when the two split valuations differ. At least one group provides \(\lceil(t-1-V)/2\rceil\) accepted rows. For \(t=2p\), \(p\) an odd prime, both groups are proper subsets of their full donors and already pass the mask test for \(t\ge6\). No mask row need be discarded. Thus \(|D|\ge t/2\) for inert \(p\), and \(|D|\ge t/2-1\) for split \(p\). If \(t\) has only one odd prime divisor, with any multiplicity, counting odd multiples of its powers gives \(V\le t/4+O(\log t)\). This yields \(|D|\ge 3t/8-O(\log t)\). At powers of two the bound is \(t/2\).

For an arbitrary \(t\), a low-rank modular span cannot absorb too many rows without using up valuation at higher powers of its prime. Choose any integer \(a\ge1\). If \(d'\) rows of \(S\) lie in a span of dimension at most \(r\ge1\) modulo an odd \(\rho\), then
\[
 d'\ \le\ M_a(r)+v_\rho(\det S)/a,\qquad
 M_a(r)=\sum_{j=0}^{a-1}\binom{r+4j}{4j+1}.
\]
Indeed take basis rows for that span from the rows under consideration. Lift the coefficients expressing each other row to the local ring \(\mathbb Z[i]_{(\rho)}\). Each coordinate \(z\) of a lifted combination agrees modulo \(\rho\) with the actual unit \(\zeta\) in that position. The polynomial
\[
        f_a(z)=z\sum_{j=0}^{a-1}\binom{-1/4}{j}(z^4-1)^j
\]
agrees with \(\zeta\) modulo \(\rho^a\). To see this, write \(z=\zeta(1+x)\) with \(x\in\rho\mathbb Z[i]_{(\rho)}\). The full inverse fourth-root series in \((1+x)^4-1\) equals \((1+x)^{-1}\). Truncation gives the claimed congruence. All coefficients lie in \(\mathbb Z[1/2]\), by recursive extraction of a fourth root with constant coefficient one.

Applying \(f_a\) entrywise gives a matrix that agrees with the selected rows modulo \(\rho^a\) and factors through the \(M_a(r)\) coordinatewise monomials in the basis rows of degrees \(1,5,\ldots,4a-3\). The left kernel of its coefficient matrix contains a direct summand of rank at least \(d'-M_a(r)\): the image is free over the local principal ideal domain. Extend a basis of this summand to an invertible operation on the \(d'\) rows. The resulting actual stack contains at least \(d'-M_a(r)\) rows divisible by \(\rho^a\). Its determinant valuation is unchanged. This proves the bound. Row and column phases can be fixed once for the whole stack, since they change its determinant only by a unit. [Fourth-root interpolation at an odd prime](quaternary_projected_lattice_deletions.md#how-many-rows-can-lie-in-a-small-modular-span)

Within the \(h\)-element affine basis, after \(r\) accepted rows the number that lie in some forbidden span is at most \(vM_a(r)+V/a\), where \(v\) counts the odd Gaussian primes dividing \(t\). Take \(a=\max(1,\lceil4V/h\rceil)\). One has \(a=O(1+\log\log\log t)\). In detail, \(V\le2t\sum_{p\mid t,\,p>2}1/(p-1)\). Prime divisors larger than \(y=\log t\) contribute \(O(1)\) to this sum. For the smaller ones put \(\sigma=1+1/\log y\). Then
\[
     \sum_{p\le y}1/p\ \le\ e\sum_p p^{-\sigma}
          \le e\log\zeta(\sigma)\le e\log(1+\log y),
\]
by the Euler product and the integral estimate for the zeta series. The same bound up to an absolute factor applies to \(1/(p-1)\). For \(r=\lfloor t^{1/(16a)}\rfloor\), \(M_a(r)\le a(r+4a)^{4a}\), so \(vM_a(r)=o(t)\) since \(v\le2\log_2t\). The forbidden union has size strictly less than \(h\). Greedy selection therefore reaches at least \(r\), as claimed; a row rejected at an earlier stage stays in the corresponding final span.

## How many relative phases can remain?

Join two rows of \(G\) when their inner product on the left panel is nonzero. For a coherent join these are precisely the pairs with nonzero right inner product. The left column Gram \(T_G^*T_G=nI-E\) has eigenvalues \(n\) and \(w=n-t\), so \(T_GT_G^*\) has no other nonzero eigenvalues. It splits into diagonal blocks indexed by the connected components. In a component \(C\) of \(r\) rows, write \(v,u\) for the multiplicities of \(n,w\) in its block. Its trace gives
\[
       rt=nv+(n-t)u,\qquad t(r+u)=n\operatorname{rank}(T_C).
\]
Each component thus consumes a positive multiple of \(t/\gcd(t,n)\) dimensions on the left. At \(n=2t+2\), at most two components are possible. This bound needs only the left Gram and the mutually perpendicular missing rows. For a given coherent join, at most one relative fourth-root phase remains to test even when the divisibility criterion fails.

When the two local rank tests pass and a coherent join exists, **there is only one component**. Otherwise multiply the right entries in the second component by \(\omega\in\{1,i,-1,-i\}\). Each choice preserves the known row Gram. Write the forced block as \(Z(\omega)=X+\omega Y\). The theorem gives a fourth root at every coordinate for each of the four choices. From \(|x+y|=|x-y|=|x+iy|=|x-iy|\) we get \(\overline{x}y=0\). Thus in each coordinate exactly one of \(X,Y\) is nonzero, and that entry is a fourth root.

In fact the choice between \(X\) and \(Y\) is constant across each missing row. Apply the divided difference equations at \(\lambda\) just to the component contribution \(Y\), setting the right entries on the first component equal to zero. This is a legitimate linear system: the mixed column equation holds for every \(\omega\), hence separately for the coefficient of \(\omega\). Its right side modulo \(\lambda\) depends only on the fixed left entries and on membership in the second component. It is the same on every right column. Full coefficient rank modulo \(\lambda\) makes the residue of \(Y\) constant along each row. Here the residue distinguishes zero from a unit. Assign each missing row to whichever component supplies its nonzero entries.

We would now have a full square in which a proper subset of rows could rotate its entire right restriction by \(\omega\), leaving the other rows alone. Across the two extended groups the left row inner products must vanish separately: the full row equation holds at both \(\omega=1\) and \(\omega=i\). Their left row spaces are therefore orthogonal. Since \(T^*T=nI\), the column Gram from each group is \(n\) times its row-space projector. If a group has \(s\) rows, its trace gives \(st=n\operatorname{rank}T_{\rm group}\). At \(n=2t+2\) each nonempty proper group must have \(s=t+1\), which is odd. On the other hand, subtracting the mixed column equations at \(\omega=1\) and \(i\) shows that the cross inner product of any left and any right column must vanish on the rotating group. An odd number of fourth roots cannot sum to zero. This proves the claim and also shows directly that a full, coherently joined square has connected score graph.

The implementation checks the binary rank directly. At an odd rational prime \(p\) it takes the rank over \(\mathbb F_p\) of the real and imaginary parts in the usual \(2k\)-row block matrix. Full rank \(2k\) is equivalent to full rank at each Gaussian prime over \(p\), both in the split and inert cases. It also finds \(D\) without any proposed right panel. [Exact tests and selection](../code/quaternary_four_bank_transfer.py) · [Finite replays](../tests/test_quaternary_four_bank_transfer.py)
