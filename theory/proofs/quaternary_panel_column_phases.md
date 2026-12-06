# Generating two right banks by column phases

At a balanced four-bank transfer, the unknown right panel has width \(w=t+2\). Two of its banks together contain exactly \(w\) rows. Suppose we have candidate row lists \(U,V\) for these banks, of respective positive heights \(a,b\), with \(a+b=w\). They may come from different fourth-root Hadamard donors of order \(w\). A common change of column phases preserves each whole donor. We can test **all \(4^w\) relative column phase vectors** in polynomial time, including whether the remaining two right banks complete the square. The row correspondences and their gauges are prescribed.

Let \(A\) be the fixed left panel of width \(t\), with \(N=t+w\) rows and \(A^*A=NI_t\). Split its retained rows into \(A_1,A_2\), mutually perpendicular within each list, and let \(A_D\) contain the \(t\) remaining rows. Assume \(A_D\) is invertible. The saturated-pair argument gives this split for an exact four-bank transfer. The goal is to replace \(U\) by \(U\operatorname{diag}(x)\) with \(x_j\in\{1,i,-1,-i\}\), keeping \(V\) fixed. The retained rows are perpendicular precisely when
\[
                U\operatorname{diag}(x)V^*=X,\qquad X=-A_1A_2^* .
\]
Within-bank orthogonality is automatic. Only a relative column phase is needed because a common change on the entire right panel preserves the Gram. [Balanced transfer](gluing_quaternary_panels.md#leaving-two-of-the-four-groups-blank)

## Why the phase choices separate

Put \(P=U^*U/w\) and \(Q=V^*V/w\). These are orthogonal projections with constant diagonals \(a/w\) and \(b/w\). For any diagonal matrix \(D\), the homogeneous equation \(UDV^*=0\) is equivalent to \(PDQ=0\). In that case \(DQ=(I-P)DQ\), while
\[
      \|DQ\|_F^2=(b/w)\sum_j|D_{jj}|^2
                  =\|(I-P)D\|_F^2.
\]
The second equality uses \(a+b=w\). The two orthogonal terms \((I-P)DQ\) and \((I-P)D(I-Q)\) sum to \((I-P)D\), so the latter term vanishes. The homogeneous equation is therefore equivalent to
\[
                         DQ=(I-P)D .
\]
Its \((j,k)\) entry relates just \(D_{jj}\) and \(D_{kk}\). Whenever both \(P_{jk}\) and \(Q_{jk}\) are nonzero, either entry determines the other. If \(a+b>w\), the same norm comparison makes any homogeneous solution zero, so a relative phase vector, when it exists, is unique.

For the algorithm, regard \(u_jv_j^*\) as a vector in the Frobenius inner product, where \(u_j,v_j\) are the two donor columns. Their Gram and the target scores are
\[
 K_{jk}=(u_j^*u_k)(v_k^*v_j),\qquad r_j=u_j^*Xv_j .
\]
Join distinct indices \(j,k\) when \(K_{jk}\ne0\). The normal equations \(Kx=r\) split over the connected components of this graph. The homogeneous normal equations have exactly the same kernel as \(U\operatorname{diag}(x)V^*=0\). On each component that kernel has dimension at most one, by the preceding entrywise relation and connectedness.

Solve the normal equations over \(\mathbb Q(i)\) on each component. A unique solution either belongs to the fourth-root alphabet or fails. When one coordinate is free, try its four possible values and test the forced coordinates in that component. There are at most four passing assignments per component. Choices in different components are independent. All solutions of the normal equations have the same image in the original equation, so one multiplication verifies consistency with \(X\) itself. This last check matters when \(X\) has a nonzero least-squares residual.

There are at most \(\gcd(w,a)\) components with one free coordinate. To see this, take a nonzero homogeneous \(D\) supported on such a component \(C\). Its diagonal entries are nonzero everywhere on \(C\), by connectedness. Taking adjoints of the intertwining equation shows \(D^*D\) commutes with \(Q\). Its positive-support projector, the coordinate projector onto \(C\), thus also commutes with \(Q\). The trace of \(Q\) on those coordinates is an integer rank, equal to \(b|C|/w\). Each free component must therefore contain at least \(w/\gcd(w,b)\) columns. In particular the unequal transfer heights \(a=t/2,\ b=t/2+2\) give at most two free components regardless of width.

## Completing the two missing banks

Write \(F=A_D^*\). Once the retained rows have the required Gram, their unique complex completion with the left panel fixed has missing column
\[
          z_j=-F^{-1}\bigl(A_1^*u_j x_j + A_2^*v_j\bigr)
\]
at right index \(j\). It depends only on \(x_j\). Thus for each physical column we can check its four possible phases once and record which ones make every entry of \(z_j\) a fourth root. Discard incompatible local choices within each connected component. The product of the remaining list sizes is the number of relative phase vectors giving a full square. Choosing one entry in each list constructs the square, including the two missing right banks.

There is a useful test even when the product is zero. For each coherent choice on a component, count its nonflat forced columns. The sum of the component minima is the **least possible number of defective columns over all coherent phase vectors**. At \(N\ge6\), \(N\equiv2\bmod4\), if this minimum is at most three, keep the left columns and all flat right columns and use three-column completion. This can change the retained right entries in the few columns being repaired. [Terminal completion](quaternary_prefix_completion.md#how-to-add-a-pair)

If the transfer must feed another step, one may instead supply completed local donors of width \(w\) and matched row indices in **all four** groups. Fix one retained donor as the common column gauge. In every coordinate also require the computed restriction to each omitted group to be a fourth-root multiple of its proposed donor column. This extra test is column by column, so the choices still separate. A passing assignment determines a column gauge for each nonempty group. Applying it to the group's entire donor gives a certified input for the next step. This decides the full set of relative column gauges on the four supplied donors, up to \(4^{3w}\) profiles, in polynomial time. Neither this conclusion nor the version with two missing row lists supplies suitable donor prototypes in every order.

The largest linear system has \(w\) unknowns. Forming its Gram and the target takes \(O(w^3)\) arithmetic operations in the balanced transfer, and Gaussian elimination over all components also takes \(O(w^3)\) field operations. Inverting \(F\), building the missing-column coefficients, and testing the phases stay within this bound. The matrices entering the exact solves have Gaussian integer entries of polynomial size in \(w\); their minors have polynomial bit length. The arithmetic therefore has polynomial bit complexity as well.

At orders ten and fourteen the regression changes the columns of one proposed bank. Rephasing the supplied rows cannot then glue either pair. The column solver reconstructs the unique relative phases and recovers both displayed squares. A four-donor replay independently changes every bank's columns and passes the resulting full donors from the first transfer into the second one. An order-six test compares the counts with direct enumeration and exhibits a genuine two-column terminal repair. [Exact constructors](../code/quaternary_panel_column_phases.py) · [Regression tests](../tests/test_quaternary_panel_column_phases.py)
