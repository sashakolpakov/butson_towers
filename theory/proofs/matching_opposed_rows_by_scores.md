# Aligning a perpendicular pair by its conference scores

Fix a symmetric conference matrix \(C\) of order \(a\), a real Hadamard matrix \(H\) of order \(h\), \(0<k=a-h<h\), and \(N=a+2h\equiv2\pmod4\). Choose a marker column \(c\) of \(H\) and normalize its entries to one by signing the donor rows. Choose any sign vector \(w\) of length \(a\); write \(C'=\operatorname{diag}(w)C\operatorname{diag}(w)\). We may permute the conference axes and choose and order \(k\) distinct rows of \(H\) to form \(K\). The resulting native matrix is
\[
        [\,C'_{\pi,\pi}+iI_a\mid B\,],\qquad
        B=\begin{pmatrix}H&H\\K&-K\end{pmatrix}.
\]
At \(c\) its positive and negative heads are \(1\) and \((1_h,-1_k)\). We want both heads with specified physical tails \((Y_+,Z_+)\), \((Y_-,Z_-)\) in \(\mu_4^{2h}\). The tails can have further imaginary coordinates. In particular, no part of the test requires aligning a head with a conference column.

First test the two rows against each other. The necessary and sufficient equation, independent of all the choices of labels, is
\[
       \langle Y_+,Y_-\rangle+\langle Z_+,Z_-\rangle=-(h-k).
\]
The row inner product is linear in its first argument. If this fails, no native assignment can give the prescribed pair.

## Which assignments realize the pair?

For now choose the set \(U\) of \(h\) original conference axes to use on the upper panel, keeping their order free. Let \(\sigma\) be \(+1\) on \(U\) and \(-1\) on its complement. Associate to each original axis \(i\) its two required Gaussian integer scores
\[
       D_i=\bigl(-(C'1)_i+i_{\mathbb C},\; -(C'\sigma)_i+i_{\mathbb C}\sigma_i\bigr),
       \qquad i_{\mathbb C}=\sqrt{-1}.
\]
Independently, for every donor row \(H_j\) calculate its two upper and its two lower scores
\[
 E_j=\bigl(H_j(Y_++Z_+)^{\mathsf T},\ H_j(Y_-+Z_-)^{\mathsf T}\bigr),
 \quad
 F_j=\bigl(H_j(Y_+-Z_+)^{\mathsf T},\ H_j(Y_--Z_-)^{\mathsf T}\bigr).
\]
For a list indexed by a set of rows, multiplicity counts the number of occurrences of the *ordered pair* of Gaussian integers. A realization exists exactly when

* the multiset of the \(D_i\) for \(i\in U\) equals the multiset of all \(E_j\);
* the multiplicity of each score among the remaining \(D_i\) is at most its multiplicity among the \(F_j\).

To prove the test, the native product with a row of real head \(e\) has head contribution \((C'e)_i-i_{\mathbb C}e_i\). Its physical tail contributes the sum or difference score according to which panel uses axis \(i\). Therefore every upper axis must be used once with a matching \(E_j\). Each lower axis must use a distinct donor label with matching \(F_j\). These assignments can be made independently: the mixed frame always uses *all* \(h\) donor labels upstairs and may reuse any of them downstairs once. Match each score class separately to construct the two actual rows simultaneously.

Keep the lower conference axes in original order. Write \(u_s\) for the multiplicity of joint upper score \(s\), \(l_s\) for the required lower multiplicity and \(f_s\) for the available lower multiplicity. The number of labelled assignments on \(U\) is
\[
            \prod_s u_s!\prod_s (f_s)_{l_s},
            \qquad (n)_l=n(n-1)\cdots(n-l+1).
\]
This counts native alignments, which can give equivalent or even identical matrices.

The upper set can be sought rather than supplied. The first entry of \(D_i\) does not depend on \(U\). For each value \(t\), group all original axes with that first entry, and choose exactly as many from this group as there are first entries of \(E_j\) equal to \(t\). The complement must also fit the lower first scores. If these initial tests pass, try the resulting upper sets and apply the joint test. For \(n_t\) candidate axes and \(j_t\) required upper labels per value, this takes at most \(\prod_t\binom{n_t}{j_t}\) upper sets. A fixed upper set needs just the dense matrix–vector products, counting and matching. There is no enumeration of permutations within a score class.

## What an accepted pair certifies

Let \(s_c\) be the minimum-norm row with head \(e_c^++e_c^-\) perpendicular to the native rows. If the test finds perpendicular rows \(u_+,u_-\), the projection identity gives \(\langle s_c,u_+\rangle=\langle s_c,u_-\rangle=N\) and \(\|s_c\|^2=2N\). Hence \(\|s_c-u_+-u_-\|^2=0\). Their entrywise sum equals the forced reciprocal sum. Thus the match already satisfies its divisibility and norm requirements at \(c\), and produces two actual additional rows. Other heads still have their own equations. [Reciprocal sum proof](paired_rows_in_mixed_conference_frames.md#one-row-determines-its-partner)

At width 14 we scrambled the axes of a known completing conference donor. The procedure found a switched and reordered native frame and a perpendicular opposed pair with the literal tails supplied. An independent calculation tested all upper and lower assignments by multiplying the physical matrices. It agreed on every upper set and on the number of labelled matches on each one. [Constructor](../code/mixed_conference_score_alignment.py) · [Exact replay](../tests/test_mixed_conference_score_alignment.py)
