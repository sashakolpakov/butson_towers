# A linear number of descendants from one extra quaternion row

Let \(N=2m\) with \(m\) odd. The entries of our complex rows are fourth roots of unity. Fix \(0<\epsilon\le1/4\). At every sufficiently large \(N\) there is a fixed frame of at least \((1/2-\epsilon)N\) rows and an additional set of at least \(c\epsilon^{18}N\) simultaneously perpendicular rows. Here \(c>0\) is absolute. The construction identifies the origin of every row. The fixed frame contains **all** descendants of its starting quaternion donor. Every additional row descends from a single quaternion row introduced after that donor was lifted.

There are independent choices for these additional rows. For any integer \(B\ge2\), at least
\[
        \left\lfloor cN\min\{\epsilon^{19},\epsilon^2/(B-1)\}\right\rfloor
\]
distinct positions can each have \(B\) alternatives. Every combination works with the same original frame. Each position belongs to a packet of \(\ell\asymp1/\epsilon\) additional rows. A choice prescribes the whole packet, so all the additional rows can be retained for every combination. Different choices give different rows even after allowing a common phase.

The bound on the fixed height already follows from earlier results. The comparison here uses the same starting donor and the same sequence of transfers with or without the introduced row. We prove the bounds uniformly for \(N^{-1/24}\le\epsilon\le1/4\) as \(N\) tends to infinity. In particular a tolerance of \((\log N)^{-A}\) allows at least \(cN/(\log N)^{19A}\) independent binary choices of position, each supplying an additional packet.

## A transfer with power-sized parameters

We will use the [marked quaternion transfer](independent_quaternion_extensions_across_scales.md#a-column-that-can-be-reused) at one width. At the other inner widths we only need the [rectangular quaternion transfer](quaternion_scalar_group_frames.md#transferring-a-rectangular-tail). We verify that both have suitable parameters on a power scale.

Let \(x\equiv4\bmod8\) be a large real width. Choose a prime \(\ell_x\equiv3\bmod8\) with \(t=\ell_x+1\asymp x^{1/16}\), and dyadic \(g\asymp x^{5/8}\), \(f\asymp x^{5/64}\). Put \(K_0=\lfloor gx^{-1/8}\rfloor\) and \(h_*=x/[t(g-K_0)]\asymp x^{5/16}\). Choose a prime \(p\equiv3\bmod4\) with \(h=p+1\le h_*\) and \(h_*-h=O(h_*^{19/32})\). The prime number theorem in the fixed progression modulo eight supplies \(\ell_x\). For \(p\), the fixed-modulus short-interval estimate applies because \(19/32>7/12\). Moreover \(h_*^{1-19/32}\asymp x^{65/512}\), which dominates \(x^{1/8}\). It follows that \(g-x/(th)\sim K_0\). [Graham and Shparlinski, §3, equation (4)](https://arxiv.org/pdf/0709.2704#page=6)

Write \(G=gh\), \(d=tG-x\), and \(u=x-\ell_xG=G-d\) for the smaller real width. Then
\[
 d\asymp x^{7/8},\qquad G\sim u\asymp x^{15/16},\qquad
 1-\ell_x u/x=(u+\ell_x d)/x=O(x^{-1/16}).
\]
We have \(u\equiv4\bmod8\). Lower \(\lfloor x/(th)\rfloor\) by an integer between \(f\) and \(2f\) to choose \(a\) so that \(f\mid b\), where \(c_0=(x-tah)/4\) and \(b=g-a-c_0\). This is possible because \(th/4-1\) is odd. We get \(c_0\asymp x^{29/64}\) odd, \(b\sim K_0\asymp x^{32/64}\), and \(b/f+c_0<g/f\).

For clarity, the errors in the [four-score construction](quaternion_scalar_group_extra_row.md#four-peak-scores) all fit inside \(d\asymp x^{56/64}\). The terms \(G/f,\ (b+c_0)h,\ c_0fh\) have respective orders \(x^{55/64},x^{52/64},x^{54/64}\). Also \(g=O(x^{40/64})\), \(tfh\sqrt{g/f}=O(x^{93/128})\), and \(tf^2h=O(x^{34/64})\). We have \(f=o(h)\), \(c_0/f\to\infty\), \(d/(fh)\to\infty\), and \(d=o(G)\). These are the size, divisibility and spare-group conditions in the balanced-column, modular adjustment, and score-matching arguments. At this stage we can lift all rows of a suitably marked input and insert one further quaternion row.

## Stop where a single new row will have many descendants

Set \(n=2N\) and first choose the *outermost* [paired transfer at tolerance \(\epsilon\)](quaternary_rows_with_shared_group_choices.md#choosing-the-widths). Use \(t_0\) equal to the least power of two at least \(16/\epsilon\), and write \(\ell=t_0-1\), \(n=\ell G_0+M\), \(d_0=G_0-M\). Its estimates give
\[
 \frac{n}{32t_0^2}\le d_0\le\frac{n}{8t_0^2},\qquad
 \frac{\ell M}{n}=(1-1/t_0)(1-\ell d_0/n)\ge1-\epsilon/8 .
\]
For the stated uniform range set the cell's left endpoint to \(n\). The proposed outer prime occurs at scale \(\asymp\sqrt n/(t_0^3\log n)\) in an interval of relative length \(\asymp t_0^{-2}\). This interval contains one of length equal to the three-quarter power of its location: \(t_0\ll n^{1/24}\) gives \(t_0^{11/4}(\log n)^{1/4}=o(n^{1/8})\). With \(g_0\asymp\sqrt n\,t_0^2\log n\) the weight-rounding error ratio \(n/(t_0^{-2}g_0^2)\) also tends to zero. Thus the cited outer estimates apply in this range.

Choose \(V=C\epsilon^{-18}\) with a sufficiently large absolute constant \(C\). Starting at real width \(M\), iterate the power-sized parameters until first reaching \(w\le V\). Take one more parameter step, from \(w\) to \(v\). For sufficiently large widths the smaller width \(u(x)\) satisfies \(x^{9/10}\le u(x)\le x^{31/32}\), so \(w>V^{9/10}\) and \(v>V^{81/100}\). The chain starts above \(V\) since \(M\gg N\epsilon\) and \(V=O(N^{3/4})\).

At \(v\) take the [pointwise marked input](independent_quaternion_extensions_across_scales.md#initial-frames-and-the-count-of-orders) of \(r\) quaternion rows, where \(4r/v\ge1/2-O(v^{-1/4})\). At \(w\) perform the marked transfer. Keep all \(\ell_w r\) native quaternion rows, where \(\ell_w\) is that step's multiplier, and insert its one extra quaternion row. Fix this choice. At every step from \(w\) back up to \(M\), use the rectangular transfer on the entire augmented input. If \(P\) is the product of these later multipliers, the complex frame at width \(M/2\) has \(2P\ell_w r\) native descendants and exactly \(2P\) descendants of the added row.

Both \(Pw/M\) and \(P\ell_w v/M\) are at least \(1-O(w^{-1/16})\). Indeed, each loss is \(O(x^{-1/16})\) and the sum over the stages from \(w\) upward is \(O(w^{-1/16})\): above a sufficiently large absolute cutoff the bound \(u(x)\le x^{31/32}\) makes the terms decrease by at least a factor two going back up. Since \(w^{-1/16}\le V^{-1/18}\), enlarging \(C\) bounds all these losses, including \(O(v^{-1/4})\), by any fixed positive multiple of \(\epsilon\).

## Keep the original native rows fixed

Give the \(2P\ell_w r\) original donor descendants distinct outer labels and retain every one of their \(\ell\) physical rows. Their height as a fraction of \(N\) is
\[
       \frac{\ell M}{n}\frac{P\ell_w v}{M}\frac{4r}{v}
          \ \ge\ \frac12-\epsilon .
\]
There are \(L=2P\) additional complex inputs. Since \(w\le V\), the inequalities above give \(L\ge c_1M/V\ge c_2\epsilon^{19}N\). Giving these inputs one label each already adds \(\ell L\ge c_3\epsilon^{18}N\) mutually perpendicular rows.

After assigning one label to every input there are at least \(d_0/2\) spare labels: at most \(M/2\) of the \(G_0/2\) available labels were used. Choose
\[
           k=\min\{L,\ \lfloor d_0/[2(B-1)]\rfloor\}
\]
of the introduced descendants. Give each \(B-1\) further private labels, disjoint across donors and from every initial label. This proves the claimed lower bound for \(k\). Keep all the other assignments fixed. Different donor rows have perpendicular tails and use disjoint label sets, so every combination gives the full height \(2\ell P(\ell_w r+1)\). For one selected donor, two options at a common physical index and different labels have inner product \(M/2\), strictly between zero and \(N\). Thus the words are distinct even up to phase. Keeping only this physical index gives the asserted individually selectable positions. [Exact label Gram](quaternary_rows_with_shared_group_choices.md#why-a-conflict-is-exactly-a-repeated-label)

The increase over the transfer of the original \(r\) rows is exactly \(2\ell P\). At the outermost stage these are ordinary descendants of an enlarged input. We can also locate the final height relative to half the width. The terminal input has \(r<v/8\), and \(w-\ell_w v=v+\ell_w d\ge v>8\), where \(d\) is the excess at \(w\). Consequently \(4(\ell_w r+1)/w<1/2\). Each subsequent transfer can only decrease that fraction. The final frame therefore lies strictly below half the width, even with every extra row retained. [Two-stage quaternion replay](../tests/test_quaternion_scalar_group_extra_row.py) · [Outer label replay](../tests/test_quaternary_group_assignments.py)

## Independent single-row gains over an inclusion-maximal frame

At every sufficiently large \(N\equiv2\bmod4\), uniformly for \(N^{-1/24}\le\epsilon\le1/4\), there is a frame of height \(h_0\ge(1/2-\epsilon)N\) whose real expansion is inclusion-maximal. Replace at most \(Ck/\epsilon\) old rows by the same number of prescribed rows. On this new fixed frame one can choose **independently** a row at each of \(k\ge c\epsilon^{19}N\) additional positions, with at least two options at each. Every choice gives height \(h_0+k\). The constants are absolute. This every-width construction finishes below half the width.

Here is the placement argument used throughout. Suppose at real width \(w\) a positive even-height quaternary frame with constant real column product can exchange at most \(\tau\) rows and gain one. Lift both frames to real width \(M\) using the [aligned ordinary transfers](moving_one_group_of_hadamard_rows.md#amplifying-a-gain-while-keeping-the-common-rows), with multiplier product \(P\). On each shorter frame, place the donors on whole spatial rectangles. Align the column products by rotating a differing donor pair if necessary. Shared donors keep exactly the same labels and orientations in the taller frame. The shorter frame remains maximal, at most \(\tau P\) old rows differ, and the gain is \(P\).

In the final transfer \(2N=\ell G_0+M\) repeat the aligned placement. In the taller input reserve \(P\) new donors as the actual gains. The remaining new donors replace the differing old ones. Keep all \(\ell\) descendants of each replacement donor to restore precisely the maximal comparator's height. These at most \(\ell\tau P\) replacement rows are fixed. Give each surplus donor \(b\) private labels, using disjoint sets for different donors. There is room if \((b-1)P\le d_0/2\), where \(d_0=G_0-M\), since even the taller input fits in \(M/2\) labels. Take one row at a fixed physical index from any label of each surplus donor. The [label Gram](quaternary_rows_with_shared_group_choices.md#why-a-conflict-is-exactly-a-repeated-label) gives zero across positions and inner product \(M/2<N\) between distinct options at one position. This gives \(k=P\) independent single rows, with every other row fixed. All \(\ell\) descendants at the chosen labels can subsequently be retained if desired.

For the every-width statement use the exterior parameters and stopping width \(V=C_0\epsilon^{-18}\) above, stopping on first reaching \(w\le V\). Then \(w>V^{9/10}\). At \(w/2\) use the [maximal two-panel frame](repairing_one_row_of_a_maximal_frame.md#releasing-several-rows-after-the-frame-has-been-fixed) with \(\beta=1/8,\eta=3/20\), so \(2\eta+\beta<13/30\). Its even height has fraction \(1/2-O(w^{-1/8})\), and replacing one row by two gives \(\tau=1\). The inner power-sized transfers above satisfy \(G-M_{\rm in}\ge2g\) for each input width \(M_{\rm in}\), as required for the rectangle placements. Now \(Pw/M\ge1-O(w^{-1/16})\), \(\ell M/(2N)\ge1-\epsilon/8\), and \(P\ge cM/V\gg\epsilon^{19}N\). Since \(P\le M/w,\ M\asymp\epsilon N,\ d_0\asymp\epsilon^2N\), we have \(P\le d_0/2\) on enlarging \(C_0\). This supplies two options at every position. The original terminal height, even with the single gain, is strictly below half, and later transfers cannot increase the height fraction.

At complex width 486 the [integer replay](../tests/test_moving_one_group_of_hadamard_rows.py) starts with a maximal frame of 18 rows, keeps nine rows, and makes nine fixed replacements. Three surplus donor positions have two private labels each. The replay verifies all eight resulting Grams at height 21 and the nonzero inner product between the two alternatives at each position.

### Near-full maximal frames in translated intervals

Let \(f(H)\to\infty\) be any positive function. In every interval of length \(H\), apart from \(o(H)\) admissible widths uniformly in its location, the same exchange can have \(h_0=(1-o(1))N\) and \(k\ge N/f(H)\). The number of options per position tends to infinity. Near-full initial height itself forces \(k=o(N)\).

More quantitatively, for each fixed \(A,E>0\), all but \(O_{A,E}(H/(\log H)^E)\) admissible widths can have
\[
 h_0\ge(1-(\log H)^{-A})N,\qquad
 k\ge N\exp(-2\sqrt{\log H}),\qquad
 b\ge\exp(\tfrac13\sqrt{\log H}).
\]
The number of old rows replaced is \(O_A(k(\log H)^{2A+2})\).

Choose a dyadic \(Q\to\infty\) with \(Q\le H^{1/20}\), fix \(a>0\), and ignore \(N<\sqrt H\) at a cost of \(O(\sqrt H)\). Use the [exterior paired construction](quaternary_rows_with_shared_group_choices.md#choosing-the-widths) at \(X=2N\), with \(t=\ell+1\asymp(\log Q)^a\) dyadic. Its dyadic \(g_0\asymp\sqrt X\,t^2\log X\) is divisible by \(Q\), so \(M=2N-\ell g_0h\equiv2N\bmod Q\). We have \(M\asymp N/t\), fractional loss \(O(1/t)\), and \(d_0\asymp N/t^2\).

Use the [residue-preserving transfers](quaternary_scalar_group_frames.md#intervals-arbitrarily-far-from-the-origin) down from \(M\) to \(w\le Q(\log Q)^D\), with \(D=16(a+4)\), losing \(O((\log Q)^{-a-4})\) of the height fraction. Their [rectangle capacity](moving_one_group_of_hadamard_rows.md#heights-and-sizes-of-the-exchange) suffices at every scale. Mark residues of admissible terminal widths below \(\sqrt Q\) and of widths in \([\sqrt Q,Q(\log Q)^D]\) failing the [near-full one-packet repair](moving_one_group_of_hadamard_rows.md) at tolerance \((\log w)^{-a-1}\). On each dyadic interval one may use its length in place of \(w\), changing the tolerance only by a bounded factor. Taking arbitrarily large fixed exception exponents and summing the dyadic intervals marks \(O_{a,J}(Q/(\log Q)^J)\) residues for each fixed \(J>0\). Each has \(O(1+H/Q)\) representatives \(2N\) in the target interval. At an unmarked width the even terminal comparator has constant product, deficit fraction \(O_a((\log Q)^{-a-1})\), and \(\tau=O_a((\log Q)^{a+1})\).

The placement argument gives
\[
 \frac{c_aN}{Q(\log Q)^{D+a}}\le k=P\le\frac{M}{\sqrt Q},
 \qquad \frac{d_0}{2P}\gg_a\frac{\sqrt Q}{(\log Q)^a}.
\]
The total cost is \(O_a(k(\log Q)^{2a+1})\), and the initial deficit fraction is \(O(1/t)+O_a((\log Q)^{-a-1})\). For the first assertion set \(a=1\) and take the largest dyadic \(Q\) with \(Q^2\le\min(f(H),H^{1/10})\). Eventually the lower bound for \(k\) exceeds \(N/Q^2\). For the logarithmic assertion use \(Q\asymp\exp(\sqrt{\log H})\), \(a=2A\) and \(J>2E\). A sufficiently large constant in \(t\asymp(\log Q)^a\) makes the height loss at most \((\log H)^{-A}\) for large \(H\). The estimates for \(k,b\) and the number of replacements follow.
