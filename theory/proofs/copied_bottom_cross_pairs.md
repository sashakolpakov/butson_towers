# Concentrating the fixed cross errors on a matching

At every sufficiently large \(4\mid n\), the [two-panel diffusion](distributed_two_panel_diffusion.md) admits a different choice of its \(d\) bottom rows. The \(a\) upper rows are mutually perpendicular, as are the \(d\) bottom rows. Between these banks exactly \(d\) pairs fail. They form a matching, and every failed inner product is \(-d\), where \(n=2a+d\) and \(d\asymp n^{0.98}\). These fixed pairs contribute \(d/[n(n-1)]=o(1/n)\) to the mixed row-or-column failure probability. Each fixed failure rules out a Hadamard endpoint for this placement.

The rest of the square still moves. For every fixed \(\varepsilon>0\) the \(a\) middle rows can retain their assigned native orthogonalities throughout a continuous bounded diffusion. At absorption each middle row is at distance at least \(n^{1-\varepsilon}\) from every signed native word in each panel. Every physical column contains moving entries. On each axis, a uniform pair of distinct labels has probability \(O_\varepsilon(n^{-c_\varepsilon})\) of ever having nonzero inner product, for some \(c_\varepsilon>0\).

There is a distinction between counting these failed pairs and extracting an orthogonal frame. For any two internally orthogonal banks of these sizes, join two rows from different banks when their dot is nonzero. By the bipartite matching theorem, the maximum size of a jointly orthogonal subset is \(a+d-\nu\), where \(\nu\) is the largest matching size in this graph. For the copied rows \(\nu=d\), so the largest subset has size \(a\). Reducing \(\nu\) below \(d/2\) at every large order would already produce more than \(n/2\) mutually orthogonal complete sign rows.

## Choosing which rows to copy

Use the native rows \(N=[A,-B]\) from the distributed construction, with \(AA^{\mathsf T}=aI\), \(BB^{\mathsf T}=bI\), and \(b=a+d\). Its row groups have size \(s\gg d\) and consist of cubes of \(T\) labels each, with \(T\to\infty\), \(T\le n^{1/1000}\). On the retained suffix rows, every such cube is a complete Walsh fibre under the chosen pairing.

Choose \(r\in[n^{1/30},n^{1/30}+T)\) with \(r\equiv d\bmod T\). For large \(n\) it is divisible by four. Inside one good row group take \(d-r\) labels as a union \(I_0\) of whole cubes. Select another \(r\) labels \(I_1\) from the leftover row set, which has size at least \(Td\). In the high-dyadic case the good group uses ordinary Walsh fibres. In either case there is at least one good group because the leftover set has size \(o(n)\). With \(I=I_0\cup I_1\), put
\[
                    F=[A_{I,:},B_{I,:}].
\]
Then \(FF^{\mathsf T}=nI_d\). If \(S_I\) embeds the coordinates indexed by \(I\) into the full native index set, \(NF^{\mathsf T}=-dS_I\). This accounts for every pair between these two banks.

For the \(I_0\) copies, a uniform pair of their physical columns has zero inner product except with probability \(O(n^{-c})\). For two head columns apply the [uniform Walsh support calculation](distributed_two_panel_diffusion.md#using-row-and-column-cubes-throughout-the-head) to the common row template. Both test columns are uniform. Except on events of exponentially small probability in the code depth \(k\), each of their Walsh supports is a translate of a space of dimension at most \(r_{\rm code}/16+1\), where \(T=2^{r_{\rm code}}\). Condition on the two exceptional-site sets, their nonfree labels and the second Walsh frequency. The first frequency has point masses at most \(T^{-1}+(p-2)^{-k/9}\). The chance that the two translated supports meet is therefore exponentially small in \(k\). Disjoint supports give zero on every selected cube at once. Two suffix columns give zero on every cube when their first Walsh labels differ. For a head and a suffix column, the frequency of the latter is uniform, independently of the former. The same support bound applies. In the high-dyadic case these three tests reduce to equality of two uniform Walsh labels, of probability \(1/T\). Conditioning on distinct physical positions changes the upper bounds by at most a bounded factor.

## Absorbing the remainder in the middle bank

An arbitrary \(r\)-row remainder in \(F\) can have nonzero contributions on many column pairs. To accommodate it, replace the middle rows indexed by \(I_1\). Outside the leftover head columns, the leftover suffix columns and the \(d\) skew columns, the old middle rows at these positions equal \([A_{I_1,:},B_{I_1,:}]\) throughout the path. On these columns the new bottom copies at \(I_1\) reproduce exactly the old middle contribution. Pairs incident with one of the excluded column positions have probability \(O((u+d)/n)\), where \(u/n=O_\varepsilon(n^{-c_\varepsilon})\) in the distributed construction.

To fill the \(r\) vacated slots, take \(\gg r\) mutually orthogonal sign words of length \(r\) using the [two-order partial frame](partial_row_join.md). Cycle through these words as the columns of an \(r\)-by-\(n\) array \(Z\). Its column-pair failure probability is \(O(1/r)\), as only equal palette labels can contribute. Multiply its columns by independent uniform signs. This preserves the locations of the zero column products. For any replacement row and any signed native panel word, their inner product on that panel is now a sum of independent uniform signs. A Hoeffding bound and a union bound over the \(O(ra)\) choices show that some fixed gauge bounds all these panel scores in absolute value by \(C\sqrt{n\log n}\), with an absolute \(C\).

For each replacement row the total assigned native score is even, with absolute value at most \(2C\sqrt{n\log n}\). Flip signs at half that many positions contributing the majority sign to set its score to zero. The number of columns touched anywhere is \(O(r\sqrt{n\log n})=o(n)\), with a fixed power saving in the proportion. Each panel distance is still at least half its width minus \(O(\sqrt{n\log n})\), uniformly over all native references. Use a **single** Brownian motion from zero stopped at \(\pm1\) as the multiplier on this entire repaired array. Its assigned scores vanish throughout the path. At every time its column Gram is a scalar multiple of the repaired column Gram.

For row pairs the cost of the changed middle slots and of all bottom slots is \(O((r+d)/n)\). The other rows retain their original paths. For column pairs on the unexcluded positions, sum the old upper and middle contributions, the \(I_0\) contributions, and the repaired auxiliary contribution. The old upper and middle contribution vanishes off the exceptional pairs in the [original count](distributed_two_panel_diffusion.md#pair-bounds-along-the-whole-path); equivalently one may subtract the old bottom contribution, whose nonzero locations also have a power-saving bound. Each new exceptional set above has probability \(O_\varepsilon(n^{-c_\varepsilon})\) for a possibly smaller constant. The argument bounds ever failing along the entire path. Removing \(r\) old middle slots leaves moving entries in every original column, since each ordinary column had \(2s\) such slots and every skew column had \(a\), while \(r=o(s)\). The finite drivers absorb almost surely.

## How many exact copied heads can be kept?

Here the argument allows arbitrary choices of the bottom suffix signs. Complete \(B\) to a Hadamard matrix \([B;D]\) of order \(b\), with \(D\) its \(d\) omitted rows. Suppose \(g\le d\) mutually orthogonal sign rows below \(N\) are each perpendicular to every native and have distinct signed native heads. Switch their signs and relabel so that their heads are \(A_{J,:}\). Denote their \(g\)-by-\(b\) suffix by \(C\), and let \(P_J\) select the indices \(J\). The cross equations and the bottom row Gram give
\[
       CB^{\mathsf T}=aP_J,\qquad CC^{\mathsf T}=bI_g,\qquad
       W=CD^{\mathsf T},\qquad WW^{\mathsf T}=ndI_g .
\]
Thus \(W^{\mathsf T}W/(nd)\) is a projection. At suffix position \(j\),
\[
                  W D_{:,j}=b C_{:,j}-a B_{J,j}.
\]
If the two sign vectors \(C_{:,j}\) and \(B_{J,j}\) differ in \(h_j\) places, the squared norm is \(g d^2+(n^2-d^2)h_j\). The projection bound puts it at most \(nd^2\). Each clean row differs from its own suffix pivot in exactly \(d/2\) places, by its assigned orthogonality. Consequently the integer \(\max_j h_j\) lies in
\[
       \left[\frac{gd}{2b},\
          \frac{d^2}{2b}+\frac{(d-g)d^2}{4ab}\right].
\]
For \(g=d\), every column must have \(h_j=d^2/(2b)\). In particular \(2b\mid d^2\) is necessary even with unrestricted suffixes. For any split of \(n=4p\), \(p\) an odd prime, into proper Hadamard orders exceeding four we have \(\gcd(a/4,b/4)=1\); the divisibility would require \(b/4\mid 2\). It fails for the large near-half widths. More generally, if a mutually orthogonal bottom with all \(d\) heads copied has at most \(h<d\) failed upper–bottom pairs, there are at least \(d-h\) entirely clean bottom rows, and the displayed interval for \(g=d-h\) must contain an integer.
