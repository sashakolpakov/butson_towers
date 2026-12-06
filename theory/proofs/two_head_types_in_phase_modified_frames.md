# Two head types after phasing the second tail panel

Let $N=a+2h=2\bmod4$ and $a=h+k$, with $0<k<h$. Use the [mixed conference frame](forced_reciprocal_heads_in_mixed_frames.md). For each row label of the real Hadamard matrix $H$, choose a bit and multiply the second tail half of every native row with that label by $i$ to that power. Write $b_r$ for the bit at native axis $r$. For each duplicated label there are two axes $r,s$ with $b_r=b_s$. Their native tail rows have the form $(H_j,i^{b_r}H_j)$ and $(H_j,-i^{b_r}H_j)$. This preserves the native row Gram.

Write $L$ for the indicator of the second tail half. If a candidate row has imaginary support $w$, put $\delta=w\cdot L$ in $\mathbb F_2$. Since $h$ is even, its type $\delta$ is independent of its row phase. Its total support is odd by orthogonality to a native row. The native imaginary masks are $e_r+b_rL$. For distinct $r,s$, the [three-row parity identity](imaginary_entries_in_quaternary_sources.md#the-imaginary-supports-of-three-rows) gives $w_r+w_s=(b_r+b_s)\delta$, since the native unit vectors are supported on the head and $L\cdot L=0$. After a row phase the candidate head is thus $(i^{\delta b_r}x_r)_r$ with signs $x_r$. Its sign word is defined up to simultaneous negation.

## A test on the chosen phases

For a duplicated pair $r,s$ put $\beta=b_r=b_s$ and define
\[
 t_{rs}=\#\{u:b_u\ne\beta,\ C_{ur}\ne C_{us}\}.
\]
Every type-zero candidate has $x_s=x_r$. Every type-one candidate satisfies $x_r x_s=(-1)^{1+t_{rs}}$.

Indeed, write the candidate's tail as $(y,z)$ and subtract its orthogonality equations against the two native rows. The $y$ term drops out, leaving $2(-i)^\beta\langle z,H_j\rangle$ from the tail, where $H_j$ is real. For type zero take imaginary parts. Only the diagonal head entries contribute to this component. Both the real and imaginary parts of $\langle z,H_j\rangle$ are even because $z$ has an even number of imaginary entries and $h$ is even. Therefore $x_r-x_s=0\bmod4$, proving equality. For type one take imaginary parts if $\beta=0$, real parts if $\beta=1$. The diagonal terms contribute $\pm(x_r-x_s)$. The other head contribution is
\[
      \sum_{u:b_u\ne\beta}x_u(C_{ur}-C_{us})
                           =2t_{rs}\pmod4.
\]
In both cases the tail contributes $\pm2\Im\langle z,H_j\rangle=2\bmod4$ because $\delta=1$. This proves the sign rule.

The head columns at $r,s$ have zero inner product on the outside rows of a full square, because their native head Gram is $aI$. At each outside row the phases there agree. All type-zero rows contribute $+1$, and all type-one rows contribute the same sign just found. Consequently every $t_{rs}$ must be even, and **there must be exactly $h$ rows of each type**. A collection of type-zero candidates alone cannot complete the frame.

The test is linear in the bits. Outside $r,s$, exactly $(a-2)/2$ axes have different signs in the two conference columns, by orthogonality. This number is even. Thus the parity of $t_{rs}$ equals
\[
          \sum_{u\ne r,s:\ C_{ur}\ne C_{us}} b_u \pmod2 .
\]
This gives at most $k$ equations in $h$ label bits.

In the [positive anchored family](anchored_rows_in_mixed_conference_frames.md#reversing-a-prescribed-number-of-signs), at least $h-R$ labels can be switched independently of all the specified extra rows, where $R\le sh(1/V+2/U)=o(v)$ and $v=h-k$. Setting the other bits to zero leaves at least $2^{v-R}$ assignments that preserve every constructed extra row and pass these equations. Under any nonconstant such mask, a rectangle on two native rows of different bits and one column in each tail half has cross ratio $\pm i$. No row and column phases or permutations of this marked tail can make its entries real. The canonical real-panel exclusion does not by itself decide completion for the modified panel. In the width-3498 example, 480 switchable labels and 42 equations give at least $2^{438}$ such assignments. The replay solves the equations, builds a nonconstant switched donor and checks its orthogonality to every sampled extra row. [Width-3498 replay](../tests/test_anchored_mixed_conference_rows.py)

## What the two types must supply

Order the outside rows by type, and call their $h$-by-$h$ matrices of upper head signs $X_0,X_1$. A doubled lower column copies the corresponding upper column in $X_0$ and negates it in $X_1$. The latter column also carries the phase $i^{b_l}$ on both axes. Take the Gram of upper axis $j$ against the upper and lower axes of any doubled label $l$. For type zero the two contributions are equal. For type one they are opposite, with the same phase $i^{b_l-b_j}$. Adding and subtracting the two column-Gram equations gives
\[
           (X_0^\mathsf T X_0)_{jl}
           =(X_1^\mathsf T X_1)_{jl}=h\,\mathbf1_{j=l}.
\]
Two undoubled upper axes with different bits also give zero inner product in each type by separating real and imaginary parts. When both are undoubled and the bits agree, only the sum of their two Grams follows. These equations do not identify either sign array with $H^\mathsf T$.

There is an exact constraint on the missing directions. Choose real head gauges for the $h$ type-zero rows. Let $Y$ be the $h$-square matrix of imaginary parts of their first tail halves and write $X=X_0[:,D]$ for the $k$ doubled upper columns in lower-label order. Adding the imaginary orthogonality equations against the two native rows at each doubled label gives $YK^\mathsf T=X$. In the transposed calculation add the two corresponding native head columns. The contributions from the type-one rows cancel, the fixed native head contributes $-2iK$ to the imaginary Gram with the first tail half, and the type-zero rows contribute $2i X^\mathsf TY$. Hence
\[
              YK^\mathsf T=X,\qquad Y^\mathsf T X=K^\mathsf T .
\]
Both $K^\mathsf T$ and $X$ have $k$ mutually orthogonal sign columns of length $h$. Thus $Y$ carries one span isometrically onto the other. A row or column of $Y$ has either weight one or at least $h/v-1$, where weight counts nonzero entries. Indeed its projection on the corresponding sign span has squared norm $k/h$, since all $k$ inner products are signs. The complement projector has diagonal $v/h$, so every off-diagonal entry has magnitude at most $v/h$ too. For a word of weight $w$ this gives $w\le k/h+vw^2/h$. Factoring the quadratic gives the claim. These equations allow large imaginary supports, so they do not recover the single-coordinate conclusion of the real model.

At width fourteen the two nonconstant masks $0101$ and $1010$ in donor row order of the [Paley control](../tests/test_mixed_conference_completion.py) each give a full square. For each mask, precisely four eligible projective rows of each type exist. These eight lines are mutually perpendicular. All twelve other nonconstant masks fail the test, and the two constant masks complete. The calculation recovers the head from each possible tail, without imposing the sign rule, then independently verifies the integer Gram. This establishes the result for that one conference and real Hadamard alignment. Completion at the large mixed-phase anchors remains unresolved. [Exact replay](../tests/test_phase_modified_conference_frames.py)
