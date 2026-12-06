# Constructing a Hadamard matrix in a short interval

For each odd input $q$, a single randomized algorithm returns an exact recipe for a real Hadamard matrix of order $N=2^e q$ with $e=O(3^{\log^*q})$. Its expected preprocessing cost, as $q$ tends to infinity, is

$$
                  \exp\!\left(O\!\left(\sqrt{\log q\,\log\log q}\right)\right)
$$

bit operations. The recipe has polynomial size in the bit length of $q$, and each requested sign can then be computed in polynomial time in that bit length. Writing all $N^2$ signs adds their output cost. The algorithm is Las Vegas: its random choices affect its running time, while every returned recipe is exact.

There is also a uniform algorithm on an integer input $x$ which finds such a recipe at some order $h$ with $x<h\le x+2^{O(3^{\log^*x})}$ in the same expected time bound with $x$ in place of $q$. It needs no numerical value of the asymptotic width constant or starting threshold. The prescribed input in the first statement is the *odd part*; the power of two can still grow. [Short-interval paper, including the packet identities](../../manuscripts/hadamard_orders_in_short_intervals.tex)

## Sampling a smooth representation

Write logarithms to base two. For an $s$-bit number $n$ set $d_s=\lceil\log(2s)\rceil$, $L(s)=\lceil\sqrt{s d_s}\rceil$ and $Y_s=2^{L(s)}$. Use this threshold at the first split in each weak packet requested by the exact-length algorithm. Its smaller factor-group inputs will switch to the slower deterministic routine below. For large $s$, $Y_s$ lies between every fixed power of $\log n$ and $n$. Let $R_3(n,Y_s)$ count the ordered representations $n=u+v+w$ with positive $Y_s$-smooth summands, and let $\Psi(n,Y_s)$ count such smooth positive integers up to $n$. Drappeau and Shao's Theorem 2.4, at degree one and three summands, gives

$$
                     R_3(n,Y_s)\gg \Psi(n,Y_s)^3/n .
$$

Indeed $Y_s$ exceeds the polylogarithmic lower threshold of the theorem. Their saddle point $\alpha$ tends to one by (3.3), and their error $1/u_y$ tends to zero by (2.8). Propositions 8.2 and 8.4 bound both main-term factors away from zero. These estimates are uniform for this choice of $Y_s$. [Drappeau and Shao, Theorem 2.4 and §§3, 8](https://arxiv.org/pdf/1602.07885)

Put $y=Y_s$ and $r=\lfloor\log n/\log y\rfloor$. Each product of $r$ distinct primes up to $y$ is at most $n$. For large $n$, the prime number theorem gives $\pi(y)\gg y/\log y>r$. Thus

$$
\begin{aligned}
 \log\Psi(n,y)&\ge \log\binom{\pi(y)}r\ge r\log(\pi(y)/r)\\
 &\ge \log n-\log y-O\!\left((\log n/\log y)\log\log n\right)
 =\log n-O(L(s)).
\end{aligned}
$$

Use two independent uniform $s$-bit strings for $u,v$ and put $w=n-u-v$. Reject nonpositive summands. Trial division up to $\min(n,Y_s)$ checks all three factorizations in $2^{O(L(s))}$ bit operations. Consecutive divisors suffice when each is removed completely. The chance of success is $R_3(n,Y_s)/2^{2s}\ge 2^{-O(L(s))}$. Thus both the number of trials and the cost per trial fit within the expected search time $2^{O(L(s))}$.

## Width and termination

Use the two packet operations of the short-interval paper. At a common width the product has length $2ab$. The insertion of a packet of length $a$ around one of length $b$ gives length $2a+b$ at twice the product of their widths. Width padding by direct sums and length doubling at unchanged width are also available. The weak routine allows length $2^f n$ with $0\le f\le E(n)=\max(0,\lfloor(\log n)/16\rfloor-2)$.

The inner deterministic routine enumerates pairs with the smaller factor bound $2^{d_s^2}$ at each recursive split. It too lies in the range of the three-summand theorem for all large $s$. At either threshold, group each summand's prime factors until a group product reaches $2^{64}$. Merge a shorter final group into its predecessor if there is one. Treat $1$ as one group. Group products have at most $B(s)=130+d_s^2$ bits for the inner routine and $B_1(s)=130+L(s)$ bits for the outer one. If a summand $u$ has $g\ge2$ groups of values $v_i$, all $v_i\ge2^{64}$ and

$$
               g-1+\sum_{i=1}^gE(v_i)
                    \le\lfloor(\log u)/16\rfloor-g-1 .
$$

With one group the excess is at most $E(u)=O(B(s)+B_1(s))=o(s)$. All three summand packets can therefore reach the common excess $E(n)-1$ by length doubling for all large $s$. Double the first once more and insert the other two packets as the two successive exterior lengths. This gives length $2^{E(n)}n$ and costs at most three times the common child log-width plus two. [Group and insertion calculation](friable_packet_orders.md#three-recursive-widths-with-a-proportional-length-allowance)

The algorithm makes all base decisions from its input. When the applicable child bound is at least $s$ or $E(n)=0$, use an elementary exact packet. This packet is obtained by halving, with length doubling for an even input and insertion around length one for an odd input $2a+1>1$. Otherwise systematically enumerate the finite box of pairs, interleaving each pair with one independent random trial in the outer routine. Before accepting a triple, check from the group bounds above that the three excesses fit. If enumeration finishes without a usable triple, return the elementary exact packet. Recursive calls have strictly fewer bits. At all sufficiently large inputs every smooth triple passes the bounds and a representation exists at both thresholds, so the fallback affects only finitely many inputs. This supplies an unconditional termination rule and an absolute bound on all exceptional base widths.

Write $W(t),U(t),F(t)$ for upper bounds on the worst inner weak, outer weak and exact log-widths on inputs of at most $t$ bits. The same two low-bit steps as in the short-interval proof remove the excess. First, given an odd $h$, match $1,2,4,\ldots,R$ bits by a product $P$ of factors $1+2^jQ$ with $Q$ of at most $j$ bits, where $R$ is the largest power of two at most one quarter of the bit length of $h$. Each factor uses one outer weak packet and a length-one centre. An outer weak packet for $(h-P)/2^R$ then yields length $2^f h$ with $f\le\lceil\log t\rceil$. Second, match the last $1+\lceil\log t\rceil$ bits of the original odd input by its least positive residue $b$. Construct $b$ exactly and use the first step for the odd part of the difference. The power of two in that difference absorbs the remaining excess. If the target equals $b$, it already has at most $1+\lceil\log t\rceil$ bits. Use the elementary packet in the bounded range where this does not decrease the bit bound. The small cases for the first step are also elementary. This proves, for all large $t$,

$$
                W(t)\le3W(B(t))+2,\qquad
                U(t)\le3W(B_1(t))+2,\qquad F(t)\le2U(t)+F(B(t))+4 .
$$

Finite base widths can be included in these upper bounds. In a particular recipe it is enough to pad to the largest child width actually found. [The two exact-length steps](../../manuscripts/hadamard_orders_in_short_intervals.tex)

To bound the recursion depth choose $c$ with $B(t)\le c(\log(2t))^2$ and fix $A>9c+1$. If $t_i\le Az^2$ and $z$ is sufficiently large, $t_{i+1}=B(t_i)\le A(\log z)^2$. Iterate with $z=t,\log t,\ldots$ and absorb bounded terminal inputs into the base. The depth $D$ is at most $\log^*t+O(1)$. Backward induction gives $W(t_i)=O(3^{D-i})$. The enlarged split occurs once per outer weak request: since $B_1(t_i)\le t_i$ above a fixed threshold, $U(t_i)\le3W(t_i)+2=O(3^{D-i})$. Summing the exact recurrence down the same levels gives $F(t)=O(3^D)$. Cyclic spreading of the resulting exact packet gives the required real matrix.

## Cost, representation and entry access

An outer weak call on at most $t$ bits uses $O(t)$ recursive factor groups. Its initial search costs $2^{O(L(t))}$ in expectation, uniformly over all such inputs. The deterministic inner routine on $s$ bits costs at most $2^{O(s)}$ in full. Indeed its trial divisions and systematic search take at most $2^{O(s)}$ operations, and its $O(s)$ children have at most $B(s)=o(s)$ bits. Induction proves the bound after accounting for the finite base cases. All the work following an outer search therefore costs $O(t)2^{O(B_1(t))}=2^{O(L(t))}$ at worst. In an exact call the first low-bit step uses $O(1+\log t)$ outer weak calls on at most $t$ bits, and the second needs one recursive exact call on $O(\log t)$ bits. Even with systematic search only, an exact call on $s$ bits costs $2^{O(s)}$ by the same argument. These estimates give the asserted expected time. Independent restarts for twice an upper bound on the mean cost give failure probability at most $2^{-j}$ after $j$ attempts. No probabilistic validity test is needed.

There is a direct way to bound the size of the saved proof. A tree built from the two packet operations that ends at length $n$ and log-width $w$ has at most $w(1+\log n)$ leaves. For a product of lengths $a,b$, the new log-width is at least the larger input log-width, and $1+\log(2ab)=(1+\log a)+(1+\log b)$. For an insertion the new log-width is at least the sum of the two input log-widths and $2a+b$ exceeds both input lengths. These inequalities prove the leaf bound by induction. A binary tree has fewer than twice as many nodes as leaves. Record each common-width padding on its input edge as a number of direct-sum copies. The lengths, widths and shifts then require polynomially many bits in total. A verifier checks the operation and dimensions at each node using integer arithmetic.

Block coordinates and colours use bit strings. A parity of designated bits gives the colour. To index either colour class, delete one designated bit and recover it from the requested parity. These conventions specify all the permutations needed to identify ordered colour classes.

To compute a sign, the cyclic coordinates first determine the tap. For a tap of the unspread packet, query a row and a column colour for the unique occupied column of that colour and its sign. The transpose query takes a column and a row colour. For a product tap, the exponent determines the two input taps and an intermediate colour. A query to each input in sequence gives the answer. For an insertion the tap and outer block determine the active interval and whether its input must be reversed and transposed. On the exterior, one extra length-one factor separates the two intervals. It can be taken as a direct sum of two-by-two Walsh matrices, with the same balanced colouring as the exterior input. Identity tensor factors and width padding only route indices. Finally the Walsh spreading step takes the sign found in the requested column's colour and multiplies it by one Walsh entry. This visits each node of the derivation tree at most a constant number of times in total per node: a product queries each child once, while an insertion follows just the active input. All intermediate lengths, index ranges and widths have $O(t)$ bits for a $t$-bit target, by the stated length allowances and width bounds. This gives the claimed polynomial time per sign.

For the interval algorithm try $j=1,2,\ldots$. Write $h_j=2^j(\lfloor x/2^j\rfloor+1)=2^{v_j}q_j$ with $q_j$ odd. Run the exact routine on $q_j$. If its log-width is at most $v_j$, Walsh doubling yields a matrix of order $h_j$. Here $q_j\le x+1$. The uniform width estimate ensures success by $j=O(3^{\log^*x})$ for all large $x$, regardless of the random choices, and $h_j-x\le2^j$. The number of calls and their uniform expected cost give the interval time bound stated above. For a real left endpoint given by its integer part, taking that integer part leaves the first possible larger integer unchanged.

## Running the construction

From the repository root, supply an odd part to `--theorem` or a lower endpoint to `--interval`. A saved recipe records the actual packet operations and final doublings. A fresh process can check its dimensions and read matrix entries without repeating the search.

```sh
python -m theory.code.doubling_block_packets --theorem 621 --save-plan order.json
python -m theory.code.doubling_block_packets --interval 140 --save-plan interval.json
python -m theory.code.doubling_block_packets --replay-plan interval.json --entry 143 143
```

The interval example returns order $144$, four above the requested endpoint, with entry $-1$ in its last row and last column. The CLI uses zero-based indices. [Planner](../code/doubling_block_packets.py) · [Recipe format and replay checks](../code/theorem_packet_recipe.py)

## Finding and replaying a finite witness

The bounded search lets the caller set a factor bound and a trial budget. Run these commands from the repository root to generate the three factorizations and then read the same two matrix entries in a fresh process.

```sh
python -m theory.code.doubling_block_packets 4722366482869997535489 \
  --sample-witnesses triples.json --factor-bound 65536 --trials 30000 --seed 13 \
  --entry 0 0 --entry 1 0
python -m theory.code.doubling_block_packets 4722366482869997535489 \
  --witnesses triples.json --entry 0 0 --entry 1 0
```

Here the odd part is supplied in advance. The search finds a decomposition of the intermediate target $281474976710677$. Both runs return the exponent $93$ and the entries $+1$ and $-1$. The matrix is specified by its packet operations. A dense Gram check at this order would require expanding the matrix. The bounded search can exhaust its budget before it finds a usable decomposition. [Planner](../code/doubling_block_packets.py) · [Indexed entries](../code/complementary_matrix_entries.py)
