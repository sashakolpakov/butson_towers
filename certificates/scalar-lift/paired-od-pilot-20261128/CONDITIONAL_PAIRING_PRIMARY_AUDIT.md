# Conditional paired order-20/order-36 audit

28 November 2026 UTC. This is a bounded primary-source and sufficient-gate audit. It makes **no new-order or global-priority claim**.

## Closest prior pairing results

The inspected [Kline order-4792 paper](https://github.com/jeff-kline/hadamard-order-4792/blob/v0.1.0/paper/main.tex) gives a paired order-52w Cooper–Wallis substitution when two Williamson-type members coincide, including equality up to sign after relabelling/negation. Its particular order-52 coefficient array has no pairing for all four independent sign variables. The [order-15896 paper](https://github.com/jeff-kline/hadamard-order-15896/blob/v0.1.0/paper/main.tex) supplies a universal pairing of its order-12 coefficient array. Their inspected papers, supplements and bounded targeted searches supplied no paired order-20w or order-36w statement. Failure to find such a statement does not prove method priority.

If the new finite coefficient checks establish the stated conditional order-20 and order-36 pairings, they extend to the corresponding equal-member Williamson-type inputs by the same entrywise sign-substitution argument. They do not establish a universal pairing for independent inputs. The full resulting source Gram and the pairing must each be checked.

## Repeated-member inputs and family scope

An older primary statement explicitly gives Turyn’s matrices X+I, X−I, Y, Y of order (r+1)/2 for prime powers r congruent to 1 modulo 4: [Seberry–Balonin, Lemma 1, p.352, Australasian Journal of Combinatorics 69(3), 2017](https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf). The repeated members are therefore a classical property, not a new ingredient.

This supplies infinitely many paired INPUT orders if the finite coefficient templates verify. Final orders 8(10w+1) and 8(18w+1) additionally require conference matrices of orders 10w+2 and 18w+2. A Paley conference follows when the corresponding odd parameter is a prime power. No assertion that these prime-power conditions hold infinitely often has been proved here. Spence’s existence recurrence alone does not certify that two members stay equal.

`turyn_repeated.py` and `turyn_repeated_prime.py` implement the literal finite-field recipe in the 15896 paper’s Appendix A, with exact finite controls. They produce two equal members, sign entries, symmetric circulant rows, every summed periodic autocorrelation, and every pairwise amicability coefficient. The q=661 author control passes. Independently verified additional finite inputs are:

| r | w | Nonsquare d in alpha²=d | Primitive generator |
|---:|---:|---:|---|
| 1093 | 547 | 2 | 4+alpha |
| 313 | 157 | 5 | 5+alpha |
| 673 | 337 | 5 | 4+alpha |
| 937 | 469 | 5 | 4+alpha |
| 1033 | 517 | 5 | 4+alpha |
| 1069 | 535 | 2 | 3+alpha |

Each `Turyn-WT*-repeated-verified.json` retains complete literal rows and exact replay evidence. These are known source controls, not new ingredients. The script certifies its listed finite witnesses; a successful finite run does not by itself prove the whole general family.

## Positive prior-construction gates

The new paired route must be compared against actual existing inputs, not only a direct Paley test.

- A quaternary BH(m−1,4), together with a suitable conference matrix of order m+1, already gives real order 8m by Miyamoto’s older theorem. The paired transfer includes this case. Its exact prime specialization appears as Miyamoto III in [Egan et al., Table 4](https://arxiv.org/html/2610.27175v2#S4.T4): m congruent to 3 modulo 4, with m and 2m−3 prime.
- The [current Zaitsev primary page](https://www.cs.uleth.ca/~zaitsevv/quaternary.html), updated 23 November, states a 9-by-9 block construction of BH(18w,4) whenever 2w−1 is a prime power congruent to 1 modulo 4. This publicly claimed family covers every Turyn-source order-36 application, conditional on the final conference input. Thus those endpoints must not be called new solely because of our paired order-36 template. The full general 9-block recipe was not independently replayed in this audit.
- For the order-20 branch there is no analogous blanket 10w construction in the inspected primary sources. The same Zaitsev list still names BH(550,4) as publicly unknown although w=55 is Turyn (r=109). This is evidence about current public coverage, not proof that an older unlocated construction does not exist.
- Kline’s final 12w family applies if (m−1)/6 is integral AND the corresponding Williamson-type input is available; the 52w family similarly requires its equal-member input at (m−1)/26. Divisibility alone is insufficient. The generic Williamson-type multiplication recorded in Egan’s Table 3 gives order 2uv, and does not justify an unproved odd product uv.
- The complex-Golay rule gives order 8(x+y). [Du–Jiang, Corollary 1, formula 18, p.6](https://arxiv.org/pdf/2401.15381) records sufficient complex-Golay lengths 2^(a+u)3^b5^c11^d13^e, with b+c+d+e≤a+2u+1 and u≤c+e. For an odd sum, one of these known lengths is 1, 3, 5, 11 or 13. This makes the exact gate especially cheap. [Kumar’s current primary frontier](https://raw.githubusercontent.com/vatskishan03/Hadamard/main/FRONTIER.md) and NOTES section106 explicitly apply it, including exact built controls.

The “complex Yamada–Kiyasu” parameter test also needs an actual quaternary conference input. It must not be implemented as an unconditional prime-power-only gate.

## Endpoint conclusions

| Real order | Positive prior construction or remaining scope |
|---:|---|
| 11608 | Known: complex Golay 1451=11+1440, with 1440=18·80; complex lengths 11,18 and binary Golay80 are classical. Kumar section106 explicitly reports an exact built matrix. |
| 12568 | Known: complex Golay 1571=11+1560, with 1560=3·520; complex lengths 11,3 and binary Golay520 are classical. Kumar reports an exact built matrix. |
| 14968 | Known: Miyamoto III with m=1871 and 2m−3=3739 both prime. Cati–Pasechnik also explicitly record 1871(3). |
| 21688 | Known: Miyamoto III with m=2711 and 2m−3=5419 prime. Independently 2711=7+2704, using dihedral Golay7 and binary Golay2704=4·26². |
| 37528 | Known: complex Golay 4691=11+4680, with 4680=18·260 and binary Golay260=10·26. |
| 43768 | Known: Miyamoto III with m=5471 and 2m−3=10939 prime. |
| 26968 | Unassessed after the retained sufficient gates; no new/unknown label inferred. Odd part3371 exceeds the bounded Cati/Kumar table. |
| 41368 | Unassessed after those gates; odd part5171 exceeds the table. |
| 42808 | Unassessed after those gates; odd part5351 exceeds the table. |

All last-three odd parts lie within the historical 2006 Handbook Table1.53 range, but their literal entries were not obtained. The 1992 PDF prints only odd parts below3000; its advertised larger electronic table is not included. These baseline gaps remain explicit. A compact construction can still be a valid candidate/control without establishing global novelty.

`endpoint-positive-gate-parameters.json` retains exact factorizations, prime checks, complex-Golay parameters and classical dihedral/binary checks. Its negative fields mean only that the listed sufficient gate did not return a positive construction.

## A direct derivation of the classical Paley-quaternary gate

This explains the safe prime-power parameter gate without silently widening the survey’s prime-only theorem statement.

Let p be a prime power congruent to3 modulo4. The normalized Paley conference C is indexed by infinity and F_p, with C_infinity,x=1, C_x,infinity=−1 and C_x,y=chi(y−x). Let g exchange infinity and0 and send nonzero x to −1/x. Give these points signs s_infinity=−1, s_0=1 and s_x=chi(x). The signed permutation S e_x=s_x e_g(x) satisfies S²=−I. The character identity C_g(x),g(y)=s_x s_y C_x,y gives SC=CS.

Choose one representative from each g-pair and use the signed orthonormal basis (e_i, S e_i). In that basis H=I+C has block form [[A,−B],[B,A]], with A and B sign matrices of size d=(p+1)/2. Consequently M=A+iB has M M*=2dI. The matrix K=(1−i)M/2 has Gaussian-unit entries and K K*=dI. It is a literal BH(d,4).

Thus p=2m−3 a prime power supplies BH(m−1,4). An actual real conference of order m+1 then completes the already published transfer to H(8m); if m is an odd prime power, Paley supplies that conference. This is a constructive sufficient gate, not a claim that no other quaternary input is known. `paley_quaternary_control.py` independently verifies the signed-involution identity, all Gaussian-unit entries and the full Gaussian-integer Gram at p=3,7,11,19,43,59. It certifies those finite controls, while the preceding algebra states the general argument.
