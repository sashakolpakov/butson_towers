# Exact preflight obstruction for the independent QR7 x QR17 model

This concerns four binary rows on C6 x C7 x C17, each fixed by independent quadratic-residue multipliers on C7 and C17. No Q reflection is assumed: every row has six independent quotient fibres. It is not a nonexistence result for a Hadamard matrix of order2876 or for source rows with other multiplier actions.

Compressing a source row over C17 and summing the squared compressed entries over C6 x C7 gives an energy. The four rows must have total

    4*6*119 - 20*(17-1) = 2536.

A single quotient fibre has nine QR-orbit signs. Exhausting its512 sign words gives these possible fibre energies for the coarse entries used in the complete weighted catalogue (negating a coarse entry leaves the table unchanged):

| absolute coarse entry | compressed C7 energy |
| --- | --- |
| 1 | 7,1351,1735 |
| 5 | 7,1543 |
| 7 | 7,1543 |
| 9 | 231,1767 |

There are four coarse profiles modulo the catalogue's independent row translations and signs and row permutations. Three have exactly two entries of absolute value9 across their24 quotient entries. Their minimum total energy is616. Each increase from this minimum is1344,1536 or1728; the required increase1920 is larger than every single permitted increase and smaller than every sum of two nonzero increases. It is impossible.

The fourth profile has five entries of absolute value9. Its minimum total energy is1288, and the required increase1248 is smaller than the least nonzero increase1344. It is impossible as well.

Thus all four weighted profiles are excluded even with all Q fibres independent. The table was independently checked by expanding each of the512 actual seven-by-seventeen binary arrays and summing literal compressed squares. An ordinary-set sum enumeration independently agrees with the selector's bitset DP. The replay is `verify_preflight.py`; its report is `independent-preflight-check.json`. The coarse-catalogue completeness is supplied by the retained exact `quotient_profiles.py` generator and its declared equivalence, rather than by the binary energy replay itself.
