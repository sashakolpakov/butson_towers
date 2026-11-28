# Independent audit of the finite paired-OD census

The exact finite negatives in the portable packet pass this audit. No mathematical or implementation error was found in the universal 2x2 condition, matching recursion, cyclic T-source gate, or retained positive controls. This does not classify all orthogonal designs, other source families, other GS/CW layouts, or pairings valid only for particular matrix substitutions.

## Why the universal block condition is exact

Write four entries of a 2x2 block as signed independent variables `s_i x_{v_i}`, with each `x_j` taking values in `{−1,+1}`. A numerical 2x2 sign matrix is Hadamard exactly when its four-entry product is −1. Requiring this for every assignment of the four variables is therefore equivalent to (i) product of the four fixed signs is −1, and (ii) every variable occurs an even number of times. The fourth label parity follows from the other three because there are four entries. The native nibble encoding preserves the three independent label parities and the sign parity exactly.

The audit independently checked all 4,096 signed label patterns and all 16 scalar substitutions per pattern.

## Why the backtracking and pruning are complete

Selecting the first unused row and branching over each remaining partner enumerates every perfect matching of rows exactly once. For a partial row matching, a column's accumulated signature records the four parity constraints for each chosen row pair. Two columns can be paired precisely when their signatures differ by the target having sign bit 1 and label bits 0 in every nibble. Since the target is nonzero after the first pair, this is a fixed-point-free involution on signature classes. A column matching exists exactly when every class and its target-complement class have equal cardinality; pairing corresponding members constructs one. Failure at a partial row matching cannot be repaired by appending more constraints. Thus the balance check is an exact necessary prune, and at a full row matching it is also sufficient.

Row and column order within a pair do not affect these constraints. Row/column sign changes also preserve each block product, since they change two entries. The implementation's `unsigned __int128` holds at most 104 signature bits for its order-52 limit; the row mask holds at most 52 bits.

A separately implemented oracle explicitly enumerated all row matchings and all column matchings, with direct four-label checks and no signature pruning. It agreed with a fresh compile of the native backend on 22 random, deliberately positive, and variable-merged examples of orders 2, 4, 6, and 8.

## T-source census

Each 3-bit digit encodes one of the eight signed unit vectors in four dimensions, so the raw loops enumerate all words without a quotient. At lag zero the summed PAF is the word length automatically. For real periodic sequences the PAF at lag `s` equals the PAF at `t−s`, so testing lags 1 through `floor(t/2)` is complete. This audit instead checked every nonzero lag of every raw word by a separate vectorized implementation and recovered:

| Length | Raw signed-unit words | Valid cyclic T sources |
| --- | ---: | ---: |
| 5 | 32,768 | 3,840 |
| 7 | 2,097,152 | 37,632 |

The retained status records report all these sources completely searched and no universal pairings. The native array constants match the displayed Sage/CW template convention. The declared scope is essential: this is not a search over all ODs of orders 20 or 28.

## Literal positive controls and reproducibility

The audit recomputed all four coefficient self-Grams and six coefficient cross-Grams for the literal OD12 and primary OD52 arrays. It then verified full scalar Hadamard Grams and every paired 2x2 block for all 16 independent substitutions in OD12 and all eight substitutions with `x1=x2` in primary OD52 (36 and 676 blocks per substitution respectively). Thus the universal negative census is accompanied by both a universal positive control and a conditional positive control.

The audited native source and retained T5/T7 statuses are byte-identical to those in `/tmp/universal-paired-OD-packet`. Cryptographic hashes, measured audit runtime (2.20 seconds), and every tiny-oracle outcome are in `audit.json`. The replay source is `/tmp/audit_universal_paired_OD.py`.

One practical limitation remains: absence of an independent-variable pairing does not rule out pairings after variable identifications, other relations among substituted Williamson-type matrices, or entirely different OD layouts. The packet states this correctly. Its conditional retained-template positives should be reported separately from the complete universal T5/T7 negatives.
