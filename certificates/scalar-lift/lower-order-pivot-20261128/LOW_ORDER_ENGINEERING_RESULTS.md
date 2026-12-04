# Low-order engineering results, 28 November 2026 UTC

No new Hadamard matrix was obtained. These are completed controls, bounded
source searches and exact finite-pool exclusions. The existing three source
workers were not changed or stopped. All new implementation and evidence
below remain in `/tmp`; production installation is for the parent agent.

## 1. Direct symmetry-based identity-Williamson backend

Source: `/tmp/lower-order-pivot-stage/experiments/scalar_lift/williamson_identity_quotient.cpp`.
It includes an unchanged frozen copy of `williamson_axis_native.cpp` for
independent literal geometry/source verification. It applies only to the
identity-action family `p=m²-m+1`, `N=m-1` odd and at most 31, with the allowed
row targets permutations of `(1+m,1-m,1-m,1-m)`.

At p463/m22/mu38, the normalized special row is 23 and the other rows are -21.
The signed AXIS nets are `(-1,0,0,0)`, not `(1,-1,-1,-1)`; the latter are
nets of the four sign-function rows on the multiplier orbits. Normalize a
negative special-axis orbit to the first position. Writing the remaining
axis labels as two binary planes x,y gives three exact parity conditions:
`sum x=sum y=sum xy=0`. The residual S3 colour action is GL2(F2), so unique
RREF bases directly generate rank0, rank1 and rank2 isotropic subspaces.

The raw `4^21=4398046511104` axis box becomes a first-axis-zero box of
`4^20=1099511627776`, and then **22906841771 direct parity/S3 words**:
22906317483 rank2, 524287 rank1 and one rank0. This is not a count of full
Hadamard equivalence classes. Residue canonicalization and the negative
first-sign gate occur afterward. Fixed x makes the forced-sign formula
affine in y, so each Gray step updates its 21-output sign mask with one XOR.
The exact row gate is four integer popcounts. Survivors receive full integer
correlations and the separate literal source guard. Discovery does not stop
enumeration. Atomic status/cursors support resume.

Complete generator controls against raw canonicalized boxes passed at
N=1,3,5,7,9 (counts 1,2,11,107,1451). Complete real-source controls passed:
W3/m2 gives one witness; W13/m4/mu5 gives one witness
`axes=[0,1,1]`, `signs=[-1,-1,+1]`; W31/m6 gives none in this selected chart.
Rank1 must be retained: the W13 source legitimately has two identical
Williamson components. One-word-then-resume W13 produces the same complete
stream and witness as uninterrupted enumeration.

The 20-second W463 engineering run checked **567607296 direct words**,
9028020 exact-row survivors and 342075 residue-canonical survivors, checking
382766 integer shift equations. It found no source and stopped at cursor
567607296 of 22906841771. This was bounded, not an exhausted chart. A fresh
primary-source check then established 9260 already known via published T463,
so no long new-order allocation was made for this chart.

Separate retained-axis timing controls exhaust all 2^30 identity-T223 signs
in 0.08242 native seconds and all 2^31 identity-T491 signs in 0.17285 seconds,
with no modulo-eight roots in those two fixed patterns. Longer branch
timeouts would not improve these completed patterns. These are not source
chart exclusions.

## 2. Paired-H1436 route to the genuine lower target H5752

The primary paired-block theorem would combine a paired real H1436 with a
Paley conference matrix of order 720 to give H5752. Paired means every 2x2
block under chosen row and column pairings has entry product -1; arbitrary
real Hadamard matrices need not have that structure.

The PNG was independently decoded and its full integer Gram verified through
all 1030330 distinct row distances 718. The separately reconstructed printed
Table A2 matrix matches it up to sign normalization. The supplied F1196
positive control passes the pairing test, and the literature agent's transfer
rebuild reproduces published H4792. No paired H1436 was found.

For prescribed partial column pairings, perfect row pairing is equivalent
to equal multiplicities of antipodal row-product signatures. The natural
consecutive pairing fails. All 4231 tested structured partial core pairings
also fail (seven order-two group translations, plus six GS block pairs times
two signs times 352 translations); the best permits 366 of 718 row pairs.

An exact GS profile reduction subsequently enumerated all 3840 automorphisms
of `C2²×C8×C11` and retained all 176 involutions, including all mixing of the
2-primary factors. It covered **130842624 same-involution, same-GS-block-pair
templates** through necessary profile pruning in 2.23 seconds. Only 2112
identity cases survived, all already excluded by the literal partial-pairing
tests. A separate odd-C11 factorization excludes different row/column GS
block matchings in the affine-involution family, even with independent row
and column involutions. The four core generators are nonperiodic under C11
translations. All 576 diagonal rectangle controls (12 positive) and 192 mixed
rectangle factorization controls agreed with the literal matrix.

Remaining scope includes matching GS blocks with differing row/column
involutions, non-affine maps, mixed core/border pairings, other C11 actions
and other H1436 representatives. This is not global unpairedness or a
nonexistence proof for H5752.

Detailed proofs and hashes are in `paired/PAIRING_DIAGNOSTICS.md`,
`paired/PAIRING_EXTENDED_DIAGNOSTICS.md` and the two diagnostic summaries.

## 3. Expanded C/D exact MITM search for H2876

Source: `/tmp/lower-order-pivot-20261128/q6_mitm_cd.cpp`.
This adapted the root backend to 88-byte A/B records and 100-byte C/D records
with six additional odd-PAF coordinates. Records are explicitly read without
C++ struct padding. C and D are joined only in exact opposite-odd buckets,
then filtered by exact pair-average PSD inequalities. Hash collisions retain
all chains; all 20 integer coordinates are checked before emission. Spectral
matches remain candidates until independent full PAF, corner and Gram checks.
The stored odd convention is **NQR-minus-QR**; both pools use it, so opposite
cancellation is unaffected by the earlier reversed descriptive label.

All six tiny full brute-force controls passed: planted 8 matches; one-bit
hashing still retains all 8; a coordinate perturbation gives 0; odd mismatch
gives 0; completed suffixes do not claim a full-pool proof; and a tiny budget
remains an unfinished prefix. Source snapshots are not matrix claims.

The real profile0 search exhausted **615882816 A×B pairs** in 7.79551 search
seconds after 0.25648 seconds of preparation. The raw C×D box has 5027705664
pairs, but exact odd buckets reduce it to 7071840. Exact PSD filtering retains
882456 table entries, 375168 with nonzero odd cancellation. The hash table has
2097152 heads; conservative allocation estimate 79892992 bytes is below the
512MiB budget. **No exact20-coordinate matches or candidate cores were found.**

`first_cursor=0`, `next_cursor=total_A_B_pairs` and
`finite_pool_search_complete=true` certify this finite pool search only;
`whole_chart_complete=false` remains explicit. Pool hashes matched their
pre-run manifests. Independent literal checks replay 127 expanded C/D records
at every 714 cyclic shifts, agreeing on all 20 average coordinates and all six
stored odd coordinates. No binary pool was mutated.

## Archive-ready packet

`/tmp/low-order-engineering-bundle/` contains the sources, input tables,
positive/negative controls, test scripts, literal matrices, finite pools and
results under `identity/`, `paired/` and `mitm/`. `manifest.json` binds every
retained file; `/tmp/low-order-engineering-files.txt` is the complete list.
Original scripts remain unchanged, alongside path-only portable derivatives.
The standalone C++ backends can be rebuilt without project imports. Python
literal replays need NumPy; paired fixed-pair and group-profile helpers are
otherwise self-contained. Portable MITM controls and literal-pool replay,
plus portable paired positive/full-Gram and 176-involution/mixed controls,
were actually rerun successfully. The packet's README gives commands.
