# Independent audit: additional Spence/T631 families

Audit date: 28 November 2026 UTC. Work is confined to this scratch directory. No production source or manuscript has been edited by this audit.

**Result: the five proposed fixed-parameter families are valid for every integer r >= 0.** They are

| q | endpoint order |
| --- | --- |
| 25 | 32812 * 25^r |
| 73 | 93388 * 73^r |
| 157 | 199396 * 157^r |
| 181 | 229684 * 181^r |
| 193 | 244828 * 193^r |

These are ordinary real Hadamard existence families. They do not require the paired OD20 construction or a prime-power condition at each final conference order. The recurrence is classical Spence; the project's verified T631 input supplies the output multiplier. This audit establishes validity and separation from the nine currently listed sequences, not worldwide priority.

## All-parameter proof

For a commuting symmetric sign quadruple D,E,F,G, put

    M = (D-E)^2 + (F-G)^2,
    P = (D+E)^2 + (F+G)^2.

Let Q be the symmetric quadratic-character core on GF(q), with q == 1 mod 4. Its exact identities are

    Q^2 = qI-J, QJ = JQ = 0, J^2 = qJ.

For each input pair A,B, write U=(A-B)/2 and T=(A+B)/2. Define the next pair by

    A' = U tensor J + T tensor (Q+I),
    B' = U tensor J + T tensor (Q-I).

Then A'-B'=2T tensor I and A'+B'=2U tensor J+2T tensor Q. Squaring and summing both pairs, using commutation and the displayed core identities, gives

    M' = P tensor I,
    P' = qP tensor I + (qM-P) tensor J.

All five literal starters have M0=4I and P0=4qI. Therefore induction gives Mr=4q^r I and Pr=4q^(r+1) I. Their four-component squared norm is (Mr+Pr)/2=4w_r I, with w_r=(q+1)q^r/2.

For every sign pair entry, exactly one of its half sum and half difference is nonzero and that value is a sign. Q+I and Q-I are sign matrices, while J is a sign matrix. Consequently the recurrence preserves the sign alphabet. Symmetry and commutation are preserved by the mutually commuting symmetric tensor factors. This proves every stage, independently of finite replay.

The retained complete T631 coefficient design has exact norm 631 and disjoint signed coefficient supports. Substitution of the four commuting symmetric source components cancels the mixed terms and gives norm 631*(4w_r)=2524w_r. The endpoint dimension is also 2524w_r, its entries are signs, and the coefficient supports and source signs prove flatness. Hence it is a real Hadamard matrix of order 1262(q+1)q^r. No dense final endpoint is needed.

## Uniform source theorem

There is a stronger existence statement than five isolated parameter choices:

    H(1262(q+1)q^r), for every prime power q == 1 mod 4 and integer r >= 0.

Seberry--Balonin, "Two infinite families of symmetric Hadamard matrices," Australasian Journal of Combinatorics 69(3) (2017), 349--357, Theorem 2 and Lemma 1 on printed p.352, explicitly supply symmetric circulant Williamson matrices X+I, X-I, Y, Y at width (q+1)/2. Their norm implies X^2+Y^2=qI. Reordering as Y,Y,X+I,X-I gives M0=4I and P0=4qI. The proof above then applies unchanged. See https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf#page=4 . Attribute the underlying source construction to Turyn and the recurrence to Spence.

The printed Paley statement in that article contains an apparent q+1 typo; the actual core identity used here is Q^2=qI-J, proved independently in every finite replay and standard for the quadratic-character core.

The uniform theorem subsumes the eight previously listed Spence sequences and these five choices. It should be presented as a unifying theorem, not counted as an additional disjoint fifteenth sequence. The prototype implementation supports the five stated fields; the all-q existence assertion uses the cited general theorem and the algebraic induction, not a computational sweep of all fields.

## Independent finite verification

Replay command:

    cd /Users/sasha/butson_towers
    .venv/bin/python -B /tmp/family-paired-proof/audit_extended_families.py

Machine-readable output: `extended-families-independent-audit.json` beside this note. It records input SHA256 hashes and all comparison outcomes. It passed in 1.60 CPU seconds.

The audit independently built dense circulants from the certificate's literal starter sign rows, checked all their pairwise commutations and complete strong M/P Grams, and independently reconstructed every Paley-core entry and checked its entire Gram. For prime q it enumerated nonzero square residues. For q=25 it implemented multiplication in GF(5)[u]/(u^2-2) and computed the twelfth power of each element; this independently checks the staged implementation's character-by-norm shortcut.

It independently broadcast the first recurrence from the literal starters and checked it against the staged entry recipe. It then checked every shift in the full source group by exact ternary bitset intersections, without the staged verifier's NTT or floating-point arithmetic. Tested cases:

| q,r | source width | shifts checked |
| --- | --- | --- |
| 25,1 | 325 | 325 |
| 73,1 | 2701 | 2701 |
| 157,1 | 12403 | 12403 |
| 181,1 | 16471 | 16471 |
| 193,1 | 18721 | 18721 |
| 25,2 | 8125 | 8125 |

All 58,746 source-group shifts satisfy the stronger separate M/P identities. This checks all source Gram entries by group development. The second GF25 stage additionally checks extension-field digit/block ordering. No large dense endpoint was allocated.

## Separation from existing sequences

The existing nine base/multiplier pairs are (7572,5), (17668,13), (22716,17), (32812,3), (78244,61), (128724,101), (153964,121), (174156,137), (15131380,109).

Each multiplier is a power of one prime. If two sequences have different growth primes, their intersections contain at most one pair of stages, by prime valuations, so neither sequence is an infinite reparametrization of the other. The only common growth prime is new multiplier25 versus old multiplier5. Their base quotient is 32812/7572=13/3, whose nonzero valuations outside5 prove that there is no intersection. Thus all five proposed sequences add infinite parameter ranges beyond the old nine. Occasional order overlaps, such as 229684=17668*13, do not contradict this.

No representative-equivalence claim follows: a new family can meet an old family at an order and use another source representative. Existing finite anchors need not equal the matrix generated by these new starter choices.

## Scope limits

This is exact executable verification plus a mathematical induction audit. It adds no Lean/kernel-checked theorem and establishes no global novelty classification. The fifteen paired OD20 finite outputs remain a separate construction with the obstructions in `PAIRED_FAMILY_OBSTRUCTIONS.md`. In particular, the success here does not establish an all-r paired-conference family.

## Supplement: three further fixed parameters

A subsequent nondense audit also validates the specializations

| q | endpoint order |
| --- | --- |
| 233 | 295308 * 233^r |
| 10301 | 13001124 * 10301^r |
| 30757 | 38816596 * 30757^r |

Replay: `.venv/bin/python -B /tmp/family-paired-proof/audit_additional_parameters.py` from the construction repository. Its machine-readable result is `additional-parameters-independent-audit.json` and retains all literal starter sign rows and hashes. It passed in 1.29 CPU seconds.

For all three q, this independently verifies primality, complete strong starter M/P cyclic Grams (20,647 shifts altogether), and complete quadratic-character core cyclic Grams (41,291 shifts altogether). Characters are reconstructed by enumerating all nonzero squares; exact bitset correlation verifies qI-J without allocating q-by-q arrays. Symmetry is verified entrywise in the cyclic coefficients, and symmetric circulants commute algebraically. For q233 the complete first recurrence also passes all 27,261 group shifts, certifying its ordinary Hadamard endpoint of order 68,806,764 by T631 substitution.

For q10301 and q30757, no full first recurrence source or final endpoint is materialized or claimed as a finite replay. Their all-r existence follows from the verified literal r0 input and the same audited mathematical induction. These three growth primes differ from every existing multiplier's growth prime, so each new sequence has at most one order intersection with each existing sequence and is not an infinite reparametrization of one of them.

Together the eight audited additions support seventeen fixed-parameter sequences under the existing counting convention: sixteen Spence/T631 specializations and one cubic sequence. This counts explicit sequences, not seventeen distinct construction mechanisms. The uniform two-parameter theorem unifies the sixteen Spence specializations and should not be counted once more.

## Final staged-input comparison

Both independent scripts were rerun against the finalized eight-parameter module/certificate and passed (1.44 and 1.31 CPU seconds respectively). All added literal rows and hashes exactly match the final certificate; all eight new sequences pass the comparison with all nine old sequences. See `final-staging-comparison.json`. Copies of the audited inputs are retained here as `audited-final-extended_spence_families.py` and `audited-final-certificate.json`.

- Final module SHA256: `21680f7d6ba1aa83994712ed682c974274455fa15ad7b525e068deeb4f22bc14`.
- Final certificate SHA256: `9f32b501fc3e6afed6037c152709ec36dedc4638786efb957df4bca51f2ad3e5`.

The independent source checks total 106,654 exact group-shift strong-norm identities across the original five first recurrences, the q25 second recurrence, the three additional starters, and the q233 first recurrence. The additional prime-core checks cover all 41,291 cyclic shifts, with complete small-core checks separately recorded. This is bounded computational verification in support of the separate all-r induction.
