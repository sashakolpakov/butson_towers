# Density and production audit, 29 November 2026

The first local theory draft counted one family at the prime-distribution
scale. Its proof was sound. The productive correction is to enlarge the
families and choose smaller inputs before counting their distinct outputs.

## Established density results

[De Launey and Gordon (2010)](https://arxiv.org/abs/1004.4872v1) count exact
real Hadamard orders through distinct products of shifted primes. Their lower
bound exceeds `x/log x` by an unbounded logarithmic factor.
[Ford, revised version](https://arxiv.org/abs/1104.3264v2), Theorems 1, 4 and 14,
also supplies a fixed-interval estimate for the required shifted-prime
product set. The manuscript checks the hypotheses and uses this local theorem
directly. Subtracting two cumulative lower bounds would not justify it.

For any verified seed H(h), classical binary products give
`H(h * product(p_i+1))`, with odd primes p_i and repetitions allowed.
This family's interval count has Ford's scale. The result applies to our
seeds, but already follows classically for any seed.

The [positive-density theorem of de Launey (2009)](https://arxiv.org/abs/1003.4001v1)
concerns odd cores after a growing power-of-two enlargement. It does not
establish positive density of the enlarged Hadamard orders themselves.
The [2026 survey, section 5.5](https://arxiv.org/html/2610.27175v2#S5.SS5)
provides current context for these distinct questions.

## Better use of the verified ingredient

Inflating all k inputs by t gave an unnecessary factor `t^k`. The other
sources already provide ordinary Hadamard matrices before applying the fixed
design. Inflate one input, then use the classical products. The factor becomes
`t`. The manuscript compares this with the already-known H(4t), so an
improvement of a particular expression is not treated as an order-priority
claim. [Seberry–Yamada](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf),
Corollary 25, also supplies a source product that retains reusable structure.

A second route combines the periodic T-matrices with negacyclic Paley
blocks, giving H(t(q+1)) for all prime powers q=3 mod4. The proof retains the
negative wrap sign and the exact reflection identity used by Goethals–Seidel.
The [negaperiodic Golay literature](https://arxiv.org/abs/1508.00640v1),
Propositions 2 and 8, independently supplies the required block input.
For t=631, the two base formulas have 88,828 distinct orders through 10^9,
compared with 31,884 from the original formula. All twenty members of the
second family below 100,000 have positive constructions already located.
No finite novelty count is increased by this audit.

## Cinna's reusable block idea

The [pinned research note](https://github.com/1337isnot1337/solved-conjectures/blob/959a0e7b4e9a1699b2a41fa994d16a7a615faac3/research/minc/sign-matrices/hadamard_arbitrary_order_codes.md)
and [Cinna's discussion comment](https://github.com/1337isnot1337/solved-conjectures/issues/139#issuecomment-7062449188)
use independently chosen Hadamard blocks coupled by a Sylvester matrix.
The factorization `H=(W tensor I) diag(K_v)` proves the Gram identity.
Over F3, W is invertible, so the block ranks add. Our existing rank-distinguished
pair therefore supplies at least `2^ell+1` inequivalent representatives at
each doubled order. The construction is classical; Cinna's note provided
the lead. It does not prove that all block assignments are inequivalent.

The [quaternion composition issue](https://github.com/1337isnot1337/solved-conjectures/issues/340)
still has an unresolved full-autocorrelation step. Its Boolean residue rule
is a necessary condition, and its repair obstructions do not provide a new
unconditional multiplication law. The quotient reductions remain useful in
the ongoing searches. The implemented bootstrap here uses proved matrix
identities and separately verified inputs.

No remote draft, submission, PR change or publication was made during this audit.
