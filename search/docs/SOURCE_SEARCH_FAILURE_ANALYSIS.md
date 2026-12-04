# Why the continuing source search may miss Hadamard matrices

Audit dated 27 November 2026 (campaign snapshot 28 November, 00:23:09 UTC).

**The main weakness is the assumed supply of new ingredients in three very
restricted source models. No implementation defect was found that explains
the unsuccessful runs.** The scalar constructions remain useful once a
complete source exists, but neither the reductions nor the successful T631
example imply that the current source charts are populated or easy to search.
The evidence below separates exact exclusions, implementation controls and
bounded empirical observations. The two live workers were left running with
their frozen inputs unchanged.

## 1. Many output orders came from one difficult ingredient

The completed campaign has 65 real Hadamard orders, including 34 labelled
new to the best of the author's knowledge. All 34 use the T631 ingredient,
combined with verified partners and recurrences. These are 34 completed
existence results, but they are not 34 independent successes at discovering
new T-ingredients. T127 is a separate new ingredient; T271 and T547 supplied
known-order controls. See [construction scope](RESULTS_SCOPE.md) and the
[source inventory](SOURCE_INVENTORY.md).

Thus the earlier output rate overstates the observed rate of new source
discovery. Once the useful partner products of a source have been consumed,
output production can pause until another rare ingredient is found. The
previous reuse audit found no uncovered candidate among 266 distinct
products/daughters through order 100000 from T127/T271/T547 and 48 retained
partner widths. That is a bounded construction-inventory check, with its
stated positive-seed assumptions, rather than a new literature census.

## 2. The search covers a narrow mathematical class

The live profiles seek four periodic sequences over `{0,+1,-1}` on a prime
cyclic group. At every position exactly one sequence is nonzero, and their
summed periodic autocorrelation must vanish at every nonzero shift. A fixed
residue multiplier fixes coordinate zero and cycles the other three
coordinates. This is a strict subclass of periodic T-inputs, which give
a sufficient construction route to Hadamard matrices.

| Length p | Multiplier order m | Multiplier mu | Nonorigin orbit variables | Required coordinate sums |
|---:|---:|---:|---:|---|
| 919 | 27 | 207 | 34 | (-26,9,9,9) |
| 1453 | 33 | 1321 | 44 | (1,22,22,22) |
| 1951 | 39 | 1127 | 50 | (-38,13,13,13) |

The row-sum alternatives have been checked: after the common-tail sign
normalization, each chart has exactly the listed admissible row. The first
head/sign gauges preserve source existence up to multiplicative residue
reindexing; T1453's zero-head case has its separate first-tail gauge.
There is no omitted DC branch or invalid first-head gauge identified here.

A Hadamard matrix can exist at a target order while these three charts are
empty. This is a concrete risk: the different dense Williamson chart at
length 919 with multiplier order 54 and the same coordinate cycle was
exhausted over its entire `4^16` gauge box and was empty. That result says
nothing about the T919 chart or unrestricted matrices.

Changing a generator of the same multiplier subgroup, or reversing the
coordinate cycle, only supplies equivalent chart descriptions. These are
poor choices for purported new search directions. Even multipliers with
signed-permutation coordinate actions are excluded in this prime-length
one-hot model by the [even-multiplier obstruction](EVEN_MULTIPLIER_OBSTRUCTION.md).
Genuine broader directions include weaker symmetry, composite cyclic or
noncyclic groups, dense Williamson-type sources, and sources without this
one-hot restriction. Restricting each present covariance to its largest proper multiplier
subgroup gives an identity-action chart with 102, 132 and 150 nonorigin
variables respectively, already beyond the current finite engine's
63-variable limit. The current chart builder also needs different action
handling for these identity-action cases. The coordinate action becomes trivial because the new
generator is the cube of the old one. Retaining a nontrivial inherited cycle
requires still larger charts at 1453 and 1951, and is impossible on a proper
subgroup at 919. Assigning a new C3 action requires a separately formulated
chart. These T-chart weakenings require a different implementation scale,
rather than just a different seed.

## 3. Hours of work still cover a tiny space

For a parity field of size q, the exact axis parameterization is the
determinant-one locus of cardinality `q^3-q`. It grows from `2^45-2^15` at
T631 to `2^51-2^17` at T919, a factor of approximately 64. The generic
sampled affine sign dimensions also grow: 13 at T631, 15 at T919, 20 in the
ordinary T1453 route, 21 in its zero-head route, and 23 at T1951. These
sampled dimensions are not universal rank assertions.

At the captured time, 46 ten-minute segments had completed and two were
active. There were no candidate-source observations. T919 alone had
235522964 sign-lift calls and 19942246 exact-count survivors, exceeding
the successful T631 run's axis count by a factor of 4.527. Nevertheless,
its 2031657728 raw field draws amount to only about 0.0000902 percent of
the determinant-one locus, before the explicit filters. Repeated draws
are possible; this is exposure, not distinct coverage.

The ordinary sampler has a unique parameter representation for every
point of this locus and an invertible binary color map. The saved-example
audit found no literal parameter/color repeats. Uniform sampling before
gauge/count filtering does not make the resulting source-orbit sampling
uniform: normalization multiplicities and count filters matter. Nor do
independent seeds turn signs from the same axis, or zero-head axes from
the same field-row batch, into independent trials.

There is no justified extrapolation from the single winning T631 run to
T919's time to first source. The target charts might have much lower
source density, or none. Ratios of space sizes or work counters are not
success probabilities.

## 4. The exact integer equations are the observed bottleneck

The native pipeline first imposes sign-independent parity, then affine
modulo-four sign constraints, modulo-eight correlations, exact signed
coordinate counts, and finally full integer correlations.

| Profile | Axis lift calls | Modulo-eight roots | Exact-count survivors | Exact sources |
|---|---:|---:|---:|---:|
| T919, H=5,7,9 | 122627493 | 30664333 | 11134648 | 0 |
| T919, H=11,13,15 | 112895471 | 28247519 | 8807598 | 0 |
| T1453, H=6,8,10,12 | 13629959 | 3645442 | 861332 | 0 |
| T1453, H=0 | 6861525 | 6863815 | 1639819 | 0 |
| T1951, all admitted H | 1714016 | 428237 | 100709 | 0 |

H counts nonorigin multiplier orbits assigned to coordinate zero. The table
counts each job's cumulative result once, including partial ordinary active
snapshots. Zero-head active jobs may have no snapshot. Lift calls include
inconsistent systems; root counts count sign assignments, so roots per
axis is a mean, not a percentage of axes. Summed affine-space cardinalities
are also not counts of full integer checks or independent trials.

T919 produces about 0.250 modulo-eight roots per axis call, very close to
T631's successful run. About 31.2 to 36.3 percent of those T919 roots pass
the exact counts, versus about 40 percent at T631. The filters are producing
many candidates; their aggregate yield does not establish a serious
regression in the early stages. All ordinary runs reported zero rank-limit
skips. Zero-head reporting omits that counter, an observability gap.

### New full-residual experiment

A scratch copy of the C++ engine was instrumented after exact-count acceptance
to retain every compressed integer correlation, including the ones normally
hidden by the first failing equation. Each seeded stream was bounded at
512 retained candidates. All 2560 literal candidates were independently
reconstructed and replayed without importing the search engine or its
compressed tables.

| Model | Correlation representatives L | Median nonzero residual coordinates | Minimum sum C_l^2 | Median sum C_l^2 |
|---|---:|---:|---:|---:|
| T631 | 15 | 11 | 384 | 1920 |
| T919 | 17 | 13 | 896 | 3328 |
| T1453 ordinary | 22 | 18 | 2304 | 7040 |
| T1453 zero-head | 22 | 19 | 2048 | 9344 |
| T1951 | 25 | 21 | 3328 | 10752 |

None of these fresh samples was a source. The retained planted T631 witness
was recovered with all residuals zero; the complete small T19 control and
independent T271 endpoint control also passed. This distinguishes failure
to sample another source from an observer incapable of recognizing one.

The samples fail many full equations at once. These residual energies are
empirical diagnostics, not a distance to a solution or comparable success
probabilities across lengths. The stream samples are dependent and are not
a uniform sample of all exact-count survivors.

Every residual was divisible by eight, and their greatest common divisor
over each sample was exactly eight. No sampled vector passed all equations
modulo 16, 32, 3 or 5. That observation alone does not prove a congruence
obstruction. More informatively, the vectors `C/8 mod2` spanned an affine
space of dimension `L-1`, containing zero, in every model. Therefore these
samples already rule out a single global affine parity identity in the
residual bits that excludes zero. A nonlinear, axis-dependent, or stronger
congruence obstruction remains possible.

The missing dimension is an exact identity, not a sampling failure. If
`S_j` is a coordinate sum and `C(s)` the summed autocorrelation, then

\[
\sum_s C(s)=\sum_j S_j^2=p=C(0).
\]

Each nonzero shift class has size `2m`, so exact DC counts imply
`sum_l C_l=0`, and consequently `sum_l(C_l/8)=0`. Every retained vector
satisfies this identity. Treating all L correlations as independent would
misestimate survival.

## 5. Coverage omissions and implementation checks

### Count strata really are omitted

T919 explicitly explores H=5,7,9,11,13,15. T1453 explores
H=0,6,8,10,12. A rare count under the axis sampler need not contain a rare
fraction of sources. These choices can miss every source if sources
concentrate elsewhere.

We exhausted four cheap extreme strata instead of waiting for random draws:

| Chart | H | Complete first-head-gauge axis words | Parity survivors |
|---|---:|---:|---:|
| T919 | 33 | 99 | 0 |
| T919 | 31 | 147312 | 0 |
| T1453 | 42 | 8127 | 0 |
| T1951 | 49 | 147 | 0 |

All 155685 axis words fail a sign-independent necessary condition, so no
sign search or dimension cap is involved. The T919 replay validates the
entire quadratic map, inverts all 68 basis columns in both directions and
checks literal controls. The other two strata compare compressed and
literal support-intersection parities on every axis word. A subsequent
portable replay independently checked every one of all 155685 words using
literal support bitmaps, without any project module or parity map. These are exact
exclusions within the specified C3 charts, not Hadamard nonexistence results.

The omitted unresolved T919 counts are now H=1,3,17,19,...,29.
At T1453 they are H=2,4,14,16,...,40. Exhausting the rare upper edges did
not reveal a missed source. Lower-count and intermediate omitted strata
remain genuine coverage gaps.

### No concrete false-negative defect was identified

The current production C++ matches the frozen campaign source. The audit
examined the determinant parameterization, binary inverse map, affine
elimination, modular sign enumerator, exact-count tests, and first-head/sign
gauges. `stopFirst` stops only after an exact success, so cannot explain the
zero-success runs. After a success it does leave other signs of that axis
unexplored; this could matter for later source diversity.

We also closed a verification gap at field degree 25. Two deterministic
T1951 axis words each had all 8388608 affine signs compared against an
independent complete Boolean truth table. Its modulo-eight quadratic
coefficients were recovered from literal expanded integer correlations.
The native and independent complete survivor sets agreed: one empty set,
and one singleton `{2205898243089894}`. The latter passes exact counts
but has 24 of 25 nonzero integer residuals, so exercises an actual root
rather than only rejection. This is strong finite control evidence, not
a proof that every possible runtime state is correct.

The 24-free-sign cap remains a genuine incompleteness gate on arbitrary
inputs, although no ordinary live skip has been reported. The zero-head
route should expose the same skip/inconsistency counters. The new
nonempty degree-25 control should become a regular regression check.

## 6. Scalar restriction cannot bypass source and alphabet feasibility

For an exact source over L/K, retain its multiplication action rho,
conjugation and trace metric G. Restriction preserves
`A (I tensor G^-1) A* = w (I tensor G^-1)`. It does not by itself give a
Euclidean sign matrix. The final frame, every actually used scalar block,
expanded dimension and Gram scale must still agree. The successful
sixth-root constructions use admitted source palettes; they are not
uniform maps on all sixth roots.

This limitation is structural. Complete morphisms onto real Hadamard
matrices exist only for input root orders that are powers of two, as
proved by [Egan and O Cathain, 2026](https://arxiv.org/html/2610.28394).
The older general reduction theorem retains every prime divisor of the
initial alphabet in the target alphabet:
[O Cathain and Swartz, Theorem 1.2](https://arxiv.org/html/1904.10771#S1.Thmtheorem1.2).
These statements concern uniform complete morphisms; they do not exclude
our verified partial-palette constructions or all other ways to obtain
real matrices. They explain why indiscriminately adding arbitrary Butson
inputs is not a reliable supply strategy. See [scalar reduction](SCALAR_REDUCTION.md).

## 7. Corrections, in priority order

1. **Give omitted count strata explicit exploration.** Use a validated
   conditional sampler, finite pools, or stratified budgets. Simply
   allowing a rare H in the rejection sampler may spend nearly all time
   producing the existing common counts. Establish conditional coverage
   and costs before a long run. Keep the four exact empty strata excluded.
   A concrete first pilot is **T919, H=1**: the unique head must be negative,
   so normalize it to the first orbit, force that color to zero, and require
   all other 33 colors to be nonzero. Determinant-one solutions are affine in
   the free field parameter w for each sampled nonzero field row; the two
   first-color equations fit the existing conditional-sampler approach.
   Enumerate every allowed w in that row and then apply exact sign lifting.
   Before extending budgets, compare complete emitted w sets against all
   2^17 possibilities, including zero first field coordinate and deficient
   constraint ranks, and measure end-to-end throughput. This supplies new
   count coverage; it has no promised source density or speedup.
2. **Test whether stronger coupled feasibility constraints can reduce the
   search before sign enumeration.** Derive modulo-16, odd-prime or exact
   correlation constraints with independently checked identities; compare
   them against known sources and complete small pools. A post-filter
   alone is unlikely to save much, because the current integer check
   already exits at its first nonzero value. Stronger congruences are not
   automatically another binary linear system. Benchmark end-to-end
   useful work, including generation and elimination, rather than only
   truth-table scan speed. Do not claim a speedup before this comparison.
3. **Broaden a mathematically different source class.** First apply orbit,
   DC, parity, palette and endpoint-novelty gates. Then measure actual sign
   dimensions and replay a known control. Weaker Williamson symmetry,
   composite/noncyclic groups and non-one-hot sources are meaningful
   options; relabelled multiplier generators are not. The arithmetic scan
   already shows no further compact chart comparable to T631 in this
   fixed action can supply the same small-source new-order opportunity.
4. **Improve reporting and retain the new controls.** Report every skipped
   or inconsistent zero-head lift, keep bounded residual samples, and
   assert the exact residual-sum identity. Maintain separate counts for
   sampled axes, complete sources, endpoint orders and proved inequivalent
   matrices. A new representative at a known order can be interesting,
   but needs an equivalence invariant before claiming a new class.

More seeds remain a legitimate bounded exploration activity. They should
not be the only response to the drought: they leave the model restrictions,
unknown existence and final correlation bottleneck unchanged. There is no
basis here for stopping the user-authorized workers, declaring the targets
impossible, or predicting when the next source will appear.

## Evidence and replay

The [audit bundle](../../certificates/scalar-lift/source-search-failure-audit-20261128/README.md)
retains the campaign snapshot, raw residuals, source hashes, scratch C++
observer, exact census scripts and both degree-25 controls. Its portable
literal replay checks every recorded residual, including all cyclic shifts
of the planted zero. No new matrix order, equivalence classification or
Lean theorem is claimed by this audit.

Validation: all 2561 literal records replayed, both complete degree-25
controls matched, and all 155685 extreme-stratum words were independently
replayed. Rebuilding and rerunning the observer reproduced the six saved
streams byte for byte. `./scripts/run_tests.sh` passed 487 tests and four
subtests in 260.85 seconds.
