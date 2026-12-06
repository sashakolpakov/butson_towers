(verification)=
# Verification, finite witnesses and Lean proofs

The existence proof starts from literal finite data, not from confidence in
a search. For a periodic T-input, the essential finite equality is

```{math}
:label: eq-verification-T
\sum_{j=0}^3\sum_{x\in\mathbb Z/p\mathbb Z}b_j(x)b_j(x+s)
=p\delta_{s,0}.
```

Together with the signed coordinate alphabet, this feeds the orthogonal
design and source-substitution proofs. The repository checks these
obligations in several ways. Each has a specific object and scope.

## Begin with the literal data

From the repository root, the following checks do not repeat a search:

```sh
python3 scripts/verify_manuscript_data.py
python3 scripts/check_lean_literal_data.py
python3 scripts/check_lean_additional_sources.py
```

The first uses the Python standard library and carries the complete literal
data in its own {repo-file}`source <scripts/verify_manuscript_data.py>`.
It verifies the T127/T631 functions, the thirteen printed Williamson
quadruples, the twelve additional compatible quadruples, the eight strong
starters, the finite character matrices and
the order-13 pair. All indices and inputs in those finite equalities are
specified. The second checks agreement between the public construction
data and the original Lean literals. The third checks the additional Lean
source literals. Neither literal-comparison script invokes Lean.

The same standard-library verifier also checks the eight extended starters
and their core identities and the six bounded first recurrences. These
additional executable checks do not expand the Lean scope.

The detailed proof correspondence is in
{repo-file}`MANUSCRIPT_LEAN_AUDIT.md <search/docs/MANUSCRIPT_LEAN_AUDIT.md>`.
It records the checked manuscript tables and the exact conventions used
by the formal construction.

## Different exact checks prove different claims

| Check | What is actually verified | Scope of the conclusion |
|---|---|---|
| Alphabet and support check | Each column of $b$ is one signed standard basis vector | The four coordinate supports partition every position |
| Integer correlation check | Every shift in {eq}`eq-verification-T` | The complete periodic T-input |
| Polynomial Gram check | All four norm coefficients and six mixed coefficients of $D(x)D(x)^{\mathsf T}$ | The full orthogonal-design identity for arbitrary substituted scalars satisfying the required relations |
| Source check | Signs, amicability and summed Gram of the actual source matrices | The particular source used by the substitution |
| Dense endpoint check | Every diagonal norm and every distinct row-pair inner product of a materialized matrix | The particular stored or reconstructed representative |
| Selected-row control | Entry/row API agreement and some full row products | The evaluated interfaces; the full Gram still follows from the construction proof |
| Lean kernel proof | The stated theorem, its literal hypotheses and its dependencies | Exactly that formal statement, including all parameters quantified by it |

For the design coefficients $X_j$ and source quadruple $A_j$, the full
algebraic endpoint proof is

```{math}
:label: eq-verification-substitution
\begin{aligned}
H&=\sum_jX_j\otimes A_j,\\
HH^{\mathsf T}
&=pI_{4p}\otimes\sum_jA_jA_j^{\mathsf T}
=4pwI_{4pw}.
\end{aligned}
```

The mixed terms vanish by the proved coefficient and source identities.
A separate disjoint-support argument proves every entry is a sign. An
exact polynomial Gram proof establishes every endpoint row product even
when the dense matrix is too large to allocate.

The implementation is
{repo-file}`williamson_scalar_endpoints.py <search/code/williamson_scalar_endpoints.py>`.
Its `verify_orthogonal_design`, `verify_williamson` and `row_controls`
functions correspond to different rows of the table above. A returned
row-control record is not presented as a dense audit.

### The saved order-7572 representative

The standalone
{repo-file}`H7572 recipe <artifacts/hadamard-7572/recipe.py>` reconstructs
the fixed matrix and checks all $\binom{7572}{2}=28\,663\,806$ distinct
row pairs with exact Hamming distances. For two sign rows of length $N$,

```{math}
:label: eq-verification-hamming
\langle u,v\rangle=N-2\operatorname{Ham}(u,v).
```

Thus distance $N/2$ proves orthogonality exactly. The diagonal norm is
$N$ because every entry is a sign. This audit supplements the source and
frame proofs for that representative.

```sh
python3 artifacts/hadamard-7572/recipe.py
```

The bundle also contains independent sequence, scalar-frame and packed
matrix audits. See
{repo-file}`the bundle README <artifacts/hadamard-7572/README.md>` and
{repo-file}`independent-full-npz-audit.json <artifacts/hadamard-7572/independent-full-npz-audit.json>`.
The large family endpoints instead have exact entry recipes and complete
algebraic Gram proofs; the documentation does not claim dense audits for
every one of them.

### Exact finite transform checks

The first expanded Spence sources are checked coefficient by coefficient
using an integer number-theoretic transform. This is not a floating-point
Fourier residual. The retained modulus is $998244353$ and the checker
establishes a strict integer residual bound $|r|\leq8w<998244353$.
A zero residue therefore forces the integer residual to be zero.
Multivariate padding and folding implement the declared finite group,
including $C_{11}\times C_{11}$ at character order 121.

The algorithm and its bounds are in
{repo-file}`exact_group_norms <search/code/williamson_spence_family.py>`;
the recorded finite checks are in
{repo-file}`williamson-spence-family.json <certificates/scalar-lift/williamson-spence-family.json>`.
The general family theorem comes from induction, not from a finite
transform experiment.

The {repo-file}`extended certificate <certificates/scalar-lift/extended-spence-families-20261128.json>`
adds eight fixed-q starters and complete core identities. It checks all source
group coefficients of the first recurrence for q25,73,157,181,193,233.
Independent integer-bitset checks replay the strong norms separately from the
NTT implementation; GF25 characters are additionally checked by actual field
exponentiation. For q10301 and q30757, complete starter/core checks use cyclic
coefficients and no dense core; the large first sources are not expanded.
The all-r claims use the mathematical induction and uniform Turyn input
theorem, not extrapolation from those bounded computations. These additions
bring the project to nineteen verified fixed-q recurrences and seventeen
selected output sequences. The current Lean development proves the uniform
prime-power theorem and every selected sequence.
See the {repo-file}`audit packet <certificates/scalar-lift/extended-spence-families-20261128/README.md>`.
The current `python -m search.code.extended_family_inventory`
replays the 86-order finite union, the eight-family admissions and the three
new positive prior constructions from the
{repo-file}`dated status overlay <certificates/scalar-lift/extended-spence-order-status-20261128.json>`.

## Comparing matrices at known orders

The {ref}`known-order comparison <known-orders>` uses an exact rank
certificate over $\mathbb F_3$ to distinguish our order-885924 scalar
representative from the standard Paley matrix. Its largest matrix has order
702; an algebraic frame decomposition gives the rank of the full endpoint.
Lean proves that the saved scalar representative is Hadamard and computes its ternary rank as $1262\cdot195=246090$. It also proves rank 442962 for the Paley matrix and for every skew matrix of this order. See the {repo-file}`exact rank proof <formal/ButsonTowers/UnrealRankExact.lean>` and the {repo-file}`two witnesses <formal/ButsonTowers/UnrealRankPaley.lean>`. The other thirty-six known-order
outputs have no equivalence classification asserted.

## What the Lean project proves

`ButsonTowers.HadamardExists n` asserts a positive order $n$ and the
existence of a rational matrix on `Fin n` with entries $1,-1$ and Gram
$nI_n$. The original endpoint and family statements are in
{repo-file}`Endpoints.lean <formal/ButsonTowers/Endpoints.lean>`.
The additional orders and recurrences are in
{repo-file}`AdditionalResults.lean <formal/ButsonTowers/AdditionalResults.lean>`,
{repo-file}`NearWilliamsonEndpoints.lean <formal/ButsonTowers/NearWilliamsonEndpoints.lean>`
and {repo-file}`AdditionalSpenceFamilies.lean <formal/ButsonTowers/AdditionalSpenceFamilies.lean>`.
Together they prove the original 34 announced orders and nine families.
The current {repo-file}`manuscript inventory <formal/ButsonTowers/ManuscriptOrders.lean>`
covers all 86 finite orders and every nonnegative stage of the seventeen
selected families. The {repo-file}`uniform field construction <formal/ButsonTowers/UniformSpence.lean>`
gives the eight added families, and the
{repo-file}`paired construction <formal/ButsonTowers/PairedEndpoints.lean>`
proves the fifteen paired orders. The independent integer replay checks
the printed representatives.

The dependency chain connects:

1. Literal finite T and source data to sound integer checkers and their
   rational matrix meanings.
2. Circulants, the Goethals–Seidel Gram identity and all orthogonal-design
   coefficient identities.
3. Disjoint signed supports, amicable substitution and equality of final
   order and Gram scale.
4. The eleven verified Spence recurrences and the unreal cubic recurrence,
   including their signs, norms and index cardinalities for every iteration.
   Eight of these original Spence recurrences supply the original selected families;
   the other three are retained as construction controls.

The finite certificates use kernel reduction (`decide +kernel`). No
external search result, source-file hash, native evaluator or numerical
residual is a mathematical hypothesis of these endpoint proofs.

The regular group-algebra action, its faithfulness, involution and
normalized trace metric are proved in
{repo-file}`FiniteGroupAlgebra.lean <formal/ButsonTowers/FiniteGroupAlgebra.lean>`.
The endpoint proofs use concrete tensor substitution. The trace and
inverse-metric identities are proved in
{repo-file}`TraceTowers.lean <formal/ButsonTowers/TraceTowers.lean>` and
{repo-file}`ScalarFrame.lean <formal/ButsonTowers/ScalarFrame.lean>`.

### The original 143 axiom reports and the current audit

Run the current repository audit with

```sh
./scripts/check_formal.sh
```

The script also checks the historical audit lists. There are 85 statements
in {repo-file}`AuditAxioms.lean <formal/AuditAxioms.lean>` and ten additional
rational sixth-root matrix identities in
{repo-file}`AuditSixthRootPair.lean <formal/AuditSixthRootPair.lean>`.
A further 48 statements are checked by
{repo-file}`AuditAdditionalSources.lean <formal/AuditAdditionalSources.lean>`.
These are the **143 historical axiom reports**. The {repo-file}`proof inventory <search/docs/FORMALIZATION.md>` records the current audit lists for the three papers and the tensor theorem. The lists include the original thirty-four announced orders and original nine
all-iteration families. Only `propext`, `Classical.choice` and `Quot.sound`
are permitted; missing, repeated or unexpected reports are rejected.

The project pins Lean 4.32.0, mathlib revision
`81a5d257c8e410db227a6665ed08f64fea08e997` and the nine transitive dependency
revisions in the Lake manifest. Reproduction retains that lock. A matching
precompiled dependency cache can be reused after its revisions and tracked
files are checked; the package also documents a dependency source-build
route. These checks do not rebuild the Lean compiler itself.

### Formal scope and representative conventions

The paper's character identities have a general finite-field proof. Lean
checks all eleven retained finite character matrices from literals, including
the eight used by the original selected Spence-source families. Its endpoint
proofs therefore need no general quadratic-character theorem.

The core formal GS reversal uses $u+v=0$; Python uses $u+v=-1$.
{repo-file}`ReflectionConvention.lean <formal/ButsonTowers/ReflectionConvention.lean>`
proves the reindexing relation at periods 127 and 631. The formal existence
statements do not identify their constructed matrix with the saved packed
H7572 representative.

The ten-statement
{repo-file}`SixthRootPair.lean <formal/ButsonTowers/SixthRootPair.lean>`
supplement derives the rational action identities from the paired-matrix
hypotheses. The current proof also embeds the quadratic field in the complex
numbers, verifies the Hermitian form on the 2524 rational coordinates, and
constructs the four-letter sixth-root representatives at order 7572 and
all cubic-family orders. See {repo-file}`SixthRootField.lean <formal/ButsonTowers/SixthRootField.lean>` and
{repo-file}`SixthRootRepresentatives.lean <formal/ButsonTowers/SixthRootRepresentatives.lean>`.
For any incoming Hermitian form and a chosen
finite basis, Lean proves the coordinate pairing, the transferred Gram
identity, and equality of direct and iterated restrictions in the product
basis. See {repo-file}`HermitianRestriction.lean <formal/ButsonTowers/HermitianRestriction.lean>`.

## Releases, checksums and reproducible runs

Hexagon lists **2611.01070v4** as the published construction manuscript.
The author deposited one `main.tex` file. Hexagon compiled the PDF, and
the tagged repository supplies the code, data, finite certificates and
Lean sources used in that version. The earlier release packages preserve
the files and receipts from their respective submissions.
[Hexagon work record](https://hexagonmath.org/api/v1/works/2611.01070) ·
[Version 4 reproduction package](https://github.com/sashakolpakov/butson_towers/tree/hexagon-2611.01070-v4-code)

| Package or record | Binding and replay |
|---|---|
| {repo-file}`Version 4 release <release/hexagon_2611_01070_v4/README.md>` | Published manuscript, local PDF and verification records |
| {repo-file}`Version 3 release <release/hexagon_2611_01070_manuscript/README.md>` | Earlier manuscript, local PDF and build record |
| {repo-file}`Version 2 cancellation <release/hexagon_2611_01070_v2/cancellation-status.json>` | Record of the withdrawn source-package revision |
| {repo-file}`Original submitted source archive <release/butson_towers_v3/source.zip>` | Original literal data, reconstruction recipes, finite source/trace replays and manuscript |
| {repo-file}`Submission manifest <release/butson_towers_v3/submission-manifest.json>` | Archive-member sizes and hashes |
| {repo-file}`Build record <release/butson_towers_v3/build.json>` | The reference PDF and exact TeX source |
| {repo-file}`Frozen 34-order Lean source packet <release/additional_source_verification/README.md>` | Proof dependencies, literal bindings and all three audit sets for that edition (143 reports) |
| {repo-file}`Original Lean source packet <release/lean_verification/README.md>` | Earlier 18-order, six-family snapshot and its original 85-report verifier |
| {repo-file}`Sixth-root supplement <release/lean_sixth_root_pair/README.md>` | The additional ten matrix identities and their separate verifier |
| {repo-file}`Manuscript/Lean audit <search/docs/MANUSCRIPT_LEAN_AUDIT.md>` | Correspondence audit for the frozen 34-order proof package |

The older Lean packet's narrative says “five Spence families”; its exact
audited list also includes `unreal_cubic_family`. The certified total is
six output families. Frozen older prose is preserved, and the current
scope is stated explicitly here and in the correspondence audit.

```sh
python3 release/butson_towers_v3/verify.py
```

This replays the original 18-order, six-family source snapshot. It extracts a
fresh archive, verifies its bindings and runs the seven standalone executable
replays. It checks the separate original Lean packet's
hash; it does not itself rerun the Lean kernel. For a fresh kernel replay,
extract the appropriate Lean packet and run its `verify.py`, following
its README and pinned-cache instructions.

A source digest identifies bytes. The H7572 packed-bit digest identifies
the ordered sign data, whereas the NPZ digest also depends on its container.
The Lean records include `payload_manifest_sha256` and the exact
`axioms_by_theorem` map. These bindings make a result traceable to its
inputs; a digest alone does not establish a Gram identity or a theorem.

For a new local audit, retain a transcript separately from the structured
verification report:

```sh
set -o pipefail
./scripts/check_formal.sh 2>&1 | tee /tmp/butson-formal.log
```

After the command succeeds, its transcript can be bound by a digest:

```python
from hashlib import sha256
from pathlib import Path

log = Path('/tmp/butson-formal.log')
print(sha256(log.read_bytes()).hexdigest())
```

That hash identifies the captured run output; the successful build and
strict theorem-report parser establish what was checked. Current search
logs and elapsed counters are not substituted for either proof.

The complete executable regression suite runs with
`./scripts/run_tests.sh`. New T167/T179/T223 search inputs remain separate
from the frozen existence proofs until a literal witness and its required
new formal bridge are added and actually checked.
