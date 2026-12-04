# Continuing source generation

The original frozen campaign runs two single-thread native searches, rotating through
validated periodic T-sequence ingredients of lengths 919, 1453 and 1951. Each
segment has a ten-minute native wall budget and a fresh durable seed. The
campaign continues after a source is found. A serial verification process
checks each distinct source description while the searches continue.

The live ledger is private at
`.local/source-campaigns/continuing-20261127-v1/`. Its `status.json` records
the supervisor PID, current segments, candidate observations, independent
literal source checks, endpoint orders and verification backlog. The current
working tree is not a live dependency of those processes: the campaign has
its own frozen code, input maps, literal partners and compiled engine.

The working tree also supports a separate [conditional T919 one-head
pilot](ONEHEAD_T919_PILOT.md) and isolated one-head campaigns. They use
new frozen inputs and ledgers; they do not change the five profiles below.
Consult each campaign's own `status.json` for its current workers and results.

## Search and resource scope

The five profiles are:

| Ingredient length | First-sequence nonorigin orbit counts |
|---:|---|
| 919 | 5,7,9 |
| 1453 | 6,8,10,12 |
| 919 | 11,13,15 |
| 1951 | All admitted counts |
| 1453 | Zero, using the validated conditional sampler |

Two searches run concurrently. Independent verification is serial and can
briefly use an additional process. The supervisor and its children use a
lower scheduling priority and native library thread counts are capped at one.
The endpoint recipe ceiling is 100,000. Jobs stop at their time limit or a
native source; the supervisor records the outcome and starts another job.
It favors lengths without a completed verified ingredient. If every retained
length succeeds, it continues generating literal sources, whose equivalence
and novelty remain unassessed.

This is a construction campaign over those fixed profiles. It does not
exhaust all coordinate assignments or roots, and negative segments imply no
global nonexistence result. It does not retry the completed empty normalized
Williamson919/m54 C3 chart.

## Discovery and verification

One synchronous SQLite transaction records the candidate observation, exact
source-description key, verification task and segment outcome before the
next segment is allocated. Repeated exact descriptions create observations
without duplicating the verification queue. A distinct source description
does not establish a new Hadamard equivalence class.

The independent verifier ignores native success flags. It reconstructs all
actual residue values and checks the root model, entry alphabet, disjoint
support, origin, multiplier covariance, requested counts and every cyclic
integer correlation. A count-preserving corruption control exercises the
full correlation gate. The source proof is durably saved before the endpoint
construction starts.

For accepted sources, the verifier checks the complete polynomial
orthogonal-design identities and the retained literal cyclic Williamson
partners. It produces replayable sign-matrix recipes and exact algebraic
Gram proofs through the order ceiling, including H2 descendants. It records
the full group algebra, normalized trace metric, actual entry alphabet,
dimension, Gram scale and literal row controls. Large endpoint matrices are
represented by their recipes. These new executable proofs are not reported
as Lean checked.

Source verification, endpoint existence, equivalence and order novelty have
separate statuses. Endpoint generation does not automatically label an order
new or change a manuscript theorem. New-order claims require their dated
primary-source audit and manuscript/ledger update; new Lean claims require
an actual successful proof check. Verification errors retain their candidate,
logs and partial source proof, and do not terminate the searches.

## Recovery

The campaign uses one supervisor lock. Native and verifier children inherit
that lock, so a supervisor crash cannot permit another supervisor to launch
duplicate work while its earlier children still run. Once the children exit,
the saved ledger can be reopened under the same frozen identity.

Completed result files are reconciled idempotently. Positive snapshots are
queued even when the native process exits nonzero or is interrupted just
after writing a source. A negative snapshot without a successful terminal
exit marker remains interrupted. Lost queue sidecars can be restored from
the transaction's stored observation and frozen profile.

The native engine does not implement within-segment RNG-state resume.
Interrupted directories and snapshots are preserved, and resumed generation
uses new job IDs and seeds. Such partial work is not presented as a completed
negative scan. The frozen manifest is checked before launching each segment;
changed inputs or code are rejected.

## Status, stop and resume

Inspect the live snapshot:

```sh
python -m search.code.source_campaign status \
  --output .local/source-campaigns/continuing-20261127-v1
```

Request a stop:

```sh
python -m search.code.source_campaign stop \
  --output .local/source-campaigns/continuing-20261127-v1
```

The supervisor records interrupted work and preserves queued sources. To
resume after an intentional stop, remove that campaign's `STOP` file and use
the frozen supervisor's `start` command against the same directory. A running campaign rejects a
second supervisor. The host must be awake for computation; the ledger and
frozen inputs are retained between sessions.

Campaigns created before the SEARCH/THEORY split retain the old namespace
inside their frozen project. Their running workers continue to use that
snapshot. To restart one of those source campaigns, use its recorded launch
command or its frozen supervisor, rather than the active `search.code`
launcher. For example, after an intentional stop and removal of its `STOP`
file, run this from the repository root:

```sh
campaign_dir="$PWD/.local/source-campaigns/continuing-20261127-v1"
PYTHONPATH="$campaign_dir/frozen/project" .venv/bin/python \
  -m experiments.scalar_lift.source_campaign start --output "$campaign_dir"
```

The old namespace in this command belongs to the frozen project. New
campaigns use `search.code.source_campaign` and freeze that namespace.

The pre-split derived search stores are retained privately at
`.local/layout-before-split-20261129/search-state`, with a preservation
manifest. They retain unfinished and bounded computations; they are not
completion certificates. Existing campaign directories and frozen workers
remain under `.local/source-campaigns/`.

Create another isolated campaign with the default five profiles and explicit
resource choices:

```sh
python -m search.code.source_campaign init \
  --output .local/source-campaigns/another-campaign \
  --workers 2 --segment-seconds 600 --seed-base 20261129000000
python -m search.code.source_campaign start \
  --output .local/source-campaigns/another-campaign
```

To create an isolated conditional one-head campaign instead, add
`--onehead919` to `init`; for example:

```sh
python -m search.code.source_campaign init \
  --onehead919 --workers 1 --segment-seconds 600 \
  --seed-base 20261129010000 \
  --output .local/source-campaigns/onehead919-example
python -m search.code.source_campaign start \
  --output .local/source-campaigns/onehead919-example
```

This profile fixes exactly one negative nonorigin head orbit. For each
sampled nonzero field row, its conditional generator enumerates every
admissible remaining field parameter before sampling the next row, unless
the segment returns early with an exact source. It
reports first-colour constraint ranks, inconsistent rows and skipped sign
lifts. These counters describe a bounded, dependent stream; they do not
claim exhaustive coverage of the T919 chart. The same durable queue and
independent literal source/endpoint checks apply after discoveries.

The original positive control runs a real, already known length-127 source through
two native segments and the independent source/endpoint checks. Further
controls cover atomic rollback, repeated observations, count-preserving
invalid sources, terminal and partial-result recovery, lost sidecars,
stop/resume, inherited locks and manifest tampering. The production campaign
does not count those controls as discoveries.

The original campaign validation passed **487 tests and four subtests**,
including 16 continuing-campaign controls, with a strict Sphinx HTML build.
The current checkout additionally tests complete length-7 one-head sources,
their H84 endpoint, complete length-919 field-row comparisons and continuation
after a positive one-head segment. Use `./scripts/run_tests.sh` to check the
current source snapshot; the [pilot record](ONEHEAD_T919_PILOT.md) retains its
own validation and timing evidence. The live campaign's frozen hashes and active worker status
were checked separately after launch; it continues running independently of
the validation commands.

The [source-search failure analysis](SOURCE_SEARCH_FAILURE_ANALYSIS.md) audits
structural coverage, exact count-stratum exclusions, full integer residuals
and complete independent degree-25 sign-filter controls. These diagnostics
do not alter the live campaign or establish source nonexistence.
