# Submission records and verification packages

Use the [manuscript index](../manuscripts/README.md) to read or edit a current paper. For the next upload, use the [current manuscript-only source packages](manuscript_sources/README.md). Each ZIP contains only its paper as `main.tex`. The directories below preserve the files and receipts for particular editions. An archived `main.tex` belongs to the edition named in its row.

The [10 December 2026 submission record](hexagon_manuscripts_20261210/README.md) identifies the current manuscripts received by Hexagon and the source hash for each.

| Paper | Submission receipt | Record |
|---|---|---|
| Hadamard orders in short intervals | 2612.00445v1 | [Nine-page submission, source and compilation history](hexagon_short_intervals_20261204/README.md) |
| New Hadamard orders via multiplicative functions | 2611.01381v1 | [Twenty-page submission and ancillary replay package](hexagon_theory_20261129/README.md) |
| Butson towers and high-rank Hadamard matrices | 2611.01070v4 | [45-page submission and pinned code tag](hexagon_2611_01070_v4/README.md) |
| Same construction paper | 2611.01070v3 | [28-page submission](hexagon_2611_01070_manuscript/README.md) |
| Same construction paper | 2611.01070v2 | [Canceled package and cancellation record](hexagon_2611_01070_v2/README.md) |
| Same construction paper | 2611.01070v1 | [First submitted version](butson_towers_v3/README.md) |

Hexagon’s public version numbers differ from two submission receipts. It published the short-interval source as [2612.00445v2](https://hexagonmath.org/src/2612.00445v2/files) and the 45-page construction source submitted under the v4 label as [2611.01070v3](https://hexagonmath.org/src/2611.01070v3/files). The source hashes identify the same manuscripts in the public records and the archived submissions.

The directory called `butson_towers_v3` uses a local revision number and holds **Hexagon v1**. Two earlier local packages are the [five-page announcement](hadamard_7572_announcement/README.md) and the [expanded construction paper](butson_towers_v2/README.md).

The Lean packages cover the [original verification](lean_verification/README.md), the [sixth-root matrix pair](lean_sixth_root_pair/README.md) and [additional sources](additional_source_verification/README.md). The [formalization guide](../search/docs/FORMALIZATION.md) specifies which results have Lean proofs.

## Preparing the next Hexagon revision

*Hadamard orders in short intervals* uses manual upload. The Hexagon API may not work for this paper. From the repository root, run

```sh
python3 scripts/prepare_hexagon_revision.py "short intervals" --open
```

Finder opens the upload folder with `main.tex` selected. Upload that file in the Hexagon form.

For other papers, the helper accepts a title, a distinctive phrase or a locally recorded article ID. On macOS, `--open` reveals the file in Finder and opens the saved owner page, or the account page when there is no private receipt. With a registered article ID, `--status` compares the local source with the public edition.

The ignored private registry is `.local/hexagon-submission-origins.json`. It records each deposit’s title, article number, receipt and submission route. Hexagon limits a bearer credential to the drafts it created. Keep the original key in its private file and record only the path. For a browser revision, sign in to the same account and resume the saved form. To start a later revision, open **Account** → **Your submissions**, find the published title and choose **Submit new version**. [Hexagon submission API](https://hexagonmath.org/api/v1/openapi.json)

After a submission has a receipt, record it from the repository root. Supply the exact TeX file used for that deposit.

```sh
python3 scripts/record_hexagon_receipt.py /path/to/receipt.json /path/to/main.tex --origin browser
```

For an API deposit, use `--origin api --credential-file hexagon_key.local`. The importer saves the receipt privately, records the credential path and retains earlier editions. When moving to another machine, transfer the private registry, its referenced receipts and the original credential through your usual secure backup. A bare receipt identifies the source tree as a whole. An envelope that also gives the uploaded file’s digest allows the importer to verify the TeX bytes themselves.
