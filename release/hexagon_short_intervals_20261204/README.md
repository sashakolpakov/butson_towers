# Hadamard orders in short intervals

Alexander Kolpakov, 4 December 2026.

Hexagon received this first version as **2612.00445v1** at 14:38:35 UTC.
The [submission record](submission-status.json) includes the source tree
hash and the latest observed status. The upload part hashes matched the
local source. Hexagon's static check passed, and an independent clean
build reproduced the text on all nine pages. At submission the server
preview was still running. The submitted metadata supplies the author's
ORCID, which Hexagon omitted from the returned author record.

The original production job passed screening. After five failed attempts
to allocate a compiler container, Hexagon placed it on compilation hold.
At 15:00 UTC the same source was staged again against the existing
article. The [recovery record](recovery-status.json) tracks the second
server preview and the submission status.

The [single-file LaTeX source](main.tex) contains the proofs and
bibliography. It builds on its own into a [nine-page paper](manuscript.pdf).
The source SHA-256 is
`35a46fc93c9a1dbca2f889cddf3d4c33a0c37148c2bcb98742b00857b3f58db2`.
The [article metadata](metadata.json) includes the submitted abstract.

The proof uses the three-summand theorem of Drappeau and Shao. The paper
states the needed specialization, proves the polynomial matrix identities,
and shows how to recover the exact length at a controlled width. The
last two sections treat symmetric and inequivalent Hadamard matrices.
The [comparison with the earlier product construction](../../theory/proofs/interval_coverage.md)
is a separate note.

All 50 tests for the four relevant construction modules passed. Two
additional checks computed the Gram matrix directly at order 144 and
verified all cyclic Gram blocks of the symmetric construction at order
1,577,058,304. The [replay commands](../../theory/manuscript/README.md#hadamard-orders-in-short-intervals)
run from the repository root.
