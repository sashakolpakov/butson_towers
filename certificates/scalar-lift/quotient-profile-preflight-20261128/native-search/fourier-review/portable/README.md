# Portable Q6 Fourier diagnostics

These are portable copies of the independent row-level diagnostics retained
in the parent directory. The original source files, outputs and receipts
remain unchanged. `PROVENANCE.json` records the original and derived source
hashes and verifies that the mathematical helper functions and C++ probe main
bodies are unchanged. Only entry points, output paths and source includes were
adapted.

The replay checks diagnostic rows, not a Hadamard witness or an exhaustive
source search. It verifies reflected and full C6 Fourier coefficients, actual
finite-field arithmetic for F9/F27, coupled Q/nonsquare actions, and the native
norm and twist helpers. It starts no search and requires no network access.

## Requirements

Python 3.10 or later, NumPy, and a C++17 compiler. Use an existing environment
with NumPy; no installation or download is performed by these scripts.

The archived layout is:

```text
native-search/
  search_full.cpp
  fourier-review/
    search_twisted_reviewed.cpp
    portable/
      replay.py
      ...
```

## Full fresh replay

From `fourier-review/portable`, run:

```sh
python3 -B replay.py --workdir /tmp/q6-fourier-fresh
```

The work directory must be new or empty. The replay uses the two archived
engine sources at the relative paths shown above and verifies their reviewed
hashes. All binaries, inputs, outputs, logs and the new `replay-receipt.json`
are written under `--workdir`. It checks that the portable sources and engine
files remain unchanged. `-B` avoids creating Python bytecode caches.

If the sources are stored elsewhere, supply their paths explicitly:

```sh
python3 -B replay.py --workdir /tmp/q6-fourier-fresh \
  --engine /path/to/search_full.cpp \
  --twisted-engine /path/to/search_twisted_reviewed.cpp
```

An alternate compiler can be selected with `--cxx clang++`. Explicit engine
paths must still contain the reviewed source bytes. The probe files also
accept the compile-time macros `Q6_FULL_ENGINE` and `Q6_TWIST_ENGINE`.

## Individual Python checks

These can share an output directory. Importing their modules performs no
diagnostic computation and writes no reports.

```sh
python3 -B check_fourier_keys.py --workdir /tmp/q6-row-checks
python3 -B check_full_q_fourier.py --workdir /tmp/q6-row-checks
python3 -B check_twisted_rows.py --workdir /tmp/q6-row-checks
```

The full replay checks 37 diagnostic rows and 35,502 literal PAF shifts. The
largest literal group has order1782. It compares all eight native transform
and norm coefficients in288 frequency cases, all1536 native twist-map
inputs, and7680 projected-energy cases. The field pairs include3/5,7/17,
11/19,11/9,27/11 and9/13. Timing fields are recorded but excluded from the
mathematical payload hashes, so fresh runs can be compared exactly.
