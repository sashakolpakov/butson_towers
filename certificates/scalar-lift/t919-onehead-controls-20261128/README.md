# Independent conditional one-head controls

This bundle checks finite axis parameter sets and necessary unsigned parity,
not the existence or nonexistence of a T919 source. The complete positive
T7 control and native pair outputs are retained separately.

Run the portable standard-library replay from any working directory:

```sh
python replay.py --bundle PATH_TO_THIS_DIRECTORY
```

It independently enumerates all 131072 w values for each of 17 first field
rows, checks the retained complete sets and first-colour ranks, reconstructs
all 62 literal axis words, and checks every one of their 918 nonzero shifts.
It also compares the native complete-pair point sets. The original executed
script retains its workspace paths and original hash; replay.py is a portable
derivative with a separate output path and explicit retained-set comparisons.

No project module, NumPy or native executable is needed for this replay.
The exact inverse map is an input; its full coefficient identity is checked
in the pilot and repository tests. No full phase classification or new
Hadamard order is claimed.
