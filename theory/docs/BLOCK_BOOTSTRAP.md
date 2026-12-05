# Producing matrices with independent Hadamard blocks

`block_bootstrap` supplies implicit entries and bounded row access. It
combines independently chosen Hadamard blocks using a Sylvester matrix.
The [manuscript](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) proves the Gram and rank identities.
The replay checks full H72 and H144 integer Grams and directly computes
ranks modulo 3, using H36 seeds of ranks 16 and 18.

Run from the repository root:

```sh
python -m theory.code.block_bootstrap --output /tmp/block-bootstrap.json
./scripts/run_tests.sh theory/tests/test_block_bootstrap.py
```

For production from the existing large seeds:

```python
from pathlib import Path
from theory.code.block_bootstrap import retained_seed_recipes, two_seed_recipe

seeds = retained_seed_recipes(
    Path('certificates/scalar-lift/known-order-paley-comparison.json'))
recipe = two_seed_recipe(*seeds, exponent=3, b_blocks=4)
assert recipe.order == 7087392
entry = recipe.entry(0, 0)
rank_mod3 = recipe.conditional_rank_mod3(tuple(s.rank_mod3 for s in seeds))
```

This recipe selects the Paley representative in the first four column
blocks and our scalar representative in the other four. Every entry is
available without storing the order-7087392 matrix.

The first requested entry from the scalar seed initializes its existing
order-351 source and order-2524 frames, once per seed object. Paley entries
use modular exponentiation at the fixed prime 885923. Default reporting
initializes neither the scalar frames nor the existing order-702 rank
factorization. It binds the previously proved large-seed ranks by the exact
certificate digest. Source data are also bound by SHA256.

The row and dense methods check allocation budgets before accessing seed
entries. The implicit selector supports exponents from 0 through 4096
without storing a list of all block choices; the mathematical theorem has
no such bound. A custom total selector can choose any separately verified
seeds of the same order.

For every ell, choosing k Paley blocks gives rank
`2^ell*246090 + k*196872`, for `0 <= k <= 2^ell`. Thus the construction
supplies at least `2^ell+1` pairwise inequivalent representatives at order
`885924*2^ell`. Their orders already follow by doubling. The proof does not
assert that all block assignments give different classes, or establish
publication priority for individual classes.

The formula is classical. Its occurrence in
[Cinna's repository](https://github.com/1337isnot1337/solved-conjectures/blob/959a0e7b4e9a1699b2a41fa994d16a7a615faac3/research/minc/sign-matrices/hadamard_arbitrary_order_codes.md)
provided the lead for using our rank comparison this way.
