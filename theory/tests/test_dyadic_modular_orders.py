from functools import reduce
from math import gcd

import pytest

from theory.code.dyadic_modular_orders import (
    catalogue,
    dense_extension,
    gram_report,
    residue_cover,
    small_replay,
)
from theory.code.density_checks import primes_through


@pytest.mark.parametrize("modulus", (8, 16, 32, 64, 128))
def test_all_symbolic_classes(modulus):
    data = catalogue(modulus)
    classes = data["odd_index_classes"]
    assert [c["index"] for c in classes] == list(range(1, modulus//4, 2))
    labels = {r for c in classes for r in c["primes"]}
    labels.update(n-1 for c in classes for n in c["paley_seed_orders"])
    assert labels <= set(primes_through(max(labels)))
    for c in classes:
        n = 4*c["index"]
        d = c["dimension"]
        for r, stride in zip(c["primes"], c["strides"], strict=True):
            assert stride == sum(r**i for i in range(1, d+1))
            v, k, diff = stride+1, r**d, r**(d-1)
            intersection = k-diff
            assert k*(k-1) == (v-1)*intersection
            # The three off-diagonal blocks of the actual integer Gram.
            assert (v-1) % modulus == 0
            assert (2*k-v-1) % modulus == 0
            assert (n+v-1-4*diff) % modulus == 0
        g = reduce(gcd, c["strides"])
        assert g == c["gcd"] and g & (g-1) == 0
        assert sorted(x % g for x in c["paley_seed_orders"]) == list(range(n, g, modulus))
        assert all(x % 4 == 0 for x in c["paley_seed_orders"])
        coins = [s//g for s in c["strides"]]
        assert reduce(gcd, coins) == 1
        assert c["threshold"] >= max(c["paley_seed_orders"]) + g*(min(coins)-1)*max(coins)
    assert data["all_orders_threshold"] >= (modulus//8)*max(c["threshold"] for c in classes)


def test_literal_incidence_extension_renormalizes_and_checks_both_grams():
    # A nonsymmetric source, with arbitrary row and column sign changes.
    paley = (4095, 1141, 2281, 467, 933, 1865, 3729, 3363, 2631, 1167, 2333, 571)
    rows = tuple(row ^ 1234 ^ (4095 if i % 3 == 0 else 0) for i, row in enumerate(paley))
    for n in (68, 124):
        rows, report = dense_extension(rows, 8, 7, 2)
        assert report["order"] == n and report["row_column_pairs"] == n*(n-1)
        literal = [tuple(2*((row >> j) & 1)-1 for j in range(n)) for row in rows]
        for lines in (literal, list(zip(*literal))):
            assert all(sum(a*b for a, b in zip(left, right)) % 8 == 0
                       for i, left in enumerate(lines) for right in lines[:i])
        assert report["projective_row_dot"] == n-28 > 0
    assert [r["order"] for r in small_replay()] == [60, 116]


def test_invalid_inputs_and_literal_allocation_bound():
    with pytest.raises(ValueError, match="odd residue"):
        residue_cover(64, 2)
    with pytest.raises(ValueError, match="power of two"):
        residue_cover(20, 1)
    with pytest.raises(ValueError, match="congruences"):
        dense_extension((15, 5, 3, 9), 64, 3, 2)
    with pytest.raises(ValueError, match="order 512"):
        dense_extension((15, 5, 3, 9), 128, 3, 128)
    with pytest.raises(ValueError, match="Gram"):
        gram_report((15, 5, 3, 8), 8)


def test_symmetric_paley_seeds_and_repeated_symmetric_normalization():
    from theory.code.dyadic_modular_orders import normalized, symmetric_paley
    from theory.code.signed_gram_threshold import transpose

    for q in (3, 7, 11, 31, 127):
        rows = symmetric_paley(q)
        cert = gram_report(rows, 2*(q+1))
        assert cert["symmetric"] and cert["row_peak"] == cert["column_peak"] == 0
        assert normalized(rows) == rows

    rows = symmetric_paley(11)
    # Congruence by a diagonal signing, together with a global negation.
    flips = 2345
    rows = tuple(row ^ flips ^ (4095 if not (flips >> i & 1) else 0)
                 for i, row in enumerate(rows))
    for expected in (68, 124):
        assert tuple(rows) == transpose(rows)
        assert normalized(rows) == transpose(normalized(rows))
        rows, report = dense_extension(rows, 8, 7, 2)
        assert report["order"] == expected
        assert report["symmetric"] and report["odd_scaled_gram_certified_by_modulus"]


@pytest.mark.parametrize(("order", "modulus"), [(8, 8), (96, 32), (320, 64)])
def test_symmetric_nonsingular_high_divisibility_tensor(order, modulus):
    from theory.code.dyadic_modular_orders import high_divisibility

    rows, report = high_divisibility(order, modulus)
    assert report["symmetric"] and not report["odd_scaled_gram_certified_by_modulus"]
    dyadic = order & -order
    u = order//dyadic
    assert report["odd_factor_determinant"] == (u-2)*(-2)**(u-1) != 0
    # Verify the complete integer Gram predicted by S S^T = dyadic*I
    # and (J-2I)^2 = 4I + (u-4)J on the odd factor.
    for i in range(order):
        for j in range(order):
            exact = order-2*(rows[i] ^ rows[j]).bit_count()
            expected = int(i//u == j//u)*dyadic*(4*int(i == j)+u-4)
            assert exact == expected


def test_literal_symmetric_tournaments_and_both_ordinary_correlations():
    from theory.code.dyadic_modular_orders import dense_tournament, symmetric_paley

    rows = symmetric_paley(11)
    for order in (44, 76):
        rows, cert = dense_tournament(rows, 16, 3, 11)
        assert cert["symmetric"] and cert["odd_scaled_gram_certified_by_modulus"]
        assert len(rows) == order
        assert order-2*(rows[-1]^rows[-2]).bit_count() == cert["same_group_dot"] == order-12
        assert order-2*(rows[-1]^rows[-12]).bit_count() == cert["distinct_group_dot"] == order-44
        assert all((order-2*(left^right).bit_count()) % 16 == 0
                   for i, left in enumerate(rows) for right in rows[:i])


def test_tournament_numerical_cutoff_with_reachability_witnesses():
    from theory.code.dyadic_modular_orders import tournament_catalogue

    data = tournament_catalogue(128)
    assert data["all_orders_above"] == 127316
    assert data["orders_outside_recipe"] == 1600
    limit = max(max(c["seeds"]) for classes in data["levels"].values() for c in classes)
    primes = set(primes_through(limit))
    powers = set(primes)
    for p in primes:
        value = p*p
        while value <= limit:
            powers.add(value)
            value *= p
    largest = 0
    for k, classes in data["levels"].items():
        assert [c["index"] for c in classes] == list(range(1,k//4,2))
        for c in classes:
            residue = 4*c["index"]
            a = c["minimum_coin"]
            increments = set()
            for q,w in c["pairs"]:
                assert q in powers and q%4 == w%4 == 3
                assert w in powers or (w%8 == 3 and (w-1)//2 in powers)
                assert (w+1-residue) % k == (w*(q+1)-residue) % k == (q*w-1) % k == 0
                increments.add((q*w-1)//k)
            assert min(increments) == a and reduce(gcd, increments) == 1
            seeds = {(order-residue)//k for order in c["seeds"]}
            assert all(order%k == residue and (order-1 in powers or order//2-1 in powers)
                       for order in c["seeds"])
            least = c["least_indices"]
            for j, x in enumerate(least):
                # Descending integer predecessor witnesses certify connectivity.
                assert x >= 0 and x%a == j
                assert x in seeds or any(x-s == least[(j-s)%a] for s in increments)
                # Triangle inequalities certify these witnesses give the precise minimum.
                assert all(least[(j+s)%a] <= x+s for s in increments)
            assert all(least[s%a] <= s for s in seeds)
            last = max((residue+k*(x-a) for x in least if x >= a), default=0)
            assert last == c["last_uncovered"]
            largest = max(largest, (128//k)*last)
    assert data["all_orders_above"] == largest



def test_composite_and_modular_inner_cores():
    from theory.code.dyadic_modular_orders import dense_tournament, symmetric_paley, symmetric_paley_ii

    exact = symmetric_paley_ii(17)
    assert gram_report(exact, 72)["row_peak"] == 0
    _, result = dense_tournament(symmetric_paley(3), 16, 11, 35)
    assert result["order"] == 388
    assert result["same_group_dot"] == 352 and result["distinct_group_dot"] == -32
    inner, cert = dense_tournament(symmetric_paley(11), 16, 3, 11)
    assert cert["same_group_dot"] != 0
    _, result = dense_tournament(symmetric_paley(11), 16, 3, 43, inner_source=inner)
    assert result["order"] == 140 and result["symmetric"]
