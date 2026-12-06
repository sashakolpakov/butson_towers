"""Independent integer cone certificate for every quaternary triple profile."""

from collections import Counter
from itertools import combinations, permutations, product
from math import gcd

from theory.code.quaternary_triple_extension import (
    _LOCAL_DONORS, _balancing_phases, _local_profiles, decompose_triple_profile,
    triple_extension_pool,
)


def perpendicular(x, y):
    counts = Counter((a-b) % 4 for a, b in zip(x, y))
    return counts[0] == counts[2] and counts[1] == counts[3]


def test_six_orthogonality_equations_and_integral_generators():
    units = [(1,0), (0,1), (-1,0), (0,-1)]
    columns = [units[a] + units[b] + units[(a-b) % 4]
               for a, b in product(range(4), repeat=2)]
    rays = [tuple(int(i == j) for j in range(16)) for i in range(16)]
    sizes = []
    for equation in zip(*columns):
        values = [(ray, sum(a*b for a, b in zip(ray, equation))) for ray in rays]
        candidates = {ray for ray, value in values if not value}
        for pos, a in values:
            if a <= 0:
                continue
            for neg, b in values:
                if b < 0:
                    ray = tuple(a*y - b*x for x, y in zip(pos, neg))
                    scale = gcd(*ray)
                    candidates.add(tuple(x//scale for x in ray))
        masks = [(sum(1 << i for i, x in enumerate(ray) if x), ray) for ray in candidates]
        extreme = {}
        for mask, ray in sorted(masks, key=lambda pair: pair[0].bit_count()):
            if all(mask & previous != previous for previous in extreme):
                extreme[mask] = ray
        rays = list(extreme.values())
        sizes.append(len(rays))
    assert sizes == [24, 32, 70, 48, 48, 64]
    assert set(rays) == set(_local_profiles())
    assert Counter(map(sum, rays)) == {4: 16, 6: 32, 8: 16}
    squarefree = [mask for mask, row in extreme.items() if max(row) == 1]
    repeated = [mask for mask, row in extreme.items() if max(row) != 1]
    assert len(squarefree) == 48 and len(repeated) == 16
    for a, b in combinations(repeated, 2):
        assert any((a | b) & mask == mask for mask in squarefree)
    parity_basis = {}
    for row in rays:
        word = sum((x % 2) << i for i, x in enumerate(row))
        while word:
            pivot = word.bit_length() - 1
            if pivot not in parity_basis:
                parity_basis[pivot] = word
                break
            word ^= parity_basis[pivot]
    assert len(parity_basis) == 10


def test_local_square_donors_and_all_transported_fourth_rows():
    for words in _LOCAL_DONORS:
        rows = [tuple(map(int, row)) for row in words]
        assert all(len(row) == len(rows) for row in rows)
        assert all(perpendicular(x, y) for x, y in combinations(rows, 2))
    for atom, entries in _local_profiles().items():
        labels, fourth = zip(*entries)
        rows = [(0,) * sum(atom), tuple(i//4 for i in labels), tuple(i%4 for i in labels)]
        assert all(perpendicular(x, fourth) for x in rows)
        assert all(perpendicular(x, triple_extension_pool(rows).base) for x in rows)


def test_independent_phases_from_large_triple_in_original_gauge():
    atoms = sorted(_local_profiles())
    counts = [sum((i % 5 + 1)*a[j] for i, a in enumerate(atoms)) for j in range(16)]
    labels = [j for j, count in enumerate(counts) for _ in range(count)]
    n = len(labels)
    first = tuple((j+j//7) % 4 for j in range(n))
    rows = [first, tuple((x+t//4) % 4 for x, t in zip(first, labels)),
            tuple((x+t%4) % 4 for x, t in zip(first, labels))]
    pool = triple_extension_pool(rows)
    assert sum(len(part) for part in pool.components if len(part) != 2) <= 16
    assert sorted(j for part in pool.components for j in part) == list(range(n))
    for seed in range(4):
        sample = pool.row([(i*i+seed*i+2) % 4 for i in range(len(pool.components))])
        assert all(perpendicular(row, sample) for row in rows)


def profile_parity(counts):
    return sum((n % 2) << i for i, n in enumerate(counts))


def labels_for(mask):
    return tuple(i for i in range(16) if mask >> i & 1)


def triple_for(labels):
    return [(0,) * len(labels), tuple(i//4 for i in labels), tuple(i%4 for i in labels)]


def parity_orbit(mask):
    labels = labels_for(mask)
    words = [(0, label//4, label%4) for label in labels]
    orbit = set()
    for ref, x, y in permutations(range(3)):
        for sign, a, b in product((1, -1), range(4), range(4)):
            image = [4*((sign*(q[x]-q[ref])+a) % 4) + (sign*(q[y]-q[ref])+b) % 4 for q in words]
            orbit.add(sum(1 << j for j in image))
    return orbit


def test_minimum_imbalance_certificate_on_all_parity_orbits():
    span = {0}
    for counts in _local_profiles():
        span |= {p ^ profile_parity(counts) for p in span}
    assert len(span) == 1024
    odd_index = [p for p in span if (p & 255).bit_count() % 2]
    assert Counter(p.bit_count() for p in odd_index) == {4: 32, 6: 128, 8: 192, 10: 128, 12: 32}
    orbits = []
    remaining = set(span)
    while remaining:
        mask = min(remaining)
        orbit = parity_orbit(mask)
        assert orbit <= remaining
        remaining -= orbit
        orbits.append(mask)
        labels = labels_for(mask)
        phases = _balancing_phases(labels)
        if mask == 0x0138:
            assert len(orbit) == 32 and phases is None
            assert not any(all(perpendicular(x, y) for x in triple_for(labels))
                           for y in product(range(4), repeat=len(labels)))
            for j in set(range(16)) - set(labels):
                enlarged = labels + (j, j)
                phases = _balancing_phases(enlarged)
                assert phases is not None
                assert all(perpendicular(x, phases) for x in triple_for(enlarged))
        else:
            assert phases is not None
            assert all(perpendicular(x, phases) for x in triple_for(labels))
    assert len(orbits) == 31


def test_optimum_and_atom_decomposition_on_sharp_profiles():
    profiles = [
        ((0, 0, 2, 1, 1, 1, 0, 0, 1, 0, 2, 0, 2, 0, 0, 0), 6),
        ((2, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0), 12),
        ((1,) * 16, 16),
    ]
    for counts, optimum in profiles:
        parts = decompose_triple_profile(counts)
        assert tuple(sum(a[j]*k for a, k in parts) for j in range(16)) == counts
        labels = [j for j, total in enumerate(counts) for _ in range(total)]
        triple = triple_for(labels)
        pool = triple_extension_pool(triple)
        assert all(perpendicular(x, pool.base) for x in triple)
        cost = 0
        for j in set(labels):
            phases = Counter(p for i, p in zip(labels, pool.base) if i == j)
            cost += abs(phases[0]-phases[2]) + abs(phases[1]-phases[3])
        assert cost == optimum
        assert sum(len(part) for part in pool.components if len(part) != 2) == optimum
