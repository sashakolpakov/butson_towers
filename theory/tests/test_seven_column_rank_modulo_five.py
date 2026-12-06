"""Exact rank and occupancy audit for seven missing columns."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product

from sympy import Matrix, diag, eye


@dataclass(frozen=True)
class Component:
    family: str
    rank: int
    cartan: tuple
    labels: tuple
    norm: Fraction
    probes: tuple
    modular_rank: int


def rank_mod_five(matrix):
    rows = [[int(x) % 5 for x in row] for row in matrix.tolist()]
    rank = 0
    for j in range(matrix.cols):
        pivot = next((i for i in range(rank, matrix.rows) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][j], -1, 5)
        rows[rank] = [(x * inverse) % 5 for x in rows[rank]]
        for i in range(rank + 1, matrix.rows):
            scale = rows[i][j]
            rows[i] = [(x - scale * y) % 5 for x, y in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def cartan_matrix(family, rank):
    matrix = 2 * eye(rank)
    length = rank if family == "A" else rank - 1
    edges = [(i, i + 1) for i in range(length - 1)]
    if family == "D":
        edges.append((rank - 3, rank - 1))
    if family == "E":
        edges.append((2, rank - 1))
    for i, j in edges:
        matrix[i, j] = matrix[j, i] = -1
    return matrix


def component_probes(family, labels, norm):
    """Return the coordinate orbit key and attainable (squared norm, pairing)."""
    rank = len(labels)
    probes = {(norm, norm)}
    if family == "A":
        levels = [sum(labels[i:]) for i in range(rank)] + [0]
        width = rank + 1
        a, b, c = (levels.count(i) for i in range(3))
        for signed_middle in range(-b, b + 1, 2):
            length = b - Fraction(signed_middle**2, width)
            pairing = Fraction(abs(signed_middle * (a - c)), width)
            probes.add((length, pairing))
        for left in range(-a, a + 1, 2):
            for right in range(-c, c + 1, 2):
                total = left + right
                length = a + c - Fraction(total**2, width)
                pairing = abs(2 * right - Fraction((b + 2 * c) * total, width))
                probes.add((length, pairing))
        key = (min(a, c), b, max(a, c)) if c else (0, min(a, b), max(a, b))
    elif family == "D":
        coord = [Fraction(0) for _ in labels]
        coord[-1] = Fraction(labels[-1] - labels[-2], 2)
        for i in range(rank - 2, -1, -1):
            coord[i] = labels[i] + coord[i + 1]
        assert sum(x * x for x in coord) == norm
        if coord[0].denominator == 1:
            weight = sum(x != 0 for x in coord)
            assert weight < rank and all(abs(x) <= 1 for x in coord)
            for signed_sum in range(weight % 2, weight + 1, 2):
                probes.add((Fraction(weight), Fraction(signed_sum)))
            probes.add((Fraction(rank - weight), Fraction(0)))
            key = ("integral", weight)
        else:
            large = sum(abs(x) == Fraction(3, 2) for x in coord)
            probes.add((Fraction(rank, 4), abs(Fraction(rank, 4) - large)))
            key = ("half-integral", large)
    else:
        key = norm
    return key, tuple(sorted(probes))


def all_components():
    components = {}
    for rank in range(1, 11):
        families = ["A"]
        if rank >= 4:
            families.append("D")
        if rank in (6, 7, 8):
            families.append("E")
        for family in families:
            cartan = cartan_matrix(family, rank)
            modular_rank = rank_mod_five(cartan)
            if modular_rank > 8:
                continue
            inverse = cartan.inv()
            for size in (1, 2):
                for marked in combinations(range(rank), size):
                    labels = tuple(int(i in marked) for i in range(rank))
                    weight = Matrix(labels)
                    norm = Fraction((weight.T * inverse * weight)[0])
                    if norm > 4:
                        continue
                    orbit, probes = component_probes(family, labels, norm)
                    key = (family, rank, orbit)
                    if key in components:
                        assert probes == components[key].probes
                        continue
                    components[key] = Component(
                        family, rank, tuple(map(tuple, cartan.tolist())), labels,
                        norm, probes, modular_rank,
                    )
    return list(components.values())


def root_systems(components, start=0, system=(), rank=0,
                 modular_rank=0, norm=Fraction(0)):
    if rank >= 8 and (norm < 4 or rank >= 9):
        yield system
    for index in range(start, len(components)):
        comp = components[index]
        if (rank + comp.rank <= 10 and modular_rank + comp.modular_rank <= 8
                and norm + comp.norm <= 4):
            yield from root_systems(
                components, index, system + (comp,), rank + comp.rank,
                modular_rank + comp.modular_rank, norm + comp.norm,
            )


def occupancy_bound(system):
    norm = sum(comp.norm for comp in system)
    bounds = []
    for probes in product(*(comp.probes for comp in system)):
        lengths, pairings = zip(*probes)
        mismatch = max(0, 2 * max(pairings) - sum(pairings))
        if norm == 4:
            if mismatch == 0:
                bounds.append(sum(lengths) / 4)
        else:
            bounds.append((sum(lengths) + mismatch**2 / (4 - norm)) / 4)
    return min(bounds) if bounds else None


def test_modulo_five_rank_and_occupancy_table():
    count = Counter()
    greatest = {}
    for system in root_systems(all_components()):
        cartan = diag(*(Matrix(comp.cartan) for comp in system))
        labels = Matrix([entry for comp in system for entry in comp.labels])
        if rank_mod_five(4 * cartan - labels * labels.T) > 7:
            continue
        rank = cartan.rows
        bound = occupancy_bound(system)
        assert bound is not None
        count[rank] += 1
        greatest[rank] = max(greatest.get(rank, 0), bound)
    assert count == {8: 32, 9: 4}
    assert greatest == {8: Fraction(4, 5), 9: Fraction(4, 5)}
