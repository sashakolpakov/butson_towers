"""Replay the ADE table for a seven-column Gram deficit modulo seven."""

from fractions import Fraction
from itertools import product

from sympy import Matrix


def _cartan(family, rank):
    edges = list(zip(range(rank - 1), range(1, rank)))
    if family == "D":
        edges[-1] = (rank - 3, rank - 1)
    elif family == "E":
        edges[-1] = (2, rank - 1)
    matrix = 2 * Matrix.eye(rank)
    for i, j in edges:
        matrix[i, j] = matrix[j, i] = -1
    return matrix


def _height_options(family, rank):
    cartan = _cartan(family, rank)
    determinant = int(cartan.det())
    numerator = (determinant * cartan.inv()).tolist()
    numerator = [[int(value) for value in row] for row in numerator]
    assert all(value > 0 for row in numerator for value in row)
    assert all(2 * numerator[i][i] >= determinant for i in range(rank))

    options = set()
    for height in product(range(3), repeat=rank):
        if 1 not in height:
            continue
        support = [i for i in range(rank) if height[i]]
        norm = Fraction(sum(height[i] * numerator[i][j] * height[j]
                            for i in support for j in support), determinant)
        if norm >= 4:
            continue
        cap = norm / (4 - norm)
        if family == "A" and rank >= 2 and height == (1,) + (0,) * (rank - 2) + (1,):
            assert norm == 2
            cap = min(cap, Fraction(rank - 1, 2 * (rank + 1)))
        options.add((norm, cap))
    return determinant, options


def test_all_nonsingular_rank_eight_types_and_frequency_bounds():
    diagrams = []
    for family, ranks in (("A", (1, 2, 3, 4, 5, 7, 8)),
                          ("D", range(4, 9)), ("E", range(6, 9))):
        for rank in ranks:
            determinant, options = _height_options(family, rank)
            assert determinant % 7
            diagrams.append((f"{family}{rank}", rank, determinant, options))

    bounds = {}

    def extend(start, remaining, components, determinant, norm, cap):
        if remaining == 0:
            value = determinant * (4 - norm)
            assert value.denominator == 1 and value > 0
            if value % 7 == 0:
                key = " ".join(sorted(components))
                bounds[key] = max(bounds.get(key, 0), cap)
            return
        for i in range(start, len(diagrams)):
            name, rank, local_det, options = diagrams[i]
            if rank > remaining:
                continue
            for local_norm, local_cap in options:
                if norm + local_norm < 4:
                    extend(i, remaining - rank, components + [name],
                           determinant * local_det, norm + local_norm, cap + local_cap)

    extend(0, 8, [], 1, Fraction(0), Fraction(0))
    assert bounds == {
        "A1 A1 A1 A5": Fraction(13, 14),
        "A1 A2 A2 A3": Fraction(92, 105),
        "A1 A3 A4": Fraction(9, 14),
        "A1 A3 D4": Fraction(193, 273),
        "A1 A7": Fraction(74, 175),
        "A1 D7": Fraction(58, 63),
        "A2 A2 A4": Fraction(13, 20),
        "A2 A3 A3": Fraction(177, 260),
        "A2 D6": Fraction(8, 15),
        "A3 A5": Fraction(54, 65),
        "A3 D5": Fraction(26, 33),
        "A8": Fraction(2, 7),
    }
