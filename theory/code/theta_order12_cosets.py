"""Exact order-12 determinant and Gram distribution of the binary isometry source."""

from fractions import Fraction
from math import factorial, prod

from sympy import Matrix, eye


def canonical(vertices):
    """Choose the least sorted translate of the unordered simplex."""
    words = sorted(vertices)
    # A minimal translate begins with zero and the least nonzero pair XOR.
    # The least XOR occurs between adjacent sorted integers; simplex pair
    # differences are distinct, so just the two endpoints can be the origin.
    _, first, second = min((a ^ b, a, b) for a, b in zip(words, words[1:]))
    return min(tuple(sorted(x ^ base for x in words)) for base in (first, second))


def generators():
    # Each even word modulo complement has a unique representative with
    # coordinate 11 zero. Pull a word back to that representative after rotating.
    rotate, swap, reflect = [], [], []
    for x in range(2048):
        rotated = x << 1
        rotate.append(rotated ^ 4095 if rotated & 2048 else rotated)
        swap.append(x ^ 3 if (x ^ (x >> 1)) & 1 else x)
        reflect.append(x ^ 63 if (x & 63).bit_count() % 2 else x)
    return rotate, swap, reflect


def determinant_orbits():
    """Return (right coset count, absolute determinant, Gram energy) per double coset."""
    initial = canonical([2047 ^ (1 << i) for i in range(11)] + [0])
    vertices = [initial]
    indices = {initial: 0}
    coordinate_edges = []
    maps = generators()
    for simplex in vertices:
        neighbors = []
        for mapping in maps:
            image = canonical(mapping[x] for x in simplex)
            if image not in indices:
                indices[image] = len(vertices)
                vertices.append(image)
            neighbors.append(indices[image])
        coordinate_edges.append(neighbors[:2])

    group_order = 2 * 2**20 * 33 * prod(4**i - 1 for i in range(1, 5))
    assert len(vertices) * factorial(12) == group_order
    seen = bytearray(len(vertices))
    result = []
    for i, simplex in enumerate(vertices):
        if seen[i]:
            continue
        orbit = [i]
        seen[i] = 1
        for current in orbit:
            for neighbor in coordinate_edges[current]:
                if not seen[neighbor]:
                    seen[neighbor] = 1
                    orbit.append(neighbor)
        signs = Matrix([[1 - 2*((x >> j) & 1) for j in range(12)] for x in simplex])
        gram_error = signs * signs.T - 12*eye(12)
        assert all(entry % 8 == 0 for entry in gram_error)
        result.append((len(orbit), abs(int(signs.det())), sum(int(x)**2 for x in gram_error)))
    return sorted(result, key=lambda row: row[1])


if __name__ == '__main__':
    orbits = determinant_orbits()
    print("cosets abs_determinant gram_energy")
    for orbit in orbits:
        print(*orbit)
    total = sum(size for size, _, _ in orbits)
    success = sum(size for size, _, energy in orbits if energy == 0)
    assert success * factorial(12) == factorial(12)**2 // 95040
    moment = sum(size * det**2 for size, det, _ in orbits)
    print("uniform mean squared determinant", Fraction(moment, total))
    for j in range(3):
        mass = sum(size * det**(2*j) for size, det, _ in orbits)
        print("tilt", j, "success probability", Fraction(success * 12**(12*j), mass))
