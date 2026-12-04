"""Replay the local transfer count in weighted_packet_pair_bound.md."""

from collections import Counter
from fractions import Fraction
from math import gcd


SYNC = (1, 1, 1, 1)


def transitions(q):
    """The six local character types in a field of size q = 1 mod 4."""
    if q < 5 or q % 4 != 1:
        raise ValueError("the field size must be 1 mod 4 and at least five")
    collision = ((1, 0), (0, -1))
    positive = ((1, 0), (1, 0))
    negative = ((0, -1), (0, -1))
    types = [
        (collision, positive, 1),
        (positive, collision, 1),
        (positive, positive, (q - 5) // 4),
        (positive, negative, (q - 1) // 4),
        (negative, positive, (q - 1) // 4),
        (negative, negative, (q - 1) // 4),
    ]
    for i, (a, b, count_i) in enumerate(types):
        for j, (c, d, count_j) in enumerate(types):
            count = count_i * count_j
            if count:
                matrix = tuple(
                    tuple(
                        a[x][u] * c[y][v] + b[x][u] * d[y][v]
                        for u in range(2) for v in range(2)
                    )
                    for x in range(2) for y in range(2)
                )
                yield matrix, count, i >= 2 and j >= 2


def image_ray(matrix, ray):
    """Return a primitive signed representative, or None for a zero image."""
    image = tuple(sum(a * b for a, b in zip(row, ray)) for row in matrix)
    divisor = gcd(*image)
    if not divisor:
        return None
    if next(x for x in image if x) < 0:
        divisor = -divisor
    return tuple(x // divisor for x in image)


def return_counts(q, steps):
    """Count first returns at a both-safe coordinate and surviving tails."""
    moves = list(transitions(q))
    current = {SYNC: 1}
    returns = []
    for _ in range(steps):
        pending = Counter()
        returned = 0
        for ray, count in current.items():
            for matrix, multiplicity, both_safe in moves:
                new_ray = image_ray(matrix, ray)
                if new_ray is None:
                    continue
                paths = count * multiplicity
                if both_safe:
                    assert new_ray == SYNC
                    returned += paths
                else:
                    pending[new_ray] += paths
        returns.append(returned)
        current = pending
    return returns, sum(current.values())


def main():
    q = 29
    steps = 4
    rate = Fraction(59, 100)
    safe = Fraction((q - 2) ** 2, q**2)
    returns, tail = return_counts(q, steps)
    assert returns == [365, 51968, 5037396, 513839984]
    assert tail == 114040640
    mass = sum(
        Fraction(count, q ** (2 * j)) / rate**j
        for j, count in enumerate(returns, 1)
    )
    mass += Fraction(tail, q ** (2 * steps)) * safe / (
        rate**steps * (rate - (1 - safe))
    )
    assert mass == Fraction(8030158364830614518500, 8030453808744009592031)
    assert mass < 1 and 59**10000 * 58**1297 < 100**10000
    print(f"First-return counts {returns}")
    print(f"Surviving four-step tail {tail}")
    print(f"Upper bound on the renewal sum {mass}")


if __name__ == "__main__":
    main()
