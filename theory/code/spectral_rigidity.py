"""Exact finite checks for the fixed-margin least-singular-value threshold."""

from functools import lru_cache
from itertools import combinations_with_replacement, groupby, product

import sympy as sp


def defect_block():
    first = (0, 0, -1, 1, 1, -1, 0)
    return sp.Matrix(7, 7, lambda i, j: first[(j - i) % 7])


def seed_pair():
    def bordered(masks):
        return sp.Matrix([[1] * 8] + [
            [1] + [2 * ((mask >> j) & 1) - 1 for j in range(7)]
            for mask in masks
        ])

    return (bordered((7, 25, 104, 38, 19, 88, 100)),
            bordered((11, 37, 76, 81, 22, 98, 56)))


@lru_cache(maxsize=None)
def row_options(group_sizes, row_sum):
    """Tails in which earlier identical columns appear in sorted order."""
    groups = [combinations_with_replacement((-1, 0, 1), size)
              for size in group_sizes]
    tails = (sum(group, ()) for group in product(*groups))
    return tuple(tail for tail in tails if sum(tail) == row_sum)


def candidates(order):
    """Generate connected balanced signings with 26I+15D positive definite."""
    matrix = [[0] * order for _ in range(order)]

    def extend(i, adjugate, determinant):
        if i == order:
            reached = {0}
            frontier = [0]
            while frontier:
                for j, sign in enumerate(matrix[frontier.pop()]):
                    if sign and j not in reached:
                        reached.add(j)
                        frontier.append(j)
            if len(reached) == order:
                yield sp.Matrix(matrix)
            return

        prefix = matrix[i][:i]
        # Border the preceding principal minor by (v,26). Sylvester's
        # criterion permits discarding the whole subtree if this minor fails.
        v = [15 * x for x in prefix]
        w = [sum(a * b for a, b in zip(row, v)) for row in adjugate]
        next_det = 26 * determinant - sum(a * b for a, b in zip(v, w))
        if next_det <= 0:
            return
        next_adj = [[(next_det * adjugate[r][s] + w[r] * w[s]) // determinant
                     for s in range(i)] + [-w[r]] for r in range(i)]
        next_adj.append([-value for value in w] + [determinant])

        profiles = (tuple(matrix[r][j] for r in range(i))
                    for j in range(i + 1, order))
        sizes = tuple(len(tuple(group)) for _, group in groupby(profiles))
        for tail in row_options(sizes, -sum(prefix)):
            if not any(prefix) and not any(tail):
                continue
            for j, sign in enumerate(tail, i + 1):
                matrix[i][j] = matrix[j][i] = sign
            yield from extend(i + 1, next_adj, next_det)

    yield from extend(0, [], 1)


def is_defect_block(matrix):
    """Read the cyclic coordinates from the two off-diagonal zeros per row."""
    if matrix.rows != 7:
        return False
    indices = [0]
    while len(indices) < 7:
        last = indices[-1]
        choices = [j for j in range(7) if j not in indices and matrix[last, j] == 0]
        if not choices:
            return False
        indices.append(choices[0])
    return matrix.extract(indices, indices) == defect_block()


def skew_conference(q):
    """Double a skew Hadamard matrix, then subtract its identity diagonal."""
    if q < 1 or q & (q - 1):
        raise ValueError("q must be a power of two")
    k = sp.eye(1)
    while k.rows < q:
        k = k.row_join(k).col_join((-k.T).row_join(k.T))
    return k - sp.eye(q)


def seed_family(q):
    a, h = seed_pair()
    c = skew_conference(q)
    return sp.kronecker_product(sp.eye(q), a) + sp.kronecker_product(c, h)


def repair_unit_block_sums(matrix, row_blocks, column_blocks):
    """Try the constant Paley-core repair with supplied disjoint seven-blocks."""
    k = len(row_blocks)
    n = matrix.rows
    if n == 0 or matrix.shape != (8 * k, 8 * k) or len(column_blocks) != k:
        raise ValueError("the repair requires n=8k and k blocks on each side")
    for blocks in (row_blocks, column_blocks):
        used = {i for block in blocks for i in block}
        if any(len(block) != 7 for block in blocks) or len(used) != 7 * k:
            raise ValueError("expected disjoint seven-element blocks")
        if min(used) < 0 or max(used) >= n:
            raise ValueError("block index outside the matrix")
    if set(matrix) != {-1, 1}:
        raise ValueError("expected a sign matrix")

    sums = sp.zeros(k)
    for a, rows in enumerate(row_blocks):
        for b, cols in enumerate(column_blocks):
            block = matrix.extract(rows, cols)
            s = sum(block[0, :])
            if abs(s) != 1 or any(sum(row) != s for row in block.tolist() + block.T.tolist()):
                return None
            sums[a, b] = s
    if sums * sums.T != k * sp.eye(k):
        return None

    _, h = seed_pair()
    paley = -h[1:, 1:]
    repaired = matrix.as_mutable()
    for a, rows in enumerate(row_blocks):
        for b, cols in enumerate(column_blocks):
            for i, r in enumerate(rows):
                for j, c in enumerate(cols):
                    repaired[r, c] = sums[a, b] * paley[i, j]
    if repaired * repaired.T != n * sp.eye(n):
        return None
    return repaired


def verify_small_components():
    counts = {}
    for k in range(2, 9):
        count = 0
        for matrix in candidates(k):
            x = sp.Symbol("x")
            polynomial = matrix.charpoly(x).as_poly()
            if polynomial.rem(sp.Poly(x**2 - 3, x)).is_zero:
                # Rational conjugacy puts -sqrt(3) in the spectrum.
                count += 1
                continue
            if not is_defect_block(matrix):
                raise AssertionError(f"Unclassified order-{k} defect\n{matrix}")
            count += 1
        counts[k] = count
    return counts


if __name__ == "__main__":
    print(verify_small_components())
