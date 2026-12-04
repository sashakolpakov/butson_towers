"""A nearest fixed-margin repair of a Walsh times Paley crop of order 4p.

Take the normalized Paley Hadamard matrix of order p+1, remove its
border, and tensor its core with the Walsh matrix of order four. The
result is the crop that deletes one full fibre from an order-4(p+1)
matrix. After dephasing at a positive entry of the core, exactly p-1
nonborder rows and columns of the crop have sign sum ±4, all in the
first Walsh block. Each needs two edits.

The Paley positive sets have size (p-1)/2 and meet in (p-3)/4 positions.
Thus in each of the deficit and excess classes the allowed single-block
edits form a (p+1)/4-regular bipartite graph. Two disjoint perfect
matchings in each class restore all margins in exactly 2(p-1) edits,
attaining the row lower bound. A pair has initial Gram defect at most
four and each line changes at most twice, so every repaired row and
column pair has absolute sign inner product at most twelve.
"""
from collections import deque
from math import isqrt

import numpy as np


def _perfect_matching(neighbors):
    """Layered augmenting paths with ascending row and column tie breaks."""
    matching, owner = {}, {}
    while len(matching) < len(neighbors):
        distance = {i: 0 for i in neighbors if i not in matching}
        queue = deque(distance)
        while queue:
            i = queue.popleft()
            for j in neighbors[i]:
                other = owner.get(j)
                if other is not None and other not in distance:
                    distance[other] = distance[i] + 1
                    queue.append(other)

        size_before = len(matching)
        for start in neighbors:
            if start in matching:
                continue
            stack = [(start, iter(neighbors[start]))]
            path = []
            while stack:
                i, edges = stack[-1]
                for j in edges:
                    other = owner.get(j)
                    if other is None:
                        for (row, _), col in zip(stack, [*path, j]):
                            matching[row] = col
                            owner[col] = row
                        stack.clear()
                        break
                    if distance.get(other) == distance[i] + 1:
                        path.append(j)
                        stack.append((other, iter(neighbors[other])))
                        break
                else:
                    distance[i] = -1
                    stack.pop()
                    if path:
                        path.pop()
        if len(matching) == size_before:
            raise AssertionError("regular edit graph has no augmenting path")
    return matching


def tensor_crop(order, prime):
    """Return the dephased binary interior and its deterministic nearest repair."""
    if order != 4 * prime or not 7 <= prime <= 4095 or prime % 4 != 3:
        raise ValueError("need order = 4p and 7 <= p <= 4095 with p = 3 mod 4")
    if any(prime % d == 0 for d in range(2, isqrt(prime) + 1)):
        raise ValueError("Paley source modulus must be prime")
    labels = np.arange(prime)
    symbol = np.full(prime, -1, dtype=np.int8)
    symbol[labels[1:] ** 2 % prime] = 1
    row_labels = labels.copy()
    row_labels[:2] = [1, 0]
    source = symbol[(row_labels[:, None] - labels) % prime]
    row_class, col_class = source[:, 0], source[0, :]
    if source[0, 0] != 1:
        raise AssertionError("Paley anchor must be positive")
    dephased = source * row_class[:, None] * col_class
    walsh2 = np.array([[1, 1], [1, -1]], dtype=np.int8)
    square = np.kron(np.kron(walsh2, walsh2), dephased)
    crop = (square[1:, 1:] + 1) // 2
    core = crop.copy()
    for side in (1, -1):
        left = np.flatnonzero(row_class[1:] == side) + 1
        right = np.flatnonzero(col_class[1:] == side) + 1
        allowed = source[np.ix_(left, right)] == -side
        degree = (prime + 1) // 4
        if not (np.all(allowed.sum(0) == degree) and np.all(allowed.sum(1) == degree)):
            raise AssertionError("Paley edit graph has incorrect degrees")
        neighbors = {int(i): right[row].tolist() for i, row in zip(left, allowed)}
        for _ in range(2):
            for i, j in _perfect_matching(neighbors).items():
                core[i - 1, j - 1] ^= 1
                neighbors[i].remove(j)
    target = order // 2 - 1
    if (np.count_nonzero(core != crop) != 2 * (prime - 1)
            or np.any(core.sum(0) != target) or np.any(core.sum(1) != target)):
        raise AssertionError("Paley tensor matching repair failed")
    return crop, core
