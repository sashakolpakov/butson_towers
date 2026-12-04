"""Construct and audit a signed 2-(4m-1,2m-1,m-1) design on distinct blocks."""

from itertools import combinations
from random import Random


def _incidence(blocks, v, k):
    if any(b < 0 or b >> v or b.bit_count() != k for b in blocks):
        raise ValueError("invalid block size or point index")
    return [sum(1 << j for j, b in enumerate(blocks) if (b >> i) & 1)
            for i in range(v)]


def audit(positive, negative, v):
    k, lam = (v-1)//2, (v-3)//4
    if v % 4 != 3 or len(positive)-len(negative) != v:
        raise ValueError("incorrect parameters or net block count")
    if len(set(positive) | set(negative)) != len(positive)+len(negative):
        raise ValueError("repeated block")
    p, n = _incidence(positive, v, k), _incidence(negative, v, k)
    if any(x.bit_count()-y.bit_count() != k for x, y in zip(p, n)):
        raise ValueError("point replication failed")
    for i, j in combinations(range(v), 2):
        if (p[i] & p[j]).bit_count() - (n[i] & n[j]).bit_count() != lam:
            raise ValueError("pair replication failed")


def _oriented_half(defect):
    """Split internal edges, balancing floor/ceiling on an Euler orientation."""
    vertices = len(defect)-1
    adjacency = [set() for _ in range(vertices+1)]
    rows = [[0]*vertices for _ in range(vertices)]
    for i, j in combinations(range(vertices), 2):
        rows[i][j] = rows[j][i] = defect[i][j]//2
        if defect[i][j] % 2:
            adjacency[i].add(j)
            adjacency[j].add(i)
    for i in range(vertices):
        if len(adjacency[i]) % 2:
            adjacency[i].add(vertices)
            adjacency[vertices].add(i)
    for start in range(vertices+1):
        while adjacency[start]:
            i = start
            while adjacency[i]:
                j = adjacency[i].pop()
                adjacency[j].remove(i)
                if max(i, j) < vertices:
                    rows[i][j] += 1
                i = j
            assert i == start
    sums = list(map(sum, rows))
    left = [i for i, s in enumerate(sums) if s > 0]
    right = [i for i, s in enumerate(sums) if s < 0]
    while left:
        i, j = left[-1], right[-1]
        amount = min(sums[i], -sums[j])
        rows[i][j] -= amount
        rows[j][i] += amount
        sums[i] -= amount
        sums[j] += amount
        if sums[i] == 0:
            left.pop()
        if sums[j] == 0:
            right.pop()
    assert not right and all(sum(row) == 0 for row in rows)
    return rows


def _layers(row, cap):
    count = max(map(abs, row))
    if not count:
        return
    sides = []
    for sign in (1, -1):
        bins = [[] for _ in range(count)]
        pos = 0
        for j, value in enumerate(row):
            for _ in range(max(0, sign * value)):
                bins[pos % count].append(j)
                pos += 1
        sides.append(bins)
    for left, right in zip(*sides):
        assert len(left) == len(right)
        for start in range(0, len(left), cap):
            yield left[start:start+cap], right[start:start+cap]


def _mask(points):
    return sum(1 << i for i in points)


def correct(blocks, *, seed=0):
    """Return positive blocks, negative blocks, and input maximum pair defect."""
    v, blocks = len(blocks), tuple(blocks)
    k, lam, anchor = (v-1)//2, (v-3)//4, v-1
    if v % 4 != 3 or k < 3 or len(set(blocks)) != v:
        raise ValueError("expected a simple square family with Hadamard parameters")
    inc = _incidence(blocks, v, k)
    if any(x.bit_count() != k for x in inc):
        raise ValueError("starting family has incorrect point replication")
    defect = [[lam-(a & b).bit_count() if i != j else 0
               for j, b in enumerate(inc)] for i, a in enumerate(inc)]
    maximum = max(abs(x) for row in defect for x in row)
    positive, negative, used = list(blocks), [], set(blocks)
    rng = Random(seed)
    for i, row in enumerate(_oriented_half(defect)):
        for left, right in _layers(row, k//2):
            x, y = _mask(left), _mask(right)
            h, p = 1 << i, 1 << anchor
            bases = (x | h, y | p, x | p, y | h)
            free = [j for j in range(v) if not ((x | y | h | p) >> j) & 1]
            count = k-1-len(left)
            def try_filler(filler):
                mask = _mask(filler)
                new = tuple(mask | b for b in bases)
                if any(b in used for b in new):
                    return False
                used.update(new)
                positive.extend(new[:2])
                negative.extend(new[2:])
                return True
            if not any(try_filler(rng.sample(free, count)) for _ in range(16)):
                if not any(try_filler(f) for f in combinations(free, count)):
                    raise ValueError("all admissible fillers were used at this finite size")
    audit(positive, negative, v)
    return tuple(positive), tuple(negative), maximum


def cyclic_start(m, seed):
    v = 4*m-1
    mask = _mask(Random(seed).sample(range(v), 2*m-1))
    full = (1 << v)-1
    return tuple(((mask << i) & full) | (mask >> (v-i)) for i in range(v))


def one_negative_product(a, b):
    """Replay the two-basis example on a product of two Sylvester row sets."""
    if any(x < 4 or x & (x-1) for x in (a, b)):
        raise ValueError("expected two powers of two at least four")
    n = a*b
    def character(row, col):
        return -1 if (row & col).bit_count() % 2 else 1
    def vector(function):
        return tuple(function(x, y) for x in range(a) for y in range(b))
    left = [vector(lambda x, y: (-1 if x == 0 else 1)*character(x, j))
            for j in range(a)]
    right = [vector(lambda x, y: (-1 if y == 0 else 1)*character(y, j))
             for j in range(b)]
    other = [vector(lambda x, y: character(x, j)*character(y, k))
             for j in range(1, a) for k in range(1, b)]
    def dot(x, y):
        return sum(p*q for p, q in zip(x, y, strict=True))
    for group in (left, right, other):
        assert all(dot(x, y) == 0 for x, y in combinations(group, 2))
    assert all(dot(x, y) for x in left for y in right)
    assert all(dot(x, y) == 0 for x in left+right for y in other)
    def block(word):
        signs = [x*y for x, y in zip(word, other[0], strict=True)]
        assert sum(signs) == 0
        return _mask(j for j, s in enumerate(signs[1:]) if s == signs[0])
    positive = tuple(map(block, left+right+other[1:]))
    negative = (block((1,)*n),)
    audit(positive, negative, n-1)
    return n+1-min(a, b)


if __name__ == "__main__":
    for m in (9, 16, 25, 40):
        positive, negative, maximum = correct(cyclic_start(m, seed=711), seed=317)
        print("v", 4*m-1, "initial defect", maximum, "positive", len(positive),
              "negative", len(negative))
    for a, b in ((4, 4), (4, 8), (8, 8)):
        print("one-negative order", a*b, "largest positive frame",
              one_negative_product(a, b))
