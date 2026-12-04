"""Exact finite control of the paired-box isometry and its ordinary row zeros."""

from functools import reduce
from operator import xor
from random import Random

import numpy as np

from .scarpis_extension import paley_core


def sparse_control(prime=43, hash_bits=1, seed=11):
    """Use one pair of four-by-four boxes, with a dyadic third coordinate."""
    if prime % 8 != 3 or not 0 <= hash_bits <= 3:
        raise ValueError("the control uses p = 3 mod 8 and zero through three hash bits")
    core, _ = paley_core(prime)
    h = prime + 1
    main = np.ones((h, h), dtype=np.int64)
    main[:-1, :-1] = core[:, (-np.arange(prime)) % prime]
    q = 1 << hash_bits
    d = 32*q
    n = h+d
    main_mask = (1 << h) - 1
    tail_mask = ((1 << d) - 1) << h
    main_base = 1 << (h-1)
    tail_base = 1 << h
    e, f = main_mask, main_base | tail_base
    rng = Random(seed)
    plane_words = []
    images = []
    duals = []
    partner = []
    for b in range(2):
        for x in range(4):
            for y in range(4):
                for z in range(q):
                    partner.append(h+(((1-b)*16+4*y+x)*q+z))
    for i in range(h-2):
        label, hashed = i % 4, rng.randrange(q)
        plane = 0
        for j in range(d):
            side, cell = divmod(j, 16*q)
            _, yz = divmod(cell, 4*q)
            y, z = divmod(yz, q)
            bit = (label & y).bit_count()
            if side == 0:
                bit += (hashed & z).bit_count()
            if bit % 2:
                plane |= 1 << (h+j)
        plane_words.append(plane)
        duals.append((1 << i) | (1 << (h-2)))
        images.append(sum(1 << j for j in range(h) if main[i, j] < 0))

    def pair(a, b):
        return (a & b).bit_count() % 2

    def shear(word, inverse=False):
        # The duals have quadratic value one and mutual pairing one.
        # The upper triangular quadratic coefficient is transposed for the inverse.
        result, cumulative = word, 0
        indices = range(h-2) if inverse else reversed(range(h-2))
        for i in indices:
            alpha = pair(plane_words[i], word)
            cumulative ^= alpha
            if alpha:
                result ^= duals[i]
            if cumulative ^ pair(duals[i], word):
                result ^= plane_words[i]
        return result

    def middle(word):
        split = pair(word, main_mask)
        parts = word ^ (f if split else 0)
        left, right = parts & main_mask, parts & tail_mask
        eh, ed = bool(left & main_base), bool(right & tail_base)
        if eh:
            left ^= main_mask
        if ed:
            right ^= tail_mask
        left_image = reduce(xor, (v for v, z in zip(images, duals) if pair(z, left)), 0)
        right_image = sum(1 << dest for i, dest in enumerate(partner) if (right >> (h+i)) & 1)
        if right_image & tail_base:
            right_image ^= tail_mask
        return left_image ^ right_image ^ (e if eh != ed else 0) ^ (f if split else 0)

    roots = [main_base ^ (1 << i) for i in range(n)]
    image_rows = [shear(middle(shear(root, inverse=True))) for root in roots]
    matrix = np.array([[1-2*pair(v, w) for w in roots] for v in image_rows], dtype=np.int64)
    gram = matrix @ matrix.T
    defect = gram - n*np.eye(n, dtype=np.int64)
    if not (np.array_equal(matrix, matrix.T) and np.array_equal(matrix[:h, :h], main)
            and np.all(matrix[h-1] == 1) and np.all(defect % 8 == 0)):
        raise ArithmeticError("the isometry or its retained block failed")

    labels = np.arange(h-2) % 4
    different = labels[:, None] != labels[None, :]
    if np.any(gram[:h-2, :h-2][different]):
        raise ArithmeticError("distinct library labels lost orthogonality")
    return matrix, int(np.count_nonzero(np.triu(defect, 1)))


if __name__ == "__main__":
    for bits in range(3):
        matrix, bad = sparse_control(hash_bits=bits)
        n = len(matrix)
        print(f"Order {n}, {bad} nonorthogonal pairs out of {n*(n-1)//2} per axis")
