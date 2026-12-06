import numpy as np
import pytest

from search.code.dyadic_partial_lift import sylvester
from theory.code.dyadic_modular_orders import symmetric_paley


def field_powers(q):
    # For the prime controls 3 and 7, T² + 1 is irreducible over F_q.
    for a, b in np.ndindex(q, q):
        powers = []
        x, y = 1, 0
        for _ in range(q*q - 1):
            powers.append((x, y))
            x, y = (a*x - b*y) % q, (a*y + b*x) % q
            if (x, y) == (1, 0):
                break
        if len(set(powers)) == q*q - 1 and (x, y) == (1, 0):
            return powers
    raise AssertionError("no primitive field element")


def cyclotomic_donors(q):
    e = (q + 1) & -(q + 1)
    lines_per_class = (q + 1) // e
    beta = (q - lines_per_class) // 2
    lines = [j for j in range(q + 1) if j % e][:beta]
    exponents = [j for j in range(q*q - 1)
                 if j % (2*e) == 0 or j % (q + 1) in lines]
    powers = field_powers(q)
    words = np.ones((e, q, q), dtype=np.int8)
    for r in range(e):
        for j in exponents:
            words[(r,) + powers[(r+j) % len(powers)]] = -1
    assert np.all(words.sum(axis=(1, 2)) == q)
    for lag in np.ndindex(q, q):
        shifted = np.roll(words, lag, axis=(1, 2))
        assert (words * shifted).sum() == (0 if any(lag) else e*q*q)
    points = np.array(list(np.ndindex(q, q)))
    differences = (points[None, :, :] - points[:, None, :]) % q
    donors = words[:, differences[:, :, 0], differences[:, :, 1]]
    inversion = (-points[:, 0] % q) * q + (-points[:, 1] % q)
    return donors, inversion


def conjugate(symbols, e):
    # Symbols 1,...,e label donors; e+1,...,2e label their transposes.
    return np.sign(symbols) * (1 + (abs(symbols) - 1 + e) % (2*e))


def reduced_array(q):
    donors, inversion = cyclotomic_donors(q)
    e = len(donors)
    codes = np.array([[1]])
    for i in range(2, e + 1):
        diagonal = np.eye(len(codes), dtype=int)
        codes = np.block([[codes, i*diagonal],
                          [-(e+i)*diagonal, conjugate(codes.T, e)]])

    d = len(codes) // 2
    flip = 2*d - 1
    odd_bits = sum(1 << j for j in range(0, e - 1, 2))
    signs = np.array([(-1)**((x & odd_bits).bit_count()) for x in range(2*d)])
    mate = np.arange(2*d) ^ flip
    assert np.all(signs[mate] == signs)
    assert np.array_equal(codes[np.ix_(mate, mate)],
                          signs[:, None] * signs * conjugate(codes, e))

    size = q*q
    blocks = np.zeros((d, d, size, size), dtype=np.int8)
    for x in range(d):
        for y in np.flatnonzero(codes[x]):
            symbol = codes[x, y]
            idx = abs(symbol) - 1
            block = donors[idx % e]
            if idx >= e:
                block = block.T
            block = np.sign(symbol) * block
            target = y
            if y >= d:
                target = y ^ flip
                block = signs[target] * block[:, inversion]
            assert not blocks[x, target].any()
            blocks[x, target] = block

    colours = []
    for x in range(2*d):
        colour = 0
        for j in range(e - 1):
            if (x >> j) & 1:
                colour ^= j + 1
        colours.append(colour)
    assert all(colours[x] == colours[x ^ flip] for x in range(d))
    return blocks, np.array(colours[:d])


def check_reduced_gram(blocks, colours):
    d, _, size, _ = blocks.shape
    support = blocks[:, :, 0, 0] != 0
    e = max(colours) + 1
    for colour in range(e):
        assert np.all(support[:, colours == colour].sum(axis=1) == 1)
        assert np.all(support[colours == colour, :].sum(axis=0) == 1)
    # Compute every block of the row Gram directly in physical coordinates.
    # The sum contains at most e products of size-by-size sign matrices.
    wide = blocks.astype(np.int32)
    diagonal = e * size * np.eye(size, dtype=np.int32)
    for x in range(d):
        for y in range(x + 1):
            gram = np.zeros_like(diagonal)
            for j in np.flatnonzero(support[x] & support[y]):
                gram += wide[x, j] @ wide[y, j].T
            if x == y:
                assert np.array_equal(gram, diagonal)
            else:
                assert not gram.any()


def fill(blocks, colours, donor, b=1, copies=1):
    d, _, size, _ = blocks.shape
    width = copies*d*b
    new_colours = np.tile(np.repeat(colours, b), copies)
    groups = [np.flatnonzero(new_colours == c) for c in range(max(colours) + 1)]
    output = np.empty((width, width, size, size), dtype=np.int8)
    for new_x in range(width):
        copy, rem = divmod(new_x, d*b)
        old_x, tail = divmod(rem, b)
        for old_y in np.flatnonzero(blocks[old_x, :, 0, 0]):
            indices = groups[colours[old_y]]
            middle = (copy*d + old_y)*b + tail
            pos = np.searchsorted(indices, middle)
            assert indices[pos] == middle and len(indices) == len(donor)
            output[new_x, indices] = donor[pos, :, None, None] * blocks[old_x, old_y]
    return output.transpose(0, 2, 1, 3).reshape(width*size, width*size)


def check_sign_gram(matrix):
    assert np.all(abs(matrix) == 1)
    rows = [int.from_bytes(bits, "little") for bits in np.packbits(matrix < 0, axis=1)]
    half = len(rows) // 2
    for i, row in enumerate(rows):
        assert all((row ^ rows[j]).bit_count() == half for j in range(i))


@pytest.mark.parametrize("q, width", [(3, 4), (7, 64)])
def test_field_family_and_complete_reduced_gram(q, width):
    blocks, colours = reduced_array(q)
    assert len(blocks) == width
    check_reduced_gram(blocks, colours)


def test_completed_tail_with_a_nontrivial_odd_part():
    blocks, colours = reduced_array(3)
    donor = np.array([[2*((row >> j) & 1) - 1 for j in range(12)]
                      for row in symmetric_paley(11)], dtype=np.int8)
    matrix = fill(blocks, colours, donor, b=3, copies=4)
    assert matrix.shape == (432, 432)
    check_sign_gram(matrix)
    check_sign_gram(matrix.T)


def test_order_3136_full_four_variable_design():
    blocks, colours = reduced_array(7)
    quaternion = np.array([[1, 2, 3, 4], [-2, 1, -4, 3],
                           [-3, 4, 1, -2], [-4, -3, 2, 1]])
    donor = np.kron(sylvester(2), quaternion)
    # Certify all formal Gram coefficients of the filling matrix.
    coeffs = [np.where(abs(donor) == i, np.sign(donor), 0) for i in range(1, 5)]
    for i, a in enumerate(coeffs):
        assert np.array_equal(a.T @ a, 2*np.eye(8, dtype=int))
        for b in coeffs[:i]:
            assert not np.any(a.T @ b + b.T @ a)
    design = fill(blocks, colours, donor)
    assert design.shape == (3136, 3136)
    for i in range(1, 5):
        locations = abs(design) == i
        assert np.all(locations.sum(axis=0) == 784)
        assert np.all(locations.sum(axis=1) == 784)
    # A separate entrywise Hamming check uses a nonconstant sign substitution.
    matrix = np.sign(design) * np.where(abs(design) == 3, -1, 1).astype(np.int8)
    check_sign_gram(matrix)
