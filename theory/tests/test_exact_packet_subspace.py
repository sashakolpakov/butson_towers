"""Exact checks for integer quotients and their symmetric sign lifts."""

from math import isqrt

import numpy as np
import pytest
from sympy.solvers.diophantine.diophantine import sum_of_four_squares


def four_squares(n):
    return tuple(map(int, sum_of_four_squares(n)))


def quaternion_packet(m):
    a, b, c, d = four_squares(m)
    left = np.array([[a, -b, -c, -d], [b, a, -d, c],
                     [c, d, a, -b], [d, -c, b, a]], dtype=np.int64)
    zero = np.zeros_like(left)
    return np.block([[zero, left], [left.T, zero]])


def residual_packet(m):
    a = isqrt(m)-1
    c = m-a*a
    coordinates = [1, -1, 0, 0]
    for x in four_squares(7*c-1):
        coordinates.extend((x, -x))
    v = np.array(coordinates+[0, 0], dtype=np.int64)
    r = len(v)
    identity = np.eye(r, dtype=np.int64)
    ones = np.ones(r, dtype=np.int64)
    numerator = -a*r*identity+2*a+v[:, None]+v[None, :]
    initial = (numerator+r//2)//r
    marked = np.column_stack((ones, v))
    target = np.column_stack((a+v, c-a*v))
    errors = target-initial@marked
    inverse = np.column_stack((identity[:, 2], identity[:, 0]-identity[:, 2]))
    corrected = initial+errors@inverse.T+inverse@errors.T-inverse@(marked.T@errors)@inverse.T
    return corrected, marked, target


@pytest.mark.parametrize("m", [1, 2, 3, 4, 29, 42, 75, 256, 997, 32768, 99991])
def test_same_integer_quotient_preserves_both_marked_directions(m):
    k, marked, target = residual_packet(m)
    assert np.array_equal(k, k.T)
    assert np.array_equal(k@marked, target)
    assert np.array_equal(k@target, m*marked)
    assert np.max(np.abs(k)) < 2000*isqrt(m)
    regular = quaternion_packet(m)
    assert np.array_equal(regular@regular, m*np.eye(8, dtype=int))


def packet_widths(m, unused_pairs):
    k, _, _ = residual_packet(m)
    min_width = isqrt(m-1)+1
    h = max(min_width, int(np.abs(k).max()))
    h += (3*(unused_pairs//2)-h) % 4
    regular_width, residue = divmod(unused_pairs-14*h, 8)
    assert residue == 0 and regular_width >= min_width
    return h, regular_width


def pair_array(packets):
    count = sum(len(k)*width for k, width, _ in packets)
    array = np.zeros((count, count), dtype=np.int8)
    classes = []
    base = 0
    for k, width, one_class in packets:
        labels = np.arange(width)
        first = base
        for u, row in enumerate(k):
            for v, score in enumerate(row):
                for offset in range(abs(int(score))):
                    array[base+u*width+labels, base+v*width+(offset-labels)%width] = np.sign(score)
            if not one_class:
                classes.append((2*(base+u*width), 2*(base+(u+1)*width)))
        base += len(k)*width
        if one_class:
            classes.append((2*first, 2*base))
    return array, classes


def physical_signs(array):
    size = len(array)
    zero_diagonal = np.flatnonzero(np.diag(array) == 0)
    plus_needed = size//2-np.count_nonzero(np.diag(array) == 1)
    assert 0 <= plus_needed <= len(zero_diagonal)
    checker = np.array([[1, -1], [-1, 1]], dtype=np.int8)
    signs = np.kron(array, np.ones((2, 2), dtype=np.int8))
    signs += np.kron((array == 0).astype(np.int8), checker)
    for index in zero_diagonal[plus_needed:]:
        start = 2*index
        signs[start:start+2, start:start+2] *= -1
    return signs


@pytest.mark.parametrize("m", [225, 486])
def test_one_physical_square_has_every_claimed_class_direction_and_zero_trace(m):
    first_width = isqrt(m-1)+1
    h, b = packet_widths(m, 2*m-8*first_width)
    regular = quaternion_packet(m)
    last, _, _ = residual_packet(m)
    packets = [(regular, first_width, False), (last, h, True), (regular, b, False)]
    ternary, intervals = pair_array(packets)
    signs = physical_signs(ternary)
    n = 4*m
    assert signs.shape == (n, n)
    assert np.all(np.abs(signs) == 1)
    assert np.array_equal(signs, signs.T)
    assert np.trace(signs) == 0

    indicators = np.zeros((n, len(intervals)), dtype=np.int32)
    for j, (start, end) in enumerate(intervals):
        indicators[start:end, j] = 1
    assert np.all(indicators.sum(axis=1) == 1)
    class_sums = signs@indicators
    assert np.array_equal(signs@class_sums, n*indicators)
    assert np.array_equal(class_sums.T@class_sums, n*(indicators.T@indicators))
    assert np.any(signs[:, :8].astype(np.int32).T@signs[:, :8] != n*np.eye(8))


def walsh_square(order):
    return np.array([[(-1) ** ((i & j).bit_count()) for j in range(order)]
                     for i in range(order)], dtype=np.int64)


def signed_translation(order, shift, phase):
    result = np.zeros((order, order), dtype=np.int64)
    for i in range(order):
        result[i, i ^ shift] = (-1) ** ((phase & i).bit_count())
    return result


def complementary_dyadic_weights(order, weight):
    if weight == order:
        full = walsh_square(order)
        return full, np.zeros_like(full)
    if weight < order - weight:
        other, first = complementary_dyadic_weights(order, order - weight)
        return first, other
    if weight % 2 == 0:
        scale = weight & -weight
        first, other = complementary_dyadic_weights(order // scale, weight // scale)
        h = walsh_square(scale)
        return np.kron(first, h), np.kron(other, h)
    if order == 2:
        return np.eye(2, dtype=np.int64), np.array([[0, 1], [1, 0]], dtype=np.int64)

    top_bit = order // 2
    included = weight - 1
    # Taking adjacent binary differences of the pivot membership gives v.
    shift = top_bit | (included ^ (included >> 1)) & (top_bit - 1)
    first = np.eye(order, dtype=np.int64)
    other = first.copy()
    turn = np.array([[0, 1], [-1, 0]], dtype=np.int64)
    lower_size = 2
    while lower_size <= top_bit:
        upper = np.eye(order // (2 * lower_size), dtype=np.int64)
        generator = np.kron(upper, np.kron(turn, walsh_square(lower_size)))
        if included & lower_size:
            first += generator
        else:
            other += generator
        lower_size *= 2
    first = first @ signed_translation(order, shift, shift)
    other_shift = shift ^ 1
    other = other @ signed_translation(order, other_shift, other_shift ^ top_bit)
    return first, other


@pytest.mark.parametrize("order", [2, 4, 8, 16, 32, 64])
def test_all_weights_have_symmetric_complementary_dyadic_supports(order):
    identity = np.eye(order, dtype=np.int64)
    for weight in range(order + 1):
        first, other = complementary_dyadic_weights(order, weight)
        assert np.array_equal(first, first.T) and np.array_equal(other, other.T)
        assert np.all(np.abs(first) + np.abs(other) == 1)
        assert np.array_equal(first @ first, weight * identity)
        assert np.array_equal(other @ other, (order - weight) * identity)
        if order >= 4:
            assert first.trace() == other.trace() == 0
        if weight >= order - weight:
            assert not np.diag(other).any()


@pytest.mark.parametrize("m", [5, 6, 7, 8, 9, 11, 15, 30, 47])
def test_chosen_physical_pair_is_clean_alongside_the_exact_pair_indicators(m):
    r = 1 << (m - 1).bit_length()
    k = 2*m - r
    w, c = complementary_dyadic_weights(r, m)
    selected = r//2
    alternating = np.tile([1, -1], k//2)
    crossings = np.tile(alternating, (r, 1))
    crossings[selected] = 1
    for j, row in enumerate(np.flatnonzero(c[:, selected])):
        crossings[row] = (-1)**j * c[row, selected] * alternating

    checker = np.array([[1, -1], [-1, 1]])
    tail_a = np.zeros((k, k), dtype=np.int64)
    tail_b = np.tile(checker, (k//2, k//2))
    for index in range(k//2):
        block = slice(2*index, 2*index+2)
        if (r-m) % 2:
            tail_a[block, block] = [[0, 1], [1, 0]]
            tail_b[block, block] = [[-1, 0], [0, 1]]
        elif index < k//4:
            tail_b[block, block] *= -1
    zero = np.zeros_like(crossings)
    a = np.block([[w, zero], [zero.T, tail_a]])
    b = np.block([[c, crossings], [crossings.T, tail_b]])
    z = np.kron(a, np.ones((2, 2), dtype=int)) + np.kron(b, checker)
    assert np.array_equal(z, z.T) and np.trace(z) == 0
    assert np.all(np.abs(z) == 1)

    error = z @ z.T - 4*m*np.eye(4*m, dtype=int)
    assert not np.any(error[:, :2*r:2] + error[:, 1:2*r:2])
    assert not np.any(error[:, 2*selected:2*selected+2])
    if m % 2:
        assert np.sum(np.all(error[:, :2*r] == 0, axis=0)) == 2


def common_symmetric_walsh_and_weight(order, weight):
    turn = np.array([[0, 1], [-1, 0]], dtype=np.int64)
    right = np.kron(turn, np.kron(np.eye(order//4, dtype=np.int64), turn))
    full = walsh_square(order) @ right
    if weight == order:
        return full, full
    raw = (weight % 2) * np.eye(order, dtype=np.int64)
    lower = 2
    while lower < order:
        if weight & lower:
            top = np.eye(order // (2 * lower), dtype=np.int64)
            raw += np.kron(top, np.kron(turn, walsh_square(lower)))
        lower *= 2
    return full, raw @ right


def twelve_factor_bridge(q, excess):
    vector = np.array([1, 1, 1+1j])
    hermitian = 2*np.eye(3) - np.outer(vector, vector.conjugate())
    real, imag = hermitian.real.astype(int), hermitian.imag.astype(int)
    left = np.block([[real, -imag], [imag, real]])
    zero = np.zeros((3, 3), dtype=int)
    identity = np.eye(3, dtype=int)
    complex_structure = np.block([[zero, -identity], [identity, zero]])
    eight = np.kron(walsh_square(2), left)
    one = np.kron([[0, 1], [-1, 0]], complex_structure)
    assert np.all(eight*one == 0) and np.all(eight@one == -one@eight)
    full, auxiliary = common_symmetric_walsh_and_weight(q, excess)
    assert np.array_equal(full @ auxiliary, auxiliary @ full)
    return np.kron(eight, full) + np.kron(one, auxiliary)


@pytest.mark.parametrize("q", [4, 8, 16])
def test_symmetric_bridge_supports_every_excess_in_its_interval(q):
    identity = np.eye(12*q, dtype=np.int64)
    for excess in range(q+1):
        bridge = twelve_factor_bridge(q, excess)
        assert np.max(np.abs(bridge)) == 1
        assert np.array_equal(bridge, bridge.T) and bridge.trace() == 0
        assert np.array_equal(bridge @ bridge, (8*q+excess)*identity)


@pytest.mark.parametrize(("m", "two_site_classes"), [(256, 384), (192, 256)])
def test_full_sign_partition_with_over_one_quarter_two_site_classes(m, two_site_classes):
    power = 1 << (m.bit_length() - 1)
    if m - power <= power//8:
        prefix = twelve_factor_bridge(power//8, m - power)
    else:
        prefix, _ = complementary_dyadic_weights(2*power, m)
    # In both cases the 128 remaining pairs fit eight groups of sixteen.
    array, classes = pair_array([(prefix, 1, False),
                                 (quaternion_packet(m), 16, False)])
    square = physical_signs(array).astype(np.int32)
    assert np.array_equal(square, square.T) and np.trace(square) == 0
    assert np.all(np.abs(square) == 1)
    assert sum(end-start == 2 for start, end in classes) == two_site_classes > m
    indicators = np.zeros((4*m, len(classes)), dtype=np.int32)
    for j, (start, end) in enumerate(classes):
        indicators[start:end, j] = 1
    assert np.all(indicators.sum(axis=1) == 1)
    assert np.array_equal(square @ (square @ indicators), 4*m*indicators)


def test_two_matching_reconstruction_detects_the_full_gram_error():
    # On four pair sites take two copies of the order-two Walsh matrix.
    # The sum direction of each physical pair is exact. The unweighted
    # cross-block checkerboards give a nonzero error on their differences.
    ternary = np.kron(np.eye(2, dtype=np.int64), walsh_square(2))
    signs = physical_signs(ternary).astype(np.int64)
    n = len(signs)
    p = n // 2
    defect = signs.T @ signs - n * np.eye(n, dtype=np.int64)
    first = np.repeat(np.eye(p, dtype=np.int64), 2, axis=0)
    np.testing.assert_array_equal(defect @ first, 0)
    second = np.zeros_like(first)
    for j in range(p):
        second[2*j+1, j] = second[2*((j+1) % p), j] = 1
    compressed = second.T @ defect @ second
    assert np.any(defect) and np.any(compressed)
    for a in range(p):
        for b in range(a+1, p):
            assert compressed[a:b, a:b].sum() == -2 * defect[2*a, 2*b]


def test_symmetric_tensor_substitution_gives_every_weight_in_its_range():
    # The octonion multiplication table supplies an explicit order-eight
    # design. Group two pairs of variables to obtain Robinson's type
    # (1,1,1,1,2,2), and reserve three of the unit coefficients.
    multiplication = np.zeros((8, 8, 8), dtype=np.int64)
    multiplication[0] = np.eye(8, dtype=np.int64)
    for i in range(1, 8):
        multiplication[i, i, 0] = 1
        multiplication[i, 0, i] = -1
    for i, j, k in [(1,2,3), (1,4,5), (1,7,6), (2,4,6),
                    (2,5,7), (3,4,7), (3,6,5)]:
        for left, right, result in [(i,j,k), (j,k,i), (k,i,j)]:
            multiplication[left, result, right] = 1
            multiplication[right, result, left] = -1
    reversal = multiplication[1] @ multiplication[2] @ multiplication[3]
    low_pair = (multiplication[4] + multiplication[5]) @ reversal
    high_pair = (multiplication[6] + multiplication[7]) @ reversal
    terms = [np.kron(reversal, np.eye(2, dtype=np.int64)),
             np.kron(low_pair, np.eye(2, dtype=np.int64)),
             np.kron(high_pair, walsh_square(2))]
    for weight in range(8):
        matrix = sum((weight >> j & 1) * term for j, term in enumerate(terms))
        np.testing.assert_array_equal(matrix, matrix.T)
        assert np.max(np.abs(matrix)) <= 1 and np.trace(matrix) == 0
        np.testing.assert_array_equal(matrix @ matrix, weight * np.eye(16, dtype=np.int64))


def test_weight_intervals_have_no_omitted_residues():
    for r in (16, 32, 64, 128, 256):
        for a in range(2, r//4 + 1):
            cutoff = 1 << (2*a - 1).bit_length()
            high_sums = {0}
            weight = 2
            while weight <= r//4:
                for _ in range(1 if weight < cutoff else 2):
                    high_sums |= {s+weight for s in high_sums}
                weight *= 2
            assert high_sums == set(range(0, r-cutoff-1, 2))
            realized = {a*u+v for u in high_sums for v in range(cutoff)}
            assert realized == set(range(a*(r-cutoff-2)+cutoff))

def full_matching_half_sums(m, y, tail_labels):
    r = len(y)
    k = 2*m-2*r
    assert len(tail_labels) == k and len(set(tail_labels)) == k
    ell = m % 2
    h2 = walsh_square(2)
    v = h2[:, 1]
    w = ell*np.eye(2*r, dtype=int)+np.kron(y, h2)
    f = np.zeros((4*m, 2*m), dtype=np.int64)
    u = np.zeros_like(f)
    for i in range(r):
        for w_index, phase in enumerate(v):
            regular_row = 2*(2*i+w_index)
            old = w[2*i+w_index]
            new = y[i, tail_labels]*phase
            for offset, sigma in enumerate((1, -1)):
                row = regular_row+offset
                f[row, :2*r] = old
                f[row, 2*r:] = sigma*new
                u[row, :2*r] = sigma*(1-abs(old))
                u[row, 2*r:] = sigma*(1-abs(new))
    for h_index, h in enumerate(tail_labels):
        tail_row = 4*r+2*h_index
        old_means = -np.kron(y[h], v)
        for offset, sigma in enumerate((1, -1)):
            row = tail_row+offset
            f[row, 2*r+h_index] = ell
            u[row, :2*r] = old_means+sigma*(1-abs(old_means))
            u[row, 2*r:] = sigma*(1-abs(f[row, 2*r:]))
    return f, u


def skew_weight_at_dyadic_order(order, weight):
    result = np.zeros((order, order), dtype=int)
    turn = np.array([[0, 1], [-1, 0]], dtype=int)
    size = 1
    while size < order:
        if weight & size:
            generator = np.kron(turn, walsh_square(size))
            result += np.kron(np.eye(order//(2*size), dtype=int), generator)
        size *= 2
    return result


def skew_weight_twelve_at_order_twenty_four():
    p = 11
    residues = {x*x % p for x in range(1, p)}
    paley = np.ones((p+1, p+1), dtype=int)
    for i in range(p):
        for j in range(p):
            paley[i+1, j+1] = 1 if (j-i) % p in residues else -1
    zero = np.zeros_like(paley)
    return np.block([[zero, paley], [-paley.T, zero]])


@pytest.mark.parametrize("r,m", [(8, 8), (8, 9), (8, 11), (8, 12),
                                  (16, 17), (16, 22), (16, 23), (16, 24),
                                  (24, 24), (24, 25)])
def test_complete_column_matching_on_a_sign_square(r, m):
    q = m//2
    y = skew_weight_twelve_at_order_twenty_four() if r == 24 else skew_weight_at_dyadic_order(r, q)
    assert np.array_equal(y.T, -y)
    assert np.array_equal(y.T@y, q*np.eye(r, dtype=int))
    k = 2*(m-r)
    labels = list(range(r-1, r-k-1, -1))
    f, u = full_matching_half_sums(m, y, labels)
    assert np.all(abs(f)+abs(u) == 1)
    assert np.array_equal(f.T@f, (2*m)*np.eye(2*m, dtype=int))
    assert not (f.T@u).any()

    h = np.empty((4*m, 4*m), dtype=np.int64)
    h[:, ::2] = f+u
    h[:, 1::2] = f-u
    assert np.all(abs(h) == 1)
    indicators = np.repeat(np.eye(2*m, dtype=int), 2, axis=0)
    assert np.array_equal(h.T@(h@indicators), 4*m*indicators)
    assert np.array_equal(h@(h.T@indicators), 4*m*indicators)
    tail_images = h.T @ indicators[:, 2*r:]
    np.testing.assert_array_equal(h.T @ (h @ tail_images), 4*m*tail_images)
    # All pair indicators have zero difference here. This exact minor
    # certifies k additional independent directions at the same Gram scale.
    contrasts = tail_images[:4*r:2] - tail_images[1:4*r:2]
    np.testing.assert_array_equal(contrasts.T @ contrasts, 32*q*np.eye(k, dtype=int))
    if k and q % 2:
        parities = abs(f).sum(axis=1) % 2
        assert set(parities.tolist()) == {0, 1}
        assert not np.array_equal(h.T@h, 4*m*np.eye(4*m))

@pytest.mark.parametrize("m,r,scale", [(9, 8, 1), (11, 8, 2),
                                       (17, 16, 1), (25, 24, 1)])
def test_invertible_matching_with_fixed_half_sums_and_sylvester_product(m, r, scale):
    from sympy import Matrix
    from sympy.polys.matrices import DomainMatrix

    y = skew_weight_twelve_at_order_twenty_four() if r == 24 else skew_weight_at_dyadic_order(r, m//2)
    labels = list(range(2*(m-r)))
    f, u = full_matching_half_sums(m, y, labels)
    assert np.all(abs(f)+abs(u) == 1) and not (f.T@u).any()
    source = np.empty((4*m, 4*m), dtype=np.int64)
    source[:, ::2] = f+u
    source[:, 1::2] = f-u
    h = np.kron(source, walsh_square(scale))
    assert np.all(abs(h) == 1)
    assert DomainMatrix.from_Matrix(Matrix(h)).det() != 0
    old_pairs = np.repeat(np.eye(2*m, dtype=int), 2, axis=0)
    pairs = np.kron(old_pairs, np.eye(scale, dtype=int))
    assert np.array_equal(h.T@(h@pairs), len(h)*pairs)
    assert np.array_equal(h@(h.T@pairs), len(h)*pairs)


def test_primitive_order_twelve_half_sums_complete_by_independent_sign_tests():
    from itertools import product

    from sympy import Matrix

    from theory.code.scarpis_extension import paley_core

    core, _ = paley_core(11)
    witness = np.ones((12, 12), dtype=np.int64)
    witness[1:, 1:] = core
    witness[:, 0] *= -1
    f = (witness[:, ::2] + witness[:, 1::2]) // 2
    identity = np.eye(6, dtype=np.int64)
    np.testing.assert_array_equal(f.T @ f, 6 * identity)
    assert Matrix(f[[0, 1, 2, 3, 4, 8]]).det() == -1

    # Recover each difference using only F, with one sign fixed for orientation.
    # Other columns' differences do not enter the individual searches.
    u = np.zeros_like(f)
    for j, column in enumerate(f.T):
        sites = np.flatnonzero(column == 0)
        assert len(sites) == 6
        solutions = []
        for rest in product((-1, 1), repeat=len(sites) - 1):
            signs = np.array((1, *rest), dtype=np.int64)
            if not (f[sites].T @ signs).any():
                solutions.append(signs)
        assert len(solutions) == 1
        u[sites, j] = solutions[0]

    np.testing.assert_array_equal(f.T @ u, 0)
    np.testing.assert_array_equal(u.T @ u, 6 * identity)
    recovered = np.column_stack((f + u, f - u))
    assert np.all(np.abs(recovered) == 1)
    np.testing.assert_array_equal(recovered.T @ recovered, 12 * np.eye(12, dtype=int))
