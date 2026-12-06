from itertools import product
from math import isqrt

import numpy as np

from theory.tests.test_odd_denominator_frames import left_matrix, odd_three_squares
from theory.tests.test_ternary_frame_descent import (
    denominator, identity, packet_change, right_imaginary, u0, v0,
)


q = np.array([[1, 0, 0, 0], [0, 0, -1, 0],
              [0, -1, 0, 0], [0, 0, 0, -1]], dtype=np.int64)
p = right_imaginary((1, 1, 1))
signs = left_matrix((1, 1, 1, 1)) @ q


def padding(z, e):
    return z*identity + e*right_imaginary((1, -1, 0))


def test_symmetric_quaternion_blocks_and_pure_power_padding():
    assert np.array_equal(signs, signs.T)
    assert signs.trace() == 0
    assert np.array_equal(signs @ signs, 4*identity)
    assert np.array_equal(p @ signs @ p.T, -3*signs)
    for a, b, c in product(range(3), repeat=3):
        x = (a, b, b, c)
        base = 2*left_matrix(x) @ q
        assert np.array_equal(base, base.T)
        assert base.trace() == 0
        assert np.array_equal(base @ base, 4*sum(u*u for u in x)*identity)
        assert np.array_equal(base @ signs + signs @ base, 4*sum(x)*identity)
        for z, e in product((1, 3), (0, 1)):
            r = padding(z, e)
            assert np.array_equal(r @ r.T, (z*z+2*e*e)*identity)
            assert np.all(r.sum(axis=1) % 2 == 1)
            assert np.array_equal(base @ r, r @ base)
            assert np.array_equal(signs @ r, r @ signs)


def test_three_square_coordinates_and_all_padding_residues():
    for u in range(1, 251, 2):
        choices = {a*a: a for a in range(1, isqrt(2*u)+1, 2)}
        for d, a in product(range(isqrt(2*u)//2+1), choices.values()):
            b = choices.get(2*u-4*d*d-a*a)
            if b is not None:
                a, b = max(a, b), min(a, b)
                x = ((a+b)//2, d, d, (a-b)//2)
                assert sum(j*j for j in x) == u
                assert u <= sum(x)**2 <= 4*u
                break
        else:
            raise AssertionError(f"missing three-square representation for {u}")
    for count in range(3, 15):
        for total in range(count+6, count+48, 2):
            nu = next(i for i in range(4) if (total-2*i-count) % 8 == 0)
            entries = list(odd_three_squares(total-2*nu-count+3)) + [1]*(count-3)
            assert sum(z*z for z in entries) + 2*nu == total


def test_one_joint_step_and_unilateral_heights_at_orders_76_and_152():
    m, height, x = 19, 27, (4, 1, 1, 1)
    assert height*sum(x) % 8 != m % 8
    n = 4*m
    source = np.vstack([np.kron(np.tile(v0, 3)[:, None], identity),
                        3*padding(3, 1), np.tile(3*identity, (6, 1))])
    base = np.kron(np.eye(m, dtype=np.int64), 2*left_matrix(x) @ q)
    assert np.array_equal(source.T @ source, height*sum(x)*identity)
    initial = height*base - source @ signs @ source.T
    change = 3*np.eye(n, dtype=np.int64)
    for start in range(0, 48, 16):
        change[start:start+16, start:start+16] = packet_change(p)
    raw = change @ initial @ change.T
    assert np.all(raw % 27 == 0)
    final = raw//27
    sylvester = np.array([[1, 1], [1, -1]], dtype=np.int64)
    for scale in (np.array([[1]], dtype=np.int64), sylvester):
        for num, h in ((initial, height), (final, height//3)):
            out = np.kron(num, scale)
            assert np.array_equal(out, out.T)
            assert out.trace() == 0
            assert np.all(out % 2 == 1)
            assert denominator(out, h) == h
            assert np.array_equal(out @ out, len(out)*h*h*np.eye(len(out), dtype=np.int64))
        for half in (change @ initial, initial @ change.T):
            assert denominator(np.kron(half, scale), 3*height) == height


def test_two_symmetric_steps_with_quaternion_padding():
    m, h, x, count = 151, 243, (2, 7, 7, 7), 9
    n = 4*m
    f = 2*left_matrix(x) @ q
    pads = [padding(z, e) for z, e in zip((5, 3, 3, 1, 1, 1, 1), (1, 1, 1, 0, 0, 0, 0))]
    first = np.zeros((64, 64), dtype=np.int64)
    second = np.kron(identity, packet_change(p))
    for j in range(4):
        idx = [4*(4*i+j)+a for i in range(4) for a in range(4)]
        first[np.ix_(idx, idx)] = packet_change(p)
    base = np.kron(np.eye(16, dtype=np.int64), f)
    three_t = np.zeros((4, 4), dtype=np.int64)
    three_t[0, 0] = -3
    three_t[1:, 1:] = 3*np.eye(3, dtype=np.int64)-2
    previous = None
    for j, word, axes, change in (
            (0, np.kron(v0, v0), np.eye(16, dtype=np.int64), np.eye(64, dtype=np.int64)),
            (1, np.kron(u0, v0), np.kron(three_t, identity), first),
            (2, np.kron(u0, u0), np.kron(three_t, three_t), second @ first)):
        height = h//3**j
        factor = np.vstack([np.kron(np.tile(word, count)[:, None], identity)]
                           + [3**(2-j)*r @ np.linalg.matrix_power(p.T, j) for r in pads])
        assert np.array_equal(factor.T @ factor, height*sum(x)*identity)
        if previous is not None:
            op = (first, second)[j-1]
            actual = np.vstack([op @ group for group in np.split(previous[:576], count)]
                               + [3*previous[576:]])
            assert np.array_equal(actual, 3*factor @ p)
        previous = factor
        active = np.kron(axes, f)
        assert np.array_equal(change @ base @ change.T, 3**j*active)
        num = -(-1)**j * (factor @ signs @ factor.T)
        assert np.count_nonzero(active, axis=1).max() <= 4 * 3**j
        assert np.sum(num * num) == (4 * sum(x) * height)**2
        for start in range(0, 576, 64):
            num[start:start+64, start:start+64] += height//3**j*active
        num[576:, 576:] += height*np.kron(np.eye(7, dtype=np.int64), f)
        assert np.array_equal(num, num.T)
        assert num.trace() == 0
        assert denominator(num, height) == height
        assert np.all(num % 2 == 1)
        selected = [0, 1, 31, 63, 95, 575, 576, 600, 603]
        assert np.array_equal(num[selected] @ num, n*height**2*np.eye(n, dtype=np.int64)[selected])


def test_spectral_stopping_after_a_diagonal_error():
    n = 64
    signs = np.array([[(-1)**((i & j).bit_count()) for j in range(n)] for i in range(n)])
    assert signs.trace() == 0
    assert np.array_equal(signs @ signs, n*np.eye(n, dtype=int))
    damaged = signs.copy()
    damaged[0, 0] = -1
    e = np.eye(n, dtype=int)[:, 0]
    column = signs @ e
    # On span(e, H e) the two new eigenvalues are -1 +/- sqrt(n-1).
    # The orthogonal complement keeps its original eigenvalues.
    assert np.array_equal(damaged @ e, column - 2*e)
    assert np.array_equal(damaged @ column, (n-2)*e)
    gram_error = damaged @ damaged - n*np.eye(n, dtype=int)
    assert np.sum(gram_error**2) == 8*(n-1) < 16*(n-2)
    for i in range(n):
        repaired = damaged.copy()
        repaired[i, i] *= -1
        assert np.array_equal(repaired @ repaired, n*np.eye(n, dtype=int)) == (i == 0)


def test_balanced_orbit_minimizer_for_a_principal_crop():
    order, d = 64, 4
    n = order - d
    source = np.array([[(-1)**((i & j).bit_count()) for j in range(order)]
                       for i in range(order)], dtype=np.int64)
    deleted, panel, crop = source[:d, :d], source[d:, :d], source[d:, d:]
    assert np.array_equal(deleted @ deleted, d*np.eye(d, dtype=int))
    assert np.array_equal(panel.T @ panel, n*np.eye(d, dtype=int))
    assert np.array_equal(crop @ panel, -panel @ deleted)
    # K=B/sqrt(60) and the optimal involution on its four columns is -D/2.
    # Multiplying the balanced orbit minimizer by scale/sqrt(n) gives integers.
    scale = 8*n
    correction = panel @ deleted @ panel.T
    scaled = n*crop - 3*correction
    assert scaled.trace() == 0
    assert np.array_equal(scaled, scaled.T)
    assert np.array_equal(scaled @ scaled, scale**2*np.eye(n, dtype=int))
    assert np.array_equal(np.sign(scaled), crop)
    assert np.max(np.abs(correction)) <= 8
    # Phi(D)=8; the trace pairing with the crop attains the stated maximum.
    assert np.sum(scaled * crop) == scale*((n-d)*8 + 8)
