from itertools import product
from math import gcd

import numpy as np

from theory.tests.test_odd_denominator_frames import left_matrix


identity = np.eye(4, dtype=np.int64)
v0 = np.array([3, 1, 1, 1], dtype=np.int64)
u0 = np.array([1, -1, -1, -1], dtype=np.int64)
g = left_matrix([1, 1, 1, 1])


def right_imaginary(signs):
    conjugation = np.diag([1, -1, -1, -1])
    return conjugation @ left_matrix([0, *[-x for x in signs]]) @ conjugation


def packet_change(p):
    v = np.kron(v0[:, None], identity)
    t = np.kron(u0[:, None], p)
    difference = v - t
    gram = difference @ difference.T
    assert np.all(gram % 4 == 0)
    return 3*np.eye(16, dtype=np.int64) - gram//4


def denominator(numerator, h):
    return h // gcd(h, int(np.gcd.reduce(numerator.reshape(-1))))


def test_local_action_for_all_eight_imaginary_quaternions():
    v = np.kron(v0[:, None], identity)
    for signs in product((-1, 1), repeat=3):
        p = right_imaginary(signs)
        assert np.array_equal(p @ g @ p.T, 3*g)
        change = packet_change(p)
        target = np.kron(u0[:, None], p)
        assert np.array_equal(change @ v, 3*target)
        assert np.array_equal(change @ change.T, 9*np.eye(16, dtype=np.int64))
        for coeff in [(2, -3, 4, 5), (1, 1, 1, 1)]:
            base = np.kron(identity, left_matrix(coeff))
            assert np.array_equal(change @ base, base @ change)


def test_joint_ternary_drop_with_both_unilateral_heights_unchanged():
    x, m, h = (1, 2, 2, 4), 25, 9
    n = 4*m
    p = right_imaginary((1, 1, 1))
    v = np.concatenate((np.tile(v0, 6), [3]))
    assert v @ v == h*sum(x) < 9*m
    source = np.kron(v[:, None], identity)
    target = np.vstack((np.kron(np.tile(u0, 6)[:, None], identity), p.T))
    change = 3*np.eye(n, dtype=np.int64)
    for start in range(0, 96, 16):
        change[start:start+16, start:start+16] = packet_change(p)
    base = np.kron(np.eye(m, dtype=np.int64), 2*left_matrix(x))
    initial = h*base - source @ g @ source.T
    final = (h//3)*base - target @ g @ target.T
    assert np.array_equal(change @ initial @ change.T, 27*final)
    for matrix, divisor in [(initial, h), (final, h//3)]:
        assert np.all(matrix % 2 == 1)
        assert denominator(matrix, divisor) == divisor
        gram = n*divisor**2*np.eye(n, dtype=np.int64)
        assert np.array_equal(matrix @ matrix.T, gram)
        assert np.array_equal(matrix.T @ matrix, gram)
    assert denominator(change @ initial, 3*h) == h
    assert denominator(initial @ change.T, 3*h) == h


def test_two_noncommuting_steps_with_a_remainder_at_order_604():
    x, m, h = (2, 7, 7, 7), 151, 81
    count, remainder = 9, 7
    n = 4*m
    p, q = right_imaginary((1, 1, 1)), right_imaginary((1, 1, -1))
    assert not np.array_equal(p @ q, q @ p)
    first = np.zeros((64, 64), dtype=np.int64)
    second = np.kron(identity, packet_change(q))
    for j in range(4):
        indices = [4*(4*i+j)+a for i in range(4) for a in range(4)]
        first[np.ix_(indices, indices)] = packet_change(p)
    assert not np.array_equal(first @ second, second @ first)

    scalars = [np.kron(v0, v0), np.kron(u0, v0), np.kron(u0, u0)]
    rem = [9*identity, 3*p.T, p.T @ q.T]
    factors = []
    for j, (word, pad) in enumerate(zip(scalars, rem)):
        repeated = np.kron(np.tile(word, count)[:, None], identity)
        factor = np.vstack((repeated, np.tile(pad, (remainder, 1))))
        height = h // 3**j
        assert factor.shape == (n, 4)
        assert np.all(factor.sum(axis=1) % 2 == 1)
        assert np.array_equal(factor.T @ factor, height*sum(x)*identity)
        factors.append(factor)

    base = np.kron(np.eye(m, dtype=np.int64), 2*left_matrix(x))
    for j, (change, unit) in enumerate([(first, p), (second, q)]):
        v, after = factors[j:j+2]
        transformed = np.vstack([change @ block for block in np.split(v[:64*count], count)]
                                + [3*v[64*count:]])
        assert np.array_equal(transformed, 3*after @ unit)
        assert np.any((after @ unit @ g @ v.T) % 3)
        assert np.any((v @ g @ unit.T @ after.T) % 3)

    for j, factor in enumerate(factors):
        height = h // 3**j
        numerator = height*base - factor @ g @ factor.T
        assert np.all(numerator % 2 == 1)
        assert denominator(numerator, height) == height
        selected = [0, 1, 17, 63, 64, 575, 576, 600, 603]
        wanted = n*height**2*np.eye(n, dtype=np.int64)[selected]
        assert np.array_equal(numerator[selected] @ numerator.T, wanted)
        assert np.array_equal(numerator[:, selected].T @ numerator, wanted)


def test_transported_even_base_and_negative_elementary_exponents():
    from sympy import Matrix, ZZ
    from sympy.matrices.normalforms import smith_normal_form

    x = (7, 2, 7, 7)
    c = sum(x[1:])
    p = left_matrix((0, 1, 1, 1))
    assert c % 3 != 0
    first = np.zeros((64, 64), dtype=np.int64)
    for j in range(4):
        indices = [4*(4*i+j)+a for i in range(4) for a in range(4)]
        first[np.ix_(indices, indices)] = packet_change(p)
    second = np.kron(identity, packet_change(p))
    total = second @ first
    base = np.kron(np.eye(16, dtype=np.int64), 2*left_matrix(x))
    three_parallel = left_matrix((3*x[0], c, c, c))
    three_perpendicular = 3*left_matrix(x)-three_parallel
    three_t = np.zeros((4, 4), dtype=np.int64)
    three_t[0, 0] = -3
    three_t[1:, 1:] = 3*np.eye(3, dtype=np.int64)-2
    for j, change, scalar in [(1, first, np.kron(three_t, identity)),
                              (2, total, np.kron(three_t, three_t))]:
        numerator = 2*(3**j*np.kron(np.eye(16, dtype=np.int64), three_parallel)
                       + np.kron(scalar, three_perpendicular))
        observed = change @ base @ change.T
        assert np.array_equal(observed, 3**(j-1)*numerator)
        assert denominator(numerator, 3**(j+1)) == 3**(j+1)

    # The finite matrix whose image is counted in (5), with denominator nine.
    tracking_block = np.kron(np.kron(three_t, three_t), three_perpendicular)
    smith = smith_normal_form(Matrix(tracking_block), domain=ZZ)
    assert sum(bool(int(smith[i, i]) % 9) for i in range(64)) == 12

    m, h, stages = 151, 729, 2
    w = np.array([13, 3, 3, 1, 1, 1, 1], dtype=np.int64)
    assert 9*12**stages + 9**stages*(w @ w) == h*sum(x)
    factors = []
    for j, word, right_pad in [
            (0, np.kron(v0, v0), 9*identity),
            (1, np.kron(u0, v0), 3*p.T),
            (2, np.kron(u0, u0), p.T @ p.T)]:
        repeated = np.kron(np.tile(word, 9)[:, None], identity)
        padding = np.vstack([int(value)*right_pad for value in w])
        factors.append(np.vstack([repeated, padding]))
    n = 4*m
    for j, (change, divisor) in enumerate([(np.eye(64, dtype=np.int64), 1),
                                             (first, 3), (total, 9)]):
        height = h//3**j
        active_base = change @ base @ change.T
        assert np.all((height*active_base) % divisor**2 == 0)
        base_at_height = np.zeros((n, n), dtype=np.int64)
        for start in range(0, 576, 64):
            base_at_height[start:start+64, start:start+64] = height*active_base//divisor**2
        base_at_height[576:, 576:] = np.kron(np.eye(7, dtype=np.int64), 2*height*left_matrix(x))
        numerator = base_at_height - factors[j] @ g @ factors[j].T
        assert denominator(numerator, height) == height
        assert np.all(numerator % 2 == 1)
        selected = [0, 7, 22, 63, 71, 575, 576, 603]
        target = n*height**2*np.eye(n, dtype=np.int64)[selected]
        assert np.array_equal(numerator[selected] @ numerator.T, target)
        assert np.array_equal(numerator[:, selected].T @ numerator, target)
