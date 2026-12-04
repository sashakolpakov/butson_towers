import unittest
from itertools import combinations
from math import prod

import numpy as np

from theory.code import symmetric_hadamard_orders as symmetric
from theory.code import yang_complementary_orders as yang


# The three columns of the 4-by-4 Walsh matrix are mutually orthogonal.
# This gives four jointly complementary rows. No two form a Golay pair.
CROPPED_WALSH = ((1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1))


def aperiodic_norm(words):
    return sum(np.convolve(row, row[::-1]) for row in words)


class YangOrderTests(unittest.TestCase):
    def assert_constant_norm(self, words, scale):
        n = len(words[0])
        expected = np.zeros(2*n - 1, dtype=int)
        expected[n-1] = scale
        np.testing.assert_array_equal(aperiodic_norm(words), expected)

    def test_yang_normal_multiplier_on_unrestricted_right_input(self):
        self.assert_constant_norm(CROPPED_WALSH, 4 * 3)
        self.assertTrue(all(np.any(aperiodic_norm(pair)[:2]) for pair in combinations(CROPPED_WALSH, 2)))
        words = CROPPED_WALSH
        for g in (10, 1):
            p, q = symmetric.golay_pair(g)
            # Golay equivalence permits independent reversals and negations.
            pair = (tuple(-x for x in q[::-1]), p)
            length = (4*g+2) * len(words[0])
            ternary = yang.yang_t_sequences(words, pair)
            self.assertEqual(len(ternary[0]), length)
            np.testing.assert_array_equal(np.abs(ternary).sum(axis=0), np.ones(length))
            self.assert_constant_norm(ternary, length)
            words = yang.to_binary(ternary)
            self.assertEqual(set(np.ravel(words)), {-1, 1})
            self.assert_constant_norm(words, 4 * length)

    def test_cyclic_amalgamation_allows_cross_pair_cancellation(self):
        for extra in (False, True):
            channels = yang.cyclic_channels([CROPPED_WALSH, CROPPED_WALSH], extra)
            n = len(channels[0])
            self.assertEqual(n, 2*(1 + 4*6 + 2*extra))
            self.assertTrue(all(all(bool(x) == bool(row[-j]) for j, x in enumerate(row)) for row in channels))
            arr = np.array(channels)
            np.testing.assert_array_equal(abs(arr).sum(axis=0), np.ones(n))
            self.assertEqual([int((arr * np.roll(arr, lag, axis=1)).sum()) for lag in range(n)],
                             [n] + [0]*(n-1))
            words = symmetric.blocks(channels)
            self.assertEqual(symmetric.check_gram(words), n * 16**len(words[0][1]))

    def test_integer_recipe_uses_only_unspent_golay_factors(self):
        # Reconstruct the initial smooth stock independently from the returned factors.
        for bound in (*range(1, 180), 10**12 - 39, 2**1024 - 12345):
            r = yang.approximate_length(bound)
            stock = (2**r.twos * 10**r.tens) * prod(4*g for g in r.yang_factors)
            self.assertTrue(stock <= r.length <= bound < 2*stock)
            b = 0
            while 10**(2*b + 2) <= bound:
                b += 1
            self.assertEqual(stock, 10**b << ((bound // 10**b).bit_length()-1))
            for g in r.yang_factors:
                while g % 10 == 0:
                    g //= 10
                self.assertEqual(g & (g-1), 0)
        self.assertEqual(yang.approximate_length(6).yang_factors, (1,))
        for total in range(1, 80):
            parts = yang.decompose(total)
            self.assertEqual(sum(r.length for r in parts), total)
            for r in parts:
                words = r.binary_quadruple()
                self.assert_constant_norm(words, 4*r.length)

    def test_complete_indexed_order_including_walsh_padding(self):
        for q in (1, 3, 25, 59):
            h = yang.construct(q)
            h.verify()
            padded = yang.construct(q, h.base_exponent+1)
            padded.verify()
            self.assertEqual(padded.order, 2*h.order)
            for i, j in ((0, h.order-1), (h.order//2, h.order//3)):
                self.assertEqual(h.entry(i, j), h.entry(j, i))
                self.assertEqual(padded.entry(i+h.order, j+h.order), -h.entry(i, j))

    def test_rejects_invalid_input(self):
        with self.assertRaisesRegex(ValueError, "aperiodic"):
            yang.yang_t_sequences(((1, 1),)*4, ((1,), (1,)))
        with self.assertRaisesRegex(ValueError, "overlap"):
            yang.to_binary(((1,), (1,), (0,), (0,)))
        with self.assertRaisesRegex(ValueError, "odd"):
            yang.construct(2)
        with self.assertRaisesRegex(ValueError, "exponent"):
            yang.construct(25, 0)
