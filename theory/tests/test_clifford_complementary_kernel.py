import unittest

import numpy as np

from theory.code import symmetric_hadamard_orders as symmetric
from theory.code.yang_complementary_orders import cyclic_channels
from theory.code.clifford_complementary_kernel import ComplementaryKernel, check_complementary


def dense_kernel(kernel):
    taps = np.zeros((kernel.length, kernel.channels, kernel.channels), dtype=np.int64)
    for row in range(kernel.channels):
        for time in range(kernel.length):
            column, sign = kernel.tap(row, time)
            taps[time, row, column] = sign
    return taps


def walsh_columns(rows, columns):
    return tuple(tuple((-1)**((i & j).bit_count()) for j in columns) for i in range(rows))


class ComplementaryKernelTests(unittest.TestCase):
    def test_two_sided_matrix_laurent_gram_at_every_lag(self):
        first, second = symmetric.golay_pair(10)
        kernel = ComplementaryKernel.from_polynomials((first[::-1], (-1,), second))
        self.assertEqual((kernel.channels, kernel.length), (8, 42))
        kernel.verify()
        dense = dense_kernel(kernel)
        np.testing.assert_array_equal(abs(dense).sum(axis=2), np.ones((42, 8)))
        for lag in range(kernel.length):
            left, right = dense[:kernel.length-lag], dense[lag:]
            target = kernel.length * np.eye(8) if lag == 0 else np.zeros((8, 8))
            np.testing.assert_array_equal(np.einsum("tji,tjk->ik", left, right), target)
            np.testing.assert_array_equal(np.einsum("tij,tkj->ik", left, right), target)

    def test_one_unequal_golay_pair_plus_a_jointly_complementary_four_set(self):
        four_set = walsh_columns(4, (0, 3, 1))
        small_pair = symmetric.golay_pair(2)
        kernel = ComplementaryKernel.from_polynomials((*small_pair, *four_set))
        self.assertEqual((kernel.channels, kernel.length), (64, 32))
        kernel.verify()
        words = walsh_columns(64, (12, 53, 1, 38, 5))
        # Reversal and sign changes of individual input words preserve joint norm.
        words = tuple(tuple(-x for x in row[::-1]) if i % 3 else row for i, row in enumerate(words))
        output = kernel.apply(words)
        self.assertEqual(len(output), 64)
        self.assertEqual(len(output[0]), 160)
        self.assertEqual(set(np.ravel(output)), {-1, 1})
        norm = sum(np.convolve(row, row[::-1]) for row in output)
        want = np.zeros(319, dtype=int)
        want[159] = 64 * 160
        np.testing.assert_array_equal(norm, want)

    def test_one_generator_and_colliding_neighbor_labels(self):
        # In two bits the complemented source hits the same two neighbor labels.
        for source in (((-1,),), symmetric.golay_pair(2)):
            kernel = ComplementaryKernel.from_polynomials(source)
            kernel.verify()
            output = kernel.apply(walsh_columns(kernel.channels, (0, 1)))
            check_complementary(output)

    def test_contiguous_signed_blocks_and_final_symmetric_gram(self):
        kernel = ComplementaryKernel.from_polynomials(((1,), (-1,), (1,)))
        source = walsh_columns(8, (3, 1, 0))
        family = kernel.apply(source)
        for i, word in enumerate(family):
            for time in range(kernel.length):
                col, sign = kernel.tap(i, time)
                self.assertEqual(word[3*time:3*time+3], tuple(sign * x for x in source[col]))
        extra = 3
        channels = cyclic_channels([family], extra)
        # Four pairs, each of length 18, followed by three length-one pairs.
        q = 1 + 2*(4*18 + extra)
        self.assertEqual(len(channels[0]), 2*q)
        entries = symmetric.blocks(channels)
        self.assertEqual(symmetric.check_gram(entries), 2*q * 16**len(entries[0][1]))

    def test_input_conditions(self):
        with self.assertRaisesRegex(ValueError, "aperiodic"):
            ComplementaryKernel.from_polynomials(((1, 1), (1,), (-1,)))
        with self.assertRaisesRegex(ValueError, "alphabet"):
            ComplementaryKernel.from_polynomials(((0,),))
        kernel = ComplementaryKernel.from_polynomials(((1,),))
        with self.assertRaisesRegex(ValueError, "2 input"):
            kernel.apply(((1,),))
        with self.assertRaisesRegex(ValueError, "lengths"):
            kernel.apply(((1,), (1, 1)))
