import unittest

import numpy as np

from theory.code import symmetric_hadamard_orders as orders


class SymmetricOrderTests(unittest.TestCase):
    def test_all_cyclic_gram_blocks(self):
        unit = ((1,), (1,))
        golay2 = ((1, 1), (1, -1))
        for sources, expected in (([], 32), ([unit], 1536), ([golay2], 655360),
                                  ([unit, golay2], None)):
            entries = orders.blocks(orders.golay_circulants(sources))
            n = orders.check_gram(entries)
            self.assertEqual(n, len(entries) * 16**len(entries[0][1]))
            if expected is not None:
                self.assertEqual(n, expected)

    def test_same_channel_can_have_both_parities(self):
        channels = orders.golay_circulants([((1, 1), (1, -1))])
        for seq in channels[2:]:
            self.assertTrue(any(x == seq[-i] and x for i, x in enumerate(seq)))
            self.assertTrue(any(x == -seq[-i] and x for i, x in enumerate(seq)))
        with self.assertRaisesRegex(ValueError, "Golay"):
            orders.golay_circulants([((1, 1), (1, 1))])

    def test_literal_order_1536(self):
        entries = orders.blocks(orders.golay_circulants([((1,), (1,))]))
        signs = orders.seeds()
        coefficients = []
        for sign, word in entries:
            h = np.array([[sign]], dtype=np.int8)
            for letter in word:
                h = np.kron(h, signs[letter].astype(np.int8))
            coefficients.append(h)
        n = len(entries)
        h = np.block([[coefficients[(i + j) % n] for j in range(n)] for i in range(n)])
        self.assertEqual(h.shape, (1536, 1536))
        self.assertEqual(set(np.unique(h)), {-1, 1})
        self.assertTrue(np.array_equal(h, h.T))
        rows = [int.from_bytes(row.tobytes(), "little") for row in np.packbits(h > 0, axis=1)]
        self.assertTrue(all((x ^ y).bit_count() == 768
                            for j, x in enumerate(rows) for y in rows[:j]))

    def test_signed_block_tampering_is_detected(self):
        entries = orders.blocks(orders.golay_circulants([((1, 1), (1, -1))]))
        entries[1] = (-entries[1][0], entries[1][1])
        with self.assertRaisesRegex(ValueError, "Gram identity"):
            orders.check_gram(entries)

    def test_turyn_products_and_greedy_partition(self):
        for size in (1, 2, 10, 20, 100):
            a, b = orders.golay_pair(size)
            self.assertEqual(len(a), size)
            self.assertEqual(len(b), size)
            self.assertEqual(set(a + b) - {-1, 1}, set())
            # Independently compute the full two-sided Laurent norm.
            norm = np.convolve(a, a[::-1]) + np.convolve(b, b[::-1])
            expected = np.zeros(2 * size - 1, dtype=int)
            expected[size - 1] = 2 * size
            np.testing.assert_array_equal(norm, expected)
        self.assertEqual(orders.greedy_lengths(23), (20, 2, 1))
        for total in range(100):
            self.assertEqual(sum(orders.greedy_lengths(total)), total)

    def test_padded_index_recipe(self):
        u = orders.construct(3)
        h = orders.construct(3, u.exponent + 1)
        # Expand the six coefficients independently of the digit-index routine.
        seeds = orders.seeds()
        matrices = []
        for sign, word in u.words:
            block = np.array([[sign]], dtype=np.int8)
            for letter in word:
                block = np.kron(block, seeds[letter].astype(np.int8))
            matrices.append(block)
        core = np.block([[matrices[(i + j) % 6] for j in range(6)] for i in range(6)])
        for a, b in ((0, 0), (1, 15), (15, 16), (255, 256), (534, 1203), (1535, 1535)):
            for i in (0, 1):
                for j in (0, 1):
                    expected = int(core[a, b]) * (-1)**(i*j)
                    self.assertEqual(h.entry(i*u.order + a, j*u.order + b), expected)
        h.verify()
        identity = orders.construct(1, 3)
        self.assertEqual([[identity.entry(i, j) for j in range(8)] for i in range(8)],
                         [[(-1)**((i & j).bit_count()) for j in range(8)] for i in range(8)])
        with self.assertRaisesRegex(ValueError, "indices"):
            h.entry(0, h.order)
        with self.assertRaisesRegex(ValueError, "at least"):
            orders.construct(3, u.exponent - 1)

    def test_mixed_greedy_construction(self):
        h = orders.construct(47, 42)
        self.assertEqual(h.lengths, (20, 2, 1))
        self.assertEqual((h.base_exponent, h.order), (41, 47 * 2**42))
        h.verify()
        for i, j in ((0, 1), (1234, 98765), (h.order-1, 19), (h.order//2+8, h.order//2+1)):
            self.assertEqual(h.entry(i, j), h.entry(j, i))
