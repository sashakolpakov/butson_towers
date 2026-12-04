import json
import subprocess
import sys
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

    def test_compact_words_have_the_two_required_commutation_patterns(self):
        for even in range(13):
            for odd in range(13):
                words = orders._channel_words(even, odd, compact=True)
                self.assertEqual(len(words), even + odd)
                if not words:
                    continue
                separate_slots = max(0, even - 1) + max(0, odd - 1)
                odd_cover_slots = even // 2 + odd // 2 + 1
                self.assertEqual({len(w) for w in words}, {min(odd_cover_slots, separate_slots)})
                for i, left in enumerate(words):
                    for j, right in enumerate(words[:i]):
                        fg = sum((a, b) in (("F", "G"), ("G", "F"))
                                 for a, b in zip(left, right, strict=True))
                        self.assertEqual(fg % 2, (i < even) == (j < even), (even, odd, i, j))

    def test_compact_preserves_legacy_words_if_no_shorter(self):
        expected = ((1, "FE"), (1, "GG"), (-1, "EE"), (1, "GF"), (1, "EE"), (1, "GG"))
        self.assertEqual(orders.construct(3).words, expected)
        self.assertEqual(orders.construct(3, compact=True).words, expected)
        self.assertEqual(orders.construct(1, compact=True), orders.construct(1))
        # Four even and two odd channels use four slots under both constructions.
        channels = orders.golay_circulants([orders.GOLAY_TWO])
        self.assertEqual(orders.blocks(channels, compact=True), orders.blocks(channels))

    def test_compact_greedy_construction_reaches_a_lower_exponent(self):
        for q, legacy, compact in ((25, 33, 25), (47, 41, 25)):
            standard = orders.construct(q)
            self.assertEqual(standard.base_exponent, legacy)
            with self.assertRaisesRegex(ValueError, "at least"):
                orders.construct(q, compact)
            matrix = orders.construct(q, compact, compact=True)
            self.assertEqual(matrix.base_exponent, compact)
            self.assertEqual(matrix.order, q * 2**compact)
            source_count = len(standard.lengths)
            self.assertLessEqual(compact, min(16 * source_count + 1, 8 * source_count + 9))
            matrix.verify()
            with self.assertRaisesRegex(ValueError, f"at least {compact}"):
                orders.construct(q, compact - 1, compact=True)

    def test_compact_cli(self):
        result = subprocess.run([sys.executable, "-m", "theory.code.symmetric_hadamard_orders",
                                 "--q", "47", "--compact", "--verify", "--entry", "7", "11"],
                                capture_output=True, check=True, text=True)
        report = json.loads(result.stdout)
        self.assertEqual(report["base_exponent"], 25)
        self.assertTrue(report["all_cyclic_gram_blocks_checked"])
        self.assertEqual(report["entries"][0]["value"], orders.construct(47, compact=True).entry(7, 11))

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
