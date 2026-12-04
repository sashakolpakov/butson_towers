import io
import json
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

from theory.code.clifford_complementary_kernel import check_complementary
from theory.code.complementary_channel_lengths import (
    OddPartPlan, channel_count, main, odd_part_certificate, plan_length, plan_odd_part,
)


class LengthCertificateTests(unittest.TestCase):
    def test_integer_tree_replays_on_the_literal_words(self):
        plan = plan_length(89, 1)
        self.assertTrue(plan.multipliers)
        words = plan.binary_words(16)
        self.assertEqual(len(words), 16)
        self.assertEqual(len(words[0]), plan.length)
        check_complementary(words)

    def test_bounds_and_reserved_dyadic_factors(self):
        for target in [*range(1, 4097), (1 << 300) + (1 << 297) - 1]:
            for depth in range(4):
                plan = plan_length(target, depth)
                cost = sum(step.pair_exponent + 2 for step in plan.multipliers)
                self.assertEqual(plan.seed_exponent + cost, target.bit_length() - 1)
                self.assertLessEqual(plan.length, target)
                self.assertGreater(plan.length * 2, target)

    def test_odd_part_uses_all_positions_without_huge_channel_counts(self):
        for q, depth in ((1, 25), (57, 0), (25001, 1), (1073741827, 2), (917, 20)):
            record = odd_part_certificate(q, depth)
            b = (record["channels_per_used_family"] or 0) // 2
            self.assertEqual(record["singleton_pairs"] + b * sum(record["family_lengths"]), (q - 1) // 2)
            self.assertEqual(record["pair_intervals"], record["singleton_pairs"] + b * len(record["families"]))
        self.assertEqual(channel_count(2, 1 << 18), 1 << 18)
        self.assertIsNone(channel_count(10000, 1 << 18))

    def test_matrix_from_nontrivial_plan_and_walsh_padding(self):
        plan = plan_odd_part(225, 1)
        self.assertTrue(plan.families[0].multipliers)
        matrix = plan.matrix()
        self.assertEqual(matrix.lengths, tuple(item.length for item in plan.families))
        self.assertEqual(matrix.order, 225 << plan.exponent)
        self.assertLess(matrix.base_exponent, plan.exponent)
        self.assertEqual(matrix.entry(1, 10), matrix.entry(10, 1))
        base_order = matrix.q << matrix.base_exponent
        self.assertEqual(matrix.entry(base_order+1, base_order+10), -matrix.entry(1, 10))

    def test_cli_default_is_arithmetic_only(self):
        output = io.StringIO()
        with patch.object(OddPartPlan, "matrix", side_effect=AssertionError), redirect_stdout(output):
            main(["--odd-part", "1073741827", "--depth", "2"])
        self.assertEqual(output.getvalue().strip(), json.dumps(odd_part_certificate(1073741827, 2), indent=2))

    def test_cli_entry_gram_and_odd_part_one(self):
        for q, depth in ((1, 10000), (3, 0), (19, 1)):
            output = io.StringIO()
            with redirect_stdout(output):
                main(["--odd-part", str(q), "--depth", str(depth), "--verify",
                      "--entry", "0", "0", "--entry", "0", "0"])
            record = json.loads(output.getvalue())
            self.assertTrue(record["all_cyclic_gram_blocks_checked"])
            self.assertEqual(record["entries"], [{"row": 0, "col": 0, "value": 1}] * 2)
            self.assertEqual(record["matrix_order"], f"{q} * 2^{record['sufficient_dyadic_exponent']}")
            if q == 1:
                self.assertEqual((record["base_dyadic_exponent"], record["sufficient_dyadic_exponent"]),
                                 (0, 0))
