import unittest

import sympy as sp

from theory.code import spectral_rigidity as rigidity


class SpectralRigidityTests(unittest.TestCase):
    def test_exhaustive_small_components(self):
        self.assertEqual(rigidity.verify_small_components(), {
            2: 0, 3: 0, 4: 0, 5: 0, 6: 2, 7: 1, 8: 0,
        })

        x = sp.Symbol("x")
        for matrix in rigidity.candidates(6):
            self.assertEqual(matrix.charpoly(x).as_expr().factor(), x**2 * (x**2 - 3)**2)

    def test_exact_seed_and_spectrum(self):
        a, h = rigidity.seed_pair()
        c = rigidity.defect_block()
        self.assertEqual(a * a.T, 8 * sp.eye(8) + 4 * sp.diag(0, c))
        self.assertEqual(a * h.T, h * a.T)
        self.assertEqual(h * h.T, 8 * sp.eye(8))
        x = sp.Symbol("x")
        self.assertEqual(c.charpoly(x).as_expr().factor(), x * (x**3 - 7*x - 7)**2)
        for seed in a, h:
            self.assertEqual([sum(row) for row in seed.tolist()], [8] + [0] * 7)
            self.assertEqual([sum(row) for row in seed.T.tolist()], [8] + [0] * 7)

    def test_doubling_and_dephasing(self):
        a, h = rigidity.seed_pair()
        for q in (1, 2, 4):
            n = 8 * q
            x = rigidity.seed_family(q)
            self.assertEqual(set(x), {-1, 1})
            self.assertEqual(x * x.T - n * sp.eye(n),
                             sp.kronecker_product(sp.eye(q), a * a.T - 8 * sp.eye(8)))
            self.assertEqual(x.T * x - n * sp.eye(n),
                             sp.kronecker_product(sp.eye(q), a.T * a - 8 * sp.eye(8)))
            y = sp.diag(*x[:, 0]) * x * sp.diag(*x[0, :])
            self.assertEqual(y * sp.ones(n, 1), sp.eye(n)[:, 0] * n)
            self.assertEqual(y.T * sp.ones(n, 1), sp.eye(n)[:, 0] * n)
            repaired = sp.kronecker_product(sp.eye(q) + rigidity.skew_conference(q), h)
            self.assertEqual(repaired * repaired.T, n * sp.eye(n))

    def test_seven_block_repair(self):
        for q in (1, 2, 4):
            n = 8 * q
            x = rigidity.seed_family(q)
            blocks = [tuple(range(8*i + 1, 8*i + 8)) for i in range(q)]
            # Each block can use its own cyclic coordinates or none at all.
            rows = [tuple(reversed(block)) if i % 2 else block for i, block in enumerate(blocks)]
            repaired = rigidity.repair_unit_block_sums(x, rows, blocks)
            self.assertIsNotNone(repaired)
            self.assertEqual(repaired.T * repaired, n * sp.eye(n))
            self.assertEqual(repaired[:, ::8], x[:, ::8])
            self.assertEqual(repaired[::8, :], x[::8, :])

    def test_switch_barrier(self):
        n = 32
        x = rigidity.seed_family(n // 8)
        y = sp.diag(*x[:, 0]) * x * sp.diag(*x[0, :])
        d = (y * y.T - n * sp.eye(n)) / 4
        for j in range(2, n):
            plus = [a for a in range(1, n) if y[1, a] == 1 and y[j, a] == -1]
            minus = [b for b in range(1, n) if y[1, b] == -1 and y[j, b] == 1]
            if not plus or not minus:
                continue
            trial = y.as_mutable()
            for row in (1, j):
                for col in (plus[0], minus[0]):
                    trial[row, col] *= -1
            new = (trial * trial.T - n * sp.eye(n)) / 4
            self.assertGreaterEqual(sum(z*z for z in new) - sum(z*z for z in d), 2*n - 48)
