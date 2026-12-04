"""Two-sided modular Gram coverage from exact cores and published small orders."""
from collections import Counter
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path

from search.code.echelon_frontier import prime_powers
from theory.code import modular_goethals_seidel
from theory.code.final_mod128 import verify_5756

ROOT = Path(__file__).resolve().parents[2]
EXPLORER = ROOT / 'certificates/scalar-lift/explorer-v63-primary-20261128.json'
LEDGER = ROOT / 'certificates/scalar-lift/completed-order-inventory-v3.json'
SURVEY = 'https://arxiv.org/html/2610.27175v2#S4.T5'
SKEW = 'https://ajc.maths.uq.edu.au/pdf/41/ajc_v41_p235.pdf'
WILLIAMSON = 'https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/matrices/hadamard_matrix.html'
EK = 'https://morfismos.cinvestav.mx/sites/default/files/Upload/vol07-n2-2.pdf'
MATHON = 'https://doi.org/10.4153/CJM-1978-029-1'
POWERS = prime_powers(10000)


def survey_open():
    """Egan et al. v2, Table 5. Entries in the table are prime factors."""
    groups = {
        4: (599, 643, 719, 739, 751, 839, 859, 863, 907, 947, 971, 1019,
            1031, 1039, 1051, 1087, 1103, 1187, 1223, 1259, 1283, 1291, 1319,
            1327, 1367, 1423, 1427, 1439, 1451, 1471, 1487, 1499, 1543, 1559,
            1567, 1571, 1579, 1583, 1619, 1663, 1667, 1699, 1747, 1783, 1787,
            1831, 1847, 1871, 1879, 1907, 1979, 1987, 2027, 2039, 2063, 2083,
            2087, 2099, 2203, 2207, 2251, 2287, 2339, 2347, 2371, 2383, 2399,
            2423, 2459),
        12: (223, 419, 479, 491, 571, 631, 643),
        20: (191, 223, 359, 419, 443, 463),
        28: (167, 283, 347), 36: (191,), 44: (179,), 52: (167, 179),
        8: (599, 719, 739, 839, 1031, 1087),
    }
    return {a * p for a, primes in groups.items() for p in primes}


def published_reals():
    orders = range(4, 10001, 4)
    gaps = survey_open()
    real = {n: 'Egan et al., Table 5 complement' for n in orders if n not in gaps}
    recent_gaps = set(json.loads(EXPLORER.read_text())['current_unknown_orders'])
    for n in orders:
        if n not in recent_gaps:
            real.setdefault(n, 'November 28 Explorer v63 positive table')
    ledger = json.loads(LEDGER.read_text())
    for n in ledger['completed_new_real_orders'] + ledger['completed_known_real_orders']:
        real.setdefault(n, 'Butson Towers v3 completed-order ledger')
    return real


def core_parameters(k, r):
    """Smallest eligible block count, first reachable order, induction stride."""
    if k not in (4, 8, 16, 32, 64, 128) or not 0 < r < k or r % 2:
        raise ValueError('expected a positive even residue of a supported dyadic modulus')
    a = (r * pow(r - 1, -1, k)) % k
    first = a * (r - 1)
    return a, first, (first - r) // k


def tail(n, k):
    """Reduce by Sylvester factors and use the fixed real skew templates."""
    if n % k == 0 or k <= 4:
        return True
    if n % 8 == 0:
        return tail(n // 2, k // 2)
    r = n % k
    _, first, _ = core_parameters(k, r)
    return n >= first


def published_modular(n, k):
    if k <= 32:
        return 'Eliahou–Kervaire complete modulo 32'
    if n % 8 == 0:
        rule = published_modular(n // 2, k // 2)
        return 'Sylvester doubling of ' + rule if rule else None
    if k == 128 and n % 128 in (4, 36, 84):
        return 'Eliahou–Kervaire explicit modular Golay families'
    if k == 64 and (n % 64 in (4, 12, 20) or n % 128 == 28):
        return 'Eliahou–Kervaire or Eliahou modular Golay families'
    return None


def gaussian_core_recipe(n, k):
    """Find exact quaternary cores with a skew Hadamard outer matrix."""
    if n % 4 or k < 8:
        return None
    h, modulus = n // 2, k // 2
    r = h % modulus
    if not r:
        return None
    a, first, _ = core_parameters(modulus, r)
    if first > h or (a not in (2, 46) and (a - 1 not in POWERS or (a - 1) % 4 != 1)):
        return None
    lengths = [v for v in range(r, h - (a-1)*(r-1) + 2, modulus)
               if (v % 4 == 2 and v // 2 <= 31)
               or ((v-1) % 4 == 1 and v-1 in POWERS)]
    if not lengths:
        return None

    @lru_cache(None)
    def fill(remaining, total, start):
        if not remaining:
            return () if total == 0 else None
        for i in range(start, len(lengths)):
            v = lengths[i]
            if remaining * (v - 1) > total:
                break
            rest = fill(remaining-1, total-(v-1), i)
            if rest is not None:
                return (v,) + rest
        return None

    cores = fill(a, h, 0)
    if cores is None:
        return None
    return {'real_order': n, 'modulus': k, 'quaternary_order': h,
            'quaternary_modulus': modulus, 'outer_order': a,
            'outer_source': ('Mathon order-46 conference' if a == 46
                             else 'order-two skew Hadamard' if a == 2
                             else 'symmetric Paley conference'),
            'core_source_multiplicities': dict(Counter(cores))}


def finite_report():
    largest = max(
        (128 // k) * (core_parameters(k, r)[1] - k)
        for k in (8, 16, 32, 64, 128) for r in range(4, k, 8))
    # For every larger multiple of four the uniform real-core lemma applies.
    remaining = [n for n in range(4, largest+1, 4) if not tail(n, 128)]
    stages = {'uniform_real_core_tail': len(remaining)}
    # The published survey tabulates every real gap through 10000.
    # Subsequent inventories are compared only after all proof stages.
    survey_gaps = survey_open()
    remaining = [n for n in remaining if n in survey_gaps]
    stages['published_real_Hadamard'] = len(remaining)
    remaining = [n for n in remaining if not published_modular(n, 128)]
    stages['published_modular_families'] = len(remaining)
    gaussian = {}
    for n in remaining:
        order, k = n, 128
        while order % 8 == 0 and k > 8:
            order //= 2
            k //= 2
        found = gaussian_core_recipe(order, k)
        if found:
            gaussian[n] = dict(found, sylvester_factor=n//order)
    remaining = [n for n in remaining if n not in gaussian]
    stages['quaternary_core_substitution'] = len(remaining)
    orbit_arrays = {n: modular_goethals_seidel.verify(n) for n in remaining
                   if n in modular_goethals_seidel.WITNESSES}
    remaining = [n for n in remaining if n not in orbit_arrays]
    stages['verified_Goethals_Seidel'] = len(remaining)
    site_arrays = {}
    for n in remaining:
        order, modulus = n, 128
        while order % 4 == 0 and modulus >= 8:
            if (order, modulus) in modular_goethals_seidel.SITE_WITNESSES:
                source = modular_goethals_seidel.verify_site(order, modulus)
                site_arrays[n] = dict(source, sylvester_factor=n//order)
                break
            order //= 2
            modulus //= 2
    remaining = [n for n in remaining if n not in site_arrays]
    stages['verified_multisite_arrays'] = len(remaining)
    hierarchies = {}
    hierarchy_checks = {2876: modular_goethals_seidel.verify_hierarchical_2876,
                        6268: modular_goethals_seidel.verify_hierarchical_6268}
    for order, check in hierarchy_checks.items():
        if order in remaining:
            hierarchies[order] = check()
            remaining.remove(order)
    stages['verified_hierarchical_arrays'] = len(remaining)
    final_certificates = {}
    if 5756 in remaining:
        final_certificates[5756] = verify_5756()
        remaining.remove(5756)
    stages['verified_three_site_array'] = len(remaining)
    archival_crosschecks = {n: gaussian[n] for n in (3436, 3820, 4204, 7516)}

    return {'modulus': 128, 'largest_order_outside_uniform_tail': largest,
            'sources': {'real_orders': SURVEY, 'skew_orders': SKEW,
                        'small_Williamson_arrays': WILLIAMSON, 'modular_Golay': EK,
                        'order_46_conference': MATHON},
            'remaining_after_each_stage': stages, 'gaussian_recipes': gaussian,
            'independent_recipes_for_postsurvey_orders': archival_crosschecks,
            'orbit_array_certificates': orbit_arrays, 'multisite_certificates': site_arrays,
            'hierarchical_certificates': hierarchies, 'final_certificates': final_certificates,
            'uncovered_by_these_rules': remaining}


def paley_exponents(q):
    """Exponents of I+iC for prime q=1 mod 4, or q=9 over F3[i]."""
    import numpy as np

    x = np.arange(q)
    if q == 9:
        real, imag = x % 3, x // 3
        squares = (real**2 - imag**2) % 3 + 3 * ((2 * real * imag) % 3)
        differences = (real-real[:, None]) % 3 + 3 * ((imag-imag[:, None]) % 3)
    else:
        if not (q > 1 and q % 4 == 1 and all(q % p for p in range(2, isqrt(q)+1))):
            raise ValueError('Paley replay expects nine or a prime congruent to one modulo four')
        squares = x**2 % q
        differences = (x-x[:, None]) % q
    character = np.full(q, -1, dtype=np.int8)
    character[squares] = 1
    character[0] = 0
    conference = np.ones((q+1, q+1), dtype=np.int8)
    conference[0, 0] = 0
    conference[1:, 1:] = character[differences]
    return conference % 4


def williamson_58_exponents():
    """Four rows of Sage's Williamson table, followed by the two-block construction."""
    import numpy as np

    words = ('+++---++--+-+----+-+--++---++', '+-+---++--+-++++++-+--++---+-',
             '++++-++-+---++++++---+-++-+++', '++--+--+-+++-++++-+++-+--+--+')
    rows = np.array([[1 if sign == '+' else -1 for sign in word] for word in words])
    x = np.arange(29)
    matrices = rows[:, (x-x[:, None]) % 29]
    if any(not np.array_equal(m, m.T) for m in matrices):
        raise ArithmeticError('Williamson source is not symmetric')
    if not np.array_equal(sum(m @ m.T for m in matrices), 116*np.eye(29, dtype=int)):
        raise ArithmeticError('Williamson source does not have the required Gram sum')

    def combine(p, q):
        return np.where(p == q, np.where(p == 1, 0, 2), np.where(p == 1, 1, 3))

    u = combine(*matrices[:2])
    v = combine(*matrices[2:])
    return np.block([[u, v], [(2-v.T) % 4, (-u.T) % 4]]).astype(np.int8)


def realified_substitution(outer, inner):
    """Assemble the full sign matrix from Gaussian entry exponents."""
    import numpy as np

    if len(outer) != len(inner):
        raise ValueError('the outer order must equal the number of inner matrices')
    cores = [((h-h[:1, :]-h[:, :1]+h[0, 0]) % 4)[1:, 1:] for h in inner]
    rows = []
    for i, left in enumerate(cores):
        rows.append([left if i == j else np.full((len(left), len(right)), outer[i, j], dtype=np.int8)
                     for j, right in enumerate(cores)])
    exponents = np.block(rows)
    walsh = np.array([[[1, 1], [1, -1]], [[-1, 1], [1, 1]],
                      [[-1, -1], [-1, 1]], [[1, -1], [-1, -1]]], dtype=np.int8)
    n = 2 * len(exponents)
    return walsh[exponents].transpose(0, 2, 1, 3).reshape(n, n)


def literal_2676():
    """Verify all row and column products of a 2676 by 2676 sign matrix."""
    from hashlib import sha256
    import numpy as np

    inner = [williamson_58_exponents()] * 7 + [paley_exponents(313)] * 3
    matrix = realified_substitution(paley_exponents(9), inner)
    n = len(matrix)
    if n != 2676 or not np.all(np.abs(matrix) == 1):
        raise ArithmeticError('unexpected real order or alphabet')

    def gram_peak(rows):
        words = [int.from_bytes(v, 'little') for v in np.packbits(rows > 0, axis=1)]
        maximum = 0
        for i, left in enumerate(words):
            for right in words[:i]:
                dot = n - 2 * (left ^ right).bit_count()
                if dot % 128:
                    raise ArithmeticError(f'off-diagonal inner product {dot}')
                maximum = max(maximum, abs(dot))
        return maximum

    return {'real_order': n, 'modulus': 128,
            'checked_off_diagonal_row_and_column_pairs': n*(n-1),
            'maximum_absolute_row_product': gram_peak(matrix),
            'maximum_absolute_column_product': gram_peak(matrix.T),
            'sha256_signed_int8_row_major': sha256(matrix.tobytes()).hexdigest()}


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--literal-2676', action='store_true', help='check both full modular Grams at order 2676')
    args = parser.parse_args()
    print(json.dumps(literal_2676() if args.literal_2676 else finite_report(), indent=2))
