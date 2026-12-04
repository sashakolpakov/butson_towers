"""Literal prime-field replay of the classical Scarpis--Djokovic extension.

The proof covers every prime power q = 3 mod 4.  This implementation uses
prime fields, stores only a checked normalized Hadamard core, and exposes
implicit entries of the order-q(q+1) endpoint.  These are classical known
existence results, not claims of previously unknown Hadamard orders.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from math import gcd
from pathlib import Path

import numpy as np
from sympy import factorint, isprime

PRIMARY = 'https://arxiv.org/abs/1601.00635'
PRIMARY_FULL_TEXT = 'https://arxiv.org/html/1601.00635'
MAXIMUM_PRIME = 251
MAXIMUM_DENSE_ORDER = 512
MAXIMUM_ROW_ORDER = 65536
MAXIMUM_PACKED_ORDER = 5000
MAXIMUM_PACKED_PAIR_CHECKS = 25_000_000
SEPARATING_RESIDUE = 67
SEPARATING_MODULUS = 25240


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checked_prime(prime):
    require(type(prime) is int and prime >= 3,
            'prime must be an integer at least 3')
    require(prime <= MAXIMUM_PRIME, 'prime-field replay budget exceeded')
    require(prime % 4 == 3 and isprime(prime),
            'this replay requires a prime congruent to 3 mod 4; '
            'composite prime powers require the finite-field proof')
    return prime


def _budget(value, maximum, kind):
    require(type(value) is int and 1 <= value <= maximum,
            f'{kind} budget must be an integer from 1 through {maximum}')
    return value


def checked_core(values, prime):
    """Check the complete normalized-source identity, retaining exact signs."""
    prime = checked_prime(prime)
    raw = np.asarray(values)
    require(raw.shape == (prime, prime), 'wrong normalized core dimensions')
    require(np.issubdtype(raw.dtype, np.integer)
            and not np.issubdtype(raw.dtype, np.bool_),
            'core entries must be exact integers')
    require(np.all((raw == 1) | (raw == -1)), 'core must have sign entries')
    core = raw.astype(np.int64, copy=True)
    require(np.all(core.sum(axis=1) == -1), 'normalized core row sums failed')
    target = (prime + 1) * np.eye(prime, dtype=np.int64) - 1
    require(np.array_equal(core @ core.T, target),
            'complete normalized core integer Gram failed')
    core.setflags(write=False)
    return core, {
        'prime': prime,
        'field': f'GF({prime})',
        'input_Hadamard_order': prime + 1,
        'core_alphabet': [-1, 1],
        'all_core_row_sums_minus_one_checked': True,
        'full_normalized_input_integer_Gram_checked': True,
        'core_Gram_entries_checked': prime * prime,
        'core_int8_sha256': hashlib.sha256(core.astype(np.int8).tobytes()).hexdigest(),
    }


def paley_core(prime):
    """Return C[x,y] = chi(y-x)-delta[x,y] and check its full core Gram."""
    prime = checked_prime(prime)
    character = np.array([
        0 if x == 0 else (1 if pow(x, (prime - 1) // 2, prime) == 1 else -1)
        for x in range(prime)
    ], dtype=np.int64)
    indices = np.arange(prime, dtype=np.int64)
    core = character[(indices[None, :] - indices[:, None]) % prime]
    core = core - np.eye(prime, dtype=np.int64)
    core, proof = checked_core(core, prime)
    proof['source'] = 'Normalized quadratic-character Paley matrix'
    proof['core_formula'] = 'C[x,y] = chi(y-x) - delta[x,y]'
    return core, proof


class ImplicitScarpisEndpoint:
    """Exact sign entries, with infinity encoded by outer block index zero."""

    def __init__(self, prime, core=None):
        self.prime = checked_prime(prime)
        if core is None:
            self.core, self.source_proof = paley_core(prime)
        else:
            self.core, self.source_proof = checked_core(core, prime)
            self.source_proof['source'] = 'Supplied and fully checked normalized Hadamard core'
        self.order = prime * (prime + 1)
        self._dense_checked = False

    def _index(self, value):
        require(isinstance(value, (int, np.integer))
                and not isinstance(value, (bool, np.bool_))
                and 0 <= value < self.order,
                'endpoint index is outside the integer range')
        return int(value)

    def entry(self, row, column):
        row, column = self._index(row), self._index(column)
        outer_row, k = divmod(row, self.prime)
        outer_column, y = divmod(column, self.prime)
        if outer_row == 0:
            return 1 if outer_column == 0 else int(self.core[k, outer_column - 1])
        r = outer_row - 1
        if outer_column == 0:
            return int(self.core[r, y])
        i = outer_column - 1
        return int(self.core[(i * r + k) % self.prime, y])

    def row(self, index, maximum_order=MAXIMUM_ROW_ORDER):
        index = self._index(index)
        maximum_order = _budget(maximum_order, MAXIMUM_ROW_ORDER, 'row')
        require(self.order <= maximum_order, 'endpoint row allocation budget exceeded')
        outer, k = divmod(index, self.prime)
        if outer == 0:
            return np.concatenate((np.ones(self.prime, dtype=np.int64),
                                   np.repeat(self.core[k], self.prime)))
        r = outer - 1
        rows = (np.arange(self.prime, dtype=np.int64) * r + k) % self.prime
        return np.concatenate((self.core[r], self.core[rows].reshape(-1)))

    def dense(self, maximum_order=MAXIMUM_DENSE_ORDER):
        maximum_order = _budget(maximum_order, MAXIMUM_DENSE_ORDER, 'dense')
        require(self.order <= maximum_order, 'dense endpoint allocation budget exceeded')
        matrix = np.vstack([self.row(i) for i in range(self.order)])
        require(np.array_equal(matrix @ matrix.T,
                               self.order * np.eye(self.order, dtype=np.int64)),
                'complete dense endpoint integer Gram failed')
        self._dense_checked = True
        return matrix

    def packed_certificate(self, maximum_order=MAXIMUM_PACKED_ORDER,
                           maximum_pair_checks=MAXIMUM_PACKED_PAIR_CHECKS):
        """Materialize packed signs and check every row and column Gram entry.

        Distinct unordered pairs are checked by XOR popcounts.  The sign
        alphabet gives the diagonal norms and symmetry gives ordered pairs.
        The temporary transpose uses uint8 bits, never an N-by-N int64 array.
        """
        maximum_order = _budget(maximum_order, MAXIMUM_PACKED_ORDER, 'packed order')
        maximum_pair_checks = _budget(maximum_pair_checks, MAXIMUM_PACKED_PAIR_CHECKS,
                                      'packed pair-check')
        n = self.order
        require(n <= maximum_order, 'packed endpoint allocation budget exceeded')
        distinct_pairs = n * (n - 1)
        require(distinct_pairs <= maximum_pair_checks, 'packed pair-check budget exceeded')
        row_bytes = (n + 7) // 8
        packed_rows = np.empty((n, row_bytes), dtype=np.uint8)
        sign_hash = hashlib.sha256()
        for index in range(n):
            row = self.row(index)
            require(np.all((row == 1) | (row == -1)),
                    'packed endpoint row must have sign entries')
            packed_rows[index] = np.packbits(row > 0, bitorder='little')
            sign_hash.update(row.astype(np.int8).tobytes())
        unpacked = np.unpackbits(packed_rows, axis=1, bitorder='little')[:, :n]
        packed_columns = np.packbits(unpacked.T, axis=1, bitorder='little')
        del unpacked
        for kind, packed in (('row', packed_rows), ('column', packed_columns)):
            vectors = [int.from_bytes(row.tobytes(), byteorder='little') for row in packed]
            for i, left in enumerate(vectors):
                for j in range(i):
                    if (left ^ vectors[j]).bit_count() != n // 2:
                        raise ValueError(f'packed {kind} integer Gram failed at ({i}, {j})')
        return {
            'encoding': 'Positive sign is bit 1, negative sign is bit 0; '
                        'little bit order within each byte; unused high bits are zero',
            'endpoint_order': n,
            'packed_row_bytes': row_bytes,
            'literal_packed_rows_hex': [row.tobytes().hex() for row in packed_rows],
            'packed_rows_sha256': hashlib.sha256(packed_rows.tobytes()).hexdigest(),
            'packed_columns_sha256': hashlib.sha256(packed_columns.tobytes()).hexdigest(),
            'decoded_sign_rows_int8_sha256': sign_hash.hexdigest(),
            'packed_matrix_allocated': True,
            'dense_int64_endpoint_allocated': False,
            'transpose_temporary_dtype': 'uint8',
            'packed_order_budget': maximum_order,
            'pair_check_budget': maximum_pair_checks,
            'row_distinct_unordered_pairs_checked': n * (n - 1) // 2,
            'column_distinct_unordered_pairs_checked': n * (n - 1) // 2,
            'total_distinct_unordered_pairs_checked': distinct_pairs,
            'diagonal_norms_certified_from_sign_alphabet': 2 * n,
            'row_integer_Gram_entries_certified': n * n,
            'column_integer_Gram_entries_certified': n * n,
            'row_Gram_scale': n,
            'column_Gram_scale': n,
            'full_row_and_column_integer_Grams_checked': True,
            'identity': 'row_i dot row_j = N - 2*popcount(packed_row_i XOR packed_row_j)',
        }

    def proof(self):
        n, q = self.order, self.prime
        pairs = [(0, 0), (0, q), (q, 0), (q, q), (q + 1, 2 * q + 1), (n - 1, n - 1)]
        return {
            'construction': 'Classical Scarpis--Djokovic extension',
            'primary_source': PRIMARY,
            'primary_theorem': 'Theorem 1 and Corollary 1; literal recipe in Section 2',
            'theorem_scope': 'All prime powers q congruent to 3 mod 4',
            'executable_scope': f'Prime fields only, q <= {MAXIMUM_PRIME}',
            'source_verification': dict(self.source_proof),
            'endpoint_order': n,
            'endpoint_Gram_scale': n,
            'endpoint_alphabet': [-1, 1],
            'full_endpoint_Gram_verified_algebraically': True,
            'Gram_proof': 'Four row-pair cases; see theory/proofs/scarpis_extension.md',
            'full_dense_endpoint_Gram_checked': self._dense_checked,
            'dense_endpoint_allocated': self._dense_checked,
            'existence_status': 'Classical known existence; no world-new order claim',
            'literal_entry_samples': [
                {'row': i, 'column': j, 'value': self.entry(i, j)} for i, j in pairs
            ],
        }


def seed_obstructions(prime):
    """Finite exact checks for the named paper seeds, not all constructions."""
    prime = checked_prime(prime)
    n = prime * (prime + 1)
    paley_one = {int(p): int(e) for p, e in factorint(n - 1).items()}
    paley_two = {int(p): int(e) for p, e in factorint(n // 2 - 1).items()}
    no_paley = len(paley_one) > 1 and len(paley_two) > 1
    # The separate proof excludes every positive Spence stage for primes p>3.
    positive_stage_excluded = prime > 3
    outside = no_paley and positive_stage_excluded and n % 631 != 0 and n % 8 == 4
    return {
        'prime': prime,
        'order': n,
        'n_minus_one_factorization': paley_one,
        'half_n_minus_one_factorization': paley_two,
        'Paley_parameters_both_not_prime_powers': no_paley,
        'plain_Spence_positive_stages_excluded_by_prime_factor_argument': positive_stage_excluded,
        'not_divisible_by_631': n % 631 != 0,
        'two_adic_valuation': (n & -n).bit_length() - 1,
        'outside_named_seed_and_product_grammar': outside,
        'scope': 'F_1, F_631, G_631, Paley and the stated positive-cost products; '
                 'arbitrary extra finite seeds are not excluded by this finite check',
    }


def replay(primes=(43, 67), maximum_dense_order=MAXIMUM_DENSE_ORDER,
           packed_certificates=False):
    maximum_dense_order = _budget(maximum_dense_order, MAXIMUM_DENSE_ORDER, 'dense')
    require(type(packed_certificates) is bool, 'packed certificate option must be a boolean')
    primes = tuple(checked_prime(p) for p in primes)
    require(maximum_dense_order >= 19 * 20,
            'dense replay budget must include the order-380 control')
    controls = []
    for prime in (3, 7, 11, 19):
        endpoint = ImplicitScarpisEndpoint(prime)
        matrix = endpoint.dense(maximum_dense_order)
        proof = endpoint.proof()
        proof['dense_int8_sha256'] = hashlib.sha256(matrix.astype(np.int8).tobytes()).hexdigest()
        proof['endpoint_integer_Gram_entries_checked'] = endpoint.order ** 2
        controls.append(proof)
    examples = []
    for prime in primes:
        endpoint = ImplicitScarpisEndpoint(prime)
        selected = [0, 1, prime, prime + 1, 2 * prime, 2 * prime + 1]
        rows = np.vstack([endpoint.row(i) for i in selected])
        require(np.array_equal(rows @ rows.T,
                               endpoint.order * np.eye(len(selected), dtype=np.int64)),
                'selected implicit endpoint row Gram failed')
        proof = endpoint.proof()
        proof['selected_row_control'] = {
            'row_indices': selected,
            'integer_Gram_entries_checked': len(selected) ** 2,
            'full_endpoint_rows_checked': True,
            'full_endpoint_dense_matrix_allocated': False,
        }
        proof['named_seed_obstructions'] = seed_obstructions(prime)
        if packed_certificates:
            proof['packed_certificate'] = endpoint.packed_certificate()
        examples.append(proof)
    require(gcd(SEPARATING_RESIDUE, SEPARATING_MODULUS) == 1,
            'separating progression must be reduced')
    return {
        'schema': 'scarpis-extension-v1',
        'primary_source': PRIMARY,
        'dense_order_budget': maximum_dense_order,
        'dense_controls': controls,
        'implicit_examples': examples,
        'infinite_strict_extension': {
            'prime_residue': SEPARATING_RESIDUE,
            'prime_modulus': SEPARATING_MODULUS,
            'order_formula': 'p*(p+1), with p prime in the stated progression',
            'residues_mod_8_5_631': [3, 2, 67],
            'existence': 'Classical Scarpis construction, with Paley input',
            'infinitude': 'Dirichlet theorem for the reduced prime progression',
            'comparison': 'The specified paper seed/product grammar; '
                          'not all known Hadamard constructions',
            'finite_exceptions': 'Any additional finite seed list or finite collection '
                                 'of fixed-base geometric seed families removes at most '
                                 'finitely many progression members',
            'proof': 'theory/proofs/scarpis_extension.md',
        },
        'world_new_order_claim': False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime', type=int, action='append',
                        help='implicit example prime; repeat as needed (default: 43 and 67)')
    parser.add_argument('--maximum-dense-order', type=int, default=MAXIMUM_DENSE_ORDER)
    parser.add_argument('--packed-certificates', action='store_true',
                        help='store packed literal example matrices and check both full Grams; '
                             'hard cap: order 5000 and 25 million distinct pair checks')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report = replay((43, 67) if args.prime is None else args.prime,
                    args.maximum_dense_order, args.packed_certificates)
    encoded = json.dumps(report, indent=2, sort_keys=True) + '\n'
    if args.output is None:
        print(encoded, end='')
    else:
        args.output.write_text(encoded)


if __name__ == '__main__':
    main()
