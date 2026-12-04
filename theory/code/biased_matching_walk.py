"""Exact bounded replay of the spectral correction walk on regular binary cores."""
from collections import deque
from fractions import Fraction
from itertools import chain, combinations
import argparse
import json
from math import gcd, isqrt, lcm
from pathlib import Path
from random import Random

from .cropped_core import cropped_core, _gram_energy
from .signed_birkhoff_walk import CoreState, solution_certificate


MAX_SOURCE_ORDER = 64


def steps_per_mode(n):
    """Nearest integer to (n-1)/(4 sqrt(n)), rounding halfway cases upwards."""
    if type(n) is not int or n < 8 or n % 4:
        raise ValueError('target order must be a multiple of four at least eight')
    numerator_squared = (n - 1)**2
    k = isqrt(numerator_squared // (16*n))
    return k + int(numerator_squared >= 4*n*(2*k + 1)**2)


def _complete_weights(support, favored, denominator):
    """Add integer residual transportation on support, or report infeasibility."""
    v = len(support)
    row_need = [denominator - sum(row) for row in favored]
    col_need = [denominator - sum(col) for col in zip(*favored)]
    if min(row_need + col_need) < 0:
        return None
    total = sum(row_need)
    start, finish = 2*v, 2*v + 1
    residual = [[0]*(2*v + 2) for _ in range(2*v + 2)]
    neighbors = [[] for _ in residual]

    def add_edge(a, b, capacity):
        if capacity:
            neighbors[a].append(b)
            neighbors[b].append(a)
            residual[a][b] = capacity

    for i in range(v):
        add_edge(start, i, row_need[i])
        add_edge(v+i, finish, col_need[i])
        for j, allowed in enumerate(support[i]):
            if allowed:
                add_edge(i, v+j, min(row_need[i], col_need[j]))
    flow = 0
    while flow < total:
        previous = [-1]*len(residual)
        previous[start] = start
        pending = deque([start])
        while pending and previous[finish] < 0:
            a = pending.popleft()
            for b in neighbors[a]:
                if previous[b] < 0 and residual[a][b]:
                    previous[b] = a
                    pending.append(b)
        if previous[finish] < 0:
            return None
        path = []
        b = finish
        while b != start:
            a = previous[b]
            path.append((a, b))
            b = a
        amount = min(residual[a][b] for a, b in path)
        for a, b in path:
            residual[a][b] -= amount
            residual[b][a] += amount
        flow += amount
    return [[int(favored[i][j]) + residual[v+j][i] for j in range(v)]
            for i in range(v)]


def _proposed_denominator(favored):
    v = len(favored)
    deviations4 = [abs(4*sum(vector) - v) for vector in chain(favored, zip(*favored))]
    imbalance = (max(deviations4) + 3)//4 + 1
    return (v + 3)//4 + 10*imbalance


def matching_weights(support, favored, *, denominator=None):
    """Return integer bistochastic numerators, denominator and fallback flag."""
    v = len(support)
    if not v or len(favored) != v or any(len(row) != v for row in chain(support, favored)):
        raise ValueError('support and favored edges must be square and of equal order')
    if any(type(x) not in (bool, int) or x not in (0, 1)
           for matrix in (support, favored) for row in matrix for x in row):
        raise ValueError('support and favored entries must be integer binary indicators')
    if any(f > s for row_s, row_f in zip(support, favored) for s, f in zip(row_s, row_f)):
        raise ValueError('favored edges must lie in the allowed support')
    degree = sum(support[0])
    if not degree or any(sum(vector) != degree for vector in chain(support, zip(*support))):
        raise ValueError('matching support must have a common positive degree')
    if denominator is None:
        denominator = _proposed_denominator(favored)
    if type(denominator) is not int or denominator < 1:
        raise ValueError('denominator must be a positive integer')
    weights = _complete_weights(support, favored, denominator)
    fallback = weights is None
    if fallback:
        if denominator >= degree:
            raise AssertionError('residual flow failed at a sufficient denominator')
        denominator = degree
        # The regular support itself has exactly these margins and covers favored edges.
        weights = [list(map(int, row)) for row in support]
    if (any(sum(vector) != denominator for vector in chain(weights, zip(*weights)))
            or any(w < f or (w and not s) for wr, fr, sr in zip(weights, favored, support)
                   for w, f, s in zip(wr, fr, sr))):
        raise AssertionError('invalid integral matching marginals')
    return weights, denominator, fallback


def _positive_matching(weights):
    """Find a permutation on positive cells by deterministic augmenting paths."""
    v = len(weights)
    owner = [-1]*v

    def assign(i, seen):
        for j, weight in enumerate(weights[i]):
            if weight and not seen[j]:
                seen[j] = True
                if owner[j] == -1 or assign(owner[j], seen):
                    owner[j] = i
                    return True
        return False

    for i in range(v):
        if not assign(i, [False]*v):
            raise AssertionError('positive support of regular weights has no perfect matching')
    result = [0]*v
    for col, row in enumerate(owner):
        result[row] = col
    return result


def matching_mixture(weights):
    """Yield (integer multiplicity, permutation) of a Birkhoff factorization."""
    v = len(weights)
    if not v or any(len(row) != v for row in weights):
        raise ValueError('expected a nonempty square matrix of integer weights')
    if any(type(w) is not int or w < 0 for row in weights for w in row):
        raise ValueError('matching weights must be nonnegative integers')
    remaining = sum(weights[0])
    if remaining <= 0 or any(sum(vec) != remaining for vec in chain(weights, zip(*weights))):
        raise ValueError('matching weights must have equal positive margins')
    work = [list(row) for row in weights]
    while remaining:
        perm = _positive_matching(work)
        mass = min(work[i][j] for i, j in enumerate(perm))
        for i, j in enumerate(perm):
            work[i][j] -= mass
        remaining -= mass
        yield mass, perm


def _support_and_favored(rows, u, w, value):
    support = [[x == value for x in row] for row in rows]
    sign = 1 if value == 0 else -1
    favored = [[allowed and u[i]*w[j] == sign for j, allowed in enumerate(row)]
               for i, row in enumerate(support)]
    return support, favored


def _draw(weights, denominator, rng):
    ticket = rng.randrange(denominator)
    for mass, perm in matching_mixture(weights):
        if ticket < mass:
            return perm
        ticket -= mass
    raise AssertionError('matching factorization exhausted before reaching sampled ticket')


class _DeterministicRounding:
    """Maintain the cumulative signed increment minus its prescribed mean."""

    def __init__(self, v):
        import numpy as np

        self.power = 2*(2*v - 1).bit_length()
        self.numerator = np.zeros((v, v), dtype=object)
        self.denominator = 1

    def choose(self, remove_weights, remove_den, add_weights, add_den):
        import numpy as np

        numerator = self.numerator
        # The upper-right block of the (p-1)st dilation power, omitting a
        # positive scalar that is common to all scores in this step.
        gram = numerator.T @ numerator
        gradient = numerator @ np.linalg.matrix_power(gram, (self.power - 2)//2)

        def score(perm):
            return sum(gradient[i, j] for i, j in enumerate(perm))

        remove = max((perm for _, perm in matching_mixture(remove_weights)), key=score)
        add = min((perm for _, perm in matching_mixture(add_weights)), key=score)
        step_den = lcm(remove_den, add_den)
        change = (np.array(remove_weights, dtype=object)*(step_den//remove_den)
                  - np.array(add_weights, dtype=object)*(step_den//add_den))
        for i, (old, new) in enumerate(zip(remove, add)):
            change[i, old] -= step_den
            change[i, new] += step_den
        change *= 2  # One binary flip changes a sign by two.
        trace = Fraction(2*sum((gradient*change).flat),
                         self.denominator**(self.power-1)*step_den)
        if trace > 0:
            raise AssertionError('extremal matching pair has a positive centered trace')
        common = lcm(self.denominator, step_den)
        updated = numerator*(common//self.denominator) + change*(common//step_den)
        divisor = gcd(common, *updated.flat)
        self.numerator = updated//divisor
        self.denominator = common//divisor
        return remove, add, trace


def _numerical_spectrum(state):
    import numpy as np

    n = state.v + 1
    matrix = np.ones((n, n), dtype=float)
    matrix[1:, 1:] = 2*np.array(state.rows()) - 1
    singular = np.linalg.svd(matrix, compute_uv=False)
    largest, smallest = float(singular[0]), float(singular[-1])
    condition = largest/smallest if smallest > n*np.finfo(float).eps*largest else None
    return dict(minimum=smallest, maximum=largest, condition_number=condition)


def _below_half_scale(state):
    """Exactly count singular values of the bordered signs below sqrt(n)/2."""
    from sympy import Matrix, eye

    n = state.v + 1
    # The nonborder block of nI - 4YY^T is -3nI - 16D. Its positive
    # eigenvalues count the strict inequalities. For a real-rooted
    # polynomial, Descartes' rule counts positive roots exactly.
    shifted = -3*n*eye(state.v) - 16*Matrix(state.defect)
    coefficients = shifted.charpoly().all_coeffs()
    signs = [bool(value > 0) for value in coefficients if value]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def _peak_correlations(state):
    """Largest absolute off-diagonal entries of the two bordered sign Grams."""
    def peak(masks):
        return 4*max(abs((a & b).bit_count() - state.lam) for a, b in combinations(masks, 2))

    return dict(rows=peak(state.masks), columns=peak(state.columns))


def biased_matching_walk(source, target_order, *, seed=20261201, policy='random'):
    """Walk the full fixed schedule on the supplied normalized literal sign source."""
    h, n = len(source), target_order
    if h > MAX_SOURCE_ORDER:
        raise ValueError(f'the bounded spectral replay supports sources through {MAX_SOURCE_ORDER}')
    if policy not in ('random', 'deterministic'):
        raise ValueError('the policy must be random or deterministic')
    if policy == 'random' and type(seed) is not int:
        raise ValueError('the seed must be an integer')
    count = steps_per_mode(n)
    state, crop = cropped_core(source, n, balance_edits=True)
    rng = Random(seed) if policy == 'random' else None
    rounding = _DeterministicRounding(state.v) if policy == 'deterministic' else None
    initial_energy = state.energy
    initial_spectrum = _numerical_spectrum(state)
    initial_masks = [hex(mask) for mask in state.masks]
    counts_below_half_scale = [_below_half_scale(state)]
    peak_correlations = [_peak_correlations(state)]
    rows = state.rows()
    history = []
    fallback_count = 0
    for k in range(n, h):
        u = [int(source[i][k]) for i in range(1, n)]
        w = [int(source[k][j]) for j in range(1, n)]
        for _ in range(count):
            ones, favored_ones = _support_and_favored(rows, u, w, 1)
            zeros, favored_zeros = _support_and_favored(rows, u, w, 0)
            denominator = max(_proposed_denominator(favored_ones), _proposed_denominator(favored_zeros))
            remove_weights, remove_den, remove_fallback = matching_weights(
                ones, favored_ones, denominator=denominator)
            add_weights, add_den, add_fallback = matching_weights(
                zeros, favored_zeros, denominator=denominator)
            if rounding is None:
                remove = _draw(remove_weights, remove_den, rng)
                add = _draw(add_weights, add_den, rng)
            else:
                remove, add, trace = rounding.choose(remove_weights, remove_den, add_weights, add_den)
            for i, (donor, recipient) in enumerate(zip(remove, add)):
                if rows[i][donor] != 1 or rows[i][recipient] != 0:
                    raise AssertionError('matching violates its recorded support')
                rows[i][donor], rows[i][recipient] = 0, 1
            state = CoreState(rows, n//4)
            fallback_count += int(remove_fallback) + int(add_fallback)
            history.append(dict(source_index=k, remove=remove, add=add, energy=state.energy,
                                proposed_denominator=denominator,
                                remove_denominator=remove_den, add_denominator=add_den,
                                remove_fallback=remove_fallback, add_fallback=add_fallback))
            if rounding is not None:
                history[-1]['directional_trace'] = [trace.numerator, trace.denominator]
        counts_below_half_scale.append(_below_half_scale(state))
        peak_correlations.append(_peak_correlations(state))
    border = (1 << n) - 1
    row_energy = _gram_energy([border] + [1 | (m << 1) for m in state.masks], n)
    column_energy = _gram_energy([border] + [1 | (m << 1) for m in state.columns], n)
    if row_energy != 16*state.energy or column_energy != row_energy:
        raise AssertionError('bordered row and column Grams disagree with the core')
    policy_info = (dict(seed=seed) if rounding is None else
                   dict(schatten_power=rounding.power, tie_break='first extremum in Birkhoff factorization'))
    return dict(source_order=h, target_order=n, policy=policy, **policy_info, steps_per_mode=count,
                source_certificate=crop['source_certificate'], initial_energy=initial_energy,
                initial_core_rows_hex=initial_masks, steps=history,
                exact_counts_below_half_scale=counts_below_half_scale,
                peak_absolute_correlations=peak_correlations,
                fallback_count=fallback_count, final_energy=state.energy,
                final_core_rows_hex=[hex(mask) for mask in state.masks],
                final_row_gram_energy=row_energy, final_column_gram_energy=column_energy,
                initial_numerical_singular_values=initial_spectrum,
                final_numerical_singular_values=_numerical_spectrum(state),
                hadamard_certificate=solution_certificate(state) if state.energy == 0 else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-order', type=int, default=32)
    parser.add_argument('--target-order', type=int, default=28)
    parser.add_argument('--seed', type=int, default=20261201)
    parser.add_argument('--policy', choices=('random', 'deterministic'), default='random')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    h = args.source_order
    if not 8 <= h <= MAX_SOURCE_ORDER or h & (h-1):
        parser.error(f'Sylvester source order must be a power of two from 8 through {MAX_SOURCE_ORDER}')
    source = [[(-1)**(i & j).bit_count() for j in range(h)] for i in range(h)]
    try:
        report = biased_matching_walk(source, args.target_order, seed=args.seed, policy=args.policy)
    except ValueError as error:
        parser.error(str(error))
    result = json.dumps(report, indent=2) + '\n'
    if args.output:
        with args.output.open('x') as handle:
            handle.write(result)
    else:
        print(result, end='')


if __name__ == '__main__':
    main()
