"""Bounded exact two-switch walks on regular binary Hadamard-core candidates.

The proved drift reaches a cubic-energy region with high probability. It
does not prove that a walk reaches the linear rigidity gap or energy zero.
Only the standard library is used; all matrix and energy arithmetic is exact.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import random


MAX_M = 128                 # At most 511 binary rows / real order 512.
MAX_STEPS = 100_000
MAX_STEP_WORK = 10_000_000  # v times the requested proposal count.
MAX_AUDIT_WORK = 50_000_000  # v^2 times the requested full-audit count.
MAX_DRIFT_M = 16            # Cubic trace audit, separate from walking.
MAX_ENUM_M = 4              # Exhaustive legal-move second moments.
MAX_HISTORY = 1001


def parameters(m):
    if type(m) is not int or m < 2:
        raise ValueError('m must be an integer at least two')
    return 4*m-1, 2*m-1, m-1


def drift_bound(m, energy):
    """Exact constants for the uniform-pair proposal kernel with holds."""
    v, r, lam = parameters(m)
    if type(energy) is not int or energy < 0:
        raise ValueError('energy must be a nonnegative integer')
    h = v*(v-1)//2
    constant = v*(v-1)*m*m*lam
    coefficient = r*(r-2)
    maximum = v*(v-1)*m*lam
    if energy > maximum:
        raise ValueError('energy exceeds the universal regular-core bound')
    return dict(
        proposal_count=h*h, maximum_energy=maximum,
        a=Fraction(4*constant, h*h), b=Fraction(4*coefficient, h*h),
        energy_star=Fraction(constant, coefficient),
        drift_upper=Fraction(4*(constant-coefficient*energy), h*h),
        maximum_absolute_delta=8*(r-1)**2,
        proves_zero_energy=False,
    )


def hitting_bound(m, failure_probability=Fraction(1, 100)):
    """A rigorous proposal budget for hitting E <= 4 E_star, not E = 0.

    The integer budget avoids floating-point logarithm/ceiling decisions.
    It applies to all three implemented uniform-pair policies.
    """
    if not (type(failure_probability) is int or
            isinstance(failure_probability, Fraction)):
        raise ValueError('failure probability must be an exact rational')
    epsilon = Fraction(failure_probability)
    if not 0 < epsilon < 1:
        raise ValueError('failure probability must lie strictly between zero and one')
    bound = drift_bound(m, 0)
    ratio = Fraction(bound['maximum_energy'], 1)/bound['energy_star']
    log_ceiling, power = 0, 1
    while power < ratio:
        log_ceiling += 1
        power *= 2
    b = bound['b']
    block_length = (log_ceiling*b.denominator+b.numerator-1)//b.numerator
    blocks, failure_bound = 0, Fraction(1, 1)
    while failure_bound > epsilon:
        blocks += 1
        failure_bound /= 2
    return dict(
        target_energy=4*bound['energy_star'], block_length=block_length,
        blocks=blocks, proposal_budget=blocks*block_length,
        failure_probability_upper=failure_bound,
        requested_failure_probability=epsilon,
        scope='Hitting the cubic-energy region, for uniform pair proposals with holds.',
        proves_zero_energy=False,
    )


class CoreState:
    """A checked regular binary core, with integer row defects maintained."""

    def __init__(self, rows, m):
        self.v, self.r, self.lam = parameters(m)
        if m > MAX_M:
            raise ValueError(f'dense state budget requires m <= {MAX_M}')
        self.m = m
        if len(rows) != self.v or any(len(row) != self.v for row in rows):
            raise ValueError('wrong core shape')
        if any(type(x) is not int or x not in (0, 1) for row in rows for x in row):
            raise ValueError('core entries must be integer binary values')
        if any(sum(row) != self.r for row in rows):
            raise ValueError('wrong row margin')
        if any(sum(row[j] for row in rows) != self.r for j in range(self.v)):
            raise ValueError('wrong column margin')
        self.masks = [sum(x << j for j, x in enumerate(row)) for row in rows]
        self.columns = [sum(rows[i][j] << i for i in range(self.v))
                        for j in range(self.v)]
        self.defect = [[0]*self.v for _ in range(self.v)]
        self.energy = 0
        for a, b in combinations(range(self.v), 2):
            d = (self.masks[a] & self.masks[b]).bit_count()-self.lam
            self.defect[a][b] = self.defect[b][a] = d
            self.energy += 2*d*d

    @classmethod
    def cyclic(cls, m):
        v, r, _ = parameters(m)
        if m > MAX_M:
            raise ValueError(f'dense state budget requires m <= {MAX_M}')
        return cls([[int((j-i) % v < r) for j in range(v)] for i in range(v)], m)

    def rows(self):
        return [[(mask >> j) & 1 for j in range(self.v)] for mask in self.masks]

    def _orientation(self, a, b, x, y):
        if any(type(i) is not int or not 0 <= i < self.v for i in (a, b, x, y)):
            raise ValueError('switch index outside the core')
        if a == b or x == y:
            raise ValueError('switch rows and columns must be distinct')
        ax, ay = (self.masks[a] >> x) & 1, (self.masks[a] >> y) & 1
        bx, by = (self.masks[b] >> x) & 1, (self.masks[b] >> y) & 1
        return ax-bx if ax == by and ay == bx and ax != ay else 0

    def switch_delta(self, a, b, x, y):
        """Return exact delta, or None for a nonalternating proposal."""
        orientation = self._orientation(a, b, x, y)
        if not orientation:
            return None
        total = 0
        for k, mask in enumerate(self.masks):
            if k != a and k != b:
                t = orientation*(((mask >> y) & 1)-((mask >> x) & 1))
                total += (self.defect[a][k]-self.defect[b][k])*t+t*t
        return 4*total

    def apply_switch(self, a, b, x, y):
        delta = self.switch_delta(a, b, x, y)
        if delta is None:
            raise ValueError('the proposed rectangle is not alternating')
        orientation = self._orientation(a, b, x, y)
        for k, mask in enumerate(self.masks):
            if k != a and k != b:
                t = orientation*(((mask >> y) & 1)-((mask >> x) & 1))
                self.defect[a][k] += t
                self.defect[k][a] += t
                self.defect[b][k] -= t
                self.defect[k][b] -= t
        self.masks[a] ^= (1 << x) | (1 << y)
        self.masks[b] ^= (1 << x) | (1 << y)
        self.columns[x] ^= (1 << a) | (1 << b)
        self.columns[y] ^= (1 << a) | (1 << b)
        self.energy += delta
        if self.energy < 0:
            raise AssertionError('negative tracked energy')
        return delta

    def audit(self):
        fresh = CoreState(self.rows(), self.m)
        if (fresh.masks != self.masks or fresh.columns != self.columns or
                fresh.defect != self.defect or fresh.energy != self.energy):
            raise AssertionError('incremental core state disagrees with exact replay')
        return True


def _column_defect(state):
    v, lam = state.v, state.lam
    return [[0 if i == j else (state.columns[i] & state.columns[j]).bit_count()-lam
             for j in range(v)] for i in range(v)]


def global_drift(state):
    """Audit the exact cubic drift polynomial; no move sampling is involved."""
    if state.m > MAX_DRIFT_M:
        raise ValueError(f'cubic drift audit budget requires m <= {MAX_DRIFT_M}')
    state.audit()
    v, m, r, lam = state.v, state.m, state.r, state.lam
    h = v*(v-1)//2
    D, P = state.defect, _column_defect(state)
    trace_cube = 6*sum(D[i][j]*D[j][k]*D[k][i]
                       for i, j, k in combinations(range(v), 3))
    row_cubes = sum(x**3 for row in D for x in row)
    column_cubes = sum(x**3 for row in P for x in row)
    if sum(x*x for row in P for x in row) != state.energy:
        raise AssertionError('row and column energies disagree')
    delta_sum = 4*(v*(v-1)*m*m*lam-v*lam*state.energy-
                   trace_cube-row_cubes-column_cubes)
    legal_count = h*m*m+state.energy//2
    mean = Fraction(delta_sum, h*h)
    bound = drift_bound(m, state.energy)
    if mean > bound['drift_upper']:
        raise AssertionError('exact drift violates the proved upper bound')
    second_upper = Fraction(bound['maximum_absolute_delta']**2*legal_count, h*h)
    return dict(energy=state.energy, delta_sum=delta_sum, mean_delta=mean,
                legal_rectangles=legal_count, proposal_count=h*h,
                trace_defect_cube=trace_cube, row_entry_cubes=row_cubes,
                column_entry_cubes=column_cubes,
                second_moment_upper=second_upper,
                variance_upper=second_upper-mean*mean,
                **{key: value for key, value in bound.items()
                   if key not in ('proposal_count',)})


def exact_switch_statistics(state):
    """Enumerate legal deltas; invalid uniform-pair proposals contribute zero."""
    if state.m > MAX_ENUM_M:
        raise ValueError(f'exhaustive switch budget requires m <= {MAX_ENUM_M}')
    state.audit()
    h = state.v*(state.v-1)//2
    total = second = legal = maximum = 0
    for a, b in combinations(range(state.v), 2):
        A = [x for x in range(state.v)
             if (state.masks[a] >> x) & 1 and not (state.masks[b] >> x) & 1]
        B = [y for y in range(state.v)
             if (state.masks[b] >> y) & 1 and not (state.masks[a] >> y) & 1]
        for x in A:
            for y in B:
                delta = state.switch_delta(a, b, x, y)
                total += delta
                second += delta*delta
                maximum = max(maximum, abs(delta))
                legal += 1
    mean = Fraction(total, h*h)
    second_moment = Fraction(second, h*h)
    return dict(delta_sum=total, delta_squared_sum=second,
                legal_rectangles=legal, proposal_count=h*h, mean_delta=mean,
                second_moment=second_moment, variance=second_moment-mean*mean,
                maximum_absolute_delta=maximum)


def verify_hadamard_bits(masks):
    """Check both full sign Grams; a set bit encodes +1."""
    n = len(masks)
    if n > 4*MAX_M:
        raise ValueError('sign-matrix Gram verification exceeds the order budget')
    if not n or any(type(mask) is not int or mask < 0 or mask >= 1 << n
                    for mask in masks):
        raise ValueError('invalid square sign-matrix bit encoding')
    columns = [sum(((mask >> j) & 1) << i for i, mask in enumerate(masks))
               for j in range(n)]
    for label, vectors in (('row', masks), ('column', columns)):
        for a, b in combinations(vectors, 2):
            if n-2*(a ^ b).bit_count() != 0:
                raise ValueError(f'{label} Gram is not Hadamard')
    width = (n+7)//8
    digest = hashlib.sha256(b''.join(mask.to_bytes(width, 'little') for mask in masks))
    return dict(order=n, row_gram_checked=True, column_gram_checked=True,
                encoding='hexadecimal row masks, bit j = 1 means entry +1',
                rows_hex=[hex(mask) for mask in masks],
                packed_little_endian_sha256=digest.hexdigest())


def solution_certificate(state):
    state.audit()
    if state.energy != 0:
        raise ValueError('a solution certificate requires zero energy')
    n = state.v+1
    masks = [(1 << n)-1]+[1 | (mask << 1) for mask in state.masks]
    return verify_hadamard_bits(masks)


def repair_one_switch(state):
    """Recognize and repair a one-switch perturbation, otherwise return None.

    The E=8*lambda gate alone is not a recognition theorem. For m>=3
    both defect signatures locate one candidate, whose exact delta is
    checked before mutation. Order seven uses its bounded exhaustive menu.
    """
    if state.energy != 8*state.lam:
        return None
    state.audit()
    if state.m == 2:
        candidates = ((a, b, x, y)
                      for a, b in combinations(range(state.v), 2)
                      for x, y in combinations(range(state.v), 2))
    else:
        row_norms = [sum(x*x for x in row) for row in state.defect]
        column_norms = [sum(x*x for x in row) for row in _column_defect(state)]
        row_pair = [i for i, norm in enumerate(row_norms) if norm == 2*state.lam]
        column_pair = [j for j, norm in enumerate(column_norms) if norm == 2*state.lam]
        if (len(row_pair) != 2 or len(column_pair) != 2 or
                any(norm not in (0, 2) for i, norm in enumerate(row_norms)
                    if i not in row_pair) or
                any(norm not in (0, 2) for j, norm in enumerate(column_norms)
                    if j not in column_pair)):
            return None
        candidates = ((row_pair[0], row_pair[1], column_pair[0], column_pair[1]),)
    for a, b, x, y in candidates:
        if state.switch_delta(a, b, x, y) == -state.energy:
            state.apply_switch(a, b, x, y)
            state.audit()
            return solution_certificate(state)
    return None


def run_walk(m=4, steps=2000, seed=20261201, policy='downhill',
             initial_rows=None, checkpoint_interval=100, temperature=None):
    """Run a bounded seeded walk from a regular band; stop at zero in every policy."""
    v, _, _ = parameters(m)
    if type(steps) is not int or not 0 <= steps <= MAX_STEPS:
        raise ValueError(f'steps must be an integer between zero and {MAX_STEPS}')
    if v*steps > MAX_STEP_WORK:
        raise ValueError('requested walk exceeds the v-times-steps work budget')
    if type(seed) is not int:
        raise ValueError('seed must be an integer')
    if policy not in ('unbiased', 'downhill', 'metropolis'):
        raise ValueError('policy must be unbiased, downhill or metropolis')
    if policy == 'metropolis':
        if type(temperature) not in (int, float, Fraction):
            raise ValueError('Metropolis requires an explicit positive finite temperature')
        try:
            temperature = float(temperature)
        except (OverflowError, ValueError) as error:
            raise ValueError('temperature must be positive and finite') from error
        if not math.isfinite(temperature) or temperature <= 0:
            raise ValueError('temperature must be positive and finite')
    elif temperature is not None:
        raise ValueError('temperature is used only by the Metropolis policy')
    if type(checkpoint_interval) is not int or checkpoint_interval < 1:
        raise ValueError('checkpoint interval must be a positive integer')
    if v*v*(steps//checkpoint_interval+4) > MAX_AUDIT_WORK:
        raise ValueError('requested checkpoints exceed the full-audit work budget')
    state = CoreState.cyclic(m) if initial_rows is None else CoreState(initial_rows, m)
    rng = random.Random(seed)
    initial_energy = best = state.energy
    counts = dict(illegal_holds=0, rejected_uphill=0, accepted_decreasing=0,
                  accepted_neutral=0, accepted_increasing=0)
    history = [dict(proposals=0, energy=state.energy)]
    stride = max(checkpoint_interval, (steps+MAX_HISTORY-2)//(MAX_HISTORY-1))
    executed = 0
    for step in range(1, steps+1):
        if state.energy == 0:
            break
        a, b = sorted(rng.sample(range(v), 2))
        x, y = sorted(rng.sample(range(v), 2))
        delta = state.switch_delta(a, b, x, y)
        if delta is None:
            counts['illegal_holds'] += 1
        elif delta > 0 and (policy == 'downhill' or
                           (policy == 'metropolis' and
                            rng.random() >= math.exp(-delta/temperature))):
            counts['rejected_uphill'] += 1
        else:
            if state.apply_switch(a, b, x, y) != delta:
                raise AssertionError('proposal delta changed before application')
            kind = 'decreasing' if delta < 0 else 'increasing' if delta > 0 else 'neutral'
            counts[f'accepted_{kind}'] += 1
        executed = step
        best = min(best, state.energy)
        if step % checkpoint_interval == 0:
            state.audit()
        if step % stride == 0:
            history.append(dict(proposals=step, energy=state.energy))
    state.audit()
    if history[-1]['proposals'] != executed:
        history.append(dict(proposals=executed, energy=state.energy))
    report = dict(
        schema='bounded-fixed-margin-two-switch-walk-v1', m=m, real_order=4*m,
        seed=seed, policy=policy, requested_proposals=steps, proposals=executed,
        temperature=temperature,
        kernel='uniform independent unordered row and column pairs; invalid rectangles hold',
        stop_at_zero=True,
        initialization='cyclic regular band' if initial_rows is None else 'supplied regular core',
        initial_energy=initial_energy, final_energy=state.energy, best_energy=best,
        counts=counts, history=history, final_core_rows_hex=[hex(x) for x in state.masks],
        invariants_replayed=True, solution_found=state.energy == 0,
        hadamard_certificate=solution_certificate(state) if state.energy == 0 else None,
        drift_bound=drift_bound(m, state.energy), high_energy_hitting_bound=hitting_bound(m),
        scope='One finite seeded run. The proved hitting region has cubic energy; '
              'no high-probability zero-energy or general existence theorem is claimed.',
        general_hadamard_existence_proved=False,
    )
    if m <= MAX_DRIFT_M:
        report['final_exact_unbiased_drift'] = global_drift(state)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--m', type=int, default=4)
    parser.add_argument('--steps', type=int, default=2000)
    parser.add_argument('--seed', type=int, default=20261201)
    parser.add_argument('--policy', choices=('unbiased', 'downhill', 'metropolis'),
                        default='downhill')
    parser.add_argument('--temperature', type=float)
    parser.add_argument('--checkpoint-interval', type=int, default=100)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    try:
        report = run_walk(args.m, args.steps, args.seed, args.policy,
                          checkpoint_interval=args.checkpoint_interval,
                          temperature=args.temperature)
    except ValueError as error:
        parser.error(str(error))
    rendered = json.dumps(report, indent=2, default=str)+'\n'
    if args.output:
        # Keep prior finite records intact; an output file is opt-in.
        with args.output.open('x') as handle:
            handle.write(rendered)
    print(rendered, end='')


if __name__ == '__main__':
    main()
