"""Construct a fixed-margin walk state from a larger normalized sign Hadamard."""
from itertools import combinations
from numbers import Integral

from .signed_birkhoff_walk import MAX_M, CoreState, solution_certificate, verify_hadamard_bits


def _gram_energy(masks, order):
    return 2 * sum((order - 2 * (a ^ b).bit_count()) ** 2
                   for a, b in combinations(masks, 2))


def cropped_core(source, target_order, *, balance_edits=False):
    """Return (CoreState, exact audit) for the leading minor of a literal source.

    Permuting its nonborder rows or columns before this call selects any other
    border-preserving minor. Neither the source nor the supplied ordering changes.
    With balance_edits=True, prefer the least edited eligible column during
    row repair and the least edited eligible row during column transfers.
    """
    n = target_order
    h = len(source)
    if type(n) is not int or n < 8 or n % 4 or n > h:
        raise ValueError('target order must be a multiple of four between 8 and the source order')
    if type(balance_edits) is not bool:
        raise ValueError('balance_edits must be a boolean')
    if h > 4 * MAX_M:
        raise ValueError('source exceeds the full Gram verification budget')
    if any(len(row) != h for row in source):
        raise ValueError('source must be square')
    if any(not isinstance(x, Integral) or isinstance(x, bool) or x not in (-1, 1)
           for row in source for x in row):
        raise ValueError('source entries must be integer signs')
    if any(x != 1 for x in source[0]) or any(row[0] != 1 for row in source):
        raise ValueError('source must have an all-one first row and column')
    masks = [sum(1 << j for j, x in enumerate(row) if x == 1) for row in source]
    source_certificate = verify_hadamard_bits(masks)

    d = h - n
    r = n // 2 - 1
    cropped_masks = [mask & ((1 << n) - 1) for mask in masks[:n]]
    raw_energy = _gram_energy(cropped_masks, n)
    rows = [[(mask >> j) & 1 for j in range(1, n)] for mask in cropped_masks[1:]]
    row_deviation = sum(abs(sum(row) - r) for row in rows)
    column_deviation = sum(abs(sum(col) - r) for col in zip(*rows))

    # Fix the rows, then transfer ones from heavy to light columns within rows.
    row_edits = [0] * (n - 1)
    column_edits = [0] * (n - 1)
    for i, row in enumerate(rows):
        excess = sum(row) - r
        if not excess:
            continue
        old = int(excess > 0)
        eligible = [j for j, x in enumerate(row) if x == old]
        if balance_edits:
            eligible.sort(key=column_edits.__getitem__)
        for j in eligible[:abs(excess)]:
            row[j] = 1 - old
            column_edits[j] += 1
        row_edits[i] = abs(excess)
    counts = [sum(col) for col in zip(*rows)]
    heavy = [j for j, count in enumerate(counts) if count > r]
    light = [j for j, count in enumerate(counts) if count < r]
    transfers = 0
    while heavy and light:
        a, b = heavy[-1], light[-1]
        needed = min(counts[a] - r, r - counts[b])
        eligible = [i for i, row in enumerate(rows) if row[a] and not row[b]]
        if len(eligible) < needed:
            raise AssertionError('column difference did not supply the required transfers')
        if balance_edits:
            eligible.sort(key=row_edits.__getitem__)
        for i in eligible[:needed]:
            rows[i][a], rows[i][b] = 0, 1
            row_edits[i] += 2
        counts[a] -= needed
        counts[b] += needed
        column_edits[a] += needed
        column_edits[b] += needed
        transfers += needed
        if counts[a] == r:
            heavy.pop()
        if counts[b] == r:
            light.pop()

    state = CoreState(rows, n // 4)
    flips = row_deviation + 2 * transfers
    distance = sum((mask ^ (raw >> 1)).bit_count()
                   for mask, raw in zip(state.masks, cropped_masks[1:]))
    row_gram = _gram_energy([cropped_masks[0]] + [1 | (mask << 1) for mask in state.masks], n)
    column_gram = _gram_energy([cropped_masks[0]] + [1 | (mask << 1) for mask in state.columns], n)
    # Squaring the triangle bound by Cauchy gives an entirely integral upper bound.
    final_bound = 3 * (n*n*d + 16*h*distance + 16*distance*distance)
    if (4 * max(row_deviation, column_deviation)**2 > (n - 1)*n*d
            or sum(row_edits) != flips or sum(column_edits) != flips
            or distance > flips or flips > 2*row_deviation + column_deviation
            or raw_energy > n*n*d or row_gram != 16*state.energy
            or column_gram != row_gram or row_gram > final_bound):
        raise AssertionError('cropped-core certificate failed its margin or energy bounds')
    return state, dict(source_order=h, target_order=n, gap=d,
                       source_certificate=source_certificate,
                       row_deviation=row_deviation, column_deviation=column_deviation,
                       column_transfers=transfers, flip_operations=flips,
                       balance_edits=balance_edits, max_row_edits=max(row_edits),
                       max_column_edits=max(column_edits),
                       changed_entries=distance, raw_sign_gram_energy=raw_energy,
                       final_sign_gram_energy=row_gram, final_sign_energy_bound=final_bound,
                       core_energy=state.energy,
                       hadamard_certificate=solution_certificate(state) if state.energy == 0 else None)
