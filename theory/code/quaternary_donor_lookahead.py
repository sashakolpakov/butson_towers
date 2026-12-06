"""Choose compensated donor-column swaps to fit prescribed future columns."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from sympy.utilities.iterables import strongly_connected_components

from .quaternary_four_bank_transfer import _donors_and_labels
from .quaternary_panel_gluing import _rows


@dataclass(frozen=True)
class DonorLookahead:
    donors: tuple
    selected: tuple
    next_left: tuple
    swapped_pairs: tuple
    solver_nodes: int


def _column_pairs(bank, selected):
    if not selected:
        raise ValueError("each donor needs a selected reference row for compensated swaps")
    reference = bank[selected[0]]
    classes = defaultdict(list)
    for j, phase in enumerate(reference):
        direction = tuple((bank[i][j] - phase) % 4 for i in selected[1:])
        classes[direction].append(j)
    if any(len(cols) > 2 for cols in classes.values()):
        raise ValueError("a selected column direction occurs more than twice")
    pairs = (cols for cols in classes.values() if len(cols) == 2)
    return [(j, k, (reference[j] - reference[k]) % 4) for j, k in pairs]


def _quarter_turn(score, exponent):
    if exponent % 4 == 0:
        return score
    if exponent % 4 == 2:
        return -score
    rotated = np.stack([-score[:, 1], score[:, 0]], axis=-1)
    return rotated if exponent % 4 == 1 else -rotated


def _local_tables(donors, selected, unused, future):
    width = len(donors[0])
    anchors = len(future[0])
    real = np.array([1, 0, -1, 0], dtype=np.int64)
    imag = np.array([0, 1, 0, -1], dtype=np.int64)
    baseline = np.zeros((width, anchors, 2), dtype=np.int64)
    incident = [[] for _ in range(width)]
    variables = []
    start = 0
    for g, (bank, kept, free) in enumerate(zip(donors, selected, unused)):
        columns = np.asarray(bank, dtype=np.int8)[np.array(free, dtype=int), :]
        target = future[start:start+len(free), :]
        start += len(free)
        re = real[columns].T @ real[target] + imag[columns].T @ imag[target]
        im = real[columns].T @ imag[target] - imag[columns].T @ real[target]
        scores = np.stack([re, im], axis=-1)
        baseline += scores
        for j, k, phase in _column_pairs(bank, kept):
            variable = len(variables)
            variables.append((g, j, k, phase))
            # The exponent on the incoming donor column is conjugated in A*Y.
            incident[j].append((variable, _quarter_turn(scores[k], -phase) - scores[j]))
            incident[k].append((variable, _quarter_turn(scores[j], phase) - scores[k]))

    tables = []
    for j, terms in enumerate(incident):
        sums = [baseline[j]]
        for _, delta in terms:
            sums += [value + delta for value in sums]
        allowed = tuple(mask for mask, score in enumerate(sums) if not np.any(score))
        if not allowed:
            return variables, None
        if len(allowed) != len(sums):
            tables.append((tuple(v for v, _ in terms), allowed))
    return variables, tables


def _binary_witness(n, edges):
    vertices = list(range(2*n))
    priority = {}
    for rank, component in enumerate(strongly_connected_components((vertices, list(edges)))):
        priority.update((vertex, rank) for vertex in component)
    values = []
    for v in range(n):
        zero, one = priority[2*v], priority[2*v+1]
        if zero == one:
            return None
        # The components are listed with sinks first.
        values.append(int(one < zero))
    return tuple(values)


def _solve_tables(n, tables):
    """Solve every binary projection by 2-SAT and branch on a violated full relation."""
    stack = [{}]
    visited = 0
    while stack:
        fixed = stack.pop()
        visited += 1
        edges = {(2*v + (1-val), 2*v + val) for v, val in fixed.items()}
        active = []
        for variables, allowed in tables:
            keep = tuple(p for p in allowed
                         if all(v not in fixed or ((p >> i) & 1) == fixed[v]
                                for i, v in enumerate(variables)))
            if not keep:
                break
            active.append((variables, keep))
            for i, v in enumerate(variables):
                values = {(p >> i) & 1 for p in keep}
                if len(values) == 1:
                    val = next(iter(values))
                    edges.add((2*v + (1-val), 2*v + val))
            for i, j in combinations(range(len(variables)), 2):
                present = {((p >> i) & 1, (p >> j) & 1) for p in keep}
                v, w = variables[i], variables[j]
                for a, b in {(0,0), (0,1), (1,0), (1,1)} - present:
                    edges.add((2*v+a, 2*w+(1-b)))
                    edges.add((2*w+b, 2*v+(1-a)))
        else:
            witness = _binary_witness(n, edges)
            if witness is None:
                continue
            violated = [(variables, allowed) for variables, allowed in active
                        if sum(witness[v] << i for i, v in enumerate(variables)) not in allowed]
            if not violated:
                return witness, visited
            variables, allowed = min(violated, key=lambda item: len(item[1]))
            for pattern in reversed(allowed):
                child = fixed.copy()
                child.update((v, (pattern >> i) & 1) for i, v in enumerate(variables))
                stack.append(child)
    return None, visited


def lookahead_donor_columns(donors, selected, future_panel):
    """Fit A*Y=0 by donor-column permutations fixing all selected rows literally.

    Supply four same-width quaternary Hadamard donors and nonempty selected
    row lists. Each projective column direction on these selected rows must
    occur at most twice within its donor. All matrices contain exponents
    0..3. The rows of Y follow donor order, then increasing unused row index
    within the donor. One column of Y is enough to prescribe a single anchor.

    Return the updated donors and their stacked unused rows A, or None if
    no compensated swaps fit Y. Orthogonality within Y is a separate condition.
    """
    donors, selected, _ = _donors_and_labels(donors, selected)
    unused = tuple(tuple(i for i in range(len(bank)) if i not in kept)
                   for bank, kept in zip(donors, map(set, selected)))
    future = np.asarray(_rows(future_panel), dtype=np.int8)
    if len(future) != sum(map(len, unused)):
        raise ValueError("future panel needs one row for each unused donor row")
    variables, tables = _local_tables(donors, selected, unused, future)
    if tables is None:
        return None
    choice, visited = _solve_tables(len(variables), tables)
    if choice is None:
        return None
    updated = [[list(row) for row in bank] for bank in donors]
    swapped = []
    for on, (g, j, k, phase) in zip(choice, variables):
        if on:
            for row in updated[g]:
                row[j], row[k] = (row[k]+phase) % 4, (row[j]-phase) % 4
            swapped.append((g, j, k))
    updated = tuple(tuple(map(tuple, bank)) for bank in updated)
    left = tuple(bank[i] for bank, free in zip(updated, unused) for i in free)
    return DonorLookahead(updated, selected, left, tuple(swapped), visited)
