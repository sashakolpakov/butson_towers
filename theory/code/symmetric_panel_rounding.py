"""Round a binary panel to symmetry with its diagonal and type degrees fixed."""

from collections import defaultdict
from random import Random

import numpy as np


def _extract_even_trails(walk):
    """Remove closed even segments, keeping each vertex/parity pair once."""
    active = []
    positions = {}
    trails = []
    for vertex in walk:
        key = (vertex, len(active) % 2)
        if key not in positions:
            positions[key] = len(active)
            active.append(vertex)
            continue
        first = positions[key]
        trails.append(active[first:] + [vertex])
        for index in range(first + 1, len(active)):
            del positions[active[index], index % 2]
        del active[first + 1:]
    return trails, active


def _decompose_tour(walk):
    even, residual = _extract_even_trails(walk)
    if len(residual) == 1:
        return even, None

    # The residual is closed and odd. Its shortest closed segment is a
    # simple odd cycle; deleting it leaves one closed even walk.
    previous = {}
    start, stop = 0, len(residual) - 1
    for j, vertex in enumerate(residual):
        if vertex in previous and j - previous[vertex] < stop - start:
            start, stop = previous[vertex], j
        previous[vertex] = j
    cycle = residual[start:stop + 1]
    remainder = residual[:start] + residual[stop:]
    others, _ = _extract_even_trails(remainder)
    even.extend(others)
    return even, cycle


def _alternate(matrix, trail, bit):
    for a, b in zip(trail, trail[1:]):
        matrix[a, b] = matrix[b, a] = bit
        bit = 1 - bit


def round_symmetric_degrees(matrix, classes=None, *, seed=None):
    """Return a symmetric 0/1 array with the same diagonal and type degrees.

    For each vertex and class its original row and column degrees into the
    class must agree. In each diagonal class block the sum of off-diagonal
    entries must be even. Invalid inputs raise ValueError. With no classes,
    all vertices belong to one class. A seed reproduces the independent
    orientations of the even trails. The input is left untouched.
    """
    source = np.asarray(matrix)
    if source.ndim != 2 or source.shape[0] != source.shape[1]:
        raise ValueError("matrix must be square")
    if not np.all((source == 0) | (source == 1)):
        raise ValueError("matrix must contain only zero and one")
    size = len(source)
    labels = [0] * size if classes is None else list(classes)
    if len(labels) != size:
        raise ValueError("provide one class label per vertex")
    try:
        class_index = {label: i for i, label in enumerate(dict.fromkeys(labels))}
        types = [class_index[label] for label in labels]
    except TypeError as exc:
        raise ValueError("class labels must be hashable") from exc

    result = source.astype(np.uint8, copy=True)
    blocks = {}
    for row in range(size):
        for col in np.flatnonzero((source[row] == 1) & (source[:, row] == 0)):
            col = int(col)
            key = tuple(sorted((types[row], types[col])))
            if key not in blocks:
                blocks[key] = defaultdict(list), defaultdict(int)
            outgoing, excess = blocks[key]
            outgoing[row].append(col)
            excess[row] += 1
            excess[col] -= 1

    rng = Random(seed)
    for (left_class, right_class), (outgoing, excess) in blocks.items():
        if any(excess.values()):
            raise ValueError("row and column degrees into each class must agree")
        odd_cycles = []
        for start in list(outgoing):
            if not outgoing[start]:
                continue
            # Following the directions of the disagreements consumes each
            # edge once. Balanced degrees give one tour per component.
            stack, tour = [start], []
            while stack:
                vertex = stack[-1]
                if outgoing[vertex]:
                    stack.append(outgoing[vertex].pop())
                else:
                    tour.append(stack.pop())
            even, odd = _decompose_tour(tour)
            for trail in even:
                _alternate(result, trail, rng.getrandbits(1))
            if odd is not None:
                odd_cycles.append(odd)

        if odd_cycles:
            if left_class != right_class or len(odd_cycles) % 2:
                raise ValueError("a diagonal class block has odd off-diagonal total")
            for first, second in zip(odd_cycles[::2], odd_cycles[1::2]):
                a, b = first[0], second[0]
                old = int(result[a, b])
                result[a, b] = result[b, a] = 1 - old
                # At an odd cycle's anchor the first and last bits coincide.
                # Setting both to the old bridge bit cancels its toggle.
                _alternate(result, first, old)
                _alternate(result, second, old)
    return result
