"""Exact nearest binary tables with prescribed margins, and balanced crop ties."""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from heapq import heappop, heappush
from numbers import Integral, Rational


@dataclass(slots=True)
class _Arc:
    target: int
    reverse: int
    capacity: int
    cost: Rational


def _add_arc(graph, start, end, capacity, cost):
    arc = _Arc(end, len(graph[end]), capacity, cost)
    graph[end].append(_Arc(start, len(graph[start]), 0, -cost))
    graph[start].append(arc)
    return arc


def _shortest_distances(graph, source, potential):
    distance = [None] * len(graph)
    distance[source] = 0
    queue = [(0, source)]
    while queue:
        value, node = heappop(queue)
        if distance[node] != value:
            continue
        for arc in graph[node]:
            if not arc.capacity:
                continue
            other = arc.target
            candidate = value + arc.cost + potential[node] - potential[other]
            if distance[other] is None or candidate < distance[other]:
                distance[other] = candidate
                heappush(queue, (candidate, other))
    return distance


def _push_shortest_paths(graph, source, sink, potential):
    # Zero reduced-cost arcs are precisely the tight arcs after repricing.
    # Use whole batches of paths when many cells have the same flip cost.
    tight = [[arc for arc in arcs
              if arc.cost + potential[node] == potential[arc.target]]
             for node, arcs in enumerate(graph)]
    sent = 0
    while True:
        level = [-1] * len(graph)
        level[source] = 0
        queue = deque([source])
        while queue:
            node = queue.popleft()
            for arc in tight[node]:
                if arc.capacity and level[arc.target] < 0:
                    level[arc.target] = level[node] + 1
                    queue.append(arc.target)
        if level[sink] < 0:
            return sent

        cursor = [0] * len(graph)
        nodes, path = [source], []
        while nodes:
            node = nodes[-1]
            if node == sink:
                amount = min(arc.capacity for arc in path)
                for arc in path:
                    arc.capacity -= amount
                    graph[arc.target][arc.reverse].capacity += amount
                sent += amount
                nodes, path = [source], []
                continue
            while cursor[node] < len(tight[node]):
                arc = tight[node][cursor[node]]
                if arc.capacity and level[arc.target] == level[node] + 1:
                    nodes.append(arc.target)
                    path.append(arc)
                    break
                cursor[node] += 1
            else:
                level[node] = -1
                nodes.pop()
                if path:
                    path.pop()


def _entry(value):
    if isinstance(value, bool) or not isinstance(value, Rational) or not 0 <= value <= 1:
        raise ValueError('entries must be exact rationals in [0,1]')
    if isinstance(value, Integral):
        return int(value)
    return Fraction(int(value.numerator), int(value.denominator))


def _degrees(requested, lines, bound):
    if requested is None:
        requested = [sum(line) for line in lines]
    else:
        requested = list(requested)
    if len(requested) != len(lines):
        raise ValueError('degree list does not match the table shape')
    if any(isinstance(d, bool) or not isinstance(d, Rational) or
           d.denominator != 1 or not 0 <= d <= bound for d in requested):
        raise ValueError('degrees must be integers in the available range')
    return [int(d) for d in requested]


def nearest_margin_vertex(point, row_degrees=None, column_degrees=None):
    """Minimize squared Frobenius distance to a binary table of these degrees.

    With no prescribed degrees the corresponding exact margins of the point
    must be integers. Explicit degrees may also be used for an off-polytope
    point. Tied shortest paths are resolved in index order.
    """
    point = [[_entry(x) for x in row] for row in point]
    if not point or not point[0] or any(len(row) != len(point[0]) for row in point):
        raise ValueError('point must be a nonempty rectangular table')
    height, width = len(point), len(point[0])
    rows = _degrees(row_degrees, point, width)
    columns = _degrees(column_degrees, list(zip(*point)), height)
    if sum(rows) != sum(columns):
        raise ValueError('row and column degree totals differ')

    # A flip away from cellwise nearest rounding costs |1-2x| exactly.
    # Route only the residual degree imbalances. A reversed flip can undo
    # an earlier choice, as required for optimality across the entire table.
    bits = [[int(2*x > 1) for x in row] for row in point]
    balance = [r - sum(row) for r, row in zip(rows, bits)]
    balance.extend(sum(col) - c for c, col in zip(columns, zip(*bits)))
    remaining = sum(x for x in balance if x > 0)
    if not remaining:
        return bits
    source, sink = height + width, height + width + 1
    graph = [[] for _ in range(sink + 1)]
    cell_arcs = []
    for i, row in enumerate(point):
        arcs = []
        for j, x in enumerate(row):
            start, end = i, height + j
            if bits[i][j]:
                start, end = end, start
            arcs.append(_add_arc(graph, start, end, 1, abs(1-2*x)))
        cell_arcs.append(arcs)
    for node, value in enumerate(balance):
        if value > 0:
            _add_arc(graph, source, node, value, 0)
        elif value < 0:
            _add_arc(graph, node, sink, -value, 0)

    potential = [0] * len(graph)
    while remaining:
        distance = _shortest_distances(graph, source, potential)
        if distance[sink] is None:
            raise ValueError('no binary table has the prescribed degrees')
        for node, value in enumerate(distance):
            if value is not None:
                potential[node] += value
        remaining -= _push_shortest_paths(graph, source, sink, potential)
    return [[bit ^ int(arc.capacity == 0) for bit, arc in zip(row, arcs)]
            for row, arcs in zip(bits, cell_arcs)]


def _masks(rows):
    return [sum(int(x) << j for j, x in enumerate(row)) for row in rows]


def _transpose_masks(rows, size):
    return [sum(((row >> j) & 1) << i for i, row in enumerate(rows))
            for j in range(size)]


def _spread_edits(original, vertex):
    """Transfer opposite edits between rows until no load-square decrease remains."""
    changed = False
    while True:
        loads = [(x ^ y).bit_count() for x, y in zip(original, vertex)]
        order = sorted(range(len(loads)), key=loads.__getitem__)
        moved = False
        for high in reversed(order):
            remove = original[high] & ~vertex[high]
            add = vertex[high] & ~original[high]
            if not (remove and add):
                continue
            for low in order:
                if loads[high] <= loads[low] + 2:
                    break
                first = remove & original[low] & vertex[low]
                second = add & ~original[low] & ~vertex[low]
                if first and second:
                    pair = (first & -first) | (second & -second)
                    vertex[high] ^= pair
                    vertex[low] ^= pair
                    moved = changed = True
                    break
            if moved:
                break
        if not moved:
            return changed


def _square_core_table(rows):
    try:
        table = [list(row) for row in rows]
    except TypeError as error:
        raise ValueError('expected a square core of side 4m-1') from error
    size = len(table)
    if size % 4 != 3 or any(len(row) != size for row in table):
        raise ValueError('expected a square core of side 4m-1')
    return table


def _binary_crop(crop):
    crop = _square_core_table(crop)
    if any(isinstance(x, bool) or not isinstance(x, Integral) or x not in (0, 1)
           for row in crop for x in row):
        raise ValueError('crop entries must be binary integers')
    return crop


def _centered_numerators(table):
    """Integer entries of v² P table P for P = I - J/v."""
    size = len(table)
    row_sums = [sum(map(int, row)) for row in table]
    column_sums = [sum(map(int, col)) for col in zip(*table)]
    total = sum(row_sums)
    return [[size**2 * int(value) - size * (row_sums[i] + column_sums[j]) + total
             for j, value in enumerate(row)] for i, row in enumerate(table)]


def prescribed_frame_start(prescriptions):
    """Build a strictly interior regular point from positive, negative and free cells.

    Return r J / v + P W P / 16 with P = I - J/v and r = (v-1)/2.
    A +1 requests binary one, a -1 requests binary zero, and zero leaves a
    cell free. Every nearest binary vertex with the point's margins minimizes
    the number of violated requests. Thus all ties preserve a compatible frame.
    """
    pins = _square_core_table(prescriptions)
    if any(isinstance(x, bool) or not isinstance(x, Integral) or x not in (-1, 0, 1)
           for row in pins for x in row):
        raise ValueError('prescriptions must be integers in {-1, 0, 1}')
    size = len(pins)
    degree = (size - 1) // 2
    denominator = 16 * size**2
    baseline = 16 * size * degree
    return [[Fraction(baseline + value, denominator) for value in row]
            for row in _centered_numerators(pins)]


def crop_fractional_start(crop):
    """Give a strictly interior regular point with the crop's same nearest vertices.

    Subtract the two line means and add the grand mean. The resulting
    direction has zero margins. Move toward it from the constant table
    until just before a cell could leave the cube (or a unit step).
    """
    crop = _binary_crop(crop)
    size = len(crop)
    degree = (size - 1) // 2
    denominator = size**2
    direction = _centered_numerators(crop)
    minimum = min(map(min, direction))
    maximum = max(map(max, direction))
    step = Fraction(1)
    if minimum < 0:
        step = min(step, Fraction(degree*size, -minimum))
    if maximum > 0:
        step = min(step, Fraction((size-degree)*size, maximum))
    step *= Fraction(size, size + 1)
    baseline = Fraction(degree, size)
    return [[baseline + step * value / denominator for value in row]
            for row in direction]


def nearest_margin_crop(crop):
    """Return a nearest regular binary core, spreading its edits on both axes.

    The input is the binary interior of a border-preserving normalized crop
    of order n divisible by four. The positive border is implicit. After
    minimizing Hamming distance, each exchange strictly decreases the sum
    of the squared row and column edit counts at that same distance.
    """
    crop = _binary_crop(crop)
    size = len(crop)
    degrees = [(size-1)//2] * size
    original = _masks(crop)
    original_columns = _transpose_masks(original, size)
    vertex = _masks(nearest_margin_vertex(crop, degrees, degrees))
    while True:
        _spread_edits(original, vertex)
        columns = _transpose_masks(vertex, size)
        changed_columns = _spread_edits(original_columns, columns)
        if not changed_columns:
            # The row routine already finished all improving exchanges.
            break
        vertex = _transpose_masks(columns, size)
    return [[(row >> j) & 1 for j in range(size)] for row in vertex]
