from fractions import Fraction
from itertools import permutations, product
from random import Random

import pytest

from theory.code.nearest_margin_crop import (
    crop_fractional_start, nearest_margin_crop, nearest_margin_vertex, prescribed_frame_start,
)


def _distance(point, bits):
    return sum((u-v)**2 for row, chosen in zip(point, bits)
               for u, v in zip(row, chosen))


def _edits(old, new):
    return [sum(x != y for x, y in zip(row, choice))
            for row, choice in zip(old, new)]


def test_fractional_rectangular_point_matches_all_feasible_vertices():
    rows, cols = [1, 2, 1], [2, 1, 1, 0]
    options = [[bits for bits in product(range(2), repeat=4) if sum(bits) == d]
               for d in rows]
    vertices = [v for v in product(*options)
                if list(map(sum, zip(*v))) == cols]
    rng = Random(421)
    for _ in range(18):
        point = [[Fraction(rng.randrange(14), 13) for _ in cols] for _ in rows]
        chosen = nearest_margin_vertex(point, rows, cols)
        assert tuple(map(tuple, chosen)) in vertices
        assert _distance(point, chosen) == min(_distance(point, v) for v in vertices)


def test_inferred_degrees_and_exact_tie_break_below_float_precision():
    half = Fraction(1, 2)
    epsilon = Fraction(1, 10**55)
    point = [[half-epsilon, half+epsilon], [half+epsilon, half-epsilon]]
    assert nearest_margin_vertex(point) == [[0, 1], [1, 0]]
    assert nearest_margin_vertex([[1, 0], [0, 1]]) == [[1, 0], [0, 1]]


@pytest.mark.parametrize(('point', 'rows', 'cols', 'error'), [
    ([], None, None, 'rectangular'), ([[0], []], None, None, 'rectangular'),
    ([[True]], None, None, 'rationals'), ([[0.5]], None, None, 'rationals'),
    ([[Fraction(3, 2)]], None, None, 'rationals'),
    ([[Fraction(1, 2)]], None, None, 'integers'),
    ([[0]], [0, 0], [0], 'shape'), ([[0]], [1], [0], 'totals'),
    ([[0, 0], [0, 0]], [2, 0], [2, 0], 'no binary table'),
])
def test_invalid_inputs(point, rows, cols, error):
    with pytest.raises(ValueError, match=error):
        nearest_margin_vertex(point, rows, cols)


def test_fractional_start_has_exactly_same_nearest_set_for_every_three_square_crop():
    vertices = [[[int(j == permutation[i]) for j in range(3)] for i in range(3)]
                for permutation in permutations(range(3))]
    for mask in range(1 << 9):
        crop = [[(mask >> (3*i+j)) & 1 for j in range(3)] for i in range(3)]
        point = crop_fractional_start(crop)
        assert all(0 < q < 1 for row in point for q in row)
        assert all(sum(line) == 1 for line in [*point, *zip(*point)])
        raw = [_distance(crop, v) for v in vertices]
        fractional = [_distance(point, v) for v in vertices]
        assert [x == min(raw) for x in raw] == [x == min(fractional) for x in fractional]
        assert _distance(crop, nearest_margin_crop(crop)) == min(raw)


def test_exact_nearest_crop_spreads_edits_without_changing_distance():
    # A fixed nonleading 12-by-12 minor of the normalized 16-by-16 Walsh matrix.
    rows = [13, 10, 2, 8, 5, 1, 14, 3, 6, 11, 4]
    cols = [13, 12, 6, 15, 1, 5, 8, 4, 14, 9, 10]
    crop = [[int((i & j).bit_count() % 2 == 0) for j in cols] for i in rows]
    previous = [row[:] for row in crop]
    degree = [5] * 11
    unbalanced = nearest_margin_vertex(crop, degree, degree)
    point = crop_fractional_start(crop)
    chosen = nearest_margin_crop(crop)
    assert crop == previous
    assert all(sum(line) == 5 for line in [*chosen, *zip(*chosen)])
    assert _distance(point, chosen) == _distance(point, nearest_margin_vertex(point))
    assert _distance(crop, chosen) == _distance(crop, unbalanced) == 9
    for vertex, peak, potential in [(unbalanced, 3, 26), (chosen, 2, 22)]:
        counts = _edits(crop, vertex) + _edits(zip(*crop), zip(*vertex))
        assert max(counts) == peak
        assert sum(t*t for t in counts) == potential
    assert nearest_margin_crop(crop) == chosen


@pytest.mark.parametrize('bad', [[[0]], [[0]*3]*2, [[False]*3]*3, [[-1]*3]*3])
def test_invalid_binary_crop(bad):
    with pytest.raises(ValueError):
        nearest_margin_crop(bad)
    with pytest.raises(ValueError):
        crop_fractional_start(bad)

def test_all_ternary_three_square_frames_and_all_nearest_ties():
    # Every vertex of the three-square degree-one core is a permutation matrix.
    perms = list(permutations(range(3)))
    positions = [tuple(3 * i + j for i, j in enumerate(p)) for p in perms]
    for pins in product((-1, 0, 1), repeat=9):
        table = [pins[i:i+3] for i in (0, 3, 6)]
        point = prescribed_frame_start(table)
        assert all(0 < x < 1 for row in point for x in row)
        assert all(sum(line) == 1 for line in [*point, *zip(*point)])
        # All six binary vertices have squared norm three. A nearest one
        # therefore maximizes the sum of the chosen three point entries.
        flat = [x for row in point for x in row]
        objectives = [sum(flat[i] for i in chosen) for chosen in positions]
        violations = [pins.count(1) - sum(pins[i] for i in chosen) for chosen in positions]
        maximum, minimum = max(objectives), min(violations)
        assert all(maximum - cost == Fraction(count - minimum, 16)
                   for cost, count in zip(objectives, violations))
        # A common row/column permutation transports the entire set of nearest
        # vertices. Test the flow on every representative with sorted rows.
        if table == sorted(table):
            vertex = nearest_margin_vertex(point)
            selected = tuple(row.index(1) for row in vertex)
            assert violations[perms.index(selected)] == minimum


def test_prescribed_frame_formula_for_larger_core_and_input_validation():
    size = 7
    pins = [[(i + 2*j + i*j) % 3 - 1 for j in range(size)] for i in range(size)]
    original = [row[:] for row in pins]
    point = prescribed_frame_start(pins)
    assert pins == original
    means = [Fraction(sum(row), size) for row in pins]
    columns = [Fraction(sum(col), size) for col in zip(*pins)]
    grand_mean = sum(means) / size
    for i, row in enumerate(point):
        for j, x in enumerate(row):
            assert x == Fraction(3, 7) + (pins[i][j] - means[i] - columns[j] + grand_mean)/16
    assert all(sum(line) == 3 for line in [*point, *zip(*point)])


@pytest.mark.parametrize('bad', [
    None, [0, 0, 0], [], [[0]], [[0]*3]*2, [[0]*3, [0], [0]*3],
    [[False]*3]*3, [[0.0]*3]*3, [[2]*3]*3, [[Fraction(1, 2)]*3]*3,
])
def test_prescribed_frame_rejects_invalid_inputs(bad):
    with pytest.raises(ValueError):
        prescribed_frame_start(bad)
