"""Regular binary cores at orders 8L+4 and a disjoint layer of mod-8 moves."""
from collections import Counter
from dataclasses import dataclass
from itertools import combinations
from random import Random


@dataclass
class PairedCore:
    types: tuple[int, ...]
    orientations: list[list[int]]
    rows: list[int]  # binary core rows as bit masks, with three special indices first


def paired_core(m: int, rng: Random, parity: int = 0) -> PairedCore:
    """Draw a labeled starter uniformly for fixed odd m, types and row parity."""
    if type(m) is not int or m < 3 or m % 2 == 0:
        raise ValueError("m must be odd and at least three")
    if type(parity) is not int or parity not in (0, 1):
        raise ValueError("parity must be zero or one")
    multiplicity = (m-1)//2
    types = (0, 3, 5, 6)*multiplicity
    count = len(types)
    h = [[0]*count for _ in types]
    for i, kind in enumerate(types):
        h[i][i] = int(kind == 0)
    last = count-1
    for i, j in combinations(range(last), 2):
        h[i][j] = rng.getrandbits(1)
        h[j][i] = h[i][j] ^ ((types[i] & types[j]).bit_count() % 2)
    _complete_parities(types, h, last, parity)
    return _assemble(types, h)


def _complete_parities(types, h, pivot, parity):
    for i in range(len(types)):
        if i == pivot:
            continue
        h[i][pivot] ^= parity ^ (sum(h[i]) % 2)
        h[pivot][i] = h[i][pivot] ^ ((types[i] & types[pivot]).bit_count() % 2)
    assert sum(h[pivot]) % 2 == parity


def _assemble(types, h):
    count = len(types)
    rows = [1 << k for k in range(3)]
    for i, kind in enumerate(types):
        for k in range(3):
            if kind & (1 << k):
                rows[k] |= 3 << (3+2*i)
        for b in (0, 1):
            ordinary = sum(1 << (3+2*j+(b ^ h[i][j])) for j in range(count))
            rows.append(kind | (ordinary ^ (1 << (3+2*i+b))))
    return PairedCore(types, h, rows)


@dataclass(frozen=True)
class PairMove:
    first: int
    second: int
    selected_rows: tuple[int, ...]


def disjoint_moves(starter: PairedCore):
    """Choose floor(N/8) commuting six-row moves; N is the number of labels."""
    count = len(starter.types)
    available = list(range(count))
    for _ in range(count//8):
        u, v = next((i, j) for i, j in combinations(available, 2)
                    if starter.types[i] == starter.types[j])
        others = [j for j in available if j != u and j != v]
        h = starter.orientations
        difference = {j: h[u][j] ^ h[v][j] for j in others}
        majority = Counter(difference.values()).most_common(1)[0][0]
        helpers = (j for j in others if difference[j] == majority)
        p, q = next(helpers), next(helpers)
        rows = (3+2*u, 3+2*v+(1 ^ majority),
                3+2*p, 4+2*p, 3+2*q, 4+2*q)
        yield PairMove(u, v, rows)
        for used in (u, v, p, q):
            available.remove(used)


def apply_move(rows: list[int], move: PairMove) -> int:
    """Check exact margins locally and complement the selected rows in place."""
    return toggle_regular_rows(rows, move.selected_rows)


def toggle_regular_rows(rows: list[int], selected: tuple[int, ...]) -> int:
    """Apply a regular orthogonal transvection with the indicated row mask."""
    size = len(selected)
    if (size < 6 or size % 4 != 2 or len(set(selected)) != size or
            any(type(i) is not int or not 0 <= i < len(rows) for i in selected)):
        raise ValueError("the number of distinct core rows must be 2 mod 4 and at least six")
    active = 0
    for i in selected:
        active ^= rows[i]
    bits = active
    while bits:
        low = bits & -bits
        if 2*sum(bool(rows[i] & low) for i in selected) != size:
            raise ValueError("active column has incorrect weight")
        bits ^= low
    if any(2*(rows[i] & active).bit_count() != active.bit_count() for i in selected):
        raise ValueError("row margin changes")
    for i in selected:
        rows[i] ^= active
    return active


def _weighing_entry(size, weight, i, j):
    """Geramita–Pullman–Wallis recurrence, evaluated at one coordinate."""
    if weight == 0:
        return 0
    if weight == size:
        return (-1)**((i & j).bit_count() % 2)
    half = size//2
    if (i >= half) != (j >= half):
        if weight <= half:
            return 0
        sign = -1 if i >= half else 1
        return sign * _weighing_entry(half, half, i % half, j % half)
    remainder = weight-half if weight > half else weight
    return _weighing_entry(half, remainder, i % half, j % half)


def programmed_layer(m: int, rng: Random | None = None):
    """Build a layer with prescribed Gram eigenvectors; optionally randomize its free signs."""
    if type(m) is not int or m < 5 or m % 2 == 0:
        raise ValueError("m must be odd and at least five")
    multiplicity = (m-1)//2
    weight = multiplicity-multiplicity%2
    width = 1 << (weight-1).bit_length()
    types = (0, 3, 5, 6)*multiplicity
    count = len(types)
    layers = min(multiplicity//2, (count-width-1)//(4+multiplicity%2))
    if multiplicity % 2:
        layers -= layers % 2

    # The singleton labels have type zero. Each observation uses two
    # same-type labels so its contributions from exterior rows can cancel.
    zero = [i for i, kind in enumerate(types) if kind == 0]
    pairs = list(zip(zero[::2], zero[1::2]))[:layers]
    observation_pairs = []
    for kind in (3, 5, 6):
        members = [i for i, value in enumerate(types) if value == kind]
        observation_pairs.extend(zip(members[::2], members[1::2]))
    common = width//2
    extra = layers//2 if multiplicity % 2 else 0
    observation_pairs = observation_pairs[:common+extra]
    assert len(observation_pairs) == common+extra
    observations = {i for pair in observation_pairs for i in pair}
    singletons = {i for pair in pairs for i in pair}
    exterior = [i for i in range(count) if i not in observations and i not in singletons]
    helpers = exterior[:2*layers]
    pivot = exterior[-1]

    h = [[0]*count for _ in types]

    def set_edge(i, j, bit):
        h[i][j] = bit
        h[j][i] = bit ^ ((types[i] & types[j]).bit_count() % 2)

    for i in range(count):
        h[i][i] = int(types[i] == 0)
    for i, j in combinations(range(count), 2):
        bit = int(types[i] > types[j]) * ((types[i] & types[j]).bit_count() % 2)
        set_edge(i, j, bit)
    for a, b in observation_pairs:
        set_edge(a, b, 0)
        for i in exterior:
            set_edge(i, a, 0)
            set_edge(i, b, 1)
    for (a, b), (c, d) in combinations(observation_pairs, 2):
        for i, row_bit in ((a, 0), (b, 1)):
            for j, col_bit in ((c, 0), (d, 1)):
                set_edge(i, j, row_bit ^ col_bit)

    moves = []
    prescribed = set()
    for row, (u, v) in enumerate(pairs):
        p, q = helpers[2*row:2*row+2]
        for helper in (p, q):
            prescribed.add(frozenset((u, helper)))
            set_edge(u, helper, 0)
            set_edge(v, helper, 1)
        for column, (a, b) in enumerate(observation_pairs):
            if column < common:
                value = _weighing_entry(common, weight//2, row, column)
            else:
                value = int(row % 2 == 1 and column == common+row//2)
            set_edge(u, a, int(value > 0))
            set_edge(v, a, int(value < 0))
            if value:
                prescribed.add(frozenset((u, a)))
                set_edge(u, b, int(value > 0))
                set_edge(v, b, int(value < 0))
            else:
                set_edge(u, b, 1)
                set_edge(v, b, 1)
        selected = (3+2*u, 3+2*v, 3+2*p, 4+2*p, 3+2*q, 4+2*q)
        moves.append(PairMove(u, v, selected))
    if rng is not None:
        units = pairs + observation_pairs + [(i,) for i in exterior]
        for group, other in combinations(units, 2):
            if frozenset((group[0], other[0])) in prescribed or not rng.getrandbits(1):
                continue
            for i in group:
                for j in other:
                    h[i][j] ^= 1
                    h[j][i] ^= 1
    _complete_parities(types, h, pivot, 0)
    return _assemble(types, h), moves


def clone_energy_cascade(m: int, stages: int, rng: Random):
    """Successive single transvections, with one fresh anchor pair per bit."""
    if type(m) is not int or m < 5 or m % 2 == 0:
        raise ValueError("m must be odd and at least five")
    multiplicity = (m-1)//2
    if type(stages) is not int or not 1 <= stages < multiplicity.bit_length():
        raise ValueError("stage count must fit a full clone group")
    types = (0, 3, 5, 6)*multiplicity
    width = 1 << stages
    count = len(types)
    anchors = [i for i in range(count) if types[i] == 0][:2*stages]
    pivot = 1
    reserved = {*anchors, pivot}
    groups = []
    for kind in (0, 3, 5, 6):
        members = [i for i, value in enumerate(types) if value == kind and i not in reserved]
        groups.extend(tuple(members[i:i+width]) for i in range(0, len(members)-width+1, width))
    if (len(groups)*(width//2)) % 2:
        groups.pop()
    if not groups:
        raise ValueError("no complete clone groups remain")
    h = [[0]*count for _ in types]

    def set_edge(i, j, bit):
        h[i][j] = bit
        h[j][i] = bit ^ ((types[i] & types[j]).bit_count() % 2)

    for i in range(count):
        h[i][i] = int(types[i] == 0)
    for i, j in combinations(range(count), 2):
        bit = int(types[i] > types[j]) * ((types[i] & types[j]).bit_count() % 2)
        set_edge(i, j, bit)
    for left, right in combinations(groups, 2):
        bit = rng.getrandbits(1)
        for i in left:
            for j in right:
                set_edge(i, j, bit)

    moves = []
    for stage, (u, v) in enumerate(zip(anchors[::2], anchors[1::2])):
        selected = [3+2*u, 3+2*v]
        for group in groups:
            for index, label in enumerate(group):
                set_edge(u, label, 0)
                set_edge(v, label, 1)
                if (index >> stage) & 1 == 0:
                    selected.extend((3+2*label, 4+2*label))
        moves.append(PairMove(u, v, tuple(selected)))
    _complete_parities(types, h, pivot, 0)
    return _assemble(types, h), moves, groups


def twin_energy_step(m: int, rng: Random):
    """The one-stage case, with pairs of clone labels."""
    starter, moves, twins = clone_energy_cascade(m, 1, rng)
    return starter, moves[0], twins


def terminal_pair_move(m: int):
    """Choose a regular starter admitting a flip on one entry of every ordinary block."""
    if type(m) is not int or m < 5 or m % 2 == 0:
        raise ValueError("m must be odd and at least five")
    length = (m-1)//2
    types = (0, 3, 5, 6)*length
    target = 0 if length % 2 == 0 else (1 if length % 4 == 3 else -1)
    special = 3
    triangle = (0, 5, 6)
    orientation = [(kind & special).bit_count() % 2 for kind in types]
    h = []
    for i, left in enumerate(types):
        row = []
        for j, right in enumerate(types):
            pos, other = i//4, j//4
            if left == right:
                # Nearest neighbors on a cycle realize each regular graph
                # degree. At odd degree use the additional opposite matching.
                diagonal_positive = left == special
                degree = ((length+3*target)//2-1 if diagonal_positive
                          else (length+target)//2)
                distance = min((pos-other) % length, (other-pos) % length)
                positive = (diagonal_positive if pos == other else
                            distance <= degree//2 or
                            (degree % 2 == 1 and 2*distance == length))
            elif special in (left, right):
                # Fill the rectangle in its direction out of the distinguished
                # type, then transpose it to make the reverse edges symmetric.
                offset = (other-pos) % length if left == special else (pos-other) % length
                positive = offset < (length-target)//2
            else:
                positive = (triangle.index(right)-triangle.index(left)) % 3 == 1
            row.append(int(not positive) ^ orientation[i])
        h.append(row)
    starter = _assemble(types, h)
    selected = (0, 1, *(3+2*i+b for i, b in enumerate(orientation)))
    return starter, selected
