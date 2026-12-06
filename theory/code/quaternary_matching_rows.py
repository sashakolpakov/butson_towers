"""Exact fourth-root row extension from cancellation matchings on coordinates."""

from dataclasses import dataclass
from operator import index

from .quaternary_fiber_selection import _word
from .quaternary_tail_candidates import _prefix_rows


_REAL = (1, 0, -1, 0)
_IMAG = (0, 1, 0, -1)


def _turn(word, components, phases):
    phases = _word(phases)
    if len(phases) != len(components):
        raise ValueError("supply one phase exponent for each component")
    result = list(word)
    for group, phase in zip(components, phases):
        for j in group:
            result[j] = (result[j] + phase) % 4
    return tuple(result)


@dataclass(frozen=True)
class MatchingRowPool:
    """A base row and independently rotatable coordinate components."""

    base: tuple
    components: tuple

    @property
    def projective_size(self):
        return 4 ** (len(self.components) - 1)

    def row(self, phases):
        """Rotate components by the supplied exponents in component order."""
        return _turn(self.base, self.components, phases)

    def select(self, constraints=()):
        """Find one row satisfying further exact inner products, or return None.

        Fixes the phase on the component of coordinate zero. Scores use
        integer real/imaginary parts. For c components, width N and s
        remaining rows, each DP layer has at most (2N+1)**(2s) states.
        """
        words = tuple(_word(row) for row in constraints)
        if any(len(row) != len(self.base) for row in words):
            raise ValueError("additional rows must have the pool width")
        if not words:
            return self.base
        scores = []
        for group in self.components:
            score = []
            for row in words:
                differences = [(self.base[j] - row[j]) % 4 for j in group]
                score.extend((sum(_REAL[e] for e in differences),
                              sum(_IMAG[e] for e in differences)))
            scores.append(tuple(score))
        zero = (0,) * (2 * len(words))
        initial = scores[0]
        current = {initial}
        layers = []
        for group, score in enumerate(scores[1:], 1):
            if not any(score):
                continue
            quarter = tuple(value for a, b in zip(score[::2], score[1::2])
                            for value in (-b, a))
            turns = (score, quarter, tuple(-v for v in score), tuple(-v for v in quarter))
            records = {}
            for previous in current:
                for phase, change in enumerate(turns):
                    nxt = tuple(a + b for a, b in zip(previous, change))
                    records.setdefault(nxt, (previous, phase))
            layers.append((group, records))
            current = records.keys()
        if zero not in current:
            return None
        phases = [0] * len(self.components)
        state = zero
        for group, records in reversed(layers):
            state, phases[group] = records[state]
        return self.row(phases)


def cancellation_matching_pool(prefix, matchings, *, width=None):
    """Build the full pool satisfying given row-indexed matchings.

    Prefix entries are exponents 0..3. Each mapping value lists unordered
    disjoint pairs covering the coordinates. Only the named rows have
    cancellation imposed. A contradictory cycle returns None. Unmatched
    rows can subsequently be passed to pool.select(). An empty mapping
    treats every coordinate as one component.
    """
    rows, n = _prefix_rows(prefix, width, 1)
    if n % 2:
        raise ValueError("a cancellation matching needs even width")
    edges = [[] for _ in range(n)]
    for pos, matching in matchings.items():
        pos = index(pos)
        if not 0 <= pos < len(rows):
            raise ValueError("matching refers to a missing prefix row")
        seen = set()
        for pair in matching:
            try:
                a, b = map(index, pair)
            except (TypeError, ValueError) as exc:
                raise ValueError("a matching edge needs two integer indices") from exc
            if not (0 <= a < n and 0 <= b < n) or a == b or a in seen or b in seen:
                raise ValueError("a matching must use distinct in-range coordinates")
            seen.update((a, b))
            gain = (2 + rows[pos][b] - rows[pos][a]) % 4
            edges[a].append((b, gain))
            edges[b].append((a, -gain))
        if len(seen) != n:
            raise ValueError("a matching must cover the entire row")
    phases = [None] * n
    components = []
    for root in range(n):
        if phases[root] is not None:
            continue
        phases[root] = 0
        stack, group = [root], []
        while stack:
            a = stack.pop()
            group.append(a)
            for b, gain in edges[a]:
                expected = (phases[a] + gain) % 4
                if phases[b] is None:
                    phases[b] = expected
                    stack.append(b)
                elif phases[b] != expected:
                    return None
        components.append(tuple(sorted(group)))
    return MatchingRowPool(tuple(phases), tuple(components))


def two_anchor_matching_pool(first, second):
    """Maximize the number of free components for two rows at N = 2 mod 4.

    Returns None exactly when no eligible fourth-root word exists. Otherwise
    the pool has N/2-1 components and 4**(N/2-2) projective words.
    """
    rows, n = _prefix_rows([first, second], None, 6)
    if n % 4 != 2:
        raise ValueError("the two-anchor criterion needs width 2 modulo 4")
    classes = [[] for _ in range(4)]
    for j, (a, b) in enumerate(zip(*rows)):
        classes[(b - a) % 4].append(j)
    if not all(classes):
        return None
    odd = next(e for e, group in enumerate(classes) if len(group) % 2)
    side = (odd + 1) % 4
    a = classes[odd].pop()
    c = classes[(odd + 2) % 4].pop()
    b, d = classes[side].pop(), classes[side].pop()
    common = [pair for group in classes for pair in zip(group[::2], group[1::2])]
    return cancellation_matching_pool(rows, {0: [*common, (a, b), (c, d)],
                                            1: [*common, (b, c), (d, a)]})


def _minimum_imbalances(types, sizes, budget):
    # Cost is the number of sites left over after pairing opposite phases.
    zero = (0,) * (2 * len(types[0]))
    reachable = {zero: 0}
    layers = []
    remaining_odd = sum(f % 2 for f in sizes)
    remaining_sites = sum(sizes)
    for label, size in zip(types, sizes):
        remaining_odd -= size % 2
        remaining_sites -= size
        cap = min(size, budget - remaining_odd)
        choices = []
        for length in range(size % 2, cap + 1, 2):
            for a in range(-length, length + 1):
                magnitude = length - abs(a)
                for b in ((-magnitude, magnitude) if magnitude else (0,)):
                    rotated = ((a, b), (-b, a), (-a, -b), (b, -a))
                    score = tuple(v for e in label for v in rotated[e])
                    choices.append((length, (a, b), score))
        predecessors = {}
        costs = {}
        for old, cost in reachable.items():
            for length, pair, score in choices:
                total = cost + length
                if total + remaining_odd > budget:
                    break
                new = tuple(x + y for x, y in zip(old, score))
                remaining = min(remaining_sites, budget - total)
                if any(abs(a) + abs(b) > remaining for a, b in zip(new[::2], new[1::2])):
                    continue
                if total < costs.get(new, budget + 1):
                    costs[new] = total
                    predecessors[new] = (old, pair)
        layers.append(predecessors)
        reachable = costs
    if zero not in reachable:
        return None
    key = zero
    answer = []
    for predecessors in reversed(layers):
        key, pair = predecessors[key]
        answer.append(pair)
    return tuple(reversed(answer))


def signature_extension_pool(prefix):
    """Find an eligible row with the fewest unpaired sites, or certify absence.

    Groups projectively identical prefix columns. A score DP on Gaussian
    integer imbalances tries increasing total budgets up to the proven rank
    bound. The cost is fixed-parameter in prefix height, which can be large.
    The returned disjoint pairs and the single remaining set can be rotated
    independently while preserving every supplied row.
    """
    rows, n = _prefix_rows(prefix, None, 1)
    if not rows or n % 2:
        raise ValueError("expected a nonempty even-width prefix")
    classes = {}
    for j in range(n):
        label = tuple((row[j] - rows[0][j]) % 4 for row in rows)
        classes.setdefault(label, []).append(j)
    types = list(classes)
    sizes = [len(classes[label]) for label in types]
    rank = len(rows)
    cap = min(n, 4 * len(types) * (2 * rank + 1) * rank**rank)
    budget = sum(f % 2 for f in sizes)
    while True:
        imbalances = _minimum_imbalances(types, sizes, budget)
        if imbalances is not None:
            break
        if budget == cap:
            return None
        budget = min(cap, max(2, 2 * budget))
    base = list(rows[0])
    pairs, residual = [], []
    for label, (a, b) in zip(types, imbalances):
        group = classes[label]
        # The imbalance uses conjugate phases of the new normalized word.
        used = 0
        for exponent, count in ((0 if a >= 0 else 2, abs(a)), (3 if b >= 0 else 1, abs(b))):
            for j in group[used:used + count]:
                base[j] = (base[j] + exponent) % 4
                residual.append(j)
            used += count
        for j, k in zip(group[used::2], group[used + 1::2]):
            base[k] = (base[k] + 2) % 4
            pairs.append((j, k))
    if residual:
        pairs.append(tuple(residual))
    base_phase = base[0]
    return MatchingRowPool(tuple((e - base_phase) % 4 for e in base),
                           tuple(sorted(pairs, key=min)))


def extend_after_uniform_row(prefix, witness, next_row):
    """Apply the four-site sufficient test after an eligible next row.

    Given two individually eligible rows, return a word perpendicular to the
    prefix and next_row if a native type has the required two large phase
    counts. None means this sufficient test did not apply. All row data are
    fourth-root exponents. The construction uses no random draws.
    """
    rows, n = _prefix_rows(prefix, None, 1)
    if not rows or n % 2:
        raise ValueError("expected a nonempty even-width prefix")
    witness, next_row = _word(witness), _word(next_row)
    _prefix_rows((*rows, witness), n)
    _prefix_rows((*rows, next_row), n)
    phase = tuple((y - p) % 4 for y, p in zip(next_row, rows[0]))
    classes, imbalance = {}, {}
    for j in range(n):
        label = tuple((row[j] - rows[0][j]) % 4 for row in rows)
        classes.setdefault(label, [[], [], [], []])[phase[j]].append(j)
        tally = imbalance.setdefault(label, [0, 0])
        e = (rows[0][j] - witness[j]) % 4
        tally[0] += _REAL[e]
        tally[1] += _IMAG[e]
    budget = sum(abs(a) + abs(b) for a, b in imbalance.values())
    packet_count = (budget + 4 * len(classes)) // 2
    threshold = 2 * packet_count + budget
    frequent = next(((groups, a, b) for groups in classes.values()
                     for a in (0, 2) for b in (1, 3)
                     if min(len(groups[a]), len(groups[b])) >= threshold), None)
    if frequent is None:
        return None
    groups, a, b = frequent
    packets = [(groups[a].pop(), groups[a].pop(), groups[b].pop(), groups[b].pop())
               for _ in range(packet_count)]
    conjugate = [0] * n
    for label, groups in classes.items():
        re, im = imbalance[label]
        for e, size in ((0 if re >= 0 else 2, abs(re)), (1 if im >= 0 else 3, abs(im))):
            remaining = size
            for sites in groups:
                taken = min(len(sites), remaining)
                for _ in range(taken):
                    conjugate[sites.pop()] = e
                remaining -= taken
        leftover = []
        for sites in groups:
            if len(sites) % 2:
                leftover.append(sites.pop())
            for j in sites[1::2]:
                conjugate[j] = 2
        for j in leftover[1::2]:
            conjugate[j] = 2
    for _, j, _, l in packets:
        conjugate[j] = conjugate[l] = 2
    powers = [(v + e) % 4 for v, e in zip(conjugate, phase)]
    re = sum(_REAL[v] for v in powers)
    im = sum(_IMAG[v] for v in powers)
    if re % 2 or im % 2 or (abs(re) + abs(im)) // 2 > packet_count:
        raise ArithmeticError("packet bound requires two balanced unit words")
    rotations = {}
    for e in range(4):
        terms = [(a+e)%4, (a+e+1)%4, (b+e+2)%4, (b+e+3)%4]
        rotations[sum(_REAL[v] for v in terms), sum(_IMAG[v] for v in terms)] = e
    corrections = [(-2 if re > 0 else 2, 0)] * (abs(re)//2)
    corrections += [(0, -2 if im > 0 else 2)] * (abs(im)//2)
    for sites, correction in zip(packets, corrections):
        rotation = rotations[correction]
        for offset, j in enumerate(sites):
            conjugate[j] = (rotation + offset) % 4
    return tuple((p - z) % 4 for p, z in zip(rows[0], conjugate))
