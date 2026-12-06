"""Generate fourth-root row pools and select mutually orthogonal representatives."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from operator import index

import numpy as np

from .cyclic_support_parity import AffineBits, _affine
from .quaternary_fiber_selection import _word
from .quaternary_simplex_completion import _check_rows, complete_quaternary_last_three
from .quaternary_tail_candidates import _inner, _prefix_rows, select_binary_section


def _mask_bits(mask, width):
    try:
        bits = index(mask)
    except TypeError:
        try:
            entries = tuple(map(index, mask))
        except TypeError as exc:
            raise ValueError("expected a packed mask or a binary sequence") from exc
        if len(entries) != width or any(bit not in (0, 1) for bit in entries):
            raise ValueError("the mask needs one binary entry per nonfirst column")
        return sum(bit << j for j, bit in enumerate(entries))
    if bits < 0 or bits.bit_length() > width:
        raise ValueError("packed mask has a bit outside the nonfirst columns")
    return bits


@dataclass(frozen=True)
class QuaternaryRowPool:
    width: int
    mask: int
    signs: AffineBits
    _checks: tuple[tuple[int, int, int, int], ...]

    def parity_signs(self):
        """Stream packed negative-sign masks in reflected Gray-code order."""
        x = self.signs.particular
        yield x
        for j in range(1, self.signs.count):
            x ^= self.signs.basis[(j & -j).bit_length() - 1]
            yield x

    def eligible_rows(self):
        """Yield exactly the exponent rows on this mask orthogonal to the prefix."""
        for x in self.parity_signs():
            for differing, fixed_sign, real_half, imag_half in self._checks:
                negative = x ^ fixed_sign
                if ((negative & differing).bit_count() != imag_half
                        or (negative & ~differing).bit_count() != real_half):
                    break
            else:
                yield (0,) + tuple(((self.mask >> j) & 1) + 2*((x >> j) & 1)
                                   for j in range(self.width-1))


def prepare_quaternary_row_pool(prefix, mask):
    """Solve the sign parities for one new independent, admissible support.

    Prefix entries are exponents 0..3; the first row and column are zero.
    A mask contains only the N-1 nonfirst coordinates, either as binary
    entries in column order or as an integer whose bit zero is column 1.
    With d=N-len(prefix) >= 2, pool.signs.count is exactly 2**(d-2).
    Invalid or dependent supports raise ValueError. A valid support can
    have an empty stream of eligible rows.
    """
    rows, n = _prefix_rows(prefix, None)
    missing = n - len(rows)
    if not rows or n % 4 != 2 or missing < 2:
        raise ValueError("expected a nonempty width-N prefix, N = 2 modulo 4, with at least two missing rows")
    if any(rows[0]) or any(row[0] for row in rows):
        raise ValueError("the first row and first column must have exponent zero")
    b = _mask_bits(mask, n-1)
    if b.bit_count() % 2:
        raise ValueError("an admissible imaginary mask must have even weight")
    equations = [((1 << (n-1))-1, 1), (b, (b.bit_count()//2) % 2)]
    checks = []
    for i, row in enumerate(rows):
        old_mask = sum((e & 1) << j for j, e in enumerate(row[1:]))
        old_sign = sum((e >> 1) << j for j, e in enumerate(row[1:]))
        if i:
            if not (old_mask & b).bit_count() % 2:
                raise ValueError("the new mask must meet each nonfirst prefix mask in an odd number of sites")
            equations.append((old_mask, (old_sign & b).bit_count() % 2))
        differing = old_mask ^ b
        imag_count = differing.bit_count()
        # Multiplication by the conjugate of the old row adds a minus sign
        # where only that row is imaginary. The first coordinate stays +1.
        checks.append((differing, old_sign ^ (old_mask & ~b), (n-imag_count)//2, imag_count//2))
    signs = _affine(n-1, equations)
    if signs is None or len(signs.basis) != missing-2:
        raise ValueError("the prescribed and new nonfirst masks must be linearly independent")
    return QuaternaryRowPool(n, b, signs, tuple(checks))


@dataclass(frozen=True)
class RowPoolConflicts:
    sizes: tuple[int, ...]
    empty_positions: tuple[int, ...]
    probabilities: tuple[tuple[Fraction, ...], ...] | None
    position_sums: tuple[Fraction, ...] | None

    @property
    def meets_quarter_bound(self):
        return self.position_sums is not None and all(p <= Fraction(1, 4) for p in self.position_sums)


def _line(entries):
    row = _word(entries)
    return tuple((x - row[0]) % 4 for x in row)


def _conflict_report(pools, neighbors=None):
    sizes = tuple(sum(pool.values()) for pool in pools)
    empty = tuple(i for i, size in enumerate(sizes) if not size)
    if empty:
        return RowPoolConflicts(sizes, empty, None, None)

    risks = [[Fraction(0) for _ in pools] for _ in pools]
    for i, j in combinations(range(len(pools)), 2):
        failures = 0
        for a, weight_a in pools[i].items():
            for b, weight_b in pools[j].items():
                if _inner(a, b):
                    failures += weight_a * weight_b
                    if neighbors is not None:
                        neighbors[a].add(b)
                        neighbors[b].add(a)
        risks[i][j] = risks[j][i] = Fraction(failures, sizes[i] * sizes[j])
    probabilities = tuple(map(tuple, risks))
    sums = tuple(sum(row, Fraction(0)) for row in risks)
    return RowPoolConflicts(sizes, (), probabilities, sums)


def quaternary_row_pool_conflicts(pools):
    """Exact pair risks for independent uniform draws from the supplied row lists.

    Empty positions make a joint selection infeasible, so probabilities and
    position sums are undefined (None). A repeated entry counts with its
    multiplicity. Missing the sufficient quarter bound leaves selection open.
    """
    pools = tuple(Counter(map(_line, pool)) for pool in pools)
    if len({len(row) for pool in pools for row in pool}) > 1:
        raise ValueError("all supplied rows must have a common width")
    return _conflict_report(pools)


@dataclass(frozen=True)
class RowPoolSelection:
    conflicts: RowPoolConflicts
    frame: tuple[tuple[int, ...], ...] | None
    square: tuple[tuple[int, ...], ...] | None


def _compatible_choices(pinned, domains, neighbors):
    def branches(chosen, available):
        i = min(available, key=lambda j: (len(available[j]), j))
        for row in available[i]:
            smaller = {j: tuple(b for b in options if b not in neighbors[row])
                       for j, options in available.items() if j != i}
            if all(smaller.values()):
                yield {**chosen, i: row}, smaller

    # Resume a branch only after its predecessor is exhausted. The number of
    # pools can exceed the interpreter's recursion limit.
    stack = [iter([(pinned, domains)])]
    while stack:
        state = next(stack[-1], None)
        if state is None:
            stack.pop()
            continue
        chosen, available = state
        if not available:
            return chosen
        stack.append(branches(chosen, available))
    raise ArithmeticError("certified pools have no compatible selection after pinning")


def _weighted_choices(pinned, domains, pools, neighbors, missing):
    # Rank the original lines before removing conflicts with pinned positions.
    top, outside = {}, {}
    for i, options in domains.items():
        modes = {row for row, _ in pools[i].most_common(2)}
        top[i] = tuple(row for row in options if row in modes)
        outside[i] = tuple(row for row in options if row not in modes)
    forced = tuple(i for i in domains if not top[i])
    optional = tuple(i for i in domains if top[i] and outside[i])
    k = len(domains)
    limit = 3 * missing + isqrt(9 * missing * (missing + k))
    for count in range(min(len(optional), limit - len(forced)) + 1):
        for extra in combinations(optional, count):
            exceptions = forced + extra
            remaining = tuple(i for i in domains if i not in exceptions)
            for rows in product(*(outside[i] for i in exceptions)):
                if any(b in neighbors[a] for a, b in combinations(rows, 2)):
                    continue
                forbidden = {b for row in rows for b in neighbors[row]}
                binary = [tuple(row for row in top[i] if row not in forbidden) for i in remaining]
                if not all(binary):
                    continue
                section = select_binary_section(binary) if binary else ()
                if section is not None:
                    return {**pinned, **dict(zip(exceptions, rows)), **dict(zip(remaining, section))}
    raise ArithmeticError("certified pools have no section within the weighted exception bound")


def select_quaternary_row_pools(prefix, pools, *, width=None):
    """Select one projective line per pool when every incident risk sum is <= 1/4.

    Supply finite lists of exponent words perpendicular to the orthogonal prefix.
    Repetitions, including global phase changes, contribute their multiplicity.
    An empty prefix needs an explicit width or a two-dimensional array.
    If certified, frame starts with the original prefix and continues in pool
    order with representatives whose first exponent is zero. For weighted
    residual pools the search tests the two most probable original lines,
    then allows a bounded number of exceptions. At even width
    with at most three missing rows, square gives a verified full completion.
    An empty pool or a missed sufficient bound returns the exact conflict
    report and no witness. The latter leaves existence open.
    """
    prefix, n = _prefix_rows(prefix, width, minimum_width=1)
    pools = tuple(Counter(map(_line, pool)) for pool in pools)
    lines = {row for pool in pools for row in pool}
    if any(len(row) != n for row in lines):
        raise ValueError("every candidate must have the prefix width")
    if any(_inner(row, other) for row in lines for other in prefix):
        raise ValueError("every candidate must be perpendicular to the prefix")

    neighbors = defaultdict(set)
    report = _conflict_report(pools, neighbors)
    if not report.meets_quarter_bound:
        return RowPoolSelection(report, None, None)

    pinned = {}
    for i, pool in enumerate(pools):
        row, count = pool.most_common(1)[0]
        if 2 * count >= report.sizes[i]:
            pinned[i] = row
    for i, j in combinations(pinned, 2):
        if pinned[j] in neighbors[pinned[i]]:
            # This pair alone spends both quarter budgets. Every other
            # atom of j is compatible with every atom in every other pool.
            pinned[j] = next(row for row in pools[j] if row != pinned[j])

    forbidden = {b for row in pinned.values() for b in neighbors[row]}
    domains = {i: tuple(row for row in pool if row not in forbidden)
               for i, pool in enumerate(pools) if i not in pinned}
    if len(domains) >= 2 and any(len(set(pools[i].values())) > 1 for i in domains):
        chosen = _weighted_choices(pinned, domains, pools, neighbors, n - len(prefix) - len(pools))
    else:
        chosen = _compatible_choices(pinned, domains, neighbors)
    frame = prefix + tuple(chosen[i] for i in range(len(pools)))
    square = frame if len(frame) == n else None
    if n % 2 == 0 and 0 < n - len(frame) <= 3:
        data = np.asarray(frame, dtype=np.int64).reshape(-1, n)
        completed = complete_quaternary_last_three(data)
        _check_rows(completed, "completion")
        square = tuple(tuple(map(int, row)) for row in completed)
    return RowPoolSelection(report, frame, square)
