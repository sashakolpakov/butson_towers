"""Resample independent row pools, then test two surviving terminal lines."""

from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from operator import index
from random import Random

from sympy import Matrix

from .quaternary_fiber_selection import _word
from .quaternary_prefix_completion import complete_quaternary_prefix
from .quaternary_tail_candidates import _inner, _prefix_rows


@dataclass(frozen=True)
class TerminalSearchResult:
    status: str
    square: Matrix | None
    attempts: int
    resamplings: int


@dataclass(frozen=True)
class QuaternaryTerminalSearch:
    prefix: tuple
    active_conflict_sums: tuple[Fraction, ...]
    terminal_conflict_probabilities: tuple[Fraction, ...]
    terminal_masses: tuple[tuple[tuple[int, ...], Fraction], ...]
    _rows: tuple = field(repr=False)
    _active: tuple = field(repr=False)
    _terminal: tuple = field(repr=False)
    _conflicts: tuple = field(repr=False)

    @property
    def max_terminal_mass(self):
        return max(mass for _, mass in self.terminal_masses)

    @property
    def success_lower_bound(self):
        """One fresh attempt with unlimited active resampling, if certified."""
        alpha = self.max_terminal_mass
        if alpha == 1 or any(s > Fraction(1, 4) for s in self.active_conflict_sums):
            return None
        cost = sum(((1 + 4*s) * p for s, p in
                    zip(self.active_conflict_sums, self.terminal_conflict_probabilities)),
                   Fraction(0))
        return max(Fraction(0), 1 - cost / (1 - alpha))

    def search(self, *, max_attempts, max_resamplings, rng=None):
        """Try fresh independent starts with a total budget of pair redraws.

        Pass random.Random(seed) to reproduce a run. The status is 'completed',
        'attempt_limit', 'resampling_limit', or 'insufficient_terminal_lines'.
        The last three describe this search or its given pools. They leave
        completion of the original prefix open.
        """
        max_attempts, max_resamplings = index(max_attempts), index(max_resamplings)
        if min(max_attempts, max_resamplings) < 0:
            raise ValueError("the attempt and resampling budgets must be nonnegative")
        if len(self._terminal) < 2:
            return TerminalSearchResult("insufficient_terminal_lines", None, 0, 0)
        rng = Random() if rng is None else rng
        resamplings = 0
        for attempt in range(1, max_attempts + 1):
            chosen = [rng.choice(pool) for pool in self._active]
            bad = {(i, j) for i, j in combinations(range(len(chosen)), 2)
                   if chosen[j] in self._conflicts[chosen[i]]}
            while bad:
                if resamplings >= max_resamplings:
                    return TerminalSearchResult("resampling_limit", None, attempt, resamplings)
                pair = min(bad)
                for i in pair:
                    chosen[i] = rng.choice(self._active[i])
                resamplings += 1
                for i in pair:
                    for j, other in enumerate(chosen):
                        if i == j:
                            continue
                        edge = (min(i, j), max(i, j))
                        if other in self._conflicts[chosen[i]]:
                            bad.add(edge)
                        else:
                            bad.discard(edge)
            survivors = (label for label in self._terminal
                         if all(label not in self._conflicts[i] for i in chosen))
            if next(survivors, None) is None or next(survivors, None) is None:
                continue
            rows = self.prefix + tuple(self._rows[i] for i in chosen)
            square = complete_quaternary_prefix(rows)
            if square is None:
                raise ArithmeticError("two eligible terminal lines failed five-row completion")
            return TerminalSearchResult("completed", square, attempt, resamplings)
        return TerminalSearchResult("attempt_limit", None, max_attempts, resamplings)


def prepare_quaternary_terminal_search(prefix, active_pools, terminal_pool, *, width=None):
    """Prepare finite uniform pools for the five-missing-row completion test.

    Width N must be 2 modulo 4 and at least 6. There must be N-5-len(prefix)
    active pools and one terminal pool, all nonempty. Rows are integer exponents
    of i, each perpendicular to the supplied prefix. Repetitions and distinct
    phase representatives of the same line contribute their full multiplicity.
    An empty prefix requires width or an array of shape (0,N).
    """
    prefix, n = _prefix_rows(prefix, width)
    active_pools = tuple(active_pools)
    if n < 6 or n % 4 != 2 or len(active_pools) != n - 5 - len(prefix):
        raise ValueError("expected width N = 2 modulo 4, N >= 6, and N-5-len(prefix) active pools")
    rows, labels, pools = [], {}, []
    for pool in (*active_pools, terminal_pool):
        draws = []
        for raw in pool:
            word = _word(raw)
            if len(word) != n:
                raise ValueError("all candidate rows must have the prefix width")
            word = tuple((x - word[0]) % 4 for x in word)
            if word not in labels:
                if any(_inner(word, p) for p in prefix):
                    raise ValueError("every candidate row must be perpendicular to the prefix")
                labels[word] = len(rows)
                rows.append(word)
            draws.append(labels[word])
        if not draws:
            raise ValueError("each uniform pool must be nonempty")
        pools.append(tuple(draws))

    @lru_cache(maxsize=32768)
    def conflict(a, b):
        return bool(_inner(rows[a], rows[b]))

    counts = [Counter(pool) for pool in pools]
    neighbors = [set() for _ in rows]
    active_count = len(active_pools)
    sums = [Fraction(0)] * active_count
    terminal_risks = [Fraction(0)] * active_count
    for i, j in combinations(range(len(pools)), 2):
        failures = 0
        for a, count_a in counts[i].items():
            for b, count_b in counts[j].items():
                if conflict(min(a, b), max(a, b)):
                    neighbors[a].add(b)
                    neighbors[b].add(a)
                    failures += count_a * count_b
        risk = Fraction(failures, len(pools[i]) * len(pools[j]))
        if j == active_count:
            terminal_risks[i] = risk
        else:
            sums[i] += risk
            sums[j] += risk
    masses = tuple((rows[label], Fraction(count, len(pools[-1])))
                   for label, count in counts[-1].items())
    return QuaternaryTerminalSearch(prefix, tuple(sums), tuple(terminal_risks), masses,
                                    tuple(rows), tuple(pools[:-1]), tuple(counts[-1]),
                                    tuple(map(frozenset, neighbors)))
