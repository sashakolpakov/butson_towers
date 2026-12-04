"""Prescribed cyclic correlations with an isolated reserve of unit switches."""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
from operator import index
from random import Random


@dataclass(frozen=True)
class Switch:
    lag: int
    unit: int
    u: int
    v: int

    def sites(self, m):
        triple = (self.u, (self.u + self.lag) % m, self.v)
        return triple + tuple((-i) % m for i in triple)

    def entries(self):
        return ((1, self.unit), (2, 1), (1, 1),
                (1, -self.unit), (2, -1), (1, -1))


def _check_lags(m, lags):
    if m < 2:
        raise ValueError("the cycle must have length at least two")
    if not lags or len(set(lags)) != len(lags) or any(
        not 1 <= lag <= m // 2 for lag in lags
    ):
        raise ValueError("use distinct lag representatives from 1 through floor(m/2)")


def coordinate_sums(word):
    sums = [0, 0, 0, 0]
    for axis, sign in word:
        sums[axis] += sign
    return tuple(sums)


def correlations(word, lags):
    values = {}
    for lag in lags:
        total = 0
        for i, (axis, sign) in enumerate(word):
            other_axis, other_sign = word[(i + lag) % len(word)]
            if axis == other_axis:
                total += sign * other_sign
        values[lag] = total
    return values


def four_sums(m):
    """Represent a positive length by four squares with same-parity middle roots."""
    if m <= 0:
        raise ValueError("expected a positive length")
    scale = 1
    reduced = m
    while reduced % 4 == 0:
        scale *= 2
        reduced //= 4
    # Now target is 1 or 2 modulo 4, hence is a sum of three squares.
    extra = int(reduced % 4 == 3)
    target = reduced - extra
    for i in range(isqrt(target // 3) + 1):
        for j in range(i, isqrt((target - i * i) // 2) + 1):
            rest = target - i * i - j * j
            k = isqrt(rest)
            if k * k == rest:
                roots = sorted((extra, i, j, k), reverse=True)
                odds = [r for r in roots if r % 2]
                evens = [r for r in roots if r % 2 == 0]
                if len(odds) == 2:
                    ordered = (evens[0], *odds, evens[1])
                else:
                    first = odds.pop(0)
                    ordered = (first, *odds, *evens)
                return tuple(scale * root for root in ordered)
    raise ArithmeticError("three-square representation missing")


def _edges(sites, m, lags):
    """Undirected tested edges internal to a set, with lags counted up to sign."""
    return {frozenset((a, (a + s) % m)) for a in sites for s in lags
            if (a + s) % m in sites}


def generate(m, lags, copies, seed=0, totals=None, *, isolated_fillers=True):
    """Plant 'copies' moves of each sign at each lag, then fill a balanced background.

    The two middle signed totals must have the same parity. Their combined
    support is invariant under negation. By default all filler sites are
    isolated at tested lags. The nonisolated option replays the older C_165
    example; filler-filler edges there can contribute at most one per filler
    site to each directed correlation. Small lengths may exhaust the space,
    and a single balanced random background may exceed the supplied reserve.
    """
    lags = tuple(lags)
    _check_lags(m, lags)
    if copies < 0:
        raise ValueError("copies must be nonnegative")
    roots = tuple(map(index, totals)) if totals is not None else four_sums(m)
    if len(roots) != 4 or sum(r * r for r in roots) != m:
        raise ValueError("expected four signed integer coordinate sums with squared norm m")
    a, b, c, d = roots
    if (b + c) % 2:
        raise ValueError("the middle two coordinate sums must have the same parity")

    rng = Random(seed)
    word = [(0, -1)] * m
    shifts = (0, *lags, *(-s for s in lags))
    blocked = {0}

    def reserve(sites):
        blocked.update((i + shift) % m for i in sites for shift in shifts)

    # Use reflected pairs for the whole of axes 1 and 2 and as much of
    # axis 3 as possible. A remaining odd axis-3 entry goes at zero.
    labels = []
    for axis, total in enumerate((b, c, d), start=1):
        labels.extend([(axis, -1 if total < 0 else 1)] * abs(total))
    if len(labels) % 2:
        word[0] = labels.pop()
        reserve((0,))
    half = list(range(1, (m - 1) // 2 + 1))
    rng.shuffle(half)
    available_fillers = iter(half)
    for offset in range(0, len(labels), 2):
        for j in available_fillers:
            pair = {j, -j % m}
            if isolated_fillers and (not pair.isdisjoint(blocked) or _edges(pair, m, lags)):
                continue
            word[j], word[-j] = labels[offset:offset + 2]
            reserve(pair)
            break
        else:
            raise ValueError("insufficient space for the signed filler sites")

    def candidates():
        labels = list(range(m))
        rng.shuffle(labels)
        return iter(labels)

    def choose(available, lag=None):
        for j in available:
            sites = {j, -j % m}
            required = set()
            if lag is not None:
                k = (j + lag) % m
                sites.update((k, -k % m))
                required = {frozenset((j, k)), frozenset((-j % m, -k % m))}
            count = 2 if lag is None else 4
            if len(sites) != count or not sites.isdisjoint(blocked):
                continue
            if _edges(sites, m, lags) == required:
                reserve(sites)
                return j
        raise ValueError("insufficient space for this isolated switch reserve")

    bank = []
    free_pairs = candidates()
    for lag in lags:
        anchors = candidates()
        for _ in range(copies):
            for unit in (1, -1):
                move = Switch(lag, unit, choose(anchors, lag), choose(free_pairs))
                for j, entry in zip(move.sites(m), move.entries()):
                    word[j] = entry
                bank.append(move)

    bulk = [i for i, (axis, _) in enumerate(word) if axis == 0]
    if len(bulk) < abs(a) or (len(bulk) - a) % 2:
        raise ValueError("insufficient dominant sites for the prescribed sum")
    for i in rng.sample(bulk, (len(bulk) + a) // 2):
        word[i] = (0, 1)
    return word, tuple(bank)


def apply_switch(word, lags, move):
    """Check the isolated six-site configuration, then change two axis labels in place."""
    m = len(word)
    lags = tuple(lags)
    _check_lags(m, lags)
    if move.lag not in lags or move.unit not in (-1, 1):
        raise ValueError("the switch must target a tested lag with unit sign")
    if not (0 <= move.u < m and 0 <= move.v < m):
        raise ValueError("switch sites must be canonical cyclic indices")
    sites = move.sites(m)
    u, y, v, nu, ny, _ = sites
    if len(set(sites)) != 6 or tuple(word[i] for i in sites) != move.entries():
        raise ValueError("wrong six-site axis or sign pattern")
    required = {frozenset((u, y)), frozenset((nu, ny))}
    if _edges(set(sites), m, lags) != required:
        raise ValueError("another tested edge lies inside the switch")
    for i in sites:
        for s in lags:
            for j in ((i - s) % m, (i + s) % m):
                if j not in sites and word[j][0] != 0:
                    raise ValueError("a tested neighbour outside the switch uses a rare axis")
    word[y], word[v] = word[v], word[y]


def zero_targets(word, bank, lags):
    """Return an adjusted copy and the chosen switches, or report a short reserve."""
    lags = tuple(lags)
    _check_lags(len(word), lags)
    before = correlations(word, lags)
    bank = tuple(bank)
    chosen = []
    for lag, value in before.items():
        unit = -1 if value > 0 else 1
        available = [move for move in bank if move.lag == lag and move.unit == unit]
        # At a half-turn the directed sum counts each unordered edge twice.
        weight = 2 if 2 * lag == len(word) else 1
        needed, remainder = divmod(abs(value), weight)
        if remainder:
            raise ArithmeticError("the half-turn correlation must be even")
        if len(available) < needed:
            raise ValueError(f"lag {lag} needs {needed} switches of sign {unit}")
        chosen.extend(available[:needed])
    adjusted = list(word)
    for move in chosen:
        apply_switch(adjusted, lags, move)
    if any(correlations(adjusted, lags).values()):
        raise ArithmeticError("a target correlation survived")
    if coordinate_sums(adjusted) != coordinate_sums(word):
        raise ArithmeticError("the coordinate totals changed")
    return adjusted, tuple(chosen)


def background_walk(m, sites, lags, target):
    """Yield exact small-control snapshots while pinning background signs.

    Fractions may grow along the walk. This replay makes no bit-complexity
    claim for large parameter values.
    """
    from sympy import Matrix

    lags = tuple(lags)
    _check_lags(m, lags)
    sites = tuple(sorted(sites))
    if not sites or len(set(sites)) != len(sites) or not (0 <= sites[0] <= sites[-1] < m):
        raise ValueError("expected a nonempty subset of canonical cyclic indices")
    if abs(target) > len(sites) or (len(sites) - target) % 2:
        raise ValueError("the target sum must be attainable by signs")

    weights = dict.fromkeys(sites, Fraction(target, len(sites)))
    yield weights.copy()
    k = len(lags)
    limit = (2 * k + 1) * (k + 1)
    while True:
        free = [i for i in sites if abs(weights[i]) < 1]
        if len(free) <= limit:
            return
        independent = []
        forbidden = set()
        for i in free:
            if i not in forbidden:
                independent.append(i)
                for t in lags:
                    forbidden.update(((i + t) % m, (i - t) % m))
                if len(independent) == k + 2:
                    break

        # On the independent set no quadratic term has both ends moving.
        slopes = [[1] * len(independent)]
        for t in lags:
            slopes.append([weights.get((i - t) % m, 0) + weights.get((i + t) % m, 0)
                           for i in independent])
        direction = [Fraction(r) for r in Matrix(slopes).nullspace()[0]]
        step = min(((1 if r > 0 else -1) - weights[i]) / r
                   for i, r in zip(independent, direction) if r)
        for i, r in zip(independent, direction):
            weights[i] += step * r
        yield weights.copy()


def round_background(weights, target, seed=0):
    """Make independent Bernoulli draws at the rational means, then restore the sum."""
    if sum(weights.values()) != target or (len(weights) - target) % 2:
        raise ValueError("the supplied weights must sum to an attainable sign total")
    rng = Random(seed)
    raw = {}
    for i, w in weights.items():
        if not isinstance(w, (int, Fraction)) or abs(w) > 1:
            raise ValueError("each weight must be a rational number in [-1,1]")
        if abs(w) == 1:
            raw[i] = int(w)
        else:
            probability = (1 + Fraction(w)) / 2
            raw[i] = 1 if rng.randrange(probability.denominator) < probability.numerator else -1

    restored = raw.copy()
    error = sum(raw.values()) - target
    overrepresented = 1 if error > 0 else -1
    # The originally fixed sites already have the prescribed contribution.
    # Among the rounded sites there are enough signs to remove the error.
    eligible = [i for i in weights if abs(weights[i]) < 1 and raw[i] == overrepresented]
    for i in eligible[:abs(error) // 2]:
        restored[i] *= -1
    return raw, restored


def composite_replay(*, even=False):
    """Reproduce the C_165 control or the signed, half-turn C_170 control."""
    if even:
        lags = (5, 85)
        word, bank = generate(170, lags, 2, seed=25, totals=(-11, -6, 2, -3))
    else:
        lags = (3, 5)
        word, bank = generate(165, lags, 1, seed=153, totals=(11, 2, 2, 6),
                              isolated_fillers=False)
    result, moves = zero_targets(word, bank, lags)
    return {
        "length": len(word),
        "coordinate_sums": coordinate_sums(result),
        "before": correlations(word, lags),
        "moves": [{"lag": m.lag, "unit": m.unit, "u": m.u, "v": m.v} for m in moves],
        "after": correlations(result, lags),
        "other_lags": correlations(result, (1, 2)),
    }


if __name__ == "__main__":
    import argparse
    import json

    parser = argparse.ArgumentParser(description=composite_replay.__doc__)
    parser.add_argument("--even", action="store_true", help="run the length-170 half-turn replay")
    print(json.dumps(composite_replay(even=parser.parse_args().even), indent=2))
