"""Build four symmetric binary words with prescribed sums and cyclic correlations divisible by 16."""

from argparse import ArgumentParser
from dataclasses import dataclass
from operator import index

import numpy as np

from .singleton_wrap_readout import audit


@dataclass(frozen=True)
class SymmetricQuartet:
    length: int
    rows: tuple[int, ...]  # Bit t denotes a negative entry at position t.
    switches: int
    max_abs: int
    zero_shifts: int


def _fold(sites, length):
    return np.minimum(sites % length, -sites % length)


def _targets(length, sums):
    normalized = np.asarray([g if g % 4 == length % 4 else -g for g in sums])
    u = (normalized - 1) // 2
    z = (u.sum() - 2 * u) // 4
    signs = np.array([1, -1, -1, -1]) * (-1) ** (length // 2 % 2)
    d = z * signs
    totals = np.array([d[0] + d[1], d[2] + d[3], d[0] - d[1], d[2] - d[3]])
    return z, totals, normalized


def _totals(positive, twisted, y):
    return np.array([word[1:][y[1:] == group].sum()
                     for word in (positive, twisted) for group in (0, 1)])


def _start(length, endpoint, sites, y, targets, seed):
    """Three X bits suffice to prescribe the attainable residues of the four sums."""
    v = np.random.default_rng(seed).integers(2, size=len(sites))
    v[0] = 0
    x = v[_fold(sites + 1, length)] ^ v[_fold(sites - 1, length)]
    half = _fold(sites * pow(2, -1, length), length)
    eta = x[half] ^ y[half]
    for shift in (1, endpoint, endpoint + 1):
        eta ^= v[_fold(sites + shift, length)] ^ v[_fold(sites - shift, length)]
    pivots = (1, 2, endpoint + 1)
    corrections = [
        (sites == _fold(2 * t, length)) ^ y[_fold(sites + t, length)] ^ y[_fold(sites - t, length)]
        for t in pivots
    ]
    for choice in range(8):
        axis = x.copy()
        sign_bits = eta.copy()
        for j, t in enumerate(pivots):
            if choice & (1 << j):
                axis[t] ^= 1
                sign_bits ^= corrections[j]
        positive = 1 - 2 * sign_bits
        twisted = 1 - 2 * (sign_bits ^ axis)
        residual = _totals(positive, twisted, y) - targets
        if np.all(residual % 4 == 0):
            return axis, positive, twisted, residual
    return None


def _switch_sites(length, y, *, whole_cycle=False):
    endpoint = int(y.sum())
    lo, hi = (1, len(y)) if whole_cycle else ((68 * length + 999) // 1000, 12 * length // 100)
    t = np.arange(lo, hi, dtype=np.int64)
    common = _fold(np.stack([2*t-2, 2*t+2, t-endpoint, t+endpoint, t-endpoint-1, t+endpoint+1]), length)
    extra = _fold(np.stack([t-1, t+1]), length)
    all_sites = np.vstack([common, extra])
    unique = np.all(np.diff(np.sort(all_sites, axis=0), axis=0) != 0, axis=0)
    valid = unique & np.all(all_sites != 0, axis=0)
    for group in (common, all_sites):
        valid &= y[group].sum(axis=0) % 2 == 0
    return common[:, valid], all_sites[:, valid]


def _columns(axis, positive, y, length):
    labels = axis + 2*y
    orientation = positive * (1 - 2 * ((labels != 0) ^ bool(length // 2 % 2)))
    return orientation[..., None] * (1 - 2 * (labels[..., None] == np.arange(4)))


def _candidate_changes(length, axis, positive, y, columns, positions, shifts):
    """Exact changes to row sums and correlations, in units of four and sixteen."""
    next_axes = axis[positions].copy()
    next_axes[:, -2:] ^= 1
    delta = _columns(next_axes, -positive[positions], y[positions], length) - columns[positions]
    margin = 2 * delta.sum(axis=1)
    # Sorted keys locate neighbours inside each candidate's own eight-site support.
    offsets = np.arange(len(positions))[:, None] * len(y)
    keys = (positions + offsets).ravel()
    order = np.argsort(keys)
    sorted_keys = keys[order]
    changes = [margin // 4]
    for shift in shifts:
        change = np.zeros(len(positions), dtype=np.int64)
        for signed_shift in (shift, -shift):
            neighbours = _fold(positions + signed_shift, length)
            neighbour_keys = neighbours + offsets
            slot = np.minimum(np.searchsorted(sorted_keys, neighbour_keys), len(order) - 1)
            present = sorted_keys[slot] == neighbour_keys
            inner = delta.reshape(-1, 4)[order[slot]] * present[..., None]
            # The reflected copy doubles each old-column term. The inner product
            # of the two changes is counted once across the two displacement signs.
            change += np.sum(delta * (2 * columns[neighbours] + inner), axis=(1, 2))
        if np.any(change % 16):
            raise ArithmeticError("a switch broke the correlation congruence")
        changes.append(change[:, None] // 16)
    return np.concatenate(changes, axis=1)


def _best_move(length, residual, changes, positions, shifts):
    """Try a single switch, then two whose effects on these statistics add."""
    current = residual @ residual
    next_scores = np.sum((residual + changes)**2, axis=1)
    best = int(np.argmin(next_scores))
    if next_scores[best] < current:
        return (best,)
    pair_scores = next_scores[:, None] + next_scores - current + 2 * (changes @ changes.T)
    pair_scores[np.tril_indices(len(changes))] = current
    improving = np.flatnonzero(pair_scores < current)
    if not len(improving):
        return ()
    # Only the cheapest pairs are needed for this bounded search.
    if len(improving) > 256:
        improving = improving[np.argpartition(pair_scores.flat[improving], 255)[:256]]
    for flat in improving[np.argsort(pair_scores.flat[improving])]:
        i, j = divmod(int(flat), len(changes))
        first, second = positions[i], positions[j]
        displacements = np.concatenate([first[:, None] - second, first[:, None] + second])
        if not np.any(np.isin(_fold(displacements, length), (0, *shifts))):
            return i, j
    return ()


def _match_shifts(length, initial_axis, initial_signs, y, shifts, seed, attempts):
    """Include the four margins in the objective throughout the repair."""
    _, support = _switch_sites(length, y, whole_cycle=True)
    supports = support.T
    rng = np.random.default_rng(seed)
    for _ in range(attempts):
        axis, signs = initial_axis.copy(), initial_signs.copy()
        columns = _columns(axis, signs, y, length)
        columns[0] = 1
        literal = np.concatenate([columns, columns[:0:-1]])
        residual = np.array([0]*4 + [np.sum(literal * np.roll(literal, k, axis=0)) // 16 for k in shifts])
        count = 0
        while np.any(residual) and len(supports):
            candidates = supports[rng.choice(len(supports), min(768, len(supports)), replace=False)]
            changes = _candidate_changes(length, axis, signs, y, columns, candidates, shifts)
            move = _best_move(length, residual, changes, candidates, shifts)
            if not move:
                break
            for i in move:
                p = candidates[i]
                axis[p[-2:]] ^= 1
                signs[p] *= -1
                columns[p] = _columns(axis[p], signs[p], y[p], length)
                residual += changes[i]
                count += 1
        if not np.any(residual):
            return axis, signs, count
    return None


def build(sums, *, seed=21, zero_shifts=(), attempts=4):
    """Build a finite witness, or return None when the improving moves run out.

    Nonzero cyclic shifts may have either sign. The optional repair tries at
    most attempts sampled descent paths from the same exact-margin quartet.
    """
    sums = tuple(map(index, sums))
    if len(sums) != 4 or any(g % 2 == 0 for g in sums):
        raise ValueError("expected four odd row sums")
    length = sum(g*g for g in sums) // 4
    shifts = tuple(sorted({min(k % length, -k % length) for k in map(index, zero_shifts)}))
    if 0 in shifts:
        raise ValueError("a requested zero shift is zero modulo the length")
    attempts = index(attempts)
    if attempts < 1:
        raise ValueError("attempts must be positive")
    z, targets, normalized = _targets(length, sums)
    endpoint = (13 * length + 50) // 100
    endpoint += (int(z[2] + z[3]) - endpoint) % 2
    sites = np.arange(length // 2 + 1, dtype=np.int64)
    if endpoint < 4 or endpoint + 1 >= len(sites):
        return None
    y = ((sites > 0) & (sites <= endpoint)).astype(np.int64)
    initial = _start(length, endpoint, sites, y, targets, seed)
    if initial is None:
        return None
    axis, positive, twisted, residual = initial
    common, all_sites = _switch_sites(length, y)
    switches = 0
    while np.any(residual):
        if all_sites.shape[1] == 0:
            return None
        changes = np.stack([
            -2 * np.sum(word[positions] * (y[positions] == group), axis=0)
            for positions, word in ((all_sites, positive), (common, twisted))
            for group in (0, 1)
        ])
        score = np.sum((residual[:, None] + changes) ** 2, axis=0)
        best = np.argmin(score)
        if score[best] >= residual @ residual:
            return None
        axis[all_sites[-2:, best]] ^= 1
        positive[all_sites[:, best]] *= -1
        twisted[common[:, best]] *= -1
        residual += changes[:, best]
        switches += 1

    if shifts:
        fitted = _match_shifts(length, axis, positive, y, shifts, seed, attempts)
        if fitted is None:
            return None
        axis, positive, extra_switches = fitted
        switches += extra_switches
    columns = _columns(axis, positive, y, length)
    columns[0] = 1
    rows = []
    for i, word in enumerate(columns.T):
        literal = np.concatenate([word, word[:0:-1]])
        if normalized[i] != sums[i]:
            literal = -literal
        rows.append(int.from_bytes(np.packbits(literal < 0, bitorder="little").tobytes(), "little"))
    actual, correlations = audit(length, rows)
    if (actual != sums or any(value % 16 for value in correlations[1:])
            or any(correlations[k] for k in shifts)):
        raise ArithmeticError("physical row sums or correlations failed verification")
    return SymmetricQuartet(length, tuple(rows), switches,
                           max(map(abs, correlations[1:]), default=0), correlations[1:].count(0))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("sums", nargs=4, type=int)
    parser.add_argument("--seed", type=int, default=21)
    parser.add_argument("--zero-shifts", nargs="+", type=int, default=(), help="require zero cyclic correlations here")
    parser.add_argument("--attempts", type=int, default=4, help="sampled descent paths for prescribed shifts")
    args = parser.parse_args()
    try:
        result = build(args.sums, seed=args.seed, zero_shifts=args.zero_shifts, attempts=args.attempts)
    except ValueError as error:
        parser.error(str(error))
    if result is None:
        parser.exit(1, "This finite run exhausted its improving switches.\n")
    requested = f" verified_zero_shifts={tuple(args.zero_shifts)}" if args.zero_shifts else ""
    print(f"length={result.length} sums={tuple(args.sums)} switches={result.switches} "
          f"shifts={result.length // 2} max_abs={result.max_abs} zero_shifts={result.zero_shifts}{requested}")


if __name__ == "__main__":
    main()
