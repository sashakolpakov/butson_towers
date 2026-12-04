"""Solve the cyclic correlation congruences modulo 16 on fixed singleton axes."""

from dataclasses import dataclass
from operator import index

from theory.code.singleton_wrap_readout import audit


@dataclass(frozen=True)
class OrientationLift:
    rank: int
    rows: tuple[int, ...] | None
    flip_sites: tuple[int, ...]
    incompatible_lags: tuple[int, ...]


def _unused_pools(length, rows):
    """Pool indices 0,1 are the axes of the first plane and 2,3 of the second."""
    pool_at_site = []
    pools = [0] * 4
    for t in range(1, length // 2 + 1):
        reflected = tuple(((row >> t) ^ (row >> (length - t))) & 1 for row in rows)
        first = reflected[0]
        if reflected != (first, first, 1 - first, 1 - first):
            raise ValueError(f"invalid singleton reflection at site {t}")
        # A plane that changes sign under reflection contributes zero to its row sums.
        unused = 1 - first
        left = 2 * unused
        axis = ((rows[left] ^ rows[left + 1]) >> t) & 1
        pool = left + axis
        pool_at_site.append(pool)
        pools[pool] |= (1 << t) | (1 << (length - t))
    return pool_at_site, pools


def _flip_columns(length, pool_at_site, pools):
    """Each distinct same-pool pair contributes at the lags ±(t-u), ±(t+u).

    The parity of R/8 changes when exactly one endpoint flips. Thus these
    columns add over F_2 even when several selected sites share a pair.
    """
    full = (1 << length) - 1
    positive_lags = (1 << (length // 2)) - 1
    for t, pool in enumerate(pool_at_site, 1):
        # Multiply A_i - b_t by b_t = z^t + z^(-t) in F_2[C_m].
        others = pools[pool] ^ (1 << t) ^ (1 << (length - t))
        forward = ((others << t) & full) | (others >> (length - t))
        backward = (others >> t) | ((others << (length - t)) & full)
        yield ((forward ^ backward) >> 1) & positive_lags


def _column_basis(columns):
    """Eliminate columns, tracking their preimages in the original coordinates."""
    basis = {}
    for site, column in enumerate(columns):
        combination = 1 << site
        while column:
            pivot = column.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = column, combination
                break
            previous, preimage = basis[pivot]
            column ^= previous
            combination ^= preimage

    return basis


def _reduce(basis, vector):
    residual = solution = 0
    while vector:
        pivot = vector.bit_length() - 1
        if pivot in basis:
            column, combination = basis[pivot]
            vector ^= column
            solution ^= combination
        else:
            bit = 1 << pivot
            residual |= bit
            vector ^= bit
    return residual, solution


def _solve(columns, target):
    basis = _column_basis(columns)
    residual, solution = _reduce(basis, target)
    if not residual:
        return len(basis), solution, 0

    # Pick one surviving free lag bit. Back-substitution on the transpose
    # extends it to a linear functional that vanishes on every flip column.
    dual = residual & -residual
    for pivot in sorted(basis):
        column, _ = basis[pivot]
        if (dual & column).bit_count() % 2:
            dual |= 1 << pivot
    return len(basis), 0, dual


def _reference(length, rows):
    length = index(length)
    if length <= 0 or length % 2 == 0:
        raise ValueError("expected a positive odd length")
    rows = tuple(map(index, rows))
    sums, correlations = audit(length, rows)
    pool_at_site, pools = _unused_pools(length, rows)
    if any(value % 8 for value in correlations[1:]):
        raise ValueError("expected every nonzero cyclic correlation divisible by eight")
    target = sum(((value // 8) % 2) << i for i, value in enumerate(correlations[1:]))
    return rows, sums, target, pool_at_site, pools


def lift_unused_orientations(length, rows):
    """Keep axes, selected-plane signs and row sums; decide 16 | R(s) for every s>0.

    Input rows have the packed singleton-wrap convention. A successful result
    contains the four checked rows and the flipped positive sites. Otherwise the
    listed positive lags have odd joint parity R(s)/8 for every orientation.
    Site and lag labels start at one. Exact row orthogonality is not required.
    """
    length = index(length)
    rows, sums, target, pool_at_site, pools = _reference(length, rows)
    rank, solution, dual = _solve(_flip_columns(length, pool_at_site, pools), target)
    if dual:
        if (dual & target).bit_count() % 2 != 1 or any(
            (dual & col).bit_count() % 2 for col in _flip_columns(length, pool_at_site, pools)
        ):
            raise ArithmeticError("invalid dual lag certificate")
        lags = tuple(t for t in range(1, length // 2 + 1) if dual & (1 << (t - 1)))
        return OrientationLift(rank, None, (), lags)

    corrected = list(rows)
    sites = []
    for t, pool in enumerate(pool_at_site, 1):
        if solution & (1 << (t - 1)):
            sites.append(t)
            left = 2 * (pool // 2)
            reflected_pair = (1 << t) | (1 << (length - t))
            corrected[left] ^= reflected_pair
            corrected[left + 1] ^= reflected_pair
    new_sums, new_correlations = audit(length, corrected)
    if new_sums != sums or any(value % 16 for value in new_correlations[1:]):
        raise ArithmeticError("lift failed its physical row-sum or correlation check")
    return OrientationLift(rank, tuple(corrected), tuple(sites), ())


@dataclass(frozen=True)
class JointOrientationLift:
    rows: tuple[int, ...] | None
    occupied_flip_sites: tuple[int, ...]
    unused_flip_sites: tuple[int, ...]
    type_counts: tuple[int, ...]
    unused_rank: int


def _required_negatives(rows, sums, sizes):
    """Invert the two order-two Walsh transforms, including the physical centre."""
    counts = []
    for left in (0, 2):
        a, b = (sums[i] - (1 - 2 * (rows[i] & 1)) for i in (left, left + 1))
        for pool, numerator in ((left, a + b), (left + 1, a - b)):
            if numerator % 4:
                return None
            twice_count = sizes[pool] - numerator // 4
            if twice_count % 2 or not 0 <= twice_count <= 2 * sizes[pool]:
                return None
            counts.append(twice_count // 2)
    return counts


def _thin_pool_choices(groups, required, broad_basis):
    """For each attainable quotient value retain one feasible type-parity mask."""
    size = sum(len(sites) for _, _, sites in groups)
    count_positive = required > size // 2
    minority = min(required, size - required)
    states = {(0, 0): 0}
    remaining = size
    complement_value = complement_mask = 0
    for idx, column, sites in groups:
        capacity = len(sites)
        remaining -= capacity
        value, _ = _reduce(broad_basis, column)
        bit = 1 << idx
        if count_positive and capacity % 2:
            complement_value ^= value
            complement_mask |= bit
        following = {}
        for (used, state), mask in states.items():
            lo = max(0, minority - used - remaining)
            hi = min(capacity, minority - used)
            for take in range(lo, hi + 1):
                key = used + take, state ^ (value if take % 2 else 0)
                following.setdefault(key, mask ^ (bit if take % 2 else 0))
        states = following
    return {state ^ complement_value: mask ^ complement_mask for (_, state), mask in states.items()}


def lift_orientations(length, rows, sums=None):
    """Decide all 16-divisibility equations with given row sums on these axes.

    Both signs at every reflected pair may vary independently. By default
    the four reference sums are retained. An unreachable result has rows=None.
    The thin-pool dynamic program is exact; its size can grow exponentially
    with the number of independent remaining parity equations.
    """
    length = index(length)
    rows, original_sums, errors, unused, unused_masks = _reference(length, rows)
    sums = original_sums if sums is None else tuple(map(index, sums))
    if len(sums) != 4:
        raise ValueError("expected four target row sums")
    r = length // 2
    unused_basis = _column_basis(_flip_columns(length, unused, unused_masks))

    occupied = []
    occupied_masks = [0] * 4
    for t, unused_pool in enumerate(unused, 1):
        left = 2 - 2 * (unused_pool // 2)
        axis = ((rows[left] ^ rows[left + 1]) >> t) & 1
        pool = left + axis
        occupied.append(pool)
        occupied_masks[pool] |= (1 << t) | (1 << (length - t))

    target, _ = _reduce(unused_basis, errors)
    classes = [{} for _ in range(4)]
    columns = _flip_columns(length, occupied, occupied_masks)
    for t, (pool, column) in enumerate(zip(occupied, columns), 1):
        left = 2 * (pool // 2)
        centre_axis = (rows[left] ^ rows[left + 1]) & 1
        if pool % 2 == centre_axis:
            column ^= 1 << (t - 1)
        value, _ = _reduce(unused_basis, column)
        classes[pool].setdefault(value, []).append(t)
        if (rows[left] >> t) & 1:
            target ^= value

    sizes = [sum(map(len, group.values())) for group in classes]
    counts = _required_negatives(rows, sums, sizes)
    type_counts = tuple(map(len, classes))
    failure = JointOrientationLift(None, (), (), type_counts, len(unused_basis))
    if counts is None:
        return failure

    # Each type column also records its pool's total parity. A broad pool
    # can realize every parity pattern with this total by adding pairs.
    all_types = []
    pools = [[] for _ in range(4)]
    broad = []
    thin = []
    for pool, group in enumerate(classes):
        marker = 1 << (r + pool)
        if counts[pool] % 2:
            target ^= marker
        for value, sites in group.items():
            idx = len(all_types)
            entry = idx, value | marker, sites
            all_types.append(entry)
            pools[pool].append(entry)
        if min(counts[pool], sizes[pool] - counts[pool]) >= len(group):
            broad.extend(pools[pool])
        else:
            thin.append(pool)

    broad_basis = _column_basis(column for _, column, _ in broad)
    needed, _ = _reduce(broad_basis, target)
    reachable = {0: 0}
    for pool in thin:
        choices = _thin_pool_choices(pools[pool], counts[pool], broad_basis)
        combined = {}
        for a, mask_a in reachable.items():
            for b, mask_b in choices.items():
                combined.setdefault(a ^ b, mask_a | mask_b)
        reachable = combined
    if needed not in reachable:
        return failure

    pattern = reachable[needed]
    for idx, column, _ in all_types:
        if pattern & (1 << idx):
            target ^= column
    residual, combination = _reduce(broad_basis, target)
    if residual:
        raise ArithmeticError("joint parity reconstruction failed")
    for k, (idx, _, _) in enumerate(broad):
        if combination & (1 << k):
            pattern |= 1 << idx

    corrected = list(rows)
    occupied_flips = []
    for pool, groups in enumerate(pools):
        left = 2 * (pool // 2)
        desired = []
        for idx, _, sites in groups:
            n = sum((rows[left] >> t) & 1 for t in sites)
            if n % 2 != ((pattern >> idx) & 1):
                n += 1 if n < len(sites) else -1
            desired.append(n)
        remaining = counts[pool] - sum(desired)
        for n, (_, _, sites) in zip(desired, groups):
            if remaining < 0:
                extra = -2 * min(-remaining // 2, n // 2)
            else:
                extra = 2 * min(remaining // 2, (len(sites) - n) // 2)
            n += extra
            remaining -= extra
            # Keep the original physical signs wherever the new count permits.
            negatives = [t for t in sites if (rows[left] >> t) & 1]
            if n <= len(negatives):
                flips = negatives[n:]
            else:
                flips = [t for t in sites if not ((rows[left] >> t) & 1)][:n - len(negatives)]
            for t in flips:
                occupied_flips.append(t)
                pair = (1 << t) | (1 << (length - t))
                corrected[left] ^= pair
                corrected[left + 1] ^= pair
        if remaining:
            raise ArithmeticError("type counts do not fill their pool")

    result = lift_unused_orientations(length, corrected)
    if result.rows is None or audit(length, result.rows)[0] != sums:
        raise ArithmeticError("joint lift failed physical verification")
    return JointOrientationLift(result.rows, tuple(sorted(occupied_flips)), result.flip_sites,
                               type_counts, len(unused_basis))
