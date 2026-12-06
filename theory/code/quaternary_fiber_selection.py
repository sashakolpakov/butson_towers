"""Select a quaternary row by exact, fixed-cardinality fiber flips."""

from operator import index


def _word(entries):
    try:
        phases = tuple(map(index, entries))
    except TypeError as exc:
        raise ValueError("expected integer fourth-root exponents") from exc
    if any(e < 0 or e > 3 for e in phases):
        raise ValueError("fourth-root exponents must be in 0..3")
    return phases


def select_quaternary_row(baseline, optional_fibers, flip_count, constraints):
    """Flip exactly ``flip_count`` fibers to make a row orthogonal to each constraint.

    Words use exponents 0..3 for 1, i, -1, -i. A fiber contains zero-based
    coordinate indices, and no coordinate may occur twice across the fibers.
    Return the resulting exponent tuple, or None when no selection works.

    For width N and s constraints, the DP stores at most
    (flip_count + 1) * (2*N + 1)**(2*s) states. A predecessor records the
    first way to reach each state, so the row can be recovered exactly.
    """
    row = _word(baseline)
    words = tuple(_word(word) for word in constraints)
    if any(len(word) != len(row) for word in words):
        raise ValueError("constraint words must have the baseline width")
    try:
        fibers = tuple(tuple(map(index, fiber)) for fiber in optional_fibers)
        flip_count = index(flip_count)
    except TypeError as exc:
        raise ValueError("fiber indices and flip count must be integers") from exc
    if not 0 <= flip_count <= len(fibers):
        raise ValueError("flip count must be between zero and the number of fibers")
    coordinates = [j for fiber in fibers for j in fiber]
    if any(j < 0 or j >= len(row) for j in coordinates):
        raise ValueError("fiber coordinate outside the baseline word")
    if len(set(coordinates)) != len(coordinates):
        raise ValueError("optional fibers must use distinct coordinates")

    products = [tuple((a - b) % 4 for a, b in zip(row, word)) for word in words]
    real, imag = (1, 0, -1, 0), (0, 1, 0, -1)

    def score(columns):
        entries = []
        for phases in products:
            entries.append(sum(real[phases[j]] for j in columns))
            entries.append(sum(imag[phases[j]] for j in columns))
        return tuple(entries)

    # Flipping a fiber subtracts twice its baseline Hermitian products.
    total = score(range(len(row)))
    if any(entry % 2 for entry in total):
        return None
    target = tuple(entry // 2 for entry in total)
    reachable = [{} for _ in range(flip_count + 1)]
    reachable[0][(0,) * len(total)] = None
    for f, fiber in enumerate(fibers):
        if target in reachable[flip_count]:
            break
        contribution = score(fiber)
        # Descending counts ensure each new state uses this fiber only once.
        for used in range(min(f + 1, flip_count), 0, -1):
            for previous in reachable[used - 1]:
                updated = tuple(a + b for a, b in zip(previous, contribution))
                reachable[used].setdefault(updated, (previous, f))

    if target not in reachable[flip_count]:
        return None
    selected = list(row)
    for used in range(flip_count, 0, -1):
        target, f = reachable[used][target]
        for j in fibers[f]:
            selected[j] = (selected[j] + 2) % 4
    return tuple(selected)
