"""Literal replay of the simultaneous row and column anchor construction."""

import numpy as np

from search.code.dyadic_partial_lift import sylvester
from theory.code.dyadic_modular_orders import symmetric_paley_ii
from theory.code.spectral_rigidity import skew_conference


def _library(k, additional):
    walsh = sylvester(k)
    blocks = [walsh]
    pairs = []
    for exponent in range(k.bit_length()):
        b = 1 << exponent
        outer = k // b
        skew = np.asarray(skew_conference(outer), dtype=np.int64) + np.eye(outer, dtype=np.int64)
        local = sylvester(b)
        plus = np.kron(skew, local)
        minus = np.kron(-skew.T, local)
        transform = np.kron(np.eye(outer, dtype=np.int64), local)
        pairs.append((b, transform, plus[0], minus[0]))
        blocks.extend((plus * plus[0], minus * minus[0]))
    blocks.append(additional * additional[0])
    w = np.hstack(blocks)
    q = w.shape[1]
    selectors = {}
    start = k
    for b, transform, plus_signs, minus_signs in pairs:
        # Recover the signs preceding column dephasing in the two libraries.
        selector = np.zeros((q, k), dtype=np.int64)
        selector[start + np.arange(k), np.arange(k)] = plus_signs
        selector[start + k + np.arange(k), np.arange(k)] = -minus_signs
        if not np.array_equal(w @ selector, 2 * transform):
            raise ArithmeticError("the library pair does not yield the required block transform")
        selectors[b] = (selector, transform)
        start += 2 * k
    if not np.array_equal(w @ w.T, q * np.eye(k, dtype=np.int64)):
        raise ValueError("the input libraries must have mutually orthogonal sign rows")
    return w, walsh, selectors


def _block_totals(w, walsh, scales, sizes):
    k, q = w.shape
    n = int(sum(sizes))
    z = np.eye(q, k, dtype=np.int64)
    reference = z[:, 0]
    main = n - n % (8 * k)
    totals = (main // k) * (z @ walsh @ z.T)
    for b, (selector, transform) in scales.items():
        if (n - main) & (4 * b):
            cross = selector @ transform.T @ z.T
            totals += 2 * (cross + cross.T) - selector @ walsh @ selector.T
            if b == 1:
                correction = reference
            else:
                smaller, child = scales[b // 2]
                starts = np.zeros(k, dtype=np.int64)
                starts[::b] = 1
                correction = smaller @ (child.T @ starts)
            eta = selector.sum(axis=1) - 2 * correction
            if np.any(w @ eta):
                raise ArithmeticError("the digit parity correction is outside the kernel")
            totals += np.outer(eta, eta)

    xi = sizes % 2
    reference_weight = w @ xi
    if np.any(reference_weight[1:]) or reference_weight[0] % 4:
        raise ArithmeticError("the library parity has an incompatible row total")
    digits = int(reference_weight[0]) // 4
    for b, (selector, transform) in scales.items():
        coefficient = digits // b if b == k else int(bool(digits & b))
        xi = xi - 2 * coefficient * (selector @ transform[0])
    totals += np.outer(xi, xi)
    if np.any(w @ xi) or np.any((totals - np.outer(sizes, sizes)) % 2):
        raise ArithmeticError("the signed block totals have incorrect parity")
    if not np.array_equal(w @ totals, n * z.T):
        raise ArithmeticError("the block totals do not prescribe the anchor Gram")
    return totals, xi


def _round_columns(numerators, denominator, rng):
    """Round an integer array divided by an integer, preserving each column sum."""
    quotient, remainder = np.divmod(numerators, denominator)
    sums = remainder.sum(axis=0)
    if np.any(sums % denominator):
        raise ArithmeticError("a column cannot have an integral rounded sum")
    for col, count in enumerate(sums // denominator):
        if count:
            candidates = np.flatnonzero(remainder[:, col])
            chosen = rng.choice(candidates, size=int(count), replace=False)
            quotient[chosen, col] += 1
    return quotient


def _profiles(w, scales, sizes, totals, xi, rng):
    k = w.shape[0]
    profiles = []
    for s, size in enumerate(sizes):
        count = int(size) - int(s < k)
        fixed = sizes * w[s] if s < k else np.zeros_like(sizes)
        numerator = totals[s] - fixed - count * xi
        if np.any(numerator % 2):
            raise ArithmeticError("the ordinary profile split requires integer halves")
        z = numerator // 2
        a = _round_columns(np.tile(z, (count, 1)), count, rng)
        image = a @ w.T
        parity = image[:, 0] % 2
        odd = np.flatnonzero(parity)
        parity[odd[:len(odd) // 2]] = -1
        if parity.sum() or np.any((image - parity[:, None]) % 2):
            raise ArithmeticError("the split has incompatible row parities")
        a[:, 0] -= parity
        residual = (image - parity[:, None]) // 2
        for b in sorted(scales, reverse=True):
            selector, transform = scales[b]
            coefficients = _round_columns(residual @ transform, b, rng)
            residual -= coefficients @ transform.T
            a -= coefficients @ selector.T
        result = xi + 2 * a
        if np.any(residual) or np.any(result @ w.T) or not np.array_equal(
                result.sum(axis=0) + fixed, totals[s]):
            raise ArithmeticError("the integer profiles failed their sums or anchor equations")
        profiles.append(result)
    return profiles


def _fill_block(row_sums, column_sums):
    """Realize signed margins by the bipartite Havel–Hakimi algorithm."""
    height, width = len(row_sums), len(column_sums)
    if np.any((width + row_sums) % 2) or np.any((height + column_sums) % 2):
        raise ArithmeticError("a requested block margin has the wrong parity")
    rows = (width + row_sums) // 2
    remaining = (height + column_sums) // 2
    if np.any((rows < 0) | (rows > width)) or np.any((remaining < 0) | (remaining > height)):
        raise ValueError("the finite multiplicities do not accommodate the requested margins")
    block = np.full((height, width), -1, dtype=np.int8)
    for i in np.argsort(-rows, kind="stable"):
        chosen = np.argsort(-remaining, kind="stable")[:rows[i]]
        if np.any(remaining[chosen] == 0):
            raise ValueError("the requested finite block margins are not graphical")
        block[i, chosen] = 1
        remaining[chosen] -= 1
    if np.any(remaining):
        raise ArithmeticError("a column margin was not reached")
    return block


def _symmetric_block(block):
    """Symmetrize a square sign block with identical row and column margins."""
    positive = block > 0
    degrees = positive.sum(axis=1)
    if not np.array_equal(degrees, positive.sum(axis=0)):
        raise ValueError("a symmetric block requires identical margins")
    symmetric = positive & positive.T
    outgoing = [set(np.flatnonzero(row)) for row in positive & ~symmetric]
    for start in range(len(block)):
        while outgoing[start]:
            # The remaining arcs have equal in- and out-degree at every vertex.
            path, position = [], {}
            v = start
            while v not in position:
                position[v] = len(path)
                path.append(v)
                v = min(outgoing[v])
            cycle = path[position[v]:]
            for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                outgoing[a].remove(b)

            if len(cycle) % 2:
                pivot = next((i for i, u in enumerate(cycle) if not symmetric[u, u]), 0)
                cycle = cycle[pivot:] + cycle[:pivot]
                u = cycle[0]
                if symmetric[u, u]:
                    # Free the existing loop and use both neighbors at u instead.
                    symmetric[u, u] = False
                    for neighbor in (cycle[1], cycle[-1]):
                        symmetric[u, neighbor] = symmetric[neighbor, u] = True
                    cycle = cycle[2:-1]
                else:
                    symmetric[u, u] = True
                    cycle = cycle[1:]
            for a, b in zip(cycle[::2], cycle[1::2]):
                symmetric[a, b] = symmetric[b, a] = True
    if not np.array_equal(symmetric.sum(axis=1), degrees):
        raise ArithmeticError("symmetrizing the block changed its prescribed degrees")
    return np.where(symmetric, 1, -1).astype(block.dtype)


def anchor_control(seed=19, *, interior_margins=False):
    """Build the full Paley-II width-36 control at order 1724 or 2492."""
    k = 8
    paley = symmetric_paley_ii(17)
    extra = np.array([[1 if row >> j & 1 else -1 for j in range(36)]
                      for row in paley[:k]], dtype=np.int64)
    w, walsh, scales = _library(k, extra)
    multiplicities = [34, 20, 36, 19] if interior_margins else [24, 12, 26, 15]
    sizes = np.repeat(multiplicities, [k, 6 * k, 2 * k, 36])
    offsets = np.concatenate(([0], np.cumsum(sizes)))
    anchors = offsets[:k].copy()
    totals, xi = _block_totals(w, walsh, scales, sizes)
    profiles = _profiles(w, scales, sizes, totals, xi, np.random.default_rng(seed))
    n = int(offsets[-1])
    matrix = np.empty((n, n), dtype=np.int8)
    fixed = np.repeat(w, sizes, axis=1)
    matrix[anchors, :] = fixed
    matrix[:, anchors] = fixed.T
    for s in range(len(sizes)):
        first_s = int(s < k)
        rows = slice(offsets[s] + first_s, offsets[s+1])
        for t in range(s, len(sizes)):
            first_t = int(t < k)
            cols = slice(offsets[t] + first_t, offsets[t+1])
            row_sums = profiles[s][:, t] - (w[t, s] if first_t else 0)
            col_sums = profiles[t][:, s] - (w[s, t] if first_s else 0)
            if interior_margins and (np.any(3 * np.abs(row_sums) > len(col_sums))
                                     or np.any(3 * np.abs(col_sums) > len(row_sums))):
                raise ArithmeticError("the replay did not reach the advertised margin interval")
            block = _fill_block(row_sums, col_sums)
            if s == t:
                matrix[rows, cols] = _symmetric_block(block)
            else:
                matrix[rows, cols] = block
                matrix[cols, rows] = block.T
    if not np.array_equal(matrix, matrix.T):
        raise ArithmeticError("the completed sign square is asymmetric")
    return matrix, anchors


def verify_anchors(matrix, anchors):
    """Check the literal integer dot products on both axes via Hamming distance."""
    n = len(matrix)
    if matrix.shape != (n, n) or np.any((matrix != 1) & (matrix != -1)):
        raise ValueError("expected a square sign matrix")
    for axis in (matrix, matrix.T):
        words = [int.from_bytes(row.tobytes(), "little") for row in np.packbits(axis < 0, axis=1)]
        for a in anchors:
            for i, word in enumerate(words):
                gram = n - 2 * (word ^ words[a]).bit_count()
                if gram != (n if i == a else 0):
                    raise ArithmeticError("a designated vector failed the ordinary Gram check")


if __name__ == "__main__":
    matrix, anchors = anchor_control()
    verify_anchors(matrix, anchors)
    print(f"Symmetric square of order {len(matrix)}, {len(anchors)} designated rows and "
          f"{len(anchors)} designated columns checked against every label.")
