"""Recover missing fourth-root rows from the projective classes of the residual."""

import numpy as np


def _phase_matrix(values, name):
    matrix = np.asarray(values)
    if matrix.ndim != 2 or not np.issubdtype(matrix.dtype, np.integer):
        raise ValueError(f"{name} must be a matrix of integer phase exponents")
    if np.any((matrix < 0) | (matrix > 3)):
        raise ValueError(f"{name} exponents must lie between zero and three")
    return matrix.astype(np.int64, copy=False)


def _column_gram(phases):
    re = np.array([1, 0, -1, 0], dtype=np.int64)[phases]
    im = np.array([0, 1, 0, -1], dtype=np.int64)[phases]
    return re.T @ re + im.T @ im, re.T @ im - im.T @ re


def _check_rows(phases, name):
    rows, width = phases.shape
    re, im = _column_gram(phases.T)
    if np.any(im) or not np.array_equal(re, width * np.eye(rows, dtype=np.int64)):
        raise ValueError(f"{name} rows must be mutually perpendicular")


def _unit_exponents(re, im):
    return np.select((im == 1, re == -1, im == -1), (1, 2, 3), default=0)


def _residual(prefix):
    re, im = _column_gram(prefix)
    width = prefix.shape[1]
    return width * np.eye(width, dtype=np.int64) - re, -im


def _rotate(re, im, exponent):
    if exponent == 1:
        return -im, re
    if exponent == 2:
        return -re, -im
    if exponent == 3:
        return im, -re
    return re, im


def _phase_classes(re, im, missing, parallel):
    width = len(re)
    representatives = []
    labels = np.full(width, -1, dtype=np.int64)
    rotations = np.zeros(width, dtype=np.int64)
    for col in range(width):
        if labels[col] >= 0:
            continue
        members = parallel[col]
        labels[members] = len(representatives)
        representatives.append(col)
        rotations[members] = _unit_exponents(re[col, members] // missing,
                                             im[col, members] // missing)
    return representatives, labels, rotations


def complete_simplex_prefix(prefix, donor):
    """Complete a prefix with residual Gram entries of absolute value one or d.

    Inputs contain exponents of i. Supply an orthogonal square donor of order
    d+1 for the d missing rows. Return the entire completed exponent matrix.
    None means the residual fails this construction's pattern or phase test.
    """
    prefix = _phase_matrix(prefix, "prefix")
    donor = _phase_matrix(donor, "donor")
    rows, width = prefix.shape
    missing = width - rows
    if missing < 2 or donor.shape != (missing + 1, missing + 1):
        raise ValueError("expected at least two missing rows and a square donor of order d+1")
    _check_rows(prefix, "prefix")
    _check_rows(donor, "donor")
    re, im = _residual(prefix)
    parallel = ((abs(re) == missing) & (im == 0)) | ((abs(im) == missing) & (re == 0))
    if not np.all(parallel | ((abs(re) + abs(im)) == 1)):
        return None

    representatives, labels, rotations = _phase_classes(re, im, missing, parallel)
    first = representatives[0]
    # The first row of (d+1)I - C, with its diagonal equal to one.
    phase_re = -re[first, representatives]
    phase_im = -im[first, representatives]
    phase_re[0], phase_im[0] = 1, 0
    base = _unit_exponents(phase_re, phase_im)
    smaller = (donor[1:] - donor[:1] + base) % 4
    return np.vstack((prefix, (smaller[:, labels] + rotations) % 4))


def forced_adjacent_rows(prefix):
    """Return dephased exponent rows forced by single quarter-turn differences.

    The output has one row per distinct line. These rows are all perpendicular
    to the input and to each other. A short list need not exhaust eligible rows.
    """
    prefix = _phase_matrix(prefix, "prefix")
    rows, width = prefix.shape
    missing = width - rows
    if width < 2 or width % 2 or missing < 1:
        raise ValueError("expected an even positive width and at least one missing row")
    _check_rows(prefix, "prefix")
    re, im = _residual(prefix)
    found = []
    for col in range(width):
        for phase in range(4):
            pair_re, pair_im = _rotate(re[col, col + 1:], im[col, col + 1:], (-phase) % 4)
            matches = np.flatnonzero((pair_re == missing - 1) & (abs(pair_im) == 1))
            for index in matches:
                other = col + 1 + int(index)
                # Its inner product with a previously found line is nonzero
                # precisely when that line has the discrepancy at this pair.
                if any((row[other] - row[col] - phase) % 4 for row in found):
                    continue
                base_re, base_im = _rotate(re[:, col], im[:, col], phase)
                diff_re, diff_im = re[:, other] - base_re, im[:, other] - base_im
                row = _unit_exponents((diff_re + diff_im) // 2, (diff_re - diff_im) // 2)
                found.append((row - row[0]) % 4)
                if len(found) == missing:
                    return np.stack(found)
    return np.stack(found) if found else np.empty((0, width), dtype=np.int64)


def complete_quaternary_last_three(prefix):
    """Complete any orthogonal fourth-root prefix at even width with d <= 3."""
    prefix = _phase_matrix(prefix, "prefix")
    rows, width = prefix.shape
    missing = width - rows
    if width < 2 or width % 2 or not 0 <= missing <= 3:
        raise ValueError("expected even positive width and at most three missing rows")
    _check_rows(prefix, "prefix")
    if not missing:
        return prefix.copy()
    if missing == 1:
        re, im = _residual(prefix)
        return np.vstack((prefix, _unit_exponents(re[0], im[0])))

    forced = forced_adjacent_rows(prefix)
    if len(forced):
        return complete_quaternary_last_three(np.vstack((prefix, forced)))

    walsh_two = np.array([[0, 0], [0, 2]], dtype=np.int64)
    if missing == 3:
        walsh_four = np.block([[walsh_two, walsh_two], [walsh_two, (walsh_two + 2) % 4]])
        return complete_simplex_prefix(prefix, walsh_four)

    re, im = _residual(prefix)
    parallel = (abs(re) + abs(im)) == 2
    _, labels, rotations = _phase_classes(re, im, 2, parallel)
    return np.vstack((prefix, (walsh_two[:, labels] + rotations) % 4))


def complete_hidden_simplex_prefix(prefix, donor):
    """Find one unmarked row and complete its simplex residual, for d >= 5.

    The supplied donor has order d, the number of missing rows. Return the
    completed exponent matrix, or None if the specified decomposition fails.
    """
    prefix = _phase_matrix(prefix, "prefix")
    donor = _phase_matrix(donor, "donor")
    rows, width = prefix.shape
    missing = width - rows
    if missing < 5 or donor.shape != (missing, missing):
        raise ValueError("expected at least five missing rows and a square donor of order d")
    _check_rows(prefix, "prefix")
    _check_rows(donor, "donor")
    if width % missing:
        return None
    re, im = _residual(prefix)
    squared = re * re + im * im
    for col in range(width):
        tail = squared[col, col + 1:]
        matches = np.flatnonzero((tail > 4) & (tail < missing**2))
        if not len(matches):
            continue
        other = col + 1 + int(matches[0])
        for phase in range(4):
            mult_re, mult_im = _rotate(missing - 1, 0, phase)
            if abs(re[col, other] - mult_re) + abs(im[col, other] - mult_im) == 1:
                break
        else:
            return None
        base_re, base_im = _rotate(re[:, col], im[:, col], phase)
        diff_re, diff_im = re[:, other] - base_re, im[:, other] - base_im
        first = (diff_re[0], diff_im[0])
        if first == (0, 0):
            return None
        row = np.full(width, -1, dtype=np.int64)
        for exponent in range(4):
            test_re, test_im = _rotate(*first, exponent)
            row[(diff_re == test_re) & (diff_im == test_im)] = (-exponent) % 4
        if np.any(row < 0):
            return None
        return complete_simplex_prefix(np.vstack((prefix, row)), donor)

    parallel = ((abs(re) == missing) & (im == 0)) | ((abs(im) == missing) & (re == 0))
    if not np.all(parallel | (squared == 0)):
        return None
    _, labels, rotations = _phase_classes(re, im, missing, parallel)
    return np.vstack((prefix, (donor[:, labels] + rotations) % 4))
