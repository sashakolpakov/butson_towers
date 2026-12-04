"""Replay Gaussian sign feedback followed by exact orthogonal column completion."""

from math import floor

import numpy as np

from .partial_sign_absorber import _integer, complete_sign_prefix


def _prefix_matrix(prefix, width):
    entries = np.asarray(prefix, dtype=object)
    if width is not None:
        width = _integer(width)
        if width < 1:
            raise ValueError("width must be positive")
        if entries.shape == (0,):
            entries = entries.reshape(0, width)
    if entries.ndim != 2 or entries.shape[1] == 0 or width not in (None, entries.shape[1]):
        raise ValueError("the prefix must have the declared positive width")
    signs = [_integer(x) for x in entries.flat]
    if any(abs(x) != 1 for x in signs):
        raise ValueError("prefix entries must be signs")
    return np.asarray(signs, dtype=np.int64).reshape(entries.shape)


def _feedback_factor(defect, length, stage):
    if np.max(np.abs(defect)) > length:
        raise ValueError(f"stage {stage}: a correlation is outside the inverse-arcsine branch")
    width = len(defect)
    covariance = np.sin((-np.pi / 2) * (defect / length))
    np.fill_diagonal(covariance, 1)
    try:
        return np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError:
        # Singular covariances also define Gaussian measures. Discard only
        # negative eigenvalues of roundoff size when building the proposal.
        values, vectors = np.linalg.eigh(covariance)
        tolerance = 8 * width * np.finfo(float).eps * max(1., np.max(np.abs(values)))
        if values[0] < -tolerance:
            raise ValueError(f"stage {stage}: covariance is not positive semidefinite")
        return vectors * np.sqrt(np.maximum(values, 0))


def ordinary_prefix_extension(prefix, target_rows, stage_sizes=(), *, seed=None,
                              width=None, attempts=1, spectral_bounds=None,
                              final_entry_bound=None, **absorber_options):
    """Extend fixed sign rows to a prescribed height with orthogonal columns.

    For each proposed block of L independent Gaussian sign rows, the expected
    off-diagonal Gram is minus the accumulated defect. Stage sizes and
    the total height are supplied by the caller. Optional spectral_bounds
    caps the operator norm of the accumulated off-diagonal Gram after each
    stage (None skips a cap). final_entry_bound caps its largest absolute entry
    after the last draw, before parity correction. Draw at most attempts times
    per stage, keeping only the first accepted draw. Covariance factors and
    spectral screens use floating point; the endpoint Gram is verified exactly.
    These optional caps are supplied by the caller. Exhausted draws,
    infeasible covariance and insufficient reserve raise ValueError.
    Keywords such as method, bound and side go to the final complete_sign_prefix
    call. The result is a materialized integer array. An empty list requires
    an explicit width.
    """
    prefix = _prefix_matrix(prefix, width)
    width = prefix.shape[1]
    target_rows = _integer(target_rows)
    if target_rows <= 0 or target_rows % 4:
        raise ValueError("target must be a positive multiple of four")
    lengths = tuple(_integer(length) for length in stage_sizes)
    if any(length <= 0 for length in lengths):
        raise ValueError("feedback stage sizes must be positive")
    if len(prefix) + sum(lengths) > target_rows:
        raise ValueError("prefix and scheduled stages exceed the target height")
    attempts = _integer(attempts)
    if attempts < 1:
        raise ValueError("attempts must be positive")
    caps = (None,) * len(lengths) if spectral_bounds is None else tuple(spectral_bounds)
    if len(caps) != len(lengths):
        raise ValueError("provide one spectral bound for each feedback stage")
    if any(c is not None and (not np.isfinite(c) or c < 0) for c in caps):
        raise ValueError("spectral bounds must be finite and nonnegative")
    if final_entry_bound is not None:
        if not lengths or not np.isfinite(final_entry_bound) or final_entry_bound < 0:
            raise ValueError("a final entry bound requires a stage and a finite nonnegative cap")
        final_entry_bound = floor(final_entry_bound)
    if not absorber_options.get("materialize", True):
        raise ValueError("ordinary_prefix_extension requires materialized output")

    rng = np.random.default_rng(seed)
    defect = prefix.T @ prefix
    np.fill_diagonal(defect, 0)
    parts = [prefix]
    for stage, (length, cap) in enumerate(zip(lengths, caps), 1):
        factor = _feedback_factor(defect, length, stage)
        for _ in range(attempts):
            samples = rng.standard_normal((length, width)) @ factor.T
            part = np.where(samples >= 0, 1, -1).astype(np.int64)
            candidate = defect + part.T @ part
            np.fill_diagonal(candidate, 0)
            if (stage == len(lengths) and final_entry_bound is not None
                    and np.max(np.abs(candidate)) > final_entry_bound):
                continue
            if cap is not None and np.max(np.abs(np.linalg.eigvalsh(candidate))) > cap:
                continue
            break
        else:
            raise ValueError(f"stage {stage}: no draw met its bounds (attempt budget {attempts})")
        parts.append(part)
        defect = candidate
    assembled = np.vstack(parts)
    if len(assembled) == target_rows:
        if np.any(defect):
            raise ValueError("no reserve remains to correct the column Gram")
        result = assembled
    else:
        result = complete_sign_prefix(assembled, target_rows, **absorber_options)
    if (result.shape != (target_rows, width)
            or not np.array_equal(result[:len(assembled)], assembled)
            or not np.all((result == 1) | (result == -1))
            or not np.array_equal(result.T @ result, target_rows * np.eye(width, dtype=np.int64))):
        raise ArithmeticError("sign column extension failed its exact verification")
    return result
