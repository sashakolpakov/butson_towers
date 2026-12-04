"""Exact alternating sign rounding and weighted least squares on a join window."""

from dataclasses import dataclass, replace
from operator import index

from sympy import Matrix, Rational, zeros

from .sign_window_join import (
    WeightedPanelCertificate,
    WindowResult,
    _complete_window,
    _positive_rationals,
    _sources,
    _window_labels,
    certify_weighted_panel,
)


@dataclass(frozen=True)
class IterationCertificate(WeightedPanelCertificate):
    initial_energy_bound: Rational
    contraction_bound: Rational
    max_updates: int | None


def _update_budget(initial_energy, exact_sign_threshold, contraction):
    """Bound the number of updates without raising a rational to a large power."""
    if initial_energy < exact_sign_threshold:
        return 1
    if contraction >= 1:
        return None
    # Bernoulli's inequality gives q^k <= 1/2 for k >= 1/(1-q).
    block = int((Rational(1) / (1 - contraction)).ceiling())
    halvings = int(initial_energy // exact_sign_threshold).bit_length()
    return block * halvings + 1


def certify_iterated_panel(panel, weights, donor_order, *, gram_bounds=None):
    """Check a finite recovery bound for every physical row on this panel.

    The initial energy is at most U n d / b². At smaller energy than L/d
    every rounded observation is already correct. Otherwise a strict
    contraction bound 4(d max_weight + coherence * initial_energy)/L < 1
    guarantees recovery. Bad bounds are inconclusive.
    """
    cert = certify_weighted_panel(panel, weights, donor_order, gram_bounds=gram_bounds)
    gap = Matrix(panel).rows
    large = index(donor_order)
    initial = cert.upper * (2 * large - gap) * gap / large**2
    contraction = 4 * (gap * cert.max_weight + cert.coherence * initial) / cert.lower
    # Reuse the common spectral checks. The LP's separate error-weight
    # threshold is replaced by the iteration bounds.
    reason = cert.reason
    updates = None
    if reason is None or reason == "error_weight_bound":
        updates = _update_budget(initial, cert.lower / gap, contraction)
        reason = None if updates is not None else "iteration_contraction_bound"
    return IterationCertificate(cert.lower, cert.upper, cert.max_weight, cert.coherence,
                                reason, initial, contraction, updates)


def _weighted_fit_map(panel, weights):
    weighted = Matrix(panel.rows, panel.cols, lambda i, j: panel[i, j] * weights[j])
    return (weighted * panel.T).inv() * weighted


def _iterate_row(panel, fit_map, offset, max_updates):
    """Return the last exact predictions and the number of least-squares updates."""
    values = offset
    for step in range(1, max_updates + 1):
        nearest = values.applyfunc(lambda x: 1 if x >= 0 else -1)
        fit = fit_map * (nearest - offset)
        next_values = offset + panel.T * fit
        if next_values == values or next_values == nearest:
            return next_values, step
        values = next_values
    return values, max_updates


def complete_iterated_join(a, b, c, d, e, *, columns, weights, rows=None, gram_bounds=None):
    """Recover a real Hadamard completion from a certified weighted sign window.

    Inputs and zero-based labels follow complete_weighted_join. Each iteration
    rounds ties to +1, then solves the same full-rank weighted least-squares
    system exactly. A rejected certificate makes no assertion about the
    exterior. A certified failure excludes every full sign completion.
    """
    a, b, c, d, e = _sources(a, b, c, d, e)
    rows = _window_labels(e, rows)
    columns = _window_labels(d, columns, require_span=False)
    weights = _positive_rationals(weights)
    if len(weights) != len(columns):
        raise ValueError("one weight is required per selected column")
    if not d.rows:
        return _complete_window(a, b, c, d, e, rows, columns, None)

    selected = list(columns)
    panel = d[:, selected]
    cert = certify_iterated_panel(panel, weights, b.cols, gram_bounds=gram_bounds)
    if not cert.accepted:
        return WindowResult(rows, columns, "iteration_certificate_rejected", weighted_certificate=cert)

    fit_map = _weighted_fit_map(panel, weights)
    base = -c[:, list(rows)].T * a.T * b[:, selected] / b.cols
    signs = zeros(len(rows), len(columns))
    for i, row_label in enumerate(rows):
        values, _ = _iterate_row(panel, fit_map, base.row(i).T, cert.max_updates)
        for j, value in enumerate(values):
            if value not in (-1, 1):
                return WindowResult(rows, columns, "nonsign_window_iterate", True,
                                    failure_cell=(row_label, columns[j]), weighted_certificate=cert)
            signs[i, j] = value

    result = _complete_window(a, b, c, d, e, rows, columns, signs)
    return replace(result, excludes_all_completions=result.status != "complete",
                   weighted_certificate=cert)
