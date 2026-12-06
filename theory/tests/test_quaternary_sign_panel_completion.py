"""Recover five missing lines from a supplied panel and the prefix Gram alone."""

from itertools import combinations, combinations_with_replacement

import numpy as np
from sympy import Matrix, zeros

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_simplex_completion import _residual


def recover_signs(panel_gram, missing):
    coordinates, pivot = Matrix(panel_gram.tolist()).rref()
    assert len(pivot) == missing
    coordinates = coordinates[:missing, :]
    entries = list(combinations_with_replacement(range(missing), 2))
    monomials = Matrix([
        [coordinates[i, j] * coordinates[k, j] * (1 if i == k else 2)
         for i, k in entries]
        for j in range(coordinates.cols)
    ])
    constraints = Matrix.vstack(*(monomials.row(j) - monomials.row(0)
                                  for j in range(1, monomials.rows)))
    forms = []
    for solution in constraints.nullspace():
        form = zeros(missing)
        for (i, k), coefficient in zip(entries, solution):
            form[i, k] = form[k, i] = coefficient
        forms.append(form)
    assert len(forms) == missing

    def pencil(t):
        return sum((t**i * form for i, form in enumerate(forms)), zeros(missing))

    base = next(form for t in range(missing * (missing - 1) + 1)
                if (form := pencil(t)).det() != 0)
    inverse = base.inv()
    for t in range(len(entries) * (missing - 1) + 1):
        eigenlines = (pencil(t) * inverse).eigenvects()
        if len(eigenlines) == missing:
            break
    assert len(eigenlines) == missing
    lines = []
    for _, multiplicity, vectors in eigenlines:
        assert multiplicity == 1
        row = vectors[0].T * coordinates
        row = row / row[0]
        assert set(row) <= {-1, 1}
        lines.append(list(row))
    return Matrix(lines), list(pivot)


def test_hidden_sign_panel_recovers_two_nonflat_mixtures_and_three_singletons():
    roots = np.array([1, 1j, -1, -1j])
    donor = paley_quaternary_donor(251)
    deleted = [67, 43, 71, 4, 41]
    prefix = np.delete(donor, deleted, axis=0)
    panel = np.array([2, 4, 14, 23, 34, 40, 64, 65, 68, 70, 71, 82, 114, 124])
    missing = len(deleted)
    width = donor.shape[1]

    # All complex array arithmetic in this fixture uses bounded Gaussian
    # integers or binary halves, exactly representable by complex128.
    re, im = _residual(prefix)
    gram = re + 1j * im
    scores = gram[panel[0], panel]
    assert np.all((scores.real == 0) ^ (scores.imag == 0))
    gauge = np.ones(width, dtype=complex)
    gauge[panel] = np.where(scores.imag != 0, 1j, 1)
    gauged = gauge.conj()[:, None] * gram * gauge
    panel_gram = gauged[np.ix_(panel, panel)]
    assert not np.any(panel_gram.imag)
    signs, pivot = recover_signs(panel_gram.real.astype(int), missing)

    pair_products = Matrix([[1] * len(panel)] + [
        [signs[i, col] * signs[j, col] for col in range(len(panel))]
        for i, j in combinations(range(missing), 2)
    ])
    cols = [0, 1, 2, 3, 5, 6, 7, 9, 10, 12, 13]
    assert abs(pair_products[:, cols].det()) == 65536

    labels = panel[pivot]
    corner = Matrix(panel_gram[np.ix_(pivot, pivot)].real.astype(int).tolist())
    coefficients = signs[:, pivot] * corner.inv()
    real = coefficients * Matrix(gauged[labels].real.astype(int).tolist())
    imag = coefficients * Matrix(gauged[labels].imag.astype(int).tolist())
    assert all(value.is_Integer for part in (real, imag) for value in part)
    basis = (np.array(real.tolist(), dtype=int) +
             1j * np.array(imag.tolist(), dtype=int)) * gauge.conj()
    assert np.array_equal(basis @ basis.conj().T, width * np.eye(missing))
    singleton_rows = [row for row in basis if np.isin(row, roots).all()]
    mixed_rows = []
    for i, j in combinations(range(missing), 2):
        for phase in (1j, -1j):
            row = ((1 + phase) * basis[i] + (1 - phase) * basis[j]) / 2
            if np.isin(row, roots).all():
                mixed_rows.append(row)
    assert (len(singleton_rows), len(mixed_rows)) == (3, 2)
    recovered = singleton_rows + mixed_rows
    expected = roots[donor[deleted]]
    assert {tuple(row * row[0].conj()) for row in recovered} == {
        tuple(row * row[0].conj()) for row in expected
    }
    full = np.vstack((roots[prefix], recovered))
    assert np.array_equal(full @ full.conj().T, width * np.eye(width))
