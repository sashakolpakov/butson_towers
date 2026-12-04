"""Complete mutually orthogonal sign rows using a supplied modular column Gram."""

from .signed_gram_threshold import transpose, validate


def _check_products(lines, order, modulus):
    for index, left in enumerate(lines):
        for right in lines[:index]:
            dot = order - 2 * (left ^ right).bit_count()
            if dot % modulus:
                raise ValueError(f"dot product {dot} is nonzero modulo {modulus}")


def repair_modular_rows(rows, replaceable_rows, modulus):
    """Return (exact sign rows, flipped column mask) or reject a failed hypothesis.

    Bit j represents a positive entry in column j. The supplied k rows may
    be edited. The other rows must already be mutually orthogonal and the
    full column Gram must be modular at a positive modulus at least 2k.
    """
    rows = tuple(rows)
    validate(rows)
    n = len(rows)
    indices = tuple(replaceable_rows)
    if any(type(i) is not int or not 0 <= i < n for i in indices) or len(set(indices)) != len(indices):
        raise ValueError("replaceable rows must have distinct valid indices")
    k = len(indices)
    if type(modulus) is not int or modulus <= 0 or modulus < 2 * k:
        raise ValueError("the modulus must be positive and at least twice the omitted row count")

    edited_rows = set(indices)
    kept_rows = [row for i, row in enumerate(rows) if i not in edited_rows]
    _check_products(kept_rows, n, n + 1)  # every ordinary dot is between -n and n
    columns = transpose(rows)
    _check_products(columns, n, modulus)
    if modulus > 2 * k:
        return rows, 0

    row_mask = sum(1 << i for i in indices)
    representatives = {}
    flip_columns = 0
    for j, column in enumerate(columns):
        pattern = column & row_mask
        # Identify a restricted column and its negative as the same line.
        key = min(pattern, row_mask ^ pattern)
        if key not in representatives:
            representatives[key] = column
            continue
        differences = column ^ representatives[key]
        omitted_dot = k - 2 * (differences & row_mask).bit_count()
        kept_dot = n - k - 2 * (differences & ~row_mask).bit_count()
        if kept_dot == omitted_dot:
            flip_columns |= 1 << j

    # Complementing the columns negates each corrected row, preserving its orthogonality.
    if 2 * flip_columns.bit_count() > n:
        flip_columns ^= (1 << n) - 1
    result = tuple(row ^ flip_columns if i in edited_rows else row for i, row in enumerate(rows))
    _check_products(result, n, n + 1)
    return result, flip_columns
