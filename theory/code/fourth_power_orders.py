"""The order-81 Williamson source on the additive group of four ternary coordinates."""
from itertools import product
import json

import numpy as np

from search.code.williamson_scalar_endpoints import ScalarEndpoint, row_controls, verify_orthogonal_design
from theory.code.paley_t_product import load_t631


# Fibres of a (324,153,72) reversible difference set. Coordinates are in
# lexicographic order on F_3^4, with a minus sign for membership.
FIBRES = (
    "+--+-+++--++--++-+-++++--+-+-+---+++-+-+++--++-+++--+-++-+++---++---++-+--+-+-+++",
    "+---------+-+-++----++--++--+++++++----+++-+--+-++++++-+++-++++--+++++++-----++++",
    "+++-+---++-++-+--+++--+-++--+-+--+++++-+---++--++-+-++--+++++---+--++++-+-+-+++--",
    "-+++++++++----+---+------+-+---++++-+--+-----++-+--++-+--+-+-+++-++-++--+-----+--",
)


def checked_fibres():
    points = np.array(list(product(range(3), repeat=4)), dtype=np.int64)
    weights = np.array([27, 9, 3, 1])
    if any(len(word) != len(points) or set(word) != {"+", "-"} for word in FIBRES):
        raise ValueError("invalid signed fibre")
    words = np.array([[1 if x == "+" else -1 for x in word] for word in FIBRES])
    difference = ((points[None, :, :] - points[:, None, :]) % 3) @ weights
    blocks = words[:, difference]
    if not np.array_equal(blocks, blocks.transpose(0, 2, 1)):
        raise ValueError("the four fibres must be reversible")
    for i in range(4):
        for j in range(i):
            if not np.array_equal(blocks[i] @ blocks[j], blocks[j] @ blocks[i]):
                raise ValueError("Williamson blocks failed to commute")
    if not np.array_equal(sum(x @ x for x in blocks), 324*np.eye(81, dtype=np.int64)):
        raise ValueError("summed Williamson Gram failed")
    # Check the stronger input difference-set identity in every Klein-four
    # direction as well as at every displacement in the odd group.
    for direction in range(4):
        correlations = sum(blocks[i] @ words[i ^ direction] for i in range(4))
        expected = np.zeros(81, dtype=np.int64)
        if direction == 0:
            expected[0] = 324
        if not np.array_equal(correlations, expected):
            raise ValueError("full difference-set autocorrelation failed")
    return blocks.astype(np.int8)


def order_204444():
    rows, _ = load_t631()
    coefficients, proof = verify_orthogonal_design(rows)
    matrix = ScalarEndpoint(coefficients, checked_fibres())
    return matrix, proof


def shifted_williamson_blocks(fibres, conference_core=None):
    """Border two pairs of Cayley sign matrices, using a Menon or supplied conference core.

    With an independent conference core the caller supplies pairs whose
    two cross-products sum to twice the all-ones matrix.
    """
    fibres = np.asarray(fibres)
    if fibres.ndim != 3 or fibres.shape[0] != 4 or fibres.shape[1] != fibres.shape[2]:
        raise ValueError("expected four square fibre matrices of equal order")
    if not np.all((fibres == 1) | (fibres == -1)):
        raise ValueError("expected sign entries in every fibre")
    w = fibres.astype(np.int8)
    if conference_core is None:
        w *= w[:, 0, 0].copy()[:, None, None]
    left_difference = (w[0] - w[1]) // 2
    right_difference = (w[2] - w[3]) // 2
    left_sum = (w[0] + w[1]) // 2
    right_sum = (w[2] + w[3]) // 2
    if conference_core is None:
        core = left_sum - right_sum
    else:
        core = np.asarray(conference_core)
        if core.shape != w.shape[1:] or not np.isin(core, (-1, 0, 1)).all():
            raise ValueError("expected a conference core of the common fibre order")
        core = core.astype(np.int8)
    size = w.shape[1]
    identity = np.eye(size, dtype=np.int8)
    even_blocks = (identity, left_difference, right_difference, core)
    odd_blocks = (core, left_sum, right_sum, identity)
    result = []
    for i, (even, odd) in enumerate(zip(even_blocks, odd_blocks)):
        doubled = np.block([[even + odd, even - odd], [even - odd, even + odd]])
        border = np.full((1, 2 * size), -1 if i == 0 else 1, dtype=np.int8)
        result.append(np.block([[np.ones((1, 1), dtype=np.int8), border],
                                [border.T, doubled]]))
    return np.array(result)


if __name__ == "__main__":
    matrix, proof = order_204444()
    print(json.dumps(dict(
        order=matrix.order, source_group="C2 x C2 x C3^4", group_shifts_checked=324,
        design_coefficients_checked=proof["all_polynomial_periodic_Gram_coefficients_checked"],
        endpoint_rows=row_controls(matrix),
    ), indent=2))
