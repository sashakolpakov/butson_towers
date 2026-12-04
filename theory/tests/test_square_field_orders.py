import numpy as np

from search.code.williamson_scalar_endpoints import row_controls
from theory.code.square_field_orders import order_3455356, shifted_square_field_endpoint, square_field_blocks


def test_field_25_against_literal_masks_and_dense_products():
    blocks, report = square_field_blocks(5)
    masks = [sum(1 << j for j, sign in enumerate(block[0]) if sign < 0) for block in blocks]
    assert masks == [0x120865E, 0xD085B2, 0x16303E, 0x19CC2C]
    blocks = blocks.astype(np.int64)
    assert np.array_equal(sum(block @ block.T for block in blocks), 100*np.eye(25, dtype=int))
    assert report["pairwise_commutation_and_ordinary_gram_displacements_checked"] == 25


def test_order_3455356_ordinary_rows_and_entry_recipe():
    matrix, proof = order_3455356()
    assert matrix.order == 3455356
    assert proof["square_field_blocks"]["summed_gram_scale"] == 5476
    assert proof["square_field_blocks"]["pairwise_commutation_and_ordinary_gram_displacements_checked"] == 1369
    assert proof["design_coefficients_checked"] == 6310
    controls = row_controls(matrix)
    assert controls["all_selected_row_pairs_checked_by_exact_bit_counts"]
    for i in (37, matrix.order-1):
        row = matrix.row(i)
        for j in (0, 36, 1368, 1369, matrix.order-1):
            assert matrix.entry(i, j) == row[j]


def test_shifted_field_order_uses_the_verified_fixed_design():
    matrix = shifted_square_field_endpoint(5)
    assert matrix.order == 128724
    assert row_controls(matrix)["all_selected_row_pairs_checked_by_exact_bit_counts"]
    for i in (0, 51, matrix.order - 1):
        row = matrix.row(i)
        for j in (0, 50, 51, matrix.order - 1):
            assert matrix.entry(i, j) == row[j]
