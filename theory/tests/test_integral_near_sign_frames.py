import numpy as np
import pytest

from search.code.dyadic_partial_lift import sylvester
from theory.code.integral_near_sign_frames import integral_near_sign_frame


@pytest.mark.parametrize(("width", "order", "dimension"), [
    (1, 12, 8), (4, 32, None), (4, 36, None), (8, 72, 68),
    (8, 92, None), (8, 120, 76), (8, 188, 80), (8, 64, 72),
])
def test_literal_frame_at_full_and_residual_dimensions(width, order, dimension):
    donor = sylvester(width)[:, np.roll(np.arange(width), 1)].copy()
    donor[:, 0] *= -1
    if width > 1:
        assert not np.array_equal(donor, donor.T)
    frame = integral_near_sign_frame(donor, order, dimension)
    size = order if dimension is None else dimension
    expected = order * np.eye(size, dtype=np.int64)
    assert np.issubdtype(frame.dtype, np.integer)
    assert np.array_equal(frame @ frame.T, expected)
    assert np.array_equal(frame.T @ frame, expected)

    for i in range(8):
        for j in range(8):
            block = frame[i*width:(i+1)*width, j*width:(j+1)*width]
            expected_signs = (-1)**((i & j).bit_count()) * (donor if j < 4 else donor.T)
            mask = ~np.eye(width, dtype=bool)
            assert np.array_equal(block[mask], expected_signs[mask])
    core = 8 * width
    assert not np.any(frame[core:, :core])
    assert not np.any(frame[:core, core:])
    assert not np.any(frame[core:, core:] % 2)
    if order == size == core:
        assert np.all(np.abs(frame) == 1)


@pytest.mark.parametrize(("donor", "order", "dimension"), [
    ([[1, 1]], 16, None),
    ([[1, 0], [0, 1]], 16, None),
    ([[1, 1], [1, 1]], 16, None),
    ([[1]], 4, None),
    ([[1]], 12, 10),
])
def test_invalid_frame_input(donor, order, dimension):
    with pytest.raises(ValueError):
        integral_near_sign_frame(donor, order, dimension)
