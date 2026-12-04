import numpy as np
import pytest

from search.code.ambient_field_candidates import _quaternion
from search.code.dyadic_partial_lift import sylvester
from theory.code.integral_near_sign_frames import integral_near_sign_frame
from theory.code.redistributing_integral_exceptions import redistributed_integral_frame


@pytest.mark.parametrize(("width", "padding"), [
    (8, 0), (16, 4), (16, 8), (16, 12), (16, 16), (32, 20), (64, 44),
])
def test_two_sided_integral_frame(width, padding):
    donor = sylvester(width)[:, np.roll(np.arange(width), 3)]
    assert not np.array_equal(donor.T, donor)
    order = 8 * width + padding
    frame = redistributed_integral_frame(donor, order)
    assert np.issubdtype(frame.dtype, np.integer)
    gram = order * np.eye(order, dtype=np.int64)
    assert np.array_equal(frame @ frame.T, gram)
    assert np.array_equal(frame.T @ frame, gram)
    signs = np.abs(frame) == 1
    for axis in (0, 1):
        counts = signs.sum(axis=axis)
        assert counts.min() >= 4 * (width - 1) - padding
        assert np.count_nonzero(counts < 8 * (width - 1) - padding) <= 2 * padding
    assert signs.size - signs.sum() <= 4 * order * padding + 8 * order
    if padding == 0:
        assert signs.all()


def test_too_many_padded_coordinates_for_disjoint_inner_indices():
    with pytest.raises(ValueError, match="padded coordinate"):
        redistributed_integral_frame(sylvester(8), 76)


@pytest.mark.parametrize(("width", "padding"), [(16, 4), (32, 16), (64, 44), (64, 64)])
def test_exact_absolute_sum_gain_at_the_row_stage(width, padding):
    donor = sylvester(width)[:, np.roll(np.arange(width), 3)]
    core = 8 * width
    order = core + padding
    start = integral_near_sign_frame(donor, order)
    changed = redistributed_integral_frame(donor, order, rows_only=True)
    assert np.array_equal(changed @ changed.T, order * np.eye(order, dtype=np.int64))
    absolute = np.abs(start)
    coefficients = absolute[core, core:core+4]
    translation = int(coefficients.argmax()) ^ int(coefficients.argmin())
    assert translation
    pairs = [(i, i ^ translation) for i in range(4) if i < (i ^ translation)]
    padding_gain = sum(np.abs(absolute[base+i] - absolute[base+j]).sum()
                       for base in range(core, order, 4) for i, j in pairs)
    core_gain = sum(np.abs(absolute[i] - absolute[4*width+i]).sum()
                    for i in range(padding // 2))
    gain = int(np.abs(changed).sum() - absolute.sum())
    assert gain == core_gain + padding_gain
    assert padding_gain >= padding * int(coefficients.max() - coefficients.min())
    assert (64 * gain)**2 >= padding**2 * order


def test_successive_eight_row_reflections_and_zero_free_core():
    width = 8
    scale = 4
    core = 8 * width
    order = core + 8 * scale**2
    donor = sylvester(width)[:, np.roll(np.arange(width), 3)]
    frame = integral_near_sign_frame(donor, order)
    walsh = sylvester(8)
    unit_sum = _quaternion(1, 1, 1, 1)
    zero = np.zeros_like(unit_sum)
    skew_sum = np.block([[zero, unit_sum], [-unit_sum.T, zero]])
    before = walsh @ skew_sum // 2
    after = (walsh * np.array([-1] + [1]*7)) @ skew_sum // 2
    assert np.abs(before).sum() == 48
    assert np.all(np.abs(after) == 1)
    for i in range(width):
        ids = np.arange(i, core, width)
        frame[np.ix_(ids, ids)] = walsh * donor[i, i] + scale * before
    expected = order * np.eye(order, dtype=np.int64)
    assert np.array_equal(frame @ frame.T, expected)
    for i in range(width):
        ids = np.arange(i, core, width)
        old = frame[ids].copy()
        totals = old.sum(axis=0)
        assert np.all(totals % 4 == 0)
        frame[ids] -= totals // 4
        assert np.abs(frame[ids]).sum() > np.abs(old).sum()
        assert np.array_equal(frame @ frame.T, expected)
    assert np.all(frame[:core, :core] != 0)
    assert np.array_equal(frame.T @ frame, expected)
