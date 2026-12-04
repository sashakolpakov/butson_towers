from fractions import Fraction

import pytest

from theory.code.signed_birkhoff_moments import (
    energy_and_rectangles, ideal_two_by_two, replay, sylvester,
)


def test_full_rectangle_identity_controls():
    result = replay()
    assert len(result["matrix_controls"]) == 25
    assert len(result["local_laws_checked_m"]) == 11
    assert all(c["energy"] == 0 for c in result["matrix_controls"]
               if c.get("known_sylvester"))


@pytest.mark.parametrize("m", [2, 3, 1000000])
def test_ideal_local_law_is_exact_but_only_local(m):
    law = {k: Fraction(p) for k, p in ideal_two_by_two(m).items()}
    assert len(law) == 16
    assert sum(law.values()) == 1
    assert all(p >= 0 for p in law.values())
    assert law["1111"] == Fraction((m-1)*(m-2), (4*m-1)*(4*m-2))


def test_moment_replay_rejects_broken_margins():
    rows = sylvester(8)
    rows[0][0] ^= 1
    with pytest.raises(ValueError, match="row margin"):
        energy_and_rectangles(rows, 2)
