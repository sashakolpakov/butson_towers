import pytest

from theory.code.sparse_gram_descent import descent_control


@pytest.mark.parametrize("t,n,steps,start,end", [
    (4, 84, 2, 908800, 220672),
    (8, 148, 9, 15080960, 1973760),
])
def test_rank_two_source_descent(t, n, steps, start, end):
    order, energies = descent_control(t)
    assert (order, len(energies)-1, energies[0], energies[-1]) == (n, steps, start, end)
    assert all(right < left for left, right in zip(energies, energies[1:]))
