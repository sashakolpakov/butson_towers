from itertools import product
from random import Random

import pytest
from sympy import I, Matrix, Rational, ones, zeros

from theory.code.quaternary_panel_phases import find_panel_component_phases


def satisfies(blocks, delta, phases):
    total = sum((I**e*block for e,block in zip(phases,blocks)), zeros(*blocks[0].shape))
    for x in total:
        quotient = ((x-delta)/((1+I)*delta)).expand(complex=True)
        if not all(z.is_Integer for z in quotient.as_real_imag()):
            return False
    return True


@pytest.mark.parametrize("delta", [1, -I, 2, 1+I, 2-I, -1+3*I])
def test_exact_congruence_agrees_with_full_phase_enumeration(delta):
    rng = Random(451)
    units = (1,I,-1,-I)
    def block():
        return Matrix(2,1,[rng.randrange(-2,3)+I*rng.randrange(-2,3) for _ in range(2)])
    trials = [[block() for _ in range(4)] for _ in range(2)]
    for _ in range(2):
        others = [block() for j in range(3)]
        target = delta*ones(2,1) + delta*(1+I)*block()
        first = target - sum((rng.choice(units)*b for b in others), zeros(2,1))
        trials.append([first,*others])
    trials.append([zeros(2,1), *[delta*(1+I)*block() for _ in range(3)]])
    seen = set()
    for blocks in trials:
        expected = any(satisfies(blocks, delta, (0,*p)) for p in product(range(4),repeat=3))
        answer = find_panel_component_phases(blocks, delta)
        assert (answer is not None) == expected
        if answer is not None:
            assert answer[0] == 0 and len(answer) == len(blocks)
            assert satisfies(blocks, delta, answer)
        seen.add(expected)
    assert seen == {False,True}


def test_independent_phase_coordinates_with_many_dummy_components():
    n = 12
    delta = 5+2*I
    phases = tuple((3*j+1) % 4 for j in range(n))
    others = [zeros(1,n) for _ in phases]
    for j, block in enumerate(others):
        block[j] = 1
    first = Matrix([[delta-I**e for e in phases]])
    blocks = [first]
    for block in others:
        blocks.extend([zeros(1,n),block])
    expected = (0, *(e for phase in phases for e in (0,phase)))
    assert find_panel_component_phases(blocks,delta) == expected


def test_single_or_empty_equation_and_validation():
    assert find_panel_component_phases([Matrix([[9*I]])], 3) == (0,)
    assert find_panel_component_phases([Matrix([[0]])], 3) is None
    assert find_panel_component_phases([zeros(0,2)]*3, 1-I) == (0,0,0)
    with pytest.raises(ValueError,match="nonempty"):
        find_panel_component_phases([], 1)
    with pytest.raises(ValueError,match="nonzero"):
        find_panel_component_phases([ones(1)], 0)
    with pytest.raises(ValueError,match="shape"):
        find_panel_component_phases([ones(2),ones(1)], 1)
    with pytest.raises(ValueError,match="Gaussian integers"):
        find_panel_component_phases([Matrix([[Rational(1,3)]])], I)
    with pytest.raises(ValueError,match="Gaussian integers"):
        find_panel_component_phases([ones(1)], 1.0)
