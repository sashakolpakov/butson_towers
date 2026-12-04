from fractions import Fraction
from math import isqrt, lcm

import pytest
import sympy as sp

from theory.code.cyclic_local_norm_lift import (
    CONTROLS, dyadic_local_completion, odd_local_completion, verify_local,
)
from theory.code.cyclic_rational_norm_completion import periodic_gram, positive_nonreal_slack


@pytest.mark.parametrize("prime,g2,first,second", CONTROLS)
def test_prime_power_norms_and_augmentations(prime, g2, first, second):
    sigma, tau = (tuple(1 if x == "+" else -1 for x in w) for w in (first, second))
    m = len(sigma)
    assert positive_nonreal_slack(sigma, tau)
    for ell in ((2,) if prime is None else (2, prime)):
        previous = None
        for k in range(1, 6):
            if ell == 2:
                c, d = dyadic_local_completion(sigma, tau, g2, k)
                assert all(x % 2 for w in (c, d) for x in w)
            else:
                c, d = odd_local_completion(sigma, tau, g2, ell, k)
                assert c == (g2 % ell**k,) + (0,) * (m - 1)
                assert all(d[j] == d[-j] for j in range(m))
                assert any(d[1:])
            assert verify_local(sigma, tau, c, d, g2, ell**k)
            if previous is not None:
                assert previous == tuple(tuple(x % ell**(k-1) for x in w) for w in (c, d))
            previous = c, d
        # These displayed integral representatives solve the congruences locally.
        assert periodic_gram((sigma, tau, c, d)) != (4*m,) + (0,) * (m-1)


def test_wrong_augmentation_and_nonlocal_cycle():
    _, g2, first, second = CONTROLS[-1]
    sigma, tau = (tuple(1 if x == "+" else -1 for x in w) for w in (first, second))
    with pytest.raises(ValueError, match="cycle length"):
        odd_local_completion(sigma, tau, g2, 3, 5)
    with pytest.raises(ValueError, match="augmentations"):
        dyadic_local_completion(sigma, tau, 3, 5)
    c, d = dyadic_local_completion(sigma, tau, g2, 5)
    assert not verify_local(sigma, tau, c, d, g2 + 2, 32)
    assert not verify_local(sigma, tau, c, ((d[0] + 1) % 32, *d[1:]), g2, 32)


@pytest.mark.parametrize("denominator,left,right", [
    (1, (1, -1, -1), (1, -1, -1)),
    (11, (-15, -5, 9), (-19, 5, 3)),
    (121, (-163, -61, 103), (-187, 103, -37)),
])
def test_cross_correlations_recover_the_exact_denominator(denominator, left, right):
    c = tuple(Fraction(x, denominator) for x in left)
    d = tuple(Fraction(x, denominator) for x in right)
    assert sum(c) == sum(d) == -1
    assert lcm(*(x.denominator for x in (*c, *d))) == denominator
    assert periodic_gram(((1, 1, 1), (1, -1, -1), c, d)) == (12, 0, 0)
    cross = [sum(c[j] * d[(j + s) % 3] for j in range(3)) for s in range(3)]
    skew = [cross[s] - cross[-s] for s in range(3)]
    assert lcm(*(x.denominator for x in skew)) == denominator**2
    assert all((denominator**2 * x) % 4 == 0 for x in skew)


def test_one_integral_skew_passes_selected_places_but_fails_at_59():
    _, g2, first, second = CONTROLS[-1]
    heads = tuple(tuple(1 if x == "+" else -1 for x in w) for w in (first, second))
    m = 15
    assert all(len(w) == m for w in heads)
    residual = [(4*m if j == 0 else 0) - q for j, q in enumerate(periodic_gram(heads))]
    assert sum(residual) == g2*g2 + 1
    half = [-1, -1, 0, -1, 0, 1, -1]
    lags = [0, *half, *[-x for x in reversed(half)]]
    x = sp.symbols("x")
    a = sum(v*x**j for j, v in enumerate(residual))
    k = 4*sum(v*x**j for j, v in enumerate(lags))

    # On the nontrivial dyadic components L = a/4 - 1 modulo two.
    masks = [[(1-s)//2 for s in w] for w in heads]
    mask_gram = periodic_gram(masks)
    dyadic = [((m-1 if j == 0 else 0) - q) % 2 for j, q in enumerate(mask_gram)]
    assert [v % 2 for v in lags] == [(v + sum(dyadic)) % 2 for v in dyadic]
    for p in (3, 5, 7):
        t = m // p if m % p == 0 else m
        roots = sp.Poly(sum(x**j for j in range(t)), x, modulus=p)
        unit_test = sp.Poly(a**2 + k**2, x, modulus=p)
        assert sp.gcd(roots, unit_test).degree() == 0

    # The Hermitian circulant has eigenvalues a(omega) - i K(omega).
    matrix = sp.Matrix(m, m, lambda j, t: residual[(j-t) % m] - 4*sp.I*lags[(j-t) % m])
    assert all(matrix[:j, :j].det(method="domain-ge") > 0 for j in range(1, m+1))

    # At a primitive 60th root x, x**4 is primitive of order 15 and x**15 = i.
    cyclotomic = sp.cyclotomic_poly(60, x)
    target = sp.rem(a.subs(x, x**4) - x**15*k.subs(x, x**4), cyclotomic, x)
    norm = int(sp.resultant(cyclotomic, target, x))
    real_norm = isqrt(norm)
    assert real_norm**2 == norm
    assert real_norm == 2**16 * 59 * 280499
    assert real_norm % 59 == 0 and real_norm % 59**2 != 0
