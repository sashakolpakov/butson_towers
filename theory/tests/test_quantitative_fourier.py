import pytest
import sympy as sp


def folded_polynomial(order, exponents):
    coefficients = [0] * order
    for i in exponents:
        coefficients[i % order] += 1
    return sp.Matrix(coefficients)


def circulant(coefficients):
    q = len(coefficients)
    return sp.Matrix(q, q, lambda i, j: coefficients[(i - j) % q])


def parity(vector):
    return vector.applyfunc(lambda v: v % 2)


def folded_quotient(order, length, first_bit):
    # (J_m+1)/(1+x) = x+x^3+...+x^(m-2) in F_2[x].
    quotient = folded_polynomial(order, range(1, length - 1, 2))
    quotient[0] += first_bit
    return parity(quotient)


def projector(f_star):
    q = len(f_star)
    identity = sp.eye(q)
    x = circulant(folded_polynomial(q, [1]))
    f = circulant(f_star).T
    u = sp.Matrix.vstack(identity, f, f, sp.zeros(q))
    n = identity + 2 * f * f.T
    assert n == u.T * u
    transform = sp.eye(4 * q) + u * (x - identity) * n.inv() * u.T
    return n, transform


@pytest.mark.parametrize("q", [1, 2, 3, 4, 5, 8, 10])
def test_folded_parity_formula(q):
    one = folded_polynomial(q, [0])
    x = circulant(folded_polynomial(q, [1]))
    for length in range(1, 56, 2):
        first_bit = int(length % 4 == 3)
        for scale in (1, 3):
            f_star = scale * folded_quotient(q, length, first_bit)
            implied = one + (x - sp.eye(q)) * (first_bit * one + f_star)
            assert parity(implied) == parity(folded_polynomial(q, range(length)))


def test_rational_projector_is_unitary():
    n, transform = projector(sp.Matrix([1, -2, 0, 1, 0]))
    assert n.det() % 2 == 1
    assert any(not c.is_Integer for c in transform)
    assert transform.T * transform == sp.eye(transform.rows)


@pytest.mark.parametrize("z", [(0, 81, 0, 0), (81, -81, 0, 1)])
def test_integral_projector_and_literal_sign_filling(z):
    q = 3
    length = sum(value**2 for value in z)
    f_star = folded_quotient(q, length, z[0] % 2)
    n, transform = projector(f_star)
    denominator = n.det()
    assert denominator == 81
    assert z[0] % denominator == (z[1] + z[2]) % denominator == 0
    input_vector = sp.Matrix([v if j == 0 else 0 for v in z for j in range(q)])
    output_vector = transform * input_vector
    assert all(c.is_Integer for c in output_vector)
    assert any(output_vector[i] != 0 for i in range(4 * q) if i % q)
    transformed = sp.Matrix(4, q, list(output_vector))
    walsh = sp.Matrix(4, 4, lambda i, j: (-1)**((int(i) & int(j)).bit_count()))
    margins = walsh * transformed

    words = []
    for row in margins.tolist():
        word = [0] * length
        for residue, desired in enumerate(row):
            sites = range(residue, length, q)
            assert abs(desired) <= len(sites) and (len(sites) + desired) % 2 == 0
            positive_count = (len(sites) + int(desired)) // 2
            for j, site in enumerate(sites):
                word[site] = 1 if j < positive_count else -1
        assert set(word) == {-1, 1}
        words.append(word)

    actual = [[sum(w[j::q]) for j in range(q)] for w in words]
    assert sp.Matrix(actual) == margins
    folded_correlations = [
        sum(row[j] * row[(j + lag) % q] for row in actual for j in range(q))
        for lag in range(q)
    ]
    assert folded_correlations == [4 * length, 0, 0]
