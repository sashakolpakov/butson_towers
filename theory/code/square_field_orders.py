"""Exact prime-square Williamson blocks and the order-3,455,356 sign matrix."""

import json
from itertools import product

import numpy as np
from sympy import factorint, isprime

from search.code.williamson_scalar_endpoints import (
    ScalarEndpoint,
    array_hash,
    row_controls,
    verify_orthogonal_design,
)
from theory.code.paley_t_product import _multiply, _power, load_t631
from theory.code.fourth_power_orders import shifted_williamson_blocks


def square_field_blocks(q):
    """Use the cyclotomic formula preceding Leung–Momihara Theorem 4.1.

    This literal implementation takes a prime q=1 mod 4. Label a+b*alpha
    by q*a+b, where alpha squared is the least positive nonsquare in F_q.
    The returned four sign matrices each have order q squared.
    """
    if type(q) is not int or q % 4 != 1 or not isprime(q):
        raise ValueError("this prime-field replay requires a prime congruent to one modulo four")
    v = q * q
    m = (q - 1) // 4
    nonsquare = next(t for t in range(2, q) if pow(t, (q - 1) // 2, q) == q - 1)
    prime_divisors = tuple(factorint(v - 1))
    generator = next(
        x for x in product(range(q), repeat=2) if x != (0, 0) and
        all(_power(x, (v - 1) // p, nonsquare, q) != (1, 0) for p in prime_divisors)
    )
    index = 8*m + 4
    stride = 2*m + 1
    first = {(4*l + stride*u) % index for l in range(m) for u in (1, 2, 3)}
    first.update((4*j - 2) % index for j in range(m + 1))
    classes = [{(e + stride*i) % index for e in first} for i in range(4)]

    words = np.ones((4, v), dtype=np.int8)
    x = (1, 0)
    for exponent in range(v - 1):
        for i, selected in enumerate(classes):
            if exponent % index in selected:
                words[i, q*x[0] + x[1]] = -1
        x = _multiply(x, generator, nonsquare, q)
    if x != (1, 0) or not np.all((words < 0).sum(axis=1) == q*(q-1)//2):
        raise ValueError("cyclotomic blocks did not have their prescribed sizes")

    a, b = np.divmod(np.arange(v), q)
    difference = ((a[None, :] - a[:, None]) % q) * q + ((b[None, :] - b[:, None]) % q)
    blocks = words[:, difference]
    if not np.array_equal(blocks, blocks.transpose(0, 2, 1)):
        raise ValueError("the four convolution matrices must be symmetric")

    # Coordinate y of these products is the sum over all group elements x.
    # Translation makes this one column determine the full matrix product.
    products = np.einsum("iyx,jx->ijy", blocks, words, dtype=np.int64)
    if not np.array_equal(products, products.swapaxes(0, 1)):
        raise ValueError("commutation failed at an additive displacement")
    gram = sum(products[i, i] for i in range(4))
    if gram[0] != 4*v or np.any(gram[1:]):
        raise ValueError("the ordinary summed Gram failed at an additive displacement")
    return blocks, {
        "base_prime": q,
        "field_order": v,
        "alpha_squared": nonsquare,
        "primitive_element_a_b": list(generator),
        "cyclotomic_index": index,
        "negative_positions_per_word": q*(q-1)//2,
        "four_signed_words_int8_sha256": array_hash(words),
        "pairwise_commutation_and_ordinary_gram_displacements_checked": v,
        "summed_gram_scale": int(gram[0]),
    }


def shifted_square_field_endpoint(q):
    """Construct H(2524(2q²+1)) for the prime-field replay q = 1 mod 4."""
    fibres, report = square_field_blocks(q)
    v = q * q
    real, imaginary = np.divmod(np.arange(v), q)
    dx = (real[None, :] - real[:, None]) % q
    dy = (imaginary[None, :] - imaginary[:, None]) % q
    norms = (dx * dx - report["alpha_squared"] * dy * dy) % q
    character = np.full(q, -1, dtype=np.int8)
    character[0] = 0
    character[(np.arange(1, q) ** 2) % q] = 1
    core = character[norms]

    # A single column gives every displacement of a Cayley matrix product.
    pair_sum = fibres[0] @ fibres[2, :, 0].astype(np.int64)
    pair_sum += fibres[1] @ fibres[3, :, 0].astype(np.int64)
    core_gram = core @ core[:, 0].astype(np.int64)
    if not np.all(pair_sum == 2) or core_gram[0] != v - 1 or np.any(core_gram[1:] != -1):
        raise ValueError("the paired fibres or the quadratic-character core failed their Gram identities")
    blocks = shifted_williamson_blocks(fibres[[0, 2, 1, 3]], core)
    source, _ = load_t631()
    coefficients, _ = verify_orthogonal_design(source)
    return ScalarEndpoint(coefficients, blocks)


def order_3455356():
    """Construct an endpoint with both entry and full-row access."""
    blocks, field_report = square_field_blocks(37)
    source, source_report = load_t631()
    coefficients, design_report = verify_orthogonal_design(source)
    endpoint = ScalarEndpoint(coefficients, blocks)
    return endpoint, {
        "order": endpoint.order,
        "square_field_blocks": field_report,
        "T631_source_sha256": source_report["source_record_sha256"],
        "design_coefficients_checked": design_report["all_polynomial_periodic_Gram_coefficients_checked"],
    }


if __name__ == "__main__":
    matrix, report = order_3455356()
    report["endpoint_rows"] = row_controls(matrix)
    print(json.dumps(report, indent=2))
