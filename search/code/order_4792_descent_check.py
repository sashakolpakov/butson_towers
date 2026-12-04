"""Replay two descent obstructions for the published order-4792 Hadamard matrix."""
import argparse
import gzip
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import numpy as np


MATRIX_HASH = "43253e2677ed17635de0282e614ee7c18d5ee965a4988a17cb1ded7e9915506b"
CERTIFICATES = {
    "6756e31075c56de54aacf4bc186eadb3618a51c318bd8a3b7a20862696bac654": "primary",
    "54011036511c485d741a90ff56d42a7c676d2cd4622ab698d89711a9d95c70dc": "case523",
}
GROUP = (7, 19, 3, 3)
LINES = ((1, 0), (0, 1), (1, 1), (1, 2))
TARGET = 2396


def check_hash(path, expected):
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"unexpected SHA-256 for {path}")


def projective_periods(rows):
    """The bits at coordinate zero vanish. Normalize the set to contain zero."""
    labels = [int.from_bytes(row, "little") for row in np.packbits(rows, axis=1)]
    if labels[0] or len(set(labels)) != len(labels):
        raise ValueError("expected distinct normalized rows beginning at zero")
    lookup = set(labels)
    candidates = set(labels[1:])
    sizes = []
    for row in labels[1:]:
        candidates = {c for c in candidates if (c ^ row) in lookup}
        sizes.append(len(candidates))
        if not candidates:
            break
    return labels, sizes


def check_matrix(path):
    check_hash(path, MATRIX_HASH)
    with gzip.open(path, "rb") as source:
        matrix = np.loadtxt(source, dtype=np.int8, delimiter=",")
    return check_square(matrix)


def check_square(matrix):
    if matrix.shape != (4792, 4792) or not np.all(np.abs(matrix) == 1):
        raise ValueError("expected a square of 4792 signs on each axis")
    bits = matrix < 0
    bits = bits ^ bits[:, :1] ^ bits[:1, :] ^ bits[0, 0]
    rows, row_sizes = projective_periods(bits)
    _, column_sizes = projective_periods(bits.T)
    for i, row in enumerate(rows):
        if any((row ^ other).bit_count() != TARGET for other in rows[:i]):
            raise ValueError(f"failed Gram check at row {i}")
    return {
        "int8_row_major_sha256": sha256(matrix.astype(np.int8, copy=False).tobytes()).hexdigest(),
        "orthogonal_row_pairs": len(rows) * (len(rows) - 1) // 2,
        "nonzero_row_period_candidates_after_each_test": row_sizes,
        "nonzero_column_period_candidates_after_each_test": column_sizes,
    }


def bordered_square(donors, coordinates):
    """Develop the four sign functions and attach their published Spence border."""
    v = len(coordinates)
    diff = np.zeros((v, v), dtype=np.intp)
    neg = np.zeros(v, dtype=np.intp)
    for axis, modulus in enumerate(GROUP):
        x = coordinates[:, axis]
        diff = modulus * diff + (x[None, :] - x[:, None]) % modulus
        neg = modulus * neg + (-x) % modulus
    A, B, C, D = (f[diff] for f in donors.reshape(4, v).astype(np.int8))
    body = np.block([
        [A, B[:, neg], C[:, neg], D[:, neg]],
        [-B[:, neg], A, D.T[:, neg], -C.T[:, neg]],
        [-C[:, neg], -D.T[:, neg], A, B.T[:, neg]],
        [-D[:, neg], C.T[:, neg], -B.T[:, neg], A],
    ])
    a, b, c, d = donors.reshape(4, v).sum(axis=1)
    border = np.array([[a, b, c, d], [-b, a, d, -c], [-c, -d, a, b], [-d, c, -b, a]],
                      dtype=np.int8)
    return np.block([[-border, border.repeat(v, axis=1)],
                     [border.repeat(v, axis=0), body]])


def radial_configurations():
    """Each affine image has one center and two of the four projective lines."""
    cells = np.array(list(np.ndindex(3, 3)))
    configurations = []
    for center in cells:
        for axes in combinations(np.array(LINES), 2):
            radial = np.full(9, 2, dtype=np.int32)
            for line in axes:
                for point in ((center + line) % 3, (center - line) % 3):
                    radial[3 * point[0] + point[1]] = 1
            radial[3 * center[0] + center[1]] = 0
            configurations.append(radial)

    # Anchor donor one in the original configuration, then act on the other
    # three by the eight signed coordinate permutations preserving that donor.
    indices = {config.tobytes(): i for i, config in enumerate(configurations)}
    count = len(configurations)
    triples = np.array(list(product(range(count), repeat=3)), dtype=np.int32)
    canonical = np.arange(len(triples))
    for sx, sy, swap in product((1, -1), (1, -1), (False, True)):
        x, y = cells.T[::-1] if swap else cells.T
        permutation = 3 * (sx * x % 3) + sy * y % 3
        action = np.array([indices[c[permutation].tobytes()] for c in configurations])
        first, second, third = action[triples].T
        canonical = np.minimum(canonical, (first * count + second) * count + third)
    representatives, weights = np.unique(canonical, return_counts=True)
    return configurations, triples[representatives], weights


def prime_norms(types, rules, fibers, prime):
    """All nonzero shifts have equal periodic correlation on these prime quotients."""
    counts = np.bincount(16 * fibers + types, minlength=16 * prime).reshape(prime, 16)
    totals = counts @ rules.T
    # The multiplier cycles the nonzero quadratic residues. Negation swaps
    # residues with nonresidues, and autocorrelation is even.
    squares = {x * x % prime for x in range(1, prime)}
    for x in range(1, prime):
        representative = 1 if x in squares else prime - 1
        if not np.array_equal(totals[x], totals[representative]):
            raise ValueError(f"broken residue symmetry at prime {prime}")
    zero_shift = (totals * totals).sum(axis=0)
    first_shift = (totals * np.roll(totals, 1, axis=0)).sum(axis=0)
    return zero_shift - first_shift


def compatible_pairs(counts):
    """Compare the four order-3 norms as a multiset and any higher orders by label."""
    ordered = 0
    for key, multiplicity in counts.items():
        reflected = tuple(TARGET - n for n in key[3::-1] + key[4:])
        ordered += multiplicity * counts[reflected]
        if key == reflected:
            ordered += multiplicity  # include each pair with itself exactly once
    return ordered // 2


def check_certificate(path):
    name = CERTIFICATES.get(sha256(path.read_bytes()).hexdigest())
    if name is None:
        raise ValueError(f"unknown certificate SHA-256 for {path}")
    data = json.loads(path.read_text())
    if tuple(data["group"]) != GROUP or data["construction"] != "spence":
        raise ValueError("unexpected group or construction")
    bits = np.array([[c == "-" for c in row] for row in data["sequences"]], dtype=np.int32)
    bits = bits.reshape(4, *GROUP)
    donors = 1 - 2 * bits
    coordinates = np.array(list(np.ndindex(GROUP)), dtype=np.int32)
    for shift in coordinates[1:]:
        moved = np.roll(donors, tuple(shift), axis=(1, 2, 3, 4))
        if (donors * moved).sum() != -4:
            raise ValueError(f"four-sequence certificate fails at shift {shift}")

    configurations, triples, weights = radial_configurations()
    # Representatives of center, axis and diagonal in the source indexing.
    transformed = []
    for k, source in enumerate(bits.reshape(4, 133, 9)):
        radial_values = source[:, [0, 1, 4]]
        images = np.stack([(1 << k) * radial_values[:, c].ravel() for c in configurations])
        if not np.array_equal(images[0], (1 << k) * source.ravel()):
            raise ValueError("source lacks the stated radial symmetry")
        transformed.append(images)

    # A rule and its negative have identical Fourier norms. Fix its zero bit.
    rule_ids = np.arange(0, 1 << 16, 2, dtype=np.int32)
    rules = 1 - 2 * ((rule_ids[:, None] >> np.arange(16)) & 1).astype(np.int32)
    x, y, u, v = coordinates.T
    lines = [(a * u + b * v) % 3 for a, b in LINES]
    balanced = raw_balanced = 0
    order_three, all_orders = Counter(), Counter()
    for (i, j, k), weight in zip(triples, weights):
        types = transformed[0][0] + transformed[1][i] + transformed[2][j] + transformed[3][k]
        sums = rules @ np.bincount(types, minlength=16)
        selected = rules[np.abs(sums) == 1]
        balanced += len(selected)
        raw_balanced += int(weight) * len(selected)
        spectra = []
        for fibers in lines:
            counts = np.bincount(16 * fibers + types, minlength=48).reshape(3, 16)
            a, b, c = counts @ selected.T
            spectra.append(a * a + b * b + c * c - a * b - b * c - c * a)
        norms = np.sort(np.stack(spectra, axis=1), axis=1)
        admissible = np.max(norms, axis=1, initial=0) <= TARGET
        norms = norms[admissible]
        order_three.update(map(tuple, norms.tolist()))
        selected = selected[admissible]
        fixed = [prime_norms(types, selected, x, 7), prime_norms(types, selected, y, 19)]
        combined = np.column_stack((norms, *fixed))
        combined = combined[np.max(combined, axis=1, initial=0) <= TARGET]
        all_orders.update(map(tuple, combined.tolist()))
    results = {
        "rebuilt_matrix": check_square(bordered_square(donors, coordinates)),
        "donor_sums": donors.reshape(4, -1).sum(axis=1).tolist(),
        "verified_off_zero_four_donor_correlations": len(coordinates) - 1,
        "relative_placements": int(sum(weights)),
        "placement_orbits": len(triples),
        "balanced_placement_rule_combinations": raw_balanced,
        "balanced_placement_rule_representatives": balanced,
        "pairs_passing_order_3": compatible_pairs(order_three),
        "pairs_passing_orders_3_7_19": compatible_pairs(all_orders),
    }
    return name, results, order_three, all_orders


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, help="published H4792.csv.gz")
    parser.add_argument("--certificate", type=Path, nargs="+", help="one or both published JSON certificates")
    args = parser.parse_args()
    if args.matrix is None and args.certificate is None:
        parser.error("supply --matrix, --certificate, or both")
    result = {}
    if args.matrix:
        result["matrix"] = check_matrix(args.matrix)
    combined_three, combined_all = Counter(), Counter()
    separate_three = separate_all = 0
    for path in args.certificate or []:
        name, report, order_three, all_orders = check_certificate(path)
        if name in result:
            parser.error(f"duplicate certificate {name}")
        result[name] = report
        combined_three.update(order_three)
        combined_all.update(all_orders)
        separate_three += report["pairs_passing_order_3"]
        separate_all += report["pairs_passing_orders_3_7_19"]
    if args.certificate and len(args.certificate) > 1:
        result["pairs_across_certificates"] = {
            "passing_order_3": compatible_pairs(combined_three) - separate_three,
            "passing_orders_3_7_19": compatible_pairs(combined_all) - separate_all,
        }
    print(json.dumps(result, indent=2))
