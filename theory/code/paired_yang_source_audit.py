"""Check the three retained prime-index T sources for the paired Yang product."""

from itertools import combinations
import json

from sympy import isprime

from theory.code.paley_t_product import ROOT, checked_t_rows


SOURCES = (
    ("artifacts/t-matrices-127/t127.json", "b_sequences"),
    ("artifacts/published-t463/source.json", "literal_rows"),
    ("artifacts/hadamard-7572/t631.json", "b_sequences"),
)


def mask(sites):
    return sum(1 << site for site in sites)


def affine_pair_counts(left, right, prime):
    """Fix the first set, then try all distinct dilations and all shifts of the second."""
    if prime < 3 or not isprime(prime):
        raise ValueError("the centroid calculation requires an odd prime")
    left, right = tuple(sorted(set(left))), tuple(sorted(set(right)))
    if not left or not right or len(left) + len(right) >= prime:
        raise ValueError("expected two nonempty supports of total size below the prime")
    if min(left + right) < 0 or max(left + right) >= prime:
        raise ValueError("site outside the cyclic group")
    full = (1 << prime) - 1

    def shift(bits, offset):
        return ((bits << offset) | (bits >> (prime - offset))) & full

    a = mask(left)
    a_reverse = mask(-x % prime for x in left)
    sum_a, sum_b = sum(left), sum(right)
    inverse_size = pow(len(left) + len(right), -1, prime)
    seen = set()
    disjoint = symmetric = 0
    for scale in range(1, prime):
        b = mask(scale * x % prime for x in right)
        if b in seen:
            continue
        seen.add(b)
        b_reverse = mask(-scale * x % prime for x in right)
        for offset in range(prime):
            moved = shift(b, offset)
            if a & moved:
                continue
            disjoint += 1
            # A reflection x -> k-x fixes the union only if k is twice its centroid.
            k = 2 * (sum_a + scale * sum_b + offset * len(right)) * inverse_size % prime
            reflected = shift(a_reverse, k) | shift(b_reverse, (k - offset) % prime)
            if reflected == (a | moved):
                symmetric += 1
    return {"dilations": len(seen), "disjoint": disjoint, "symmetric": symmetric}


def audit_record(path, field):
    data = json.loads(path.read_bytes())
    rows, _ = checked_t_rows(data[field])
    prime = rows.shape[1]
    supports = [list(map(int, row.nonzero()[0])) for row in rows]
    counts = {(i, j): affine_pair_counts(supports[i], supports[j], prime)
              for i, j in combinations(range(4), 2)}
    # Both pairs would have to be symmetric about the same center.
    # Checking that each can be symmetric separately is a necessary test.
    candidates = []
    for partner in range(1, 4):
        other = tuple(i for i in range(1, 4) if i != partner)
        if counts[0, partner]["symmetric"] and counts[other]["symmetric"]:
            candidates.append(partner)
    return {"prime": prime, "axes": {"%d,%d" % k: v for k, v in counts.items()},
            "axis_zero_partners_passing_necessary_test": candidates}


if __name__ == "__main__":
    for name, field in SOURCES:
        print(json.dumps(audit_record(ROOT / name, field), sort_keys=True))
