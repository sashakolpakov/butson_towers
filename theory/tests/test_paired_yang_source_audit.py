from itertools import combinations

from theory.code.paired_yang_source_audit import SOURCES, affine_pair_counts, audit_record
from theory.code.paley_t_product import ROOT


def test_centroid_filter_matches_direct_reflection():
    for prime in (5, 7):
        for a in combinations(range(prime), 2):
            for b in combinations(range(prime), 2):
                shapes = {frozenset(s * x % prime for x in b) for s in range(1, prime)}
                disjoint = symmetric = 0
                for shape in shapes:
                    for d in range(prime):
                        moved = {(x + d) % prime for x in shape}
                        if moved.intersection(a):
                            continue
                        disjoint += 1
                        union = set(a) | moved
                        symmetric += any({(k - x) % prime for x in union} == union
                                         for k in range(prime))
                assert affine_pair_counts(a, b, prime) == {
                    "dilations": len(shapes), "disjoint": disjoint, "symmetric": symmetric
                }


def test_retained_sources_fail_on_the_pair_containing_axis_zero():
    for path, field in SOURCES:
        result = audit_record(ROOT / path, field)
        assert result["axis_zero_partners_passing_necessary_test"] == []
        assert all(result["axes"][f"0,{j}"]["symmetric"] == 0 for j in (1, 2, 3))
