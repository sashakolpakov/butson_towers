from search.code.layout_provenance import assert_relocated_report, read_bound
"""Exact finite and implicit controls for the additional all-stage families."""
from pathlib import Path
import json
import numpy as np
import pytest
from search.code import extended_spence_families as family
from search.code import williamson_spence_family as original
from search.code import additional_spence_families as additional


def test_complete_family_certificate_preserves_original_modules():
    before_original=dict(original.PARAMETERS)
    before_additional=dict(additional.PARAMETERS)
    root=Path(__file__).resolve().parents[2]
    report=family.certificate()
    assert_relocated_report(report, json.loads((root/'certificates/scalar-lift/extended-spence-families-20261128.json').read_text()), implementations=('experiments/scalar_lift/extended_spence_families.py', 'experiments/scalar_lift/williamson_spence_family.py', 'experiments/scalar_lift/paired_od.py'))
    assert [p['q'] for p in report['families']]==[25,73,157,181,193,233,10301,30757]
    assert [p['endpoint_order']for p in report['first_expanded_members']]==[820300,6817324,31305172,41572804,47251804,68806764]
    assert all(p['full_endpoint_Gram_verified_algebraically'] and not p['dense_endpoint_allocated'] and not p['finite_order_novelty_inferred']for p in report['first_expanded_members'])
    assert original.PARAMETERS==before_original
    assert additional.PARAMETERS==before_additional


def test_large_prime_bases_use_complete_cyclic_checks_and_bound_finite_replay(monkeypatch):
    for q in (10301,30757):
        rows,proof=family.starter(q)
        assert rows.shape==(4,(q+1)//2)
        assert proof['WT_exact']['cyclic_coefficients_checked']==(q+1)//2
        assert proof['full_starter_Grams_verified_by_exact_cyclic_reduction']
        assert not proof['dense_starter_allocation_performed']
        character,paley_proof=family.paley_data(q)
        assert character.shape==(q,)
        assert paley_proof['cyclic_coefficients_checked']==q
        assert paley_proof['full_Paley_Gram_entries_implied']==q*q
        assert not paley_proof['dense_Paley_allocation_performed']
    # Resource rejection must precede constructing large coefficient arrays.
    def forbidden_allocation(self):
        raise AssertionError('large source allocation reached')
    monkeypatch.setattr(family.ExtendedSpenceSource,'coefficient_rows',forbidden_allocation)
    for q in (10301,30757):
        with pytest.raises(ValueError,match='finite NTT replay bound'):
            family.finite_member(q,1)
        s=family.ExtendedSpenceSource(q,12)
        assert s.entries(0,s.order-1)==s.entries(s.order-1,0)
        assert set(s.entries(0,s.order-1))<={-1,1}


def test_GF25_uses_two_additive_coordinates_and_full_dense_step1():
    assert family.field_subtract(25,0,1)==4 and (-1)%25==24
    character=family.paley(25)
    # Treating this row as a Z25 circulant gives the wrong Paley matrix.
    wrong=original.circulant(character)
    assert not np.array_equal(wrong@wrong,25*np.eye(25,dtype=np.int64)-np.ones((25,25),dtype=np.int64))
    source=family.ExtendedSpenceSource(25,1)
    rows=source.coefficient_rows()
    coordinates=np.array(np.unravel_index(np.arange(source.order),source.group_dimensions))
    difference=np.zeros((source.order,source.order),dtype=np.int64)
    for c,n in zip(coordinates,source.group_dimensions):
        difference=difference*n+(c[None,:]-c[:,None])%n
    matrices=rows[:,difference]
    D,E,F,G=matrices
    eye=np.eye(source.order,dtype=np.int64)
    assert np.array_equal(sum(A@A.T for A in matrices),4*source.order*eye)
    assert np.array_equal((D-E)@(D-E)+(F-G)@(F-G),4*25*eye)
    assert np.array_equal((D+E)@(D+E)+(F+G)@(F+G),4*25**2*eye)
    bad=rows.copy();bad[0,0]*=-1
    with pytest.raises(ValueError,match='complete exact group-ring norm failed'):
        original.exact_group_norms(bad,source.group_dimensions,25,1)


def test_second_composite_field_stage_and_large_implicit_entries():
    second=family.finite_member(25,2)
    assert second['source_order']==8125 and second['endpoint_order']==20507500
    assert second['complete_source_norm_checks']['all_group_coefficients_per_identity_checked']==8125
    source=family.ExtendedSpenceSource(193,20)
    for i,j in [(0,source.order-1),(1,source.order//2)]:
        assert source.entries(i,j)==source.entries(j,i)
        assert set(source.entries(i,j))<={-1,1}
    h=family.endpoint(193,12)
    assert h.entry(h.order-1,h.order//2) in(-1,1)
    with pytest.raises(ValueError,match='finite NTT replay bound'):
        family.finite_member(193,12)
    for q,r in [(True,0),(25,False),(25,-1),(29,0)]:
        with pytest.raises(ValueError):family.ExtendedSpenceSource(q,r)
