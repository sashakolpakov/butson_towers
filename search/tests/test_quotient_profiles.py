"""Independent literal controls for quotient_profiles; standard library only."""
from itertools import combinations_with_replacement, product
from math import isqrt
import unittest

from search.code import quotient_profiles as qp

WEIGHTS119 = (1,8,8,3,24,24,3,24,24)
# Literal coset sums of the retained independently verified H1388 control.
CONTROL1388 = ((1,1,1,1,1,1),(3,1,1,3,1,1),
               (5,5,3,5,3,5),(3,3,5,5,5,3))


def records(result):
    return {tuple(tuple(r) for r in p['rows']) for p in result['profiles']}


def literal_cyclic_canon(row):
    row=tuple(row)
    variants=[]
    for t in range(len(row)):
        shift=row[t:]+row[:t]
        variants.extend((shift,tuple(-x for x in shift)))
    return min(variants)


def brute_cyclic_catalogue(s,q=6,defect=None):
    """Enumerate the raw entry alphabet, without a variance/range reduction.

    After direct single-row energy/correlation bounds, enumerate every
    four-row multiset literally. This uses no pair join or relative shapes.
    """
    defect=q-1 if defect is None else defect
    target=[4*s+4*defect]+[4*s]*(q-1)
    min_energy=q*(s % 2)**2
    candidates={}
    for row in product(range(-s,s+1,2),repeat=q):
        energy=sum(v*v for v in row)
        if energy>target[0]-3*min_energy:continue
        paf=tuple(sum(row[i]*row[(i+t)%q] for i in range(q)) for t in range(q))
        if any(energy-v>4*defect for v in paf[1:]):continue
        candidates[literal_cyclic_canon(row)]=paf
    candidates=sorted(candidates.items())
    answer=set()
    for choices in combinations_with_replacement(range(len(candidates)),4):
        if [sum(candidates[j][1][t] for j in choices) for t in range(q)]==target:
            answer.add(tuple(candidates[j][0] for j in choices))
    return answer


class QuotientProfilesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c6_119=qp.build_catalogue(119)
        cls.filtered=qp.build_catalogue(119,orbit_weights=WEIGHTS119)
        cls.c6_57=qp.build_catalogue(57)

    def test_small_raw_alphabet_oracle_odd_and_even(self):
        # Direct enumeration supplies the completeness control, not merely
        # regeneration of profiles from the implementation's own formula.
        for s,expected in ((1,2),(2,10),(3,11)):
            with self.subTest(s=s):
                oracle=brute_cyclic_catalogue(s)
                self.assertEqual(len(oracle),expected)
                self.assertEqual(records(qp.build_catalogue(s)),oracle)

    def test_four_variance_patterns_and_c6_counts(self):
        expected=((0,0,5,20),(0,0,8,17),(0,5,8,12),(0,8,8,9))
        self.assertEqual(self.c6_119['necessary_variance_patterns'],expected)
        self.assertEqual(self.c6_119['statistics']['profiles'],184)
        self.assertEqual(self.c6_57['statistics']['profiles'],92)
        for r in self.c6_119['profiles']:
            self.assertIn(0,r['variance_multiset'])
            self.assertEqual(sum(r['variance_multiset']),25)

    def test_all_shift_literal_correlations(self):
        for s,result in ((57,self.c6_57),(119,self.c6_119)):
            for profile in records(result):
                self.assertEqual([sum(row[j]*row[(j+t)%6] for row in profile for j in range(6))
                                  for t in range(6)],[4*s+20]+[4*s]*5)
                self.assertEqual(sum(sum(r)**2 for r in profile),24*s+20)

    def test_known_h1388_control(self):
        self.assertEqual([sum(r[j]*r[(j+t)%6] for r in CONTROL1388 for j in range(6))
                          for t in range(6)],[248]+[228]*5)
        self.assertIn(qp.canonical_profile(CONTROL1388),records(self.c6_57))
        self.assertTrue(qp.validate_profile(CONTROL1388,57))

    def test_declared_equivalence_and_invalid_input(self):
        expected=qp.canonical_profile(CONTROL1388)
        for permutation in ((3,2,0,1),(1,0,3,2)):
            for shifts in ((0,1,2,3),(5,4,3,2)):
                transformed=[]
                for i,t in zip(permutation,shifts):
                    row=CONTROL1388[i]
                    transformed.append(tuple((-1 if i % 2 else 1)*row[(j+t)%6] for j in range(6)))
                self.assertEqual(qp.canonical_profile(transformed),expected)
        corrupted=[list(r) for r in CONTROL1388]
        corrupted[0][0]+=2
        self.assertFalse(qp.validate_profile(corrupted,57))
        corrupted[0][0]+=1
        self.assertFalse(qp.validate_profile(corrupted,57))

    def test_orbit_filter_exact_and_nonreflective_coverage(self):
        literal={sum(w*z for w,z in zip(WEIGHTS119,signs))
                 for signs in product((-1,1),repeat=len(WEIGHTS119))}
        self.assertEqual(qp.signed_orbit_sums(WEIGHTS119),literal)
        self.assertNotIn(3,literal)
        filtered={p for p in records(self.c6_119) if all(v in literal for r in p for v in r)}
        self.assertEqual(records(self.filtered),filtered)
        self.assertEqual(len(filtered),4)
        self.assertEqual(sum(all(qp.has_vertex_reflection(r) for r in p) for p in filtered),2)
        # The two nonreflective profiles become one orbit only if a common
        # inversion is additionally allowed. The default catalogue keeps both.
        inverted={min(p,qp.canonical_profile([tuple(r[-j % 6] for j in range(6)) for r in p]))
                  for p in filtered}
        self.assertEqual(len(inverted),3)

    def test_vertex_and_edge_reflection_are_distinct(self):
        edge_only=(1,1,-1,-1,-1,-1)
        self.assertTrue(qp.has_any_reflection(edge_only))
        self.assertFalse(qp.has_vertex_reflection(edge_only))

    def test_index_four_baseline_classification_both_groups(self):
        expected=set()
        s=149
        n=16*s+12
        odd=range(-s,s+1,2)
        possible=[a for a in odd if abs(4*a+2)<=isqrt(n) and a+2<=s]
        for d in range(1,s+1,2):
            for a,b,c in combinations_with_replacement(possible,3):
                if (4*d)**2+(4*a+2)**2+(4*b+2)**2+(4*c+2)**2==n:
                    expected.add(qp.canonical_profile(((d,)*4,(a+2,a,a,a),
                                                       (b+2,b,b,b),(c+2,c,c,c)),(4,)))
        self.assertEqual(len(expected),14)
        self.assertEqual(records(qp.build_catalogue(149,(4,))),expected)
        # For single-exception rows the two group laws give the same canonical
        # row representatives, though they are distinct quotient models.
        self.assertEqual(records(qp.build_catalogue(149,(2,2))),expected)

    def test_successive_projection_keeps_defect_and_even_parity(self):
        for mods,s in (((3,),238),((2,),357),((1,),714)):
            catalogue=records(qp.build_catalogue(s,mods,defect=5))
            for profile in records(self.c6_119):
                projected=qp.project_profile(profile,(6,),mods)
                self.assertTrue(qp.validate_profile(projected,s,mods,defect=5))
                self.assertIn(qp.canonical_profile(projected,mods),catalogue)
                self.assertFalse(qp.validate_profile(projected,s,mods))

    def test_q8_has_no_forced_constant_row(self):
        supports=({0},{0,4},{0,1,3},{0,1,3})
        rows=tuple(tuple(1 if j in support else -1 for j in range(8))for support in supports)
        self.assertTrue(qp.validate_profile(rows,1,(8,)))
        self.assertEqual(sorted(qp.row_variance(r) for r in rows),[7,12,15,15])
        self.assertTrue(all(len(set(r))>1 for r in rows))

    def test_cost_guards_and_parameter_validation(self):
        with self.assertRaisesRegex(ValueError,'relative enumeration'):
            qp.build_catalogue(1,(8,),max_relative_words=10)
        with self.assertRaisesRegex(ValueError,'quotient cardinality'):
            qp.build_catalogue(1,(10**9,))
        with self.assertRaisesRegex(ValueError,'row join'):
            qp.build_catalogue(3,max_row_pairs=1)
        with self.assertRaisesRegex(ValueError,'profile count'):
            qp.build_catalogue(3,max_profiles=1)
        with self.assertRaises(ValueError):
            qp.build_catalogue(119,orbit_weights=(1,3))
        with self.assertRaises(ValueError):
            qp.row_variance((0,0,1,1))
        with self.assertRaises(ValueError):
            qp.project_profile(CONTROL1388,(6,),(0,))
        with self.assertRaises(ValueError):
            qp.project_profile(CONTROL1388,(6,),(4,))




class LiteralBorderedControlTests(unittest.TestCase):
    def test_known_control_full_integer_gram(self):
        from pathlib import Path
        from search.code.verify_quotient_control import verify
        fixture=Path(__file__).resolve().parents[2]/'certificates/scalar-lift/quotient-profile-preflight-20261128/known1388-tableA2.json'
        result=verify(fixture,full_gram=True)
        self.assertEqual(result['literal_int8_sha256'],'d3182fca97d6369a4a080a9121eb0b8f2fdaa054c830e6cbb4eb0d52fb6d1022')
        self.assertEqual(result['distinct_row_pairs_checked'],962578)
        self.assertTrue(result['catalogue_membership'])

    def test_corrupt_literal_source_is_rejected(self):
        from pathlib import Path
        import json,tempfile
        from search.code.verify_quotient_control import verify
        fixture=Path(__file__).resolve().parents[2]/'certificates/scalar-lift/quotient-profile-preflight-20261128/known1388-tableA2.json'
        data=json.loads(fixture.read_text())
        row=data['data']['a'][0]
        data['data']['a'][0]=format(int(row[0],16)^8,'X')+row[1:]
        with tempfile.TemporaryDirectory()as directory:
            path=Path(directory)/'corrupt.json';path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,'core correlation'):
                verify(path)


if __name__=='__main__':
    unittest.main()
