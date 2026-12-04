"""Exact controls for the scope and scalar conventions of the pair bridge."""
import unittest
from theory.code import quaternion_bridge_exact as bridge

class PairBridgeTests(unittest.TestCase):
    def test_dimension_four_row_contradiction_is_not_vacuous(self):
        result=bridge.fixed_four_rule_row_census()
        self.assertEqual(result['sign_row_quadruples_checked'],65536)
        self.assertEqual(result['first_norm36_survivors'],2304)
        self.assertEqual(result['second_norm36_survivors'],5120)
        self.assertEqual(result['joint_survivors'],0)

    def test_eight_dimensional_rule_keeps_more_than_raw_product(self):
        q1=(-1,-1,-1,-1);r1=(-1,-1,1,-1)
        q2=(-1,-1,-1,1);r2=(-1,-1,-1,-1)
        self.assertEqual(bridge.hamilton(q1,r1),bridge.hamilton(q2,r2))
        self.assertNotEqual(bridge.phi(q1,r1),bridge.phi(q2,r2))
        for q,r in [(q1,r1),(q2,r2)]:
            H=bridge.phi(q,r)
            self.assertEqual(bridge.mm(H,bridge.transpose(H)),bridge.identity(8,8))

    def test_actual_source_product_keeps_norm_but_has_odd_relation(self):
        result=bridge.actual_five_seven_product()
        self.assertEqual(result['literal_product_PAF_shifts_checked'],35)
        self.assertEqual(len(result['used_palette']),12)
        self.assertEqual(result['odd_three_term_relations'],8)
        x,y,z=result['example_x_plus_y_equals_z']
        self.assertEqual(tuple(a+b for a,b in zip(x,y)),z)
        self.assertTrue(all(v in result['used_palette']for v in[x,y,z]))

    def test_full_sign_output_and_damaged_control(self):
        q3=[(1,1,1,1),(1,1,1,1),(1,-1,-1,-1)]
        A=bridge.source(q3);H=bridge.real_hadamard(bridge.tensor(A,A))
        self.assertEqual(bridge.verify_sign_gram(H)['order'],72)
        H[0][0]*=-1
        with self.assertRaises(AssertionError):bridge.verify_sign_gram(H)

if __name__=='__main__':unittest.main()
