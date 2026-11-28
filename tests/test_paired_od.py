"""Portable exact controls; no repository or downloaded primary input required."""
import hashlib
import numpy as np
import unittest
from experiments.scalar_lift.paired_od import (PairedOD,LiteralPaired,PaleyPairedTransfer,turyn_rows,verify_williamson_rows)

OD20=np.fromstring("""1 2 2 3 -3 -4 4 1 1 -2 -1 1 -4 -4 -3 2 -2 3 3 -4
-3 1 2 2 3 4 1 1 -2 -4 1 -4 -4 -3 -1 -2 3 3 -4 2
3 -3 1 2 2 1 1 -2 -4 4 -4 -4 -3 -1 1 3 3 -4 2 -2
2 3 -3 1 2 1 -2 -4 4 1 -4 -3 -1 1 -4 3 -4 2 -2 3
2 2 3 -3 1 -2 -4 4 1 1 -3 -1 1 -4 -4 -4 2 -2 3 3
4 -4 -1 -1 2 1 2 2 3 -3 -3 -3 2 -2 4 -4 -4 1 -1 -3
-4 -1 -1 2 4 -3 1 2 2 3 -3 2 -2 4 -3 -4 1 -1 -3 -4
-1 -1 2 4 -4 3 -3 1 2 2 2 -2 4 -3 -3 1 -1 -3 -4 -4
-1 2 4 -4 -1 2 3 -3 1 2 -2 4 -3 -3 2 -1 -3 -4 -4 1
2 4 -4 -1 -1 2 2 3 -3 1 4 -3 -3 2 -2 -3 -4 -4 1 -1
1 -1 4 4 3 3 3 -2 2 -4 1 2 2 3 -3 -1 -1 -4 4 2
-1 4 4 3 1 3 -2 2 -4 3 -3 1 2 2 3 -1 -4 4 2 -1
4 4 3 1 -1 -2 2 -4 3 3 3 -3 1 2 2 -4 4 2 -1 -1
4 3 1 -1 4 2 -4 3 3 -2 2 3 -3 1 2 4 2 -1 -1 -4
3 1 -1 4 4 -4 3 3 -2 2 2 2 3 -3 1 2 -1 -1 -4 4
-2 2 -3 -3 4 4 4 -1 1 3 1 1 4 -4 -2 1 2 2 3 -3
2 -3 -3 4 -2 4 -1 1 3 4 1 4 -4 -2 1 -3 1 2 2 3
-3 -3 4 -2 2 -1 1 3 4 4 4 -4 -2 1 1 3 -3 1 2 2
-3 4 -2 2 -3 1 3 4 4 -1 -4 -2 1 1 4 2 3 -3 1 2
4 -2 2 -3 -3 3 4 4 -1 1 -2 1 1 4 -4 2 2 3 -3 1""",sep=" ",dtype=np.int64).reshape(20,20)
ROW_PAIRS=[(0,12),(1,11),(2,10),(3,14),(4,13),(5,15),(6,19),(7,18),(8,17),(9,16)]
COL_PAIRS=[(19,7),(6,15),(1,12),(5,16),(0,13),(2,11),(8,18),(17,9),(3,10),(4,14)]

def fixture():
 # Equal labels1,2 use the symmetric circulant first row(1,-1,-1).
 return PairedOD(OD20.copy(),np.array([[1,-1,-1],[1,-1,-1],[1,1,1],[1,-1,-1]]),ROW_PAIRS,COL_PAIRS)

class PairedODTests(unittest.TestCase):
 def test_conditional20_pairing_and_transfer248(self):
  F=fixture();proof=F.verify();assert proof['order']==60
  literal=F.entries(np.arange(60)[:,None],np.arange(60)[None,:])
  assert np.array_equal(literal@literal.T,60*np.eye(60,dtype=np.int64))
  assert np.all(np.prod(literal.reshape(30,2,30,2),axis=(1,3))==-1)
  T=PaleyPairedTransfer(F,31);proof=T.verify();assert proof['transfer_block_algebra']['noncommutative_V_Gram_blocks_checked']==4
  H=T.dense();assert H.shape==(248,248) and np.all(abs(H)==1)
  assert np.array_equal(H.astype(np.int64)@H.astype(np.int64).T,248*np.eye(248,dtype=np.int64))
  assert np.array_equal(T.entries([0,7,8,247],[247,8,7,0]),H[[0,7,8,247],[247,8,7,0]])
  with self.assertRaises(AssertionError):T.dense(max_order=247)
 def test_mutations_rejected(self):
  F=fixture();F.rows[0,0]*=-1
  with self.assertRaises(AssertionError):F.verify()
  F=fixture();F.template[0,0]*=-1
  with self.assertRaises(AssertionError):F.verify()
  F=fixture();bad=list(ROW_PAIRS);bad[0]=bad[1]
  with self.assertRaises(AssertionError):PairedOD(F.template,F.rows,bad,COL_PAIRS)
  with self.assertRaises(AssertionError):PairedOD(OD20,[1,2],ROW_PAIRS,COL_PAIRS)
  with self.assertRaises(AssertionError):LiteralPaired([1,-1])
  bad=OD20.astype(float);bad[0,0]+=0.5
  with self.assertRaises(AssertionError):PairedOD(bad,fixture().rows,ROW_PAIRS,COL_PAIRS)
  with self.assertRaises(AssertionError):LiteralPaired([[257,257],[257,-257]])
  with self.assertRaises(AssertionError):LiteralPaired(np.ones((2,2),dtype=np.int8))
  with self.assertRaises(AssertionError):PaleyPairedTransfer(fixture(),35)
 def test_prime_one_mod_eight_turyn_generalization(self):
  rows,field=turyn_rows(313,[5,1],5);_,proof=verify_williamson_rows(rows)
  assert field['denominator']==[0,311] and np.array_equal(rows[0],rows[1])
  assert proof['summed_cyclic_Gram_coefficients_checked']==157
  assert hashlib.sha256(rows.astype(np.int8).tobytes()).hexdigest()=='3fa4b595b5ee8795c54b668390d90386045e44b8ce8f5aede641249ca3e493fe'
  with self.assertRaises(AssertionError):turyn_rows(313,[5,1],2)

if __name__=="__main__":unittest.main()
