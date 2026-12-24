import unittest
from itertools import combinations
import numpy as np
from topology import gf2_rank
from controlled import boundaries,TRIS,quantum_ops,pool,N,D
from real import Complex
from mechanism_checks import check

class Tests(unittest.TestCase):
 def test_boundary_and_real_rank(self):
  for _,_,r,ids in pool()[::21]:
   b,c=boundaries(ids)
   self.assertTrue(np.all(b@c==0))
   self.assertEqual(np.linalg.matrix_rank(c),r)
   self.assertEqual(D-N+1-r,int(np.sum(np.linalg.eigvalsh(b.T@b+c@c.T)<1e-9)))
 def test_orientation_invariant(self):
  _,_,_,ids=pool()[0]
  b,c=boundaries(ids);L=b.T@b+c@c.T
  signs=np.where(np.arange(D)%2,-1,1)
  b2=b*signs[None,:];c2=c*signs[:,None]
  L2=b2.T@b2+c2@c2.T
  np.testing.assert_allclose(np.linalg.eigvalsh(L),np.linalg.eigvalsh(L2),atol=1e-12)
 def test_complex_closure(self):
  c=Complex(3);em,fm=c.encode([], [0])
  self.assertEqual(c.beta(em,fm),(0,1))
  em,fm=c.encode([0,1,2],[])
  self.assertEqual(c.beta(em,fm),(1,1))
 def test_quantum_number(self):
  h,w,occ=quantum_ops()
  self.assertTrue(np.all(occ.sum(0)==2))
  self.assertTrue(np.allclose(h,h.T))
  self.assertTrue(np.allclose(w,w.transpose(0,2,1)))
 def test_pair_negativity(self):
  from entanglement_case import negativity,STATES,EDGES
  psi=np.zeros(len(STATES),complex);psi[STATES.index((0,1))]=1
  self.assertLess(float(negativity(psi).max()),1e-12)
  psi[:]=0;psi[STATES.index((0,1))]=1/np.sqrt(2);psi[STATES.index((0,2))]=1/np.sqrt(2)
  self.assertAlmostEqual(negativity(psi)[EDGES.index((1,2))],.5,places=12)
 def test_channel_choi(self):
  from temporal_channel import negativity
  for q in (0.,1/3,.5,1.):
   self.assertAlmostEqual(negativity(q),max(0.,(3*q-1)/4),places=12)
 def test_dimer(self):
  _,err=check();self.assertLess(err,2e-12)

if __name__=='__main__':unittest.main(verbosity=2)
