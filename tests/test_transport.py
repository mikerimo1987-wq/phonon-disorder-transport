import unittest
import numpy as np
from chain.transport import masses, log_transmission, midpoint, conductance
from crossover import first_upward


class Transport(unittest.TestCase):
    def setUp(self):
        self.w = midpoint(128)
        self.m = masses(16,.3,'random',42)

    def test_perfect_chain(self):
        for n in [1,2,63,256]:
            np.testing.assert_allclose(log_transmission(np.ones(n),self.w),0,atol=1e-10)

    def test_defect(self):
        v = self.w**2
        theory = (4-v)/(4-v+.3**2*v)
        np.testing.assert_allclose(np.exp(log_transmission([1.3],self.w)),theory,rtol=1e-12)

    def test_dense_outgoing_system(self):
        for w in [.07,.4,.86,1.2,1.6,1.9]:
            q = 2*np.arcsin(w/2)
            d = np.diag(2-self.m*w*w).astype(complex)
            d -= np.eye(len(d),k=1)+np.eye(len(d),k=-1)
            d[0,0] -= np.exp(1j*q)
            d[-1,-1] -= np.exp(1j*q)
            u = np.linalg.solve(d,-2j*np.sin(q)*np.eye(len(d))[0])
            self.assertAlmostEqual(abs(u[-1])**2,np.exp(log_transmission(self.m,w)),places=11)
            self.assertAlmostEqual(abs(u[0]-1)**2+abs(u[-1])**2,1,places=11)

    def test_reverse(self):
        np.testing.assert_allclose(log_transmission(self.m,self.w),
                                   log_transmission(self.m[::-1],self.w),atol=1e-11)

    def test_block_identity(self):
        for heavy in [.7,1.3]:
            w = np.sqrt(2/heavy)
            matrix = np.array([[2-heavy*w*w,-1],[1.,0]])
            np.testing.assert_allclose(matrix@matrix,-np.eye(2),atol=1e-14)

    def test_order_invariance_at_resonance(self):
        a = [log_transmission(masses(64,.3,'dimer',k),np.sqrt(2/1.3)) for k in range(20)]
        self.assertLess(np.ptp(a),1e-12)

    def test_mass_balance(self):
        for order in ['random','alternating','dimer']:
            m = masses(40,.3,order)
            self.assertAlmostEqual(m.sum(),40)
            self.assertEqual((m>1).sum(),20)
            if order=='dimer':
                np.testing.assert_array_equal(m[::2],m[1::2])

    def test_quantum_limit(self):
        # G/(k_B omega_0 / 2pi) tends to pi^2 theta/3 for an open acoustic channel.
        self.assertAlmostEqual(conductance(np.ones(4096),.02),np.pi**2*.02/3,places=12)

    def test_classical_limit(self):
        a = np.exp(log_transmission(self.m,self.w))
        self.assertAlmostEqual(conductance(a,1e6),2*a.mean(),places=11)

    def test_extinction(self):
        z = log_transmission(np.full(2000,1.3),1.99)
        self.assertTrue(np.isfinite(z) and z < -1000)

    def test_root_finder(self):
        y = first_upward(np.arange(3),np.array([[-1.,1.,-2.],[-2.,-1.,-1.]]))
        self.assertEqual(y[0],.5)
        self.assertTrue(np.isnan(y[1]))

    def test_invalid_inputs(self):
        for m,w in [([],1),([-1],1),([1],0),([1],2),([1],np.nan)]:
            with self.assertRaises(ValueError):
                log_transmission(m,w)
        with self.assertRaises(ValueError):
            masses(7,.3,'random')
        with self.assertRaises(ValueError):
            conductance(np.ones(10),0)
