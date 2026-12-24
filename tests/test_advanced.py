"""Validate ensembles, symmetry, closed modes, and the independent scattering path."""
import unittest
import numpy as np
from chain.disorder import disrupt, transfer_check, modes
from chain.transport import log_transmission, masses, midpoint
from advanced.experiments import weights


class Extended(unittest.TestCase):
    def test_nested_damage(self):
        prior = set()
        for count in range(0,65,2):
            m = disrupt(128,.3,count,623)
            mixed = set(np.where(m[0::2]!=m[1::2])[0])
            self.assertTrue(prior.issubset(mixed))
            self.assertEqual(len(mixed),count)
            np.testing.assert_allclose(np.sort(m),np.repeat([.7,1.3],64))
            prior = mixed

    def test_intact(self):
        np.testing.assert_array_equal(disrupt(128,.3,0,2),masses(128,.3,'dimer',2))

    def test_invalid_damage(self):
        for k in [-2,3,66]:
            with self.assertRaises(ValueError):
                disrupt(128,.3,k,3)

    def test_scattering_product(self):
        for n in [4,12,24]:
            m = masses(n,.25,'random',7)
            for w in [.15,.5,1.,1.3,1.7]:
                self.assertAlmostEqual(transfer_check(m,w),np.exp(log_transmission(m,w)),places=10)

    def test_clean_modes(self):
        n = 66
        actual,_,_ = modes(np.ones(n))
        theory = 2*np.sin(np.arange(1,n+1)*np.pi/(2*(n+1)))
        np.testing.assert_allclose(actual,theory,atol=1e-13)

    def test_modal_residual(self):
        n = 32
        m = masses(n,.3,'dimer',53)
        freq,v,_ = modes(m)
        u = v/np.sqrt(m[:,None])
        spring = 2*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1)
        np.testing.assert_allclose(spring@u,m[:,None]*u*freq**2,atol=1e-12)
        np.testing.assert_allclose(u.T@(m[:,None]*u),np.eye(n),atol=1e-12)

    def test_sum_rule(self):
        m = masses(128,.3,'random',67)
        f,_,pr = modes(m)
        self.assertAlmostEqual(np.sum(f**2),np.sum(2/m),places=10)
        self.assertTrue(np.all((pr>=1/128)&(pr<=1+1e-12)))

    def test_reversal(self):
        m = masses(32,.2,'random',44)
        a,_,p = modes(m)
        b,_,q = modes(m[::-1])
        np.testing.assert_allclose(a,b,rtol=1e-10)
        np.testing.assert_allclose(p,q,rtol=1e-8)

    def test_thermal_partition(self):
        a = weights(midpoint(1024),[.04,.8,100])
        self.assertTrue(np.all(a>0))
        np.testing.assert_allclose(a.sum(1),1,atol=1e-14)

    def test_high_temperature(self):
        a = weights(midpoint(128),[1e5])
        np.testing.assert_allclose(a,1/128,rtol=1e-9)
