"""Independent identities; no reference CSV needed."""
import unittest
import numpy as np
from scipy.fft import rfft2
from scipy.optimize import brentq
from spinodal.model import Material, Grid, initial, potential, integrate


class Physics(unittest.TestCase):
    def setUp(self):
        self.p = Material(my=4, ky=2)
        self.g = Grid(48, 48., self.p)
        self.c = initial(48, 48., 4)
        self.h = rfft2(self.c)

    def test_flat_state(self):
        c = np.full_like(self.c, .37)
        new, _ = self.g.step(c, rfft2(c), .03)
        np.testing.assert_allclose(new, c, atol=1e-14, rtol=0)

    def test_invalid_state(self):
        with self.assertRaises(ValueError):
            potential(np.array([0., .5]), 2.6)
        with self.assertRaises(ValueError):
            self.g.step(self.c, self.h, -1)
        with self.assertRaises(ValueError):
            Material(kx=-1)

    def test_common_tangent(self):
        lo = brentq(lambda c: potential(c,2.6), .001,.3)
        self.assertAlmostEqual(potential(1-lo,2.6), 0, places=10)
        self.assertLess(lo, .2)
        self.assertGreater(self.p.curvature(lo), 0)
        self.assertLess(self.p.curvature(.5), 0)

    def test_gradient_energy(self):
        # dF[c+epsilon*v]/depsilon equals mean(mu*v).
        v = initial(48, 48, 13, amplitude=.1)-.5
        mu = potential(self.c,2.6)+self.g.inverse(self.g.cost*self.h)
        def energy(z):
            return self.g.energy(z, rfft2(z))
        h = 1e-5
        diff = (energy(self.c+h*v)-energy(self.c-h*v))/(2*h)
        self.assertAlmostEqual(diff, (v*mu).mean(), places=10)

    def test_parity_and_parseval(self):
        for n in [47,48]:
            g = Grid(n, 48, self.p)
            c = np.random.default_rng(2).uniform(.2,.8,(n,n))
            self.assertAlmostEqual(g.diagnostics(c,rfft2(c))['sd'], c.std(), places=13)

    def test_mass_and_dissipation(self):
        final, r, _ = integrate(self.g,self.c,.02,120,10)
        self.assertLess(abs(final.mean()-self.c.mean()), 1e-14)
        self.assertTrue(np.all(np.diff([x['energy'] for x in r])<0))

    def test_axis_swap(self):
        alt = Grid(48,48,Material(mx=4,kx=2))
        a,_ = self.g.step(self.c,self.h,.01)
        b,_ = alt.step(self.c.T,rfft2(self.c.T),.01)
        np.testing.assert_allclose(a,b.T,rtol=0,atol=1e-14)

    def test_mode_sign(self):
        for mode in [3,10]:
            q = 2*np.pi*mode/48
            c = .5+1e-5*np.tile(np.cos(q*np.arange(48)), (48,1))
            after,_ = self.g.step(c,rfft2(c),.002)
            self.assertEqual(np.sign(after.std()-c.std()), np.sign(self.p.rate(q,0)))

    def test_full_complex_reference(self):
        # Separate full-spectrum implementation, including both Nyquist axes.
        q = 2*np.pi*np.fft.fftfreq(48)
        k = q**2 + 2*q[:,None]**2
        m = q**2 + 4*q[:,None]**2
        c = self.c
        f = np.log(c/(1-c))+2.6*(1-2*c)
        ref = np.fft.ifft2(np.fft.fft2(c)*(1+.01*m)/(1+.01*m*(k+1))
                           - .01*m*np.fft.fft2(f)/(1+.01*m*(k+1))).real
        out,_ = self.g.step(c,self.h,.01)
        np.testing.assert_allclose(out,ref,atol=2e-15,rtol=0)

    def test_nested_noise(self):
        np.testing.assert_allclose(self.c,initial(96,48,4)[::2,::2],rtol=0,atol=1e-14)

    def test_angular_moment(self):
        c = .5+.1*np.tile(np.sin(2*np.pi*np.arange(48)/48),(48,1))
        for field, expected in [(c,1.),(c.T,-1.)]:
            self.assertAlmostEqual(self.g.diagnostics(field,rfft2(field))['alignment'],expected)
