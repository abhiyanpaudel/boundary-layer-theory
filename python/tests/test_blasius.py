import unittest

import numpy as np

from boundary_layer import blasius, flat_plate


class TestBlasius(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sol = blasius()

    def test_shooting(self):
        sol = self.sol
        self.assertEqual(sol.f[0], 0.)
        self.assertEqual(sol.g[0], 0.)
        self.assertLess(abs(sol.g[-1]-1), 1.e-11)
        self.assertTrue(np.all(np.diff(sol.g) >= -1.e-13))
        self.assertAlmostEqual(sol.h[0], 0.3320573362, delta=2.e-9)
        np.testing.assert_allclose(sol.shots[-1], [sol.h[0], sol.g[-1]-1])

    def test_profile(self):
        # Kundu et al., Table 10.1
        u = [0.3297, 0.6297, 0.8459, 0.9555, 0.9915]
        np.testing.assert_allclose(self.sol.g[100:501:100], u, atol=2.e-4)

    def test_thickness(self):
        p = flat_plate(1., U=1., nu=1., sol=self.sol)
        self.assertAlmostEqual(p.delta99, 4.90999, places=4)
        self.assertAlmostEqual(p.delta_star, 1.72079, places=5)
        self.assertAlmostEqual(p.theta, 0.664115, places=5)
        self.assertAlmostEqual(p.delta_star/p.theta, 2.5911, places=4)

    def test_plate(self):
        x = np.array([.025, .1])
        p = flat_plate(x, sol=self.sol)
        self.assertAlmostEqual(p.delta99[1]/p.delta99[0], 2.)
        self.assertAlmostEqual(p.tau[1]/p.tau[0], .5)
        np.testing.assert_allclose(p.cf*np.sqrt(p.Re), 0.664115, atol=1.e-6)
        np.testing.assert_allclose(p.cd, 2*p.cf)
        np.testing.assert_allclose(p.cd*x/2, p.theta, rtol=5.e-6)

    def test_energy(self):
        x = np.array([.025, .1])
        p = flat_plate(x, sol=self.sol)
        q = flat_plate(x, U=10., sol=self.sol)
        scale = x/np.sqrt(p.Re)
        np.testing.assert_allclose(p.delta3/scale, 1.0444, atol=3.e-5)
        diss = 4*np.trapezoid(self.sol.h**2, self.sol.eta)
        np.testing.assert_allclose(p.delta3/scale, diss, atol=3.e-6)
        np.testing.assert_allclose(p.drag, 0.5*1.225*25*x*p.cd, rtol=5.e-6)
        np.testing.assert_allclose(p.loss, 0.5*1.225*125*scale*diss, rtol=3.e-6)
        np.testing.assert_allclose(q.delta3/p.delta3, 1/np.sqrt(2))
        np.testing.assert_allclose(q.drag/p.drag, 2**1.5)
        np.testing.assert_allclose(q.loss/p.loss, 2**2.5)

    def test_euler(self):
        a = blasius("euler", 100)
        b = blasius("euler", 200)
        self.assertLess(abs(b.h[0]-self.sol.h[0]), abs(a.h[0]-self.sol.h[0]))
        old = blasius("euler", n=6000, eta_max=6.)
        self.assertAlmostEqual(old.h[0], 0.33238983, places=7)

    def test_inputs(self):
        for x in (0., -1., np.nan, np.inf):
            with self.assertRaises(ValueError):
                flat_plate(x)
        for args in ({"method": "rk3"}, {"n": 5}, {"eta_max": 4}):
            with self.assertRaises(ValueError):
                blasius(**args)
