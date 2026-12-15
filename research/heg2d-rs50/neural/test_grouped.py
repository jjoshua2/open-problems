# SPDX-License-Identifier: Apache-2.0
"""Deterministic checks of the optimizer independent of the Monte Carlo runs."""
import unittest
import numpy as np
import grouped as g


class StepTest(unittest.TestCase):
    def test_global_matches_previous_code(self):
        rng = np.random.default_rng(9208)
        E = rng.normal(-.01980,8e-5,(4,48))
        O = rng.normal(size=(4,48,1075))*np.geomspace(.001,10.,1075)
        for seed in g.START:
            old = g.base(seed)
            new = g.base(seed)
            g.m.update(old,E,O,True,85.,.12)
            g.update(new,E,O,85.,False)
            for k in g.m.KEYS:
                np.testing.assert_allclose(old[k],new[k],atol=1e-12,rtol=0)

    def test_uncorrelated_directions(self):
        # Orthogonal columns below their normalization floors. When just one
        # coefficient binds the box solver can keep the other direction intact.
        O = np.zeros((4,1075))
        O[:,950] = np.array([1,1,-1,-1])*.01
        O[:,54] = np.array([1,-1,1,-1])*.01
        E = -O[:,950]*.01-O[:,54]*.00002
        x,global_info = g.solve(E,O,1.,False)
        y,box_info = g.solve(E,O,1.,True)
        self.assertAlmostEqual(y[950],.03,places=9)
        expected = 26*.00002*.01**2/(.01**2+.08*.015**2)
        self.assertAlmostEqual(y[54],expected,places=7)
        self.assertGreater(y[54],x[54])
        self.assertGreater(box_info["quadratic_gain"],global_info["quadratic_gain"])

    def test_zero_force(self):
        for boxed in (True,False):
            step,info = g.solve(np.zeros(8),np.zeros((8,1075)),85.,boxed)
            np.testing.assert_array_equal(step,np.zeros(1075))
            self.assertEqual(info["length"],0.)

    def test_correlated_blocks_and_radius(self):
        rng = np.random.default_rng(98183)
        O = rng.normal(size=(64,1075))
        O[:,950:971] = O[:,:21] + .001*O[:,950:971]
        E = .002*O[:,0]+.001*O[:,11]
        d,info = g.solve(E,O,85.,True)
        self.assertLessEqual(np.std(O@d),g.RADIUS+1e-12)
        self.assertLessEqual(max(info["cap_fraction"].values()),1+1e-12)
        self.assertGreaterEqual(info["quadratic_gain"],info["common_gain"]-1e-14)
        self.assertLess(np.mean((E-E.mean())*(O@d)),0.)


if __name__ == "__main__":
    unittest.main()
