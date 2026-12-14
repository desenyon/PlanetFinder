"""Small offline checks of the Kepler and companion tests."""
import unittest
from types import SimpleNamespace

import numpy as np

import kcompanion as companion
import kpairnull as null
from kvets import stats


class Followup(unittest.TestCase):
    def test_frozen_sample(self):
        sample = null.predictions()
        self.assertEqual((len(sample), sample.kic.nunique()), (490, 180))

    def test_alias(self):
        a = SimpleNamespace(p=11., e=145., h=5.)
        self.assertFalse(null.distinct(a, SimpleNamespace(p=22., e=156., h=5.)))
        self.assertTrue(null.distinct(a, SimpleNamespace(p=18.617, e=146., h=5.)))

    def test_quarter_statistics(self):
        rng = np.random.default_rng(11)
        a = np.array([np.arange(47), rng.normal(size=47), rng.uniform(.2, 5., 47),
                      rng.integers(14, 18, 47)])
        self.assertAlmostEqual(null.score(null.moments(a).sum(axis=0)), stats(a)[2])
        self.assertTrue(np.isnan(null.score(np.zeros(4))))
        scores = np.array([[6., 3.], [2., np.nan], [8., 7.]])
        np.testing.assert_equal(null.pair_max(scores, [(0, 1), (1, 2)]), [2., -np.inf])

    def test_eccentric_velocity(self):
        t = np.linspace(-3., 3., 80)
        for e in (0., .6, .9):
            a, b, da, db = companion.ellipse(t, e)
            np.testing.assert_allclose((a+e)**2 + b**2/(1-e**2), 1.)
            plus = companion.ellipse(t+1e-6, e)
            minus = companion.ellipse(t-1e-6, e)
            np.testing.assert_allclose((np.array(plus[:2])-minus[:2])/2e-6,
                                       [da, db], atol=1e-7)

    def test_nuisance_fit(self):
        t = np.arange(9.)
        x = np.column_stack((np.ones_like(t), t))
        y = np.sin(t)
        op = companion.residual_operator(x, y, np.linspace(1., 3., len(t)))
        np.testing.assert_allclose(op @ x, 0., atol=1e-12)
        self.assertLess(companion.penalty(op, y, y[None, :])[0], 0.)
        self.assertGreater(companion.penalty(op, y, -y[None, :])[0], 0.)


if __name__ == "__main__":
    unittest.main()
