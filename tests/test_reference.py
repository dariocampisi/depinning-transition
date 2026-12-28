import unittest
import numpy as np
from depinning.disorder import landscape
from depinning.dynamics import energy, rhs, step
from depinning.observables import measure


class PhysicsChecks(unittest.TestCase):
    def test_clean_translation(self):
        m = landscape(16, 20, strength=0)
        h = np.zeros(16)
        for _ in range(100):
            h = step(h, 0.7, m, 0.05)
        np.testing.assert_allclose(h, 3.5)

    def test_clean_cosine_and_time_convergence(self):
        n = 32
        q = 2 * np.pi * 5 / n
        initial = np.cos(q * np.arange(n))
        rate = 4 * np.sin(q / 2)**2
        m = landscape(n, 22, strength=0)
        errors = []
        for count in (20, 40, 80):
            h = initial.copy()
            for _ in range(count):
                h = step(h, 0., m, 1 / count)
            np.testing.assert_allclose(h, initial * (1 - rate/count)**count, atol=1e-14)
            errors.append(np.max(np.abs(h - initial * np.exp(-rate))))
        self.assertTrue(np.allclose(np.array(errors[:-1]) / errors[1:], 2, rtol=.03))

    def test_frozen_on_revisit_and_seed_replay(self):
        h = np.linspace(-1., 1., 19)
        for kind in ("RF", "RB"):
            m = landscape(19, 9, kind=kind)
            before = m.force(h)
            m.force(h + 11)
            np.testing.assert_array_equal(m.force(h), before)
            np.testing.assert_array_equal(landscape(19, 9, kind=kind).force(h), before)

    def test_force_balance_and_energy_gradient(self):
        h = np.linspace(-.9, .8, 24)
        for kind in ("RF", "RB"):
            m = landscape(24, 3, kind=kind)
            v = rhs(h, .37, m)
            self.assertAlmostEqual(v.mean(), .37 + m.force(h).mean())
            eps = 1e-5
            grad = [(energy(h+d, .37, m)-energy(h-d, .37, m))/(2*eps)
                    for d in eps*np.eye(24)]
            np.testing.assert_allclose(v, -np.array(grad), atol=1e-8)

    def test_energy_decreases_and_order_is_preserved(self):
        for kind in ("RF", "RB"):
            m = landscape(32, 0, kind=kind)
            h = np.zeros(32)
            upper = np.linspace(0, .2, 32)
            for _ in range(60):
                old = energy(h, .4, m)
                h = step(h, .4, m, .02)
                upper = step(upper, .4, m, .02)
                self.assertTrue(np.all(h <= upper))
                self.assertLessEqual(energy(h, .4, m), old + 1e-12)

    def test_disorder_type_and_variance(self):
        # Compare increment variance over two distances across independent columns.
        n = 8192
        h = np.zeros(n)
        for kind in ("RF", "RB"):
            for law in ("uniform", "gaussian"):
                m = landscape(n, 321, kind=kind, law=law, lo=-1, hi=34)
                f = m.force(h)
                self.assertLess(abs(f.mean()), .05)
                self.assertAlmostEqual(f.var(), 1., delta=.07)
                var = [np.var(m.potential(h+d)-m.potential(h)) for d in (4, 32)]
                ratio = var[1] / var[0]
                if kind == "RB":
                    self.assertTrue(.90 < ratio < 1.10)
                else:
                    self.assertTrue(6 < ratio < 10)

    def test_spectrum_normalization(self):
        for n in (31, 32):
            h = np.random.default_rng(42).normal(size=n)
            data = measure(h, np.zeros_like(h))
            s = data["S"]
            total = 2*s.sum() - s[0] - (s[-1] if n % 2 == 0 else 0)
            self.assertAlmostEqual(total/n, data["width2"])

    def test_reject_overflow_and_large_step(self):
        m = landscape(8, 123, lo=-1, hi=2)
        for z in (-5., 8.):
            with self.assertRaises(IndexError):
                m.force(np.full(8, z))
        with self.assertRaises(ValueError):
            step(np.zeros(8), .5, m, .6)
        with self.assertRaises(IndexError):
            step(np.zeros(8), 500., m, .02)


if __name__ == "__main__":
    unittest.main()
