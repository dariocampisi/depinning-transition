import unittest
import numpy as np
from depinning.disorder import landscape
from depinning.dynamics import step, rhs
from relaxation.runner import trajectory, statistics


class TrajectoryChecks(unittest.TestCase):
    def test_solver_and_statistics_match_reference(self):
        for kind in ('RF','RB'):
            for law in ('uniform','gaussian'):
                m = landscape(73,413,kind=kind,law=law)
                dt = .025
                at = [0,1,7,21,128,300,501]
                h = np.zeros(73)
                lines, obs = [], []
                for i in range(at[-1]+1):
                    if i in at:
                        v = rhs(h,.82,m)
                        lines.append(h)
                        obs.append([h.mean(),v.mean(),h.var(),np.sqrt(np.mean(v**2)),np.abs(v).max()])
                    h = step(h,.82,m,dt)
                got = trajectory(m,.82,dt,np.array(at)*dt)
                np.testing.assert_allclose(got,lines,atol=1.e-11,rtol=0)
                np.testing.assert_allclose(statistics(got,m,.82),obs,atol=1.e-11,rtol=0)

    def test_guardrails(self):
        m = landscape(12,9,lo=-2,hi=2)
        for times in ([1.,.5],[.025],[0.,0.]):
            with self.assertRaises(ValueError):
                trajectory(m,1.,.1,times)
        with self.assertRaises(IndexError):
            trajectory(m,100.,.1,[0.,.1])
        with self.assertRaises(IndexError):
            trajectory(m,-100.,.1,[0.,.2])
        with self.assertRaises(ValueError):
            trajectory(m,1.,.8,[0.,.8])

    def test_clean_translation_and_force_ordering(self):
        t = np.arange(51)
        clean = landscape(64,45,strength=0)
        got = trajectory(clean,.71,.1,t)
        np.testing.assert_allclose(got,np.broadcast_to(t[:,None]*.71,got.shape))
        m = landscape(64,45)
        self.assertTrue(np.all(trajectory(m,.79,.1,t)<=trajectory(m,.81,.1,t)))
