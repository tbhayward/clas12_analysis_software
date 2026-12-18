"""Small deterministic tests of the joint conditional objective."""
import unittest
import numpy as np
import extract_structure_function_ratios_carbon_subtracted as joint

prod = joint.prod


def sample(carbon):
    states = {}
    n = 120
    events = {k: np.ones(n) for k in (
        "bin_number xB minus_tprime minus_t W Mx2 Q2 epsilon DepA DepB DepC DepV "
        "DepW sin_theta_gamma cos_theta_gamma").split()}
    events.update(period_index=np.repeat(np.arange(3), n//3),
                  helicity=np.tile([-1, 1], n//2), runnum=np.tile([1, 1, 2, 2], n//4),
                  phi=np.linspace(0, 6.27, n), rV=np.full(n, 1.2), rB=np.full(n, .6),
                  rW=np.full(n, .7), rC=np.full(n, .8))
    for p in prod.PERIODS:
        states[p] = dict(run=np.array([1, 2]), q_plus=np.array([10., 14.]),
                         q_minus=np.array([12., 9.]),
                         pt=np.zeros(2) if carbon else np.array([-.7, .8]))
    return events, states


class JointTest(unittest.TestCase):
    def setUp(self):
        self.a, self.c = sample(False), sample(True)
        self.d = {(p, 1): prod.DilutionRecord(p, 1, 0, 0, .3+i*.05, .02)
                  for i, p in enumerate(prod.PERIODS)}
        self.nll = joint.joint_objective(self.a, self.c, self.d, 1)
        self.h = (.1, -.12, .09, .04, -.03, .15, .12)
        self.fs = (.31, .34, .42)

    def test_equal_shapes(self):
        nominal, _ = prod.make_bin_nll(*self.a, self.d, 1, "nominal")
        control, _ = prod.make_bin_nll(*self.c, prod._unit_dilutions(), 1, "nominal")
        self.assertAlmostEqual(self.nll(*self.h, *self.h[:3], *self.fs),
                               nominal(*self.h, *self.fs) + control(*self.h, 1., 1., 1.))

    def test_mixture(self):
        c = (-.2, .15, -.02)
        np.testing.assert_allclose(joint.mix(self.h, c, .3),
                                   (-.11, .069, .013, *self.h[3:]))
        self.assertLess(self.nll(*self.h, *c, *self.fs), prod.INVALID_NLL)
        self.assertEqual(self.nll(*self.h, -1.5, 0., 0., *self.fs), prod.INVALID_NLL)


if __name__ == "__main__":
    unittest.main()
