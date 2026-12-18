"""Small deterministic tests of the joint conditional objective."""
import unittest
from unittest.mock import patch
from pathlib import Path
from types import SimpleNamespace
import json
import tempfile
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


def stub_fit(ammonia, carbon, dilution, b, rga=None):
    for events, _ in (ammonia, carbon):
        if not np.all(events["bin_number"] == b) or len(events["bin_number"]) != 60:
            raise AssertionError("incorrect worker event selection")
    values = dict.fromkeys(joint.NAMES, float(b))
    fit = dict(values=values, errors=values)
    return dict(nominal=fit, joint=fit, warnings=[])


class JointTest(unittest.TestCase):
    def setUp(self):
        self.a, self.c = sample(False), sample(True)
        self.d = {(p, 1): prod.DilutionRecord(p, 1, 0, 0, .3+i*.05, .02)
                  for i, p in enumerate(prod.PERIODS)}
        self.nll = joint.joint_objective(self.a, self.c, self.d, 1)
        self.h = (.1, -.12, .09, .04, -.03, .15, .12)
        self.fs = (.31, .34, .42)

    def test_parallel_resume(self):
        for events, _ in (self.a, self.c):
            events["bin_number"][::2] = 2
        args = SimpleNamespace(bins=[2, 1], workers=2, refit=False)
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)
            inputs = args, out, self.a, self.c, self.d, "dilution", "cuts", "signature"
            with patch.object(joint, "fit_worker", stub_fit):
                joint.run_bins(*inputs)
            csv = (out/"comparison.csv").read_text()
            self.assertEqual(len(csv.splitlines()), 27)
            self.assertTrue(csv.splitlines()[1].startswith("1,"))
            with patch.object(joint, "fit_worker", side_effect=AssertionError):
                joint.run_bins(*inputs)
            path = out/"bin_01.json"
            result = json.loads(path.read_text())
            self.assertIsNone(joint.read_checkpoint(path, {"signature": "different"}))
            del result["signature"]
            prod.write_json(path, result)
            expected = dict(signature="signature", counts=result["counts"])
            self.assertIsNone(joint.read_checkpoint(path, expected))
            path.write_text("{")
            with patch.object(joint, "fit_worker", wraps=stub_fit) as worker:
                joint.run_bins(*inputs)
                worker.assert_called_once()
            self.assertEqual(csv, (out/"comparison.csv").read_text())

    def test_rga_exposure(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"events.npy"
            rows = np.array([(1, 5, 1, .2, .4, .5, 2., .7),
                             (1, 5, -1, .2, .4, .5, 2., .7)],
                            dtype=[(k, float) for k in "bin runnum helicity uu1 uu2 lu Q2 epsilon".split()])
            np.save(path, rows)
            term, stats = joint.hydrogen_term(({"p": [path]}, {("p", 5): (.8, 3., 1.)}, "all"), 1)
            self.assertEqual(stats["p"]["count"], 2)
            uu, beam = 1+.2*.1+.4*.2, .8*.5*.3
            prob = 3*(uu+beam)/(4*uu+2*beam)
            self.assertAlmostEqual(term(.1,.2,.3), -np.log(prob*(1-prob)))

    def test_rga_sample_variants(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            import sys
            sys.path.insert(0, str(joint.LT))
            import piplus_feasibility as lt
            rows = np.zeros(3, dtype=lt.DTYPE)
            rows["bin"], rows["runnum"], rows["helicity"] = 1, 5300, 1
            rows["Q2"] = [1.2, 1.5, 1.6]
            for period in lt.PERIODS:
                if not period.startswith("rga_"):
                    continue
                path = root/period
                path.mkdir()
                np.save(path/"data.npy", rows)
                prod.write_json(path/"selection.json", dict(
                    source={"t_definition": "mesonic_pi_plus_v1"}, binning="note",
                    entry_limit=None, selected_counts=[3]+[0]*23, selected_chunks=["data.npy"]))
            for sample, count in (("all", 15), ("inbending", 9), ("out-q2", 11)):
                inputs, identity = joint.rga_inputs(root, None, [1], sample)
                term, stats = joint.hydrogen_term(inputs, 1)
                self.assertEqual(sum(p["count"] for p in stats.values()), count)
                self.assertAlmostEqual(term(0, 0, 0), count*np.log(2))
                for period, p in stats.items():
                    if "_out_" in period and sample == "out-q2":
                        self.assertAlmostEqual(p["mean_Q2"], 1.6)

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
        self.assertGreaterEqual(self.nll(*self.h, -1.5, 0., 0., *self.fs), prod.INVALID_NLL)


if __name__ == "__main__":
    unittest.main()
