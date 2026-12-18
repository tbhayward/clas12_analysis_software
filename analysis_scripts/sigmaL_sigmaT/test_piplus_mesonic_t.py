import unittest
import numpy as np
from piplus_feasibility import MP, MPI, MN, exact_tmin, mesonic_t, selection_rows


class MesonicTest(unittest.TestCase):
    def test_lab_four_vectors(self):
        # q along z, arbitrary pion lab momenta, including off-peak recoils.
        nu, q2 = 4., 2.
        qz = np.sqrt(nu**2+q2)
        w = np.sqrt(MP**2+2*MP*nu-q2)
        px, pz = np.array([.1, .4]), np.array([3., 3.8])
        energy = np.sqrt(MPI**2+px**2+pz**2)
        mx2 = (MP+nu-energy)**2-px**2-(qz-pz)**2
        expected = (nu-energy)**2-px**2-(qz-pz)**2
        np.testing.assert_allclose(mesonic_t(q2, w, mx2, np.hypot(px, pz)), expected)

    def test_note_bins(self):
        x = np.repeat([.2, .3, .4, .5], 6)
        q2 = 14*MP*x
        w = np.sqrt(MP**2+14*MP-q2)
        tp = np.tile(np.arange(.15, 1.25, .2), 4)
        one = np.ones(24)
        energy = (exact_tmin(q2, w)-tp-MN**2+w**2+q2)/(2*MP)
        a = dict(xB=x, Q2=q2, W=w, Mx2=MN**2*one, pion_p=np.sqrt(energy**2-MPI**2),
                 helicity=one, runnum=one, fiducial_status=111*one, detector=one,
                 phi=one, y=.65*one, DepA=one, DepB=.6*one, DepV=one, DepW=one,
                 minus_tprime=-99*one)
        rows = selection_rows(a, "note", "radians")
        np.testing.assert_array_equal(rows["bin"], np.arange(1, 25))
        np.testing.assert_allclose(rows["minus_tprime"], tp)
