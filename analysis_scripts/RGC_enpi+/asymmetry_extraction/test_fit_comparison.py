"""Known-amplitude tests for the five beam-spin fits."""
import unittest
import numpy as np
from fit_comparison import likelihood, five_fits, uu_likelihood, five_uu_fits, RATIOS


def toy(b):
    h = .12-.008*((b-1)%6)
    c = .04+.01*((b-1)//6)
    aux = {p:(f,.015) for p,f in zip(("su22","fa22","sp23"),(.3,.35,.4))}

    def term(a):
        # Equal exposure at sin(phi) = 1, exactly populated expected counts.
        n = 25000
        nplus = round(n*(1+.8*a)/2)
        return likelihood(np.where(np.arange(n)<nplus,1,-1), np.full(n,.8), np.zeros(n))

    fits = five_fits(term(h),[term(c)]*3,[term(f*h+(1-f)*c) for f,_ in aux.values()],aux)
    return dict(bin_number=b, tprime=.15+.2*((b-1)%6), fits=fits)


class TestBeam(unittest.TestCase):
    def test_exposure(self):
        term = likelihood(np.array([1,-1]),np.array([.8,.8]),np.array([.5,.5]))
        self.assertAlmostEqual(term(.25),np.log(1.1**2/(1.2*.8)))

    def test_recovery(self):
        fits = toy(1)["fits"]
        for k,a in zip(("hydrogen","carbon","ammonia","nh3_c","all_three"),(.12,.04,.068,.12,.12)):
            self.assertTrue(fits[k]["valid"])
            self.assertAlmostEqual(fits[k]["values"]["A"],a,delta=.0003)


    def test_stage_one_limit(self):
        h = np.array([1., -1., 1.])
        beam = np.array([.3, -.4, .5])
        imbalance = np.array([.02, .12, -.01])
        first = likelihood(h, beam, imbalance)
        second = uu_likelihood(h, beam, imbalance, np.ones(3), np.ones(3))
        for a in [-.2, 0, .13]:
            self.assertAlmostEqual(first(a), second(0, 0, a))

    def test_three_ratio_recovery(self):
        phi = (np.arange(12)+.5)*np.pi/6
        v, d, w = 1.4*np.cos(phi), .7*np.cos(2*phi), .6*np.sin(phi)
        def term(r):
            u = 1+v*r[0]+d*r[1]
            plus = np.rint(2000*(1+w*r[2]/u)).astype(int)
            h = np.concatenate([np.where(np.arange(4000)<n, 1, -1) for n in plus])
            return uu_likelihood(h, w.repeat(4000), np.zeros(len(h)), v.repeat(4000), d.repeat(4000))
        h, c = np.array([-.12,.15,.25]), np.array([.19,-.24,.17])
        aux = {p:(.35,.01) for p in ("su22","fa22","sp23")}
        mix = .35*h+.65*c
        fits = five_uu_fits(term(h), [term(c)]*3, [term(mix)]*3, aux)
        for key, expected in zip(("hydrogen","carbon","ammonia","nh3_c","all_three"),(h,c,mix,h,h)):
            self.assertTrue(fits[key]["valid"],key)
            np.testing.assert_allclose([fits[key]["values"][k] for k in RATIOS], expected, atol=.02)


if __name__ == "__main__":
    unittest.main()
