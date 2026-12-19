"""Known-amplitude tests. Running directly also writes a separate synthetic preview."""
import json
from pathlib import Path
import unittest
import numpy as np
from bsa_stage1 import likelihood, five_fits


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


if __name__ == "__main__":
    from bsa_report import write_report
    out = Path("output/bsa_synthetic")
    out.mkdir(exist_ok=True, parents=True)
    (out/"stage_01.json").write_text(json.dumps(dict(demo=True, depol=False,
        bins=[toy(b) for b in range(1,25)])))
    write_report(out)
