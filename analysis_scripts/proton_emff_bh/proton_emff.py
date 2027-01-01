"""Steps 1–87. Proton EMFF benchmark with JLab 6 and 12 GeV era XUU.
Run python3 proton_emff.py. See AUDIT.md for selections and uncertainty conventions.
"""

import hashlib
import math
import re
from copy import copy
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from itertools import combinations, product
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import gepard
from gepard.fits import th_KM15 as km15, th_KM10b
from gepard.gk import GoloskokovKrollCFF
from iminuit import Minuit
from scipy.optimize import brentq, least_squares, minimize

OUTPUT = Path(__file__).resolve().parent / "output"
TABLES = {98: "CLAS data base E145M1", 107: "Kin2", 108: "Kin3", 112: "KinX2", 113: "KinX3"}
SETTING = ["xB", "Q2", "t_abs"]
CUTS_PCT = range(1, 6)
SAYLOR_MIN = .343  # Inclusive |t| threshold (GeV²), chosen in the Step 8 scan.
NORM = {"jo2015": 0., "defurne2015": .028, "defurne2017": np.sqrt(.01**2 + .02**2 + .005**2),
        "saylor2018": .04, "georges2022": 0., "lee2026": .31}
INPUT = Path(__file__).resolve().parent / "import"
XUU_COLUMNS = ["xB", "Q2", "t_abs", "phi_trento_deg", "cross_section", "stat_error", "sys_error"]
TEST_ENERGY = 6.0  # GeV, selection diagnostic only
LABEL = {
    "xB": r"$x_B$",
    "Q2": r"$Q^2$ (GeV$^2$)",
    "t_abs": r"$|t|$ (GeV$^2$)",
    "phi_trento_deg": r"$\phi$ (Trento, degrees)",
}
BLUE, TEAL, ORANGE = "#204f80", "#007970", "#bd4b1d"


def load_table(table):
    """Preserve source row numbers and check units before combining tables."""
    source = gepard.dset[table]
    if table in range(129, 135):
        dataset, reference = "defurne2017", "arXiv:1703.09442"
        name = f"{source[0].in1energy:g} GeV"
        expected = [36, 36, 96, 96, 96, 90][table - 129]
        if len(source) != expected:
            raise ValueError(f"Unexpected table size for {table}")
    else:
        name = TABLES[table]
        dataset, reference = (("jo2015", "arXiv:1504.02009") if table == 98
                              else ("defurne2015", "arXiv:1504.05453"))
        if source.reference2.split(",")[0] != name:
            raise ValueError(f"Unexpected setting in table {table}")
    if (source.reference, source.observable, source.frame) != (reference, "XUU", "Trento"):
        raise ValueError(f"Unexpected Gepard dataset {table}")

    rows = []
    for i, p in enumerate(source):
        if p.newunits.get("XUU", source.y1unit) != "nb/GeV^4":
            raise ValueError(f"Unexpected XUU units in table {table}")
        if p.newframe != "BMK" or p.newunits["phi"] != "rad":
            raise ValueError(f"Unexpected internal angle convention at row {i}")
        # Gepard converts the original Trento angle to BMK on loading.
        # Restore the published angle for plots, keeping BMK for later theory.
        rows.append({
            "dataset": dataset, "gepard_id": table, "setting": name,
            "source_row": i, "ebeam": p.in1energy,
            "xB": p.xB, "Q2": p.Q2, "t": p.t, "t_abs": p.tm,
            "phi_bmk_rad": p.phi,
            "phi_trento_deg": (180 - np.degrees(p.phi)) % 360,
            "cross_section": p.val, "stat_error": p.errstat,
            "sys_error": p.errsyst, "norm_error": p.errnorm, "total_error": p.err,
        })
    data = pd.DataFrame(rows)

    if dataset == "defurne2017":
        # Gepard stores the entire 3.7% systematic as normalization.
        np.testing.assert_allclose(data.sys_error, .037*data.cross_section)
        data["norm_error"] = NORM[dataset]*data.cross_section
    else:
        np.testing.assert_allclose(data.ebeam, 5.75 if table == 98 else 5.7572)
        counts = data.groupby(SETTING).size()
        if len(counts) != (110 if table == 98 else 5) or not counts.eq(24).all():
            raise ValueError(f"Unexpected angular grid in table {table}")
    return data


def load_saylor():
    """Read only the unpolarized table. Keep physical line numbers for review."""
    lines = (INPUT / "saylor_CLAS6.txt").read_text().splitlines()
    first, second = [i for i, line in enumerate(lines) if line.startswith("xB")]
    if lines[first].split()[4] != "sig" or "Dx10" not in lines[second]:
        raise ValueError("Unexpected Saylor table headers")
    rows = []
    for i in range(first + 1, second):
        fields = lines[i].split()
        if not fields:
            continue
        if i + 1 == 3002 and fields[-1] == "0.00006.6481":
            print("Skipping Saylor line 3002 with malformed systematic")
            continue
        rows.append([i + 1, *map(float, fields)])
    data = pd.DataFrame(rows, columns=["source_line", *XUU_COLUMNS])
    if len(data) != 3007:
        raise ValueError("Check Saylor supplement against the original release")
    return direct_table(data, "saylor2018", "CLAS 2018", 5.88)


def direct_table(data, dataset, setting, energy):
    """Publication tables give Trento degrees and cross sections in nb/GeV⁴."""
    return data.assign(dataset=dataset, setting=setting, source_row=data.index, ebeam=energy,
                       t=-data.t_abs, phi_bmk_rad=np.deg2rad(180 - data.phi_trento_deg),
                       norm_error=NORM[dataset]*data.cross_section,
                       total_error=np.hypot(data.stat_error, data.sys_error))


def load_lee():
    path = INPUT / "clasdb_E214M1.txt"
    if path.read_text().splitlines()[1] != "Measurement E214M1":
        raise ValueError("Unexpected CLAS database release")
    data = pd.read_csv(path, sep="\t", skiprows=8, names=["bin", *XUU_COLUMNS])
    if len(data) != 1312 or data.bin.nunique() != 119 or not data.index.equals(pd.RangeIndex(1312)):
        raise ValueError("Check E214M1 table dimensions")
    return direct_table(data, "lee2026", "CLAS12", 10.604)


def load_georges():
    """Read only the numeric helicity-independent columns A–H of E12-06-114."""
    with ZipFile(INPUT / "E12-06-114.xlsx") as book:
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    rows = []
    for i, row in enumerate(sheet.findall(".//{*}row")[1:], start=2):
        if [c.get("r") for c in row[:8]] != [f"{col}{i}" for col in "ABCDEFGH"]:
            raise ValueError(f"Unexpected Georges columns at row {i}")
        rows.append([float(c.findtext("{*}v")) for c in row[:8]])
    data = pd.DataFrame(rows, columns=["xB", "Q2", "delta_t", "phi_trento_deg",
                                       "cross_section", "stat_error", "sys_upper", "sys_lower"])
    # Each setting occupies five 24-angle blocks in Table I order.
    xb, q2, energy = np.repeat([
        (.36, 3.20, 7.38), (.36, 3.60, 8.52), (.36, 4.47, 10.59),
        (.48, 2.70, 4.49), (.48, 4.37, 8.85), (.48, 5.33, 8.85),
        (.48, 6.90, 10.99), (.60, 5.54, 8.52), (.60, 8.40, 10.59),
    ], 120, axis=0).T
    np.testing.assert_allclose(data.xB, xb, atol=.03)
    np.testing.assert_allclose(data.Q2, q2, atol=.25)
    # Column C is signed t - t_min. Match the mass in the archived reconstruction.
    data["t_min"] = forward_t(data.xB, data.Q2, 0.9382720813)
    data["t_abs"] = -(data.t_min + data.delta_t)
    data["sys_error"] = (data.sys_upper.abs() + data.sys_lower.abs())/2
    return direct_table(data, "georges2022", data.index//120 + 1, energy)


def mark_bins(data):
    dataset = data.dataset.unique().item()
    data["norm_fraction"] = NORM[dataset]
    np.testing.assert_allclose(data.norm_error, data.norm_fraction*data.cross_section)
    data["scale_ok"] = data.norm_error.abs() <= data.sys_error
    if not data.scale_ok.all():
        print("Incompatible normalization variance at rows", data.index[~data.scale_ok].tolist())
    # Some tables contain all-zero triples. Treat these as empty bins,
    # distinct from a measured zero with a nonzero uncertainty.
    empty = data[["cross_section", "stat_error", "sys_error"]].eq(0).all(axis=1)
    finite = np.isfinite(data.select_dtypes("number")).all(axis=1)
    physical = (data.t < 0) & (data.Q2 > 0) & (data.xB > 0) & (data.xB < 1)
    errors_ok = (data.stat_error >= 0) & (data.sys_error >= 0) & (data.total_error > 0)
    data["status"] = np.select(
        [~finite | ~physical, empty, ~errors_ok], ["check", "empty", "check"],
        default="measured",
    )
    # Relative uncertainties are undefined at zero cross section.
    denominator = data.cross_section.abs().where(
        data.status.eq("measured") & data.cross_section.ne(0)
    )
    data["relative_error_pct"] = 100 * data.total_error / denominator


def summarize_dataset(data, measured):
    """Audit the table before any physics selection."""
    print(f"{data.dataset.iloc[0]}  |  Gepard {version('gepard')}  |  XUU")
    print(f"{len(data)} rows\n{data.status.value_counts().to_string()}")
    numeric = data.select_dtypes("number").drop(columns="relative_error_pct")
    print("Nonfinite input entries:", (~np.isfinite(numeric)).sum().sum())
    print("Negative cross sections:", (data.cross_section < 0).sum())
    print("Repeated setting and angle:", data.duplicated(["ebeam"] + SETTING + ["phi_trento_deg"]).sum())
    if data.status.eq("check").any():
        print(data.loc[data.status.eq("check")].to_string(index=False))
        raise ValueError("Resolve flagged rows before plotting.")

    # Dataset-specific checks. A change in the source warrants inspection.
    np.testing.assert_allclose(data.t_abs, -data.t)
    np.testing.assert_allclose(data.total_error, np.hypot(data.stat_error, data.sys_error))
    n = measured.groupby(["ebeam", *SETTING]).size()
    print(f"{len(n)} populated settings, {n.min()}–{n.max()} measured angles per setting")
    for name, unit in [("ebeam", "GeV"), ("xB", ""), ("Q2", "GeV²"),
                       ("t_abs", "GeV²"), ("phi_trento_deg", "deg"),
                       ("cross_section", "nb/GeV⁴")]:
        print(f"{name:18} {measured[name].min():.6g} to {measured[name].max():.6g} {unit}")
    print("Relative uncertainty percentiles (10, 25, 50, 75, 90) in %")
    for name in ["stat_error", "sys_error", "total_error"]:
        pct = 100 * measured[name] / measured.cross_section.abs().replace(0, np.nan)
        print(f"{name:18}", pct.quantile([.1, .25, .5, .75, .9]).round(2).tolist())
    large = measured.relative_error_pct > 100
    print("Total uncertainty above 100%:", large.sum())
    if 0 < large.sum() <= 5:
        print(measured.loc[large, ["source_row", *SETTING, "phi_trento_deg",
                                   "relative_error_pct"]].to_string(index=False))


# Match Gepard 0.9.10 constants so the comparison tests the equations.
MP = 0.938272013  # GeV
MU_P = 2.792847351
ALPHA = 0.0072973525205055605
GEV2_TO_NB = 389379.0  # 1 GeV^-2 in nb


# Kelly numerator and denominator coefficients in increasing powers of tau.
KELLY_E = (-0.24, 10.98, 12.82, 21.97)
KELLY_M = (0.12, 10.97, 18.86, 6.55)


def kelly_proton(t):
    """Kelly (PRC 70, 068202), fixed reference values, not fitted here."""
    tau = -t / (4 * MP**2)

    def ratio(norm, a, b, c, d):
        return norm * (1 + a*tau) / (1 + b*tau + c*tau**2 + d*tau**3)

    return ratio(1., *KELLY_E), ratio(MU_P, *KELLY_M)


def forward_t(x, q2, mass):
    eps2 = 4*mass**2*x**2/q2
    return -q2 * (2*(1-x)*(1-np.sqrt(1 + eps2)) + eps2) / (4*x*(1-x) + eps2)


def bh_weights(x, q2, t, energy, phi):
    """Return wE, wM for unpolarized BH = wE GE² + wM GM² in nb/GeV⁴.

    BMK (hep-ph/0112108), massless lepton, proton at rest, BMK phi in radians.
    x denotes xB. The argument q2 is positive Q² and t is signed.
    """
    y = q2 / (2 * MP * energy * x)
    eps2 = 4 * MP**2 * x**2 / q2
    tau = -t / (4 * MP**2)
    r = t / q2
    h = 1 - y - eps2*y**2/4
    root = np.sqrt(1 + eps2)

    # BMK (30)–(32). The lepton propagators carry angular dependence
    # in addition to the explicit cosine harmonics in the numerator.
    tmin = forward_t(x, q2, MP)
    k2 = -r * (1-x) * h * (1-tmin/t) * (
        root + (4*x*(1-x) + eps2) * (t-tmin) / (4*(1-x)*q2)
    )
    if np.any(k2 < 0) or np.any(h < 0):
        raise ValueError("Kinematics outside the physical BH region")
    k = np.sqrt(k2)
    j = (1-y-y*eps2/2)*(1+r) - (1-x)*(2-y)*r
    p1 = -(j + 2*k*np.cos(phi)) / (y*(1+eps2))
    p2 = 1 + r - p1

    # BMK (35)–(37). Each c_n = a_n U + b_n V with
    # U = F1² + tau F2² = (GE² + tau GM²)/(1+tau), V = (F1 + F2)² = GM².
    a0 = (8*k2*(2+3*eps2)/r
          + (2-y)**2*(2+eps2)*(-x**2/tau*(1+r)**2 + 4*(1-x)*(1+x*r))
          + 16*(1+eps2)*h*eps2*(1+tau))
    b0 = (16*k2*x**2
          + (2-y)**2*4*x**2*(x + (1-x+eps2/2)*(1-r)**2 - x*(1-2*x)*r**2)
          - 8*(1+eps2)*h*x**2*(1-r)**2)
    a1 = 8*k*(2-y)*(-x**2/tau - 2*x - eps2)
    b1 = 16*k*(2-y)*x**2*(1-(1-2*x)*r)
    a2 = -8*x**2*k2/tau
    b2 = 16*x**2*k2
    a = a0 + a1*np.cos(phi) + a2*np.cos(2*phi)
    b = b0 + b1*np.cos(phi) + b2*np.cos(2*phi)

    # BMK (22), (25). Integrate target azimuth and convert dy to dQ².
    flux = GEV2_TO_NB * ALPHA**3 * x*y**2 / (8*np.pi*q2**2*root)
    factor = flux / (x**2*y**2*(1+eps2)**2*t*p1*p2)
    w_e = factor * a / (1+tau)
    w_m = tau*w_e + factor*b
    return w_e, w_m


def theory_point(row, phi, energy=None):
    if energy is None:
        energy = row.ebeam
    pt = gepard.DataPoint(xB=float(row.xB), Q2=float(row.Q2), t=float(row.t),
                          phi=phi, observable="XUU", frame="BMK", process="ep2epgamma",
                          exptype="fixed target", in1energy=float(energy), in1charge=-1,
                          in1polarization=0, in2particle="p")
    pt.prepare()
    return pt


CFF_TERMS = ("H", "E", "Ht", "Et")


def cff_values(source, pt):
    return {part+term: float(getattr(source, part+term)(pt))
            for term in CFF_TERMS for part in ("Re", "Im")}


def predict_setting(row, phi, energy=None, *, model=km15):
    """One fixed (E, xB, Q², t), many BMK angles. Return cross sections in nb/GeV⁴."""
    pt = theory_point(row, phi, energy)
    # XUU explicitly averages the two beam helicities. For the decomposition,
    # zero polarization removes the helicity-odd terms at the amplitude-squared level.
    if model is not km15:
        # Swap only the eight leading-twist CFFs. Compute them once per setting,
        # since all azimuths share them. Never overwrite the baseline instance.
        values = model if isinstance(model, dict) else cff_values(model, pt)
        model = cff_model(values)
    reference = model.XUU(pt)
    flux = model.PreFacSigma(pt)
    dvcs = flux * model.TDVCS2unp(pt)
    interference = flux * model.TINTunp(pt)  # signed, for electrons

    we, wm = bh_weights(pt.xB, pt.Q2, pt.t, pt.in1energy, phi)
    ge, gm = kelly_proton(pt.t)
    bh = we*ge**2 + wm*gm**2
    ep = bh + dvcs + interference
    finite = np.isfinite([bh, dvcs, interference, ep]).all()
    if not finite or (bh <= 0).any() or (dvcs < 0).any() or (ep <= 0).any():
        raise ValueError(f"Invalid prediction at setting starting at {row.dataset}/{row.source_row}")
    np.testing.assert_allclose(bh, flux * model.TBH2unp(pt), rtol=1e-9, atol=0)
    np.testing.assert_allclose(ep, reference, rtol=1e-9, atol=0)
    if model is not km15:
        return pd.DataFrame(dict(ep=ep, dvcs=dvcs, interference=interference))
    return pd.DataFrame(dict(bh_wE=we, bh_wM=wm, GE_kelly=ge, GM_kelly=gm,
                             bh_kelly=bh, km15_dvcs=dvcs, km15_int=interference, km15_ep=ep))


def predict_measured(measured, model=km15, *, cffs=None):
    """Preserve source indices so predictions join back onto measured rows only."""
    frames = []
    for _, group in measured.groupby(["dataset", "ebeam", *SETTING]):
        row, phi = group.iloc[0], group.phi_bmk_rad.to_numpy()
        source = model if cffs is None else cffs[row.cff_id]
        pred = predict_setting(row, phi, model=source)
        # Diagnostic mask only. Never overwrite the measured-energy BH weights.
        if source is km15 and row.dataset == "jo2015":
            alt = predict_setting(row, phi, energy=TEST_ENERGY)
            pred["net_nonbh_frac_6GeV"] = 1 - alt.bh_kelly/alt.km15_ep
        pred.index = group.index
        frames.append(pred)
    print(f"BH and helicity-average checks passed for {len(measured)} points")
    return pd.concat(frames).loc[measured.index]


def classify_bh(points):
    """Classify the net correction and its two components without dropping rows."""
    d = points.km15_dvcs / points.km15_ep
    i = points.km15_int / points.km15_ep
    points["net_nonbh_frac"] = d + i
    points["abs_sum_frac"] = d + abs(i)
    print(f"Negative interference: {(i < 0).sum()} points")

    def categories(tol):
        small_net = points.net_nonbh_frac.abs() <= tol
        both_small = (d <= tol) & (abs(i) <= tol)
        both_large = (d > tol) & (abs(i) > tol)
        return np.select([~small_net, both_small, both_large],
                         ["outside", "A", "B"], default="mixed")

    scan = pd.DataFrame({f"{n}%": categories(n/100) for n in CUTS_PCT}, index=points.index)
    print("Counts at equal net and component thresholds")
    print(scan.apply(pd.Series.value_counts).fillna(0).astype(int).T)
    points["bh_case_5pct"] = scan["5%"]
    points["strict_5pct"] = points.abs_sum_frac <= .05
    # Half the logarithmic response of BH to GE, evaluated at Kelly.
    points["electric_share"] = points.bh_wE * points.GE_kelly**2 / points.bh_kelly


# Moradi et al., Eq. (9). Use their rounded anomalous moment for this benchmark.
KAPPA = 1.793
HBARC = 0.1973269804  # GeV fm
T_CUT = 4*.13957039**2  # Two-pion threshold (GeV²)


def to_sachs(t, f1, f2):
    return f1 + t*f2/(4*MP**2), f1 + f2


def pole_sachs(t, aE, aM, pE=2, pM=2):
    """P-poles on F1 and F2. Both powers default to the dipole benchmark."""
    f1 = (1 - t/aE)**-pE
    f2 = KAPPA * (1 - t/aM)**-pM
    return to_sachs(t, f1, f2)


def pole_radii(aE, aM, pE=2, pM=2):
    """Sachs radii in fm, with aE and aM in GeV²."""
    return dirac_radii(pE/aE, pM/aM)


def dirac_radii(sE, sM):
    return slope_radii(sE + KAPPA/(4*MP**2), (sE + KAPPA*sM)/(1+KAPPA))


def sachs_poles(t, aE, aM, pE, pM):
    return (1 - t/aE)**-pE, MU_P * (1 - t/aM)**-pM


def ppole(u, slope, q, norm):
    # q = 1/p keeps the exponential limit finite.
    if np.ndim(q):
        exponent = np.divide(np.log1p(slope*q*u),q,out=slope*u,where=q!=0)
        return norm*np.exp(-exponent)
    return norm*(np.exp(-slope*u) if q == 0 else np.exp(-np.log1p(slope*q*u)/q))


def unit_polynomial(u, coefficients):
    """Horner evaluation of a polynomial with constant term one."""
    value = coefficients[-1]
    for coefficient in reversed(coefficients[:-1]):
        value = coefficient + u*value
    return 1 + u*value


def polynomial(u, slope, a2, norm, *higher):
    return norm*unit_polynomial(u, (-slope, a2, *higher))


def inverse_polynomial(u, slope, c2, norm, *higher):
    return norm/unit_polynomial(u, (slope, c2, *higher))


def continued_fraction(u, slope, second, norm, *higher):
    """Evaluate the continued fraction as a ratio of polynomials."""
    if not higher:
        return norm*(1+second*u)/(1+(slope+second)*u)
    # CF3 and CF4 use the same ratio. At order 3, N is linear.
    h, *quadratic = higher
    num = 1 + second*u
    if quadratic:
        num = num + quadratic[0]*u**2
    return norm*num/(num + slope*u*(1 + h*u))


def positive_polynomial(end, *coeffs):
    """Require 1 + a1*u + ... > 0 at the endpoint and interior extrema."""
    if not all(map(math.isfinite, coeffs)) or unit_polynomial(end, coeffs) <= 0:
        return False
    # Interval Horner lower bound often certifies positivity without root finding.
    low = coeffs[-1]
    for c in reversed(coeffs[:-1]):
        low = c + min(0., end*low)
    if 1 + min(0., end*low) > 0:
        return True
    if len(coeffs) == 2:
        a, b = coeffs
        return b <= 0 or not 0 < -a < 2*b*end or a*a < 4*b
    derivative = [k*c for k, c in enumerate(coeffs, 1)]
    roots = np.roots(derivative[::-1])
    return all(unit_polynomial(r.real, coeffs) > 0 for r in roots
               if r.imag == 0 and 0 < r.real < end)


def family(name, channel):
    """Return an evaluator and named starting values in increasing order."""
    if name == "P-pole":
        return ppole, {"s"+channel: 2. if channel == "E" else 2/.6, "q"+channel: .5}
    kind, order = name[:-1], int(name[-1])
    functions = {"CF": continued_fraction, "IP": inverse_polynomial, "P": polynomial}
    if kind not in functions or order not in (2, 3, 4):
        raise ValueError(f"Unknown Sachs family {name}")
    if kind == "CF":
        keys = {2: ("b1", "b2"), 3: ("b1", "b23", "b3"), 4: ("b1", "n1", "h", "n2")}[order]
    else:
        prefix = "a" if kind == "P" else "c"
        keys = [f"{prefix}{i}" for i in range(1, order+1)]
    # The first parameter always stores the magnitude of the negative slope.
    values = {"P": [2., 1.], "IP": [3., 2.], "CF": [3., 0.]}[kind] + [0.]*(order-2)
    return functions[kind], {k+channel: v for k, v in zip(keys, values)}


def slope_radii(slope_e, slope_m, *_):
    """Convert positive normalized slope magnitudes to radii in fm."""
    return np.sqrt(6*HBARC**2*slope_e), np.sqrt(6*HBARC**2*slope_m)


def sachs_pole_radii(aE, aM, pE, pM):
    return slope_radii(pE/aE, pM/aM)


def sachs_pair(electric, magnetic):
    """Each slope is −G′(0)/G(0) in u = |t|. Fit both channels jointly."""
    ge, e = family(electric, "E")
    gm, m = family(magnetic, "M")
    # Keep both slopes first for covariance propagation and append higher orders last.
    if min(len(e), len(m)) > 2:
        raise ValueError("The order scan extends only one channel at a time")
    start = {key: val for pair in zip(e.items(), m.items()) for key, val in pair}
    start.update(e | m)  # Append the longer channel’s remaining parameters.
    split = len(e) - 2

    def evaluate(t, slope_e, slope_m, shape_e, shape_m, *extra):
        return (ge(-t, slope_e, shape_e, 1., *extra[:split]),
                gm(-t, slope_m, shape_m, MU_P, *extra[split:]))

    return evaluate, slope_radii, start


# Original fits use a,p for pole profiles. Shape tests use slope,1/p.
PAIRS = {f"{e}/{m}": sachs_pair(e, m) for e, m in product(("P-pole", "CF2", "IP2"), repeat=2)}


def order_sequences(max_order):
    """Vary one channel at a time. Ordinary polynomials always include P4."""
    sequences = []
    for kind in ("CF", "IP", "P"):
        orders = range(2, 5 if kind == "P" else max_order + 1)
        for pattern in ("{}/P-pole", "P-pole/{}", "IP2/{}"):
            sequences.append([pattern.format(f"{kind}{n}") for n in orders])
    return sequences


ORDER_SCAN = order_sequences(4)
ORDER_STUDIES = {"orders": (ORDER_SCAN, (.91,)),
                 "order_cuts": (order_sequences(3), (.30, .45, .60, .75, .91))}
ORDER_MODELS = {key: sachs_pair(*key.split("/")) for series in ORDER_SCAN
                for key in series if key not in PAIRS}
POLES = dict(aE=1., aM=.6, pE=2., pM=2.)
MODELS = {
    "Dipole": (pole_sachs, pole_radii, dict(aE=1., aM=.6)),
    "P-pole": (pole_sachs, pole_radii, POLES),
    "Sachs P-pole": (sachs_poles, sachs_pole_radii, POLES),
    "Sachs CF2": PAIRS["CF2/CF2"],
    "Sachs IP2": PAIRS["IP2/IP2"],
}


def dirac_poles(t, sE, sM, qE, qM):
    return to_sachs(t, ppole(-t, sE, qE, 1.), ppole(-t, sM, qM, KAPPA))


def linear_pole(t, slope, sM, qM):
    return 1+slope*t, ppole(-t, sM, qM, MU_P)


SHAPE_MODELS = {**MODELS, **PAIRS, **ORDER_MODELS,
                "P1/P-pole": (linear_pole, slope_radii, dict(slope=.9, sM=3., qM=.5)),
                "P-pole": (dirac_poles, dirac_radii, dict(sE=2., sM=2/.6, qE=.5, qM=.5)),
                "Sachs P-pole": PAIRS["P-pole/P-pole"]}


def radius_covariance(params, covariance, radii=pole_radii):
    """Differentiate the analytic radius formulas by complex steps, one parameter at a time."""
    # Im f(x + ih)/h gives the derivative without subtracting nearly equal numbers.
    h = 1e-20
    shifted = np.array(params) + 1j*h*np.eye(len(params))
    jac = np.array([np.imag(radii(*p)) for p in shifted]).T / h
    return jac @ covariance @ jac.T


def error_model(sample, tolerance, float_georges=False):
    """Absolute diagonal errors and shared normalization groups for fits and draws."""
    y, error = sample[["cross_section", "total_error"]].to_numpy().T
    # Remove each shared scale from the diagonal before profiling it.
    fraction = sample.norm_fraction.to_numpy()
    variance = error**2 - (fraction*y)**2
    if np.any(np.abs(fraction*y) > sample.sys_error.to_numpy()):
        raise ValueError("Scale variance exceeds the reported systematic variance")
    sigma = np.hypot(np.sqrt(variance), tolerance*y)
    # A free Georges scale uses the full pointwise errors and no Gaussian penalty.
    groups = []
    for name, idx in sample.groupby("dataset").indices.items():
        if name == "georges2022" and float_georges:
            groups.append((name, idx, 1., 0))
        elif fraction[idx].any():
            groups.append((name, idx, fraction[idx], 1))

    return sigma, groups


class FitFailure(RuntimeError):
    """An unsuccessful minimization, recorded separately in replica studies."""


def profile_scales(observed, prediction, sigma, groups):
    """Eliminate disjoint experiment scales analytically for any BH fit."""
    residual = (observed - prediction)/sigma
    pulls = {}
    penalty = 0.
    for name, idx, width, weight in groups:
        # Disjoint rows make each penalized scale a one-variable least squares fit.
        response = width*prediction[idx]/sigma[idx]
        pull = (response @ residual[idx]) / (weight + response @ response)
        residual[idx] -= pull*response
        pulls[name] = pull
        penalty += weight*pull**2
    return residual, pulls, penalty


def scale_residuals(observed, prediction, sigma, groups):
    """Residual vector for least_squares. Free scales carry no penalty."""
    delta, pulls, _ = profile_scales(observed, prediction, sigma, groups)
    penalties = [pulls[name] for name, _, _, penalized in groups if penalized]
    return np.concatenate((delta, penalties))


def fit_bh(sample, tolerance, *, model="Dipole", float_georges=False, target="cross_section",
           shape_test=False, nested=None, replica=False):
    """Fit the target column with pure BH. Always derive weights from the measured XUU."""
    t, we, wm = sample[["t", "bh_wE", "bh_wM"]].to_numpy().T
    sigma, groups = error_model(sample, tolerance, float_georges)
    observed = sample[target].to_numpy()
    sachs, _, start = (SHAPE_MODELS if shape_test else MODELS)[model]
    umax = -t.min()
    # Only one channel is extended in this scan. The other can still be IP2.
    ip = [(i, "c3"+ch in start) for i, ch in enumerate("EM") if "c1"+ch in start]
    cf = [key for key in start if key.startswith("b2")]
    poly = next((i for i, ch in enumerate("EM") if "a1"+ch in start), None)
    cf4 = next((i for i, ch in enumerate("EM") if "n2"+ch in start), None)

    # Fit the P3/P4 endpoint directly. A hard wall on the last
    # coefficient instead makes Minuit stall when G approaches zero.
    endpoint = poly is not None and len(start) > 4

    def coefficients(params):
        if endpoint:
            if not all(map(math.isfinite, params)):
                return (math.nan,)*len(params)
            base = unit_polynomial(umax, (-params[poly], params[poly+2], *params[4:-1]))
            last = (params[-1] - base)/umax**(len(params)-2)
            return (*params[:-1], last)
        return params

    def profile(*params):
        for i, extended in ip:
            if extended:
                if not positive_polynomial(umax, params[i], params[i+2], *params[4:]):
                    return np.inf, {}
            elif 1 + umax*(params[i] + umax*params[i+2]) <= 0:
                return np.inf, {}
        if poly is not None and not positive_polynomial(umax, -params[poly], params[poly+2], *params[4:]):
            return np.inf, {}
        if cf4 is not None:
            # N = 1 + n1*u + n2*u², h = b3+b4, b2 = n1-h, n2 = b2*b4.
            n1, h, n2 = params[cf4+2], params[4], params[5]
            if not np.isfinite((n1, h, n2)).all():
                return np.inf, {}
            b2 = n1 - h
            if (b2 == 0 and n2 != 0) or (b2 != 0 and 1 + umax*n2/b2 <= 0):
                return np.inf, {}
            if not positive_polynomial(umax, n1, n2):
                return np.inf, {}
        ge, gm = sachs(t, *params)
        prediction = we*ge**2 + wm*gm**2
        residual, pulls, penalty = profile_scales(observed, prediction, sigma, groups)
        return np.sum(residual**2) + penalty, pulls

    def minimize(initial):
        if endpoint:
            value = sachs(-umax, *initial.values())[poly] / (MU_P if poly else 1.)
            initial = initial.copy()
            initial.popitem()
            initial["endpoint"] = value
        fit = Minuit(lambda *p: profile(*coefficients(p))[0], *initial.values(), name=tuple(initial))
        fit.errordef = Minuit.LEAST_SQUARES
        fit.limits = (0, None)
        if model == "P1/P-pole":
            fit.limits["slope"] = (0, 1/umax)
        if endpoint:
            fit.limits["endpoint"] = (1e-12, None)
        for key in initial:
            if key.startswith(("b2", "b3", "h")):
                fit.limits[key] = (-1/umax, None)
            elif key.startswith(("c2", "c3", "c4", "a2", "a3", "a4", "n")):
                fit.limits[key] = (None, None)
        fit.tol = 1e-7
        return fit.migrad(ncall=3000 if shape_test else None)

    # A nested start preserves the lower-order predictions exactly.
    initial = start.copy()
    if nested:
        initial.update({key: nested[key] for key in start if key in nested})
        for ch in "EM":
            if "b23"+ch in start and "b2"+ch in nested:
                initial["b23"+ch] = nested["b2"+ch]
        if cf4 is not None:
            ch = "EM"[cf4]
            initial["n1"+ch] = nested["b23"+ch]
            initial["h"+ch] = nested["b3"+ch]
    fit = minimize(initial if replica else start)
    # CF2 and higher electric polynomials have competing branches even with a valid minimum.
    retry = not fit.valid or (nested and "chi2" in nested and fit.fval > nested["chi2"] + 1e-7)
    multistart = (cf and len(start) == 4) or "a3E" in start
    if shape_test and (not replica or multistart or retry):
        # Try both the CF positivity edge and distinct higher-order branches.
        seeds = [{"b1"+key[-1]: 4., key: -.8/umax} for key in cf]
        if len(start) > 4:
            last = next(reversed(start))
            if cf4 is None:
                seeds.extend({last: v} for v in ((-.05, .5) if poly is not None else (-.5, 2., 8.)))
            else:
                ch = "EM"[cf4]
                seeds.extend({"n1"+ch: h-.35, "h"+ch: h, last: -.35*b}
                             for h, b in [(-.7, -.7), (0., 0.), (.8, .8), (2., 1.)])
        if nested:
            seeds.append(start if replica else initial)
        for seed in seeds:
            trial_start = {**start, **seed}
            if not np.isfinite(profile(*trial_start.values())[0]):
                continue
            trial = minimize(trial_start)
            if trial.valid and (not fit.valid or trial.fval < fit.fval):
                fit = trial
    # Keep valid constrained fits for closure. Report limit flags separately.
    if not shape_test:
        fit.hesse()
    interior = fit.accurate and not fit.fmin.has_parameters_at_limit
    if not fit.valid or (not shape_test and not interior):
        raise FitFailure(f"Unreliable {model} fit at {tolerance:.0%}: {fit.fmin}")

    params = coefficients(tuple(fit.values))
    pulls = profile(*params)[1]
    return fit, pulls, dict(zip(start, params))


def fit_summary(fit, count, free_scales=0, model="Dipole"):
    _, radii, _ = MODELS[model]
    cov = np.asarray(fit.covariance)
    rE, rM = radii(*fit.values)
    rcov = radius_covariance(fit.values, cov, radii)
    dof = count - fit.nfit - free_scales
    params = {}
    for i, name in enumerate(fit.parameters):
        params[name] = fit.values[i]
        params[name + "_err"] = np.sqrt(cov[i, i])
    x, y = fit.parameters[:2]
    params[f"cov_{x}_{y}"] = cov[0, 1]
    params[f"rho_{x}_{y}"] = fit.covariance.correlation()[0, 1]
    return dict(N=count, chi2=fit.fval, ndof=dof, chi2_ndof=fit.fval/dof,
                **params,
                rE_fm=rE, rE_err_fm=np.sqrt(rcov[0, 0]),
                rM_fm=rM, rM_err_fm=np.sqrt(rcov[1, 1]), cov_rE_rM_fm2=rcov[0, 1])


def moradi_benchmark(measured):
    """Vary only the energy used for selection. Always fit at the Jo beam energy."""
    rows = []
    beam = measured.ebeam.unique().item()
    for energy, column in [(beam, "net_nonbh_frac"), (TEST_ENERGY, "net_nonbh_frac_6GeV")]:
        for n in CUTS_PCT:
            sample = measured.loc[measured[column].abs() <= n/100]
            fit, _, _ = fit_bh(sample, n/100)
            if energy == beam and n == 5:
                baseline = fit
                plot_fit_geometry(fit, sample)
            rows.append(dict(selection_GeV=energy, fit_GeV=beam, cut_pct=n,
                             **fit_summary(fit, len(sample))))
    fits = pd.DataFrame(rows)
    print("Dirac/Pauli dipoles (GeV²), Sachs radii (fm)")
    print(fits.drop(columns=["chi2", "ndof", "cov_aE_aM", "cov_rE_rM_fm2"])
          .round(5).to_string(index=False))
    return fits, baseline


def panels(rows, cols, title, subtitle):
    fig, axes = plt.subplots(rows, cols, figsize=(12, 7.6))
    fig.subplots_adjust(left=.09, right=.97, top=.81, bottom=.10, hspace=.48, wspace=.36)
    fig.text(.09, .93, title, fontsize=19, weight="bold", color="#142f48")
    fig.text(.09, .88, subtitle, fontsize=11, color="#41576a")
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(color="#e3e9ec", linewidth=.7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#95a6b1")
    return fig, axes


def save(fig, name, folder="jo2015"):
    fig.savefig(OUTPUT / folder / name, dpi=180)
    plt.close(fig)


def plot_kinematic_coverage(data, title, folder):
    fig, axes = panels(2, 2, f"{title}   /   Kinematic coverage",
                       f"{len(data):,} measurements at {', '.join(map(str, sorted(data.ebeam.unique())))} GeV     •     "
                       "Darker marks indicate overlapping measurements")
    for ax, (x, y) in zip(axes.flat, [
        ("xB", "Q2"), ("xB", "t_abs"), ("Q2", "t_abs"), ("phi_trento_deg", "t_abs")
    ]):
        ax.scatter(data[x], data[y], s=29, color=BLUE, alpha=.16, edgecolors="none")
        ax.set(xlabel=LABEL[x], ylabel=LABEL[y])
        if x == "phi_trento_deg":
            ax.set_xticks(range(0, 361, 60))
    save(fig, "01_kinematic_coverage.png", folder)


def plot_cross_section_examples(data, title, folder, examples):
    fig, axes = panels(2, 3, f"{title}   /   Angular dependence",
                       "XUU (nb/GeV⁴)     •     Q² and |t| in GeV²     •     "
                       "Inner bars show statistical error, outer bars show total error")
    settings = data.groupby(SETTING)
    for ax, (xb, q2, t_abs) in zip(axes.flat, examples, strict=True):
        points = settings.get_group((xb, q2, t_abs))
        # Avoid extrapolating into unsampled near-collinear lepton peaks.
        angle = np.linspace(points.phi_trento_deg.min(), points.phi_trento_deg.max(), 721)
        model = predict_setting(points.iloc[0], np.pi - np.deg2rad(angle))
        ax.axhline(0, color="#95a6b1", lw=.8)
        ax.plot(angle, model.km15_ep, color="#182635", lw=2, label="Total (KM15)")
        ax.plot(angle, model.bh_kelly, "--", color=ORANGE, lw=1.7, label="BH (Kelly)")
        ax.plot(angle, model.km15_dvcs, color=TEAL, lw=1.6, label="DVCS (squared amplitude)")
        ax.plot(angle, model.km15_int, "-.", color="#904495", lw=1.6, label="Interference")
        for err, color, width in [("total_error", "#82b4ce", 2.5),
                                  ("stat_error", BLUE, 1.2)]:
            ax.errorbar(points.phi_trento_deg, points.cross_section, yerr=points[err],
                        fmt="none", ecolor=color, elinewidth=width, capsize=2)
        ax.scatter(points.phi_trento_deg, points.cross_section, s=14, color=BLUE, zorder=3)
        ax.set_title(fr"$x_B={xb},\ Q^2={q2},\ |t|={t_abs:g}$", fontsize=11)
        ax.set(xlim=(0, 360), xticks=range(0, 361, 90))
        if ax.get_subplotspec().is_last_row():
            ax.set_xlabel(LABEL["phi_trento_deg"])
    fig.subplots_adjust(top=.76)
    axes[0, 0].legend(loc="upper center", bbox_to_anchor=(.51, .875),
                      bbox_transform=fig.transFigure, ncol=4, frameon=False)
    save(fig, "02_cross_section_examples.png", folder)


def plot_experimental_precision(data):
    fig, axes = panels(2, 3, "CLAS 2015   /   Experimental precision",
                       "Total uncertainty divided by the absolute cross section     •     "
                       "Orange lines mark the sample median")
    error = data.relative_error_pct.dropna()
    median = error.median()
    ax = axes[0, 0]
    ax.hist(error, bins=np.arange(0, error.max() + 2, 2), color=TEAL)
    ax.axvline(median, color=ORANGE, lw=2)
    ax.text(.95, .90, f"Median   {median:.1f}%", transform=ax.transAxes,
            ha="right", color=ORANGE, weight="bold")
    ax.set(xlabel="Relative uncertainty (%)", ylabel="Measurements per 2% bin")
    # Compare uncertainty components without assuming they are independent across bins.
    ax = axes[0, 1]
    scale = 100 / data.cross_section.abs().replace(0, np.nan)
    ax.scatter(data.stat_error * scale, data.sys_error * scale, s=12,
               color=BLUE, alpha=.3, edgecolors="none")
    ax.plot([0, 100], [0, 100], color=BLUE, linestyle="--", linewidth=1)
    ax.set(xlabel="Statistical (%)", ylabel="Systematic (%)", xlim=(0, 105), ylim=(0, 105))
    for ax, x in zip(axes.flat[2:], ["t_abs", "xB", "Q2", "phi_trento_deg"]):
        ax.scatter(data[x], data.relative_error_pct, color=TEAL, s=12, alpha=.28,
                   edgecolors="none")
        ax.axhline(median, color=ORANGE, lw=1.3)
        ax.set(xlabel=LABEL[x], ylabel="Relative uncertainty (%)", ylim=(0, error.max()*1.05))
        if x == "phi_trento_deg":
            ax.set_xticks(range(0, 361, 60))
    save(fig, "03_experimental_precision.png")


def compare_bh_cases(measured):
    """Compare the 5% samples at exact tabulated |t|, without rebinning."""
    selected = measured.loc[measured.bh_case_5pct != "outside"]
    groups = selected.groupby("bh_case_5pct")
    strict = selected.loc[selected.strict_5pct]
    counts = pd.crosstab(selected.t_abs, selected.bh_case_5pct)
    counts = counts.reindex(sorted(measured.t_abs.unique()), fill_value=0)
    counts["strict"] = strict.t_abs.value_counts().reindex(counts.index, fill_value=0)
    settings = selected.drop_duplicates(SETTING + ["bh_case_5pct"])
    shared = settings.loc[settings.bh_case_5pct != "mixed"].duplicated(SETTING).sum()
    print(f"5% net: {len(selected)} points, {shared} exact settings shared by A and B")
    print(counts)
    print("Medians by case")
    print(groups[["xB", "Q2", "electric_share", "relative_error_pct"]].median().round(4))

    fig, axes = panels(2, 2, "CLAS 2015   /   How BH dominance arises",
                       "Net correction within 5% of KM15 total    •    DVCS and interference terms above 5% in magnitude")
    fig.subplots_adjust(top=.76, wspace=.25, hspace=.48)
    kin, phi, hist, share = axes.flat
    styles = [("A", "A · neither", TEAL, "o"), ("mixed", "Mixed · one", "#98702a", "^"),
              ("B", "B · both", "#804899", "s")]
    x = np.arange(len(counts))
    bottom = np.zeros(len(counts))
    for index, (case, label, color, marker) in enumerate(styles):
        rows = groups.get_group(case)
        style = dict(color=color, marker=marker, s=26, alpha=.65, linewidths=0)
        kin.scatter(rows.xB, rows.Q2, label=f"{label} ({len(rows)})", **style)
        phi.scatter(rows.phi_trento_deg, rows.t_abs, **style)
        hist.bar(x, counts[case], bottom=bottom, color=color)
        bottom += counts[case].to_numpy()
        # Offsets separate the three groups at a common tabulated center.
        stats = rows.groupby("t_abs").electric_share.agg(["min", "median", "max"]) * 100
        pos = counts.index.get_indexer(stats.index) + .22*(index-1)
        share.vlines(pos, stats["min"], stats["max"], color=color, lw=1.6)
        share.scatter(pos, stats["median"], marker=marker, color=color, s=23)
    nonzero = counts.strict > 0
    hist.scatter(x[nonzero], counts.strict[nonzero], marker="_", s=160, color="#122538",
                 lw=2.5, label=f"Strict subset of A ({len(strict)})")
    kin.set(xlabel=LABEL["xB"], ylabel=LABEL["Q2"])
    phi.set(xlabel=LABEL["phi_trento_deg"], ylabel=LABEL["t_abs"], xticks=range(0, 361, 60))
    hist.set_ylabel("Measurements")
    share.set_ylabel("Electric share of BH (%)")
    for ax in (hist, share):
        ax.set_xticks(x, [f"{t:.2f}" for t in counts.index], fontsize=9)
        ax.set_xlabel(LABEL["t_abs"])
    share.set_title("Kelly reference   •   median and full range", fontsize=10)
    fig.legend(loc="upper center", bbox_to_anchor=(.52, .875), ncol=4, frameon=False)
    save(fig, "04_bh_cancellation.png")


def unit_circle():
    theta = np.linspace(0, 2*np.pi, 181)
    return np.array([np.cos(theta), np.sin(theta)])


def dipole_contour(fit, level):
    """Trace the actual objective along covariance-scaled rays from the minimum."""
    center = np.array(fit.values)

    directions = np.linalg.cholesky(fit.covariance) @ unit_circle()

    def residual(distance, direction):
        return fit.fcn(center + distance*direction) - fit.fval - level

    if (center[:, None] + 4*directions <= 0).any():
        raise ValueError("Contour search crosses a dipole scale boundary")
    distances = [brentq(residual, 0, 4, args=(v,)) for v in directions.T]
    boundary = center[:, None] + directions * distances
    delta = [fit.fcn(point) - fit.fval for point in boundary.T]
    np.testing.assert_allclose(delta, level, atol=1e-7, rtol=0)
    return boundary


def plot_fit_geometry(fit, sample):
    """Compare the 5% fit objective with its local quadratic approximation."""
    center = np.array(fit.values)
    cov = np.asarray(fit.covariance)
    radii = pole_radii(*center)
    rcov = radius_covariance(center, cov)
    fig, axes = panels(2, 2, "CLAS 2015   /   Dipole fit at 5.75 GeV",
                       f"{len(sample)} points   •   5% net cut   •   Joint contours above, pointwise fit errors below")
    fig.subplots_adjust(top=.78, hspace=.62, wspace=.26)
    scales, slopes, electric, magnetic = axes.flat

    for level, color, label in [(2.30, TEAL, "68%"), (5.99, BLUE, "95%")]:
        boundary = dipole_contour(fit, level)
        scales.plot(*boundary, color=color, label=label)
        slopes.plot(*pole_radii(*boundary), color=color)

    for ax, best, matrix, x, y in [
        (scales, center, cov, r"$a_E$ (GeV²)", r"$a_M$ (GeV²)"),
        (slopes, radii, rcov, r"$r_E$ (fm)", r"$r_M$ (fm)"),
    ]:
        ellipse = np.asarray(best)[:, None] + np.sqrt(5.99)*(np.linalg.cholesky(matrix) @ unit_circle())
        ax.plot(*ellipse, "--", color=ORANGE, label="95% Hessian")
        ax.scatter(*best, color="#172f46", s=28, zorder=4)
        rho = matrix[0, 1] / np.sqrt(matrix[0, 0]*matrix[1, 1])
        ax.text(.96, .86, fr"$\rho={rho:.3f}$", transform=ax.transAxes, ha="right")
        ax.set(xlabel=x, ylabel=y)
    scales.legend(loc="center", bbox_to_anchor=(.52, .84),
                  bbox_transform=fig.transFigure, ncol=3, frameon=False)

    plot_sachs_bands(electric, magnetic, sample, center, cov)
    save(fig, "05_dipole_geometry.png")


def plot_sachs_bands(electric, magnetic, sample, center, cov):
    """Divide by the standard Sachs dipole to make shape differences visible."""
    u = np.linspace(0, sample.t_abs.max(), 300)
    gd = (1 + u/.71)**-2
    ge, gm = pole_sachs(-u, *center)
    ke, km = kelly_proton(-u)
    # Derivatives of F1 and F2 with respect to their own dipole scales.
    aE, aM = center
    df1 = 2*u/aE**2 * (1+u/aE)**-3
    df2 = 2*u*KAPPA/aM**2 * (1+u/aM)**-3
    for ax, value, ref, norm, derivative, ylabel in [
        (electric, ge, ke, gd, -u*df2/(4*MP**2), r"$G_E/G_D$"),
        (magnetic, gm, km, MU_P*gd, df2, r"$G_M/(\mu_p G_D)$"),
    ]:
        gradient = np.array([df1, derivative])
        error = np.sqrt(np.sum(gradient * (cov @ gradient), axis=0))
        ax.axvspan(0, sample.t_abs.min(), color="#efefef", label="Extrapolation")
        ax.axhline(1, lw=1, color="#8998a4")
        ax.fill_between(u, (value-error)/norm, (value+error)/norm, color=TEAL, alpha=.23)
        ax.plot(u, value/norm, color=TEAL, label="Fit ± 1σ")
        ax.plot(u, ref/norm, "--", color=ORANGE, label="Kelly")
        ax.set(xlabel=LABEL["t_abs"], ylabel=ylabel, xlim=(0, u.max()))
    electric.legend(loc="center", bbox_to_anchor=(.52, .43),
                    bbox_transform=electric.figure.transFigure, ncol=3, frameon=False)


def load_tables(ids):
    return pd.concat([load_table(i) for i in ids], ignore_index=True)


def analyze(data, title, examples=None):
    mark_bins(data)
    measured = data.loc[data.status.eq("measured")]
    summarize_dataset(data, measured)
    predictions = predict_measured(measured)
    classify_bh(predictions)
    data = data.join(predictions, validate="one_to_one")
    points = data.loc[measured.index]
    print(pd.crosstab(points.setting, points.bh_case_5pct))
    folder = data.dataset.unique().item()
    path = OUTPUT / folder
    path.mkdir(parents=True, exist_ok=True)
    data.to_csv(path / "data.csv", index=False, float_format="%.15g")
    plot_kinematic_coverage(measured, title, folder)
    if examples:
        plot_cross_section_examples(measured, title, folder, examples)
    return points


def selected(data):
    return data.loc[data.net_nonbh_frac.abs() <= .05]


def compare_experiments(jo, hall, baseline):
    """KinX2 and KinX3 reuse events from Kin2 and Kin3. Never pool both selections."""
    jo = selected(jo)
    hall = selected(hall)
    rows = [dict(sample="Jo", **fit_summary(baseline, len(jo)))]
    contours = {"Jo": baseline}
    primary = ["Kin2", "Kin3"]
    for name, settings in [("Kin2+3", primary), ("KinX2+3", ["KinX2", "KinX3"])]:
        subset = hall.loc[hall.setting.isin(settings)]
        combined = pd.concat([jo, subset], ignore_index=True)
        separate, pull, _ = fit_bh(subset, .05)
        joint, joint_pull, _ = fit_bh(combined, .05)
        label = "Jo + " + name
        contours[label] = joint
        rows.append(dict(sample=name, hall_pull=pull["defurne2015"], **fit_summary(separate, len(subset))))
        rows.append(dict(sample=label, hall_pull=joint_pull["defurne2015"], **fit_summary(joint, len(combined)),
                         delta_chi2=joint.fval - baseline.fval - separate.fval))

    path = OUTPUT / "combined"
    path.mkdir(exist_ok=True)
    results = pd.DataFrame(rows)
    print(results[["sample", "N", "chi2_ndof", "rho_aE_aM", "rE_fm", "rE_err_fm",
                   "rM_fm", "rM_err_fm", "hall_pull", "delta_chi2"]].round(5).to_string(index=False))
    results.to_csv(path / "dipole_5pct.csv", index=False, float_format="%.15g")
    plot_comparison(contours, "Adding Hall A to CLAS", "KinX replaces Kin in the alternate fit",
                    "dipole_5pct.png")
    return pd.concat([jo, hall[hall.setting.isin(primary)]], ignore_index=True)


def plot_comparison(contours, title, note, filename):
    fig, axes = panels(1, 2, f"{title}   /   Dipole benchmark",
                       f"Joint 68% contours   •   5% net cut   •   {note}")
    fig.set_figheight(5.6)
    fig.subplots_adjust(bottom=.14, top=.74, wspace=.25)
    colors = [BLUE, TEAL, ORANGE, "#844698"]
    for (name, fit), color, style in zip(contours.items(), colors, ["-", "-", "--", "-."]):
        boundary = dipole_contour(fit, 2.30)
        axes[0].plot(*boundary, style, color=color, label=name)
        axes[1].plot(*pole_radii(*boundary), style, color=color)
        axes[0].scatter(*fit.values, color=color)
        axes[1].scatter(*pole_radii(*fit.values), color=color)
    axes[0].set(xlabel=r"$a_E$ (GeV²)", ylabel=r"$a_M$ (GeV²)")
    axes[1].set(xlabel=r"$r_E$ (fm)", ylabel=r"$r_M$ (fm)")
    fig.legend(loc="upper center", bbox_to_anchor=(.5, .85), ncol=len(contours), frameon=False)
    save(fig, filename, "combined")


def plot_scan(scan, control):
    fig, axes = panels(2, 2, "CLAS 2018   /   Sensitivity to the Saylor cut",
                       "6 GeV era dipole fits   •   5% net cut   •   4% Saylor scale prior   •   Dashed line excludes Saylor")
    fig.subplots_adjust(hspace=.43, wspace=.24)
    for ax, (key, label) in zip(axes.flat, [
        ("chi2_ndof", r"$\chi^2$/ndf"), ("n_saylor", "Saylor points retained"),
        ("rE_fm", r"$r_E$ (fm)"), ("rM_fm", r"$r_M$ (fm)"),
    ]):
        ax.plot(scan.tmin, scan[key], ".-", color=BLUE, lw=1.5)
        if key != "n_saylor":
            ax.axhline(control[key], color="#59636a", ls="--")
        for cut, color in [(.265, ORANGE), (SAYLOR_MIN, TEAL)]:
            ax.axvline(cut, color=color, lw=1, alpha=.6)
            ax.scatter(cut, scan.loc[scan.tmin == cut, key].item(), color=color,
                       label=f"{cut:.3f} GeV²", zorder=3)
        ax.set_ylabel(label)
        if ax.get_subplotspec().is_last_row():
            ax.set_xlabel("Minimum Saylor |t| (GeV²)")
    axes[0, 1].legend(frameon=False)
    save(fig, "saylor_scan.png", "combined")


def scan_saylor(prior, hall17, saylor):
    """Hold the other experiments fixed while varying the minimum Saylor |t|."""
    hall17 = selected(hall17)
    saylor = selected(saylor)
    control = pd.concat([prior, hall17], ignore_index=True)

    def result(label, sample, cut=np.nan, count=0):
        fit, pulls, _ = fit_bh(sample, .05)
        return dict(sample=label, tmin=cut, n_saylor=count, **fit_summary(fit, len(sample)), **pulls)

    excluded = result("No Saylor", control)
    rows = [result("Defurne 2017", hall17), excluded]
    for cut in sorted(saylor.t_abs.unique()):
        kept = saylor[saylor.t_abs >= cut]
        if len(kept) < 5:
            break
        sample = pd.concat([control, kept], ignore_index=True)
        rows.append(result("Scan", sample, cut, len(kept)))
        # Post-hoc influence check only. Keep both rows in every standard scan fit.
        if cut == .342 or len(kept) == len(saylor):
            reduced = kept[~kept.source_line.isin([2029, 2045])]
            if len(reduced) != len(kept) - 2:
                raise ValueError("Recheck Saylor source line numbering")
            rows.append(result("Omit pair", pd.concat([control, reduced], ignore_index=True),
                               cut, len(reduced)))
        if cut in (.265, SAYLOR_MIN) or len(kept) == len(saylor):
            alternate = sample.copy()
            mask = alternate.dataset == "saylor2018"
            alternate.loc[mask, "norm_fraction"] = .05
            rows.append(result("5% prior", alternate, cut, len(kept)))

    results = pd.DataFrame(rows)
    results.to_csv(OUTPUT / "combined" / "saylor_scan.csv", index=False, float_format="%.15g")
    show = results.loc[results.tmin.isna() | results.tmin.isin([saylor.t_abs.min(), .265, .342, SAYLOR_MIN])]
    print(show[["sample", "tmin", "n_saylor", "N", "chi2_ndof", "rho_aE_aM", "rE_fm",
                "rM_fm", "defurne2015", "defurne2017", "saylor2018"]].round(5).to_string(index=False))
    plot_scan(results[results["sample"] == "Scan"], excluded)
    return pd.concat([control, saylor[saylor.t_abs >= SAYLOR_MIN]], ignore_index=True)


def compare_jlab12(era6, georges, lee):
    """Add each new measurement separately, then both, to the same 6 GeV sample."""
    georges = selected(georges)
    lee = selected(lee)
    bins = pd.crosstab(lee.bin, lee.bh_case_5pct)
    print("Lee bins with both A and B:", ((bins.A > 0) & (bins.B > 0)).sum())
    full = pd.concat([era6, georges, lee], ignore_index=True)
    path = OUTPUT / "combined"
    cases = pd.crosstab(full.dataset, full.bh_case_5pct)
    cases["strict"] = full.groupby("dataset").strict_5pct.sum().astype(int)
    cases["N"] = full.groupby("dataset").size()
    print(cases)
    cases.to_csv(path / "cases_5pct.csv")

    rows, contours = [], {}
    for label, sample, free in [
        ("6 GeV era", era6, False),
        ("+ Georges", pd.concat([era6, georges]), False),
        ("+ Lee", pd.concat([era6, lee]), False),
        ("All six", full, False),
        ("Free Georges", full, True),
        ("No Saylor", full[full.dataset != "saylor2018"], False),
    ]:
        fit, pulls, _ = fit_bh(sample, .05, float_georges=free)
        if label not in ("Free Georges", "No Saylor"):
            contours[label] = fit
        scale = np.nan
        if "georges2022" in sample.dataset.values:
            scale = 1 + pulls.pop("georges2022", 0.)
        rows.append(dict(sample=label, **fit_summary(fit, len(sample), int(free)),
                         georges_scale=scale, **pulls))
    results = pd.DataFrame(rows)
    print(results[["sample", "N", "chi2_ndof", "rE_fm", "rM_fm", "rho_aE_aM",
                   "georges_scale", "lee2026"]].round(5).to_string(index=False))
    results.to_csv(path / "jlab12_5pct.csv", index=False, float_format="%.15g")
    plot_comparison(contours, "Adding the JLab12 measurements", "Georges scale fixed",
                    "jlab12_5pct.png")
    return full


def kelly_radius(coeffs):
    # G/G(0) = 1 + (a-b)|t|/(4M²) + ...
    a, b, *_ = coeffs
    return HBARC * np.sqrt(6*(b-a)) / (2*MP)


def kelly_closure(sample):
    """Hold kinematics, weights and the noiseless target fixed across models."""
    rows, curves = [], []
    for model, (sachs, _, _) in MODELS.items():
        fit, pulls, _ = fit_bh(sample, .05, target="bh_kelly", model=model)
        row = dict(model=model, **fit_summary(fit, len(sample), model=model), **pulls)
        if model == "Dipole":
            row.update(pE=2., pM=2.)
        for name, coeffs in zip("EM", (KELLY_E, KELLY_M)):
            truth = kelly_radius(coeffs)
            row[f"r{name}_true_fm"] = truth
            row[f"r{name}_bias_fm"] = row[f"r{name}_fm"] - truth

        if "pE" in fit.parameters:
            fit.minos("pE", "pM")
            for scale, power in [("aE", "pE"), ("aM", "pM")]:
                interval = fit.merrors[power]
                if not interval.is_valid:
                    raise RuntimeError(f"Unreliable profile for {power}")
                row[power + "_lo"] = fit.values[power] + interval.lower
                row[power + "_hi"] = fit.values[power] + interval.upper
                row[f"rho_{scale}_{power}"] = fit.covariance.correlation()[scale, power]

        ge, gm = sachs(sample.t, *fit.values)
        bh = sample.bh_wE*ge**2 + sample.bh_wM*gm**2
        delta = 100*(bh/sample.bh_kelly - 1)
        row["median_abs_bh_pct"] = delta.abs().median()
        rows.append(row)
        curves.append((sachs, fit.values, delta))

    results = pd.DataFrame(rows)
    print(results[["model", "chi2", "ndof", "rE_bias_fm", "rE_err_fm",
                   "rM_bias_fm", "rM_err_fm", "median_abs_bh_pct"]].round(5).to_string(index=False))
    results.to_csv(OUTPUT / "combined" / "kelly_closure.csv", index=False, float_format="%.15g")
    plot_closure(sample, curves, rows)


def plot_closure(sample, curves, rows):
    fig, axes = panels(2, 2, "Noiseless Kelly input   /   Form-factor recovery",
                       f"{len(sample):,} points   •   Gray shading marks extrapolation   •   Radius bars show local fit errors")
    fig.subplots_adjust(top=.76, hspace=.56)
    u = np.linspace(0, sample.t_abs.max(), 500)
    bias, cross = axes[1]
    colors = [BLUE, ORANGE, "#844698", TEAL, "#b22962"]
    offsets = np.linspace(-.24, .24, len(rows))
    percent = 100*np.arange(1, len(sample)+1)/len(sample)
    for row, (sachs, params, delta), color, offset in zip(rows, curves, colors, offsets, strict=True):
        model = row["model"]
        label = model if model.startswith("Sachs") else "Dirac/Pauli " + model
        ratios = 100*(np.array(sachs(-u, *params))/kelly_proton(-u) - 1)
        for ax, change in zip(axes[0], ratios):
            ax.plot(u, change, color=color, lw=2, label=label)
        cross.plot(np.sort(delta.abs()), percent, color=color, lw=2)
        for i, name in enumerate(["rE", "rM"]):
            bias.errorbar(i + offset, row[name + "_bias_fm"], yerr=row[name + "_err_fm"],
                          fmt="o", color=color, capsize=5)
    for ax in axes.flat:
        ax.axhline(0, color="#66737d", lw=.9, zorder=0)
    cross.set(xscale="log", xlim=(.01, 15), xlabel="Absolute BH difference (%)",
              ylabel="Points within difference (%)", title="BH recovery before scale shifts")
    for ax, label in zip(axes[0], [r"$G_E$", r"$G_M$"]):
        ax.axvspan(0, sample.t_abs.min(), color="#efefef", zorder=-1)
        ax.set(xlabel=LABEL["t_abs"], xlim=(0, u.max()), title=label + " relative to Kelly (%)")
    bias.set(title="Recovered radius minus Kelly (fm)", xlim=(-.5, 1.5))
    bias.set_xticks([0, 1], ["Electric", "Magnetic"])
    axes[0, 0].legend(loc="center", bbox_to_anchor=(.5, .83), ncol=len(rows),
                      bbox_transform=fig.transFigure, frameon=False)
    save(fig, "kelly_closure.png", "combined")


def benchmark_shapes(x):
    return np.exp(-x), (1+x/2)**-2


CUTS = (.20, .30, .45, .60, .91)
KELLY_RADII = (kelly_radius(KELLY_E), kelly_radius(KELLY_M))


BENCHMARK_RADIUS = .85  # fm, common to both synthetic channels
SHAPE_A = .18
B_VALUES = (.6, .8, 1.)


def modified_dipole(x, dip, a, b):
    return dip*(1 + a*(x/(1+b*x))**2)


def higher_shapes(x, dip):
    # C = 3/4 + A, D = 1/2 + A(1 + 2B). Only cubic and higher terms vary.
    return {B: modified_dipole(x, dip, SHAPE_A, B) for B in B_VALUES}


def truth_label(e, m):
    return f"B={e:.1f}" if e == m else f"BE={e:.1f},BM={m:.1f}"


def bh_target(we, wm, ge, gm):
    """Synthetic inputs are normalized to one. Restore the proton magnetic moment once."""
    return we*ge**2 + wm*(MU_P*gm)**2


def shape_studies(sample, radius):
    x = sample.t_abs * radius**2 / (6*HBARC**2)
    exp, dip = benchmark_shapes(x)
    basic = {"Exponential": exp, "Midpoint": (exp + dip)/2, "Dipole": dip}
    higher = higher_shapes(x, dip)
    grids = {"curvature_closure": basic, "higher_orders": higher}
    rows = []
    full = {study: [] for study in grids}
    for cut in CUTS:
        data = sample.loc[sample.t_abs <= cut]
        print(cut, len(data), data.t_abs.nunique(), data.dataset.value_counts().to_dict())
        targets = [("Kelly", "Kelly", "Kelly", data.bh_kelly, KELLY_RADII)]
        for study, shapes in grids.items():
            for e, m in product(shapes, repeat=2):
                ge, gm = shapes[e].loc[data.index], shapes[m].loc[data.index]
                targets.append((study, e, m, bh_target(data.bh_wE, data.bh_wM, ge, gm), (radius, radius)))
        for study, e, m, target, truth in targets:
            inputs = data.assign(target=target)
            for model in MODELS:
                result = shape_fit(inputs, model, truth, study == "Kelly")
                labels = dict(truth_E=e, truth_M=m, model=model)
                rows.append(dict(umax=cut, N=len(data), study=study, **labels,
                                 rE_true_fm=truth[0], rM_true_fm=truth[1], **result))
                if cut == CUTS[-1] and study in grids:
                    constants = {"A": SHAPE_A} if study == "higher_orders" else {}
                    full[study].append(dict(**labels, radius_fm=radius, **constants, **result))

    scan = pd.DataFrame(rows)
    scan.to_csv(OUTPUT / "combined" / "cutoff_scan.csv", index=False, float_format="%.15g")
    plot_cutoffs(scan)
    for study, shapes in grids.items():
        grid = pd.DataFrame(full[study])
        title = ("Radius bias with independent electric and magnetic shapes" if shapes is basic else
                 f"Radius bias at fixed curvature C = {.75+SHAPE_A:.2f}   /   Rows and columns give B")
        report_grid(grid, radius, list(shapes), study, title)


def shape_fit(data, model, truth, check_errors, nested=None, replica=False):
    fit, pulls, values = fit_bh(data, .05, model=model, target="target", shape_test=True, nested=nested, replica=replica)
    radii = SHAPE_MODELS[model][1]
    # All shape-test radii depend only on the first two parameters.
    params = fit.values[:2]
    re, rm = radii(*params)
    errors = {}
    if check_errors:
        fit.hesse()
        if fit.valid and fit.accurate and not fit.fmin.has_parameters_at_limit:
            cov = np.asarray(fit.covariance)[:2, :2]
            rcov = radius_covariance(params, cov, radii)
            errors = dict(rE_err_fm=np.sqrt(rcov[0, 0]), rM_err_fm=np.sqrt(rcov[1, 1]))
    bias = {} if truth is None else dict(rE_bias_fm=re-truth[0], rM_bias_fm=rm-truth[1])
    return dict(chi2=fit.fval, boundary=fit.fmin.has_parameters_at_limit,
                rE_fm=re, rM_fm=rm, **bias, **values, **pulls, **errors)


def revised_scales(sample, *, georges=None):
    """The corrected Georges table carries a separate point systematic and scale."""
    if georges is None:
        georges = GEORGES_PRIORS[GEORGES_A] if "point_sys" in sample else 0.
    fractions = sample.dataset.map({**NORM, "jo2015": .05, "saylor2018": .05, "georges2022": georges})
    shared = fractions*sample.cross_section
    return sample.assign(norm_fraction=fractions, norm_error=shared, scale_ok=shared.abs() <= sample.sys_error)


def empirical_targets(sample):
    u, we, wm = sample[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    targets = {"Kelly": (sample.bh_kelly, KELLY_RADII)}
    targets.update(native_targets(u, we, wm))
    return targets


def order_study(sample):
    """Compare nested fits at fixed partner family using noiseless empirical inputs."""
    sample = revised_scales(sample)
    rows = []
    for name, (target, truth) in empirical_targets(sample).items():
        data = sample.assign(target=target)
        for row in order_rows(data, truth):
            rows.append(dict(truth=name, rE_true_fm=truth[0], rM_true_fm=truth[1], **row))
    table = pd.DataFrame(rows)
    table.to_csv(OUTPUT / "combined" / "order_study.csv", index=False, float_format="%.15g")
    return table


def z_map(u, t0=0.):
    """Conformal map at spacelike t = −u. Ye uses t0 = −0.7 GeV²."""
    a, b = np.sqrt(T_CUT + u), np.sqrt(T_CUT - t0)
    return (a-b)/(a+b)


def fit_z(basis, we, wm, target, errors, width, free_slope=False):
    """Joint GE and GM/μp series at t0=0. Rows of coeff are powers 1 through K."""
    order = basis.shape[1]
    start = np.zeros((order, 2))
    start[:2] = -1.
    penalized = slice(1 if free_slope else 0, None)

    def residual(params):
        coeff = params.reshape(order, 2)
        ge, gm = (1 + basis @ coeff).T
        delta = scale_residuals(target, bh_target(we, wm, ge, gm), *errors)
        return np.concatenate((delta, coeff[penalized].ravel()/width))

    fit = least_squares(residual, start.ravel(), jac="3-point", ftol=1e-12, xtol=1e-12)
    if not fit.success:
        raise FitFailure(fit.message)
    coeff = fit.x.reshape(order, 2)
    # Check the positive branch over the extrapolation gap and the fitted interval.
    if np.any(coeff[0] >= 0) or not all(positive_polynomial(basis[:, 0].max(), *c) for c in coeff.T):
        raise FitFailure("Nonphysical z fit")
    prior_chi2 = np.sum((coeff[penalized]/width)**2)
    return coeff, prior_chi2


Z_PRIORS = [(2.5, False), (5., False), (10., False), (5., True)]
Z_SCAN = [(k, *prior) for k in (2, 3, 4, 6, 8, 10, 12) for prior in Z_PRIORS]
Z_REPLICAS = [(6, 5., False)] + [(12, *prior) for prior in Z_PRIORS]


def z_rows(name, sample, draws, truth, *, replicas, configs=None):
    """Reuse the basis, fit weights and reference grid across all draws."""
    u, we, wm = sample[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    errors = error_model(sample, .05)
    if configs is None:
        configs = Z_REPLICAS if replicas else Z_SCAN
    powers = z_map(u)[:, None]**np.arange(1, max(k for k, _, _ in configs)+1)
    grid, idx = np.unique(u, return_index=True)
    reference = normalized_forms(grid)[name]
    for replica, target in enumerate(draws):
        for order, width, free in configs:
            row = dict(truth=name, order=order, width=width, free_slope=free)
            if replicas:
                row.update(replica=replica, valid=True)
            basis = powers[:, :order]
            try:
                coeff, prior_chi2 = fit_z(basis, we, wm, target, errors, width, free)
            except FitFailure as exc:
                if not replicas:
                    raise
                yield dict(row, valid=False, failure=str(exc))
                continue
            forms_fit = (1 + basis @ coeff).T
            prediction = bh_target(we, wm, *forms_fit)
            delta, pulls, penalty = profile_scales(target, prediction, *errors)
            row.update(chi2=delta @ delta + penalty, prior_chi2=prior_chi2, **pulls)
            for i, ch in enumerate("EM"):
                radius = HBARC*np.sqrt(-6*coeff[0, i]/(4*T_CUT))
                row[f"r{ch}_true_fm"] = truth[i]
                row[f"r{ch}_fm"] = radius
                row[f"r{ch}_bias_fm"] = radius - truth[i]
                row[f"G{ch}_rmse"] = np.sqrt(np.mean((forms_fit[i, idx]-reference[i])**2))
                row.update({f"a{k}{ch}": v for k, v in enumerate(coeff[:, i], 1)})
            yield row


def z_study(sample):
    """Noiseless closure at all orders and widths."""
    sample = revised_scales(sample)
    table = pd.DataFrame(row for name, (target, truth) in empirical_targets(sample).items()
                         for row in z_rows(name, sample, [np.asarray(target)], truth, replicas=False))
    table.to_csv(OUTPUT / "combined/z_study.csv", index=False, float_format="%.15g")
    plot_z(table)
    return table


def plot_z(table):
    fig, axes = panels(2, 2, "Bounded z expansion   /   Noiseless radius bias",
                       "Fitted minus input radius (fm)   •   Both channels fitted together   •   Full measured range")
    fig.subplots_adjust(top=.76, hspace=.55)
    baseline = table[~table.free_slope]
    for col, ch in enumerate("EM"):
        top, bottom = axes[:, col]
        for (name, group), color in zip(baseline.groupby("truth", sort=False), [BLUE, TEAL, ORANGE, "#854589"]):
            y = f"r{ch}_bias_fm"
            scan = group[group.width == 5]
            top.plot(scan.order, scan[y], "o-", color=color, label=name)
            scan = group[group.order == 12]
            bottom.plot(scan.width, scan[y], "o-", color=color)
        top.set(title=f"$r_{ch}$   /   Width 5", xlabel="Maximum order K", xticks=sorted(table.order.unique()))
        bottom.set(title=f"$r_{ch}$   /   K = 12", xlabel="Gaussian width", xticks=[2.5, 5, 10])
        for ax in (top, bottom):
            ax.axhline(0, lw=.9, color="#657586", ls="--")
            ax.set_ylabel("Bias (fm)")
    axes[0, 0].legend(loc="lower left", bbox_to_anchor=(0, 1.13), ncol=4, frameon=False)
    save(fig, "z_study.png", "combined")


def replica_inputs(sample, stem, count=200, seed=1901):
    """Use the same point noise and scale draws for every truth and nested cut."""
    truths = {"Kelly": (sample.bh_kelly.to_numpy(), KELLY_RADII)}
    if stem != "kelly":
        sample = revised_scales(sample)
    if stem == "envelope":
        truths = {name: (target, name[:2]) for name, target in envelope_targets(sample)}
    if stem in ("mixed", "paired"):
        radius = BENCHMARK_RADIUS
        x = sample.t_abs.to_numpy()*radius**2 / (6*HBARC**2)
        shapes = higher_shapes(x, benchmark_shapes(x)[1])
        we, wm = sample[["bh_wE", "bh_wM"]].to_numpy().T
        # Keep Step 20's exact arithmetic on the diagonal for reproducibility.
        for b, g in shapes.items():
            truths[truth_label(b, b)] = ((we + MU_P**2*wm)*g**2, (radius, radius))
        if stem == "mixed":
            for e, m in product(shapes, repeat=2):
                if e != m:
                    target = bh_target(we, wm, shapes[e], shapes[m])
                    truths[truth_label(e, m)] = (target, (radius, radius))
    if stem in ("mixed", "z") or stem in ORDER_STUDIES:
        truths.update(native_targets(*sample[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T))

    noise, scales, shifts = replica_noise(sample, count, seed)
    for name, (truth, radii) in truths.items():
        yield name, sample, scales*truth + noise, radii, shifts


def replica_noise(sample, count, seed):
    rng = np.random.default_rng(seed)
    sigma, groups = error_model(sample, 0.)  # The 5% BH allowance enters fits only.
    # Columns follow the measurement order. Reordering the input rows changes
    # which fluctuation each point receives, even if the seed is unchanged.
    noise = sigma*rng.standard_normal((count, len(sample)))
    scales = np.ones_like(noise)
    shifts = {}
    # Keep Step 19's four draws first, then Jo (Step 20), then Georges (Step 58).
    # Changing the Georges width must never reshuffle another experiment's noise.
    order = {"jo2015": 1, "georges2022": 2}
    for name, idx, width, _ in sorted(groups, key=lambda g: order.get(g[0], 0)):
        shifts[name] = rng.standard_normal(count)
        # One random number per experiment and replica moves all its rows together.
        scales[:, idx] += shifts[name][:, None]*width
    return noise, scales, pd.DataFrame(shifts).add_prefix("draw_")


def order_rows(data, truth, replica=False, sequences=ORDER_SCAN):
    """Compare orders within one draw. Never replace a failed draw with a new one."""
    for series in sequences:
        previous = None
        for order, model in enumerate(series, 2):
            try:
                seed = previous if replica or order == 4 else None
                fit = shape_fit(data, model, truth, True, nested=seed, replica=replica)
                if previous and fit["chi2"] > previous["chi2"] + 1e-7:
                    raise FitFailure("missed nested minimum")
            except FitFailure as exc:
                if not replica:
                    raise
                yield dict(model=model, valid=False, failure=str(exc).split(":")[0])
                previous = None
                continue
            yield dict(model=model, valid=True, **fit)
            previous = fit


def fit_replicas(name, sample, draws, radii, shifts, *, stem, limit=None):
    """Columns of draws follow the full sample. Slice once per cut for all models."""
    if stem == "z":
        fits = pd.DataFrame(z_rows(name, sample, draws, radii, replicas=True))
        return fits.drop(columns="truth").join(shifts, on="replica")
    models = RADIUS_MODELS.get(stem, PAIRS if stem == "mixed" else MODELS)
    default_cuts = [limit or CUTS[-1]] if stem == "mixed" or stem in RADIUS_MODELS else CUTS
    sequences, cuts = ORDER_STUDIES.get(stem, (None, default_cuts))
    if stem == "subset":
        cuts = CUTS[-1:]
        sequences = [[ELECTRIC[2], ELECTRIC[0]], [MAGNETIC[2]]]
    if stem in ("electric", "envelope"):
        cuts = CUTS[-1:]
        # CF2 stands alone. Seed IP3 with the matching IP2 solution as in Step 30.
        sequences = [[ELECTRIC[1]], [ELECTRIC[2], ELECTRIC[0]]]
        if stem == "envelope":
            sequences.extend([model] for model in MAGNETIC)
    rows = []
    for cut in cuts:
        keep = sample.t_abs.to_numpy() <= cut
        data = sample.loc[keep].copy()
        for replica, target in enumerate(draws[:, keep]):
            data["target"] = target
            if sequences:
                fits = list(order_rows(data, radii, replica=True, sequences=sequences))
                if stem == "subset" and not all(f["valid"] for f in fits[:2]):
                    # Restart the nested sequence near the exponential limit on this same draw.
                    seed = shape_fit(data, ELECTRIC[2], radii, True, nested={"qM": .01}, replica=True)
                    high = shape_fit(data, ELECTRIC[0], radii, True, nested=seed)
                    if high["chi2"] > seed["chi2"] + 1e-7:
                        raise FitFailure("missed nested minimum on retry")
                    fits[:2] = [dict(model=m, valid=True, **f) for m, f in zip(sequences[0], (seed, high))]
                rows.extend(dict(replica=replica, umax=cut, **row) for row in fits)
                continue
            for model in models:
                try:
                    fit = shape_fit(data, model, radii, True)
                except FitFailure:
                    fit = {}  # Retain failed attempts in the denominator.
                rows.append(dict(replica=replica, umax=cut, model=model, valid=bool(fit), **fit))
        print(f"{name} replicas through {cut:.2f} GeV² complete", flush=True)

    return pd.DataFrame(rows).join(shifts, on="replica")


def replica_study(sample, stem, *, validate=False):
    weighting = stem in RADIUS_MODELS
    inputs = replica_inputs(sample, "mixed" if weighting else stem,
                            seed=3101 if weighting or validate else 1901)
    if weighting or stem in ORDER_STUDIES or stem in ("z", "envelope"):
        # Generate draws once in the parent and distribute by truth.
        with ProcessPoolExecutor(max_workers=8 if stem == "envelope" else 4) as pool:
            jobs = {name: pool.submit(fit_replicas, name, *args, stem=stem) for name, *args in inputs}
            frames = {name: job.result() for name, job in jobs.items()}
    else:
        frames = {name: fit_replicas(name, *args, stem=stem) for name, *args in inputs}
    keys = ENVELOPE_KEYS if stem == "envelope" else ["truth"]
    results = pd.concat(frames, names=keys).reset_index(level=keys)
    if validate:
        return envelope_weights(results)
    if weighting:
        return radius_study(results, stem)
    save_replicas(results.reset_index(drop=True), stem, sample)


IP3_PAIRS = {series[1]: series[0] for series in ORDER_SCAN if "IP3" in series[1]}


def extend_ip3(data, draws, radii, lower):
    """Complete the synthetic panel using the saved order-two solutions as starts."""
    rows = []
    parents = lower[lower.model.isin(IP3_PAIRS.values())]
    starts = parents.set_index(["replica", "model"]).to_dict("index")
    data = data.copy()
    for replica, target in enumerate(draws):
        data["target"] = target
        for model, parent in IP3_PAIRS.items():
            seed = starts[replica, parent]
            row = dict(replica=replica, model=model, valid=False)
            try:
                fit = shape_fit(data, model, radii, True, nested=seed, replica=True)
                if fit["chi2"] > seed["chi2"] + 1e-7:
                    raise FitFailure("missed nested minimum")
                row.update(valid=True, **fit)
            except FitFailure as exc:
                row["failure"] = str(exc).split(":")[0]
            rows.append(row)
    return pd.DataFrame(rows)


def fitted_forms(group, model, u):
    """Evaluate normalized curves on a shared grid for all draws of one pair."""
    evaluate, _, start = SHAPE_MODELS[model]
    params = group[list(start)].itertuples(index=False, name=None)
    pred = np.array([evaluate(-u, *p) for p in params])
    pred[:, 1] /= MU_P
    return pred


def selection_scores(panel, u):
    """Compare only common IDs, keeping empirical and controlled inputs separate."""
    models = list(PAIRS) + list(IP3_PAIRS)
    empirical = normalized_forms(u)
    x = u*BENCHMARK_RADIUS**2/(6*HBARC**2)
    shapes = higher_shapes(x, benchmark_shapes(x)[1])
    synthetic = {truth_label(e, m): np.array([shapes[e], shapes[m]])
                 for e, m in product(shapes, repeat=2)}
    rows = []
    for pool, refs in [("empirical", empirical), ("synthetic", synthetic)]:
        # Dimensions: truth, model, draw, then (for curves) momentum transfer.
        index = pd.MultiIndex.from_product([refs, models, range(200)], names=["truth", "model", "replica"])
        data = panel.reindex(index)
        if data.valid.isna().any():
            raise ValueError("Incomplete estimator comparison")
        shape = (len(refs), len(models), 200)
        valid = data.valid.to_numpy().reshape(shape)
        common = valid.all(axis=(0, 1))
        if common.sum() < 2:
            raise ValueError("Insufficient common draws for estimator comparison")
        good = data.loc[np.tile(common, shape[0]*shape[1])]
        flags = data.boundary.eq(True).to_numpy().reshape(shape)
        indexed = good.sort_index()
        curves = np.array([[fitted_forms(indexed.loc[name, model], model, u) - target
                            for model in models] for name, target in refs.items()])
        for i, ch in enumerate("EM"):
            radii = good[f"r{ch}_bias_fm"].to_numpy().reshape(*shape[:2], -1, 1)
            for objective, error in [("r"+ch, radii), ("G"+ch, curves[:, :, :, i])]:
                # Center within truth and u so correlation measures shared noise.
                bias = error.mean(axis=2, keepdims=True)
                noise = error - bias
                corr = np.corrcoef(noise.swapaxes(0, 1).reshape(len(models), -1))
                # Average over truths before estimating finite-replica uncertainty.
                loss = (error**2).mean(axis=3)
                mse = loss.mean(axis=2)
                pooled = np.sqrt(mse.mean(axis=0))
                best = pooled.argmin()
                influence = loss.mean(axis=0)/(2*pooled[:, None])
                gap_se = (influence-influence[best]).std(axis=1, ddof=1)/np.sqrt(common.sum())
                loo = (mse.sum(axis=0) - mse)/(len(refs)-1)
                for j, model in enumerate(models):
                    row = dict(pool=pool, objective=objective, model=model, paired_n=common.sum(),
                               attempts=valid[:, j].size, failed=(~valid[:, j]).sum(), flagged=flags[:, j].sum(),
                               bias=bias[:, j].mean(), rms_bias=np.sqrt((bias[:, j]**2).mean()),
                               spread=np.sqrt((noise[:, j]**2).mean()), rmse=pooled[j],
                               gap=pooled[j]-pooled[best], gap_mc_se=gap_se[j],
                               worst_rmse=np.sqrt(mse[:, j].max()), worst_truth=list(refs)[mse[:, j].argmax()])
                    for t, name in enumerate(refs):
                        row["rmse_"+name] = np.sqrt(mse[t, j])
                        row["omit_"+name] = np.sqrt(loo[t, j])
                    row.update({"corr_"+m: r for m, r in zip(models, corr[j])})
                    rows.append(row)
    scores = pd.DataFrame(rows)
    # Retain leaders on average, in the worst case, or after omitting one truth.
    objectives = ["rmse", "worst_rmse", *scores.filter(regex="^omit_").columns]
    minima = scores.groupby(["pool", "objective"])[objectives].transform("min")
    scores["leader"] = scores[objectives].eq(minima).any(axis=1)
    # A Monte Carlo near-tie also merits testing. Take the union across pools.
    keep = scores.leader | (scores.gap <= scores.gap_mc_se)
    scores["shortlist"] = keep.groupby([scores.objective, scores.model]).transform("any")
    return scores


def normalized_forms(u):
    # Keep the shape and native slope convention used by native_targets.
    # Divide out small normalization offsets from rounded published coefficients.
    origins = elastic_forms(0.)
    return {name: np.array(pair)/np.array(origins[name])[:, None]
            for name, pair in elastic_forms(u).items()}


def selection_study(sample):
    """Reuse full-range mixed and order fits. Only the synthetic IP3 rows are missing."""
    folder = OUTPUT / "combined"
    mixed = pd.read_csv(folder / "mixed_replicas.csv", float_precision="round_trip")
    orders = pd.read_csv(folder / "orders_replicas.csv", float_precision="round_trip")
    cubic = orders[orders.model.isin(IP3_PAIRS)]
    extra = []
    native = set(elastic_forms(0.))
    for name, data, draws, radii, shifts in replica_inputs(sample, "mixed"):
        if name in native:
            continue
        lower = mixed[mixed.truth == name]
        fitted = extend_ip3(data, draws, radii, lower)
        extra.append(fitted.join(shifts, on="replica").assign(truth=name, umax=CUTS[-1]))
    added = pd.concat(extra, ignore_index=True)
    panel = pd.concat([mixed, cubic, added]).set_index(["truth", "model", "replica"])
    if not panel.index.is_unique or not panel.umax.eq(CUTS[-1]).all():
        raise ValueError("Expected one full-range fit per truth, model and replica")
    # Every truth uses identical nuisance draws per ID.
    expected = shifts.loc[panel.index.get_level_values("replica")]
    if not np.allclose(panel[shifts.columns], expected, atol=1e-13, rtol=0):
        raise ValueError("Replica shifts are not aligned")
    scores = selection_scores(panel, np.unique(sample.t_abs))
    for stem, frame in [("selection_ip3", added), ("selection", scores)]:
        frame.to_csv(folder / f"{stem}.csv", index=False, float_format="%.15g")
    plot_selection(scores)


ELECTRIC = ["IP3/P-pole", "CF2/P-pole", "IP2/P-pole"]
MAGNETIC = ["IP2/IP2", "P-pole/P-pole", "IP2/CF2", "P-pole/CF2"]
RADIUS_MODELS = {"electric": ELECTRIC, "magnetic": MAGNETIC}


def radius_weights(errors, families=None):
    """One column per estimator. Count exact copies once and split their share."""
    flat = errors.reshape(-1, errors.shape[-1])
    x, first, group, count = np.unique(flat, axis=1, return_index=True,
                                        return_inverse=True, return_counts=True)
    moment = x.T @ x / len(x)  # Uncentered: keep both bias and shared fluctuations.
    mse = np.diag(moment)
    single = np.eye(len(mse))[mse.argmin()]
    equal = np.full(len(mse), 1/len(mse))
    inverse = mse.min()/mse if mse.min() > 0 else (mse == 0)
    # Rescale the objective so the optimizer tolerance is independent of units.
    m = moment / mse.max() if mse.max() else moment
    fit = minimize(lambda w: w @ m @ w, equal, jac=lambda w: 2*m @ w,
                   method="SLSQP", bounds=[(0., 1.)]*len(mse),
                   constraints={"type": "eq", "fun": lambda w: w.sum()-1},
                   options={"ftol": 1e-14})
    if not fit.success:
        raise FitFailure(fit.message)
    weights = {"Single": single, "Equal": equal, "Inverse MSE": inverse/inverse.sum(),
               "Joint MSE": fit.x}
    if families is not None:
        # Equal weight per magnetic family, then per distinct fit in that family.
        labels, membership, size = np.unique(np.asarray(families)[first], return_inverse=True,
                                             return_counts=True)
        weights["Family balanced"] = 1/(len(labels)*size[membership])
    return {name: w[group]/count[group] for name, w in weights.items()}


def radius_errors(panel, names, models, column):
    """Align alternatives by truth and paired noise ID. Never drop a failed draw."""
    chosen = panel[panel.truth.isin(names)]
    index = pd.MultiIndex.from_product([names, range(200)], names=["truth", "replica"])
    return paired_errors(chosen, index, models, column)


def paired_errors(panel, index, models, column, *, allow_limits=False):
    """Rows are ordered by input, then by paired replica ID."""
    chosen = panel[panel.model.isin(models)]
    if not chosen.valid.all() or (not allow_limits and chosen.boundary.any()):
        raise FitFailure("Review failed or flagged fits before weighting")
    wide = chosen.pivot(index=list(index.names), columns="model", values=column)
    values = wide.reindex(index)[models].to_numpy()
    if len(wide) != len(index) or not np.isfinite(values).all():
        raise ValueError("Incomplete or unexpected radius errors")
    return values.reshape(-1, 200, len(models))


def score_rules(train, tests, stem, worst=False):
    """Train once, then apply the same weights to each named test set."""
    models = RADIUS_MODELS[stem]
    families = [m.split("/")[1] for m in models] if stem == "magnetic" else None
    rules = radius_weights(train, families)
    rows = []
    for label, test in tests.items():
        for method, weights in rules.items():
            error = test @ weights
            row = dict(validation=label, method=method, **dict(zip(models, weights)),
                       train_rmse=np.sqrt(np.mean((train @ weights)**2)),
                       bias=error.mean(), rms_bias=np.sqrt(np.mean(error.mean(axis=1)**2)),
                       spread=np.sqrt(error.var(axis=1).mean()), rmse=np.sqrt(np.mean(error**2)))
            if worst:
                row["worst_rmse"] = np.sqrt(np.max(np.mean(error**2, axis=1)))
            rows.append(row)
    return rows


def weight_scores(train, test, names, other, stem):
    """Refit after omitting each truth or the two curves that use A1 data."""
    tests = {"Same inputs": test}
    if other is not None:
        tests["Other pool"] = other
    rows = score_rules(train, tests, stem)
    if other is None and "Bernauer" in names:
        mainz = np.isin(names, ["Bernauer", "Ye"])
        rows.extend(score_rules(train[~mainz], {"Bernauer + Ye": test[mainz]}, stem))
    for i, held in enumerate(names):
        rows.extend(score_rules(np.delete(train, i, axis=0), {held: test[i:i+1]}, stem))
    return pd.DataFrame(rows)


REFERENCES = ["Kelly", "AMT", "Ye", "Bernauer"]


def envelope_index():
    index = pd.MultiIndex.from_product([SHAPE_LABELS, SHAPE_LABELS, RADII, RADII, range(200)],
                                       names=ENVELOPE_KEYS[2:] + ENVELOPE_KEYS[:2] + ["replica"])
    return index, index.droplevel("replica").unique().droplevel(ENVELOPE_KEYS[:2])


def envelope_weights(test):
    """Hold out one shape pair at all nine radius pairs on independent noise."""
    folder = OUTPUT / "combined"
    cols = ENVELOPE_KEYS + ["replica", "model", "valid", "boundary", "rE_bias_fm", "rM_bias_fm"]
    train = pd.read_csv(folder/"envelope_replicas.csv", usecols=cols)
    index, pairs = envelope_index()
    refs = REFERENCES
    tables = []
    for stem, models in RADIUS_MODELS.items():
        column = "rE_bias_fm" if stem == "electric" else "rM_bias_fm"
        learn, fresh = [paired_errors(d, index, models, column) for d in (train, test)]
        panel = pd.read_csv(folder/f"{stem}_validation.csv")
        elastic = radius_errors(panel, refs, models, column)
        tests = {"Same inputs": fresh, "Global": elastic[:3]}
        tests.update({name: elastic[i:i+1] for i, name in enumerate(refs)})
        rows = score_rules(learn, tests, stem, worst=True)
        # Group by shape labels, independent of the radius values and CSV ordering.
        folds = []
        for e, m in pairs.unique():
            held = pairs == (e, m)
            folds.extend(score_rules(learn[~held], {f"{e}/{m}": fresh[held]}, stem, worst=True))
        # Each fold contains nine inputs. Pool squared errors, not fold weights.
        for method, group in pd.DataFrame(folds).groupby("method", sort=False):
            rms = np.sqrt((group[["rms_bias", "spread", "rmse"]]**2).mean())
            rows.append(dict(validation="Held out", method=method, bias=group.bias.mean(),
                             worst_rmse=group.worst_rmse.max(), **rms))
        tables.append(pd.DataFrame(rows + folds).assign(channel=stem))
    scores = pd.concat(tables, ignore_index=True)
    save_weight_tables("envelope", test[cols + ["rE_err_fm", "rM_err_fm"]], scores)
    plot_weights(scores, "envelope", "Radius weighting with entire shape pairs held out")
    return scores


def shortest_band(errors):
    """Shortest common signed-error interval covering ≥68% of each training row."""
    ordered = np.sort(errors, axis=1)
    n = ordered.shape[1]
    k = (68*n + 99)//100
    # An optimal left edge touches a draw and leaves at least k draws in every row.
    left = np.unique(ordered[:, :n-k+1])
    left = left[left <= ordered[:, n-k].min()]
    right = np.full_like(left, -np.inf)
    for row in ordered:
        # For each left edge, the largest required kth draw sets the shared right edge.
        right = np.maximum(right, row[np.searchsorted(row, left) + k - 1])
    best = np.argmin(right-left)
    return left[best], right[best]


def error_bands(errors):
    """Learn signed-error bounds. A band [a,b] yields [estimate-b, estimate-a]."""
    absolute = np.abs(errors)
    symmetric = {"Spread": np.sqrt(errors.var(axis=1).mean()),
                 "Quadrature": np.sqrt(np.mean(errors**2)),
                 "Pooled 68%": np.quantile(absolute, .68, method="inverted_cdf"),
                 "Max 68%": np.quantile(absolute, .68, axis=1, method="inverted_cdf").max()}
    bands = {name: (-w, w) for name, w in symmetric.items()}
    bands["Equal tails"] = np.quantile(errors, [.16, .84])
    bands["Shortest pooled"] = shortest_band(errors.reshape(1, -1))
    bands["Shortest common"] = shortest_band(errors)
    return bands


PRIMARY = {"E": ELECTRIC[0], "M": MAGNETIC[2]}


def subset_replicas(full, keep):
    """Slice after drawing to preserve the shared points and pulls of Steps 36–37."""
    groups = {"draw_"+name for name in full.dataset[keep].unique()}
    with ProcessPoolExecutor(max_workers=8) as pool:
        jobs = {}
        for split, seed in [("train", 1901), ("test", 3101)]:
            for key, sample, draws, radii, shifts in replica_inputs(full, "envelope", seed=seed):
                jobs[split, *key] = pool.submit(fit_replicas, key, sample.loc[keep], draws[:, keep],
                                               radii, shifts.loc[:, shifts.columns.isin(groups)], stem="subset")
        keys = ["split", *ENVELOPE_KEYS]
        return pd.concat({key: job.result() for key, job in jobs.items()}, names=keys).reset_index(level=keys)


def omission_label(name):
    return f"Without {name[:-4].title()} {name[-4:]}" if name else "All"


CLAS_DATA = ("jo2015", "saylor2018", "lee2026")


def measured_radii(full, *, consistency=False):
    """Each joint fit supplies one designated radius. Keep the partner as a diagnostic."""
    rows, checks = [], []
    data = revised_scales(full).assign(target=full.cross_section)
    sigma, groups = error_model(data, .05)
    predictions = []
    for omitted in (CLAS_DATA if consistency else [None, *sorted(full.dataset.unique())]):
        label = omission_label(omitted)
        sample = data if omitted is None else data[data.dataset != omitted]
        for model, fit in shortlist_fits(sample):
            ch = "E" if model in ELECTRIC else "M"
            evaluate, _, start = SHAPE_MODELS[model]
            ndof = len(sample) - len(start)
            rows.append(dict(sample=label, channel=ch, model=model, primary=model == PRIMARY[ch],
                             radius_fm=fit[f"r{ch}_fm"], N=len(sample), ndof=ndof,
                             chi2_ndof=fit["chi2"]/ndof, **fit))
            if model != PRIMARY[ch]:
                continue
            if fit["boundary"]:
                raise FitFailure(f"Review boundary in {label} {model}")
            ge, gm = evaluate(data.t.to_numpy(), *(fit[k] for k in start))
            bh = data.bh_wE.to_numpy()*ge**2 + data.bh_wM.to_numpy()*gm**2
            # Scales are disjoint. Profile the omitted experiment at fixed fitted shapes too.
            residual, pulls, _ = profile_scales(data.target.to_numpy(), bh, sigma, groups)
            chi2 = 0.
            for name, idx in data.groupby("dataset").indices.items():
                z = residual[idx]
                pull = pulls.get(name, 0.)
                scale = 1 + data.norm_fraction.iloc[idx[0]]*pull
                if name != omitted:
                    chi2 += z@z + pull**2
                elif consistency:
                    # This fit never saw these points. Only their shared scale uses them.
                    held = data.iloc[idx]
                    ratio = held.target.to_numpy()/bh[idx]
                    cols = ["dataset", "source_row", *SETTING, "phi_trento_deg", "bh_case_5pct", "net_nonbh_frac"]
                    predictions.append(held[cols].assign(
                        channel=ch, model=model, bh=bh[idx], scale=scale, sigma=sigma[idx],
                        dvcs=held.km15_dvcs/held.km15_ep, interference=held.km15_int/held.km15_ep,
                        raw=ratio, profiled=ratio/scale, z_raw=(held.target-bh[idx])/sigma[idx], z=z))
                checks.append(dict(sample=label, channel=ch, dataset=name, held_out=name == omitted, N=len(z),
                                   scale=scale, pull=pull, penalty=pull**2, data_chi2=z@z,
                                   mean=z.mean(), rms=np.sqrt(np.mean(z**2)), beyond3=(abs(z)>3).sum()))
            if not np.isclose(chi2, fit["chi2"], atol=1e-7, rtol=0):
                raise FitFailure("Residuals do not reproduce the fit")
    if consistency:
        return pd.concat(predictions, ignore_index=True)
    fits = pd.DataFrame(rows)
    baseline = fits[fits["sample"] == "All"].set_index("model").radius_fm
    fits["omission_shift_fm"] = fits.radius_fm - fits.model.map(baseline)
    return fits, pd.DataFrame(checks)


CASE_LABELS = ("A", "B", "A+B")



def case_mask(data, label):
    return data.bh_case_5pct.isin(label.split("+")).to_numpy()


def case_samples(data):
    for scope, subset in [("All", data), ("CLAS", data[data.dataset.isin(CLAS_DATA)])]:
        for label in CASE_LABELS:
            yield scope, label, subset[case_mask(subset, label)]
        yield scope, "net", subset
    yield "Lee", "net", data[data.dataset == "lee2026"]
    # Keep every A and B point. Add or remove only one experiment's mixed points.
    ab = case_mask(data, "A+B")
    for name in CLAS_DATA:
        yield "Mixed check", "A+B plus "+name, data[ab | (data.dataset == name)]
        yield "Mixed check", "net minus "+name, data[ab | (data.dataset != name)]


def frozen_intervals():
    """Step 43 net offsets. Held fixed for later transfer tests."""
    return pd.read_csv(OUTPUT/"combined"/"case_intervals.csv").query("case == 'net'").set_index("channel")


def local_coverage(full, *, wide=False):
    """Freeze Step 43 intervals and test nine shapes near the measured radii on fresh noise."""
    folder = OUTPUT / "combined"
    bands = frozen_intervals()
    data = revised_scales(full)
    count, seed = (200, WIDE_SEED) if wide else (500, 4401)
    pairs = product(WIDE_RADII, repeat=2) if wide else [(.860, .857), LOCAL_RADII]
    noise, scales, shifts = replica_noise(data, count, seed=seed)
    with ProcessPoolExecutor(max_workers=8) as pool:
        jobs = {key: pool.submit(fit_replicas, key, data, scales*target + noise, key[:2], shifts, stem="subset")
                for key, target in envelope_targets(data, pairs=pairs)}
        fits = pd.concat({k: job.result() for k, job in jobs.items()}, names=ENVELOPE_KEYS)
    fits = fits.reset_index(level=ENVELOPE_KEYS)
    if not fits.valid.all() or fits.boundary.any():
        raise FitFailure("Review local coverage fits")
    rows = []
    for (re, rm, model), group in fits.groupby([*ENVELOPE_KEYS[:2], "model"]):
        if model not in PRIMARY.values():
            continue
        ch = "E" if model == PRIMARY["E"] else "M"
        band = bands.loc[ch]
        errors = group.pivot(index="replica", columns=["truth_E", "truth_M"], values=f"r{ch}_bias_fm")
        if errors.shape != (count, 9) or errors.isna().any().any():
            raise ValueError("Incomplete coverage grid")
        # A positive fitted minus true error uses the lower side of the interval.
        hits = (errors >= -band.plus_fm) & (errors <= band.minus_fm)
        print(re, rm, ch, "coverage", hits.mean().mean(), "MC SE", hits.mean(axis=1).sem(), "quantiles", np.quantile(errors, [.16, .84]))
        for (e, m), values in errors.items():
            rows.append(dict(rE_true=re, rM_true=rm, channel=ch, truth_E=e, truth_M=m, bias_fm=values.mean(),
                             coverage=hits[e, m].mean(), symmetric=(values.abs() <= band.empirical_fm).mean(),
                             above_truth=(values > band.minus_fm).mean(), below_truth=(values < -band.plus_fm).mean()))
    pd.DataFrame(rows).to_csv(folder/("wide_coverage.csv" if wide else "local_coverage.csv"), index=False)


FF_MODEL = "IP2/CF2"
OBSERVABLES = ("GE", "GM", "ratio")
FF_GRID = np.r_[np.arange(110, 901, 10), 909]/1000
PROFILE_GRID = np.array([.11, .20, .30, .50, .70, .909])
# Rows are confidence levels. Columns are thresholds for one and two constraints.
PROFILE_CUTS = {0.6827: (1., -2*np.log1p(-.6827)), .95: (3.841458820694124, -2*np.log1p(-.95))}


def ff_values(ge, magnetic):
    """Convert GM/μp to physical GM and form the normalized ratio draw by draw."""
    return np.stack((ge, MU_P*magnetic, ge/magnetic), axis=-2)


def input_forms(u, key):
    """Return GE and GM/μp for an elastic name or a synthetic key with optional widening."""
    if isinstance(key, str):
        return normalized_forms(u)[key]
    re, rm, e, m, *extra = key
    return envelope(u, re, "E", *extra)[e], envelope(u, rm, "M", *extra)[m]


def pointwise_errors(draws, u, keys, model):
    """One row per generating configuration, one column per shared noise ID."""
    draws = draws.sort_values(keys + ["replica"])
    groups = draws.groupby(keys).size()
    if keys == ENVELOPE_KEYS:
        radii = RADII if len(groups) == 81 else WIDE_RADII
        if set(groups.index) != set(product(radii, radii, SHAPE_LABELS, SHAPE_LABELS)):
            raise ValueError("Mismatched synthetic input grid")
    if not groups.eq(200).all() or not np.array_equal(draws.replica, np.tile(np.arange(200), len(groups))):
        raise ValueError("Incomplete or repeated form-factor replicas")
    truth = [input_forms(u, key) for key in groups.index]
    target = ff_values(*np.array(truth).transpose(1, 0, 2))[:, None]
    ge, gm = fitted_forms(draws, model, u).transpose(1, 0, 2)
    if np.any(ge <= 0) or np.any(gm <= 0):
        raise FitFailure(f"Nonpositive {model} curve")
    error = ff_values(ge, gm).reshape(len(groups), 200, 3, len(u)) - target
    if not np.isfinite(error).all() or not (target > 0).all():
        raise ValueError("Invalid form-factor curves")
    return error, target


def measured_curves(sample, model, u, nested=None):
    """Profile the scales and retain the full fitted shape covariance."""
    fit, pulls, params = fit_bh(sample, .05, model=model, shape_test=True, nested=nested)
    fit.hesse()
    if not fit.valid or not fit.accurate or fit.fmin.has_parameters_at_limit:
        raise FitFailure(f"Review {model} covariance")
    p, cov = np.array(fit.values), np.asarray(fit.covariance)
    info = dict(N=len(sample), chi2=fit.fval, ndof=len(sample)-len(p), **params, **pulls)
    return (*curve_errors(model, u, p, cov), info, cov)


def curve_errors(model, u, p, cov):
    """Propagate the joint fit to GE, physical GM and their normalized ratio."""
    evaluate, _, start = SHAPE_MODELS[model]
    # Calibration scales affect the shape covariance, never the reported G(0).
    n = len(start)
    p, cov = p[:n], cov[:n, :n]

    def curves(p):
        ge, gm = evaluate(-u, *p)
        return ff_values(ge, gm/MU_P)

    # Complex-step derivatives retain GE–GM covariance in the ratio.
    jac = np.array([curves(p + 1j*step).imag for step in np.eye(len(p))*1e-20])/1e-20
    error = np.sqrt(np.einsum("iku,ij,jku->ku", jac, cov, jac))
    rho = np.sum(jac[:, 0]*(cov @ jac[:, 1]), axis=0)/(error[0]*error[1])
    return curves(p), error, rho


def plot_profiles(bands, loops):
    fig, axes = panels(2, 3, "IP2/CF2    /    pointwise profiles",
                       "Full fit in blue, Kelly in orange. Shading spans Δχ² ≤ 1 with all remaining parameters refitted.")
    fig.set_size_inches(13, 8)
    fig.subplots_adjust(wspace=.22, hspace=.25)
    kelly = ff_values(*normalized_forms(FF_GRID)["Kelly"])
    for k, (key, title) in enumerate(zip(OBSERVABLES, [r"$G_E$", r"$G_M/\mu_p$", r"$\mu_p G_E/G_M$"])):
        ax, rel = axes[:, k]
        x, y, lo, hi = bands.loc[bands.observable == key, ["t_abs", "estimate", "lower", "upper"]].to_numpy().T
        norm = MU_P if k == 1 else 1.
        ax.set(title=title, ylim=(0, .8) if k < 2 else (.8, 1.7))
        ax.fill_between(x, lo/norm, hi/norm, color=BLUE, alpha=.2)
        ax.plot(x, y/norm, color=BLUE)
        ax.plot(x, kelly[k]/norm, "--", color=ORANGE)
        rel.axhline(0, color=BLUE, lw=1)
        rel.fill_between(x, 100*(lo/y-1), 100*(hi/y-1), color=BLUE, alpha=.2, edgecolor=BLUE)
        rel.set(ylim=(-14, 14), xlabel=LABEL["t_abs"])
    axes[1, 0].set_ylabel("Shift from best fit (%)")
    save(fig, "form_profiles.png", "combined")

    fig, axes = panels(2, 3, "Electric–magnetic compensation    /    IP2/CF2",
                       "Joint profiles about the best fit (dot). Dark blue encloses nominal 68.27%, light blue 95%.")
    fig.set_size_inches(12, 9)
    fig.subplots_adjust(top=.80, wspace=.18, hspace=.32)
    for ax, (x, group) in zip(axes.flat, loops.groupby("t_abs")):
        ref = bands[bands.t_abs == x].set_index("observable")
        center = ref.loc[["GE", "GM"], "estimate"].to_numpy()
        for level, curve in group.groupby("level", sort=True):
            offsets = 100*(curve[["GE", "GM"]].to_numpy()/center - 1)
            ax.fill(*offsets.T, color=BLUE, alpha=.18 if level == .95 else .55)
        ax.scatter(0, 0, color="#142f48", s=14, zorder=3)
        ax.set(xlim=(-18, 18), ylim=(-18, 18), aspect="equal",
               title=rf"$|t|={x:.3f}$ GeV²     $\rho={ref.rho_EM.iloc[0]:.3f}$")
    for ax in axes[1]:
        ax.set_xlabel(r"Shift in $G_E$ (%)")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"Shift in $G_M$ (%)")
    save(fig, "form_contours.png", "combined")


def ep_predictor(data):
    """Return the prediction as a function of the two physical Sachs form factors."""
    we, wm = data[["bh_wE", "bh_wM"]].to_numpy().T
    if "ep_d" not in data:
        return lambda ge, gm: we*ge**2 + wm*gm**2
    # With CFFs fixed, DVCS is constant and the signed interference is linear.
    dv, ie, im = data[["ep_d", "ep_e", "ep_m"]].to_numpy().T
    return lambda ge, gm: we*ge**2 + wm*gm**2 + dv + ie*ge + im*gm


def form_residuals(sample, tolerance, *, model=FF_MODEL, share=0., across_t=False, errors=None):
    """Apply the experimental normalization to the entire trial prediction."""
    u = sample.t_abs.to_numpy()
    predict = ep_predictor(sample)
    sigma, groups = error_model(sample, tolerance) if errors is None else errors
    evaluate = SHAPE_MODELS[model][0]
    if share:
        # Each block belongs to one experiment, so its scale commutes with whitening.
        white = block_whitener(sample, sigma, share, across_t)
        sigma = np.ones(len(sample))

    def residual(p, y):
        e, m = evaluate(-u, *p)
        prediction = predict(e, m)
        if share:
            y, prediction = white(y), white(prediction)
        return scale_residuals(y, prediction, sigma, groups)
    return residual


def make_profile(sample, y, p0, *, tolerance=.05):
    """Return Δχ² at fixed form factors for either data or one simulated experiment."""
    residual = form_residuals(sample, tolerance)
    end = sample.t_abs.max()

    # Recompute the unconstrained cost at this draw's saved optimum, once per draw.
    r0 = residual(p0, y)
    minimum = r0 @ r0

    def profile(x, *, ge=None, gm=None, ratio=None, linear=None):
        # p = (c1E, b1M, c2E, b2M). Fixing GE or GM eliminates its slope.
        # For a ratio constraint GM remains free, so GE must follow each trial GM.
        free = [ge is None and ratio is None and linear is None, gm is None, True, True]

        def unpack(q):
            p = p0.copy()
            p[free] = q
            if gm is not None:
                p[1] = (MU_P/gm - 1)*(1/x + p[3])
            if linear is not None:
                # At fixed a GE + b GM, vary GM and solve for GE exactly.
                a, b, target = linear
                m = MU_P*(1+p[3]*x)/(1+(p[1]+p[3])*x)
                ge_x = (target-b*m)/a
            elif ratio is not None:
                ge_x = ratio*(1+p[3]*x)/(1+(p[1]+p[3])*x)
            else:
                ge_x = ge
            if ge_x is not None:
                p[0] = (1/ge_x - 1)/x - p[2]*x
            return p

        result = least_squares(lambda q: residual(unpack(q), y), p0[free], method="lm", ftol=1e-12)
        c, b, d, h = unpack(result.x)
        # SciPy returns half the sum of squares. A materially negative Δχ²
        # means that the supposed unconstrained optimum must be investigated.
        diff = 2*result.cost - minimum
        if (not result.success or not np.isfinite(diff) or diff < -1e-6 or min(c, b) <= 0
                or 1+h*end <= 0 or not positive_polynomial(end, c, d)):
            raise FitFailure(f"Review constrained minimum at {x}")
        return diff

    return profile, minimum


def profile_forms(full):
    sample = revised_scales(full)
    _, _, _, fit, cov = measured_curves(sample, FF_MODEL, FF_GRID)
    p = np.array([fit[k] for k in SHAPE_MODELS[FF_MODEL][2]])
    bands, loops = trace_profiles(sample, p, cov)
    for stem, frame in [("profiles", bands), ("contours", loops)]:
        frame.to_csv(OUTPUT/"combined"/f"form_{stem}.csv", index=False, float_format="%.12g")
    plot_profiles(bands, loops)


def trace_profiles(sample, p0, cov, *, grid=FF_GRID, joint_grid=PROFILE_GRID, h=.05):
    """Trace the experimental intervals and contours by finding threshold crossings."""
    values, se, rho = curve_errors(FF_MODEL, grid, p0, cov)
    profile, _ = make_profile(sample, sample.cross_section.to_numpy(), p0, tolerance=h)
    intervals, contours = [], []
    for x, center, sigma, corr in zip(grid, values.T, se.T, rho):
        for name, value, width in zip(OBSERVABLES, center, sigma):
            def objective(z):
                return profile(x, **{name.lower(): value + z*width}) - 1

            lo, hi = [value + width*brentq(objective, 0, side, xtol=1e-7) for side in (-2, 2)]
            intervals.append(dict(t_abs=x, observable=name, estimate=value, lower=lo,
                                  upper=hi, local_error=width, rho_EM=corr))

        if x not in joint_grid:
            continue
        # Covariance only spaces the rays. Every vertex uses a fresh joint profile.
        scale = np.diag(sigma[:2]) @ np.linalg.cholesky([[1, corr], [corr, 1]])
        for angle in np.linspace(0, 2*np.pi, 64, endpoint=False):
            step = scale @ [np.cos(angle), np.sin(angle)]

            def joint(r):
                e, m = center[:2] + r*step
                return profile(x, ge=e, gm=m)

            for level, (_, cut) in PROFILE_CUTS.items():
                radius = brentq(lambda r: joint(r)-cut, 0, 1.5*np.sqrt(cut), xtol=1e-7)
                e, m = center[:2] + radius*step
                contours.append(dict(t_abs=x, level=level, delta_chi2=cut, angle=angle, GE=e, GM=m))

    return pd.DataFrame(intervals), pd.DataFrame(contours)


def profile_draws(sample, draws, params, truth):
    """One generator, with rows of the draws and coefficients in replica order."""
    rows = []
    for i, (y, p0) in enumerate(zip(draws, params, strict=True)):
        profile, minimum = make_profile(sample, y, p0)
        for x, (e, m, r) in zip(PROFILE_GRID, truth, strict=True):
            # Membership requires evaluating the cost only at the known truth.
            rows.append((i, x, r, minimum, profile(x, ge=e), profile(x, gm=m),
                         profile(x, ratio=r), profile(x, ge=e, gm=m)))
    return pd.DataFrame(rows, columns=["replica", "t_abs", "true_ratio", "chi2", *OBSERVABLES, "joint"])


def profile_coverage(full, *, wide=False):
    """Reuse the archived optima and regenerate the cross sections in original row order."""
    folder = OUTPUT / "combined"
    panel = "Wide" if wide else "Elastic"
    keys = ENVELOPE_KEYS if wide else ["truth"]
    archive = pd.read_csv(folder/"pointwise_draws.csv.gz", float_precision="round_trip", low_memory=False)
    saved = archive[(archive.model == FF_MODEL) & (archive.panel == panel)]
    params = list(SHAPE_MODELS[FF_MODEL][2])
    fits = saved.set_index(keys + ["replica"])[params].sort_index()
    factors = [WIDE_RADII, WIDE_RADII, SHAPE_LABELS, SHAPE_LABELS] if wide else [REFERENCES]
    expected = pd.MultiIndex.from_product([*factors, range(200)], names=fits.index.names)
    if not fits.index.equals(expected.sort_values()) or not np.isfinite(fits.values).all():
        raise FitFailure(f"Check {panel} IP2/CF2 coefficients and replica IDs")

    # Reuse the same random errors at every truth within a panel. Each task
    # keeps all 200 IDs in order, including the shared experiment scale shifts.
    sample = revised_scales(full)
    noise, scales, _ = replica_noise(sample, 200, WIDE_SEED if wide else 3101)
    u, we, wm = sample[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    with ProcessPoolExecutor(max_workers=8) as pool:
        jobs = {}
        for key in product(*factors):
            name = key if wide else key[0]
            target = bh_target(we, wm, *input_forms(u, name))
            truth = ff_values(*input_forms(PROFILE_GRID, name)).T
            jobs[name] = pool.submit(profile_draws, sample, scales*target + noise,
                                     fits.loc[name].to_numpy(), truth)
        tests = pd.concat({k: job.result() for k, job in jobs.items()}, names=keys)
    tests = tests.reset_index(level=keys).reset_index(drop=True)
    if not wide:
        tests = tests.drop(columns="true_ratio")
    stem = "wide_profile" if wide else "profile"
    tests.to_csv(folder/f"{stem}_tests.csv.gz", index=False, float_format="%.13g")
    summarize_profiles(tests, wide=wide)


def summarize_profiles(tests, *, wide=False):
    """Estimate coverage per truth and average paired indicators before computing SE."""
    cols = [*OBSERVABLES, "joint"]
    # Fixing both form factors also fixes their ratio, so the joint Δχ²
    # cannot be smaller than any of the three individual values.
    if (tests.joint + 1e-6 < tests[list(OBSERVABLES)].max(axis=1)).any():
        raise FitFailure("A joint constraint cannot improve the one-constraint minimum")

    folder = OUTPUT / "combined"
    keys = ENVELOPE_KEYS + ["true_ratio"] if wide else ["truth"]
    if wide:
        data = pd.read_csv(folder/"form_factors.csv")
        observed = data[data["sample"] == "Full"].set_index("t_abs").ratio.loc[PROFILE_GRID]
        # Match the Step 46 diagnostic on the generating ratio only. Never
        # select individual simulations according to their noisy fitted value.
        near = (tests.true_ratio - tests.t_abs.map(observed)).abs() <= .05
        pools = {"All": np.ones(len(tests), dtype=bool), "Near": near}
    else:
        pools = {"Global": tests.truth.isin(REFERENCES[:3])}

    def rates(frame, by):
        groups = frame.groupby(by)
        return groups.mean().join(groups.sem().add_suffix("_se")).reset_index()

    tables = []
    for level, (single, joint) in PROFILE_CUTS.items():
        hits = tests[cols] <= [single]*3 + [joint]
        per_input = rates(hits, [tests[k] for k in keys + ["t_abs"]])
        if wide:
            per_input = per_input.assign(truth="Input", inputs=1)
        tables.append(per_input.assign(level=level))
        for label, mask in pools.items():
            # 144 scenarios sharing 200 draws still have only 200 noise IDs.
            paired = hits[mask].groupby([tests.t_abs, tests.replica]).mean().reset_index()
            summary = rates(paired.drop(columns="replica"), "t_abs")
            if wide:
                summary["inputs"] = summary.t_abs.map(tests[mask & (tests.replica == 0)].t_abs.value_counts())
            tables.append(summary.assign(truth=label, level=level))
    scores = pd.concat(tables, ignore_index=True)
    stem = "wide_profile" if wide else "profile"
    scores.to_csv(folder/f"{stem}_coverage.csv", index=False, float_format="%.12g")
    if wide:
        return plot_wide_profiles(scores, observed)

    fig, axes = panels(2, 2, "IP2/CF2    /    coverage of nominal 68.27% profiles",
                       "200 paired experiments per input. The dotted line marks the nominal coverage.")
    fig.subplots_adjust(top=.775, wspace=.16, hspace=.32)
    colors = [BLUE, TEAL, "#914887", ORANGE]
    for k, (ax, key) in enumerate(zip(axes.flat, cols)):
        ax.set(title=[r"$G_E$", r"$G_M$", r"$\mu_p G_E/G_M$", r"Joint $(G_E,G_M)$"][k],
               ylim=(0, 100), xticks=PROFILE_GRID)
        ax.axhline(68.27, color="#333333", lw=1.4, ls=":")
        for name, color, marker in zip(REFERENCES, colors, "os^D"):
            d = scores[(scores.level == .6827) & (scores.truth == name)]
            ax.plot(d.t_abs, 100*d[key], marker=marker, ms=5, color=color, label=name)
        if k >= 2:
            ax.set_xlabel(LABEL["t_abs"])
        if k % 2 == 0:
            ax.set_ylabel("Coverage (%)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.868), ncol=4)
    save(fig, "profile_coverage.png", "combined")


def plot_wide_profiles(scores, observed):
    """One point per input, including every replica in its coverage estimate."""
    fig, axes = panels(2, 3, "Ratio coverage across the synthetic inputs",
                       "Each point covers 200 draws. The orange band spans ±0.05 around the measured fit. Dotted line at 68.27%.")
    fig.set_size_inches(13, 8)
    fig.subplots_adjust(top=.765, wspace=.20, hspace=.35)
    cells = scores[(scores.truth == "Input") & (scores.level == .6827)]
    for ax, (x, group) in zip(axes.flat, cells.groupby("t_abs")):
        center = observed.loc[x]
        near = (group.true_ratio-center).abs() <= .05
        ax.axvspan(center-.05, center+.05, color=ORANGE, alpha=.10)
        ax.axvline(center, color=ORANGE, lw=1)
        ax.axhline(68.27, color="#333333", ls=":", lw=1.4)
        for shape, color, marker in zip(SHAPE_LABELS, [BLUE, TEAL, "#964579"], "o^s"):
            d = group[group.truth_M == shape]
            ax.scatter(d.true_ratio, 100*d.ratio, color=color, marker=marker, s=18, alpha=.65, label=shape)
        ax.set(xlim=(.60, 1.55), ylim=(0, 100),
               title=rf"$|t|={x:.3f}$ GeV²    •    {near.sum()} nearby inputs")
    for ax in axes[1]:
        ax.set_xlabel(r"True $\mu_p G_E/G_M$")
    for ax in axes[:, 0]:
        ax.set_ylabel("68.27% profile coverage (%)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), title="Magnetic shape", loc="upper center",
               bbox_to_anchor=(.5,.865), ncol=3, frameon=False)
    save(fig, "wide_profile_coverage.png", "combined")


def pointwise_study(full=None):
    """Train additive offsets once on Step 36. Score only on independent noise."""
    folder = OUTPUT / "combined"
    u = FF_GRID
    train = pd.read_csv(folder/"envelope_replicas.csv")
    saved = pd.read_csv(folder/"pointwise_draws.csv.gz", float_precision="round_trip", low_memory=False)
    if full is None:
        data = pd.read_csv(folder/"form_factors.csv")
        central = data[data["sample"] == "Full"].set_index("t_abs").loc[u, list(OBSERVABLES)].to_numpy().T
        scores = pointwise_scores(train, saved, u, FF_MODEL, central, wide=True)
        scores.to_csv(folder/"pointwise.csv", index=False, float_format="%.12g")
        return plot_pointwise(scores)

    sample = revised_scales(full)
    fits, tables = {}, []
    # Fit IP2 before its nested IP3 extension. Compare only complete paired panels.
    for model in MAGNETIC + ELECTRIC[::-1]:
        seed = fits.get(IP3_PAIRS.get(model))
        values, errors, rho, info, _ = measured_curves(sample, model, u, seed)
        if seed and info["chi2"] > seed["chi2"] + 1e-7:
            raise FitFailure("Missed nested minimum")
        fits[model] = info
        scores = pointwise_scores(train, saved, u, model, values, local=errors, rho=rho)
        tables.append(scores.assign(model=model, chi2=info["chi2"], ndof=info["ndof"]))
    scores = pd.concat(tables, ignore_index=True)
    scores.to_csv(folder/"form_comparison.csv", index=False, float_format="%.12g")
    plot_form_comparison(scores)


def pointwise_scores(train, saved, u, model, central, *, wide=False, local=None, rho=None):
    train = train[train.model == model]
    saved = saved[saved.model == model]
    if len(train) != 81*200 or not train.valid.all() or train.boundary.any():
        raise FitFailure("Review calibration fits")
    errors, _ = pointwise_errors(train, u, ENVELOPE_KEYS, model)
    lo, hi = np.quantile(errors, [.16, .84], axis=(0, 1))
    rows = []
    panels = {"Original": 81}
    if wide:
        panels["Wide"] = 144
    panels.update(dict.fromkeys(REFERENCES, 1))
    for label, count in panels.items():
        elastic = label in REFERENCES
        panel = saved[saved.truth == label] if elastic else saved[saved.panel == label]
        err, target = pointwise_errors(panel, u, ["truth"] if elastic else ENVELOPE_KEYS, model)
        if len(err) != count:
            raise ValueError(f"Unexpected number of inputs for {label}")
        # Each truth has its own bias. Pool within-truth variances separately.
        bias = err.mean(axis=1)
        hits = (err >= lo) & (err <= hi)
        by_truth = hits.mean(axis=1)
        metrics = dict(bias=bias.mean(axis=0), rms_bias=np.sqrt((bias**2).mean(axis=0)),
                       spread=np.sqrt(err.var(axis=1).mean(axis=0)), rmse=np.sqrt((err**2).mean(axis=(0, 1))),
                       relative_rmse=np.sqrt(((err/target)**2).mean(axis=(0, 1))),
                       coverage=by_truth.mean(axis=0), min_coverage=by_truth.min(axis=0),
                       max_coverage=by_truth.max(axis=0),
                       mc_se=hits.mean(axis=0).std(axis=0, ddof=1)/np.sqrt(200))
        for k, observable in enumerate(OBSERVABLES):
            extra = {} if local is None else dict(local_error=local[k], rho_EM=rho)
            rows.append(pd.DataFrame(dict(panel=label, observable=observable, t_abs=u, **extra,
                estimate=central[k], lower=central[k]-hi[k], upper=central[k]-lo[k],
                **{key: value[k] for key, value in metrics.items()})))
    return pd.concat(rows, ignore_index=True)


def plot_form_comparison(scores):
    fig, axes = panels(3, 3, "Seven simultaneous form-factor fits",
                       "Top and middle show paired recovery errors. Bottom shows the full experimental fit divided by Kelly.")
    fig.set_size_inches(14, 10)
    fig.subplots_adjust(top=.79, bottom=.08, hspace=.30, wspace=.25, left=.08)
    for ax in axes[:2].flat:
        ax.set_ylim(0, 19)
    for ax in axes[2]:
        ax.set_ylim(.70, 1.72)
    colors = [BLUE, ORANGE, TEAL, "#914887", "#847337", "#858585", "#ba4067"]
    styles = ["-", "--", "-.", ":", "--", "-.", ":"]
    models = [FF_MODEL] + [m for m in ELECTRIC + MAGNETIC if m != FF_MODEL]
    u = scores.t_abs.unique()
    kelly = ff_values(*normalized_forms(u)["Kelly"])
    for col, key in enumerate(OBSERVABLES):
        axes[0, col].set_title([r"$G_E$", r"$G_M$", r"$\mu_p G_E/G_M$"][col])
        axes[2, col].axhline(1, color="#555555", lw=1)
        axes[2, col].set_xlabel(LABEL["t_abs"])
        for model, color, ls in zip(models, colors, styles):
            d = scores[(scores.observable == key) & (scores.model == model)]
            a = d[d.panel == "Original"]
            refs = d[d.panel.isin(REFERENCES[:3])]
            rms = np.sqrt((refs.relative_rmse**2).groupby(refs.t_abs).mean())
            for ax, y in zip(axes[:, col], [100*a.relative_rmse, 100*rms, a.estimate/kelly[col]]):
                ax.plot(a.t_abs, y, color=color, ls=ls, label=model, lw=2 if model == FF_MODEL else 1.5)
    for ax, label in zip(axes[:, 0], ["Synthetic RMSE (%)", "Global fits RMSE (%)", "Data fit / Kelly"]):
        ax.set_ylabel(label)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.864), ncol=7, fontsize=10)
    save(fig, "form_comparison.png", "combined")


def plot_pointwise(scores):
    fig, axes = panels(3, 3, "Pointwise recovery of proton form factors",
                       "IP2/CF2    •    Independent validation noise    •    Shading spans the original grid’s individual coverage rates")
    fig.set_size_inches(14, 10)
    fig.subplots_adjust(top=.79, bottom=.08, hspace=.29, wspace=.27, left=.08)
    for col, (key, title) in enumerate(zip(OBSERVABLES, [r"$G_E$", r"$G_M$", r"$\mu_p G_E/G_M$"])):
        ax, rmse, cov = axes[:, col]
        sets = scores[scores.observable == key].set_index("panel")
        a = sets.loc["Original"]
        ax.set_title(title)
        for metric, color in [("spread", BLUE), ("rms_bias", ORANGE), ("rmse", TEAL)]:
            ax.plot(a.t_abs, a[metric], color=color, label=metric)
        cov.fill_between(a.t_abs, 100*a.min_coverage, 100*a.max_coverage, color=BLUE, alpha=.10)
        cov.axhline(68, color="#333333", ls=":", lw=1.2)
        for name, color, ls in zip(["Original","Wide","Kelly","AMT","Ye","Bernauer"],
                                   [BLUE,TEAL,ORANGE,"#914887","#847337","#858585"], ["-","--","-","-.",":","--"]):
            v = sets.loc[name]
            rmse.plot(v.t_abs, 100*v.relative_rmse, color=color, ls=ls, label=name)
            cov.plot(v.t_abs, 100*v.coverage, color=color, ls=ls)
        cov.set(ylim=(0, 102), xlabel=LABEL["t_abs"])
    for ax, label in zip(axes[:, 0], ["Absolute error scale", "Relative RMSE (%)", "Coverage (%)"]):
        ax.set_ylabel(label)
    axes[0, 0].legend(["Spread", "RMS bias", "RMSE"], frameon=False, fontsize=9)
    fig.legend(*axes[1, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.864), ncol=6)
    save(fig, "pointwise.png", "combined")


def covariance_fields(names, cov):
    return {f"cov_{a}_{b}": cov[i, j] for i, a in enumerate(names)
            for j, b in enumerate(names) if i <= j}


def form_factors(full):
    """One simultaneous IP2/CF2 fit per selection. Propagate its full profiled covariance."""
    folder = OUTPUT / "combined"
    # Freeze the exploratory ranking from Step 44. Do not rank again on each reduced sample.
    top = pd.read_csv(folder/"jo_influence.csv").iloc[:3]
    mixed = (full.dataset == "jo2015") & (full.bh_case_5pct == "mixed")
    leading = mixed & pd.MultiIndex.from_frame(full[SETTING]).isin(pd.MultiIndex.from_frame(top[SETTING]))
    if (mixed.sum(), leading.sum()) != (122, 18):
        raise ValueError("Recheck Step 44 Jo settings")
    samples = {"Full": full, "A+B": full[case_mask(full, "A+B")],
               "Omit 122": full[~mixed], "Omit 18": full[~leading]}
    u = np.arange(round(1000*full.t_abs.min()), round(1000*full.t_abs.max())+1)/1000
    start = SHAPE_MODELS[FF_MODEL][2]
    values, errors, fits = {}, {}, []
    for name, sample in samples.items():
        v, err, rho, info, cov = measured_curves(revised_scales(sample), FF_MODEL, u)
        fits.append(dict(sample=name, **info, **covariance_fields(start, cov)))
        values[name] = np.vstack([v, rho])
        errors[name] = err
    for name, (ge, gm) in elastic_forms(u).items():
        if name != "Bernauer":
            values[name] = ff_values(ge, gm)
    table = []
    for name, v in values.items():
        row = dict(sample=name, t_abs=u, GE=v[0], GM=v[1], GM_norm=v[1]/MU_P, ratio=v[2])
        if name in errors:
            e = errors[name]
            row.update(GE_err=e[0], GM_err=e[1], GM_norm_err=e[1]/MU_P, ratio_err=e[2], rho_EM=v[3])
        table.append(pd.DataFrame(row))
    for stem, frame in [("form_factors", pd.concat(table)), ("form_factor_fits", pd.DataFrame(fits))]:
        frame.to_csv(folder/f"{stem}.csv", index=False, float_format="%.15g")
    plot_form_factors(u, values, errors["Full"], full.t_abs)


def plot_form_factors(u, values, error, measured):
    fig, axes = panels(3, 2, "Proton form factors    /    simultaneous IP2 and CF2 fits",
                       "Shading shows the full fit’s local covariance uncertainty. Bottom ticks mark sampled |t| values.")
    fig.set_size_inches(13, 11)
    fig.subplots_adjust(top=.795, bottom=.07, wspace=.24, hspace=.30)
    styles = [(BLUE, "-"), (ORANGE, "--"), ("#9c4895", ":"), (TEAL, "-."),
              ("#30343a", "-"), ("#907236", "--"), ("#707780", ":")]
    for k, title in enumerate([r"$G_E$", r"$G_M / \mu_p$", r"$\mu_p G_E / G_M$"]):
        for col, ax in enumerate(axes[k]):
            norm = values["Kelly"][k] if col else (MU_P if k == 1 else 1.)
            y = values["Full"][k]
            ax.fill_between(u, (y-error[k])/norm, (y+error[k])/norm, color=BLUE, alpha=.12)
            for (name, v), (color, style) in zip(values.items(), styles):
                ax.plot(u, v[k]/norm, style, label=name, color=color, lw=2.4 if name=="Full" else 1.6)
            ax.set(xlim=(u.min(), u.max()), title=title+(" relative to Kelly" if col else ""))
            if k == 2:
                ax.plot(measured, np.zeros(len(measured)), "|", transform=ax.get_xaxis_transform(),
                        color="#657786", alpha=.3, ms=9)
                ax.set_xlabel(LABEL["t_abs"])
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.52,.862), ncol=7)
    save(fig, "form_factors.png", "combined")


def primary_fits(sample, truth=None):
    """Both dedicated estimators, with the nested IP2 initialization for IP3."""
    fits = dict(shortlist_fits(sample, truth, primary_only=True))
    if any(fits[m]["boundary"] for m in PRIMARY.values()):
        raise FitFailure("Review a primary fit at a parameter limit")
    return fits


def radius_pair(sample):
    fits = primary_fits(sample)
    return {f"r{ch}": fits[m][f"r{ch}_fm"] for ch, m in PRIMARY.items()}


def read_cff_log(archive, name, points, tol=None, batch=None):
    """Require one LO task, its printed kinematics and four complex CFFs per point."""
    tag = f"{name}_{tol}" if tol else name
    if batch is not None:
        tag += f"_{batch:03d}"
    xml = ElementTree.fromstring(archive.read(tag+".xml"))
    raw = archive.read(tag+".log").decode()
    tasks = xml.findall("task")
    # Count warnings once per point before parsing the compact result sections.
    _, *blocks = raw.split("(DVCSCFFStandard::configure) qcd_order_type configured with value = LO")
    if (len(blocks) != len(points) or len(tasks) != 2*len(points) or
            "[ERROR]" in raw or "Closed properly" not in raw):
        raise ValueError(f"Invalid or incomplete {name} run")
    rows = []
    for i, (r, block) in enumerate(zip(points.itertuples(), blocks)):
        task, echo = tasks[2*i:2*i+2]
        params = {v.get("name"): v.get("value") for v in task.findall("computation_configuration/module/param")}
        expected = {"qcd_order_type": "LO"}
        if tol:
            expected.update(absoluteTolerance=tol, relativeTolerance=tol)
        if params != expected:
            raise ValueError(f"Unexpected CFF settings for {tag}")
        gpd = task.find('.//module[@type="GPDModule"]')
        if (gpd.get("name") != "GPD"+name or "GPDModule = GPD"+name not in block
                or task.find('.//module[@type="DVCSConvolCoeffFunctionModule"]').get("name") != "DVCSCFFStandard"
                or echo.get("method") != "printResults" or block.count("DVCSConvolCoeffFunctionResult ") != 1):
            raise ValueError(f"Check model or result count at {r.point_id}")
        if name == "VGG99":
            settings = {v.get("name"): v.get("value") for v in gpd}
            if settings != {"setName": "MSTW2008nlo68cl", "member": "0"}:
                raise ValueError("Unexpected VGG99 PDF settings")
        expected = [r.xi, -r.t_abs, r.Q2, r.Q2, r.Q2]
        warnings = block.count("Cannot reach tolerances")
        block = block.split("DVCSConvolCoeffFunctionResult ", 1)[1]
        sent = {v.get("name"): float(v.get("value")) for v in task.find("kinematics")}
        printed = re.findall(r"(xi|t|Q2|muF2|muR2): (\S+) \[", block)
        reported = {k.lower(): float(v) for k, v in printed}
        keys = ["xi", "t", "Q2", "MuF2", "MuR2"]
        for values in ([sent[k] for k in keys], [reported[k.lower()] for k in keys]):
            np.testing.assert_allclose(values, expected, rtol=1e-11, atol=0)
        components = re.findall(r"^CFF (\w+): Re: (\S+) Im: (\S+)", block, re.M)
        if len(components) != 4 or {c[0] for c in components} != set(CFF_TERMS):
            raise ValueError(f"Missing or duplicate {name} CFF at {r.point_id}")
        values = {part+term: float(value) for term, real, imag in components
                  for part, value in (("Re", real), ("Im", imag))}
        if not np.isfinite(list(values.values())).all():
            raise ValueError(f"Nonfinite {name} CFF at {r.point_id}")
        rows.append((values, warnings))
    return rows


DRIVER_NAMES = {"lee2026": "pass1", "defurne2015": "halla_defurne2015",
                "defurne2017": "halla_defurne2017", "georges2022": "halla_georges2022"}


def aligned_gk16(data):
    """Match the PARTONS export to the original rows before applying any selection."""
    obs = saved_measurements()
    keys = ["xB", "Q2", "t_abs", "ebeam", "phi_trento_deg", "km15_ep"]
    np.testing.assert_array_equal(obs.dataset.replace(DRIVER_NAMES), data.dataset)
    np.testing.assert_allclose(obs[keys], data[keys], rtol=1e-10, atol=1e-10)
    np.testing.assert_array_equal(obs.source_row, data.original_row)
    np.testing.assert_array_equal(obs.bh_case_5pct, data.bh_case_5pct)
    np.testing.assert_array_equal(obs.norm_error.abs() <= obs.sys_error, data.scale_ok)
    np.testing.assert_allclose(obs.bh_kelly, data.km15_bh, rtol=1e-9, atol=0)
    return obs.assign(KM15=data.km15_ep, GK16=data.default_ep, GK16_passed=data.default_passed)


def gk16_production(path):
    """Check both GK16 runs before publishing any tables. Keep KM15 selection frozen."""
    folder = OUTPUT/"combined"
    cache = folder/"fixed_points.csv"
    data = pd.read_csv(cache, float_precision="round_trip")
    with ZipFile(path) as archive:
        if archive.read("input.sha256").decode().strip() != hashlib.sha256(cache.read_bytes()).hexdigest():
            raise ValueError("Farm and local fixed_points.csv differ")
        points = pd.read_csv(archive.open("points.csv"), float_precision="round_trip")
        keys = ["point_id", *SETTING]
        expected = data.drop_duplicates(SETTING)[keys].reset_index(drop=True)
        pd.testing.assert_frame_equal(points[keys], expected, check_exact=True)
        np.testing.assert_allclose(points.xi, points.xB/(2-points.xB), rtol=1e-13, atol=0)
        np.testing.assert_array_equal(points.batch, points.index // 128)
        batches = list(points.groupby("batch"))
        tags = {f"GK16{suffix}_{i:03d}.{ext}" for i, _ in batches
                for suffix in ("", "_1e-7") for ext in ("xml", "log")}
        names = archive.namelist()
        tags.update({"points.csv", "input.sha256"})
        if (len(data), len(points)) != (6477, 1004) or len(names) != len(tags) or set(names) != tags:
            raise ValueError("Unexpected or incomplete GK16 bundle")

        # The same CFFs apply across experiments, energies and angles at one triple.
        triples = pd.MultiIndex.from_frame(points[SETTING])
        data["cff_id"] = triples.get_indexer(pd.MultiIndex.from_frame(data[SETTING]))
        data["t"] = -data.t_abs
        data["phi_bmk_rad"] = np.deg2rad(180-data.phi_trento_deg)
        tables = []
        for label, tol in (("default", None), ("tight", "1e-7")):
            records = []
            for batch, group in batches:
                records.extend(read_cff_log(archive, "GK16", group, tol, batch))
            values, warnings = zip(*records)
            table = pd.concat([points, pd.DataFrame(values)], axis=1)
            tables.append(table.assign(cff_id=points.index, run=label, warnings=warnings))
            pred = predict_measured(data, cffs=values)
            np.testing.assert_allclose(pred.ep, data.km15_bh+pred.dvcs+pred.interference, rtol=1e-9, atol=0)
            pred["net"] = (pred.dvcs+pred.interference)/pred.ep
            pred["passed"] = pred.net.abs() <= .05
            data = data.join(pred.add_prefix(label+"_"))
            print(label, "warning counts per triple", pd.Series(warnings).value_counts().to_dict())

    # Separate numerical flips from model disagreements on the identical rows.
    data["shift_pp"] = 100*(data.tight_net-data.default_net)
    data["ep_change_pct"] = 100*(data.tight_ep-data.default_ep)/data.default_ep
    data["margin_pp"] = 100*(data.default_net.abs()-.05).abs()
    data["flipped"] = data.default_passed != data.tight_passed
    data["km15_net"] = 1-data.km15_bh/data.km15_ep
    data["model_pp"] = 100*(data.default_net-data.km15_net)
    data["km15_passed"] = data.bh_case_5pct != "outside"
    np.testing.assert_array_equal(data.km15_passed, data.km15_net.abs() <= .05)
    data["disagree"] = data.default_passed != data.km15_passed
    print(data.groupby("dataset")[["km15_passed", "default_passed", "tight_passed", "flipped", "disagree"]].sum())
    print("Largest absolute changes", data[["shift_pp", "ep_change_pct"]].abs().max().to_dict())
    fields = [part+t for t in CFF_TERMS for part in ("Re", "Im")]
    print("Maximum absolute CFF shifts", (tables[1][fields]-tables[0][fields]).abs().max().to_dict())
    print(pd.crosstab(data.bh_case_5pct, data.default_passed))
    # Give A and B identical weights within each overlapping experiment and |t|.
    ab = data[data.bh_case_5pct.isin(["A", "B"])]
    groups = ab.groupby(["dataset", "t_abs", "bh_case_5pct"]).default_passed
    counts = groups.size().unstack().dropna()
    rates = groups.mean().unstack().loc[counts.index, ["A", "B"]]
    print("Matched GK16 pass rates (A, B)", np.average(rates, axis=0, weights=counts.min(axis=1)))
    pd.concat(tables).to_csv(folder/"gk16_cffs.csv", index=False)
    if all((OUTPUT/k/"data.csv").exists() for k in NORM):
        obs = aligned_gk16(data)
        data["km15_dvcs"], data["km15_int"] = obs.km15_dvcs, obs.km15_int
        data["strict_5pct"] = obs.strict_5pct
        scores = score_predictions(obs, ["KM15", "GK16"])
        scores.to_csv(folder/"gk16_scores.csv", index=False)
        # Keep one fitted scale per model when inspecting disputed Lee measurements.
        lee = obs[(obs.dataset == "lee2026") & data.scale_ok]
        scales = scores.query("dataset == 'lee2026' and region == 'All'").set_index("model").scale
        pred = lee[["KM15", "GK16"]]*scales
        pulls = pred.sub(lee.cross_section, axis=0).div(error_model(lee, 0.)[0], axis=0)
        print("Lee mean squared pulls by KM15/GK16 pass status")
        print((pulls**2).groupby([data.km15_passed, data.default_passed]).mean())
        plot_cancellation(data[data.bh_case_5pct == "B"])
        # Vary just the scale prior. Recomputing the diagonal would change two things.
        sigma, _ = error_model(lee, 0.)
        for width in (0., .01, .05, .31):
            group = [("Lee", np.arange(len(lee)), width, 1)]
            for name in ("KM15", "GK16"):
                z, pull, penalty = profile_scales(lee.cross_section.to_numpy(), lee[name].to_numpy(), sigma, group)
                print(f"Lee {name} prior={width:.0%} scale={1+width*pull['Lee']:.5f} χ²/N={(z@z+penalty)/len(z):.5f}")
        fits, curves = contamination_study(selected(obs), ["KM15", "GK16"], paired=True)
        plot_gk16_bias(fits[fits.injected == "all"], curves[curves.injected == "all"])
        plot_sources(fits[fits.case == "Full"], curves[curves.case == "Full"])
        normalization_check(selected(obs), fits)
    else:
        print("Missing experiment tables. Skipping scores, contamination fits and plots.")
    data.to_csv(folder/"gk16_points.csv", index=False)


def plot_cancellation(b):
    """Both panels show the same KM15 Case B points, colored by GK16 acceptance."""
    fig, axes = panels(1, 2, "Does the Case B cancellation survive a change of model?",
                       "The shaded band marks the 5% net cut. Each panel shows the same KM15 Case B measurements.")
    fig.subplots_adjust(wspace=.16, bottom=.19)
    x = np.array([0, 40])
    for ax, name, D, I, ep in [(axes[0], "KM15", b.km15_dvcs, b.km15_int, b.km15_ep),
                               (axes[1], "GK16", b.default_dvcs, b.default_interference, b.default_ep)]:
        ax.fill_between(x, -x-5, -x+5, color="#d9ebed")
        ax.plot(x, -x, "--", color="#477078", lw=1)
        ax.axhline(0, color="#687581", lw=1)
        for keep, label, color in [(False, "Fails GK16", "#c95626"), (True, "Passes GK16", "#17578a")]:
            use = b.default_passed == keep
            ax.scatter(100*D[use]/ep[use], 100*I[use]/ep[use], s=14, alpha=.65,
                       color=color, linewidths=0, label=f"{label} ({use.sum()})")
        ax.set(title=name, xlim=(0, 40), ylim=(-36, 11), xlabel="DVCS / total (%)", aspect="equal")
    axes[0].set_ylabel("Signed interference / total (%)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5,.035))
    save(fig, "gk16_cancellation.png", "combined")


def cff_pilot(path, stability=None):
    """Conditional comparison in a common electron, Kelly and BM10tw2 convention."""
    folder = OUTPUT/"combined"
    with ZipFile(path) as archive:
        with archive.open("points.csv") as stream:
            points = pd.read_csv(stream)
        if len(points) != 12 or not points.point_id.is_unique:
            raise ValueError("Expected twelve Lee points")
        ref = pd.read_csv(folder/"fixed_points.csv").set_index("point_id").loc[points.point_id]
        if not ref.dataset.eq("pass1").all():
            raise ValueError("Unexpected dataset in Lee pilot")
        keys = ["source_row", "xB", "Q2", "t_abs", "phi_deg", "km15_bh"]
        np.testing.assert_allclose(points[keys], ref[keys], rtol=1e-11, atol=0)
        external = {m: read_cff_log(archive, m, points) for m in ("GK16", "VGG99")}
    lee = load_lee().loc[ref.original_row]
    np.testing.assert_allclose(lee[SETTING+["phi_trento_deg","ebeam"]], ref[SETTING+["phi_deg","ebeam"]])
    local = {"KM15": km15, "KM10b": th_KM10b, "GK12": GoloskokovKrollCFF()}
    rows = []
    for i, r in enumerate(lee.itertuples()):
        phi = np.array([r.phi_bmk_rad])
        pt = theory_point(r, phi)
        np.testing.assert_allclose(pt.xi, points.xi.iloc[i], rtol=1e-12, atol=0)
        bh = points.km15_bh.iloc[i]
        inputs = {m: (cff_values(src, pt), None) for m, src in local.items()}
        inputs.update({m: results[i] for m, results in external.items()})
        for name, (values, warnings) in inputs.items():
            calc = predict_setting(r, phi, model=values).iloc[0]
            if name in local:
                key = "km15_ep" if name == "KM15" else name
                np.testing.assert_allclose(calc.ep, ref[key].iloc[i], rtol=1e-9, atol=0)
            # Suppress only complex E, leaving axial Et and the elastic current intact.
            no_e = predict_setting(r, phi, model=dict(values, ReE=0., ImE=0.)).iloc[0]
            net = 1-bh/calc.ep
            rows.append(dict(**points.iloc[i].to_dict(), model=name, warnings=warnings,
                             **values, **calc.to_dict(), net=net, passed=abs(net)<=.05,
                             data=r.cross_section, data_over_ep=r.cross_section/calc.ep,
                             noE_dvcs=no_e.dvcs, noE_int=no_e.interference, noE_ep=no_e.ep,
                             noE_net=1-bh/no_e.ep))
    result = pd.DataFrame(rows)
    result.to_csv(folder/"cff_pilot.csv", index=False)
    print("Provisional signed non-BH fraction (%)")
    print((100*result.pivot(index="source_row", columns="model", values="net")).round(2))
    plot_cff_pilot(result)
    if stability:
        compare_tolerances(stability, points, lee, result)
    return result


def compare_tolerances(path, points, lee, baseline):
    """Compare requested settings to the pilot and each other, preserving signed shifts."""
    fields = [p+t for t in CFF_TERMS for p in ("Re", "Im")] + ["dvcs", "interference", "ep"]
    rows = []
    with ZipFile(path) as archive:
        with archive.open("points.csv") as stream:
            pd.testing.assert_frame_equal(pd.read_csv(stream), points, check_exact=True)
        for model in ("GK16", "VGG99"):
            ref = baseline[baseline.model == model].set_index("point_id")
            runs = {"default": ref}
            for tol in ("1e-4", "1e-7"):
                try:
                    blocks = read_cff_log(archive, model, points, tol)
                except (ValueError, KeyError, AssertionError) as error:
                    if model == "GK16":
                        raise
                    print(f"VGG99 {tol} unavailable: {error}")
                    continue
                trials = []
                for r, (values, warnings) in zip(lee.itertuples(), blocks):
                    pred = predict_setting(r, np.array([r.phi_bmk_rad]), model=values).iloc[0]
                    trials.append(dict(**values, **pred.to_dict(), warnings=warnings))
                test = pd.DataFrame(trials, index=points.point_id)
                test["net"] = 1-ref.km15_bh/test.ep
                test["passed"] = test.net.abs() <= .05
                for label, base in runs.items():
                    diff = (test[fields]-base[fields]).add_prefix("delta_")
                    # The Kelly BH cancels. Normalize to total EP, since interference can cross zero.
                    np.testing.assert_allclose(diff.delta_ep, diff.delta_dvcs+diff.delta_interference, atol=1e-14)
                    diff = diff.assign(model=model, source_row=ref.source_row, base=label, trial=tol,
                        ep_change_pct=100*diff.delta_ep/base.ep, margin_pp=100*(base.net.abs()-.05).abs(),
                        warnings=test.warnings, base_warnings=base.warnings, net=test.net, base_net=base.net,
                        shift_pp=100*(test.net-base.net), flipped=test.passed != base.passed)
                    rows.append(diff)
                    print(f"{model} {label} to {tol}: max |ΔEP| {diff.ep_change_pct.abs().max():.3g}%, "
                          f"max |Δnet| {diff.shift_pp.abs().max():.3g} pp, "
                          f"nearest cut {diff.margin_pp.min():.3f} pp, flips {diff.flipped.sum()}")
                    if not diff.filter(like="delta_").to_numpy().any():
                        print("Identical values: check runtime tolerance support before inferring convergence.")
                runs[tol] = test
    pd.concat(rows).to_csv(OUTPUT/"combined"/"cff_stability.csv")


def plot_cff_pilot(result):
    """Show the two rows responsible for changes to the KM15 classification."""
    fig, axes = panels(1, 2, "Lee   /   Two changes in BH classification",
                       "Common Kelly form factors   •   Shading marks the ±5% cut on the net contribution. PARTONS integration warnings remain.")
    fig.set_size_inches(13, 5.4)
    fig.subplots_adjust(top=.75, bottom=.19, wspace=.17)
    for ax, row in zip(axes, [677, 675]):
        g = result[result.source_row == row]
        ax.axhspan(-5, 5, color="#e7f3ed")
        ax.axhline(0, color="gray", lw=.8)
        x = np.arange(len(g))
        ax.bar(x-.17, 100*g.dvcs/g.ep, .34, color=BLUE, label="DVCS")
        ax.bar(x+.17, 100*g.interference/g.ep, .34, color=ORANGE, label="Interference")
        ax.scatter(x, 100*g.net, marker="D", color="#151515", zorder=3, label="Net")
        ax.set(xticks=x, xticklabels=g.model, ylim=(-19,24),
               title=f"Row {row}     |t| = {g.t_abs.iloc[0]:.3f} GeV²")
    axes[0].set_ylabel("Fraction of total cross section (%)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False)
    save(fig, "cff_pilot.png", "combined")


def partons_bh_check():
    """Compare the angular scan with native elastic curves, without using measured yields."""
    folder = OUTPUT/"combined"
    scan = pd.read_csv(folder/"phi_mapping_pointwise.csv")
    points = pd.read_csv(folder/"fixed_points.csv").set_index("point_id", verify_integrity=True)
    modes = ["identity", "negative", "180-minus", "180-plus"]
    frames = [scan[scan.phi_mapping_mode == mode].set_index("point_id", verify_integrity=True).sort_index()
              for mode in modes]
    ref = points.loc[frames[0].index]
    coords = ["source_row", "xB", "Q2", "t_abs", "phi_deg", "km15_bh"]
    phi = ref.phi_deg.to_numpy()
    for g, angle in zip(frames, [phi, -phi, 180-phi, 180+phi]):
        pd.testing.assert_index_equal(g.index, ref.index)
        np.testing.assert_allclose(g[coords], ref[coords], rtol=1e-10)
        np.testing.assert_allclose((g.phi_partons_deg-angle+180)%360, 180, atol=1e-8, rtol=0)

    # The shifted scan is a second theory calculation at the same xB, Q² and t.
    # Recompute its weights rather than comparing it with the unshifted Kelly BH.
    x, q, u, energy = ref[["xB", "Q2", "t_abs", "ebeam"]].to_numpy().T
    we, wm = bh_weights(x, q, -u, energy, np.deg2rad([180-phi, phi]))
    ge, gm = kelly_proton(-u)
    kelly = we*ge**2 + wm*gm**2
    np.testing.assert_allclose(kelly[0], ref.km15_bh, rtol=1e-10, atol=0)
    models = {"Kelly": kelly, **{k: v[0] for k, v in native_targets(u, we, wm)}}
    gd = (1+u/.71)**-2
    models["Dipole"] = bh_target(we, wm, gd, gd)
    out = ref[coords].copy()
    for name, bh in models.items():
        out[name] = bh[0]
    # Solve for squared ratios to Kelly. Small changes in electric share amplify noise.
    share = we*ge**2/kelly
    out["leverage"] = abs(share[0]-share[1])
    if out.leverage.min() < 1e-6:
        raise ValueError("Insufficient angular separation for the two-component check")
    for process in ("gv08", "vgg99"):
        values = np.array([g["partons_bh_"+process] for g in frames])
        np.testing.assert_allclose(values[::2], values[1::2], rtol=1e-9, atol=0)
        out[process] = values[0]
        ratio = values[::2]/kelly
        gap = (ratio[0]-ratio[1])/(share[0]-share[1])
        out[process+"_E2_over_Kelly"] = ratio[0]+(1-share[0])*gap
        out[process+"_M2_over_Kelly"] = ratio[0]-share[0]*gap
        for name, bh in models.items():
            r = values[::2]/bh
            err = 100*(r-1)
            # Center the extreme ratios to minimize the largest fractional discrepancy.
            best = 100*(r.max()-r.min())/(r.max()+r.min())
            print(f"{process} {name}: RMS {np.sqrt(np.mean(err[0]**2)):.6f}%, "
                  f"max {abs(err[0]).max():.6f}%, two-angle max {abs(err).max():.6f}%, "
                  f"best scaled two-angle max {best:.6f}%")
    out.sort_values("t_abs").to_csv(folder/"partons_bh_check.csv")


def saved_measurements():
    """Restore Step 52 input order, skipping empty Jo bins before any model cut."""
    pool = pd.concat([pd.read_csv(OUTPUT/k/"data.csv") for k in NORM], ignore_index=True)
    measured = eligible_points(pool[pool.status == "measured"])
    return revised_scales(measured).reset_index(drop=True)


def transfer_band(t_abs, width):
    """Step 54 convention. Keep points exactly on a bin edge in the upper bin."""
    return np.floor(t_abs/width + 1e-9) if width else t_abs


def universality():
    """Check the common Step 45 fit without reselecting points or fitting subgroups."""
    folder = OUTPUT/"combined"
    d = selected(saved_measurements()).reset_index(drop=True)
    fit = pd.read_csv(folder/"form_factor_fits.csv").set_index("sample").loc["Full"]
    evaluate, _, params = SHAPE_MODELS[FF_MODEL]
    e, m = evaluate(-d.t_abs.to_numpy(), *fit[list(params)])
    bh = (d.bh_wE*e**2 + d.bh_wM*m**2).to_numpy()
    y = d.cross_section.to_numpy()
    sigma, groups = error_model(d, .05)
    z, pulls, penalty = profile_scales(y, bh, sigma, groups)
    np.testing.assert_allclose([len(d), z@z + penalty], [fit.N, fit.chi2], rtol=1e-9)
    d["pull"] = z
    d["BH"] = bh
    d["scale"] = 1 + d.dataset.map(pulls).fillna(0)*d.norm_fraction
    d["sigma"] = sigma
    np.testing.assert_allclose((y-bh*d.scale)/sigma, z, atol=1e-10)
    d["fold"] = np.minimum(d.phi_trento_deg, 360-d.phi_trento_deg)

    # Compare high minus low within each experiment. For experiments themselves
    # compare pairs directly, since six-way common support is very limited.
    tests = {"xB": d.xB >= .25, "Q2": d.Q2 >= 2.5, "fold": d.fold >= 30,
             "side": d.phi_trento_deg >= 180, "case": d.bh_case_5pct.map({"A": False, "B": True})}
    rows = []
    def compare(test, side, keys, width, pair=False):
        # Missing labels (including mixed rows in A/B) stay out of both arms.
        g = d.groupby(keys + [side.rename("high")]).pull
        counts = g.size().unstack().reindex(columns=[False, True]).dropna()
        if counts.empty:
            return
        means = g.mean().unstack().loc[counts.index]
        def summarize(scope, n):
            # Give both arms identical stratum weights, limited by the smaller arm.
            w = n.min(axis=1)
            v = means.loc[n.index]
            lo, hi = np.average(v.reindex(columns=[False, True]).to_numpy(), axis=0, weights=w)
            rows.append(dict(test=test, scope=scope, width=width, strata=len(w),
                weight=w.sum(), n_low=n[False].sum(), n_high=n[True].sum(),
                low=lo, high=hi, delta=hi-lo, positive=(v[True]>v[False]).sum()))
        summarize("pair" if pair else "pooled", counts)
        if not pair:
            for name, n in counts.groupby(level="dataset"):
                summarize(name, n)

    for width in (.05, .025, .10, 0):
        d["band"] = transfer_band(d.t_abs, width)
        for test, side in tests.items():
            compare(test, side, ["dataset", "band"], width)
        for a, b in combinations(sorted(NORM), 2):
            compare(b+" - "+a, d.dataset.map({a: False, b: True}), ["band"], width, True)
        if width == .05:
            d["angle"] = np.floor(d.fold/15)
            for test in ("case", "xB"):
                compare(test+"_angle", tests[test], ["dataset", "band", "angle"], width)
    # Exact reported coordinates restrict this check to a narrower sample.
    compare("fold_setting", tests["fold"], ["dataset", "ebeam", *SETTING], 0)
    for cut in (20, 25, 35, 40):
        compare(f"fold_setting_{cut}", d.fold >= cut, ["dataset", "ebeam", *SETTING], 0)
    result = pd.DataFrame(rows)

    cols = ["dataset", "source_row", "setting", "ebeam", *SETTING, "phi_trento_deg", "fold",
            "bh_case_5pct", "cross_section", "BH", "scale", "sigma", "pull"]
    d[cols].to_csv(folder/"universality_points.csv", index=False)
    result.to_csv(folder/"universality.csv", index=False)
    plot_universality(result)


def plot_universality(result):
    fig, axes = panels(1, 2, "Residuals from one common IP2/CF2 fit",
                       "Matched mean pull differences   •   Positive means the first group lies higher relative to the fitted cross section.")
    fig.set_size_inches(13, 5.6)
    fig.subplots_adjust(bottom=.21, wspace=.18, top=.76)
    pooled = result[result.scope == "pooled"].pivot(index="test", columns="width", values="delta")
    for offset, width, marker in zip([-.18,-.06,.06,.18], [.1, .05, .025, 0], ["s", "o", "^", "x"]):
        axes[0].plot(np.arange(5)+offset, pooled.loc[["xB","Q2","fold","side","case"],width], marker, ms=7,
                     label=f"{width:g}" if width else "Exact")
    axes[0].set(xticks=range(5), xticklabels=["High − low\nxB","High − low\nQ²","Far − near\nfolded φ","Second − first\nhalf of φ","B − A"],
                title="Within experiments by |t| bin width (GeV²)", ylabel="Difference in mean pull")
    angle = result[result.test.isin(["fold","fold_setting"])].pivot(
        index="scope", columns=["test","width"], values="delta").drop("pooled")
    axes[1].plot(np.arange(len(angle))-.06, angle["fold", .05].to_numpy(), "o", label="0.05 GeV² bins")
    axes[1].plot(np.arange(len(angle))+.06, angle["fold_setting", 0].to_numpy(), "x", ms=8, label="Exact kinematics")
    axes[1].set(xticks=range(len(angle)), xticklabels=[k[:-4].title()+"\n"+k[-4:] for k in angle.index],
                title="Folded φ   /   ≥ 30° minus < 30°")
    for ax in axes:
        ax.axhline(0, color="#526371", lw=.9)
        ax.set_ylim(-.75, 1.2)
        ax.legend(loc="upper right", ncol=2, fontsize=9)
    save(fig, "universality.png", "combined")


def lee_disagreement():
    """Compare full EP predictions without using measured yields to define groups."""
    folder = OUTPUT / "combined"
    cache = pd.read_csv(folder/"fixed_points.csv")
    pred = cache[cache.dataset == "pass1"].set_index("original_row", verify_integrity=True)
    lee = revised_scales(load_lee())
    coords = ["xB", "Q2", "t_abs", "phi_trento_deg", "ebeam"]
    np.testing.assert_allclose(pred.loc[lee.index, coords], lee[coords], atol=1e-10, rtol=0)
    d = lee.join(pred[["km15_bh", "km15_ep", "GK12", "bh_case_5pct"]]).rename(
        columns={"km15_bh": "BH", "km15_ep": "KM15"})
    d = d.loc[d.norm_error.abs() <= d.sys_error].copy()
    km, gk = (abs(1-d.BH/d[m]) <= .05 for m in ("KM15", "GK12"))
    d["region"] = np.select([km & gk, km, gk], ["I", "II", "III"], default="IV")
    d["sigma"] = error_model(d, 0.)[0]
    d["data_BH"] = d.cross_section/d.BH

    # One normalization per hypothesis across Lee. Repeat using only agreement
    # rows to check whether the disputed measurements determine the preference.
    for suffix, train in [("", d), ("_agree", d[km == gk])]:
        errors = error_model(train, 0.)
        for m in ("KM15", "GK12"):
            _, pulls, _ = profile_scales(train.cross_section.to_numpy(), train[m].to_numpy(), *errors)
            scale = 1 + pulls["lee2026"]*train.norm_fraction.iloc[0]
            d[m+"_scale"+suffix] = scale
            d[m+"_pull"+suffix] = (d.cross_section-scale*d[m])/d.sigma
        # Positive differences favor GK12. The scale penalty belongs to the full fit.
        d["delta"+suffix] = d["KM15_pull"+suffix]**2 - d["GK12_pull"+suffix]**2
    d["delta_raw"] = ((d.cross_section-d.KM15)**2 - (d.cross_section-d.GK12)**2)/d.sigma**2
    d["separation"] = abs(d.KM15_pull-d.GK12_pull)
    d["phi_fold"] = np.minimum(d.phi_trento_deg, 360-d.phi_trento_deg)
    d.drop(columns=["dataset", "setting", "t", "phi_bmk_rad"]).to_csv(folder/"lee_disagreement.csv", index=False)

    # Count each published bin once in the plot. Sum the paired contributions
    # over its disputed angles. Folding phi is for display only.
    fig, axes = panels(2, 2, "Lee   /   Where the BH classifications disagree",
                       "One dot per bin and group. Positive favors GK12, negative favors KM15. Scales fitted to all Lee rows with valid errors.")
    for region, color, label in [("II", "#b64617", "KM15 only"), ("III", "#16658c", "GK12 only")]:
        bins = d[d.region == region].groupby("bin")
        delta = bins.delta.sum()
        for ax, key in zip(axes.flat, ["xB", "Q2", "t_abs", "phi_fold"]):
            ax.scatter(bins[key].mean(), delta, color=color, label=label, alpha=.8)
    limit = max(max(abs(v) for v in ax.get_ylim()) for ax in axes.flat)
    for ax, label in zip(axes.flat, [r"$x_B$", r"$Q^2$ (GeV²)", r"$|t|$ (GeV²)", "Folded Trento angle (degrees)"]):
        ax.axhline(0, color="#526371", lw=.9)
        ax.set(xlabel=label, ylabel=r"$\sum (p_{KM15}^2-p_{GK12}^2)$", ylim=(-limit, limit))
    axes[0, 0].legend(title="Passes 5% cut", fontsize=9)
    save(fig, "lee_disagreement.png", "combined")


def score_predictions(data, names):
    """Profile the experimental scales for complete EP predictions on fixed regions."""
    rows = []
    for dataset, group in data.groupby("dataset"):
        use = group[group.norm_error.abs() <= group.sys_error]
        keep = use.net_nonbh_frac.abs() <= .05
        scales = {}
        for region, g in [("All", use), ("Selected", use[keep]), ("Outside", use[~keep])]:
            errors = error_model(g, 0.)  # No extra allowance for a complete EP prediction.
            y = g.cross_section.to_numpy()
            for name in names:
                ep = g[name].to_numpy()
                if not np.isfinite(ep).all() or min(ep) <= 0:
                    raise ValueError(f"Invalid {name} prediction")
                res, pulls, penalty = profile_scales(y, ep, *errors)
                scale = 1 + pulls.get(dataset, 0.)*g.norm_fraction.iloc[0]
                # A separate scale in each region tests shape. Also carry the
                # single all-row scale into both regions to expose scale tension.
                if region == "All":
                    scales[name] = scale
                shared = (y-scales[name]*ep)/errors[0]
                rows.append(dict(dataset=dataset, region=region, model=name, N=len(g),
                    shared_scale=scales[name], shared_pull2=np.mean(shared**2),
                    passed=(abs(1-g.bh_kelly/ep) <= .05).sum(), scale=scale,
                    raw_per_point=np.mean(((y-ep)/errors[0])**2),
                    profiled_per_point=(res@res + penalty)/len(g)))
    return pd.DataFrame(rows)


def fixed_models(pool, full, partons=None):
    """Test new EP predictions on the original KM15 rows. Never reclassify them."""
    folder = OUTPUT / "combined"
    data = revised_scales(eligible_points(pool)).reset_index(drop=True)
    ids = ["dataset", "source_row", "xB", "Q2", "t_abs", "phi_trento_deg", "ebeam"]
    mask = data.index[data.net_nonbh_frac.abs() <= .05]
    pd.testing.assert_frame_equal(data.loc[mask, ids].reset_index(drop=True), full[ids].reset_index(drop=True))

    # Score exclusive predictions separately from the pure-BH extraction.
    # Retain incompatible normalization rows in the export, never in χ².
    data["KM15"] = data.km15_ep
    names = ["KM15", "KM10b", "GK12"]
    for name, source in zip(names[1:], [th_KM10b, GoloskokovKrollCFF()]):
        data[name] = predict_measured(data, source).ep

    # Use the original evaluator's dataset names and source angle conventions.
    points = data[ids + ["gepard_id", "km15_ep", "bh_case_5pct"]].copy()
    points["dataset"] = data.dataset.replace(DRIVER_NAMES)
    # The source row restarts in each Hall A subtable. Keep the original
    # coordinates and IDs, but give the driver one unambiguous row per dataset.
    points["original_row"] = points.source_row
    points["source_row"] = points.groupby("dataset").cumcount()
    points["point_id"] = "s52:" + points.dataset + ":" + points.source_row.astype(str)
    points["phi_deg"] = np.where(data.dataset.isin(["jo2015", "defurne2015", "defurne2017"]),
                                 np.rad2deg(data.phi_bmk_rad), data.phi_trento_deg)
    points["km15_bh"] = data.bh_kelly
    points["KM10b"], points["GK12"] = data.KM10b, data.GK12
    points["scale_ok"] = data.norm_error.abs() <= data.sys_error
    points.to_csv(folder/"fixed_points.csv", index=False)
    if partons:
        # Do not splice unlike elastic prescriptions or rescale either prediction.
        ext = pd.read_csv(partons).set_index("point_id", verify_integrity=True).loc[points.point_id]
        for k in ["xB", "Q2", "t_abs", "phi_deg", "ebeam", "km15_bh", "km15_ep"]:
            np.testing.assert_allclose(ext[k], points[k], rtol=1e-8, atol=1e-10)
        for name, process in [("VGG99", "vgg99"), ("GK16", "gv08")]:
            # Numerical guard for common-BH injection, not a model quality cut.
            np.testing.assert_allclose(ext["partons_bh_"+process], data.bh_kelly, rtol=1e-3, atol=0)
            data[name] = ext["partons_ep_"+name.lower()].to_numpy()
            names.append(name)

    scores = score_predictions(data, names)
    scores.to_csv(folder/"fixed_scores.csv", index=False)
    fits, _ = contamination_study(data.loc[mask], names)
    plot_fixed_models(fits, scores, names)


def plot_fixed_models(fits, scores, names):
    fig, axes = panels(2, 2, "Changing the Compton form factors on fixed KM15 selections",
                       "Top and lower left use noiseless inputs. Lower right compares full EP predictions with Lee.")
    fig.set_size_inches(13, 9)
    fig.subplots_adjust(top=.78, wspace=.22, hspace=.38)
    labels = [*CASE_LABELS, "Full"]
    colors = [BLUE, TEAL, ORANGE, "#914887", "#847337"]
    for j, (name, color) in enumerate(zip(names, colors)):
        data = fits[fits.scenario == name]
        lee = scores[(scores.dataset == "lee2026") & (scores.model == name)].set_index("region")
        width = .8/len(names)
        offset = width*(j-(len(names)-1)/2)
        for ax, ch in zip(axes[0], "EM"):
            a = data[data.channel == ch].set_index("case").loc[labels]
            ax.bar(np.arange(4)+offset, a.shift_fm, width, color=color, label=name)
        axes[1, 0].bar(np.arange(4)+offset, 100*a.passed/a.N, width, color=color)
        regions = ["All", "Selected", "Outside"]
        axes[1, 1].bar(np.arange(3)+offset, lee.loc[regions].profiled_per_point, width, color=color)
    for ax, title in zip(axes[0], ["Electric radius shift (fm)", "Magnetic radius shift (fm)"]):
        ax.set_title(title)
        ax.axhline(0, color="#444444", lw=.8)
    axes[0, 1].sharey(axes[0, 0])
    for ax in [*axes[0], axes[1, 0]]:
        ax.set(xticks=range(4), xticklabels=labels)
    axes[1, 0].set(title="Still within 5% of BH (%)", ylim=(0, 105))
    axes[1, 1].set(title="Lee  /  profiled χ² per point", xticks=range(3), xticklabels=regions)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86), ncol=len(names))
    save(fig, "fixed_models.png", "combined")


def contamination_study(full, generators=None, *, paired=False):
    """Vary only the noiseless target inside each fixed KM15 sample."""
    folder = OUTPUT / "combined"
    fits, curves = [], []
    data = revised_scales(full)
    samples = {label: data[case_mask(data, label)] for label in CASE_LABELS}
    samples["Full"] = data
    if paired:
        # CLAS isolates the sensitivity to dropping all Hall A rows.
        samples.update(CLAS=data[data.dataset.isin(CLAS_DATA)], mixed=data[case_mask(data, "mixed")],
                       Strict=data[data.strict_5pct.eq(True)],
                       Joint=data[data.GK16_passed])
    for label, sample in samples.items():
        # Each selection gets its own pure-BH reference and measured error model.
        bh, d, i, ep = sample[["bh_kelly", "km15_dvcs", "km15_int", "km15_ep"]].to_numpy().T
        np.testing.assert_allclose(bh + d + i, ep, rtol=1e-10, atol=0)
        net = (d+i)/ep
        if np.any(abs(net) > .05):
            raise ValueError("Check the fixed 5% KM15 selection")

        # Never extend a curve beyond its own data. Case A ends at .904 GeV².
        end = sample.t_abs.max()
        u = np.r_[FF_GRID[(FF_GRID >= sample.t_abs.min()) & (FF_GRID < end)], end]
        truth = ff_values(*input_forms(u, "Kelly"))
        # Only target changes. The measured cross sections continue to define
        # absolute errors. Reprofile normalization pulls for every refit.
        # D and I alone are diagnostic switches. Neither has to pass the net cut.
        targets = [("BH", "none", bh)]
        if generators:
            targets.extend((name, "all", sample[name].to_numpy()) for name in generators)
        else:
            targets.extend([("BH+D", "all", bh+d), ("BH+I", "all", bh+i), ("EP", "all", ep)])
        if paired and label == "Full":
            # Keep every row and its weight. Switch D+I on only in the named subset.
            clas = sample.dataset.isin(CLAS_DATA)
            masks = {name: sample.dataset.eq(name) for name in NORM}
            np.testing.assert_array_equal(sum(masks.values()), np.ones(len(sample)))
            masks.update(CLAS=clas, HallA=~clas)
            for source, mask in masks.items():
                for name in generators:
                    targets.append((name, source, np.where(mask, sample[name], bh)))
        for scenario, source, y in targets:
            tag = {"injected": source} if paired else {}
            if generators:
                net = (y-bh)/y
            models = primary_fits(sample.assign(target=y), KELLY_RADII)
            forms = fitted_forms(pd.DataFrame([models[FF_MODEL]]), FF_MODEL, u)[0]
            values = ff_values(*forms)
            if scenario == "BH":
                baseline, base_values = models, values
            # Read only the designated slope from each simultaneous fit.
            # Both finite-transfer curves above come from IP2/CF2.
            for ch, model in PRIMARY.items():
                fit = models[model]
                radius = f"r{ch}_fm"
                check = {"passed": np.count_nonzero(abs(net) <= .05)} if generators else {}
                fits.append(dict(case=label, scenario=scenario, channel=ch, model=model, **tag, **check,
                                 N=len(sample), mean_net=net.mean(),
                                 rms_net=np.sqrt(np.mean(net**2)),
                                 shift_fm=fit[radius]-baseline[model][radius], **fit))
            # Changes from BH isolate contamination. Deviations from Kelly
            # additionally include the fitting family's own approximation error.
            for key, v, v0, exact in zip(OBSERVABLES, values, base_values, truth):
                curves.append(pd.DataFrame(dict(case=label, scenario=scenario, **tag, observable=key,
                    t_abs=u, estimate=v, kelly=exact, shift=v-v0, relative_shift=v/v0-1)))

    fits, curves = pd.DataFrame(fits), pd.concat(curves, ignore_index=True)
    prefix = "gk16" if paired else ("fixed" if generators else "contamination")
    for stem, frame in [("fits", fits), ("curves", curves)]:
        frame.to_csv(folder/f"{prefix}_{stem}.csv", index=False, float_format="%.15g")
    if generators:
        return fits, curves
    plot_contamination(fits, curves)


SCALE_MODES = ("fixed", "nominal", "common", "electric", "free Georges", "free experiments")
PROFILE_MODES = ("common", "electric", "free Georges")
GEORGES_A = "Georges 3%"
GEORGES_PRIORS = {"Georges 1.6%": .016, GEORGES_A: .03}


def prepare_release():
    """Build the four-bin release without altering source tables or recomputing CFFs."""
    from shutil import copyfile
    raw = OUTPUT.parent
    for name in NORM:
        folder = OUTPUT/name
        folder.mkdir(parents=True, exist_ok=True)
        if name != "georges2022":
            copyfile(raw/name/"data.csv", folder/"data.csv")

    data = pd.read_csv(raw/"georges2022/data.csv", float_precision="round_trip")
    source = load_georges()
    cols = ["xB", "Q2", "delta_t", "phi_trento_deg", "cross_section", "stat_error",
            "sys_upper", "sys_lower", "t", "ebeam"]
    np.testing.assert_allclose(data[cols], source[cols], rtol=1e-12)
    # Nine settings with five ordered 24-angle bins. The fifth controls migration.
    bins = source.delta_t.abs().to_numpy().reshape(9, 5, 24)
    if not (bins[:, :-1].max(axis=2) < bins[:, 1:].min(axis=2)).all():
        raise ValueError("Check the ordering of Georges transfer bins")
    data = data.loc[data.source_row % 120 < 96].copy()
    # Store inclusive errors for error_model, which subtracts the scale once.
    # Retain the symmetrized workbook error separately for direct closure tests.
    data["point_sys"] = data.sys_error
    data["norm_fraction"] = GEORGES_PRIORS[GEORGES_A]
    data["norm_error"] = data.norm_fraction*data.cross_section
    data["sys_error"] = np.hypot(data.point_sys, data.norm_error)
    data["total_error"] = np.hypot(data.stat_error, data.sys_error)
    data.to_csv(OUTPUT/"georges2022/data.csv", index=False)

    folder = OUTPUT/"combined"
    folder.mkdir(exist_ok=True)
    copyfile(raw/"combined/case_intervals.csv", folder/"case_intervals.csv")
    cache = pd.read_csv(raw/"combined/gk16_points.csv", float_precision="round_trip")
    keep = cache.dataset.ne("halla_georges2022") | cache.original_row.isin(data.source_row)
    cache = cache[keep].reset_index(drop=True)
    aligned_gk16(cache)
    cache.to_csv(folder/"gk16_points.csv", index=False)
    g = cut_sample().query("dataset == 'georges2022'")
    np.testing.assert_allclose(error_model(g, 0.)[0], np.hypot(g.stat_error, g.point_sys))
    print("Georges rows, selected, total selected:", len(g), len(selected(g)), len(normalization_sample()))


def scale_problem(data, channel, mode, *, replicas=False, keep_pulls=False):
    """One radius estimator and scale prescription. Reuse weights across targets."""
    t, we, wm = data[["t", "bh_wE", "bh_wM"]].to_numpy().T
    evaluate, radii, start = SHAPE_MODELS[PRIMARY[channel]]
    idx = "EM".index(channel)
    georges = data.dataset.eq("georges2022").to_numpy()
    if mode in GEORGES_PRIORS:
        # Reallocate part of the symmetrized variance, never add it twice.
        data = revised_scales(data, georges=GEORGES_PRIORS[mode])
    sigma, groups = error_model(data, .05)
    if mode == "fixed":
        groups = []
    elif mode == "free experiments":
        groups = [(name, ix, 1., 0) for name, ix in data.groupby("dataset").indices.items()]
    elif mode == "by setting":
        for k in data.loc[georges, "setting"].unique():
            ix = np.flatnonzero(georges & data.setting.eq(k).to_numpy())
            groups.append((f"scale_{k}", ix, 1., 0))

    # A constrained pull is in standard deviations. A free pull is fractional.
    width = data.loc[georges, "norm_fraction"].iloc[0] if georges.any() else np.nan
    if mode == "free experiments":
        width = 1.
    if mode in ("free Georges", "by setting") and width:
        raise ValueError("Cannot superimpose two Georges scale models")
    # Keep the scale of interest explicit for profiling. All other scales are analytic.
    extra = mode in PROFILE_MODES
    initial = np.array([*start.values(), 1.] if extra else list(start.values()))

    def solve(y, seed=initial, pair=None):
        # A joint profile fixes the normalized slope and the last (scale) parameter.
        free = np.ones(len(seed), dtype=bool)
        p = seed.copy()
        if pair is not None:
            lock = [idx, -1] if len(pair) == 2 else [-1]
            free[lock] = False
            p[lock] = pair

        def prediction(q):
            p[free] = q
            ge, gm = evaluate(t, *p[:len(start)])
            if mode == "electric":
                ge *= p[-1]
            pred = we*ge**2 + wm*gm**2
            if mode == "common":
                pred *= p[-1]
            elif mode == "free Georges":
                pred[georges] *= p[-1]
            return pred

        def residual(q):
            return scale_residuals(y, prediction(q), sigma, groups)

        # Noisy draws can have very flat minima. Use centered differences there.
        if replicas:
            fit = least_squares(residual, p[free], jac="3-point", ftol=1e-13, xtol=1e-12)
        else:
            fit = least_squares(residual, p[free], method="lm", ftol=1e-12, xtol=1e-10)
        pred = prediction(fit.x)  # Restore p after numerical differentiation.
        # IP3/P-pole and IP2/CF2 must stay positive from zero through the last point.
        end = -t.min()
        if channel == "E":
            valid = positive_polynomial(end, p[0], p[2], p[4]) and p[3] >= 0
        else:
            valid = positive_polynomial(end, p[0], p[2]) and 1+end*p[3] > 0
        if not fit.success or min(p[:2]) <= 0 or not valid or (extra and p[-1] <= 0):
            raise FitFailure(f"Review {channel} {mode} fit at {pair}: {p}")
        if pair is not None:
            return 2*fit.cost

        # Local curvature is only a diagnostic, not a calibrated coverage interval.
        cov = np.linalg.inv(fit.jac.T @ fit.jac)
        radius = radii(*p[:2])[idx]
        _, pulls, _ = profile_scales(y, pred, sigma, groups)
        scale = p[-1] if mode == "free Georges" else 1 + width*pulls.get("georges2022", 0.)
        row = dict(channel=channel, mode=mode, chi2=2*fit.cost, radius_fm=radius,
                   local_fm=radius*np.sqrt(cov[idx, idx])/(2*p[idx]),
                   extra_scale=p[-1] if extra else np.nan, georges_scale=scale)
        if keep_pulls:
            row.update({f"pull_{key}": value for key, value in pulls.items()})
        if extra:
            row["rho"] = cov[idx, -1]/np.sqrt(cov[idx, idx]*cov[-1, -1])
        if mode == "by setting":
            row["georges_scale"] = np.nan
            row.update({k: 1+v for k, v in pulls.items() if k.startswith("scale_")})
        return row, p, cov

    if not replicas or channel == "M":
        return solve

    # IP3 can trade a steeper slope against a higher normalization. Search
    # both shapes on every draw and choose by cost, never by proximity to Kelly.
    steep = initial.copy()
    steep[:5] = 5., 3., -1., .5, 4.  # c1E, sM, c2E, qM, c3E

    def multistart(y):
        best, other = sorted((solve(y), solve(y, steep)), key=lambda result: result[0]["chi2"])
        row = best[0]
        gap = other[0]["chi2"] - row["chi2"]
        if gap > 1e-5:
            row.update(other_delta_chi2=gap, other_radius_fm=other[0]["radius_fm"])
        return best
    return multistart


def normalization_check(data, fits):
    """Full-sample sensitivity only. Keep the actual diagonal errors in every fit."""
    rows = []
    for channel in PRIMARY:
        for mode in SCALE_MODES:
            solve = scale_problem(data, channel, mode)
            for target in ("bh_kelly", "KM15", "GK16", "cross_section"):
                row, _, _ = solve(data[target].to_numpy())
                rows.append(dict(target=target, **row))
    result = pd.DataFrame(rows)
    nominal_radii = result[result["mode"] == "nominal"].set_index(["channel", "target"]).radius_fm
    for row in fits[(fits.case == "Full") & fits.injected.isin(["none", "all"])].itertuples():
        target = "bh_kelly" if row.scenario == "BH" else row.scenario
        np.testing.assert_allclose(nominal_radii[row.channel, target], getattr(row, "r"+row.channel+"_fm"), atol=1e-6)
    result.to_csv(OUTPUT/"combined"/"gk16_normalization.csv", index=False)


def scale_contours(solve, y, row, p, cov, angles=80):
    """Use the covariance for spacing only. Refit all remaining parameters on each ray."""
    idx = "EM".index(row["channel"])
    pair = [idx, -1]
    center = p[pair]
    block = cov[np.ix_(pair, pair)]
    transform = np.linalg.cholesky(block)
    # Linear initial guess for the other shape parameters, conditional on the pair.
    start = np.linalg.solve(block, cov[pair]).T
    # One-dimensional scale errors reoptimize the radius too.
    def crossing(value):
        return solve(y, p, [value]) - row["chi2"] - 1

    for sign, key in [(-1, "scale_lo"), (1, "scale_hi")]:
        row[key] = brentq(crossing, center[1], center[1] + sign*2*np.sqrt(block[1, 1]))

    for angle in np.linspace(0, 2*np.pi, angles, endpoint=False):
        direction = transform @ [np.cos(angle), np.sin(angle)]

        def delta(r):
            step = r*direction
            return solve(y, p+start@step, center+step) - row["chi2"]

        lo = 0.
        for level, (_, cut) in PROFILE_CUTS.items():
            hi = np.sqrt(cut)
            while delta(hi) < cut:
                hi *= 1.3
                if hi > 10:
                    raise FitFailure("Open normalization contour")
            r = brentq(lambda x: delta(x)-cut, lo, hi, xtol=1e-7)
            slope, scale = center + r*direction
            if min(slope, scale) <= 0 or abs(delta(r)-cut) > 1e-5:
                raise FitFailure("Check normalization profile crossing")
            yield dict(channel=row["channel"], mode=row["mode"], level=level,
                       angle=angle, delta_chi2=cut, radius_fm=HBARC*np.sqrt(6*slope), scale=scale)
            lo = r


def normalization_sample(pool=None):
    """Use exactly the same experimental support for the scan and the replicas."""
    data = selected(saved_measurements() if pool is None else pool)
    if len(data) != 1152 or data.dataset.eq("georges2022").sum() != 114:
        raise ValueError("Check the four-bin sample")
    return data


def normalization_study():
    """Scale the central BH values, never their weights, selection or kinematics."""
    data = normalization_sample()
    g = data[data.dataset == "georges2022"]
    published = load_georges().loc[g.source_row]
    np.testing.assert_allclose(published[["cross_section", "sys_error"]], g[["cross_section", "sys_error"]])
    for width in GEORGES_PRIORS.values():
        print(f"Georges {width:.1%} counts below width (upper, lower, symmetrized)",
              [(published[key].abs() < width*published.cross_section.abs()).sum().item()
               for key in ("sys_upper", "sys_lower", "sys_error")])
    y = data.cross_section.to_numpy()
    bh = data.bh_kelly.to_numpy()
    summary, scan, vertices = [], [], []
    for channel in PRIMARY:
        for mode in (*SCALE_MODES, *GEORGES_PRIORS, "by setting"):
            solve = scale_problem(data, channel, mode)
            row, p, cov = solve(y)
            if mode in PROFILE_MODES:
                vertices.extend(scale_contours(solve, y, row, p, cov))
            summary.append(row)
            if mode in SCALE_MODES:
                for percent in np.linspace(-5, 5, 21):
                    trial, _, _ = solve(bh*(1+percent/100))
                    scan.append(dict(offset_pct=percent, **trial))
            print(channel, mode, row["radius_fm"], flush=True)

    fits, shifts, loops = map(pd.DataFrame, (summary, scan, vertices))
    # Free per-experiment scales should absorb a common multiplier exactly.
    free = shifts[shifts["mode"] == "free experiments"]
    if (free.groupby("channel").radius_fm.std() > 1e-6).any():
        raise FitFailure("Common-offset invariance check failed")
    for key, frame in [("fits", fits), ("scan", shifts), ("contours", loops)]:
        frame.to_csv(OUTPUT/"combined"/f"normalization_{key}.csv", index=False)
    plot_normalization(fits, shifts, loops)


def scale_fits(solve, experiments, source):
    """Keep every noise ID. Stop on failure instead of dropping or replacing a draw."""
    for i, y in enumerate(experiments):
        try:
            fit, p, cov = solve(y)
        except FitFailure as exc:
            raise FitFailure(f"{source}, draw {i}: {exc}") from exc
        names = SHAPE_MODELS[PRIMARY[fit["channel"]]][2]
        # A common multiplier, if present, is stored separately in extra_scale.
        yield dict(replica=i, **fit, **dict(zip(names, p))), p, cov


def calibration_pair(data, pair, seed, omit_lee=False, shared=False):
    """One radius pair per worker. Recreate the same draws for all nine shape pairs."""
    noise, scales, _ = replica_noise(data, 200, seed)
    if shared:
        # Independent scan draws for the fresh local and upper stress checks.
        noise = scan_noise(data, noise, 1., seed=7001 if seed == WIDE_SEED else 7002)
    if omit_lee:
        # Removing Lee after generation preserves every shared error and scale ID.
        keep = data.dataset.ne("lee2026").to_numpy()
        data, noise, scales = data[keep], noise[:, keep], scales[:, keep]
    solvers = {ch: scale_problem(data, ch, GEORGES_A, replicas=True) for ch in PRIMARY}
    rows = []
    for key, bh in envelope_targets(data, pairs=[pair]):
        truth = dict(zip(ENVELOPE_KEYS, key))
        experiments = bh*scales + noise
        for solve in solvers.values():
            for fit, _, _ in scale_fits(solve, experiments, key):
                rows.append({**truth, **fit})
    return pd.DataFrame(rows)


# Use fresh noise for both the Step 44 point and the additional upper-tail check.
LOCAL_RADII = (.915, .857)
UPPER_RE = .96
SHAPE_LABELS = ("Low", "Mid", "High")


def calibration_jobs(omit_lee=False):
    """Pair the original grid on Step 45 noise and both fresh checks on a new seed."""
    jobs = [(pair, WIDE_SEED) for pair in product(WIDE_RADII, repeat=2)]
    jobs.append(((.968, .838), 6601) if omit_lee else (LOCAL_RADII, 5901))
    # Check the upper tail without using it to choose the interval.
    jobs.extend(((UPPER_RE, rm), 5901) for rm in WIDE_RADII)
    return jobs


def calibration_draws(data, omit_lee=False, shared=False):
    with ProcessPoolExecutor(max_workers=8) as pool:
        pending = {pair: pool.submit(calibration_pair, data, pair, seed, omit_lee, shared)
                   for pair, seed in calibration_jobs(omit_lee)}
        frames = []
        for pair, future in pending.items():
            frames.append(future.result())
            print("Radius pair", pair, "complete", flush=True)
    return pd.concat(frames, ignore_index=True).drop(columns=["mode", "extra_scale"])


def radius_rules(estimate, truth, local, frozen):
    """Learn signed offsets from training rows only, including extrapolation bias."""
    error = estimate-truth
    # A positive error sets the lower endpoint. Dividing by the fit makes
    # the fractional rule usable without knowing the true experimental radius.
    fractional = error/estimate
    q = [.16, .84]
    lo, hi = np.quantile(fractional, q, axis=1)
    rules = {"Pooled": np.quantile(error, q),
             "Fractional": np.quantile(fractional, q),
             "Studentized": np.quantile(error/local, q),
             "Envelope": (lo.min(), hi.max())}
    if frozen is None:  # Do not transfer the historical Step 43 interval to a smaller sample.
        return {name: rules[name] for name in ("Studentized", "Envelope")}
    return {"Step 43": (-frozen.plus_fm, frozen.minus_fm), **rules}


def radius_scale(method, estimate, local):
    if method in ("Fractional", "Envelope"):
        return estimate
    return local if method == "Studentized" else 1.


def radius_limits(method, bounds, estimate, local):
    """Invert a ≤ (estimate − truth)/scale ≤ b using only fitted quantities."""
    a, b = bounds
    scale = radius_scale(method, estimate, local)
    return estimate-b*scale, estimate-a*scale


def calibration_folds(keys, grid, split, test, learn, final):
    """Hold out an entire noise ID wherever it occurs, even across shapes."""
    ids = np.arange(200)
    if split in ("Local", "Upper"):
        yield test, ids, final
        return
    blocks = [grid]
    if split == "Held shape":
        # Remove the tested shape pair from training at all 16 radius pairs.
        blocks = [grid & (keys.truth_E == e).to_numpy() & (keys.truth_M == m).to_numpy()
                  for e, m in product(SHAPE_LABELS, repeat=2)]
    for block in blocks:
        train = grid & ~block if split == "Held shape" else grid
        for fold in range(5):
            held = ids % 5 == fold
            yield block, held, learn(train, ~held)


def radius_trials(panel, ch, frozen, measured, omit_lee=False):
    """Rows index truth configurations. Columns index shared replica IDs."""
    group = panel[panel.channel == ch].set_index(ENVELOPE_KEYS + ["replica"]).sort_index()
    fits = group.radius_fm.unstack("replica")
    local = group.local_fm.unstack("replica").to_numpy()
    keys = fits.index.to_frame(index=False)
    estimate = fits.to_numpy()
    truth = keys[f"r{ch}_true_fm"].to_numpy()[:, None]
    if (not np.array_equal(fits.columns, np.arange(200)) or
            not np.isfinite([estimate, local]).all() or min(estimate.min(), local.min()) <= 0):
        raise ValueError("Incomplete calibration draws or invalid interval scale")
    grid = keys.rE_true_fm.isin(WIDE_RADII).to_numpy()
    upper = keys.rE_true_fm.eq(UPPER_RE).to_numpy()
    near = ~(grid | upper)
    pairs = [pair for pair, seed in calibration_jobs(omit_lee)]
    if set(fits.index) != {pair+shape for pair in pairs for shape in product(SHAPE_LABELS, repeat=2)}:
        raise ValueError("Review the radius calibration grid")

    def learn(rows, cols):
        return radius_rules(estimate[rows][:, cols], truth[rows], local[rows][:, cols], frozen)

    # These fixed rules determine the experimental intervals and both fresh tests.
    final = learn(grid, slice(None))
    r, s = measured["radius_fm"], measured["local_fm"]
    cells, scores = [], []
    for split, test in [("Grid", grid), ("Held shape", grid), ("Local", near), ("Upper", upper)]:
        spans = {name: np.full((2, *estimate.shape), np.nan) for name in final}

        for rows, cols, rules in calibration_folds(keys, grid, split, test, learn, final):
            ix = np.ix_(rows, cols)
            for name, bounds in rules.items():
                low, high = radius_limits(name, bounds, estimate[ix], local[ix])
                spans[name][0][ix], spans[name][1][ix] = low, high

        # Conditioning on a returned value is a separate, grid-sensitive diagnostic.
        # Count it explicitly so the discrete truth mixture remains visible.
        returned = abs(estimate[test]-round(r, 3)) <= .005
        narrow = returned & (local[test] <= s)
        for name, intervals in spans.items():
            low, high = intervals[:, test]
            if not np.all(low < high):
                raise ValueError("Missing or inverted radius limits")
            below, above_true = high < truth[test], low > truth[test]
            hits = ~(below | above_true)
            cover = hits.mean(axis=1)
            width = (high-low).mean(axis=1)
            tags = dict(channel=ch, method=name, split=split)
            cells.append(keys[test].assign(
                **tags, bias_fm=(estimate[test]-truth[test]).mean(axis=1), mean_width_fm=width,
                below=below.sum(axis=1), above=above_true.sum(axis=1), coverage=cover,
                near_fit_n=returned.sum(axis=1), near_fit_hits=(returned & hits).sum(axis=1)))
            left, right = radius_limits(name, final[name], r, s)
            # Only the two independent validations have frozen calibration and fresh IDs.
            se = np.nan
            if split in ("Local", "Upper"):
                se = hits.mean(axis=0).std(ddof=1)/np.sqrt(hits.shape[1])
            scores.append(dict(**tags, radius_fm=r, local_fm=s, lower_fm=left, upper_fm=right,
                               minus_fm=r-left, plus_fm=right-r, n=hits.size, coverage=hits.mean(),
                               mc_se=se, worst=cover.min(), best=cover.max(), mean_width_fm=width.mean(),
                               local_le_data=np.mean(local[test] <= s), near_fit_n=returned.sum(),
                               near_fit_hits=(returned & hits).sum(), near_narrow_n=narrow.sum(),
                               near_narrow_ids=narrow.any(axis=0).sum()))
    return pd.concat(cells), pd.DataFrame(scores)


def score_calibration(panel, data):
    old = frozen_intervals()
    results = []
    for ch in PRIMARY:
        solve = scale_problem(data, ch, GEORGES_A, replicas=True)
        measured, _, _ = solve(data.cross_section.to_numpy())
        results.append(radius_trials(panel, ch, old.loc[ch], measured))
    cells, scores = [pd.concat(frames, ignore_index=True) for frames in zip(*results)]
    return cells, scores


def radius_calibration():
    folder = OUTPUT/"combined"
    data = revised_scales(normalization_sample(), georges=GEORGES_PRIORS[GEORGES_A])
    panel = calibration_draws(data)
    panel.to_csv(folder/"radius_calibration_draws.csv.gz", index=False)
    cells, scores = score_calibration(panel, data)
    cells.to_csv(folder/"radius_calibration_cells.csv", index=False)
    scores.to_csv(folder/"radius_calibration.csv", index=False)
    plot_calibration(cells)


def plot_calibration(cells):
    fig, axes = panels(2, 2, "How often does the interval cover the true radius?",
                       "Grid averages above. Each cell below uses 200 fresh draws. Red falls below 68%, blue exceeds it.")
    fig.set_size_inches(12, 9)
    fig.subplots_adjust(left=.09, right=.97, top=.775, bottom=.085, wspace=.22, hspace=.55)
    styles = [("Step 43", "#626c74", "s--"), ("Pooled", ORANGE, "o-"),
              ("Fractional", "#8a5197", "^-"), ("Studentized", BLUE, "D-"), ("Envelope", TEAL, "v-")]
    for j, ch in enumerate("EM"):
        part = cells[cells.channel == ch]
        grid = part[part.split == "Grid"]
        top, bottom = axes[:, j]
        top.axhline(68, color="#516070", ls=":", lw=1.4)
        for name, color, fmt in styles:
            rates = grid[grid.method == name].groupby(f"r{ch}_true_fm").coverage.mean()
            top.plot(rates.index, 100*rates, fmt, color=color, label=name, ms=6)
        top.set(xticks=WIDE_RADII, ylim=(50, 100), xlabel=rf"True $r_{ch}$ (fm)",
                ylabel="Coverage (%)", title=["Electric radius", "Magnetic radius"][j])
        # The local average can hide opposite misses for different input shapes.
        test = part[(part.split == "Local") & (part.method == "Studentized")]
        matrix = test.pivot(index="truth_E", columns="truth_M", values="coverage")
        pct = 100*matrix.loc[list(SHAPE_LABELS), list(SHAPE_LABELS)].to_numpy()
        bottom.grid(False)
        bottom.imshow(pct, cmap="RdBu", vmin=36, vmax=100, aspect="auto")
        for (row, col), value in np.ndenumerate(pct):
            bottom.text(col, row, f"{value:.1f}%", ha="center", va="center", weight="bold",
                        color="white" if abs(value-68) > 18 else "#132b40", fontsize=13)
        bottom.set(xticks=range(3), xticklabels=SHAPE_LABELS, xlabel="Magnetic input shape",
                   yticks=range(3), yticklabels=SHAPE_LABELS, ylabel="Electric input shape",
                   title=rf"Studentized $r_{ch}$ coverage at (0.915, 0.857) fm")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86),
               ncol=5, frameon=False)
    save(fig, "radius_calibration.png", "combined")


def kelly_fits(solve, experiments, source):
    """Keep the fit table and reuse the magnetic estimator for all three curves."""
    rows, forms = [], []
    for fit, p, cov in scale_fits(solve, experiments, source):
        rows.append(dict(source=source, **fit))
        if PRIMARY[fit["channel"]] == FF_MODEL:
            forms.append(curve_errors(FF_MODEL, PROFILE_GRID, p, cov)[:2])
    return pd.DataFrame(rows), forms


def contamination_inputs():
    """Generate full experiments once so every selection inherits the same noise IDs."""
    folder = OUTPUT/"combined"
    cache = pd.read_csv(folder/"gk16_points.csv", float_precision="round_trip")
    sample = normalization_sample(aligned_gk16(cache))
    np.testing.assert_array_equal(sample.index, cache.index[cache.km15_passed])
    # Confirm the cached totals use the same BH and signed interference.
    for ep, dvcs, interference in [("km15_ep", "km15_dvcs", "km15_int"),
                                   ("default_ep", "default_dvcs", "default_interference")]:
        np.testing.assert_allclose(cache[ep], cache.km15_bh+cache[dvcs]+cache[interference], rtol=1e-9, atol=0)
    data = revised_scales(sample, georges=GEORGES_PRIORS[GEORGES_A])
    # One noise field for all sources and both estimators. Scale the entire
    # generated cross section, but keep absolute point errors fixed as in Step 58.
    noise, scales, shifts = replica_noise(data, 200, seed=5801)
    targets = {"BH": data.bh_kelly, "KM15": data.KM15, "GK16": data.GK16}
    draws = {key: scales*y.to_numpy()+noise for key, y in targets.items()}
    return data, targets, draws, shifts


def contamination_replicas():
    """Keep Kelly and the KM15 mask fixed. Change only the injected D + I."""
    folder = OUTPUT/"combined"
    data, targets, draws, shifts = contamination_inputs()
    rules = pd.read_csv(folder/"radius_calibration.csv", float_precision="round_trip").query("split == 'Grid'")

    methods = ("Step 43", "Pooled", "Fractional", "Studentized", "Envelope")
    if set(zip(rules.channel, rules.method)) != set(product(PRIMARY, methods)):
        raise ValueError("Incomplete Step 59 calibration")

    rows, scores, curves = [], [], []
    for ch, truth in zip("EM", KELLY_RADII):
        solve = scale_problem(data, ch, GEORGES_A, replicas=True)
        measured, p, cov = solve(data.cross_section.to_numpy())
        ndf = len(data)-len(p)  # Each fitted pull also contributes a penalty.
        if PRIMARY[ch] == FF_MODEL:
            actual = curve_errors(FF_MODEL, PROFILE_GRID, p, cov)[0]
        for source, target in targets.items():
            mean = target.to_numpy()
            fits, forms = kelly_fits(solve, draws[source], source)
            fits["chi2_ndf"] = fits.chi2/ndf
            rows.append(fits)
            if source == "BH":
                control, control_forms = fits, np.asarray(forms)
            scores.append(contamination_score(fits, control, truth, measured, ndf,
                                              rules[rules.channel == ch], solve(mean)[0]))
            if forms:
                curves.extend(scale_form_scores(forms, dict(source=source), control_forms, actual))
            print(ch, source, "complete", flush=True)

    panel = pd.concat(rows, ignore_index=True).join(shifts, on="replica")
    summary, forms = pd.DataFrame(scores), pd.DataFrame(curves)
    for name, table in [("replicas", panel), ("summary", summary), ("forms", forms)]:
        table.to_csv(folder/f"contamination_{name}.csv", index=False)
    plot_contamination_trials(panel, summary, forms)


def paired_shift(values, control):
    """Monte Carlo error on the mean change, keeping the shared noise paired."""
    delta = values-control
    return dict(shift=delta.mean(), shift_se=delta.std(ddof=1)/np.sqrt(len(delta)), down_n=(delta < 0).sum())


def contamination_score(fits, control, truth, measured, ndf, rules, noiseless):
    r, s = measured["radius_fm"], measured["local_fm"]
    x, local = fits[["radius_fm", "local_fm"]].to_numpy().T
    np.testing.assert_array_equal(fits.replica, control.replica)
    # The Step 59 table stores the learned offsets in fm at the data fit.
    # Undo that scale once, then apply each frozen rule at the replica's fit.
    coverage = {}
    for rule in rules.itertuples():
        np.testing.assert_allclose([r, s], [rule.radius_fm, rule.local_fm], rtol=1e-6)
        bounds = np.array([-rule.plus_fm, rule.minus_fm])/radius_scale(rule.method, rule.radius_fm, rule.local_fm)
        low, high = radius_limits(rule.method, bounds, x, local)
        coverage[rule.method] = np.mean((low <= truth) & (truth <= high))

    # Near the data and at least as high as the data are different questions.
    near, high, narrow = abs(x-round(r, 3)) <= .005, x >= r, local <= s
    worse = fits.chi2.to_numpy() >= measured["chi2"]
    return dict(source=fits.source.iat[0], channel=fits.channel.iat[0], truth=truth,
                data_fm=r, data_local_fm=s, data_chi2_ndf=measured["chi2"]/ndf,
                noiseless_fm=noiseless["radius_fm"], mean_fm=x.mean(), mean_chi2_ndf=fits.chi2_ndf.mean(),
                high_n=high.sum(), narrow_n=narrow.sum(), near_fit_n=near.sum(),
                high_narrow_n=(high & narrow).sum(), near_narrow_n=(near & narrow).sum(),
                chi2_ge_data_n=worse.sum(), near_narrow_chi2_n=(near & narrow & worse).sum(),
                **paired_shift(x, control.radius_fm.to_numpy()), **recovery_score(x-truth, local),
                **coverage)


def plot_contamination_trials(panel, summary, forms):
    colors = {"BH": BLUE, "KM15": ORANGE, "GK16": TEAL}
    dark = "#142637"
    fig, axes = panels(2, 2, "Can the replicas reproduce the experimental fits?",
                       "Each color shows 200 paired trials. Dashed verticals mark Kelly. Stars mark the experimental fits.")
    fig.subplots_adjust(left=.09, right=.97, top=.75, bottom=.10, wspace=.24, hspace=.34)
    for j, ch in enumerate("EM"):
        data = summary[summary.channel == ch].iloc[0]
        axes[0, j].set_title(["Electric radius   /   IP3 and P-pole", "Magnetic radius   /   IP2 and CF2"][j])
        for ax, key, label in zip(axes[:, j], ["local_fm", "chi2_ndf"], ["Local fit error (fm)", r"$\chi^2$/ndf"]):
            for name, group in panel[panel.channel == ch].groupby("source", sort=False):
                ax.scatter(group.radius_fm, group[key], s=13, color=colors[name], alpha=.55, label=name)
            ax.axvline(data.truth, color=dark, ls="--", lw=1)
            ax.axhline(data["data_"+key], color=dark, ls=":", lw=.9, alpha=.6)
            ax.scatter(data.data_fm, data["data_"+key], marker="*", s=210, edgecolor="white",
                       color=dark, zorder=4, label="Data")
            ax.set_ylabel(label)
        axes[1, j].set(ylim=(.69, 1.09), xlabel=rf"Fitted $r_{ch}$ (fm)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86),
               ncol=4, frameon=False, markerscale=1.15)
    save(fig, "contamination_replicas.png", "combined")

    fig, axes = panels(1, 3, "Form factors recovered by the same IP2/CF2 fits",
                       "Means and central 68% of replicas at six momentum transfers. The zero line marks the Kelly input.")
    fig.set_size_inches(13, 5.6)
    fig.subplots_adjust(left=.08, right=.98, top=.71, bottom=.13, wspace=.22)
    for ax, name, title in zip(axes, OBSERVABLES, [r"$G_E$", r"$G_M$", r"$\mu_p G_E/G_M$"]):
        ax.axhline(0, color=dark, ls="--", lw=1)
        for source, group in forms[forms.observable == name].groupby("source", sort=False):
            ax.fill_between(group.t_abs, group.q16, group.q84, color=colors[source], alpha=.15)
            ax.plot(group.t_abs, group.bias, "o-", color=colors[source], ms=4, label=source)
        data = forms[(forms.observable == name) & (forms.source == "BH")]
        ax.plot(data.t_abs, data.data_pct, "D-", color=dark, ms=4, label="Data")
        ax.set(title=title, xlabel=r"$|t|$ (GeV$^2$)", ylim=(-42, 60))
    axes[0].set_ylabel("Deviation from Kelly (%)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.85),
               ncol=4, frameon=False)
    save(fig, "contamination_forms.png", "combined")


def influence_samples(data):
    """First omit experiments, then separate case composition from transfer coverage."""
    yield "Full", data
    for name in NORM:
        yield omission_label(name), data[data.dataset != name]

    clas = data.dataset.isin(CLAS_DATA)
    saylor = data.dataset.eq("saylor2018")
    b = data.bh_case_5pct.eq("B")
    yield "CLAS", data[clas]
    yield "Hall A", data[~clas]
    for case in (*CASE_LABELS, "mixed"):
        yield case, data[case_mask(data, case)]
    yield "Strict", data[data.strict_5pct.eq(True)]

    # Follow up the largest downward shifts. These omissions are exploratory.
    yield "Without Jo and Saylor", data[~saylor & data.dataset.ne("jo2015")]
    yield "CLAS without Saylor", data[clas & ~saylor]
    yield "Without Saylor B", data[~(saylor & b)]
    yield "Without Saylor A and mixed", data[~(saylor & ~b)]

    # Hall A is entirely Case B here. Keep only bands occupied by both groups.
    # Keep original weights. Counts may still differ inside a common band.
    if (~clas & ~b).any():
        raise ValueError("Recheck the Hall A case composition")
    yield "CLAS B", data[clas & b]
    yield "CLAS B without Saylor", data[clas & b & ~saylor]
    for width in (.025, .05, .10):
        band = transfer_band(data.t_abs, width)
        shared = b & band.isin(set(band[clas & b]) & set(band[~clas & b]))
        for group, mask in [("CLAS", clas), ("Hall A", ~clas), ("Joint", b)]:
            yield f"{group} B shared {width:g}", data[shared & mask]


def ratio_influence():
    """Compare subset fits with the response to noiseless Kelly on exactly those rows."""
    data = revised_scales(normalization_sample(), georges=GEORGES_PRIORS[GEORGES_A])
    grid = np.union1d(PROFILE_GRID, [.90])  # .909 is outside the fit without Saylor.
    rows, curves = [], []
    for name, sample in influence_samples(data):
        lo, hi = sample.t_abs.min(), sample.t_abs.max()
        u = grid[(lo <= grid) & (grid <= hi)]
        truth = ff_values(*input_forms(u, "Kelly"))
        point = pd.DataFrame(dict(sample=name, t_abs=u))
        # Use the IP2/CF2 solver from Step 60 for both fits. The M label only
        # selects that joint model. Both form factors are free.
        solve = scale_problem(sample, "M", GEORGES_A, replicas=True, keep_pulls=True)
        # Count local support. The fitted curve still uses the entire subset.
        distance = abs(sample.t_abs.to_numpy()[:, None]-u)
        point["n_within_0p05"] = (distance <= .05+1e-12).sum(axis=0)
        for source, col in [("data", "cross_section"), ("control", "bh_kelly")]:
            y = sample[col].to_numpy()
            fit, p, cov = solve(y)
            values, errors, rho = curve_errors(FF_MODEL, u, p, cov)
            pulls = {k: v for k, v in fit.items() if k.startswith("pull_")}
            rows.append(dict(sample=name, source=source, N=len(sample), t_min=lo, t_max=hi,
                             chi2=fit["chi2"], ndf=len(sample)-len(p),
                             **dict(zip(SHAPE_MODELS[FF_MODEL][2], p)), **pulls))
            for j, key in enumerate(OBSERVABLES):
                point[f"{key}_{source}"] = values[j]
                point[f"{key}_{source}_pct"] = 100*(values[j]/truth[j]-1)
                if source == "data":
                    point[f"{key}_kelly"] = truth[j]
                    point[f"{key}_local_pct"] = 100*errors[j]/truth[j]
            if source == "data":
                # Fix just R(u) to Kelly. Refit the other three parameters and all scales.
                profile, minimum = make_profile(sample, y, p)
                np.testing.assert_allclose(minimum, fit["chi2"], rtol=1e-10)
                point["rho_EM"] = rho
                point["delta_chi2"] = [profile(x, ratio=r) for x, r in zip(u, truth[2])]
        curves.append(point)

    table = pd.concat(curves, ignore_index=True)
    full = table[table["sample"] == "Full"].set_index("t_abs")
    table["shift_pp"] = table.ratio_data_pct-table.t_abs.map(full.ratio_data_pct)
    table["control_shift_pp"] = table.ratio_control_pct-table.t_abs.map(full.ratio_control_pct)
    folder = OUTPUT/"combined"
    pd.DataFrame(rows).to_csv(folder/"ratio_influence_fits.csv", index=False)
    table.to_csv(folder/"ratio_influence.csv", index=False)
    plot_ratio_influence(table)


def plot_ratio_influence(table):
    fig, axes = panels(1, 3, r"Which measurements move the ratio $\mu_p G_E/G_M$?",
                       "IP2/CF2 fits on identical rows. Bars show local errors. An open point has no measurements within ±0.05 GeV².")
    fig.set_size_inches(14, 9.4)
    fig.subplots_adjust(left=.225, right=.97, top=.77, bottom=.09, wspace=.10)
    keep = ["CLAS B shared 0.05", "Hall A B shared 0.05"]
    names = [s for s in table["sample"].unique() if "shared" not in s or s in keep]
    labels = [s.replace(" shared 0.05", " · shared bins") for s in names]
    y = np.arange(len(names))
    for j, (ax, u) in enumerate(zip(axes, [.30, .50, .70])):
        group = table[table.t_abs == u].set_index("sample").loc[names]
        ax.axvline(0, color="#82919e", lw=1)
        for first in ["Without Jo 2015", "CLAS", "A", "Without Jo and Saylor", "CLAS B"]:
            ax.axhline(names.index(first)-.5, color="#c2cdd6", lw=.8)
        ax.grid(axis="y", visible=False)
        ax.errorbar(group.ratio_data_pct, y, xerr=group.ratio_local_pct, color=BLUE,
                    fmt="o", ms=5, capsize=2, lw=1.3, label="Experimental fit")
        gap = group.n_within_0p05.eq(0)
        ax.scatter(group.ratio_data_pct[gap], y[gap], facecolor="white", edgecolor=BLUE, s=28, zorder=3)
        ax.scatter(group.ratio_control_pct, y, color=ORANGE, marker="|", s=100, lw=2.5,
                   zorder=4, label="Noiseless Kelly fit")
        ax.set(yticks=y, yticklabels=labels if j == 0 else [], xlim=(-65, 85), ylim=(len(y)-.4, -.6),
               title=rf"$|t|={u:.2f}$ GeV$^2$", xlabel="Ratio deviation from Kelly (%)")
        ax.tick_params(axis="y", length=0, pad=10)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.55,.86),
               ncol=2, frameon=False)
    save(fig, "ratio_influence.png", "combined")


# Common grid inside both halls' transfer ranges. Gaps are in percentage points of Kelly.
HALL_GRID = np.array([.20, .30, .50, .65])  # Corrected Hall A reach ends at 0.698.
GAP_KEYS = [f"gap_{u:.2f}" for u in HALL_GRID]


def hall_solver(sample, **covariance):
    """Reuse the errors and domain for every IP2/CF2 fit on these rows."""
    residual = form_residuals(sample, .05, **covariance)
    end = sample.t_abs.max()
    # Keep zero-slope solutions. No radius or slope error is inferred.
    bounds = ([0., 0., -np.inf, -1/end], np.inf)
    # Without Saylor, a second solution can occur near the CF positivity edge.
    # Keep the second start inside the CF domain for extended GK16 selections.
    seeds = [list(SHAPE_MODELS[FF_MODEL][2].values()), [4., 2.8, -2., -.93/max(end, 1.)]]

    def solve(y, label):
        trials = [least_squares(residual, p, args=(y,), bounds=bounds,
                                jac="3-point", ftol=1e-13, xtol=1e-12) for p in seeds]
        best, other = sorted(trials, key=lambda r: r.cost)
        a, _, c, h = best.x
        if not all(r.success for r in trials) or not positive_polynomial(end, a, c) or 1+h*end <= 0:
            raise FitFailure(f"Review {label}")
        return best, other
    return solve


def hall_replicas():
    """Fit each paired experiment five ways. Hall A is unchanged by removing Saylor."""
    data, _, draws, _ = contamination_inputs()
    draws["data"] = data.cross_section.to_numpy()[None, :]
    arms = {"Full": ("Full", "CLAS"), "Without Saylor": (omission_label("saylor2018"), "CLAS without Saylor")}
    samples = dict(influence_samples(data))
    names = ["Hall A", *arms["Full"], *arms["Without Saylor"]]
    for joint, clas in arms.values():
        union = samples[clas].index.append(samples["Hall A"].index)
        np.testing.assert_array_equal(union.sort_values(), samples[joint].index)

    rows = []
    for name in names:
        sample = samples[name]
        # Slice after generating. Redrawing after a cut would reshuffle the errors.
        idx = data.index.get_indexer(sample.index)
        if HALL_GRID[0] < sample.t_abs.min() or HALL_GRID[-1] > sample.t_abs.max():
            raise ValueError(f"Grid extends outside {name}")
        solve = hall_solver(sample)
        start = SHAPE_MODELS[FF_MODEL][2]
        for source, experiments in draws.items():
            for i, y in enumerate(experiments[:, idx]):
                best, other = solve(y, f"{name}, {source}, draw {i}")
                a = best.x[0]
                row = dict(sample=name, source=source, replica=i if source != "data" else -1,
                           chi2=2*best.cost, flat_E=a < 1e-8, **dict(zip(start, best.x)))
                if 2*(other.cost-best.cost) > 1e-5:
                    row.update(other_chi2=2*other.cost, **dict(zip(("other_"+k for k in start), other.x)))
                rows.append(row)
        print(name, "complete", flush=True)

    fits = pd.DataFrame(rows)
    e, m = fitted_forms(fits, FF_MODEL, HALL_GRID).transpose(1, 0, 2)
    ratio_keys = [f"ratio_pct_{u:.2f}" for u in HALL_GRID]
    fits[ratio_keys] = 100*(e/m/ff_values(*input_forms(HALL_GRID, "Kelly"))[2]-1)
    # Subtract by source and draw ID. A common curve uses four fewer free parameters.
    indexed = fits.set_index(["sample", "source", "replica"], verify_integrity=True)
    hall = indexed.loc["Hall A"]
    tests = {}
    for label, (joint, clas) in arms.items():
        separate = indexed.loc[clas]
        gap = separate[ratio_keys]-hall[ratio_keys]
        gap.columns = GAP_KEYS
        gap["cost"] = indexed.loc[joint].chi2-separate.chi2-hall.chi2
        if gap.cost.min() < -1e-6 or not np.isfinite(gap).all().all():
            raise FitFailure(f"Invalid hall comparison for {label}")
        tests[label] = gap
    tests["Saylor change"] = tests["Full"]-tests["Without Saylor"]
    contrasts = pd.concat(tests, names=["selection"]).reset_index()
    folder = OUTPUT/"combined"
    fits.to_csv(folder/"hall_fits.csv", index=False)
    contrasts.to_csv(folder/"hall_contrasts.csv", index=False)
    hall_summary(contrasts).to_csv(folder/"hall_summary.csv", index=False)
    plot_hall_replicas(contrasts)


def hall_summary(contrasts):
    """Use within-scenario ranks. Different injections of one draw are dependent."""
    rows = []
    for selection, group in contrasts.groupby("selection", sort=False):
        observed = group[group.source == "data"].iloc[0]
        for source, draws in group[group.source != "data"].groupby("source", sort=False):
            np.testing.assert_array_equal(np.sort(draws.replica), np.arange(200))
            for key in ["cost", *GAP_KEYS]:
                x, ref = draws[key], observed[key]
                q025, q16, median, q84, q975 = x.quantile([.025, .16, .5, .84, .975])
                rows.append(dict(selection=selection, source=source, statistic=key, observed=ref,
                                 n=len(x), mean=x.mean(), sd=x.std(), q025=q025, q16=q16, median=median,
                                 q84=q84, q975=q975, minimum=x.min(), maximum=x.max(),
                                 ge_n=(x >= ref).sum(), abs_ge_n=(abs(x) >= abs(ref)).sum(),
                                 ge_with_cost_n=((x >= ref) & (draws.cost >= observed.cost)).sum()))
    return pd.DataFrame(rows)


def plot_hall_replicas(contrasts):
    fig, axes = panels(2, 2, "Do the replicas reproduce the CLAS and Hall A disagreement?",
                       "Stars and diamonds mark the data. Lines show replica means. Bands span the central 95% at each transfer.")
    fig.set_size_inches(13, 9)
    fig.subplots_adjust(top=.76, bottom=.09, wspace=.21, hspace=.39)
    colors = {"BH": BLUE, "KM15": ORANGE, "GK16": TEAL}
    dark = "#152d42"
    for (left, right), label in zip(axes, ["Full", "Without Saylor"]):
        part = contrasts[contrasts.selection == label]
        data = part[part.source == "data"].iloc[0]
        for key, color in colors.items():
            d = part[part.source == key]
            left.scatter(d.cost, d["gap_0.50"], s=13, color=color, alpha=.55)
            low, high = d[GAP_KEYS].quantile([.025, .975]).to_numpy()
            right.fill_between(HALL_GRID, low, high, color=color, alpha=.13)
            right.plot(HALL_GRID, d[GAP_KEYS].mean(), "o-", ms=4, color=color, label=key)
        left.scatter(data.cost, data["gap_0.50"], marker="*", color=dark, s=210, zorder=4)
        right.plot(HALL_GRID, data[GAP_KEYS], "D-", ms=5, color=dark, label="Data")
        for ax in (left, right):
            ax.axhline(0, color=dark, lw=1, ls=":")
            ax.set_ylim(-53, 105)
        left.set(title=label+r"   /   $|t|=0.50$ GeV$^2$", xlim=(-3, 94),
                 xlabel=r"Cost of a common fit  ($\Delta\chi^2$)", ylabel="CLAS − Hall A (% of Kelly)")
        right.set(title=label+"   /   ratio gap", xlabel=LABEL["t_abs"], xticks=HALL_GRID)
    fig.legend(*axes[0, 1].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86),
               ncol=4, frameon=False)
    save(fig, "hall_replicas.png", "combined")


def setting_rows(data):
    """Tag selected rows without averaging their kinematics or changing the fits."""
    saylor = data.dataset.eq("saylor2018") & data.bh_case_5pct.eq("B")
    hall = ~data.dataset.isin(CLAS_DATA)
    rows = data[saylor | hall].copy()
    if saylor.sum() != 104 or hall.sum() != 241 or not rows.bh_case_5pct.eq("B").all():
        raise ValueError("Recheck Step 63 support")

    # Saylor bin centers drift with azimuth. Find each sweep in the uncut
    # source table, where a decrease in Trento phi starts the next sweep.
    raw = pd.read_csv(OUTPUT/"saylor2018"/"data.csv", index_col="source_row").sort_index()
    scan = raw.phi_trento_deg.diff().lt(0).cumsum()+1
    # Keep the two Defurne years' table IDs distinct even at shared beam energies.
    rows["block"] = "G"+rows.setting.astype(str)
    d = rows.dataset.str.startswith("defurne")
    rows.loc[d, "block"] = "D"+rows.loc[d, "gepard_id"].astype(int).astype(str)
    s = rows.dataset.eq("saylor2018")
    rows.loc[s, "block"] = "S"+rows.loc[s, "source_row"].map(scan).astype(int).astype(str)
    keys = ["block", "ebeam", *SETTING]
    rows["exact"] = rows.groupby(keys).ngroup().add(1).map("K{:03d}".format)
    if rows.exact.nunique() != 110 or rows.block.nunique() != 40:
        raise ValueError("Check the source tables and scan boundaries")
    return rows


def setting_influence():
    """Compare the cost of a common curve with the signed ratio gap after omissions."""
    data = revised_scales(normalization_sample(), georges=GEORGES_PRIORS[GEORGES_A])
    rows = setting_rows(data)
    grid = HALL_GRID[1:3]  # .30 and .50
    kelly = ff_values(*input_forms(grid, "Kelly"))[2]

    def fit(sample, label):
        best, _ = hall_solver(sample)(sample.cross_section.to_numpy(), label)
        e, m = SHAPE_MODELS[FF_MODEL][0](-grid, *best.x)
        ratio = 100*(MU_P*e/m/kelly-1)
        # Removing Georges leaves Hall A below .50. Suppress extrapolations.
        ratio[(grid < sample.t_abs.min()) | (grid > sample.t_abs.max())] = np.nan
        return 2*best.cost, ratio, pd.Series(best.fun[:len(sample)], index=sample.index)

    def compare(joint, clas, hall):
        chi_j, r_j, _ = joint
        chi_c, r_c, _ = clas
        chi_h, r_h, _ = hall
        cost = chi_j-chi_c-chi_h
        if cost < -1e-6:
            raise FitFailure("Common curve beat independent fits")
        gap = r_c-r_h
        return dict(cost=cost, gap30=gap[0], gap50=gap[1], joint30=r_j[0], joint50=r_j[1],
                    clas50=r_c[1], hall50=r_h[1])

    clas_data = data[data.dataset.isin(CLAS_DATA)]
    hall_data = data.drop(clas_data.index)
    hall = fit(hall_data, "Hall A")
    results, baselines = [], {}
    for name, pool in [("Full", data), ("Without Saylor", data[data.dataset != "saylor2018"])]:
        clas = fit(pool.drop(hall_data.index), name+" CLAS")
        joint = fit(pool, name)
        base = compare(joint, clas, hall)
        baselines[name] = pool, clas, base
        results.append(dict(selection=name, side="Both", level="baseline", omitted="none", n=0, **base))
        if name == "Full":
            # Separate measured-row residuals from the appended scale penalties.
            rows["joint_residual"] = joint[2]
            rows["separate_residual"] = pd.concat([clas[2], hall[2]])
            rows["direct"] = rows.joint_residual**2-rows.separate_residual**2

    def omit(level, label, group):
        # Refit only the affected side and the common curve. The same reduced
        # Hall A fit applies on both sides of the Saylor comparison.
        saylor = group.dataset.eq("saylor2018").all()
        arm = clas_data if saylor else hall_data
        separate = fit(arm.drop(group.index), label)
        exact = group.iloc[0][["block", "ebeam", *SETTING]].to_dict() if level == "exact" else {}
        for name, (pool, clas, base) in baselines.items():
            if saylor and name != "Full":
                continue
            both = fit(pool.drop(group.index), name+" "+label)
            after = compare(both, separate, hall) if saylor else compare(both, clas, separate)
            drops = {"drop_"+k: base[k]-after[k] for k in ("cost", "gap30", "gap50", "joint50")}
            results.append(dict(selection=name, side="Saylor" if saylor else "Hall A", level=level,
                                omitted=label, n=len(group), t_min=group.t_abs.min(), t_max=group.t_abs.max(),
                                **after, **drops, **exact))
            if name == "Full":
                score = drops["drop_cost"]
        return score

    for _, subset in rows.groupby(rows.dataset.eq("saylor2018")):
        for key, group in subset.groupby("dataset"):
            omit("dataset_B", key, group)
        for level in ("exact", "block"):
            scores = {key: omit(level, key, group) for key, group in subset.groupby(level)}
            # Freeze Full rankings. Refit unions directly because shifts do not add.
            ranked = sorted(scores, key=scores.get, reverse=True)
            for count in (2, 3, 5):
                labels = ranked[:count]
                omit(level+"_union", " ".join(labels), subset[subset[level].isin(labels)])

    folder = OUTPUT/"combined"
    table = pd.DataFrame(results)
    cols = ["dataset", "block", "exact", "setting", "source_row", "source_line", "ebeam", *SETTING,
            "phi_trento_deg", "cross_section", "joint_residual", "separate_residual", "direct"]
    rows[cols].to_csv(folder/"setting_rows.csv", index=False)
    table.to_csv(folder/"setting_influence.csv", index=False)
    plot_setting_influence(table)


def plot_setting_influence(table):
    fig, axes = panels(2, 2, "Which settings pull CLAS and Hall A apart?",
                       "Each point omits one group. Right of zero, the cost of a common curve falls. Above zero, the ratio gap narrows.")
    fig.set_size_inches(13, 9)
    fig.subplots_adjust(top=.78, bottom=.10, wspace=.15, hspace=.33)
    colors = {"S": BLUE, "D": TEAL, "G": ORANGE}
    full = table[table.selection == "Full"]
    for pair, level in zip(axes, ("exact", "block")):
        for ax, side in zip(pair, ("Saylor", "Hall A")):
            groups = full[(full.level == level) & (full.side == side)]
            ax.axhline(0, color="#8395a1", lw=1)
            ax.axvline(0, color="#8395a1", lw=1)
            for g in groups.itertuples():
                block = g.block if level == "exact" else g.omitted
                x, y = g.drop_cost, g.drop_gap50
                ax.scatter(x, y, s=44, color=colors[block[0]], edgecolor="white", lw=.6, alpha=.85)
                if abs(x) > 6 or abs(y) > 3:
                    text = f"{block} · {g.t_min:.3f}" if level == "exact" else block
                    dx = -6 if x > 11 else 6
                    dy = -21 if level == "exact" and 0 < y < 1 else 4
                    ax.annotate(text, (x, y), (dx, dy), textcoords="offset points",
                                ha="right" if dx < 0 else "left", fontsize=9)
            unit = "exact settings" if level == "exact" else ("scans" if side == "Saylor" else "blocks")
            ax.set(title=f"{side} Case B   /   {len(groups)} {unit}", xlim=(-10, 18), ylim=(-7.4, 8.6))
        pair[0].set_ylabel("Decrease in gap (pp of Kelly)")
    for ax in axes[1]:
        ax.set_xlabel(r"Decrease in common-fit cost  $T$  ($\Delta\chi^2$)")
    fig.text(.09, .835, r"S = Saylor scan     D = Defurne table     G = Georges setting     •     Top labels include $|t|$ in GeV$^2$. Gap evaluated at 0.50 GeV$^2$.",
             color="#41576a", fontsize=10)
    save(fig, "setting_influence.png", "combined")


def local_solver(data, u, v, *, report_edge=False):
    """Fit squared ratios to Kelly in a narrow band, keeping measured weights fixed."""
    in_band = np.abs(data.t_abs.to_numpy()-u) <= .05+1e-12
    clas = data.dataset.isin(CLAS_DATA).to_numpy()

    def projection(mask):
        sample = data[mask]
        errors = error_model(sample, .05)
        weights = np.column_stack([sample.bh_wE*sample.GE_kelly**2, sample.bh_wM*sample.GM_kelly**2])

        def solve(y):
            obs = y[mask]
            fit = least_squares(lambda q: scale_residuals(obs, weights@q, *errors), [1., 1.],
                                bounds=(0., np.inf), ftol=1e-13)
            edge = fit.x.min() < 1e-8
            if not fit.success or (edge and not report_edge):
                raise FitFailure(f"Band fit at {u}")
            value = 100*(v @ (np.sqrt(fit.x)-1))
            return (value, edge) if report_edge else value
        return solve, weights, errors

    joint, weights, errors = projection(in_band)
    left = projection(in_band & clas)[0]
    right = projection(in_band & ~clas)[0]
    bh = data.bh_kelly.to_numpy()[in_band]
    jac = np.column_stack([scale_residuals(bh+w, bh, *errors) for w in weights.T])
    axis = np.linalg.eigh(jac.T@jac)[1][:, -1]
    def gap(y):
        b, a = left(y), right(y)
        if report_edge:
            return b[0]-a[0], b[1] or a[1]
        return b-a
    return joint, gap, axis[0]/axis.sum()


def local_projection(data, u, v):
    joint, gap, electric = local_solver(data, u, v)
    y = data.cross_section.to_numpy()
    return dict(band_electric=electric, band_estimate=joint(y), gap_band=gap(y))


def axis_interval(profile, u, v, ref, center, width):
    """Profile a fixed linear combination of fractional shifts from Kelly, in percent."""
    value = 100*(v @ (center/ref-1))

    def objective(z):
        a, b = v/ref
        return profile(u, linear=(a, b, z/100+v.sum()))-1

    lo, hi = [brentq(objective, value, value+sign*3*width) for sign in (-1, 1)]
    return dict(estimate=value, lower=lo, upper=hi)


def form_directions():
    """Freeze two fractional Sachs axes on noiseless Kelly before comparing halls."""
    folder = OUTPUT/"combined"
    data = revised_scales(normalization_sample(), georges=GEORGES_PRIORS[GEORGES_A])
    grid = HALL_GRID[:3]
    ref = np.array(kelly_proton(-grid))
    solve = hall_solver(data)
    expected, _ = solve(data.bh_kelly.to_numpy(), "Kelly directions")
    cov = np.linalg.inv(expected.jac.T @ expected.jac)
    _, errors, rho = curve_errors(FF_MODEL, grid, expected.x, cov)
    e, m = 100*errors[:2]/ref
    matrices = np.array([[e**2, rho*e*m], [rho*e*m, m**2]]).transpose(2, 0, 1)
    variances, vectors = np.linalg.eigh(matrices)
    # Small eigenvalue first. Choose positive electric sign and unit L1 norm.
    axes = vectors.transpose(0, 2, 1)
    norm = np.abs(axes).sum(axis=2)
    axes *= (np.sign(axes[:, :, 0])/norm)[:, :, None]
    if (axes[:, 0] <= 0).any() or (variances <= 0).any():
        raise FitFailure("Check the directions and Kelly covariance")

    # Refit the data at each constrained projection, including the scale pulls.
    y = data.cross_section.to_numpy()
    best, _ = solve(y, "Full data")
    profile, _ = make_profile(data, y, best.x)
    center = np.array(SHAPE_MODELS[FF_MODEL][0](-grid, *best.x))
    rows = []
    for i, u in enumerate(grid):
        for j, name in enumerate(["tight", "wide"]):
            v = axes[i, j]
            width = np.sqrt(variances[i, j])/norm[i, j]
            limits = axis_interval(profile, u, v, ref[:, i], center[:, i], width)
            band = local_projection(data, u, v) if j == 0 else {}
            rows.append(dict(t_abs=u, direction=name, electric=v[0], magnetic=v[1],
                             expected_width=width, **limits, **band))

    def project(values):
        return 100*np.einsum("uij,...ju->...ui", axes, values/ref-1)

    # Evaluate identical axes in every paired Step 62 experiment. Align on IDs.
    panel = pd.read_csv(folder/"hall_fits.csv", float_precision="round_trip")

    def series(label):
        group = panel[panel["sample"] == label].set_index(["source", "replica"], verify_integrity=True).sort_index()
        ge, gm = fitted_forms(group, FF_MODEL, grid).transpose(1, 0, 2)
        return group.index, project(np.stack([ge, MU_P*gm], axis=1))

    index, hall = series("Hall A")
    table = pd.DataFrame(rows)
    for label, key in [("Full", "full"), ("CLAS", "gap"), ("CLAS without Saylor", "gap_no_saylor")]:
        ids, values = series(label)
        pd.testing.assert_index_equal(index, ids)
        if key != "full":
            values -= hall
        observed = values[index.get_loc(("data", -1))]
        if key == "full":
            np.testing.assert_allclose(observed.ravel(), table.estimate, atol=1e-5)
        else:
            table[key] = observed.ravel()
        for source in ["BH", "KM15", "GK16"]:
            positions = index.get_indexer([(source, i) for i in range(200)])
            if (positions < 0).any():
                raise ValueError(f"Incomplete {source} replicas")
            sims = values[positions]
            prefix = key+"_"+source
            table[prefix+"_mean"] = sims.mean(axis=0).ravel()
            table[prefix+"_sd"] = sims.std(axis=0).ravel()
            table[prefix+"_abs_ge"] = (abs(sims) >= abs(observed)).sum(axis=0).ravel()

    # Change family or transfer support separately. Keep the Full axes fixed.
    samples = dict(influence_samples(data))

    def estimate(key, model=FF_MODEL):
        values = measured_curves(samples[key], model, grid)[0]
        return project(values[:2]).ravel()

    alt = "IP2/IP2"
    table["alternative"] = estimate("Full", alt)
    table["gap_alternative"] = estimate("CLAS", alt)-estimate("Hall A", alt)
    table["gap_shared"] = estimate("CLAS B shared 0.05")-estimate("Hall A B shared 0.05")
    table.to_csv(folder/"form_directions.csv", index=False)
    plot_directions(table)


def plot_directions(table):
    fig, axes = panels(1, 2, "Which combinations agree across halls?",
                       "The same axes are used for all fits. Each point is a CLAS minus Hall A difference relative to Kelly.")
    fig.set_size_inches(12.5, 6)
    fig.subplots_adjust(top=.74, bottom=.17, wspace=.24)
    for ax, name in zip(axes, ["tight", "wide"]):
        g = table[table.direction == name]
        ax.axhline(0, color="#8395a1", lw=1)
        for key, label, style, color in [
                ("gap", "IP2/CF2", "o-", BLUE), ("gap_no_saylor", "Without Saylor", "s--", ORANGE),
                ("gap_alternative", "IP2/IP2", "^:", TEAL), ("gap_shared", "Shared Case B bands", "D-.", "#785796")]:
            ax.plot(g.t_abs, g[key], style, label=label, color=color)
        ax.set(xticks=g.t_abs, xlabel=LABEL["t_abs"], ylim=(-2, 42),
               title="Tight direction   /   sum" if name == "tight" else "Wide direction   /   contrast")
    axes[0].set_ylabel("Difference (percentage points)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, .865),
               ncol=4, frameon=False)
    save(fig, "form_directions.png", "combined")


def reduced_replicas(sample, draws, keep):
    """Use exactly the Step 60 fluctuations on the surviving rows."""
    frames = []
    for ch in PRIMARY:
        solve = scale_problem(sample, ch, GEORGES_A, replicas=True)
        for source, y in draws.items():
            frames.append(kelly_fits(solve, y[:, keep], source)[0])
    return pd.concat(frames, ignore_index=True)


def draft_sensitivity(samples, radii, bands):
    """Pair both sources and samples by replica ID. Curve units are percent of Kelly."""
    keys = [("rE", np.nan), ("rM", np.nan)] + list(product(OBSERVABLES, PROFILE_GRID))
    ref = ff_values(*input_forms(PROFILE_GRID, "Kelly"))
    truth = np.r_[KELLY_RADII, np.zeros(ref.size)]
    values, measured = {}, {}
    for label, panel in samples.items():
        r = radii[radii["sample"] == label].set_index("channel")
        f = bands[bands["sample"] == label].pivot(index="observable", columns="t_abs", values="estimate")
        ff = f.loc[list(OBSERVABLES), PROFILE_GRID].to_numpy()
        measured[label] = np.r_[r.loc[list("EM"), "radius_fm"], 100*(ff/ref-1).ravel()]
        for source, group in panel.groupby("source"):
            pair = group.pivot(index="replica", columns="channel", values="radius_fm")
            np.testing.assert_array_equal(pair.index, np.arange(200))
            magnetic = group[group.channel == "M"].sort_values("replica")
            ff = ff_values(*fitted_forms(magnetic, FF_MODEL, PROFILE_GRID).transpose(1, 0, 2))
            values[label, source] = np.c_[pair[["E", "M"]], 100*(ff/ref-1).reshape(200, -1)]

    # Full and Without Lee share experiments. Never add their uncertainties in quadrature.
    measured["Lee shift"] = measured["Full"]-measured["Without Lee"]
    for source in ("BH", "KM15", "GK16"):
        values["Lee shift", source] = values["Full", source]-values["Without Lee", source]
    rows = []
    for (label, source), results in values.items():
        if not np.isfinite(results).all():
            raise FitFailure("Invalid or incomplete paired results")
        for j, (obs, u) in enumerate(keys):
            y, observed = results[:, j], measured[label][j]
            ref_value = 0. if label == "Lee shift" else truth[j]
            rows.append(dict(sample=label, source=source, observable=obs, t_abs=u,
                             unit="fm" if j < 2 else "pp", observed=observed, reference=ref_value,
                             mean=y.mean(), sd=y.std(ddof=1), rmse=np.sqrt(np.mean((y-ref_value)**2)),
                             abs_ge=np.sum(abs(y-ref_value) >= abs(observed-ref_value)),
                             **paired_shift(y, values[label, "BH"][:, j])))
    return pd.DataFrame(rows)


def draft_profiles(sample, p, cov, axes):
    """Refit on the Step 65 axes even when Lee is absent. The axes stay fixed."""
    bands, loops = trace_profiles(sample, p, cov)
    kelly = ff_values(*input_forms(FF_GRID, "Kelly"))
    bands["kelly"] = kelly.T.ravel()
    bands["offset_pct"] = 100*(bands.estimate/bands.kelly-1)
    profile, _ = make_profile(sample, sample.cross_section.to_numpy(), p)
    rows = []
    for row in axes.itertuples():
        ref = bands[bands.t_abs == row.t_abs].set_index("observable").loc[["GE", "GM"]]
        v = np.array([row.electric, row.magnetic])
        limits = axis_interval(profile, row.t_abs, v, ref.kelly.to_numpy(),
                               ref.estimate.to_numpy(), row.expected_width)
        if len(sample) == 1152:
            np.testing.assert_allclose(list(limits.values()), [row.estimate, row.lower, row.upper], atol=1e-4)
        rows.append(dict(t_abs=row.t_abs, direction=row.direction, electric=v[0], magnetic=v[1], **limits))
    return bands, loops, pd.DataFrame(rows)


def synthetic_lee_shift(full, reduced, radii):
    """Count paired exceedances and distinct noise IDs across the original 144 truths."""
    def grid(panel):
        rows = panel[panel.rE_true_fm.isin(WIDE_RADII)]
        return rows.set_index(ENVELOPE_KEYS + ["channel", "replica"]).radius_fm.sort_index()

    delta = grid(full)-grid(reduced)
    if not np.isfinite(delta).all() or len(delta) != 2*144*200:
        raise ValueError("Mismatched synthetic pairs")
    table = radii.pivot(index="channel", columns="sample", values="radius_fm")
    rows = []
    for ch, observed in (table.Full-table["Without Lee"]).items():
        y = delta.xs(ch, level="channel").unstack("replica")
        hit = y.abs() >= abs(observed)
        rows.append(dict(channel=ch, observed_fm=observed, mean_fm=y.to_numpy().mean(),
                         abs_ge=hit.to_numpy().sum(), pairs=y.size, ids_ge=hit.any().sum(),
                         ids=y.shape[1], worst_cell_n=hit.sum(axis=1).max()))
    return pd.DataFrame(rows)


def draft_tables():
    """One result per sample and estimator. Only IP2/CF2 supplies finite-transfer curves."""
    folder = OUTPUT/"combined"
    data, _, draws, _ = contamination_inputs()
    axes = pd.read_csv(folder/"form_directions.csv", float_precision="round_trip")
    fits, scales, calibration, profiles, stress = [], [], [], [], {}
    full_panel = pd.read_csv(folder/"radius_calibration_draws.csv.gz", float_precision="round_trip")
    for label in ("Full", "Without Lee"):
        omit = label == "Without Lee"
        keep = ~data.dataset.eq("lee2026").to_numpy() if omit else np.ones(len(data), bool)
        sample = data[keep]
        if len(sample) != (899 if omit else 1152):
            raise ValueError("Review the frozen KM15 selection")
        if omit:
            reduced_panel = calibration_draws(data, omit_lee=True)
            panel = reduced_panel
            stress[label] = reduced_replicas(sample, draws, keep)
        else:
            panel = full_panel
            stress[label] = pd.read_csv(folder/"contamination_replicas.csv", float_precision="round_trip")
        for ch, model in PRIMARY.items():
            solve = scale_problem(sample, ch, GEORGES_A, replicas=True, keep_pulls=True)
            row, p, cov = solve(sample.cross_section.to_numpy())
            _, scores = radius_trials(panel, ch, None, row, omit_lee=omit)
            calibration.append(scores.assign(sample=label))
            key = dict(sample=label, channel=ch, model=model)
            names = SHAPE_MODELS[model][2]
            fits.append(dict(**key, n=len(sample), chi2=row["chi2"], ndf=len(sample)-len(p),
                             **dict(zip(names, p)), **covariance_fields(names, cov)))
            for name, block in sample.groupby("dataset"):
                pull, width = row["pull_"+name], block.norm_fraction.iloc[0]
                scales.append(dict(**key, dataset=name, n=len(block), width=width, pull=pull, scale=1+pull*width))
            if model == FF_MODEL:
                profiles.append([df.assign(sample=label) for df in draft_profiles(sample, p, cov, axes)])

    bands, loops, directions = [pd.concat(frames, ignore_index=True) for frames in zip(*profiles)]
    scores = pd.concat(calibration, ignore_index=True)
    limits = scores.query("method == 'Studentized' and split == 'Grid'")
    params = pd.DataFrame(fits)
    columns = ["sample", "channel", "radius_fm", "local_fm", "minus_fm", "plus_fm", "lower_fm", "upper_fm"]
    radii = params[["sample", "channel", "model", "n", "chi2", "ndf"]].merge(
        limits[columns], on=["sample", "channel"], validate="one_to_one")
    return dict(radii=radii, fit_parameters=params, normalizations=pd.DataFrame(scales),
                calibration=scores, form_profiles=bands, form_contours=loops, directions=directions,
                synthetic_lee=synthetic_lee_shift(full_panel, reduced_panel, radii),
                sensitivity=draft_sensitivity(stress, radii, bands))


def plot_draft(folder, bands, loops):
    styles = {"Full": BLUE, "Without Lee": ORANGE}
    fig, axes = panels(2, 3, "What changes when Lee is included?",
                       "IP2/CF2   •   Shading shows pointwise Δχ² ≤ 1. Lower panels use a common Kelly reference.")
    fig.set_size_inches(13, 8)
    fig.subplots_adjust(top=.76, wspace=.24, hspace=.26)
    for (ax, rel), obs, title in zip(axes.T, OBSERVABLES, (r"$G_E$", r"$G_M/\mu_p$", r"$\mu_p G_E/G_M$")):
        norm = MU_P if obs == "GM" else 1.
        for label, color in styles.items():
            part = bands[(bands.observable == obs) & (bands["sample"] == label)]
            x, y, lo, hi, ref = part[["t_abs", "estimate", "lower", "upper", "kelly"]].to_numpy().T
            for a, scale, offset in [(ax, 1/norm, 0), (rel, 100/ref, -100)]:
                a.fill_between(x, scale*lo+offset, scale*hi+offset, color=color, alpha=.17)
                a.plot(x, scale*y+offset, color=color, label=label)
        ax.plot(x, ref/norm, "--", color="#46525c", label="Kelly")
        ax.set(title=title, ylim=(0, .8) if obs != "ratio" else (.8, 2.2))
        rel.axhline(0, ls="--", color="#46525c")
        rel.set(xlabel=LABEL["t_abs"], ylim=(-52, 52) if obs != "ratio" else (-15, 140))
    axes[1, 0].set_ylabel("Difference from Kelly (%)")
    fig.legend(*ax.get_legend_handles_labels(), loc="center", bbox_to_anchor=(.5, .825), ncol=3, frameon=False)
    save(fig, "form_profiles.png", folder)

    fig, axes = panels(2, 3, "Joint profiles of the electric and magnetic form factors",
                       "Blue includes Lee. Orange omits Lee. Solid and dashed curves enclose nominal 68.27% and 95% regions.")
    fig.set_size_inches(12, 9)
    fig.subplots_adjust(top=.79, wspace=.16, hspace=.35)
    for ax, u in zip(axes.flat, PROFILE_GRID):
        centers = bands[bands.t_abs == u].pivot(index="sample", columns="observable", values="estimate")
        ref = centers.loc["Full", ["GE", "GM"]].to_numpy()
        # Use one origin for both samples. Widen the view only at high transfer.
        limit = 7 if u <= .30 else 12 if u == .50 else 22 if u == .70 else 35
        for label, color in styles.items():
            group = loops[(loops.t_abs == u) & (loops["sample"] == label)]
            for level, ring in group.groupby("level"):
                xy = 100*(ring[["GE", "GM"]].to_numpy()/ref-1)
                if abs(xy).max() >= limit:
                    raise ValueError(f"Contour clipped at {u}")
                ax.plot(*np.vstack([xy, xy[0]]).T, "-" if level < .9 else "--", color=color, lw=1.6)
            ax.scatter(*(100*(centers.loc[label, ["GE", "GM"]].to_numpy()/ref-1)), color=color, s=16)
        ax.set(title=rf"$|t|={u:.3f}$ GeV²", aspect="equal", xlim=(-limit, limit), ylim=(-limit, limit))
    for ax in axes[1]:
        ax.set_xlabel(r"$G_E$ relative to Full (%)")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$G_M$ relative to Full (%)")
    save(fig, "form_contours.png", folder)


def freeze_draft():
    """Publish only a complete snapshot. Never overwrite a prior freeze."""
    import json
    import platform
    from tempfile import TemporaryDirectory

    folder = OUTPUT/"combined"
    target = folder/"draft_v1"
    if target.exists():
        raise FileExistsError(f"Preserve or move {target} before rebuilding")
    inputs = [OUTPUT/k/"data.csv" for k in NORM] + [
        folder/name for name in ("gk16_points.csv", "radius_calibration_draws.csv.gz",
                                 "contamination_replicas.csv", "form_directions.csv")]

    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    script_hash = digest(Path(__file__))
    hashes = {str(path.relative_to(OUTPUT)): digest(path) for path in inputs}
    tables = draft_tables()
    if script_hash != digest(Path(__file__)) or any(digest(OUTPUT/f) != h for f, h in hashes.items()):
        raise RuntimeError("An input or the analysis code changed during the run")
    with TemporaryDirectory(dir=folder) as tmp:
        stage = Path(tmp)
        for name, table in tables.items():
            table.to_csv(stage/f"{name}.csv", index=False)
        plot_draft(stage, tables["form_profiles"], tables["form_contours"])
        manifest = dict(step=80, prescription="Georges four bins plus 3%", script_sha256=script_hash,
                        python=platform.python_version(), packages={k: version(k) for k in
                        ("numpy", "pandas", "scipy", "matplotlib", "gepard", "iminuit")},
                        inputs=hashes, outputs={f.name: digest(f) for f in sorted(stage.iterdir())})
        (stage/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
        stage.rename(target)
    print(tables["radii"].to_string(index=False))


def scan_search(source):
    """Rank single-scan drops in T, then refit the two leaders together."""
    data, _, draws, _ = contamination_inputs()
    samples = setting_rows(data)
    scans = samples[samples.dataset == "saylor2018"].groupby("block").groups
    if len(scans) != 26:
        raise ValueError("Check Saylor scan boundaries")
    clas = data[data.dataset.isin(CLAS_DATA)]
    grid = HALL_GRID[1:3]
    kelly = ff_values(*input_forms(grid, "Kelly"))[2]
    evaluate = SHAPE_MODELS[FF_MODEL][0]

    # Prepare the two affected fits once per mask. Hall A cancels in both
    # differences, including the change in the signed CLAS minus Hall A gap.
    def prepare(labels):
        drop = [i for key in labels for i in scans[key]]
        fits = []
        for arm in (data, clas):
            sample = arm.drop(drop)
            fits.append((hall_solver(sample), data.index.get_indexer(sample.index)))
        return fits

    def measure(fits, y, label):
        (joint, j), (separate, c) = fits
        full, _ = joint(y[j], label)
        left, _ = separate(y[c], label)
        e, m = evaluate(-grid, *left.x)
        return np.r_[2*(full.cost-left.cost), 100*MU_P*e/m/kelly]

    baseline = prepare([])
    singles = {key: prepare([key]) for key in scans}
    pairs = {}
    experiments = draws[source] if source != "data" else [data.cross_section.to_numpy()]
    records = []
    for i, y in enumerate(experiments):
        label = f"{source} draw {i}"
        ref = measure(baseline, y, label)
        changes = {key: ref-measure(fits, y, label+" "+key) for key, fits in singles.items()}
        # Preserve the Step 63 signed ranking. Never use the ratio to choose the pair.
        ranked = sorted(changes, key=lambda k: -changes[k][0])
        one, two = ranked[:2]
        pair = tuple(sorted((one, two)))
        if pair not in pairs:
            pairs[pair] = prepare(pair)
        cost, g30, g50 = ref-measure(pairs[pair], y, label+" pair")
        records.append(dict(source=source, replica=i if source != "data" else -1,
                            first=one, second=two, n=len(scans[one])+len(scans[two]),
                            drop_cost=cost, drop_gap30=g30, drop_gap50=g50,
                            **{k: v[0] for k, v in changes.items()}))
        if (i+1) % 50 == 0:
            print(source, i+1, "complete", flush=True)
    return pd.DataFrame(records)


def scan_replicas():
    """Repeat the entire Step 63 scan ranking inside each paired experiment."""
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(scan_search, ["data", "BH", "KM15", "GK16"]))
    summarize_scans(pd.concat(results, ignore_index=True))


def summarize_scans(table):
    observed = table.iloc[0]
    keys = ["drop_cost", "drop_gap30", "drop_gap50"]
    scans = sorted(table.filter(regex=r"^S\d+$").columns, key=lambda k: int(k[1:]))
    if len(scans) != 26 or observed.source != "data":
        raise ValueError("Check scan results")
    fig, (left, right) = panels(1, 2, "How much do the two leading Saylor scans change the fit?",
                               "Each replica ranks 26 scans by the cost decrease, then omits both leaders together.")
    fig.set_size_inches(13, 7)
    fig.subplots_adjust(wspace=.24, bottom=.14)
    left.scatter(observed.drop_cost, observed.drop_gap50, marker="*", color="#142f48", s=190, label="Data")
    for source, color in zip(["BH", "KM15", "GK16"], [BLUE, ORANGE, TEAL]):
        g = table[table.source == source]
        np.testing.assert_array_equal(g.replica, np.arange(200))
        if not np.isfinite(g[keys+scans]).all().all() or (g["first"] == g["second"]).any():
            raise FitFailure(source)
        hits = g[keys].ge(observed[keys].astype(float))
        print(source, "upper tails", hits.sum().to_dict(), "both", (hits.drop_cost & hits.drop_gap50).sum())
        left.scatter(g.drop_cost, g.drop_gap50, s=13, alpha=.55, color=color, label=source)
        counts = pd.concat([g["first"], g["second"]]).value_counts().reindex(scans, fill_value=0)
        right.plot(np.arange(len(scans)), counts/2, "o-", ms=4, lw=1.3, color=color)
    for k in (observed["first"], observed["second"]):
        i = scans.index(k)
        right.axvspan(i-.48, i+.48, color="#142f48", alpha=.12)
    left.axhline(0, lw=.8, color="#8395a1")
    left.legend(frameon=False)
    left.set(xlabel=r"Decrease in common-fit cost $T$", ylabel="Decrease in ratio gap at 0.50 GeV² (pp of Kelly)")
    right.set(xlabel="Saylor scan  •  shading marks the data pair", ylabel="Selected in top two (% of replicas)",
              xticks=np.arange(len(scans)), xticklabels=[s[1:] for s in scans], ylim=(0, 50))
    right.tick_params(axis="x", labelrotation=90, labelsize=9)
    table.to_csv(OUTPUT/"combined"/"scan_replicas.csv", index=False)
    save(fig, "scan_replicas.png", "combined")


def projected_stats(path, folder):
    """Read Alvarado v9 supplemental tables from pdftotext -layout output."""
    def read(text, expected):
        rows = []
        for line in text.splitlines():
            if line.startswith("0."):
                x, xb, q, qb, t, tb, phi, a, err, _ = line.split()
                # Only the spelling of the last xB upper edge varies in v9.
                low = -float(tb.split(",")[1][:-1])
                rows.append((xb.replace(".6}", ".60"), qb, int(float(phi)//22.5), low,
                             float(x), float(q), float(t), float(phi), float(a), float(err)))
        frame = pd.DataFrame(rows, columns=[*keys, "low", "xB", "Q2", "t", "phi", "bsa", "err"])
        if len(frame) != expected or frame.duplicated(keys+["low"]).any():
            raise ValueError("Check supplemental version, table layout and angular slots")
        # Effective inverse sqrt(count) under balanced helicities. Background
        # subtraction and dilution mean this is a precision proxy only.
        d = frame[frame.err > 0].copy()
        d["proxy"] = .86*d.err/np.sqrt(1-(.86*d.bsa)**2)
        if not np.isfinite(d.proxy).all():
            raise ValueError("Invalid helicity variance")
        return d

    keys = ["xb", "qb", "slot"]
    first, second = path.read_text().split("TABLE I: Summary")[1].split("TABLE II: Summary")
    inclusive, tagged = read(first, 1464), read(second, 1291)
    # Match the mean in the 10.6 GeV review draft. Both reference and
    # projection are full exposure, so no further sqrt(2) gain applies.
    high_mean = tagged.loc[tagged.low >= .25, "proxy"].mean()
    factor = .104/high_mean
    low = inclusive[inclusive.low < .12].copy()
    for name, ref in [("untagged", inclusive), ("tagged", tagged)]:
        high = ref[ref.low == .25].set_index(keys).proxy
        low[name] = low.proxy/low.join(high.rename("anchor"), on=keys).anchor
    low = low.assign(stat_frac=factor*low.proxy, dataset="future", ebeam=10.604,
                     phi_bmk_rad=np.pi-np.deg2rad(low.phi), t_abs=-low.t)
    if len(low) != 459 or (low.t_abs >= .110).any():
        raise ValueError("Recheck v9 low-transfer means")
    low = low.join(predict_measured(low))
    low["selected"] = (1-low.bh_kelly/low.km15_ep).abs() <= .05
    stats = []
    for name, rows in [("all", low), ("KM15", low[low.selected])]:
        for edge, g in rows.groupby("low"):
            stats.append(dict(sample=name, lower=edge, n=len(g), matched=g.tagged.count(),
                              no_proton_ratio=g.untagged.median(), tagged_ratio=g.tagged.median(),
                              med_stat=g.stat_frac.median(), mean_stat=g.stat_frac.mean()))
    pd.DataFrame(stats).to_csv(folder/"projected_stats.csv", index=False)
    return low[low.selected].copy()


def pilot_centers(path):
    """Design illustration only. Use bin centers, never BSA values or their errors."""
    bins = pd.read_csv(path)
    bins = bins.assign(xB=bins.xBavg, Q2=bins.Q2avg, t=-bins.t_abs_avg, ebeam=10.604)
    low = bins[bins.t_abs_avg < .11]
    y = low.Q2/(2*MP*low.ebeam*low.xB)
    physical = (low.t <= forward_t(low.xB, low.Q2, MP)) & (1-y-low.Q2/(4*low.ebeam**2) > 0)
    parts = []
    for _, group in low[physical].groupby(["xB", "Q2", "t"]):
        row = group.iloc[0]
        pred = predict_setting(row, np.pi-np.deg2rad(group.phiavg.to_numpy()))
        parts.append(pred.assign(t=row.t))
    extra = pd.concat(parts, ignore_index=True)
    extra = extra[(1-extra.bh_kelly/extra.km15_ep).abs() <= .05].copy()
    print("Low-transfer centers, physical, selected", len(low), physical.sum(), len(extra))
    print(extra.groupby("t").size())

    return extra.assign(stat_frac=.05)


def low_t_pilot(path, *, average=False):
    """Compare the original center design or the v9 statistics projection with the same old draws."""
    folder = OUTPUT/"combined"
    if average:
        folder /= "average"
    centers = path.suffix == ".csv"
    extra = pilot_centers(path) if centers else projected_stats(path, folder)
    data, _, draws, _ = contamination_inputs()
    rng = np.random.default_rng(6401)
    fluctuations = rng.standard_normal((200, len(extra)))
    scale = rng.standard_normal((200, 1))
    rows = []
    # Same noisy world data and same extra-bin fluctuations at every scale width.
    designs = [(None, 0.), (.01, 0.), (.03, 0.), (.05, 0.)] if centers else [(None, 0.), (.03, 0.), (.03, .056)]
    for width, ptp in designs:
        sample = data
        if width is not None:
            diagonal = np.hypot(extra.stat_frac.to_numpy(), ptp)
            noise = (diagonal*extra.bh_kelly.to_numpy())*fluctuations
            future = extra.assign(dataset="future", cross_section=extra.bh_kelly, norm_fraction=width,
                                  sys_error=width*extra.bh_kelly, total_error=np.hypot(diagonal, width)*extra.bh_kelly)
            sample = pd.concat([data, future], ignore_index=True)
        for ch, truth in zip("EM", KELLY_RADII):
            # Preserve prescription A above and the independent new normalization.
            solve = scale_problem(sample, ch, "pilot", replicas=True)
            if average and ch == "E":
                pair = electric_pair(sample)
            for source, signal in [("BH", extra.bh_kelly), ("KM15", extra.km15_ep)]:
                targets = draws[source]
                if width is not None:
                    targets = np.column_stack([targets, (1+width*scale)*signal.to_numpy()+noise])
                if average and ch == "E":
                    radii = (pair(y).mean() for y in targets)
                else:
                    radii = (fit["radius_fm"] for fit, _, _ in scale_fits(solve, targets, source))
                for k, radius in enumerate(radii):
                    rows.append(dict(source=source, channel=ch, replica=k, added=len(sample)-len(data),
                                     scale=width, error_fm=radius-truth))
                    if not centers:
                        rows[-1]["point_systematic"] = ptp
    filename = "low_t_pilot.csv" if centers else "projected_radii.csv"
    pd.DataFrame(rows).to_csv(folder/filename, index=False)


def normalization_replicas():
    """Cross two possible Georges covariances with the same five fitting rules."""
    data = normalization_sample()
    bh = data.bh_kelly.to_numpy()
    targets, shifts = {}, {}
    for source, width in GEORGES_PRIORS.items():
        # Reset the seed so only the split of the Georges variance changes.
        sample = revised_scales(data, georges=width)
        noise, scales, shifts[source] = replica_noise(sample, 200, seed=5801)
        targets[source] = bh*scales + noise
    pd.testing.assert_frame_equal(*shifts.values())
    draws = list(targets.values())
    other = data.dataset.ne("georges2022").to_numpy()
    np.testing.assert_array_equal(draws[0][:, other], draws[1][:, other])

    # Both free-scale controls start from A, even when generating at 3%.
    # The fit must never use knowledge of the generating covariance.
    baseline = revised_scales(data, georges=GEORGES_PRIORS[GEORGES_A])
    modes = ("nominal", *GEORGES_PRIORS, "common", "free experiments")
    rows, scores = [], []
    for ch, radius in zip("EM", KELLY_RADII):
        for mode in modes:
            sample = baseline if mode in ("common", "free experiments") else data
            solve = scale_problem(sample, ch, mode, replicas=True)
            noiseless, _, _ = solve(bh)
            measured, _, _ = solve(sample.cross_section.to_numpy())
            # A known-truth diagnostic only. Never subtract this shift from real data.
            shape_bias = noiseless["radius_fm"] - radius
            for source, experiments in targets.items():
                fits, forms = kelly_fits(solve, experiments, source)
                rows.append(fits)
                key = dict(source=source, mode=mode)
                values, local = fits[["radius_fm", "local_fm"]].to_numpy().T
                scores.append(dict(**key, observable="r"+ch, unit="fm", truth=radius,
                                   data_fm=measured["radius_fm"], data_local_fm=measured["local_fm"],
                                   noiseless_bias=shape_bias,
                                   centered_coverage=np.mean(abs(values-radius-shape_bias) <= local),
                                   **recovery_score(values-radius, local)))
                # Each IP2/CF2 fit already provides all three observables.
                if forms:
                    scores.extend(scale_form_scores(forms, key))
            print(ch, mode, "complete", flush=True)

    folder = OUTPUT/"combined"
    panel = pd.concat(rows, ignore_index=True).join(pd.concat(shifts), on=["source", "replica"])
    summary = pd.DataFrame(scores)
    panel.to_csv(folder/"normalization_replicas.csv", index=False)
    summary.to_csv(folder/"normalization_summary.csv", index=False)
    plot_scale_recovery(summary, modes, panel)


def scale_form_scores(forms, key, control=None, measured=None):
    """Compare each finite-|t| observable with its own Kelly value in percent."""
    truth = ff_values(*input_forms(PROFILE_GRID, "Kelly"))
    # Separate values and local widths. Each array is draw × observable × |t|.
    values, local = np.moveaxis(forms, 1, 0)
    error = 100*(values/truth-1)
    width = 100*local/truth
    for j, name in enumerate(OBSERVABLES):
        for k, u in enumerate(PROFILE_GRID):
            e = error[:, j, k]
            score = recovery_score(e, width[:, j, k])
            if control is not None:
                # Subtract paired deviations in percentage points of Kelly.
                baseline = 100*(control[:, 0, j, k]/truth[j, k]-1)
                q16, q84 = np.quantile(e, [.16, .84])
                obs = 100*(measured[j, k]/truth[j, k]-1)
                score.update(data_pct=obs, q16=q16, q84=q84, low=e.min(), high=e.max(),
                             ge_data_n=(e >= obs).sum(), **paired_shift(e, baseline))
            yield dict(**key, observable=name, t_abs=u, unit="%", truth=truth[j, k], **score)


def recovery_score(error, local):
    """Score the actual local interval. The |error| quantile only describes these draws."""
    if not np.isfinite([error, local]).all() or np.any(local <= 0):
        raise FitFailure("Nonfinite recovery error or invalid interval")
    hit = np.abs(error) <= local
    rmse = np.sqrt(np.mean(error**2))
    # Propagate the sampling error of mean squared error through its square root.
    rmse_se = (error**2).std(ddof=1)/(2*rmse*np.sqrt(len(hit))) if rmse else 0.
    return dict(n=len(hit), bias=error.mean(), variance=error.var(), spread=error.std(),
                rmse=rmse, rmse_se=rmse_se, abs68=np.quantile(abs(error), .68, method="inverted_cdf"),
                below=np.sum(error < -local), above=np.sum(error > local),
                mean_local=local.mean(), coverage=hit.mean(), coverage_se=hit.std(ddof=1)/np.sqrt(len(hit)))


def plot_scale_recovery(scores, modes, panel):
    fig, axes = panels(2, 2, "How normalization freedom affects radius recovery",
                       "Pure Kelly BH   /   200 paired draws per assumption   /   Bars show one Monte Carlo standard error.")
    fig.set_size_inches(12, 8)
    fig.subplots_adjust(top=.77, bottom=.10, wspace=.20, hspace=.20)
    labels = ["Georges\nfixed", "Georges\n1.6%", "Georges\n3%", "Free\ncommon", "Free per\nexperiment"]
    x = np.arange(len(modes))
    for j, ch in enumerate("EM"):
        title = ["Electric radius   /   IP3 and P-pole", "Magnetic radius   /   IP2 and CF2"][j]
        top, bottom = axes[:, j]
        top.set_title(title, pad=10)
        top.set(xticks=x, xticklabels=[], ylabel="RMSE (fm)")
        bottom.axhline(68, color="#596775", ls="--", lw=1)
        bottom.set(xticks=x, xticklabels=labels, ylabel="Local interval coverage (%)")
        for (source, width), color, dx, symbol in zip(GEORGES_PRIORS.items(), (BLUE, ORANGE), (-.10, .10), "os"):
            subset = scores[(scores.source == source) & (scores.observable == "r"+ch)]
            d = subset.set_index("mode").loc[list(modes)]
            top.errorbar(x+dx, d.rmse, d.rmse_se, fmt=symbol, capsize=3, color=color,
                         label=f"Generated with {100*width:g}% Georges scale uncertainty")
            bottom.errorbar(x+dx, 100*d.coverage, 100*d.coverage_se, fmt=symbol, capsize=3, color=color)
        top.set_ylim(0, 1.1*top.get_ylim()[1])
        bottom.set_ylim(30, 85)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.865),
               ncol=2, frameon=False)
    save(fig, "normalization_replicas.png", "combined")

    # The horizontal coordinate always comes from the free-common fit. Pair by ID
    # to see where the same pseudoexperiment lands with its calibration restored.
    fig, axes = panels(1, 2, "What changes when the common scale floats?",
                       "Each vertical line connects two fits to the same Kelly replica. Georges has a 3% scale uncertainty.")
    fig.set_size_inches(12, 6)
    fig.subplots_adjust(top=.72, bottom=.14, wspace=.20)
    for ax, ch, truth in zip(axes, "EM", KELLY_RADII):
        g = panel[(panel.source == GEORGES_A) & (panel.channel == ch)]
        pair = g.pivot(index="replica", columns="mode", values="radius_fm")
        x = g[g["mode"] == "common"].set_index("replica").extra_scale.loc[pair.index]
        ax.vlines(x, pair[GEORGES_A], pair.common, color="#ccd6de", lw=.8, zorder=1)
        ax.axhline(truth, ls="--", lw=1., color="#445568", label="Kelly truth")
        ax.scatter(x, pair.common, c=ORANGE, s=13, zorder=3, label="Free common scale")
        ax.scatter(x, pair[GEORGES_A], c=BLUE, s=13, zorder=3, label="Constrained scales")
        ax.text(.05, .91, rf"$\rho={x.corr(pair.common):+.3f}$", transform=ax.transAxes, color=ORANGE)
        ax.set(xlabel="Fitted common multiplier in the free fit", ylabel=rf"Fitted $r_{ch}$ (fm)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.85),
               ncol=3, frameon=False)
    save(fig, "normalization_pairing.png", "combined")


def plot_normalization(fits, shifts, loops):
    fig, axes = panels(1, 2, "How a common cross-section offset changes the fitted radii",
                       "Noiseless Kelly input at 1,176 measured points. Symbols distinguish overlapping curves.")
    fig.set_size_inches(12, 6)
    fig.subplots_adjust(top=.72, bottom=.14, wspace=.23)
    for ax, ch, truth in zip(axes, "EM", KELLY_RADII):
        ax.axvline(0, lw=.9, color="#9baab4")
        ax.axhline(truth, ls=":", color="#303d47", label="Kelly truth")
        for mode, color, style, label in [
                ("fixed", "#6e747b", "s", "All fixed"), ("nominal", BLUE, "-", "Nominal"),
                ("free Georges", "#aa6426", "+", "Free Georges"),
                ("common", TEAL, "-", "Free common scale"),
                ("free experiments", "#492681", "o", "Free experiment scales"),
                ("electric", ORANGE, "--", "Free electric amplitude")]:
            d = shifts[(shifts.channel == ch) & (shifts["mode"] == mode)]
            ax.plot(d.offset_pct, d.radius_fm, style, color=color, lw=2, ms=6, mfc="none",
                    markevery=(1 if style == "+" else 0, 2), label=label)
        ax.set(xlabel="Injected cross-section offset (%)", ylabel=rf"Fitted $r_{ch}$ (fm)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.85),
               ncol=4, frameon=False)
    save(fig, "normalization_scan.png", "combined")

    fig, axes = panels(2, 3, "Radius and normalization in the experimental fits",
                       "Each point on a contour reoptimizes the remaining shape parameters and experimental scales.")
    fig.set_size_inches(13, 8)
    fig.subplots_adjust(top=.75, bottom=.095, left=.08, wspace=.18, hspace=.30)
    titles = ["Common cross-section scale", "Electric amplitude scale", "Georges cross-section scale"]
    for j, (mode, title) in enumerate(zip(PROFILE_MODES, titles)):
        axes[0, j].set_title(title, pad=9)
        for i, ch in enumerate("EM"):
            ax = axes[i, j]
            best = fits[(fits.channel == ch) & (fits["mode"] == mode)].iloc[0]
            for level, color in zip(reversed(PROFILE_CUTS), (BLUE, TEAL)):
                d = loops[(loops.channel == ch) & (loops["mode"] == mode) & (loops.level == level)]
                ax.fill(d.scale, d.radius_fm, color=color, alpha=.12)
                ax.plot(np.r_[d.scale, d.scale.iloc[0]], np.r_[d.radius_fm, d.radius_fm.iloc[0]],
                        color=color, lw=1.7, label=f"{100*level:g}% joint")
            ax.axvline(1, ls=":", lw=1, color="#455769", label="Unit scale")
            ax.scatter(best.extra_scale, best.radius_fm, marker="o", color=ORANGE, s=34, zorder=4, label="Minimum")
            ax.text(.045, .92, rf"$\rho_{{\rm local}}={best.rho:+.3f}$", transform=ax.transAxes)
            ax.set_ylim((.59, 1.16) if i == 0 else (.80, .92))
            ax.set_xlim((.79, 1.18) if j < 2 else (.94, 1.06))
            if not j:
                ax.set_ylabel(rf"$r_{ch}$ (fm)")
            if i:
                ax.set_xlabel("Multiplier")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86),
               ncol=4, frameon=False)
    save(fig, "normalization_contours.png", "combined")


def plot_sources(fits, curves):
    fig, axes = panels(2, 2, "Which measurements drive the contamination shifts?",
                       "All 1,176 points enter every fit. Only the named rows receive DVCS and interference. Reference = pure BH.")
    fig.subplots_adjust(top=.76, bottom=.10, wspace=.20, hspace=.38, left=.15, right=.98)
    keys = [*NORM, "CLAS", "HallA", "all"]
    labels = ["Jo", "Defurne 2015", "Defurne 2017", "Saylor", "Georges", "Lee", "CLAS group", "Hall A group", "All"]
    for j, ch in enumerate("EM"):
        for name, color, offset in [("KM15", BLUE, -.19), ("GK16", ORANGE, .19)]:
            r = fits[(fits.scenario == name) & (fits.channel == ch)].set_index("injected")
            v = curves[(curves.scenario == name) & (curves.observable == "G"+ch) & (curves.t_abs == .5)]
            for ax, values in zip(axes[:, j], [r.shift_fm, 100*v.set_index("injected").relative_shift]):
                ax.barh(np.arange(len(keys))+offset, values.loc[keys], .36, color=color, label=name)
        axes[0, j].set_title(rf"$\Delta r_{ch}$ (fm)")
        axes[1, j].set_title(rf"$G_{ch}$ shift at $|t|=0.50$ GeV² (%)")
        for ax in axes[:, j]:
            ax.set(yticks=range(len(keys)), yticklabels=labels if j == 0 else [], ylim=(8.6, -.6))
            ax.axvline(0, color="#444444", lw=.8)
            ax.axhline(5.5, color="#95a6b1", lw=.8)
    for left, right in axes:
        left.set_xlim(min(left.get_xlim()[0], right.get_xlim()[0]), max(left.get_xlim()[1], right.get_xlim()[1]))
        right.sharex(left)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86), ncol=2)
    save(fig, "gk16_sources.png", "combined")


def plot_gk16_bias(fits, curves):
    fig, axes = panels(2, 2, "Noiseless contamination shifts with Kelly form factors",
                       "Each shift is measured from a pure BH fit to the same rows. Solid curves show Full, dashed curves show Joint.")
    fig.subplots_adjust(top=.765, bottom=.10, wspace=.21, hspace=.53)
    labels = ["Full", "CLAS", "A", "B", "A+B", "mixed", "Strict", "Joint"]
    for j, ch in enumerate("EM"):
        top, bottom = axes[:, j]
        for name, color, offset in [("KM15", BLUE, -.18), ("GK16", ORANGE, .18)]:
            a = fits[(fits.scenario == name) & (fits.channel == ch)].set_index("case")
            top.bar(np.arange(len(labels))+offset, a.loc[labels].shift_fm, .35, color=color, label=name)
            v = curves[(curves.scenario == name) & (curves.observable == "G"+ch)]
            for case, style in [("Full", "-"), ("Joint", "--")]:
                group = v[v.case == case]
                bottom.plot(group.t_abs, 100*group.relative_shift, style, color=color, lw=2)
        top.set(xticks=range(len(labels)), xticklabels=labels, ylabel="Shift (fm)", title=rf"$r_{ch}$")
        bottom.set(xlabel=LABEL["t_abs"], ylabel="Shift (%)", title=rf"$G_{ch}$")
    for left, right in axes:
        limits = [ax.get_ylim() for ax in (left, right)]
        for ax in (left, right):
            ax.set_ylim(min(lo for lo, hi in limits), max(hi for lo, hi in limits))
            ax.axhline(0, lw=.8, color="#444444")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86), ncol=2)
    save(fig, "gk16_bias.png", "combined")


def plot_contamination(fits, curves):
    fig, axes = panels(2, 3, "KM15 contamination    /    noiseless Kelly inputs",
                       "All shifts are relative to a pure BH fit on the same rows. Bottom panels include both KM15 terms.")
    fig.set_size_inches(14, 9)
    fig.subplots_adjust(top=.78, bottom=.12, wspace=.26, hspace=.5)
    labels = [*CASE_LABELS, "Full"]
    for j, (scenario, color, legend) in enumerate([("BH+D", TEAL, "DVCS only"),
            ("BH+I", ORANGE, "Interference only"), ("EP", BLUE, "DVCS + interference")]):
        a = fits[fits.scenario == scenario].pivot(index="case", columns="channel", values="shift_fm")
        r = curves[(curves.scenario == scenario) & (curves.observable == "ratio") & (curves.t_abs == .5)]
        for ax, y in zip(axes[0], [a.E, a.M, 100*r.set_index("case").relative_shift]):
            ax.bar(np.arange(4)+(j-1)*.24, y.loc[labels], width=.23, color=color, label=legend)
    for k, title in enumerate([r"$\Delta r_E$ (fm)", r"$\Delta r_M$ (fm)", r"Ratio shift at $0.50$ GeV² (%)"]):
        ax = axes[0, k]
        ax.set(title=title, xticks=range(4), xticklabels=labels)
        if k < 2:
            ax.set_ylim(-.17, .21)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.86), ncol=3)
    for ax, key, title in zip(axes[1], OBSERVABLES, [r"$G_E$", r"$G_M$", r"$\mu_p G_E/G_M$"]):
        for name, color, style in zip(labels, [TEAL, ORANGE, "#884c85", BLUE], ["--", "-.", ":", "-"]):
            a = curves[(curves.scenario == "EP") & (curves.observable == key) & (curves.case == name)]
            ax.plot(a.t_abs, 100*a.relative_shift, style, color=color, label=name, lw=2)
        ax.set(title=title, xlabel=LABEL["t_abs"], ylim=(-14, 32))
    axes[1, 0].set_ylabel("Shift from BH fit (%)")
    for ax in axes.flat:
        ax.axhline(0, lw=.8, color="#444444")
    fig.legend(*axes[1, 0].get_legend_handles_labels(), loc="lower center", ncol=4)
    save(fig, "contamination.png", "combined")


def jo_influence(full):
    data = revised_scales(full).assign(target=full.cross_section)
    mixed = (data.dataset == "jo2015") & (data.bh_case_5pct == "mixed")
    baseline = radius_pair(data)
    reduced = radius_pair(data[~mixed])
    # Predict the 122 points without fitting their cross sections or updating the Jo scale.
    held = data[mixed].copy()
    fit = primary_fits(data[~mixed])[PRIMARY["E"]]
    evaluate, _, params = SHAPE_MODELS[PRIMARY["E"]]
    ge, gm = evaluate(held.t.to_numpy(), *(fit[k] for k in params))
    bh = (held.bh_wE*ge**2 + held.bh_wM*gm**2)*(1 + held.norm_fraction*fit["jo2015"])
    held["ratio"] = held.target/bh
    held["z"] = (held.target-bh)/error_model(held, .05)[0]
    held["d"] = held.km15_dvcs/held.km15_ep
    held["i"] = held.km15_int/held.km15_ep

    groups = held.groupby(SETTING)
    def contrast(indices):
        inside = data.index.isin(indices)
        removed = radius_pair(data[~inside])
        restored = radius_pair(data[~mixed | inside])
        row = dict(N=len(indices))
        for r in baseline:
            row["drop_"+r] = baseline[r] - removed[r]
            row["add_"+r] = restored[r] - reduced[r]
        return row

    rows = []
    for key, group in groups:
        means = group[["ratio", "z", "d", "i", "electric_share"]].mean().to_dict()
        rows.append(dict(zip(SETTING, key), **contrast(group.index), **means, max_abs_z=group.z.abs().max()))
    table = pd.DataFrame(rows).sort_values("drop_rE", key=abs, ascending=False)
    table.to_csv(OUTPUT/"combined"/"jo_influence.csv", index=False)
    # Refit grouped omissions directly. Individual changes do not add linearly.
    keys = list(table[SETTING].itertuples(index=False, name=None))
    for n in (3, 5, 8):
        indices = np.concatenate([groups.get_group(k).index for k in keys[:n]])
        print(n, "settings", contrast(indices))
    plot_jo_influence(table)


def plot_jo_influence(table):
    fig, axes = panels(1, 2, "Influence of the 122 mixed Jo points",
                       "Full radius minus the radius after removing only the mixed points at one setting (fm)")
    fig.set_size_inches(11, 9)
    fig.subplots_adjust(left=.29, top=.8, bottom=.07, wspace=.1)
    labels = [f"{r.xB:.3f}     {r.Q2:.2f}     {r.t_abs:.2f}      {r.N:2}" for r in table.itertuples()]
    fig.text(.28, .81, "xB       Q²        |t|         N", ha="right", fontsize=10)
    for ax, ch in zip(axes, PRIMARY):
        ax.barh(np.arange(len(table)), table["drop_r"+ch], color=[ORANGE]*3+[BLUE]*(len(table)-3))
        ax.axvline(0, lw=.8, color="black")
        ax.set(yticks=np.arange(len(table)), yticklabels=labels if ch=="E" else [],
               ylim=(len(table)-.5, -.5), title=("Electric" if ch=="E" else "Magnetic")+"   /   "+PRIMARY[ch])
    save(fig, "jo_influence.png", "combined")


def cff_model(values):
    """Freeze one setting's CFFs on a private Gepard instance."""
    model = copy(km15)
    model.m = model
    for key, value in values.items():
        setattr(model, key, lambda pt, value=value: value)
    return model


def interference_weights(pool, *, rotated=False):
    """Coefficients of F1 and F2 for KM15 or its 90-degree phase rotation."""
    weights = np.empty((2, len(pool)))
    for _, loc in pool.groupby(["ebeam", *SETTING]).indices.items():
        group = pool.iloc[loc]
        pt = theory_point(group.iloc[0], group.phi_bmk_rad.to_numpy())
        values = cff_values(km15, pt)
        if rotated:
            # i times (Re + i Im) gives -Im + i Re. The rotation changes
            # interference while leaving the squared DVCS amplitude unchanged.
            for term in CFF_TERMS:
                re, im = "Re"+term, "Im"+term
                values[re], values[im] = -values[im], values[re]
        model = cff_model(values)
        flux = model.PreFacSigma(pt)
        if rotated:
            np.testing.assert_allclose(flux*model.TDVCS2unp(pt), group.km15_dvcs, rtol=1e-8)
        for k in range(2):
            model.F1 = lambda pt, k=k: 1. - k
            model.F2 = lambda pt, k=k: float(k)
            weights[k, loc] = flux*model.TINTunp(pt)
    return weights


def elastic_interference(data, w, ge, gm):
    """Physical Sachs form factors enter both the BH and interference predictions."""
    tau = data.t_abs.to_numpy()/(4*MP**2)
    return (w[0]*(ge+tau*gm)+w[1]*(gm-ge))/(1+tau)


def eligible_points(pool):
    """Use independent Hall A settings and the common Saylor cutoff before any model cut."""
    pool = pool[(pool.dataset != "defurne2015") | pool.setting.isin(["Kin2", "Kin3"])]
    return pool[(pool.dataset != "saylor2018") | (pool.t_abs >= SAYLOR_MIN)]


def selection_check(pool, *, vary_interference=False):
    """Compare elastic inputs with fixed KM15 CFFs. Retain the Step 44 BH-only control."""
    pool = eligible_points(pool)
    if vary_interference:
        w = interference_weights(pool)
    original = pool.net_nonbh_frac.abs() <= .05
    rows = []
    for name, (ge, gm) in elastic_forms(pool.t_abs.to_numpy()).items():
        if name == "Bernauer":
            continue
        bh = bh_target(pool.bh_wE, pool.bh_wM, ge, gm)
        interference = pool.km15_int
        if vary_interference:
            # elastic_forms returns GM divided by the proton magnetic moment.
            interference = elastic_interference(pool, w, ge, MU_P*gm)
            if name == "Kelly":
                np.testing.assert_allclose(interference, pool.km15_int, rtol=1e-8, atol=1e-12)
        nonbh = pool.km15_dvcs + interference
        keep = (bh+nonbh > 0) & (nonbh.abs() <= .05*(bh+nonbh))
        data = revised_scales(pool[keep]).assign(target=pool.loc[keep, "cross_section"])
        for model, fit in shortlist_fits(data, primary_only=True):
            if model not in PRIMARY.values():
                continue
            ndof = len(data) - len(SHAPE_MODELS[model][2])
            rows.append(dict(mask=name, model=model, N=len(data), lost=(original & ~keep).sum(),
                             gained=(keep & ~original).sum(), chi2_ndof=fit["chi2"]/ndof,
                             rE=fit["rE_fm"], rM=fit["rM_fm"], boundary=fit["boundary"]))
            if name == "Kelly":
                alt, _, _ = fit_bh(data, 0., model=model, shape_test=True, nested=fit)
                rows[-1]["chi2_ndof_no_allowance"] = alt.fval/ndof
                rows[-1]["rE_no_allowance"], rows[-1]["rM_no_allowance"] = SHAPE_MODELS[model][1](*alt.values[:2])
    filename = "elastic_selection.csv" if vary_interference else "selection_check.csv"
    pd.DataFrame(rows).to_csv(OUTPUT/"combined"/filename, index=False)


def consistency_study(full):
    """Keep experiment omissions separate from the case-specific joint refits."""
    folder = OUTPUT / "combined"
    points = measured_radii(full, consistency=True)
    # Match opposite Trento azimuths at the published precision. Unpaired rows stay in the study.
    points["fold"] = np.minimum(points.phi_trento_deg, 360-points.phi_trento_deg).round(3)
    points.to_csv(folder/"consistency.csv", index=False, float_format="%.15g")
    plot_consistency(points)

    data = revised_scales(full).assign(target=full.cross_section)
    rows = []
    for scope, label, sample in case_samples(data):
        for model, fit in shortlist_fits(sample):
            ch = "E" if model in ELECTRIC else "M"
            ndof = len(sample) - len(SHAPE_MODELS[model][2])
            rows.append(dict(scope=scope, case=label, channel=ch, model=model, primary=model == PRIMARY[ch],
                             N=len(sample), median_t=sample.t_abs.median(), radius_fm=fit[f"r{ch}_fm"],
                             ndof=ndof, chi2_ndof=fit["chi2"]/ndof, **fit))
    cases = pd.DataFrame(rows)
    cases.to_csv(folder/"case_radii.csv", index=False, float_format="%.15g")
    return points, cases


def plot_consistency(points):
    """Use identical bins for both fits and a single profiled scale per experiment and fit."""
    axes = [("t_abs", "|t| (GeV²)"), ("xB", "xB"), ("Q2", "Q² (GeV²)"),
            ("phi_trento_deg", "Trento φ (°)"), ("dvcs", "D / total"), ("interference", "I / total"),
            ("net_nonbh_frac", "(D + I) / total"), ("bh_case_5pct", "BH case")]
    fig, grid = plt.subplots(len(axes), 3, figsize=(12, 16), sharey=True)
    fig.subplots_adjust(left=.09, right=.98, top=.92, bottom=.04, hspace=.65, wspace=.13)
    fig.suptitle("Held-out cross sections divided by BH predictions", fontsize=18, weight="bold", y=.99)
    for col, name in enumerate(CLAS_DATA):
        sample = points[points.dataset == name]
        grid[0, col].set_title(f"{name[:-4].title()} {name[-4:]}", weight="bold")
        for row, (key, title) in enumerate(axes):
            ax = grid[row, col]
            ax.axhline(1, color="#687684", ls=":", lw=1)
            for ch, data in sample.groupby("channel"):
                if key == "t_abs":
                    bins = pd.cut(data[key], [0, .2, .3, .4, .55, .75, 1])
                elif key == "bh_case_5pct":
                    bins = data[key]
                else:
                    bins = pd.qcut(data[key], 6, duplicates="drop")
                means = data.groupby(bins, observed=True).mean(numeric_only=True)
                x = means.index if key == "bh_case_5pct" else means[key]
                for field, color in [("raw", ORANGE), ("profiled", BLUE)]:
                    ax.plot(x, means[field], "o" if ch == "E" else "x", color=color, mfc="none",
                            ms=6, label=f"{PRIMARY[ch]}   {field}")
            if key == "phi_trento_deg":
                ax.set_xlim(0, 360)
            ax.set_xlabel(title)
            if col == 0:
                ax.set_ylabel("Mean ratio")
    fig.legend(*grid[0, 0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, .973), ncol=4)
    save(fig, "consistency.png", "combined")


def calibration(train, test):
    """Invert signed fitted minus true errors. Score intervals on separate noise."""
    low, high = np.quantile(train, [.16, .84])
    width = np.quantile(np.abs(train), .68, method="inverted_cdf")
    return dict(minus_fm=high, plus_fm=-low, empirical_fm=width,
                equal_tail_coverage=np.mean((low <= test) & (test <= high)),
                validation_coverage=np.mean(np.abs(test) <= width),
                replica_spread_fm=np.sqrt(test.var(axis=1).mean()))


def case_study(full=None):
    """Slice common draws before fitting, then pair on all truth coordinates and replica ID."""
    folder = OUTPUT / "combined"
    path = folder/"case_replicas.csv"
    if full is not None:
        results = {}
        for label in CASE_LABELS:
            panel = subset_replicas(full, case_mask(full, label))
            results[label] = panel.loc[panel.model.isin(PRIMARY.values()), ["split", *ERROR_COLUMNS]]
        pd.concat(results, names=["case"]).reset_index(level=0).to_csv(path, index=False, float_format="%.15g")

    saved = pd.read_csv(path)
    measured = pd.read_csv(folder/"case_radii.csv")
    measured = measured[(measured.scope == "All") & measured.primary]
    net = [pd.read_csv(folder/f"envelope_{name}.csv", usecols=ERROR_COLUMNS)
           for name in ("replicas", "validation")]
    index, _ = envelope_index()
    rows, changes, distributions = [], [], {}
    for ch, model in PRIMARY.items():
        radii = measured[measured.model == model].set_index("case").radius_fm
        errors = {}
        for label in [*CASE_LABELS, "net"]:
            group = saved[saved.case == label]
            frames = net if label == "net" else [group[group.split == part] for part in ("train", "test")]
            # Keep converged constrained minima, including limits, in the sampling distribution.
            train, test = [paired_errors(d, index, [model], f"r{ch}_bias_fm", allow_limits=True)[:, :, 0]
                           for d in frames]
            flags = [d.loc[d.model == model, "boundary"].sum() for d in frames]
            errors[label] = (train, test)
            rows.append(dict(channel=ch, case=label, radius_fm=radii[label], train_limits=flags[0],
                             test_limits=flags[1], bias_fm=test.mean(), rmse_fm=np.sqrt(np.mean(test**2)),
                             **calibration(train, test)))
        distributions[ch] = errors["B"][1] - errors["A"][1]
        for left, right in [("B", "A"), ("A+B", "A"), ("A+B", "B"), ("net", "A+B")]:
            training, delta = (a-b for a, b in zip(errors[left], errors[right]))
            obs = radii[left] - radii[right]
            extreme = np.abs(delta) >= abs(obs)
            lo, mid, hi = np.quantile(delta, [.16, .5, .84])
            changes.append(dict(channel=ch, difference=f"{left} − {right}" if right != "A+B" else "net − (A+B)", observed_fm=obs,
                                q16_fm=lo, median_fm=mid, q84_fm=hi, as_extreme=extreme.sum(),
                                total=delta.size, distinct_draws=extreme.any(axis=0).sum(),
                                # One noise ID spans all 81 inputs. Average within it first.
                                mc_se=extreme.mean(axis=0).std(ddof=1)/np.sqrt(delta.shape[1]) if extreme.any() else np.nan,
                                train_as_extreme=np.count_nonzero(np.abs(training) >= abs(obs)),
                                max_cell_fraction=extreme.mean(axis=1).max()))
    plot_case_intervals(pd.DataFrame(rows), distributions)
    for name, records in [("case_intervals", rows), ("case_changes", changes)]:
        pd.DataFrame(records).to_csv(folder/f"{name}.csv", index=False, float_format="%.15g")


def plot_case_intervals(rows, distributions):
    fig, axes = panels(2, 2, "Radius estimates and the Case B minus A difference",
                       "Upper bars use equal-tail calibration. Lower panels use paired pure BH validation draws.")
    fig.subplots_adjust(top=.80, hspace=.62, wspace=.33)
    for col, (ch, model) in enumerate(PRIMARY.items()):
        ax, hist = axes[:, col]
        group = rows[rows.channel == ch].set_index("case")
        radii = group.radius_fm
        ax.axvspan(min(RADII), max(RADII), color="#e4edf4")
        ax.errorbar(radii, range(4), xerr=group[["minus_fm", "plus_fm"]].to_numpy().T,
                    fmt="o", color=BLUE, capsize=4)
        ax.set(yticks=range(4), yticklabels=group.index, ylim=(3.5, -.5), xlabel="Radius (fm)",
               title=("Electric" if ch == "E" else "Magnetic")+"   /   "+model)
        delta = distributions[ch].ravel()
        observed = radii["B"] - radii["A"]
        hist.hist(delta, bins=65, color=TEAL, alpha=.85)
        hist.axvline(observed, color=ORANGE, lw=2, label=f"Measured  {observed:+.4f} fm")
        hist.set(xlabel="B − A (fm)", ylabel="Validation entries", ylim=(0, None))
        hist.legend(frameon=False)
    save(fig, "case_intervals.png", "combined")


def radius_results(full, reuse=False):
    """Refit every omission. Calibrate only the samples with matched replicas."""
    folder = OUTPUT / "combined"
    fits, checks = measured_radii(full)
    index, _ = envelope_index()
    cols = ERROR_COLUMNS
    reference = {}
    for omitted in [None, "lee2026", "saylor2018"]:
        if omitted is None:
            frames = [pd.read_csv(folder/f"envelope_{name}.csv", usecols=cols)
                      for name in ("replicas", "validation")]
        else:
            path = folder/f"without_{omitted[:-4]}_replicas.csv"
            if not reuse:
                reduced = subset_replicas(full, full.dataset.to_numpy() != omitted)
                reduced = reduced.loc[reduced.model.isin(PRIMARY.values()), ["split", *cols]]
                reduced.to_csv(path, index=False, float_format="%.15g")
            saved = pd.read_csv(path)
            frames = [saved[saved.split == split] for split in ("train", "test")]

        for ch, model in PRIMARY.items():
            train, test = [paired_errors(d, index, [model], f"r{ch}_bias_fm")[:, :, 0] for d in frames]
            row = (fits["sample"] == omission_label(omitted)) & (fits.model == model)
            for key, value in calibration(train, test).items():
                fits.loc[row, key] = value
            if omitted is None:
                reference[ch] = test
                continue
            # Keep the same sign as omission_shift_fm. Each pair shares its true radius.
            diff = test - reference[ch]
            change = fits.loc[row, "omission_shift_fm"].item()
            fits.loc[row, "validation_as_extreme"] = np.count_nonzero(np.abs(diff) >= abs(change))
            fits.loc[row, "paired_change_68_fm"] = np.quantile(np.abs(diff), .68, method="inverted_cdf")
    for name, frame in [("radii", fits), ("radius_checks", checks)]:
        frame.to_csv(folder/f"{name}.csv", index=False, float_format="%.15g")
    primary = fits[fits.primary]
    print(primary[["sample", "channel", "radius_fm", "omission_shift_fm", "chi2_ndof"]].to_string(index=False))
    plot_radii(primary)
    return fits, checks


def plot_radii(primary):
    fig, axes = panels(2, 2, "Proton radii across experimental samples",
                       "Upper panels show Method A intervals for calibrated samples. Lower panels show shifts from the full fit.")
    fig.subplots_adjust(left=.18, top=.79, bottom=.10, hspace=.52, wspace=.42)
    for col, (ch, model) in enumerate(PRIMARY.items()):
        ax, diag = axes[:, col]
        rows = primary[primary.channel == ch].set_index("sample")
        points = rows.dropna(subset=["minus_fm"])
        ax.axvspan(min(RADII), max(RADII), color="#e4edf4")
        for y, (label, point) in enumerate(points.iterrows()):
            color = BLUE if label == "All" else TEAL
            ax.errorbar(point.radius_fm, y, xerr=[[point.minus_fm], [point.plus_fm]],
                        fmt="o", capsize=5, color=color, lw=2)
            ax.text(point.radius_fm, y+.19, f"{point.radius_fm:.4f}", ha="center", va="top", color=color)
        ax.set(yticks=range(len(points)), yticklabels=points.index, ylim=(len(points)-.3, -.45),
               xlabel="Radius (fm)    •    Shading marks calibration inputs",
               title=("Electric" if ch == "E" else "Magnetic")+"   /   "+model)
        shift = rows.drop("All").omission_shift_fm.sort_index(key=lambda labels: labels.str[-4:], ascending=False)
        diag.axvline(0, color="#586877", lw=1)
        diag.barh(shift.index.str.replace("Without ", ""), shift, height=.55,
                  color=[TEAL if "Saylor" in name else BLUE for name in shift.index])
        diag.locator_params(axis="x", nbins=6)
        diag.set(xlabel="Omission minus full fit (fm)", title="Omitted experiment")
    save(fig, "radii.png", "combined")


def interval_study():
    """Check separate electric and magnetic intervals on the saved fresh draws."""
    folder = OUTPUT / "combined"
    index, pairs = envelope_index()
    keys = index.droplevel("replica").unique().to_frame(index=False)
    columns = ERROR_COLUMNS
    training = pd.read_csv(folder/"envelope_replicas.csv", usecols=columns)
    test = pd.read_csv(folder/"envelope_validation.csv")
    if not {"rE_err_fm", "rM_err_fm"}.issubset(test):
        raise ValueError("Missing HESSE columns. Use the updated Step 37 validation table.")
    tables = []

    def evaluate(split, inputs, errors, bands):
        # HESSE may be unavailable. Other methods use all 200 paired draws.
        for method, (a, b) in bands.items():
            lo, hi, _ = np.broadcast_arrays(a, b, errors)
            valid = np.isfinite(lo) & np.isfinite(hi) & (lo < hi)
            n = valid.sum(axis=1)
            if np.any(n == 0):
                raise ValueError(f"No usable {method} intervals in at least one input")
            below = ((errors < lo) & valid).sum(axis=1)
            above = ((errors > hi) & valid).sum(axis=1)
            hits = n - below - above
            # Reverse the error bounds when reporting offsets from the estimate.
            minus, plus = (b, -a) if np.isscalar(b) else (np.nanmean(b, axis=1), -np.nanmean(a, axis=1))
            tables.append(inputs.assign(channel=ch, model=model, split=split, method=method,
                                        n=n, hits=hits, coverage=hits/n, half_width_fm=(minus+plus)/2,
                                        below=below, above=above, minus_fm=minus, plus_fm=plus))

    for stem, model in [("electric", PRIMARY["E"]), ("magnetic", PRIMARY["M"])]:
        ch = stem[0].upper()
        col = f"r{ch}_bias_fm"
        train, fresh = [paired_errors(d, index, [model], col)[:, :, 0] for d in (training, test)]
        local = test[test.model == model].set_index(list(index.names))[f"r{ch}_err_fm"]
        hesse = local.reindex(index).to_numpy().reshape(fresh.shape)
        bands = error_bands(train)
        evaluate("Full", keys, fresh, {"HESSE": (-hesse, hesse), **bands})
        for pair in pairs.unique():
            held = pairs == pair
            evaluate("Held out", keys[held], fresh[held], error_bands(train[~held]))
        elastic = pd.read_csv(folder/f"{stem}_validation.csv")
        errors = radius_errors(elastic, REFERENCES, [model], col)[:, :, 0]
        evaluate("Elastic", pd.DataFrame({"reference": REFERENCES}), errors, bands)

    scores = pd.concat(tables, ignore_index=True)
    scores.to_csv(folder/"interval_coverage.csv", index=False, float_format="%.17g")
    plot_coverage(scores, pairs.unique())
    return scores


def plot_coverage(scores, pairs):
    fig, axes = panels(2, 1, "Coverage of symmetric and asymmetric 68% intervals",
                       "Percent containing the true radius   •   Columns give electric / magnetic shape   •   Each cell pools nine radius pairs")
    fig.set_size_inches(13, 10)
    fig.subplots_adjust(top=.81, bottom=.11, left=.17, hspace=.33)
    fig.text(.17, .035, "Red below 68%   •   Blue above 68%   •   Replica widths calibrated without the displayed shape pair", color="#41576a")
    for ax, ch, title in zip(axes, "EM", ["Electric   /   IP3 with P-pole", "Magnetic   /   IP2 with CF2"]):
        rows = scores[(scores.channel == ch) & ((scores.split == "Held out") | (scores.method == "HESSE"))]
        counts = rows.groupby(["method", "truth_E", "truth_M"], sort=False)[["hits", "n"]].sum()
        grid = (100*counts.hits/counts.n).unstack(["truth_E", "truth_M"])
        grid = grid.loc[rows.method.unique(), pairs]
        ax.grid(False)
        ax.imshow(grid, cmap="RdBu", norm=matplotlib.colors.TwoSlopeNorm(68, 0, 100), aspect="auto")
        ax.axhline(4.5, color="white", lw=3)
        ax.set(title=title, yticks=range(len(grid)), yticklabels=grid.index)
        ax.set_xticks(range(len(pairs)), [f"{e} / {m}" for e, m in pairs], fontsize=9)
        for (i, j), value in np.ndenumerate(grid.values):
            ax.text(j, i, f"{value:.1f}", ha="center", va="center",
                    color="white" if value < 28 or value > 87 else "#142f48")
    save(fig, "interval_coverage.png", "combined")


def radius_study(test, stem):
    folder = OUTPUT / "combined"
    models = RADIUS_MODELS[stem]
    column = "rE_bias_fm" if stem == "electric" else "rM_bias_fm"
    columns = ["truth", "replica", "model", "valid", "boundary", column]
    train = pd.read_csv(folder / "mixed_replicas.csv", usecols=columns)
    if stem == "electric":
        # Only IP3 is missing from the mixed panel. Do not repeat lower orders.
        extra = [pd.read_csv(folder / f"{name}.csv", usecols=columns)
                 for name in ("orders_replicas", "selection_ip3")]
        cubic = pd.concat(extra, ignore_index=True)
        train = pd.concat([train, cubic[cubic.model == ELECTRIC[0]]], ignore_index=True)

    pools = {"empirical": list(elastic_forms(0.)),
             "synthetic": [truth_label(e, m) for e, m in product(B_VALUES, repeat=2)]}
    fresh = {key: radius_errors(test, names, models, column) for key, names in pools.items()}
    tables = []
    for pool, names in pools.items():
        other = "synthetic" if pool == "empirical" else "empirical"
        learning = radius_errors(train, names, models, column)
        scores = weight_scores(learning, fresh[pool], names, fresh[other], stem)
        tables.append(scores.assign(training_pool=pool))
    scores = pd.concat(tables, ignore_index=True)
    save_weight_tables(stem, test[columns], scores)
    plot_weights(scores, stem)
    return scores


def matched_magnetic(sample, fixed_e=False):
    """Compare magnetic slopes or isolate magnetic shape with a common Kelly GE."""
    sample = revised_scales(sample)
    radius = BENCHMARK_RADIUS
    native = empirical_targets(sample)
    limit = (native["Bernauer"][1][1]/radius)**2  # Native polynomial ends at 1 GeV².
    keep = sample.t_abs.to_numpy() <= limit
    data = sample.loc[keep]
    u, we, wm = data[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    forms = normalized_forms(u)
    targets = {}
    for name, (target, (re, rm)) in native.items():
        # Scale only the argument of GM. BH coefficients and GE stay at measured u.
        scaled = u*(radius/rm)**2
        if name == "Bernauer" and scaled.max() > 1 + 1e-12:
            raise ValueError("Rescaled Bernauer argument outside its fit range")
        gm = normalized_forms(scaled)[name][1]
        if fixed_e:
            targets["Kelly GE", name] = (bh_target(we, wm, forms["Kelly"][0], gm),
                                         (KELLY_RADII[0], radius))
        else:
            targets["Native", name] = (np.asarray(target)[keep], (re, rm))
            targets["Matched", name] = (bh_target(we, wm, forms[name][0], gm), (re, radius))

    # Generate before slicing so retained points have the original noise IDs.
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs = {}
        for split, seed in [("train", 1901), ("test", 3101)]:
            noise, scales, shifts = replica_noise(sample, 200, seed)
            for (mode, name), (target, radii) in targets.items():
                draws = scales[:, keep]*target + noise[:, keep]
                jobs[mode, split, name] = pool.submit(fit_replicas, name, data, draws, radii,
                                                      shifts, stem="magnetic", limit=limit)
        fits = pd.concat({key: job.result() for key, job in jobs.items()},
                         names=["mode", "split", "truth"]).reset_index(level=[0, 1, 2])
    # Restrict the training and test pools together. Reuse the same fitted draws.
    if fixed_e:
        panels = {"All four": fits, "Global": fits[fits.truth != "Bernauer"]}
        stem, title = "fixed_e", f"Kelly GE with magnetic radii fixed at {radius:.2f} fm"
    else:
        panels = {mode: rows for mode, rows in fits.groupby("mode", sort=False)}
        stem, title = "matched", f"Native vs. {radius:.2f} fm magnetic radii"
    tables = []
    for label, rows in panels.items():
        names = list(rows.truth.unique())
        train, test = [radius_errors(rows[rows.split == part], names, MAGNETIC, "rM_bias_fm")
                       for part in ("train", "test")]
        scores = weight_scores(train, test, names, None, "magnetic")
        tables.append(scores.assign(training_pool=label))
    scores = pd.concat(tables, ignore_index=True)
    folder = OUTPUT / "combined"
    cols = ["mode", "split", "truth", "replica", "model", "valid", "boundary", "rM_bias_fm"]
    fits[cols].to_csv(folder/f"{stem}_replicas.csv", index=False, float_format="%.15g")
    scores.to_csv(folder/f"{stem}_weights.csv", index=False, float_format="%.15g")
    plot_weights(scores, stem, f"{title} over |t| = {u.min():.3f}–{u.max():.3f} GeV²")
    return fits, scores


def save_weight_tables(stem, test, scores):
    for suffix, frame in [("validation", test), ("weights", scores)]:
        frame.to_csv(OUTPUT/"combined"/f"{stem}_{suffix}.csv", index=False, float_format="%.15g")


def plot_weights(scores, stem, title=None):
    fig, axes = panels(1, 2, title or f"{stem.capitalize()} radius recovery on fresh draws",
                       "200 paired replicas per input   •   Lower RMSE is better   •   Numbers in thousandths of a fm")
    fig.set_size_inches(12, 6 if stem == "envelope" else 5)
    fig.subplots_adjust(top=.74, left=.14, bottom=.14, wspace=.44)
    limit = 0.
    key = "channel" if stem == "envelope" else "training_pool"
    for ax, (pool, group) in zip(axes, scores.groupby(key, sort=False)):
        same = group[group.validation == "Same inputs"].set_index("method").rmse
        if stem == "envelope":
            bars = group.pivot(index="method", columns="validation", values="rmse")
            bars = bars.loc[same.index, ["Same inputs", "Held out", "Global"]]
        else:
            held = group[~group.validation.isin(["Same inputs", "Other pool", "Bernauer + Ye"])]
            omitted = np.sqrt((held.rmse**2).groupby(held.method).mean())
            bars = pd.DataFrame({"Same inputs": same, "Held out": omitted.loc[same.index]})
        y = np.arange(len(same))
        width = .65/len(bars.columns)
        for i, (label, values) in enumerate(bars.items()):
            shift = width*(i-(len(bars.columns)-1)/2)
            ax.barh(y+shift, 1000*values, width*.93, label=label, color=[BLUE, TEAL, ORANGE][i])
            for k, value in enumerate(values):
                ax.text(1000*value+.3, k+shift, f"{1000*value:.2f}", va="center", fontsize=9)
        limit = max(limit, bars.max().max())
        label = " radius" if stem == "envelope" else " inputs"
        ax.set(yticks=y, yticklabels=same.index, xlabel="RMSE (10⁻³ fm)", title=pool.capitalize()+label)
        ax.invert_yaxis()
    for ax in axes:
        ax.set_xlim(0, 1200*limit)
    axes[0].legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.07))
    save(fig, f"{stem}_weights.png", "combined")


def plot_selection(scores):
    """Each column has its own scale so both objectives and pools remain legible."""
    fig, axes = panels(1, 2, "Full-range estimator comparison",
                       "RMSE × 1,000   •   Radii in fm, form factors normalized   •   Outlines mark column minima")
    fig.subplots_adjust(left=.15, right=.98, top=.76, bottom=.09, wspace=.45)
    for ax, (pool, group) in zip(axes, scores.groupby("pool")):
        values = group.pivot(index="model", columns="objective", values="rmse")[["rE","rM","GE","GM"]]
        ax.grid(False)
        ax.imshow(values/values.min(), cmap="Blues_r", vmin=.8, vmax=2, aspect="auto")
        ax.set_title("Four elastic references" if pool == "empirical" else "Nine synthetic inputs", pad=12)
        ax.set_xticks(range(4), [r"$r_E$", r"$r_M$", r"$G_E$", r"$G_M/\mu_p$"])
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(values)), values.index)
        for (i, j), v in np.ndenumerate(values.to_numpy()):
            ax.text(j, i, f"{1000*v:.2f}", ha="center", va="center",
                    color="white" if v < 1.27*values.iloc[:, j].min() else "#142f48")
        for j, i in enumerate(values.to_numpy().argmin(axis=0)):
            ax.add_patch(plt.Rectangle((j-.47, i-.45), .94, .90, fill=False, ec="#ffb347", lw=2))
    save(fig, "selection.png", "combined")


def order_metrics(results, sample, sequences, cuts):
    """Pair all orders and cuts within each sequence, separately for each truth."""
    sequence = {model: i for i, series in enumerate(sequences) for model in series}
    keys = ["truth", "replica", "umax", "model"]
    groups = results.groupby(keys[:2] + [results.model.map(sequence)])
    sizes = results.groupby(keys[:2]).size()
    if (results.duplicated(keys).any() or set(results.model) != set(sequence)
            or set(results.umax) != set(cuts) or not sizes.eq(len(sequence)*len(cuts)).all()):
        raise ValueError("Incomplete or duplicate order scan")
    results["paired"] = groups.valid.transform("all")
    # A fixed grid separates changes in reconstruction from changes in coverage.
    u = np.unique(sample.loc[sample.t_abs <= min(cuts), "t_abs"])
    refs = normalized_forms(u)
    for (name, model), group in results[results.valid].groupby(["truth", "model"]):
        pred = fitted_forms(group, model, u)
        target = refs[name]
        results.loc[group.index, ["GE_mse", "GM_mse"]] = ((pred - target)**2).mean(axis=2)


def summarize_z(results):
    """Keep whole replica IDs together across truths and all five settings."""
    settings = ["order", "width", "free_slope"]
    keys = ["truth", "replica", *settings]
    counts = results.groupby("replica").size()
    if results.duplicated(keys).any() or not counts.eq(4*len(Z_REPLICAS)).all():
        raise ValueError("Incomplete or duplicated z replica panel")
    results["paired"] = results.groupby("replica").valid.transform("all")
    rows = []
    for key, group in results.groupby(["truth", *settings], sort=False):
        paired = group[group.paired]
        for ch in "EM":
            error = f"r{ch}_bias_fm"
            bias = paired[error]
            rows.append(dict(zip(["truth", *settings], key), channel=ch, attempts=len(group),
                             valid=group.valid.sum(), paired_n=len(paired),
                             rmse=np.sqrt((group.loc[group.valid, error]**2).mean()),
                             paired_bias=bias.mean(), paired_spread=bias.std(ddof=0),
                             paired_rmse=np.sqrt((bias**2).mean()),
                             paired_ff_rmse=np.sqrt((paired[f"G{ch}_rmse"]**2).mean())))
    return pd.DataFrame(rows)


def save_replicas(results, stem, sample):
    table = summarize_replicas(results, stem, sample)
    for suffix, frame in [("replicas", results), ("summary", table)]:
        if stem == "kelly":
            frame = frame.drop(columns="truth")
        frame.to_csv(OUTPUT / "combined" / f"{stem}_{suffix}.csv", index=False, float_format="%.15g")
    if stem != "z":
        plot_replicas(table, stem)


def summarize_replicas(results, stem, sample):
    if stem == "z":
        return summarize_z(results)
    if stem in ORDER_STUDIES:
        order_metrics(results, sample, *ORDER_STUDIES[stem])
    rows = []
    keys = (ENVELOPE_KEYS if stem == "envelope" else ["truth"]) + ["umax", "model"]
    for key, group in results.groupby(keys, sort=False):
        good = group[group.valid]
        for channel in "EM":
            bias = good[f"r{channel}_bias_fm"]
            error = good[f"r{channel}_err_fm"].dropna()
            rows.append(dict(zip(keys, key), channel=channel, attempts=len(group),
                             valid=len(good), flagged=good.boundary.sum(), n_error=len(error),
                             bias=bias.mean(), spread=bias.std(ddof=0), rmse=np.sqrt((bias**2).mean()),
                             mean_error=error.mean(), coverage=(bias.loc[error.index].abs() <= error).mean()))
            if stem in ORDER_STUDIES:
                paired = good[good.paired]
                mse = good[f"G{channel}_mse"]
                rows[-1].update(paired_n=len(paired), paired_chi2=paired.chi2.mean(),
                                paired_median_abs_fm=bias.loc[paired.index].abs().median(),
                                paired_rmse=np.sqrt((bias.loc[paired.index]**2).mean()),
                                ff_rmse=np.sqrt(mse.mean()),
                                paired_ff_rmse=np.sqrt(mse.loc[paired.index].mean()))
    return pd.DataFrame(rows)


def plot_envelope_scores(table):
    """Pool squared errors over the other nine inputs. Keep one row per shortlisted use."""
    chosen = ((table.channel == "E") & table.model.isin(ELECTRIC)) | (
              (table.channel == "M") & table.model.isin(MAGNETIC))
    scores = table.loc[chosen].assign(mse=lambda t: t.rmse**2)
    expected = len(RADII)**2 * 9 * len(ELECTRIC + MAGNETIC)
    if len(scores) != expected or (scores.valid != 200).any() or scores.flagged.any():
        raise FitFailure("Inspect incomplete or flagged envelope replicas before ranking")
    pooled = scores.groupby("model")[["bias", "spread", "rmse"]].agg(lambda v: np.sqrt(np.mean(v**2)))
    print(pooled.rename(columns={"bias": "rms_bias"}).assign(worst=scores.groupby("model").rmse.max()))

    fig, axes = panels(1, 2, "Radius recovery with paired experimental fluctuations",
                       "RMSE in thousandths of a fm   •   Column labels give electric then magnetic inputs   •   Darker is larger")
    fig.set_size_inches(14, 6)
    fig.subplots_adjust(left=.14, top=.74, bottom=.13, wspace=.07)
    labels = ["E   "+m for m in ELECTRIC] + ["M   "+m for m in MAGNETIC]
    for ax, keys, levels, title in zip(axes, (ENVELOPE_KEYS[2:], ENVELOPE_KEYS[:2]),
                                      (SHAPE_LABELS, RADII), ("Shape pair", "Radius pair (fm)")):
        pairs = list(product(levels, repeat=2))
        means = scores.groupby(["model", *keys]).mse.mean().unstack(keys)
        values = 1000*np.sqrt(means.loc[ELECTRIC+MAGNETIC, pairs].to_numpy())
        ax.grid(False)
        ax.imshow(values, cmap="Blues", vmin=0, vmax=70, aspect="auto")
        ax.set_title(title, pad=12)
        ax.set_xticks(range(9), [f"{e}\n{m}" for e, m in pairs])
        ax.set_yticks(range(7), labels if ax is axes[0] else [])
        ax.axhline(2.5, color="white", lw=3)
        for (i, j), v in np.ndenumerate(values):
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", color="white" if v>39 else "#102941")
    save(fig, "envelope_replicas.png", "combined")


def plot_replicas(table, stem):
    if stem == "envelope":
        return plot_envelope_scores(table)
    if stem in ORDER_STUDIES:
        return plot_orders(table, stem)
    if stem == "mixed":
        return plot_mixed(table)
    if stem == "paired":
        return plot_paired(table)
    print(table.round(4).to_string(index=False))

    fig, axes = panels(2, 2, "Radius recovery in 200 paired Kelly experiments",
                       "Top: mean fitted radius minus truth   •   Bottom: RMSE (log scale)   •   Valid fits including limit flags")
    fig.subplots_adjust(top=.75, hspace=.55, wspace=.25)
    for col, channel in enumerate("EM"):
        for model, group in table[table.channel == channel].groupby("model", sort=False):
            label = model if model.startswith("Sachs") else "Dirac/Pauli " + model
            axes[0, col].plot(group.umax, group.bias, "o-", label=label)
            axes[1, col].plot(group.umax, group.rmse, "o-")
        axes[0, col].axhline(0, color="#66737d", lw=.8)
        axes[1, col].set_yscale("log")
    finish_scan(fig, axes, ["Bias (fm)", "RMSE (fm)"], "kelly_replicas.png")


def plot_orders(table, stem):
    sequences, cuts = ORDER_STUDIES[stem]
    scan = len(cuts) > 1
    title = "Radius recovery by upper |t| limit" if scan else "Radius recovery by fit order"
    note = "Equal weight per empirical input" if scan else "Same successful draws within each triple"
    fig, axes = panels(3, 3, title, f"RMSE (fm) for the varied channel   •   {note}   •   Log scale")
    fig.subplots_adjust(hspace=.65, wspace=.26, top=.79)
    if scan:
        fig.supxlabel("Upper |t| limit (GeV²)", fontsize=11)
    for i, (ax, series) in enumerate(zip(axes.flat, sequences)):
        channel = "E" if i % 3 == 0 else "M"
        subset = table[(table.channel == channel) & table.model.isin(series)]
        if scan:
            # Pool squared errors across truths before taking the square root.
            scores = subset.pivot(index="truth", columns=["model", "umax"], values="paired_rmse")
            pooled = np.sqrt((scores**2).mean(skipna=False)).unstack("model")
            for n, model in enumerate(series, 2):
                ax.plot(cuts, pooled[model], "o-", color=[BLUE, TEAL, ORANGE][n-2], label=f"Order {n}", ms=4)
        else:
            for (name, group), color in zip(subset.groupby("truth", sort=False), [BLUE, TEAL, ORANGE, "#854589"]):
                ax.plot([2, 3, 4], group.set_index("model").loc[series, "paired_rmse"],
                        "o-", color=color, label=name, ms=4)
        # Keep extreme extrapolations visible even when the curves look regular.
        upper = pooled.max().max() if scan else subset.paired_rmse.max()
        ticks = [.01, .03, .1, .3] if upper <= .3 else [.01, .1, 1, 10, 100, 1000]
        ax.set_yscale("log")
        ax.set_xticks(cuts if scan else [2, 3, 4], labels=[f"{c:.2f}" for c in cuts] if scan else None)
        ax.set_yticks(ticks, labels=[f"{v:g}" for v in ticks])
        ax.set_ylim(min(.007, .7*subset.paired_rmse.min()), max(.35, 1.6*upper))
        ax.minorticks_off()
        e, m = series[0].split("/")
        pair = f"{e[:-1]}n / {m}" if channel == "E" else f"{e} / {m[:-1]}n"
        ax.set_title(f"$r_{channel}$    {pair}", fontsize=11)
    handles, labels = axes[-1, 0].get_legend_handles_labels()
    axes[0, 0].legend(handles, labels, loc="lower left", bbox_to_anchor=(0, 1.18), ncol=4, frameon=False)
    save(fig, f"{stem}_replicas.png", "combined")


def plot_mixed(table):
    """One column per truth. Read down a column to compare all nine joint fits."""
    fig, axes = plt.subplots(1, 2, figsize=(20, 7.4), sharey=True)
    fig.subplots_adjust(left=.09, right=.985, top=.75, bottom=.18, wspace=.06)
    fig.text(.055, .92, "Radius recovery from native elastic fits and synthetic shapes",
             fontsize=19, weight="bold", color="#142f48")
    fig.text(.055, .86, "RMSE in 10⁻³ fm   •   200 paired replicas   •   Rows give the electric / magnetic fit   •   Outlines mark column minima", fontsize=12)
    inputs = list(product(B_VALUES, repeat=2))
    refs = list(elastic_forms(0.))
    names = refs + [truth_label(e, m) for e, m in inputs]
    labels = refs + [f"{e:.1f}\n{m:.1f}" for e, m in inputs]
    for ax, channel, title in zip(axes, "EM", ["Electric radius", "Magnetic radius"]):
        scores = table[table.channel == channel].pivot(index="model", columns="truth", values="rmse")
        values = 1000*scores.loc[list(PAIRS), names].to_numpy()
        ax.imshow(values, cmap="Blues_r", norm=matplotlib.colors.LogNorm(8, 85), aspect="auto")
        ax.set_title(title, weight="bold", pad=11)
        ax.set_xticks(range(len(labels)), labels, fontsize=9)
        ax.set_yticks(range(len(PAIRS)), [m.replace("/", " / ") for m in PAIRS])
        for edge in range(len(refs), len(names), len(B_VALUES)):
            ax.axvline(edge-.5, color="white", lw=2)
        for (i, j), v in np.ndenumerate(values):
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=10,
                    color="white" if v < 24 else "#132c42")
        for j, i in enumerate(values.argmin(axis=0)):
            ax.add_patch(plt.Rectangle((j-.46, i-.45), .92, .9, fill=False, ec="#ffa82e", lw=2))
    fig.supxlabel(r"First four columns use native radii   •   Synthetic inputs show $B_E$ above $B_M$", y=.035)
    save(fig, "mixed_replicas.png", "combined")


def plot_paired(table):
    fig, axes = plt.subplots(2, 4, figsize=(15, 7), sharex=True, sharey="row")
    fig.subplots_adjust(left=.08, right=.98, top=.79, bottom=.14, wspace=.08, hspace=.16)
    fig.suptitle("Radius RMSE across four generating functions", fontsize=18, weight="bold")
    for col, (truth, panel) in enumerate(table.groupby("truth", sort=False)):
        axes[0, col].set_title(truth)
        for row, channel in enumerate("EM"):
            ax = axes[row, col]
            for model, group in panel[panel.channel == channel].groupby("model", sort=False):
                label = model if model.startswith("Sachs") else "Dirac/Pauli " + model
                ax.plot(group.umax, group.rmse, "o-", label=label)
            ax.set(xticks=CUTS, yscale="log")
            ax.grid(alpha=.25, which="both")
            if not col:
                ax.set_ylabel(fr"$r_{channel}$ RMSE (fm)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="center", bbox_to_anchor=(.5, .89),
               ncol=len(MODELS), frameon=False)
    fig.supxlabel(r"Upper $|t|$ cut (GeV$^2$)   •   200 paired replicas   •   Log scale, including flagged minima", y=.035)
    save(fig, "paired_replicas.png", "combined")


def plot_cutoffs(scan):
    fig, axes = panels(2, 2, "How much leverage do the higher |t| points provide?",
                       "Top: largest absolute bias across nine fixed-curvature inputs   •   Bottom: local errors on Kelly input")
    fig.subplots_adjust(top=.75, hspace=.55, wspace=.25)
    for model, group in scan.groupby("model", sort=False):
        higher = group[group.study == "higher_orders"].groupby("umax")
        kelly = group[group.study == "Kelly"]
        label = model if model.startswith("Sachs") else "Dirac/Pauli " + model
        for col, channel in enumerate("EM"):
            worst = higher[f"r{channel}_bias_fm"].apply(lambda v: v.abs().max())
            axes[0, col].plot(worst, "o-", label=label)
            axes[1, col].plot(kelly.umax, kelly[f"r{channel}_err_fm"], "o-")
    for ax in axes.flat:
        ax.set_ylim(bottom=0)
    finish_scan(fig, axes, ["Max. absolute bias (fm)", "Local error (fm)"], "cutoff_scan.png")


def finish_scan(fig, axes, labels, filename):
    for (row, col), ax in np.ndenumerate(axes):
        ax.set(xticks=CUTS, xlabel=r"Upper $|t|$ cut (GeV$^2$)", ylabel=labels[row],
               title=["Electric", "Magnetic"][col])
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="center", bbox_to_anchor=(.5, .83),
               ncol=len(MODELS), frameon=False)
    save(fig, filename, "combined")


def report_grid(results, radius, shapes, stem, title):
    print(title)
    # Range across the other channel, with this channel's true shape held fixed.
    for channel in ("E", "M"):
        fixed = results.groupby(["model", "truth_" + channel])[f"r{channel}_fm"]
        print(f"Recovered r{channel} span (fm) at each fixed {channel} shape")
        print((fixed.max() - fixed.min()).unstack().round(5))
    results.to_csv(OUTPUT / "combined" / f"{stem}.csv", index=False, float_format="%.15g")
    plot_curvature(results, radius, shapes, stem, title)


def plot_curvature(results, radius, shapes, stem, title):
    """Read across a row to change only GM, down a column to change only GE."""
    fig, axes = plt.subplots(2, results.model.nunique(), figsize=(15, 7), sharex=True, sharey=True)
    fig.subplots_adjust(left=.12, right=.98, top=.79, bottom=.12, wspace=.12, hspace=.18)
    fig.text(.06, .92, title,
             fontsize=19, weight="bold", color="#142f48")
    fig.text(.06, .86, f"Input radii {radius:.2f} fm   •   Bias in 10⁻³ fm   •   Blue below input, red above   •   * Parameter at limit",
             fontsize=12)
    for col, (model, group) in enumerate(results.groupby("model", sort=False)):
        axes[0, col].set_title(model if "/" in model or model.startswith("Sachs") else "Dirac/Pauli " + model)
        for row, channel in enumerate("EM"):
            ax = axes[row, col]
            n = len(shapes)
            bias = 1000*group[f"r{channel}_bias_fm"].to_numpy().reshape(n, n)
            ax.imshow(bias, cmap="RdBu_r", norm=matplotlib.colors.SymLogNorm(10, vmin=-250, vmax=250))
            ax.set_xticks(range(n), [str(name)[:3] for name in shapes])
            ax.set_yticks(range(n), shapes)
            if not col:
                ax.set_ylabel(fr"$r_{channel}$ bias" + "\nElectric input")
            for (i, j), value in np.ndenumerate(bias):
                star = "*" if group.boundary.iloc[n*i+j] else ""
                ax.text(j, i, f"{round(value)}{star}", ha="center", va="center",
                        color="white" if abs(value) >= 40 else "#132c42", fontsize=12)
    fig.supxlabel("Magnetic input shape", y=.025)
    save(fig, f"{stem}.png", "combined")


def elastic_forms(u):
    """Central GE and GM/mu_p. Polynomial coefficients run from low to high order."""
    poly = np.polynomial.polynomial.polyval
    ge, gm = kelly_proton(-u)
    # Arrington, Melnitchouk and Tjon (2007), Table I.
    tau = u/(4*MP**2)
    amt_e = poly(tau, [1, 3.439, -1.602, .068])/poly(tau, [1, 15.055, 48.061, 99.304, .012, 8.650])
    amt_m = poly(tau, [1, -1.465, 1.260, .262])/poly(tau, [1, 9.627, 0, 0, 11.179, 13.245])
    # Bernauer thesis, Appendix J.1, polynomial times standard dipole.
    gd = (1 + u/.71)**-2
    mainz_e = gd*poly(u, [1, -.4980, 5.4592, -34.7281, 124.3173, -262.9808, 329.1395, -227.3306, 66.6980])
    mainz_m = gd*poly(u, [1, .2472, -4.9123, 29.7509, -84.0430, 129.3256, -111.1068, 49.9753, -9.1659])
    # Ye et al. (2018), central z coefficients from the historical extractor.
    z = z_map(u, t0=-.7)
    ye_e = poly(z, [.23916, -1.10986, 1.44438, .47957, -2.28689, 1.12663, 1.25062,
                    -3.63102, 4.08222, .50410, -5.08512, 3.96774, -.98153])
    ye_m = poly(z, [.26414, -1.09531, 1.21855, .66114, -1.40568, -1.35642, 1.44703,
                    4.23567, -5.33405, -2.91630, 8.70740, -5.70700, 1.28081])
    return {"Kelly": (ge, gm/MU_P), "AMT": (amt_e, amt_m),
            "Bernauer": (mainz_e, mainz_m), "Ye": (ye_e, ye_m)}


def elastic_series(step=.01):
    """Extract G(u)/G(0) = 1 - x + C x² - D x³ + ... with x = slope*u."""
    u = step*np.exp(2j*np.pi*np.arange(32)/32)
    for name, pair in elastic_forms(u).items():
        for channel, values in enumerate(pair):
            # Cauchy's formula: average G(u)/u^k on a circle to isolate order k.
            norm, linear, quadratic, cubic = [np.mean(values/u**k).real for k in range(4)]
            slope = -linear/norm
            yield name, channel, norm, slope, quadratic/(norm*slope**2), -cubic/(norm*slope**3)


def native_targets(u, we, wm):
    """Keep native slopes and measured u. Correct only coefficient rounding at zero."""
    if u.max() > 1:
        raise ValueError("Bernauer polynomial limited to 1 GeV²")
    origins = {(name, i): (norm, slope) for name, i, norm, slope, *_ in elastic_series()}
    for name, (ge, gm) in elastic_forms(u).items():
        if name == "Kelly":  # Already included as the original reference.
            continue
        ne, se = origins[name, 0]
        nm, sm = origins[name, 1]
        yield name, (bh_target(we, wm, ge/ne, gm/nm), slope_radii(se, sm))


def scaled_reference(u, name, channel, norm, scale):
    # Never evaluate the Mainz polynomial past its native 1 GeV² endpoint.
    q = u[u*scale <= 1] if name == "Bernauer" else u
    return q, elastic_forms(q*scale)[name][channel]/norm


RADII = (.84, .86, .88)
WIDE_RADII = (.80, .84, .88, .92)
WIDE_SEED = 4501
ENVELOPE_PAD = .05  # Fraction of the original local width added on each side.


def envelope(u, radius, channel, extra=0.):
    x = u*radius**2/(6*HBARC**2)
    dip = benchmark_shapes(x)[1]
    low = modified_dipole(x, dip, .10, .8)
    upper = {"E": (.60, 1.5), "M": (.35, 1.)}
    high = modified_dipole(x, dip, *upper[channel])
    pad = ENVELOPE_PAD*(high-low)
    # The optional spacelike stress test leaves the normalization, slope and midpoint intact.
    return {"Low": (low-pad)*(1-extra*u**2), "Mid": (low+high)/2, "High": (high+pad)*(1+extra*u**2)}


ENVELOPE_KEYS = ["rE_true_fm", "rM_true_fm", "truth_E", "truth_M"]
ERROR_COLUMNS = ENVELOPE_KEYS + ["model", "replica", "valid", "boundary", "rE_bias_fm", "rM_bias_fm"]


def envelope_targets(sample, control=False, *, pairs=None):
    """Cross the two radii independently of the two shapes. The .85 control is noiseless."""
    u, we, wm = sample[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    radii = list(product(RADII, repeat=2) if pairs is None else pairs)
    if control:
        radii.append((BENCHMARK_RADIUS, BENCHMARK_RADIUS))
    for re, rm in radii:
        electric, magnetic = envelope(u, re, "E"), envelope(u, rm, "M")
        for (e, ge), (m, gm) in product(electric.items(), magnetic.items()):
            yield (re, rm, e, m), bh_target(we, wm, ge, gm)


def shortlist_fits(data, truth=None, *, primary_only=False):
    """Use identical multistarts and nested IP2 seed for noiseless and measured fits."""
    fits = {}
    models = [ELECTRIC[2], *PRIMARY.values()] if primary_only else [*reversed(ELECTRIC), *MAGNETIC]
    for model in models:
        seed = fits[IP3_PAIRS[model]] if model in IP3_PAIRS else None
        fit = shape_fit(data, model, truth, truth is None, nested=seed)
        if seed and fit["chi2"] > seed["chi2"] + 1e-7:
            raise FitFailure("missed nested minimum")
        fits[model] = fit
        yield model, fit


def envelope_study(sample):
    sample = revised_scales(sample)
    rows = []
    for key, target in envelope_targets(sample, control=True):
        for model, fit in shortlist_fits(sample.assign(target=target), key[:2]):
            rows.append(dict(zip(ENVELOPE_KEYS, key), model=model, **fit))
    results = pd.DataFrame(rows)
    results.to_csv(OUTPUT/"combined"/"envelope_fits.csv", index=False, float_format="%.15g")
    central = results[(results.rE_true_fm == .86) & (results.rM_true_fm == .86)]
    plot_curvature(central, .86, SHAPE_LABELS, "envelope_bias", "Noiseless radius bias by input shape and fit pair")
    check_envelope(sample.t_abs.to_numpy())
    return results


def check_envelope(measured):
    u = np.unique(np.r_[np.linspace(0, measured.max(), 10001), measured])
    fig, axes = panels(1, 2, "Synthetic shapes and elastic references",
                       "Radii matched to 0.86 fm   •   Shading includes the margin   •   Dotted line marks first measurement")
    fig.set_size_inches(12, 5.6)
    fig.subplots_adjust(top=.73, wspace=.22, bottom=.14)
    rows = []
    refs = list(elastic_series())
    for radius in (*RADII, BENCHMARK_RADIUS):
        for i, ch in enumerate("EM"):
            low, mid, high = envelope(u, radius, ch).values()
            if np.any(low > high) or any(g[0] != 1 or g.min() <= 0 or np.any(np.diff(g) > 0)
                                         for g in (low, mid, high)):
                raise ValueError("Invalid synthetic envelope")
            ax = axes[i]
            if radius == .86:
                ax.fill_between(u, 100*(low/mid-1), 100*(high/mid-1), color="#cce5ed")
                ax.axhline(0, color="#596775", lw=.8)
                ax.axvline(measured.min(), color="#596775", ls=":")
                ax.set(xlim=(0, u.max()), xlabel=LABEL["t_abs"], title=["Electric", "Magnetic"][i])
                ax.set_prop_cycle(color=[BLUE, ORANGE, TEAL, "#844698"], linestyle=["-", "--", "-", "-."])
            for name, channel, norm, slope, *_ in refs:
                if channel != i:
                    continue
                q, g = scaled_reference(u, name, i, norm, radius**2/(6*HBARC**2*slope))
                n = len(q)
                outside = (g < low[:n]-1e-12) | (g > high[:n]+1e-12)
                points = np.isin(q, measured)
                rows.append(dict(radius_fm=radius, channel=ch, reference=name, umax=q[-1],
                                 grid=n, outside=outside.sum(), measured=points.sum(),
                                 measured_outside=outside[points].sum()))
                if radius == .86:
                    ax.plot(q, 100*(g/mid[:n]-1), label=name, lw=2)
    axes[0].set_ylabel("Difference from midpoint (%)")
    axes[0].legend(loc="center", bbox_to_anchor=(.5, .80), bbox_transform=fig.transFigure, ncol=4, frameon=False)
    save(fig, "envelope.png", "combined")
    pd.DataFrame(rows).to_csv(OUTPUT/"combined"/"envelope_coverage.csv", index=False)


def compare_elastic(sample, radius):
    """Rescale the argument to match slopes, then use the full functions at finite u."""
    low, high = sample.t_abs.min(), sample.t_abs.max()
    fig, axes = panels(2, 2, "Elastic references at a common radius",
                       f"Both radii set to {radius:.2f} fm   •   Shading spans exponential to dipole   •   Dotted line marks first data")
    fig.subplots_adjust(top=.74, hspace=.58, wspace=.24)
    for ax in axes.flat:
        ax.set_prop_cycle(color=[BLUE, ORANGE, TEAL, "#844698"], linestyle=["-", "--", "-", "-."])
    u = np.unique(np.r_[np.linspace(0, high, 601), sample.t_abs, .45])
    exp, dip = benchmark_shapes(u * radius**2 / (6*HBARC**2))
    measured = np.isin(u, sample.t_abs)
    rows = []
    for name, channel, norm, slope, c, d in elastic_series():
        native = HBARC*np.sqrt(6*slope)
        scale = (radius/native)**2
        # Stop at native 1 GeV² for the Mainz polynomial.
        limit = min(high, 1/scale) if name == "Bernauer" else high
        q, g = scaled_reference(u, name, channel, norm, scale)
        keep = slice(len(q))
        delta = 100*(g/dip[keep] - 1)
        points = measured[keep]
        rows.append(dict(reference=name, channel="EM"[channel], G0=norm, native_fm=native,
                         minus_slope_GeV2_inv=slope, C=c, D=d, matched_fm=radius, scale=scale,
                         u_limit=limit, n_unique_u=points.sum(), above_dipole=(delta[points]>0).sum(),
                         below_exp=(g[points]<exp[keep][points]).sum(),
                         pct_at_first=delta[q == low].item(), pct_at_045=delta[q == .45].item()))
        for ax, end in zip(axes[:, channel], [low, high]):
            ax.plot(q[q <= end], delta[q <= end], lw=2, label=name)

    for row, end in enumerate([low, high]):
        show = u <= end
        for ax, label in zip(axes[row], [r"$G_E$", r"$G_M/\mu_p$"]):
            ax.fill_between(u[show], 100*(exp[show]/dip[show]-1), 0, color="#dce5ec", zorder=-1)
            ax.axhline(0, color="#465966", lw=.8)
            ax.axvline(low, color="#465966", ls=":")
            ax.set(xlim=(0, end), xlabel=LABEL["t_abs"], ylabel="Difference from dipole (%)",
                   title=label + ("   /   Below first measurement" if row == 0 else "   /   Full range"))
    axes[0, 0].legend(loc="center", bbox_to_anchor=(.5, .83), bbox_transform=fig.transFigure,
                      ncol=4, frameon=False)
    save(fig, "elastic_shapes.png", "combined")
    table = pd.DataFrame(rows)
    print(table.round(5).to_string(index=False))
    table.to_csv(OUTPUT / "combined" / "elastic_shapes.csv", index=False, float_format="%.15g")


# Draft checks. Use the historical model definitions and one noise field for all cells.
STRESS_RADII = (.72, .76, .80, .84, .88, .92)


def grid_solver(data, model, allowance=.05, *, paired=False):
    """Profile the six pulls in bulk. Rows must form contiguous experiment blocks."""
    shape, _, start = SHAPE_MODELS[model]
    # Compare the measured-value weight to a fixed reference on identical rows.
    if allowance == "Kelly":
        sigma, groups = error_model(data, 0.)
        sigma = np.hypot(sigma, .05*data.bh_kelly.to_numpy())
    else:
        sigma, groups = error_model(data, allowance)
    blocks = sorted((idx for _, idx, _, _ in groups), key=lambda i: i[0])
    np.testing.assert_array_equal(np.concatenate(blocks), np.arange(len(data)))
    first = np.array([i[0] for i in blocks])
    block = np.searchsorted(first, np.arange(len(data)), side="right")-1
    frac = data.norm_fraction.to_numpy()
    t, we, wm = data[["t", "bh_wE", "bh_wM"]].to_numpy().T
    we, wm = we/sigma, wm/sigma
    ep = ep_predictor(data) if "ep_d" in data else None
    max_t = -min(t)
    initial = np.array(list(start.values()))
    seeds = [initial]
    if model == PRIMARY["E"]:
        seeds.append(np.array([5., 3., -1., .5, 4.]))
    if model.startswith("CF2"):
        seeds.append(np.array([4., 3., -.8/max_t, .5]))

    if paired and model == FF_MODEL:
        # Difficult magnetic CF fits can have two local minima.
        seeds.extend([np.array([4., 2.8, -2., -.93/max(max_t, 1.)]),np.array([2.,4.,1.,-.4])])

    def solve(y):
        def residual(p):
            ge, gm = shape(t, *p)
            bh = we*ge**2 + wm*gm**2 if ep is None else ep(ge, gm)/sigma
            response = frac*bh
            diff = obs-bh
            pull = np.add.reduceat(response*diff, first)/(1+np.add.reduceat(response**2, first))
            return np.concatenate((diff-pull[block]*response, pull))

        obs = y/sigma
        # Trial steps may cross the pole. Accept only regular final solutions below.
        with np.errstate(invalid="ignore"):
            fits = [least_squares(residual, seed, method="lm", ftol=1e-10) for seed in seeds]
        best = min(fits, key=lambda f: f.cost)
        p = best.x
        # Require a physical, regular solution over the entire fitted interval.
        ok = best.success and min(p[:2]) > 0
        for k, family_name in enumerate(model.split("/")):
            if family_name.startswith("IP"):
                ok &= positive_polynomial(max_t, p[k], p[k+2], *p[4:])
            elif family_name == "CF2":
                ok &= 1+max_t*p[k+2] > 0
            else:
                ok &= p[k+2] >= 0
        if paired and not ok:
            # Zero slopes are admissible in a hall comparison. Recover the constrained
            # minimum when an unconstrained solution would leave the physical domain.
            return paired_boundary(residual, seeds, model, max_t)
        return p if ok else np.full(len(p), np.nan)
    return solve


def stress_pair(data, pair, count=200):
    """One radius pair, all nine shapes and the same 200 paired noise IDs."""
    noise, scales, _ = replica_noise(data, count, WIDE_SEED)
    solve = {name: grid_solver(data, name) for name in ELECTRIC+MAGNETIC}
    rows = []
    for key, bh in envelope_targets(data, pairs=[pair]):
        truth = ff_values(*input_forms(FF_GRID, key))
        targets = bh*scales+noise
        fitted = {model: np.array([fit(y) for y in targets]) for model, fit in solve.items()}
        masks = {k: np.isfinite(p).all(axis=1) for k, p in fitted.items()}
        valid = np.logical_and.reduce(list(masks.values()))
        if not valid.any():
            raise FitFailure(f"No common draws at {key}")
        for model, p in fitted.items():
            shape = SHAPE_MODELS[model][0]
            ge, gm = np.stack([shape(-FF_GRID, *q) for q in p[valid]], axis=1)
            err = 100*(ff_values(ge, gm/MU_P)/truth-1)
            sq = np.mean(err**2, axis=(0,2))
            re, rm = slope_radii(*p[valid,:2].T)
            rows.append(dict(zip(ENVELOPE_KEYS, key), model=model, valid=masks[model].sum(), common=valid.sum(),
                             E=np.mean((re-key[0])**2), M=np.mean((rm-key[1])**2),
                             GE=sq[0], GM=sq[1], R=sq[2]))
    return pd.DataFrame(rows)


def expanded_grid():
    """Average over an equally weighted grid, keeping only shared successful draws."""
    data = revised_scales(normalization_sample(), georges=GEORGES_PRIORS[GEORGES_A])
    with ProcessPoolExecutor(max_workers=6) as pool:
        jobs = [pool.submit(stress_pair, data, pair) for pair in product(STRESS_RADII, repeat=2)]
        cells = pd.concat([job.result() for job in jobs], ignore_index=True)
    cells.to_csv(OUTPUT/"combined"/"expanded_grid.csv", index=False)
    print(cells.groupby("model")[["E", "M", "GE", "GM", "R"]].mean().pow(.5))


def cut_sample():
    """Use one row order and the same scale decomposition in all cut studies."""
    cache = pd.read_csv(OUTPUT/"combined"/"gk16_points.csv", float_precision="round_trip")
    data = revised_scales(aligned_gk16(cache), georges=GEORGES_PRIORS[GEORGES_A])
    return data[data.scale_ok]


def cut_parameters(sample, allowance, targets):
    """Keep only the IP3 electric slope and the four IP2/CF2 coefficients."""
    electric = grid_solver(sample, PRIMARY["E"], allowance)
    joint = grid_solver(sample, FF_MODEL, allowance)
    return np.array([[electric(y)[0], *joint(y)] for y in targets])


def cut_values(params, grid):
    """Map the fits to two radii followed by GE, GM and R on the same grid."""
    re, rm = slope_radii(params[..., 0], params[..., 2])
    ge, gm = SHAPE_MODELS[FF_MODEL][0](-grid, *np.moveaxis(params[..., 1:, None], -2, 0))
    forms = ff_values(ge, gm/MU_P).reshape(*re.shape, -1)
    return np.concatenate((re[..., None], rm[..., None], forms), axis=-1)


def threshold_fit(sample, allowance, targets, grid=PROFILE_GRID, *, average=False):
    params = cut_parameters(sample, allowance, targets)
    values = cut_values(params, grid)
    if average:
        # Keep a draw only if both electric fits pass. Average radii, never slopes.
        partner = grid_solver(sample, E_PAIR[1], allowance)
        other = np.array([partner(y)[0] for y in targets])
        values[:, 0] = (values[:, 0]+np.sqrt(6*HBARC**2*other))/2
    return values


def observable_names(grid):
    return ["rE", "rM"]+[f"{k}_{t:g}" for k in ("GE", "GM", "R") for t in grid]


def threshold_study(average=False):
    """Change one assumption at a time. Draw before cutting to preserve shared errors."""
    folder = OUTPUT/"combined"
    if average:
        folder /= "average"
        folder.mkdir(exist_ok=True)
    data = cut_sample()
    net = data.net_nonbh_frac.abs()
    nominal = net <= .05
    # Earlier output labels are immutable. B was the cancellation class.
    cases = data.bh_case_5pct.map({"A": "A", "mixed": "B", "B": "C"})
    cuts = [5.] + [c for c in np.arange(1., 10.25, .25) if c != 5.]
    tests = [(f"cut {c:g}", net <= c/100, .05) for c in cuts]
    tests += [(f"weight {w:g}", nominal, w/100) for w in (0, 2.5, 7.5, 10)]
    tests += [(k, nominal & cases.isin(list(k)), .05) for k in ("A", "AB", "C")]
    tests += [("reference weight", nominal, "Kelly"),
              ("A prime", nominal & data.strict_5pct, .05),
              ("both", nominal & data.GK16_passed, .05),
              ("GK16", data.GK16_passed, .05),
              ("omit Jo B", nominal & ~(data.dataset.eq("jo2015") & cases.eq("B")), .05)]
    noise, scales, _ = replica_noise(data, 200, seed=6701)
    signals = data[["bh_kelly", "KM15", "GK16"]].to_numpy().T
    targets = np.vstack([data.cross_section.to_numpy(), *(s*scales+noise for s in signals)])
    names = observable_names(PROFILE_GRID)
    rows = []
    with ProcessPoolExecutor(max_workers=5) as pool:
        jobs = [pool.submit(threshold_fit, data[mask], allowance, targets[:, mask], average=average)
                for _, mask, allowance in tests]
        results = [job.result() for job in jobs]
    for (label, mask, allowance), result in zip(tests, results):
        sample = data[mask]
        if label == "cut 5":
            baseline = result
        gk_overlap = np.nan
        if label.startswith("cut "):
            gk_overlap = (abs(1-sample.bh_kelly/sample.GK16) <= float(label[4:])/100).mean()
        for kind, block in zip(("BH", "KM15", "GK16"), np.split(np.arange(1,len(targets)),3)):
            for j, name in enumerate(names):
                x = result[block, j]
                diff = x-baseline[block, j]
                shift = x-result[1:201,j]
                # A missing constituent invalidates the pair. Empty comparisons
                # have no measured exceedance rate, even if the raw count is zero.
                valid, paired, injected = [v[np.isfinite(v)] for v in (x, diff, shift)]
                observed = abs(result[0,j]-baseline[0,j])
                rows.append(dict(test=label, n=len(sample), gk_overlap=gk_overlap, source=kind, observable=name,
                    data=result[0,j], valid=len(valid), mean=valid.mean() if len(valid) else np.nan,
                    sd=valid.std(ddof=1) if len(valid)>1 else np.nan,
                    paired_mean=paired.mean() if len(paired) else np.nan,
                    paired_sd=paired.std(ddof=1) if len(paired)>1 else np.nan, paired_n=len(paired),
                    abs_ge=(abs(paired)>=observed).sum() if len(paired) and np.isfinite(observed) else np.nan,
                    injection=injected.mean() if len(injected) else np.nan, injection_n=len(injected)))
    # Save paired radius curves so a flat segment can be tested as a whole.
    curves = np.array(results[:len(cuts)])[:, :, :2]
    np.savez_compressed(folder/"cut_radii.npz", cuts=cuts, curves=curves)
    plateau_check(cuts, curves)
    small_radius_check(data[nominal], noise[:, nominal], scales[:, nominal], folder, average)
    table = pd.DataFrame(rows)
    table.to_csv(folder/"threshold_tests.csv", index=False)
    print(table.query("source=='BH' and observable in ['rE','rM']").pivot(
        index="test", columns="observable", values=["n","data","valid","sd"]).round(5))


def km15_residual(data):
    """At fixed CFFs recompute interference for each pair of physical GE and GM."""
    weights = interference_weights(data)

    def residual(ge, gm):
        return data.km15_dvcs.to_numpy()+elastic_interference(data, weights, ge, gm)

    np.testing.assert_allclose(data.bh_kelly+residual(data.GE_kelly, data.GM_kelly),
                               data.KM15, rtol=1e-8)
    return residual


def small_radius_check(data, noise, scales, folder, average):
    """Keep the KM15 mask. Recompute interference as well as BH for each truth."""
    u = data.t_abs.to_numpy()
    residual = km15_residual(data)
    actual = data.cross_section.to_numpy()
    re, rm = .84087, KELLY_RADII[1]
    shapes = {(e, m): (ge, MU_P*gm) for e, ge in envelope(u, re, "E").items()
              for m, gm in envelope(u, rm, "M").items()}
    shapes["Kelly scaled", "Kelly"] = (kelly_proton(-u*(re/KELLY_RADII[0])**2)[0], data.GM_kelly.to_numpy())
    rows = []
    for (e, m), (ge, gm) in shapes.items():
        bh = data.bh_wE.to_numpy()*ge**2+data.bh_wM.to_numpy()*gm**2
        for source, signal in [("BH", bh), ("KM15", bh+residual(ge,gm))]:
            targets = np.vstack([actual, signal*scales+noise])
            for cut in (4, 5):
                keep = data.net_nonbh_frac.abs() <= cut/100
                fit = threshold_fit(data[keep], .05, targets[:, keep], grid=np.array([.5]), average=average)
                names = ["rE", "rM", "GE_0.5", "GM_0.5", "R_0.5"]
                if e=="Kelly scaled":
                    ge0 = kelly_proton(-.5*(re/KELLY_RADII[0])**2)[0]
                    gm0 = kelly_proton(-.5)[1]
                else:
                    ge0, gm0 = envelope(.5, re, "E")[e], MU_P*envelope(.5, rm, "M")[m]
                for j, (name, truth) in enumerate(zip(names, [re, rm, ge0, gm0, MU_P*ge0/gm0])):
                    r = fit[1:,j]
                    rows.append(dict(electric=e, magnetic=m, source=source, cut=cut,
                        observable=name, truth=truth, valid=np.isfinite(r).sum(), mean=np.nanmean(r),
                        sd=np.nanstd(r, ddof=1), mse=np.nanmean((r-truth)**2),
                        observed=fit[0,j], at_least_observed=(r>=fit[0,j]).sum()))
    pd.DataFrame(rows).to_csv(folder/"small_radius.csv", index=False)


def plateau_check(cuts, curves):
    """Search each complete scan for the flattest 2.5 percentage-point window."""
    idx = np.argsort(cuts)
    x, r = np.asarray(cuts)[idx], curves[idx]
    np.testing.assert_allclose(np.diff(x), .25)
    windows = np.lib.stride_tricks.sliding_window_view(r, 11, axis=0)
    spans = np.ptp(windows, axis=-1)
    for j, name in enumerate(("rE", "rM")):
        i = spans[:, 0, j].argmin()
        observed = spans[i, 0, j]
        print(name, "minimum span", observed, "between", x[i], "and", x[i+10])
        for source, trial in zip(("BH", "KM15", "GK16"), np.split(spans[:, 1:, j], 3, axis=1)):
            shortest = trial.min(axis=0)
            print(source, "as flat anywhere", (shortest <= observed).sum(), "of", np.isfinite(shortest).sum())


# Step 68. All cuts are percentages. The last test point stays within even the 1% sample.
STABILITY_CUTS = np.arange(1., 7.01, .25)
STABILITY_GRID = np.r_[PROFILE_GRID[:-1], .89]
STABILITY_DIR = OUTPUT/"combined"/"stability"
PILOT, TRIALS = 1000, 200


def stability_signals(data):
    """Split by truth before fitting. Every signal uses the same Kelly/KM15 masks."""
    u, we, wm = data[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    residual = km15_residual(data)
    # Inner grid for calibration. Reserve two local tests and two opposite corners.
    pairs = {"calibration": list(product((.84, .88), repeat=2)),
             "small": [(.84087, KELLY_RADII[1])], "large": [(.915, .857)],
             "corners": [(.80, .92), (.92, .80)]}
    empirical = {k: r for k, (_, r) in empirical_targets(data).items()}
    shapes = list(product(SHAPE_LABELS, repeat=2))
    for group, radii in [*pairs.items(), ("elastic", None)]:
        keys = empirical if radii is None else (r+s for r in radii for s in shapes)
        for key in keys:
            re, rm = empirical[key] if radii is None else key[:2]
            label = key if radii is None else "/".join(map(str, key))
            truth = np.r_[re, rm, ff_values(*input_forms(STABILITY_GRID, key)).ravel()]
            ge, gm = input_forms(u, key)
            bh = bh_target(we, wm, ge, gm)
            yield group, label, "BH", truth, bh
            yield group, label, "KM15", truth, bh+residual(ge, MU_P*gm)
            if key == "Kelly":
                yield group, label, "GK16", truth, data.GK16.to_numpy()


def fit_cut_block(sample, signals, noise, scales):
    """Reuse the complete point and scale draws across all truths in this block."""
    return np.stack([cut_parameters(sample, .05, s*scales+noise) for s in signals])


def stability_draws():
    """Store coefficients once. Replaying alternative cut rules needs no new fits."""
    data = cut_sample()
    data = data[data.net_nonbh_frac.abs() <= STABILITY_CUTS[-1]/100]
    groups, labels, sources, truths, signals = map(np.array, zip(*stability_signals(data)))
    train = groups == "calibration"
    cuts = STABILITY_CUTS
    masks = [data.net_nonbh_frac.abs().to_numpy() <= c/100 for c in cuts]
    for keep in masks:
        u = data.t_abs.to_numpy()[keep]
        assert u.min() <= STABILITY_GRID.min() and u.max() >= STABILITY_GRID.max()

    # Independent pilot, calibration and validation noise IDs. Within a split,
    # draw on the union once, before any cut, keeping the same scale per experiment.
    pilot = np.empty((PILOT, len(cuts), 5))
    draws = np.empty((len(groups), TRIALS, len(cuts), 5))
    data_fit = np.stack([cut_parameters(data[k], .05, [data.cross_section.to_numpy()[k]])[0] for k in masks])
    with ProcessPoolExecutor(max_workers=6) as pool:
        for seed, ids in [(6801, None), (6802, np.flatnonzero(train)), (6803, np.flatnonzero(~train))]:
            noise, scales, _ = replica_noise(data, PILOT if ids is None else TRIALS, seed)
            jobs = []
            blocks = [None] if ids is None else np.array_split(ids, 6)
            for i, k in enumerate(masks):
                for block in blocks:
                    y = data.bh_kelly.to_numpy()[None, k] if block is None else signals[block][:, k]
                    jobs.append((i, block, pool.submit(fit_cut_block, data[k], y, noise[:, k], scales[:, k])))
            for j, (i, block, job) in enumerate(jobs, 1):
                if ids is None:
                    pilot[:, i] = job.result()[0]
                else:
                    draws[block, :, i] = job.result()
                if j % (len(jobs)//5) == 0:
                    print(f"Stability draws {seed}: {j}/{len(jobs)} blocks", flush=True)
    STABILITY_DIR.mkdir(exist_ok=True)
    np.savez_compressed(STABILITY_DIR/"fits.npz", cuts=cuts, grid=STABILITY_GRID, n=[k.sum() for k in masks],
                        groups=groups, labels=labels, sources=sources, truths=truths,
                        data=data_fit, pilot=pilot, draws=draws)


def stability_windows(values, pilot, names, span=4):
    """Score an endpoint against each tighter neighbor using their paired differences.

    A form-factor window passes or fails as a unit. The pilot maximum includes
    every neighbor, observable and transfer, preserving their correlations.
    """
    cuts = STABILITY_CUTS
    sd = np.nanstd(pilot, axis=0, ddof=1)
    variance = np.max((sd/sd[cuts == 5])**2, axis=1)
    scores = np.full((len(values), len(cuts)), np.inf)
    limits = np.zeros((3, len(cuts)))
    rows = []
    for i in range(span, len(cuts)):
        delta = pilot[:, i, None, :] - pilot[:, i-span:i, :]
        complete = np.isfinite(delta).all(axis=(1, 2))
        scale = delta[complete].std(axis=0, ddof=1)
        # Use zero as the physical null. A bias in the pilot is not subtracted.
        maxima = np.abs(delta[complete]/scale).max(axis=(1, 2))
        limits[:, i] = np.quantile(maxima, [.90, .95, .99])
        z = np.abs((values[:, i, None, :] - values[:, i-span:i, :])/scale)
        scores[:, i] = z.max(axis=(1, 2))  # any failed fit invalidates this window
        j, k = np.unravel_index(z[0].argmax(), z[0].shape)
        rows.append(dict(cut=cuts[i], start=cuts[i-span], variance_ratio=variance[i],
                         pilot_complete=complete.sum(), score=scores[0, i], limit=limits[1, i],
                         limiting=names[k], comparison=cuts[i-span+j]))
    return scores, limits, variance, rows


def choose_cut(scores, limit, variance, ceiling=5., stop_at_break=False):
    """Largest stable cut retaining at least half the 5% precision (inverse variance)."""
    eligible = (STABILITY_CUTS <= ceiling) & (variance <= 2)
    passing = (scores <= limit) & eligible
    if stop_at_break:
        # Ignore leading failures. Do not resume after a break in the first plateau.
        ended = np.maximum.accumulate(passing, axis=1) & ~passing
        passing &= ~np.maximum.accumulate(ended, axis=1)
    return np.where(passing, np.arange(len(limit)), -1).max(axis=1)


def selected_values(values, choice):
    """A missing decision is never silently replaced with the reference cut."""
    result = values[np.arange(len(values)), choice]
    result[choice < 0] = np.nan
    return result


def stability_bands(errors, train, sources):
    """Pooled signed errors conditional on a result, separately for each signal.

    Keep the outer ends as a sensitivity interval. This assigns neither model
    a prior probability and makes no guarantee for other residual amplitudes.
    """
    def band(source):
        x = errors[train & (sources == source)]
        return np.nanquantile(x, [.16, .84], axis=(0, 1))
    bh, km = band("BH"), band("KM15")
    outer = np.stack((np.minimum(bh[0], km[0]), np.maximum(bh[1], km[1])))
    return bh, km, outer


def cut_decisions(x, ref, obs):
    """Define the two estimators and test sensitivity to each design choice."""
    z, limits, variance, rows = stability_windows(x, ref, obs)
    long_z, long_limits, _, _ = stability_windows(x, ref, obs, span=8)
    rules = {"selected": choose_cut(z, limits[1], variance),
             "first": choose_cut(z, limits[1], variance, stop_at_break=True),
             "90%": choose_cut(z, limits[0], variance),
             "99%": choose_cut(z, limits[2], variance),
             "ceiling7": choose_cut(z, limits[1], variance, 7.),
             "width2": choose_cut(long_z, long_limits[1], variance)}
    return rows, rules


def pilot_check(data, pilot, names):
    """Resample complete pilot IDs. Keep the observed data fixed throughout."""
    rng = np.random.default_rng(6804)
    choices = []
    for ids in rng.integers(len(pilot), size=(500, len(pilot))):
        z, limits, var, _ = stability_windows(data, pilot[ids], names)
        choices.append([choose_cut(z, limits[1], var, stop_at_break=stop)[0] for stop in (False, True)])
    return dict(zip(("selected", "first"), np.array(choices).T))


def score_cuts(x, truth, train, sources, obs, forms, choices, counts):
    """Return pointwise data intervals and cell-level validation counts."""
    cuts = STABILITY_CUTS
    fit = x[1:].reshape(len(train), TRIALS, len(cuts), -1)
    truth = truth[:, None, None, :]
    errors = fit/truth-1 if forms else fit-truth
    fixed = stability_bands(errors, train, sources)[2]
    methods = {k: choices[k] for k in ("selected", "first")}
    for cut in (4, 5):
        methods[f"fixed{cut}"] = np.full(len(x), list(cuts).index(cut))

    # Compare accuracy on identical trials: otherwise the adaptive rules can
    # improve simply by declining the trials with large errors at a fixed cut.
    common = (choices["selected"][1:] >= 0).reshape(len(train), TRIALS)
    for cut in (4, 5):
        common &= np.isfinite(errors[:, :, list(cuts).index(cut)]).all(axis=-1)

    for method, idx in methods.items():
        # Fit failures and no-decision trials count against the reporting rate.
        e = selected_values(errors.reshape(-1, len(cuts), len(obs)), idx[1:])
        e = e.reshape(len(train), TRIALS, -1)
        bh, km, bounds = stability_bands(e, train, sources)
        y = selected_values(x[:1], idx[:1])[0]
        # Quantiles of estimate minus truth invert in reverse order. For a
        # fractional error estimate/truth - 1, the inverse divides by 1+q.
        low, high = y/(1+bounds[::-1]) if forms else y-bounds[::-1]

        # Contrast with treating the winning cut as fixed in advance. Missing
        # decisions have NaN errors and cannot contribute to any successful count.
        naive = fixed[:, idx[1:]].reshape(2, *e.shape)

        def hits(b):
            return ((b[0] <= e) & (e <= b[1])).sum(axis=1)

        valid = np.isfinite(e).sum(axis=1)
        # Marginal coverage can hide poor performance at a rarely chosen threshold.
        same = (idx[1:].reshape(len(train), TRIALS, 1) == idx[0]) & np.isfinite(e)
        same_hits = (same & (bounds[0] <= e) & (e <= bounds[1])).sum(axis=1)
        shared = np.where(common[:, :, None], e, np.nan)
        metrics = dict(valid=valid, inside=hits(bounds), ignore_choice=hits(naive),
                       common=np.isfinite(shared).sum(axis=1), common_rmse=np.sqrt(np.nanmean(shared**2, axis=1)),
                       same_cut=same.sum(axis=1), same_inside=same_hits,
                       bh_only=hits(bh), km_only=hits(km), bias=np.nanmean(e, axis=1),
                       rmse=np.sqrt(np.nanmean(e**2, axis=1)), sd=np.nanstd(e, axis=1, ddof=1))
        for j, name in enumerate(obs):
            point = dict(method=method, observable=name, cut=cuts[idx[0]] if idx[0] >= 0 else np.nan,
                         n=counts[idx[0]] if idx[0] >= 0 else 0, estimate=y[j], lower=low[j], upper=high[j],
                         bh16=bh[0,j], bh84=bh[1,j], km16=km[0,j], km84=km[1,j],
                         q16=bounds[0,j], q84=bounds[1,j])
            yield point, {k: v[:,j] for k, v in metrics.items()}


def stability_report():
    """Replay the full decision in every experiment before calibrating signed errors."""
    with np.load(STABILITY_DIR/"fits.npz") as f:
        np.testing.assert_array_equal(f["cuts"], STABILITY_CUTS)
        np.testing.assert_array_equal(f["grid"], STABILITY_GRID)
        groups, labels, sources, truths = (f[k] for k in ("groups", "labels", "sources", "truths"))
        pilot = cut_values(f["pilot"], STABILITY_GRID)
        # Row zero is the data. All following rows are grouped by truth, then noise ID.
        pars = np.vstack((f["data"][None], f["draws"].reshape(-1, len(STABILITY_CUTS), 5)))
        values = cut_values(pars, STABILITY_GRID)
        counts = f["n"]
    cuts = STABILITY_CUTS
    train = groups == "calibration"
    names = np.array(observable_names(STABILITY_GRID))
    summary = pd.DataFrame(dict(group=groups, label=labels, source=sources))
    diagnostics, decisions, intervals, scores = [], [], [], []
    for target, cols in [("rE", slice(0, 1)), ("rM", slice(1, 2)), ("forms", slice(2, None))]:
        x, ref, obs = values[..., cols], pilot[..., cols], names[cols]
        rows, rules = cut_decisions(x, ref, obs)
        boot = pilot_check(x[:1], ref, obs)
        diagnostics.extend(dict(target=target, **row) for row in rows)
        for rule, idx in rules.items():
            blocks = {("data", "data"): idx[:1]}
            if rule in boot:
                blocks["pilot", "bootstrap"] = boot[rule]
            cells = idx[1:].reshape(len(groups), TRIALS)
            for g, s in sorted(set(zip(groups, sources))):
                blocks[g, s] = cells[(groups == g) & (sources == s)].ravel()
            for (group, src), choices in blocks.items():
                n = np.bincount(choices+1, minlength=len(cuts)+1)
                decisions.append(dict(target=target, rule=rule, group=group, source=src,
                                      missing=n[0], **{f"{c:g}": k for c, k in zip(cuts, n[1:]) if c >= 2}))

        for point, metrics in score_cuts(x, truths[:, cols], train, sources, obs, target == "forms", rules, counts):
            intervals.append(dict(target=target, **point))
            scores.append(summary.assign(target=target, method=point["method"],
                                         observable=point["observable"], trials=TRIALS, **metrics))
    for name, table in [("windows", pd.DataFrame(diagnostics)), ("decisions", pd.DataFrame(decisions)),
                        ("intervals", pd.DataFrame(intervals)), ("recovery", pd.concat(scores))]:
        table.to_csv(STABILITY_DIR/f"{name}.csv", index=False)
    intervals = pd.DataFrame(intervals)
    plot_stability(values[0], pd.DataFrame(diagnostics), intervals)
    print(intervals.query("method in ['selected', 'first'] and observable in ['rE','rM','R_0.5']").iloc[:, :8])


def plot_stability(data, windows, intervals):
    """The ratio illustrates the common fit. Its cut tests all 18 form-factor values."""
    with plt.rc_context({"font.family":"STIXGeneral", "mathtext.fontset":"stix", "font.size":12,
                         "xtick.direction":"in", "ytick.direction":"in", "xtick.top":True, "ytick.right":True}):
        fig, axes = plt.subplots(2, 3, sharex=True, figsize=(11.6, 5.9))
        fig.subplots_adjust(bottom=.20, top=.92, left=.085, right=.98, wspace=.25, hspace=.12)
        axes[1, 1].sharey(axes[1, 0])
        axes[1, 2].sharey(axes[1, 0])
        cuts = STABILITY_CUTS
        keep = (cuts >= 2) & (cuts <= 5)
        labels = [r"$r_E$  (fm)", r"$r_M$  (fm)", r"$\mu_p G_E/G_M$  at  $-t=0.50$ GeV$^2$"]
        for col, (target, key) in enumerate([("rE","rE"), ("rM","rM"), ("forms","R_0.5")]):
            top, ax = axes[:, col]
            w = windows[(windows.target == target) & (windows.cut <= 5)]
            line = data[keep, observable_names(STABILITY_GRID).index(key)]
            top.set_title(labels[col])
            top.plot(cuts[keep], line, "o-", ms=4, color=BLUE)
            if col < 2:
                top.set_ylim(.84, .935)
            else:
                ax.text(.96, .06, "All 18 values", transform=ax.transAxes, ha="right", va="bottom")
            ax.axhline(1., color="0.25", ls="--", lw=1, label="Stability limit")
            score = w.score/w.limit
            ax.plot(w.cut, score, "o-", ms=4, color=BLUE)
            low = w.variance_ratio > 2
            ax.plot(w.cut[low], score[low], "x", ms=9, color="0.45", mew=2, label="Insufficient precision")
            for method, label, color in [("selected", "Largest passing cut", TEAL), ("first", "First plateau", ORANGE)]:
                chosen = intervals[(intervals.observable == key) & (intervals.method == method)].cut.item()
                if np.isfinite(chosen):
                    ax.plot(chosen, score[w.cut == chosen], "o" if method=="selected" else "s",
                            color=color, ms=10 if method=="selected" else 14, mfc="none", mew=1.8, label=label)
            ax.set(xlim=(1.84, 5.16), xticks=np.arange(2.,5.1,.5), xlabel="KM15 threshold (%)")
        axes[1, 0].set(ylabel="Maximum change / limit", ylim=(0, None))
        fig.legend(*axes[1, 0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False)
        save(fig, "selection.png", STABILITY_DIR)


# Step 69. The KM15/Kelly selection and the 5% BH-fit allowance stay fixed.
def ep_components(data, weights, ge, gm):
    """BH, DVCS, and interference for the original and quarter-turned amplitude."""
    bh = data.bh_wE.to_numpy()*ge**2 + data.bh_wM.to_numpy()*gm**2
    return np.array([bh, data.km15_dvcs, *(elastic_interference(data, w, ge, gm) for w in weights)])


def coherent_ep(terms, z):
    """T_DVCS -> z T_DVCS. The imaginary coefficient multiplies I(i T_DVCS)."""
    bh, dvcs, direct, rotated = terms
    return bh + np.abs(z)**2*dvcs + z.real*direct + z.imag*rotated


def amplitude_basis(data):
    """Common to all experiments, energies and azimuths at fixed xB, Q² and t."""
    return np.column_stack((np.ones(len(data)), (data.xB-.3)/.2,
                            np.log(data.Q2/2.5), data.t_abs-.35))


def amplitude(basis, p):
    if len(p) == 1:
        return np.full(len(basis), p[0], complex)
    re, im = np.split(p, 2)
    return basis[:, :len(re)] @ (re + 1j*im)


def ep_score(data):
    """Complete EP predictions use experimental errors only. Profile six common scales."""
    errors = error_model(data, 0.)
    y = data.cross_section.to_numpy()
    def residual(prediction):
        return scale_residuals(y, prediction, *errors)
    return residual


def amplitude_minima(data, terms, basis, size):
    """Fit common strength, phase or smooth kinematic dependence from multiple phases."""
    score = ep_score(data)

    def residual(p):
        return score(coherent_ep(terms, amplitude(basis, p)))

    # First fit starts at KM15. Retain the distinct second solution if present.
    minima = []
    for angle in ([0] if size == 1 else [0, 120, -60, -120, 60, 150]):
        seed = np.zeros(size)
        seed[0] = np.cos(np.deg2rad(angle))
        if size > 1:
            seed[size//2] = np.sin(np.deg2rad(angle))
        fit = least_squares(residual, seed, method="lm", ftol=1e-11)
        if not fit.success:
            raise FitFailure("KM15 amplitude fit")
        if not any(np.allclose(fit.x, q, atol=1e-4) for q in minima):
            minima.append(fit.x)
    return minima


def hall_axes():
    """Use the Step 65 Kelly axes unchanged for all data and pseudo-experiments."""
    saved = pd.read_csv(OUTPUT/"combined"/"form_directions.csv", float_precision="round_trip")
    axes = saved[saved.direction == "tight"]
    np.testing.assert_allclose(axes.t_abs, HALL_GRID[:3])
    return axes[["electric", "magnetic"]].to_numpy().T


def hall_observables(p, axes):
    """Return the tight direction and ratio relative to Kelly, in percentage points."""
    u = HALL_GRID[:3]
    e, b = SHAPE_MODELS[FF_MODEL][0](-u, *p) / np.array(kelly_proton(-u))
    return 100*np.array([axes[0]*(e-1)+axes[1]*(b-1), e/b-1])


def coherent_scores(data, mask):
    """Fit pulls on the complement and the union. Their cost difference tests transfer."""
    sets = [~mask, mask, np.ones(len(data), bool)]
    tests = [ep_score(data[k]) for k in sets]

    def costs(ep):
        outside, inside, joint = [np.sum(test(ep[k])**2) for k, test in zip(sets, tests)]
        return np.array([outside, inside, joint-outside])
    return costs


def stress_amplitudes(sample, terms, basis, keep, starts, axes, costs):
    """Deliberately target observed differences. These are in-sample diagnostics."""
    data = sample[keep]
    hall_b = data.dataset.isin(CLAS_DATA).to_numpy()
    electric = grid_solver(data, PRIMARY["E"])
    solvers = [(k, grid_solver(data[k], FF_MODEL)) for k in (hall_b, ~hall_b)]

    def extract(y):
        p = electric(y)
        b, a = [hall_observables(fit(y[k]), axes) for k, fit in solvers]
        return np.r_[slope_radii(*p)[0], (b-a)[:, -1]]

    gap = local_solver(data, .5, axes[:, -1])[1]
    target = extract(data.cross_section.to_numpy())
    reference = costs(sample.km15_ep.to_numpy())  # Kelly reference for both elastic inputs

    def constraints(p):
        # No worse than KM15 outside, inside, or predicting inside with shared scales.
        return (reference-costs(coherent_ep(terms, amplitude(basis, p))))/100

    def objective(p):
        ep = coherent_ep(terms[:, keep], amplitude(basis[keep], p))
        if mode == "maxLocal":
            try:
                return -gap(ep)
            except FitFailure:
                return 1e5
        predicted = extract(ep)
        if not np.isfinite(predicted).all():
            return 1e5
        if mode == "maxS":
            return -predicted[1]
        # Rounded Step 60/62/65 BH spreads set relative scales. This is not a χ².
        return np.sum(((predicted-target)/[.025, 1.7, 8.])**2)

    for mode in ("joint", "maxS", "maxLocal"):
        fits = [minimize(objective, p, method="SLSQP", constraints={"type":"ineq", "fun":constraints},
                         options=dict(eps=3e-5, maxiter=100, ftol=1e-5)) for p in starts]
        valid = [f for f in fits if f.success and constraints(f.x).min() >= -1e-4]
        if not valid:
            raise FitFailure(f"No feasible solution for {mode}")
        yield mode, min(valid, key=lambda f: f.fun).x


def scale_transfer(data, keep, ep, shifts):
    """Condition each common scale on the excluded rows. Its uncertainty shrinks too."""
    y = data.cross_section.to_numpy()
    sigma, groups = error_model(data, 0.)
    transfer = np.empty((len(shifts)+1, len(data)))
    rows = []
    for name, ix, width, _ in groups:
        response = width*ep[ix]/sigma[ix]
        diff = (y[ix]-ep[ix])/sigma[ix]
        inside = keep[ix]

        def profile(use):
            x, r = response[use], diff[use]
            var = 1/(1+x@x)
            pull = var*(r@x)
            return pull, np.sqrt(var), np.sum((r-pull*x)**2)+pull**2

        pull, sd, outside = profile(~inside)
        _, _, selected = profile(inside)
        _, _, total = profile(slice(None))
        rows.append(dict(dataset=name, pull=pull, pull_sd=sd, outside=outside,
                         selected=selected, predictive=total-outside))
        draws = np.r_[pull, pull+sd*shifts["draw_"+name].to_numpy()]
        transfer[:, ix] = 1+draws[:, None]*width
    return pd.DataFrame(rows), transfer[:, keep]


def coherent_trials(data, axes, targets):
    """Apply the unchanged BH estimators. Row 0 is noiseless, then paired trials."""
    b = data.dataset.isin(CLAS_DATA).to_numpy()
    halls = [(k, hall_solver(data[k])) for k in (b, ~b)]
    gap = local_solver(data, .5, axes[:, -1])[1]
    params = cut_parameters(data, .05, targets)
    re, rm = slope_radii(params[:, 0], params[:, 2])
    rows = []
    for i, y in enumerate(targets):
        row = dict(replica=i-1, rE=re[i], rM=rm[i])
        try:
            left, right = [hall_observables(solve(y[k], "hall comparison")[0].x, axes) for k, solve in halls]
            for label, diff in zip(("S", "R"), left-right):
                row.update({f"{label}_{u:g}": x for u, x in zip(HALL_GRID[:3], diff)})
        except FitFailure:
            if i == 0:
                raise
        try:
            row["S_local"] = gap(y)
        except FitFailure:
            if i == 0:
                raise
        rows.append(row)
    return pd.DataFrame(rows)


def coherent_study():
    """Keep the KM15/Kelly 5% mask even when the varied model predicts a large residual."""
    data = cut_sample()
    keep = (data.net_nonbh_frac.abs() <= .05).to_numpy()
    selected = data[keep]
    np.testing.assert_array_equal(selected.index, normalization_sample().index)
    axes = hall_axes()
    weights = [interference_weights(data, rotated=k) for k in (False, True)]
    basis = amplitude_basis(data)
    costs = coherent_scores(data, keep)
    noise, scales, shifts = replica_noise(selected, 200, seed=5801)
    observed = coherent_trials(selected, axes, selected.cross_section.to_numpy()[None])
    scenarios, transfers, jobs = [], [], []
    with ProcessPoolExecutor(max_workers=6) as pool:
        for truth, radius in [("Kelly", KELLY_RADII[0]), ("small", .84087)]:
            # Move just the electric slope by rescaling Kelly's argument. Keep GM native.
            ge = kelly_proton(data.t.to_numpy()*(radius/KELLY_RADII[0])**2)[0]
            terms = ep_components(data, weights, ge, data.GM_kelly.to_numpy())
            if truth == "Kelly":
                np.testing.assert_allclose(terms[2], data.km15_int, rtol=1e-8, atol=1e-12)
                np.testing.assert_allclose(coherent_ep(terms, 1.), data.km15_ep, rtol=1e-9)
            models = {"BH": np.zeros(1), "KM15": np.ones(1)}
            for name, size in [("strength", 1), ("phase", 2), ("smooth", 8)]:
                minima = amplitude_minima(data[~keep], terms[:, ~keep], basis[~keep], size)
                for j, p in enumerate(minima):
                    models[name if j == 0 else f"{name}_{j+1}"] = p
            # Separate modulus and phase at the constant solution reached from KM15.
            size = np.linalg.norm(models["phase"])
            models["modulus"] = np.array([size])
            models["rotation"] = models["phase"]/size
            # Target the observed differences starting at each smooth minimum.
            models.update(stress_amplitudes(data, terms, basis, keep, minima, axes, costs))
            for name, p in models.items():
                z = amplitude(basis, p)
                ep = coherent_ep(terms, z)
                if not np.isfinite(ep).all() or ep.min() <= 0:
                    raise ValueError("Unphysical EP prediction")
                fit, transfer = scale_transfer(data, keep, ep, shifts)
                scores = costs(ep)
                np.testing.assert_allclose(fit[["outside","selected","predictive"]].sum(), scores, rtol=1e-10)
                transfers.append(fit.assign(truth=truth, model=name))
                frac = np.abs(1-terms[0, keep]/ep[keep])
                scenarios.append(dict(truth=truth, model=name, rE_true=radius,
                    outside=scores[0], selected=scores[1], predictive=scores[2],
                    phase_min=np.angle(z, deg=True).min(), phase_max=np.angle(z, deg=True).max(),
                    modulus_min=abs(z).min(), modulus_max=abs(z).max(),
                    still_selected=(frac <= .05).sum(), median_pct=100*np.median(frac),
                    **{f"p{i}": v for i, v in enumerate(p)}))
                # Unit scales isolate the physics. The second run transfers the fitted
                # outside normalizations, keeping identical point and scale noise IDs.
                signal = ep[keep]
                targets = np.vstack((signal, signal*scales+noise))
                for mode in (["unit"] if name == "BH" else ["unit", "transfer"]):
                    if mode == "transfer":
                        targets = signal*transfer
                        targets[1:] += noise
                    job = pool.submit(coherent_trials, selected, axes, targets)
                    jobs.append((truth, name, mode, job))
            print(truth, "variations ready", flush=True)
        trials = [observed.assign(truth="data", model="data", mode="unit")]
        for truth, name, mode, job in jobs:
            trials.append(job.result().assign(truth=truth, model=name, mode=mode))
    folder = OUTPUT/"combined"/"coherent"
    folder.mkdir(exist_ok=True)
    pd.DataFrame(scenarios).to_csv(folder/"models.csv", index=False)
    pd.concat(transfers).to_csv(folder/"experiments.csv", index=False)
    pd.concat(trials).to_csv(folder/"trials.csv", index=False)
    coherent_report(folder)


def coherent_report(folder):
    """Directional counts use the signed Hall B minus Hall A gaps seen in the data."""
    data = pd.read_csv(folder/"trials.csv", float_precision="round_trip")
    obs = data[data.truth == "data"].iloc[0]
    rows = []
    for (truth, model, mode), group in data[data.truth != "data"].groupby(["truth","model","mode"], sort=False):
        trials = group.set_index("replica")
        np.testing.assert_array_equal(trials.index, np.arange(-1, 200))
        for key in ("rE", "rM", "S_0.2", "S_0.3", "S_0.5", "S_local", "R_0.2", "R_0.3", "R_0.5"):
            a = trials.loc[0:, key].dropna()
            rows.append(dict(truth=truth, model=model, mode=mode, observable=key,
                             data=obs[key], noiseless=trials.at[-1,key], valid=len(a),
                             mean=a.mean(), sd=a.std(ddof=1), q16=a.quantile(.16), q84=a.quantile(.84),
                             ge_data=(a >= obs[key]).sum()))
    table = pd.DataFrame(rows)
    table.to_csv(folder/"summary.csv", index=False)
    show = table[(table["mode"] == "unit") & (table.truth == "Kelly")]
    print(show.pivot(index="model", columns="observable", values="mean").round(4))
    plot_coherent(table, folder)


def plot_coherent(table, folder):
    """Paired central 68% spreads at unit mean scale. No pooling of the two solutions."""
    labels = {"BH":"Pure BH", "KM15":"KM15", "strength":"Strength fit",
              "modulus":"Modulus only", "rotation":"Phase only", "phase":"Complex 1", "phase_2":"Complex 2",
              "smooth":"Smooth 1", "smooth_2":"Smooth 2",
              "joint":"Joint target", "maxS":"Maximize global gap", "maxLocal":"Maximize local gap"}
    keys = ["rE", "R_0.5", "S_0.5", "S_local"]
    titles = [r"Extracted $r_E$  (fm)", r"$\Delta R_K$  at  $-t=0.50$ GeV$^2$  (pp)",
              r"Global $\Delta S$  at  $-t=0.50$ GeV$^2$  (pp)", r"Local $\Delta S$  over  $0.45\leq -t\leq 0.55$ GeV$^2$  (pp)"]
    with plt.rc_context({"font.family":"STIXGeneral", "mathtext.fontset":"stix", "font.size":12,
                         "xtick.direction":"in", "ytick.direction":"in", "xtick.top":True}):
        fig, axes = plt.subplots(2, 2, sharey=True, figsize=(11.6, 9.3))
        fig.subplots_adjust(left=.18, right=.97, top=.94, bottom=.115, wspace=.09, hspace=.22)
        y = np.arange(len(labels))
        for ax, key, title in zip(axes.flat, keys, titles):
            subset = table[(table.observable == key) & (table["mode"] == "unit")]
            ax.set(title=title, yticks=y, yticklabels=labels.values(), ylim=(len(labels)-.4, -.6))
            ax.axhspan(len(labels)-3.5, len(labels), color="#eff1f4")
            ax.axvline(subset.data.iloc[0], lw=1.6, color="black", ls="--", label="Data")
            if key.startswith("S"):
                ax.set_xlim(-6, 10)
            if key != "rE":
                ax.axvline(0, lw=.75, color="0.6")
            for name, dy, color, marker, label in [
                    ("Kelly", -.15, BLUE, "o", "Kelly (0.86278 fm)"),
                    ("small", .15, "#c34b21", "s", "Rescaled Kelly (0.84087 fm)")]:
                part = subset[subset.truth == name].set_index("model").loc[list(labels)]
                ax.hlines(y+dy, part.q16, part.q84, lw=1.6, color=color)
                ax.plot(part["mean"], y+dy, marker, color=color, ms=4, label=label)
        fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False)
        save(fig, "comparison.png", folder)


def scan_ids(data, *, across_t=False):
    keys = ["dataset", "ebeam", "xB", "Q2"]
    if not across_t:
        keys.append("t_abs")
    return data.groupby(keys, sort=False).ngroup().to_numpy()


def residual_systematic(data):
    """Remove the experiment scale already fluctuated by replica_noise."""
    return np.sqrt(data.sys_error.to_numpy()**2 - (data.norm_fraction*data.cross_section).to_numpy()**2)


def scan_noise(data, noise, fraction, seed=7001):
    """Share a fraction of residual systematic variance within each phi scan."""
    sigma, _ = error_model(data, 0.)
    stat = data.stat_error.to_numpy()
    systematic = residual_systematic(data)
    np.testing.assert_allclose(stat**2 + systematic**2, sigma**2)
    scan = scan_ids(data)

    # Keep the Step 69 point draws and experiment scales. One additional draw
    # per setting moves every phi bin there in the same direction.
    shared = np.random.default_rng(seed).standard_normal((len(noise), scan.max()+1))
    independent = np.sqrt(stat**2 + (1-fraction)*systematic**2)
    return noise*(independent/sigma) + shared[:, scan]*(np.sqrt(fraction)*systematic)


def setting_errors():
    """Redistribute residual systematic variance within phi scans at fixed fit weights."""
    data = selected(cut_sample())
    axes = hall_axes()
    noise, scales, _ = replica_noise(data, 200, seed=5801)
    rows = [coherent_trials(data, axes, data.cross_section.to_numpy()[None]).assign(model="data")]
    for fraction in (0., .5, 1.):
        draws = scan_noise(data, noise, fraction)
        for model, signal in [("BH", data.bh_kelly), ("KM15", data.km15_ep)]:
            targets = np.vstack([signal, scales*signal.to_numpy()+draws])
            trials = coherent_trials(data, axes, targets)
            rows.append(trials.assign(model=model, shared_variance=fraction))
    pd.concat(rows, ignore_index=True).to_csv(OUTPUT/"combined"/"setting_errors.csv", index=False)


FINAL = OUTPUT/"combined"/"final_checks"


def joint_profile(data, model=FF_MODEL):
    """Refit the Sachs pair at fixed measured weights and return the fitted BH and pulls."""
    solve = grid_solver(data, model)
    errors = error_model(data, .05)
    t, we, wm = data[["t", "bh_wE", "bh_wM"]].to_numpy().T

    def fit(y):
        ge, gm = SHAPE_MODELS[model][0](t, *solve(y))
        bh = we*ge**2 + wm*gm**2
        if not np.isfinite(bh).all():
            raise FitFailure(f"{model} profile")
        return bh, profile_scales(y, bh, *errors)
    return fit, errors[1]


def goodness_of_fit():
    """Calibrate the weighted minimum on the fixed selection, including scale penalties."""
    data = selected(cut_sample())
    fit, groups = joint_profile(data)

    def contributions(y):
        bh, (residual, pulls, penalty) = fit(y)
        costs = {name: residual[idx] @ residual[idx] + weight*pulls[name]**2
                 for name, idx, _, weight in groups}
        costs["total"] = residual @ residual + penalty
        np.testing.assert_allclose(sum(costs[k] for k in costs if k != "total"), costs["total"])
        return bh, costs

    # Generate around the common BH curve before experimental scale shifts.
    # The two hypotheses share every random draw. Neither fluctuates the 5% allowance.
    bh, observed = contributions(data.cross_section.to_numpy())
    noise, scales, _ = replica_noise(data, 200, seed=5801)
    summary = pd.DataFrame({"observed": observed})
    trials = []
    for name, signal in [("fitted_BH", bh), ("Kelly_KM15", data.km15_ep.to_numpy())]:
        costs = pd.DataFrame([contributions(y)[1] for y in scales*signal + noise])
        trials.append(costs.assign(model=name, replica=costs.index))
        summary[name+"_mean"] = costs.mean()
        summary[name+"_sd"] = costs.std()
        summary[name+"_max"] = costs.max()
        summary[name+"_ge_data"] = costs.ge(summary.observed, axis=1).sum()
    FINAL.mkdir(exist_ok=True)
    pd.concat(trials).to_csv(FINAL/"gof_replicas.csv", index=False)
    summary.to_csv(FINAL/"gof.csv", index_label="dataset")
    print(summary.round(2).to_string())


def hall_trials(data, bh=None):
    """Pair the four signals, then vary only the residual errors for KM15."""
    noise, scales, _ = replica_noise(data, 200, seed=5801)
    mean = scales*data.KM15.to_numpy()
    if bh is None:
        # Step 79 adds intermediate variance fractions to the three KM15 controls.
        yield ("scan", 0.), mean + noise
        for q in (.25, .5, .75):
            yield ("scan", q), mean + scan_noise(data, noise, q)
    else:
        signals = {"fitted_BH": bh, "Kelly_BH": data.bh_kelly, "KM15": data.KM15, "GK16": data.GK16}
        for name, signal in signals.items():
            yield name, scales*np.asarray(signal) + noise

    # Reproduce the independent review's draw order. Both shared cases use
    # the same counting fluctuations, with a fresh nuisance per exact group.
    rng = np.random.default_rng(9031)
    base = mean + rng.normal(size=noise.shape)*data.stat_error.to_numpy()
    for kind in ("scan", "setting"):
        ids = scan_ids(data, across_t=kind == "setting")
        shared = rng.normal(size=(len(noise), ids.max()+1))
        label = (kind, 1.) if bh is None else "KM15_"+kind
        yield label, base + residual_systematic(data)*shared[:, ids]


def hall_comparison(data, **covariance):
    """Fit the identical target jointly and separately, profiling scales each time."""
    b = data.dataset.isin(CLAS_DATA).to_numpy()
    masks = [np.ones(len(data), bool), b, ~b]
    axes = hall_axes()
    solvers = [(mask, hall_solver(data[mask], **covariance)) for mask in masks]

    def compare(target):
        # Use the bounded two-start solver so flat electric slopes are retained.
        fits = [solve(target[mask], "hall gain")[0] for mask, solve in solvers]
        full, left, right = [2*f.cost for f in fits]
        gain = full-left-right
        if not np.isfinite(gain) or gain < -1e-6:
            raise FitFailure("Check nested hall minima")
        delta = [hall_observables(f.x, axes)[0, -1] for f in fits[1:]]
        return dict(common=full, hall_B=left, hall_A=right, T=gain,
                    delta_S=delta[0]-delta[1], flat_A=fits[2].x[0] < 1e-8), fits

    return compare, masks


def hall_gain():
    """Calibrate the gain from separate hall fits at the original weights."""
    data = selected(cut_sample())
    y = data.cross_section.to_numpy()
    compare, masks = hall_comparison(data)
    observed, _ = compare(y)
    measurements = [dict(model=FF_MODEL, **observed)]
    for model in ("IP2/IP2", "IP3/P-pole"):
        costs = []
        for mask in masks:
            _, (r, _, penalty) = joint_profile(data[mask], model)[0](y[mask])
            costs.append(r @ r + penalty)
        measurements.append(dict(model=model, common=costs[0], hall_B=costs[1],
                                 hall_A=costs[2], T=costs[0]-sum(costs[1:])))

    rows = []
    trials = [pd.DataFrame(measurements).assign(source="data", replica=-1)]
    bh, _ = joint_profile(data)[0](y)
    for source, targets in hall_trials(data, bh):
        table = pd.DataFrame([compare(target)[0] for target in targets])
        trials.append(table.assign(source=source, replica=table.index, model=FF_MODEL))
        gain = table["T"]
        rows.append(dict(source=source, n=len(table), observed=observed["T"], mean=gain.mean(),
                         q95=gain.quantile(.95), maximum=gain.max(), ge=(gain >= observed["T"]).sum(),
                         flat_count=table.flat_A.sum(), sd_S=table.delta_S.std(),
                         abs_S_ge=(table.delta_S.abs() >= abs(observed["delta_S"])).sum()))
    FINAL.mkdir(exist_ok=True)
    pd.concat(trials).to_csv(FINAL/"hall_gain_replicas.csv", index=False)
    summary = pd.DataFrame(rows)
    summary.to_csv(FINAL/"hall_gain.csv", index=False)
    print(pd.DataFrame(measurements).round(4).to_string(index=False))
    print(summary.round(4).to_string(index=False))


def block_whitener(data, sigma, share, across_t):
    """Factor D + vvᵀ per group without constructing a dense covariance matrix."""
    ids = scan_ids(data, across_t=across_t)
    v = np.sqrt(share)*residual_systematic(data)
    diagonal = np.sqrt(sigma**2 - v**2)
    # After diagonal scaling the covariance is I + zzᵀ. Its only changed
    # standard deviation is along z, where it is sqrt(1 + zᵀz).
    z = v/diagonal
    scale = np.sqrt(1 + np.bincount(ids, z*z))

    def white(values):
        x = values/diagonal
        projection = np.bincount(ids, z*x)/(scale*(scale+1))
        return x - z*projection[ids]
    return white


def covariance_study():
    """Change the fitted covariance at fixed selection, then calibrate T with KM15."""
    data = selected(cut_sample())
    y = data.cross_section.to_numpy()
    rows, curves, trials = [], [], []
    for (grouping, share), draws in hall_trials(data):
        options = dict(share=share, across_t=grouping == "setting")
        compare, masks = hall_comparison(data, **options)
        obs, fits = compare(y)

        # Keep the electric radius estimator separate from the finite-t fit.
        residual = form_residuals(data, .05, model=PRIMARY["E"], **options)
        seeds = [list(SHAPE_MODELS[PRIMARY["E"]][2].values()), [5., 3., -1., .5, 4.]]
        bounds = ([0, 0, -np.inf, 0, -np.inf], np.inf)
        attempts = [least_squares(residual, start, args=(y,), bounds=bounds, ftol=1e-12)
                    for start in seeds]
        electric = min(attempts, key=lambda fit: fit.cost)
        a, _, c, _, e = electric.x
        if not electric.success or not positive_polynomial(data.t_abs.max(), a, c, e):
            raise FitFailure("Covariance electric fit")
        re, rm = slope_radii(a, fits[0].x[1])
        key = dict(grouping=grouping, share=share)
        row = dict(**key, rE=re, rM=rm, **obs, electric_cost=2*electric.cost)
        for name, mask, fit in zip(("common", "B", "A"), masks, fits):
            limits = data.t_abs[mask]
            u = FF_GRID[(FF_GRID >= limits.min()-1e-10) & (FF_GRID <= limits.max()+1e-10)]
            ge, gm = SHAPE_MODELS[FF_MODEL][0](-u, *fit.x)
            curves.append(pd.DataFrame(dict(**key, sample=name, t_abs=u, GE=ge, GM=gm,
                                            ratio=MU_P*ge/gm)))

        table = pd.DataFrame([compare(target)[0] for target in draws])
        trials.append(table.assign(**key, replica=table.index))
        gain = table["T"]
        row.update(mean_T=gain.mean(), q95_T=gain.quantile(.95), max_T=gain.max(),
                   ge_T=(gain >= obs["T"]).sum())
        print(f"{grouping} {share:.0%}: rE={re:.5f}, rM={rm:.5f}, T={obs['T']:.2f}", flush=True)
        rows.append(row)

    FINAL.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(FINAL/"covariance.csv", index=False)
    forms = pd.concat(curves, ignore_index=True)
    forms.to_csv(FINAL/"covariance_forms.csv", index=False)
    pd.concat(trials).to_csv(FINAL/"covariance_replicas.csv", index=False)
    plot_covariance(forms[forms["sample"] == "common"])


def plot_covariance(forms):
    """Show the change from the nominal curve, using the same scale for GE and GM."""
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.5), sharex=True)
    fig.subplots_adjust(left=.07, right=.98, top=.76, bottom=.18, wspace=.27)
    base = forms[forms.share == 0].set_index("t_abs")
    for ax, key, title in zip(axes, OBSERVABLES, (r"$G_E$", r"$G_M$", r"$\mu_p G_E/G_M$")):
        ax.axhline(0, lw=.8, color=".35")
        for kind, q, style in [("scan", .5, "--"), ("scan", 1., "-"), ("setting", 1., "-.")]:
            curve = forms[(forms.grouping == kind) & (forms.share == q)].set_index("t_abs")
            ax.plot(base.index, 100*(curve[key]/base[key]-1), style, label=f"{q:.0%} within {kind}")
        ax.set(title=title, xlim=(0, 1), ylim=(-16, 20 if key != "ratio" else 40),
               xlabel=r"$-t$ (GeV$^2$)")
        ax.tick_params(direction="in", top=True, right=True)
    axes[0].set_ylabel("Change from nominal fit (%)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=3, frameon=False)
    save(fig, "covariance.png", FINAL)


def scan_intervals():
    """Repeat Step 59 at the fully shared endpoint, keeping the estimator fixed."""
    FINAL.mkdir(exist_ok=True)
    data = selected(cut_sample())
    panel = calibration_draws(data, shared=True)
    _, scores = score_calibration(panel, data)
    original = pd.read_csv(OUTPUT/"combined"/"radius_calibration.csv")
    both = pd.concat([original.assign(shared=0), scores.assign(shared=1)])
    both.query("method == 'Studentized'").to_csv(FINAL/"intervals.csv", index=False)


def match_replicas(d):
    """Re-estimate the common normalizations for every simulated comparison."""
    noise, scales, _ = replica_noise(d, 200, 5801)
    fit, _ = joint_profile(d)
    bh, width = d[["bh_kelly", "norm_fraction"]].to_numpy().T
    draws = {}
    for q in (0, 1):
        fluctuation = scan_noise(d, noise, q)
        for key, signal in [("BH", bh), ("KM15", d.km15_ep.to_numpy())]:
            rows = []
            for y in scales*signal + fluctuation:
                _, (_, pulls, _) = fit(y)
                rows.append(y/bh/(1+width*d.dataset.map(pulls).to_numpy()))
            if not np.isfinite(rows).all():
                raise FitFailure("Matched comparisons")
            draws[f"{key}_{q}"] = np.array(rows)
    return draws


def link_weights(a, b, i, k):
    """Equal weight per matched A scan, per A row there and per eligible B neighbor."""
    result = dict(nA=len(a), nB=len(b), matchedA=len(set(i)), matchedB=len(set(k)),
                  scansA=a.scan.iloc[i].nunique(), scansB=b.scan.iloc[k].nunique())
    if not len(i):
        return result, np.array([])
    scans = a.scan.to_numpy()
    per_scan = np.bincount(scans[np.unique(i)])
    weight = 100/(np.bincount(i)[i]*per_scan[scans[i]]*result["scansA"])
    np.testing.assert_allclose(weight.sum(), 100.)
    return result, weight


def matched_row(a, b, i, k, draws):
    result, weight = link_weights(a, b, i, k)
    if not len(i):
        return result
    for key in ("raw", "Y", "fit", "KM15", "GK16"):
        result[key] = weight @ (b[key].to_numpy()[k]-a[key].to_numpy()[i])
    # Collapse links back onto rows so repeated neighbors carry the same draw.
    n = next(iter(draws.values())).shape[1]
    w = np.bincount(b.index[k], weight, minlength=n)-np.bincount(a.index[i], weight, minlength=n)
    for name, samples in draws.items():
        diff = samples@w
        result[name+"_mean"] = diff.mean()
        result[name+"_sd"] = diff.std(ddof=1)
    return result


def compare_lines(d, drift):
    """Use nonnegative E and M at each end of the observed support."""
    y, bh, f, t, b = d[["cross_section", "bh_kelly", "f", "t_abs", "hallB"]].to_numpy().T.astype(float)
    sigma, groups = error_model(d, .05)
    x = np.column_stack([1-f, f])

    def basis(mask):
        design = x*mask[:, None]
        if not drift:
            return design
        z = (t-t[mask].min())/np.ptp(t[mask])
        return np.column_stack([design*(1-z[:, None]), design*z[:, None]])

    def cost(design):
        def residual(p):
            return scale_residuals(y, bh*(design@p), sigma, groups)

        fit = least_squares(residual, np.ones(design.shape[1]), bounds=(0, np.inf))
        if not fit.success or np.linalg.matrix_rank(design) < design.shape[1]:
            raise FitFailure("Reduced cross-section fit")
        return 2*fit.cost, fit.x.min()

    common, low = cost(basis(b >= 0))
    split, low2 = cost(np.column_stack([basis(b == 0), basis(b == 1)]))
    return dict(common=common, separate=split, improvement=common-split,
                extra=4 if drift else 2, min_square=min(low, low2))


def reduced_checks(d):
    """A direct comparison with no fitted t slope, then a local interpolation check."""
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.7), sharey="row", sharex="row", layout="constrained")
    d = d.reset_index(drop=True)
    draws = match_replicas(d)
    rows, fits = [], []
    for j, center in enumerate((.2, .3, .5)):
        window = d[(d.t_abs-center).abs() <= .05+1e-10]
        for b, color, label in [(True, "#1c568b", "Hall B"), (False, "#c74b22", "Hall A")]:
            h = window[window.hallB == b]
            axes[0,j].scatter(h.t_abs-center, h.f, s=13, alpha=.65, color=color, label=label)
            axes[1,j].scatter(h.f, h.Y, s=10, alpha=.5, color=color)
            for edge, marker, outside in [(.45, "v", h.Y < .45), (1.55, "^", h.Y > 1.55)]:
                axes[1,j].scatter(h.f[outside], [edge]*outside.sum(), marker=marker, color=color, s=18)
        axes[0,j].set_title(r"$-t_0 = %.2f\ \mathrm{GeV}^2$" % center)
        axes[0,j].set_xlabel(r"$(-t)-(-t_0)$ (GeV$^2$)")
        axes[1,j].set_xlabel(r"Kelly electric fraction $f_E$")
        axes[1,j].axhline(1, color=".4", lw=.8)
        for name, sample in [("All", window), ("C", window[window.case == "C"])]:
            a, b = sample[~sample.hallB], sample[sample.hallB]
            for drift in (False, True):
                fits.append(dict(center=center, case=name, drift=drift, N=len(sample),
                                 **compare_lines(sample, drift)))
            dt = np.abs(a.t_abs.to_numpy()[:, None]-b.t_abs.to_numpy())
            df = np.abs(a.f.to_numpy()[:, None]-b.f.to_numpy())
            for width in (.5, 1., 2.):
                i, k = np.where((dt <= width*.01+1e-10) & (df <= width*.02+1e-10))
                rows.append(dict(center=center, case=name, width=width,
                                 **matched_row(a, b, i, k, draws)))
    axes[1,0].set_ylim(.42, 1.58)
    axes[0,0].legend(fontsize=9)
    fig.supxlabel("Triangles mark values outside 0.45–1.55. All points enter the analysis.", fontsize=9)
    axes[0,0].set_ylabel(r"Kelly electric fraction $f_E$")
    axes[1,0].set_ylabel(r"$\sigma_{\rm exp}/(n_j\,\sigma_{\rm BH,K})$")
    fig.suptitle("Kinematic overlap and reduced cross sections", fontsize=15)
    save(fig, "support.png", FINAL)
    pd.DataFrame(rows).to_csv(FINAL/"matches.csv", index=False)
    pd.DataFrame(fits).to_csv(FINAL/"lines.csv", index=False)


def final_checks():
    """Keep the original mask, row IDs and 5% fit allowance for all comparisons."""
    FINAL.mkdir(exist_ok=True)
    d = selected(cut_sample()).copy()
    y, bh, t, we, wm = d[["cross_section", "bh_kelly", "t", "bh_wE", "bh_wM"]].to_numpy().T
    p = grid_solver(d, FF_MODEL)(y)
    ge, gm = SHAPE_MODELS[FF_MODEL][0](t, *p)
    prediction = we*ge**2 + wm*gm**2
    r, pulls, penalty = profile_scales(y, prediction, *error_model(d, .05))
    np.testing.assert_allclose(r@r + penalty, 1157.09242, atol=.0001)
    d["scan"] = scan_ids(d)
    d["case"] = d.bh_case_5pct.map({"A":"A", "mixed":"B", "B":"C"})
    assert d.case.value_counts().to_dict() == {"A":302, "B":193, "C":657}
    d["hallB"] = d.dataset.isin(CLAS_DATA)
    d["f"] = we*d.GE_kelly**2/bh
    expected = d.f*(ge/d.GE_kelly)**2+(1-d.f)*(gm/d.GM_kelly)**2
    np.testing.assert_allclose(expected, prediction/bh, rtol=1e-9)
    d["scale"] = 1+d.norm_fraction*d.dataset.map(pulls)
    d["raw"], d["Y"], d["fit"] = y/bh, y/bh/d.scale, prediction/bh
    # Downstream diagnostics use Kelly-reduced predictions throughout.
    d["KM15"], d["GK16"] = d.KM15/bh, d.GK16/bh
    angular_charge(d)
    reduced_checks(d)
    slope_test(d, p)
    fit_ladder(d)


def slope_test(d, p):
    """Fix the radius through theta. Profile curvature, magnetic shape and scales."""
    t, we, wm, y = d[["t", "bh_wE", "bh_wM", "cross_section"]].to_numpy().T
    scale = 6*HBARC**2
    shift = p[0] - .84087**2/scale

    def change(u):
        return radius_change(u,shift)

    delta = change(-t)
    shape = SHAPE_MODELS[FF_MODEL][0]
    ge, gm = shape(t, *p)
    ref = we*ge**2 + wm*gm**2
    rows = []
    for h in (.05, 0.):
        errors = error_model(d, h)
        _, pulls, penalty = profile_scales(y, ref, *errors)
        n = 1 + d.norm_fraction.to_numpy()*d.dataset.map(pulls).to_numpy()
        for theta in range(-3, 4):
            # The second variant modifies GE directly, avoiding square-root branches.
            for kind, factor in [("square", 1+2*theta*delta), ("direct", (1+theta*delta)**2)]:
                def prediction(q):
                    e, m = shape(t, p[0], *q)
                    return we*e**2*factor + wm*m**2

                pred = prediction(p[1:])
                fixed = np.sum(((y-n*pred)/errors[0])**2) + penalty
                prof = scale_residuals(y, pred, *errors)
                opt = least_squares(lambda q: scale_residuals(y, prediction(q), *errors), p[1:],
                                    bounds=([0, 0, -.999/max(-t)], np.inf))
                if not opt.success:
                    raise FitFailure("Radius deformation")
                rows.append(dict(h=h, kind=kind, theta=theta, rE=np.sqrt(scale*(p[0]-theta*shift)),
                                 max_pct=100*np.max(abs(np.sqrt(factor)-1)),
                                 fixed=fixed, scales=prof@prof, refit=2*opt.cost))
    table = pd.DataFrame(rows)
    baseline = table[table.theta == 0].set_index(["h", "kind"])
    for key in ("fixed", "scales", "refit"):
        ref = baseline[key].reindex(pd.MultiIndex.from_frame(table[["h", "kind"]]))
        table["delta_"+key] = table[key]-ref.to_numpy()
    table.to_csv(FINAL/"slopes.csv", index=False)

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for a, limit in zip(ax, (.16, .91)):
        u = np.linspace(0, limit, 1200)
        a.axvspan(0, .11, color=".92")
        for k, color in [(1, "#1c568b"), (0, ".3"), (-1, "#bf4d21")]:
            a.plot(u, 100*(np.sqrt(1+2*k*change(u))-1), color=color,
                   label="%.5f fm" % np.sqrt(scale*(p[0]-k*shift)))
        a.set_xlabel(r"$-t$ (GeV$^2$)")
        a.set_xlim(0, limit)
    ax[0].set_ylabel(r"$100(G_E/G_{E,0}-1)$ (%)")
    ax[0].legend(fontsize=9)
    ax[0].set_title("Near the origin")
    ax[1].set_title("Measured interval in white")
    ax[1].set_ylim(ax[0].get_ylim())
    save(fig, "slopes.png", FINAL)


def fit_ladder(d):
    """Repeat each shape on identical rows. The KinX pool is a historical control."""
    raw = pd.concat([pd.read_csv(OUTPUT/k/"data.csv") for k in NORM], ignore_index=True)
    raw = raw[raw.status == "measured"]
    jo = raw[raw.dataset == "jo2015"]
    pool = selected(raw[~raw.dataset.isin(["lee2026", "georges2022"])])
    early = d[~d.dataset.isin(["lee2026", "georges2022"])]
    rows = []

    def add(name, sample, scales=False):
        if not scales:
            sample = sample.assign(norm_fraction=0.)
        dip = fit_summary(fit_bh(sample, .05)[0], len(sample))
        row = dict(sample=name, N=len(sample), dipole=dip["rE_fm"],
                   dipole_M=dip["rM_fm"], dipole_cost=dip["chi2_ndof"])
        # Kelly F2 = (GM - GE)/(1 + tau). Only the F1 pole floats.
        y, t, we, wm = sample[["cross_section","t","bh_wE","bh_wM"]].to_numpy().T
        ge, gm = kelly_proton(t)
        f2 = (gm-ge)/(1-t/(4*MP**2))
        errors = error_model(sample, .05)

        def residual(q):
            e, m = to_sachs(t, ppole(-t, *q, 1.), f2)
            return scale_residuals(y, we*e**2+wm*m**2, *errors)

        result = least_squares(residual, [2., .5], bounds=(0, np.inf))
        if not result.success:
            raise FitFailure(name)
        # Derivatives at the origin use the exact magnetic moment of Kelly.
        foldy = (MU_P-1)/(4*MP**2)
        f2_slope = (MU_P*KELLY_RADII[1]**2-KELLY_RADII[0]**2)/(6*HBARC**2) + foldy
        re, rm = slope_radii(result.x[0]+foldy, (result.x[0]+f2_slope)/MU_P)
        row.update(fixed_F2=re, fixed_F2_M=rm, fixed_cost=2*result.cost/(len(t)-2))
        for model, fit in shortlist_fits(sample.assign(target=y), primary_only=True):
            if model in PRIMARY.values():
                row[model] = fit["rE_fm"]
                row[model+"_M"] = fit["rM_fm"]
                row[model+"_cost"] = fit["chi2"]/(len(t)-len(SHAPE_MODELS[model][2]))
        rows.append(row)

    add("Jo 6 GeV mask", jo[jo.net_nonbh_frac_6GeV.abs() <= .05])
    add("Jo measured energy", selected(jo))
    add("Early incl KinX without Saylor", pool[pool.dataset != "saylor2018"])
    for cut in (.108, .265, .343):
        add(f"Early incl KinX Saylor {cut}", pool[(pool.dataset != "saylor2018") | (pool.t_abs >= cut)])
    add("Independent bins", early)
    add("Profile scales", early, True)
    add("Add Georges", d[d.dataset != "lee2026"], True)
    add("Add Lee first", d[d.dataset != "georges2022"], True)
    add("Full", d, True)
    np.testing.assert_allclose([rows[0]["dipole"], rows[0]["fixed_F2"]], [.779, .815], atol=.0005)
    pd.DataFrame(rows).to_csv(FINAL/"ladder.csv", index=False)


def angular_charge(d):
    """Float one amplitude per scan. The remaining residuals probe its phi shape."""
    cache = pd.read_csv(OUTPUT/"combined"/"gk16_points.csv", float_precision="round_trip").loc[d.index]
    np.testing.assert_allclose(cache.default_ep, d.GK16*d.bh_kelly)
    y, bh = d[["cross_section","bh_kelly"]].to_numpy().T
    sigma, _ = error_model(d, 0.)
    groups = d.scan.to_numpy()
    scans = d.groupby("scan", sort=True)
    out = scans.first()[["dataset","ebeam",*SETTING]].copy()
    out["N"] = scans.size()
    out["span"] = scans.f.max()-scans.f.min()
    out["new_Jo"] = ((d.dataset == "jo2015") & d.net_nonbh_frac.abs().between(.04, .045, inclusive="right")).groupby(d.scan).sum()
    # Use experimental errors alone for the shape diagnostic. A free scale
    # absorbs any constant relative change, including experimental normalization.
    for key in ("fit", "KM15", "GK16"):
        z = d[key].to_numpy()*bh/sigma
        scale = np.bincount(groups, z*y/sigma)/np.bincount(groups, z*z)
        out[key] = np.bincount(groups, (y/sigma-scale[groups]*z)**2)
    out.to_csv(FINAL/"scans.csv")

    for model, term, ep in [("KM15", d.km15_int, d.km15_ep),
                            ("GK16", cache.default_interference, cache.default_ep)]:
        d["charge_"+model] = 1-2*term/ep
    assert (d.loc[d.case=="C", "charge_KM15"] > 1.1).all()
    keys = ["dataset","source_row","scan","case","ebeam",*SETTING,"phi_trento_deg",
            "f","scale","raw","Y","fit","KM15","GK16","charge_KM15","charge_GK16"]
    d[keys].to_csv(FINAL/"points.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.65), sharey=True, layout="constrained")
    for ax, sample, title in [(axes[0], d[~d.hallB], "Hall A"),
                              (axes[1], d[(d.dataset == "lee2026") & (d.case == "C")], "Lee (2026)")]:
        for key, color in [("KM15","#1c568b"), ("GK16","#bf4d21")]:
            ax.scatter(sample.t_abs, sample["charge_"+key], s=12, alpha=.7, color=color, label=key)
        ax.axhline(1, color=".25", lw=.9)
        ax.set_title(f"{title}   •   {len(sample)} Case C points")
        ax.set_xlim(0, 1.)
        ax.set_xlabel(r"$-t$ (GeV$^2$)")
    axes[0].set_ylabel(r"Predicted $\sigma^{+}_{\rm EP}/\sigma^{-}_{\rm EP}$")
    axes[0].legend()
    save(fig, "charge.png", FINAL)


def order_controls():
    """Electric order check with the same magnetic partner and final scale errors."""
    data = revised_scales(normalization_sample(), georges=GEORGES_PRIORS[GEORGES_A])
    noise, scales, _ = replica_noise(data, 200, WIDE_SEED)
    draws = data.bh_kelly.to_numpy()*scales+noise
    sequences = [["P1/P-pole"], *ORDER_SCAN[::3], ["Dipole"], [FF_MODEL]]
    rows = []
    for k, y in enumerate(draws):
        sample = data.assign(target=y)
        for sequence in sequences:
            seed = None
            for model in sequence:
                try:
                    seed = shape_fit(sample, model, KELLY_RADII, False, seed, replica=True)
                except FitFailure:
                    seed = None
                rows.append(dict(replica=k, model=model, **(seed or {})))
    for row in z_rows("Kelly", data, draws, KELLY_RADII, replicas=True, configs=[(6, 5., False)]):
        rows.append(dict(model="z6", **row))
    scores = pd.DataFrame(rows)[["replica","model","boundary","rE_bias_fm","rM_bias_fm"]]
    scores.to_csv(OUTPUT/"combined"/"order_controls.csv", index=False)
    print(scores.groupby("model")[["rE_bias_fm","rM_bias_fm"]].agg(["count", lambda x: np.sqrt((x*x).mean())]))


# Step 81. Average the two electric radii on the same cross sections.
# Magnetic and finite-transfer results continue to use the joint IP2/CF2 fit.
E_PAIR = ("IP3/P-pole", "CF2/P-pole")


def electric_pair(data):
    solvers = [grid_solver(data, model) for model in E_PAIR]

    def radii(y):
        return np.sqrt(6*HBARC**2*np.array([solve(y)[0] for solve in solvers]))
    return radii


def average_errors(data, pair, shared, seed=WIDE_SEED):
    """Generate all nine shapes on common noise IDs for one input radius pair."""
    noise, scales, _ = replica_noise(data, 200, seed)
    if shared:
        noise = scan_noise(data, noise, 1., seed=7001 if seed == WIDE_SEED else 7002)
    fit = electric_pair(data)
    return np.array([[fit(y)-pair[0] for y in bh*scales+noise]
                     for _, bh in envelope_targets(data, pairs=[pair])])


def average_calibration():
    """Invert signed errors in fm. Withhold the same noise IDs across all truths."""
    folder = OUTPUT/"combined"/"average"
    folder.mkdir(exist_ok=True)
    data = selected(cut_sample())
    central = electric_pair(data)(data.cross_section.to_numpy())
    pairs = list(product(WIDE_RADII, repeat=2))
    keys = pd.DataFrame([(*p,e,m) for p in pairs for e,m in product(SHAPE_LABELS,repeat=2)],
                        columns=ENVELOPE_KEYS)
    grid = np.ones(len(keys), bool)
    scores, cells = [], []
    for shared in (False, True):
        with ProcessPoolExecutor(max_workers=6) as pool:
            jobs = [pool.submit(average_errors, data, pair, shared) for pair in pairs]
            signed = np.concatenate([job.result() for job in jobs])
        if not np.isfinite(signed).all():
            raise FitFailure("Incomplete electric pairs")
        np.savez_compressed(folder/("scan.npz" if shared else "independent.npz"), errors=signed)
        error = signed.mean(axis=2)

        def learn(rows, cols):
            return np.quantile(error[rows][:, cols], [.16, .84])

        q16, q84 = learn(grid, slice(None))
        for split in ("Grid", "Held shape"):
            hits = np.zeros_like(error, dtype=bool)
            for rows, cols, (lo, hi) in calibration_folds(keys, grid, split, grid, learn, None):
                ix = np.ix_(rows, cols)
                hits[ix] = (lo <= error[ix]) & (error[ix] <= hi)
            scores.append(dict(shared=int(shared), split=split, IP3=central[0], CF2=central[1],
                               radius=central.mean(), lower=central.mean()-q84, upper=central.mean()-q16,
                               q16=q16, q84=q84, coverage=hits.mean(), rmse=np.sqrt(np.mean(error**2))))
            cells.append(keys.assign(channel="E", shared=int(shared), split=split, coverage=hits.mean(1)))
        pd.DataFrame(scores).to_csv(folder/"intervals.csv", index=False)
        pd.concat(cells).to_csv(folder/"cells.csv", index=False)
        print(scores[-1], flush=True)
    check_average(data, folder)


def check_average(data, folder):
    """Independent draws near the observed radii. Also test the fixed optimized mix."""
    rows = []
    central = electric_pair(data)(data.cross_section.to_numpy())
    for shared, name in enumerate(("independent", "scan")):
        errors = np.load(folder/(name+".npz"))["errors"]
        local = average_errors(data, (.900, .857), shared, seed=8101)
        if not np.isfinite(local).all():
            raise FitFailure("Incomplete local pairs")
        for w in (.5, .46152101829195624):  # Step 80 minimum MSE on 324 inputs
            weights = np.array([w, 1-w])
            lo, hi = np.quantile(errors @ weights, [.16, .84])
            hits = (lo <= local @ weights) & (local @ weights <= hi)
            rows.append(dict(shared=shared, ip_weight=w, estimate=central @ weights,
                             minus=hi, plus=-lo, coverage=hits.mean(), worst=hits.mean(1).min(),
                             best=hits.mean(1).max(), mc_se=hits.mean(0).std(ddof=1)/np.sqrt(200)))
    pd.DataFrame(rows).to_csv(folder/"local.csv", index=False)


def average_checks(path):
    """Repeat the data and injection tests for the electric pair, preserving Step 80."""
    base = OUTPUT/"combined"
    folder = base/"average"
    folder.mkdir(exist_ok=True)
    data, _, draws, _ = contamination_inputs()
    y = data.cross_section.to_numpy()
    fit = electric_pair(data)
    rows = []

    def record(label, results):
        for k, (ip, cf) in enumerate(results):
            rows.append(dict(test=label, replica=k, IP3=ip, CF2=cf, rE=(ip+cf)/2))

    record("data", [fit(y)])
    subset = data[data.dataset != "lee2026"]
    record("without Lee", [electric_pair(subset)(subset.cross_section.to_numpy())])
    for name, targets in draws.items():
        record(name, map(fit, targets))

    # Vary the covariance in the estimator. The second fit uses the same whitening.
    cov = pd.read_csv(base/"final_checks/covariance.csv")
    for row in cov.itertuples():
        options = dict(share=row.share, across_t=row.grouping=="setting")
        residual = form_residuals(data, .05, model=E_PAIR[1], **options)
        seeds = [list(SHAPE_MODELS[E_PAIR[1]][2].values()), [4., 3., -.8/data.t_abs.max(), .5]]
        bounds = ([0., 0., -1/data.t_abs.max(), 0.], np.inf)
        fits = [least_squares(residual, seed, args=(y,), bounds=bounds, ftol=1e-12)
                for seed in seeds]
        best = min(fits, key=lambda f: f.cost)
        if not best.success or best.active_mask.any():
            raise FitFailure("Check the covariance CF2 solution")
        record(f"{row.grouping} {row.share:g}", [(row.rE, slope_radii(*best.x[:2])[0])])

    # The two frozen CFF scenarios use the identical selected rows and scale draws.
    noise, scales, _ = replica_noise(data, 200, 5801)
    models = pd.read_csv(base/"coherent/models.csv").query("truth=='small'").set_index("model")
    weights = [interference_weights(data, rotated=k) for k in (False, True)]
    ge = kelly_proton(data.t.to_numpy()*(.84087/KELLY_RADII[0])**2)[0]
    terms = ep_components(data, weights, ge, data.GM_kelly.to_numpy())
    for name in ("KM15", "rotation"):
        phase = np.deg2rad(models.loc[name, "phase_min"])
        signal = coherent_ep(terms, np.exp(1j*phase))
        record("small "+name, map(fit, signal*scales+noise))

    result = pd.DataFrame(rows)
    result.to_csv(folder/"checks.csv", index=False)
    print(result.groupby("test").rE.agg(["count","mean","std"]), flush=True)
    low_t_pilot(path, average=True)


def verify_sources():
    """Compare every original table and signed KM15 component before any cuts."""
    tables = {k: pd.concat([load_table(i) for i in ids], ignore_index=True)
              for k, ids in [('jo2015', [98]), ('defurne2015', [107, 108, 112, 113]),
                             ('defurne2017', range(129, 135))]}
    tables.update(saylor2018=load_saylor(), georges2022=load_georges(), lee2026=load_lee())
    measured = []
    for name, raw in tables.items():
        cached = pd.read_csv(OUTPUT.parent/name/"data.csv")
        mark_bins(raw)
        np.testing.assert_array_equal(raw.status, cached.status)
        cols = ["source_row", "ebeam", "phi_bmk_rad", *XUU_COLUMNS, "total_error"]
        if "gepard_id" in raw:
            cols.append("gepard_id")
        np.testing.assert_allclose(raw[cols], cached[cols], rtol=1e-10, atol=1e-12)
        measured.append(cached[cached.status == "measured"])
    all_rows = pd.concat(measured, ignore_index=True)
    pred = predict_measured(all_rows)
    classify_bh(pred)
    for key in pred:
        if key in ("bh_case_5pct", "strict_5pct"):
            np.testing.assert_array_equal(pred[key], all_rows[key])
        else:
            np.testing.assert_allclose(pred[key], all_rows[key], rtol=1e-8, atol=1e-10)

    # Four usable transfer bins per Georges setting and one common 3% scale.
    g = all_rows.dataset.eq("georges2022")
    inputs = revised_scales(all_rows[~g | (all_rows.source_row % 120 < 96)], georges=.03)
    idx = inputs.dataset.eq("georges2022")
    inputs.loc[idx, "sys_error"] = np.hypot(inputs.sys_error[idx], inputs.norm_error[idx])
    inputs.loc[idx, "total_error"] = np.hypot(inputs.stat_error[idx], inputs.sys_error[idx])
    inputs = eligible_points(inputs)
    expected = inputs[inputs.norm_error.abs() <= inputs.sys_error]
    final = cut_sample()
    cols = ["source_row", "ebeam", "phi_bmk_rad", *XUU_COLUMNS, "bh_kelly", "km15_ep",
            "total_error", "norm_fraction"]
    np.testing.assert_array_equal(expected.dataset, final.dataset)
    np.testing.assert_allclose(expected[cols], final[cols], rtol=1e-10)
    np.testing.assert_equal([len(final), len(selected(final))], [6258, 1152])
    cache = pd.read_csv(OUTPUT/"combined"/"gk16_points.csv")
    rejected = aligned_gk16(cache).query("not scale_ok")
    np.testing.assert_array_equal(rejected.source_row, [1145, 1146, 1281])
    if len(selected(rejected)) or rejected.GK16_passed.any() or final.GK16_passed.sum() != 781:
        raise ValueError("Review Lee exclusions or GK16 alignment")
    print("Verified all release components and four-bin row mapping")
    return final


def write_hashes(folder, paths):
    with (folder/"inputs.sha256").open("w") as out:
        for path in paths:
            print(hashlib.sha256(path.read_bytes()).hexdigest(), " "+str(path.relative_to(INPUT.parent)), file=out)


def save_review_inputs(eligible, updated, folder):
    """Keep signed predictions and unambiguous input IDs. No GK16 prediction is imputed."""
    paths = [INPUT/f for f in ("saylor_CLAS6.txt", "E12-06-114.xlsx", "clasdb_E214M1.txt",
                               "Defurne2017-hepdata-v1.csv.tar.gz", "elastic_checks.csv")]
    paths += [OUTPUT.parent/k/"data.csv" for k in NORM] + [OUTPUT/"combined/gk16_points.csv"]
    paths += [OUTPUT/k/"data.csv" for k in NORM]
    write_hashes(folder, paths)
    # Internal B is cancellation, internal mixed is manuscript B.
    rows = []
    for label, data in (("frozen", eligible), ("journal", updated)):
        d = data.copy()
        d["case"] = d.bh_case_5pct.replace({"B": "C", "mixed": "B"})
        d["diagonal"] = error_model(d, .05)[0]
        cols = ["dataset", "gepard_id", "source_row", "source_line", "hep_table", "hep_row", "ebeam",
                *XUU_COLUMNS, "phi_bmk_rad", "norm_fraction", "diagonal", "bh_wE", "bh_wM",
                "bh_kelly", "km15_dvcs", "km15_int", "km15_ep", "net_nonbh_frac", "case"]
        d.reindex(columns=cols).to_csv(folder/f"{label}_rows.csv", index=False)
        for name, part in d.groupby("dataset"):
            rows.append(dict(version=label, dataset=name, eligible=len(part), selected=len(selected(part)),
                             **{c: (part["case"] == c).sum() for c in "ABC"}))
    counts = pd.DataFrame(rows)
    np.testing.assert_array_equal(counts.groupby("version")[["eligible","selected","A","B","C"]].sum(),
                                  [[6258,1152,302,193,657], [6256,1153,302,193,658]])
    counts.to_csv(folder/"counts.csv", index=False)


def defurne_release(helicity=False):
    """Match HEPData helicity sums and half differences by kinematics, never row order."""
    prefix = "DATA_Diff_" if helicity else "DATA_Sum_"
    import tarfile
    rows = []
    with tarfile.open(INPUT/"Defurne2017-hepdata-v1.csv.tar.gz") as archive:
        for member in archive:
            if not member.isfile():
                continue
            lines = archive.extractfile(member).read().decode().splitlines()
            if prefix not in lines[3]:
                continue
            table = int(lines[1].split()[-1])
            q2, xb, t, energy, common, point = (float(row.split(",")[-1]) for row in lines[7:13])
            np.testing.assert_allclose([common, point], [3.0 if helicity else 2.3, 3.2])
            for i, line in enumerate(lines[14:]):
                if line.strip():
                    phi, _, _, y, stat, lower = map(float, line.split(","))
                    if stat != -lower:
                        raise ValueError(f"Check asymmetric statistical errors in table {table}")
                    rows.append([table, i, energy, xb, q2, -t, phi, y/1000, stat/1000])
    d = pd.DataFrame(rows, columns=["hep_table", "hep_row", "ebeam", *XUU_COLUMNS[:-1]])
    return d.sort_values(["hep_table","hep_row"]).reset_index(drop=True)


def hep_defurne(folder):
    """Read the journal release directly. Preserve HEPData table and row numbers."""
    d = defurne_release()
    # Store the total systematic so error_model can remove the common term once.
    d["sys_error"] = np.hypot(.032, .023)*d.cross_section.abs()
    d = direct_table(d, "defurne2017", d.hep_table, d.ebeam)
    d["norm_fraction"] = .023
    d["norm_error"] = .023*d.cross_section
    old = pd.read_csv(OUTPUT/"defurne2017/data.csv")
    keys = ["ebeam", *SETTING, "phi_trento_deg"]
    diff = old.merge(d, on=keys, how="outer", validate="one_to_one", suffixes=("_old", "_new"))
    changes = diff[~(np.isclose(diff.cross_section_old, diff.cross_section_new)
                      & np.isclose(diff.stat_error_old, diff.stat_error_new))]
    changes[keys+["gepard_id", "source_row_old", "hep_table", "hep_row", "cross_section_old",
                  "cross_section_new", "stat_error_old", "stat_error_new"]].to_csv(
        folder/"defurne_changes.csv", index=False)
    pred = predict_measured(d)
    classify_bh(pred)
    result = d.join(pred)
    np.testing.assert_equal([len(changes), len(result), len(selected(result))], [5, 448, 82])
    return result


def mean_point_errors(data):
    """Defurne 2015 reports signed point systematics in pb. Match the Georges convention."""
    d = data.copy()
    for table in (107, 108):
        src = gepard.dset[table]
        raw = np.loadtxt(src.filename.split("table =")[-1].splitlines())
        mask = d.gepard_id.eq(table)
        rows = raw[d.loc[mask, "source_row"].to_numpy(int)]
        np.testing.assert_allclose(rows[:, 4:6]/1000, d.loc[mask, ["cross_section", "stat_error"]])
        point = abs(rows[:, 6:8])/1000
        scale = d.loc[mask, "norm_error"]
        np.testing.assert_allclose(np.hypot(point.max(axis=1), scale), d.loc[mask, "sys_error"])
        d.loc[mask, "sys_error"] = np.hypot(point.mean(axis=1), scale)
        d.loc[mask, "total_error"] = np.hypot(d.loc[mask, "stat_error"], d.loc[mask, "sys_error"])
    return d


def review_errors(d, lee=.31, split=False, h=.05):
    """Separate published point errors once. Vary only the constraints on scale factors."""
    sigma, groups = error_model(d, h)
    if "fit_sigma" in d:
        sigma = d.fit_sigma.to_numpy()
    changed = []
    for name, idx, width, penalty in groups:
        if name == "lee2026":
            changed.append((name, idx, 1. if lee is None else lee, int(lee is not None)))
        elif split and name == "georges2022":
            energies = d.ebeam.to_numpy()[idx]
            for e in np.unique(energies):
                changed.append((f"Georges {e:g}", idx[energies == e], .03, 1))
        else:
            changed.append((name, idx, width, penalty))
    return sigma, changed


def review_fit(d, model, errors, *, share=0.):
    """Use the existing bounded hall solver or the two electric-radius families."""
    y = d.cross_section.to_numpy()
    u = d.t_abs.to_numpy()
    if model == FF_MODEL:
        return hall_solver(d, errors=errors, share=share)(y, model)[0]
    _, _, start = SHAPE_MODELS[model]
    residual = form_residuals(d, .05, model=model, errors=errors, share=share)
    # The fourth parameter is 1/p. Its zero is the exponential limit.
    ip = model == E_PAIR[0]
    lo = [0, 0, -np.inf, 0, -np.inf] if ip else [0, 0, -1/u.max(), 0]
    alternate = [5., 3., -1., .5, 4.] if ip else [4., 3., -.8/u.max(), .5]
    fits = [least_squares(residual, seed, args=(y,), bounds=(lo, np.inf),
                          ftol=1e-13, xtol=1e-12, jac="3-point")
            for seed in (list(start.values()), alternate)]
    best = min(fits, key=lambda r: r.cost)
    p = best.x
    regular = positive_polynomial(u.max(), p[0], p[2], p[4]) if ip else 1+p[2]*u.max() > 0
    if not all(f.success for f in fits) or not regular:
        raise FitFailure(f"Check {model} at N={len(d)}")
    return best


def review_samples(full):
    """Reference pairs, omissions and diagnostics. Keep original row IDs throughout."""
    yield "Full", full, {}
    for name in NORM:
        yield "omit "+name, full[full.dataset != name], {}
    later = full[~full.dataset.isin(["jo2015", "defurne2015"])]
    yield "later", later, {}
    yield "later no Saylor", later[later.dataset != "saylor2018"], {}
    yield "four", full[~full.dataset.isin(["saylor2018", "lee2026"])], {}
    for width in (.05, .10, .20, None):
        yield "Lee "+(f"{width:.0%}" if width else "free"), full, dict(lee=width)
    yield "Georges by energy", full, dict(split=True)
    yield "omit 7.38", full[~((full.dataset == "georges2022") & full.ebeam.eq(7.38))], {}

    # Bracket the previous mean-t thresholds with complete Saylor bins.
    raw = pd.read_csv(OUTPUT/"saylor2018/data.csv")
    saylor = revised_scales(selected(raw))
    base = full[full.dataset != "saylor2018"]
    # 0.340 and 0.341 give the 0.30 sample. 0.343 is Full.
    for cut in (0, .13, .18, .23, .265, .30, .342, .344, .345, .346, .347, .348, .39, .52, .72):
        rows = saylor[saylor.t_abs >= cut]
        yield f"Saylor {cut:g}", pd.concat([base, rows], ignore_index=True), {}
        if cut in (0, .342):
            keep = ~rows.source_line.isin([2029, 2045])
            yield f"Saylor {cut:g} no pair", pd.concat([base, rows[keep]], ignore_index=True), {}


def measure_sample(d, name, options, costs, parameters, hall_fits):
    """Summarize one common selection. Never substitute the IP2 slope for the electric mean."""
    errors = review_errors(d, **options)
    y = d.cross_section.to_numpy()
    u = d.t_abs.to_numpy()
    predict = ep_predictor(d)
    row = dict(sample=name, N=len(d), ndf=len(d)-4-sum(1-g[3] for g in errors[1]),
               t_min=u.min(), t_max=u.max(), N_saylor=d.dataset.eq("saylor2018").sum())

    def score(model, ge, gm):
        trial = predict(ge, gm)
        if np.any(trial <= 0):
            raise FitFailure(f"Nonpositive prediction for {name}")
        residual, pulls, penalty = profile_scales(y, trial, *errors)
        for group, idx, width, weight in errors[1]:
            pull = pulls[group]
            costs.append(dict(sample=name, model=model, dataset=group, N=len(idx),
                              scale=1+np.asarray(width).mean()*pull, pull=pull if weight else np.nan,
                              chi2=residual[idx]@residual[idx]+weight*pull**2))
        return residual@residual+penalty

    for model in (*E_PAIR, FF_MODEL):
        fit = review_fit(d, model, errors)
        shape, _, keys = SHAPE_MODELS[model]
        p = fit.x
        value = score(model, *shape(-u, *p))
        np.testing.assert_allclose(value, 2*fit.cost, rtol=1e-10)
        if min(p[:2]) < 1e-8:
            raise FitFailure(f"Common slope at boundary for {name}, {model}")
        boundary = model in E_PAIR and p[3] < 1e-8
        parameters.append(dict(sample=name, model=model, chi2=value, boundary=boundary,
                               **dict(zip(keys, p))))
        row[model.split("/")[0]] = slope_radii(*p[:2])[0]
    # The last fit is IP2/CF2 throughout. Use it for the magnetic radius and finite transfers.
    row.update(rE=(row["IP3"]+row["CF2"])/2, rM=slope_radii(*p[:2])[1], chi2=value)
    if name in ("Full", "omit saylor2018", "four"):
        refs = elastic_forms(u)
        for model in ("Kelly", "AMT", "Ye"):
            ge, m = refs[model]
            row[model] = score(model, ge, MU_P*m)
    # Most sensitivity tests change rows or normalization priors in only one hall.
    hall_b = d.dataset.isin(CLAS_DATA)
    for hall, mask in [("B", hall_b), ("A", ~hall_b)]:
        part = d[mask]
        if part.empty:
            row["hall_"+hall] = np.nan
            continue
        # Cache within this input version. The experimental setting or table qualifies each row.
        which = "lee" if hall == "B" else "split"
        key = (hall, options.get(which, "nominal"),
               tuple(zip(part.dataset, part.setting, part.source_row)) if hall_fits is not None else None)
        if hall_fits is None or key not in hall_fits:
            result = review_fit(part, FF_MODEL, review_errors(part, **options))
            if hall_fits is not None:
                hall_fits[key] = result
        else:
            result = hall_fits[key]
        row["hall_"+hall] = 2*result.cost
        row["flat_"+hall] = min(result.x[:2]) < 1e-8
        parameters.append(dict(sample=name, model=FF_MODEL+" Hall "+hall, chi2=2*result.cost,
                               boundary=row["flat_"+hall], **dict(zip(keys, result.x))))
    row["T"] = value-row["hall_A"]-row["hall_B"]
    if row["T"] < -1e-6:
        raise FitFailure("Separate hall fits must contain common solution")
    for x in (.50, .695, .909):
        ge, gm = shape(-x, *p)
        row[f"R{x:g}"] = MU_P*ge/gm if u.min() <= x <= u.max() else np.nan
    return row, fit


def verify_ratio_profile(data, name, p, z):
    """Independent check at the published central ratios. Fit scales explicitly, eliminate b1M."""
    y, t, we, wm = data[["cross_section", "t", "bh_wE", "bh_wM"]].to_numpy().T
    sigma, groups = error_model(data, .05)
    ids = np.empty(len(data), int)
    for j, (_, idx, _, _) in enumerate(groups):
        ids[idx] = j
    widths = data.norm_fraction.to_numpy()

    def res(params, pulls):
        ge, gm = SHAPE_MODELS[FF_MODEL][0](t, *params)
        return np.r_[(y-(1+widths*pulls[ids])*(we*ge**2+wm*gm**2))/sigma, pulls]

    free = least_squares(lambda v: res(v[:4], v[4:]), np.r_[p, np.zeros(len(groups))],
                         method="lm", ftol=1e-13)
    results = []
    for row in z[z.source == "Zhan"].itertuples():
        x = row.Q2

        def fixed(v):
            a, c, h = v[:3]
            b = (row.R*(1+x*(a+c*x))-1)*(1/x+h)
            return res([a, b, c, h], v[3:])

        fit = least_squares(fixed, np.delete(free.x, 1), method="lm", ftol=1e-13)
        if not (fit.success and free.success):
            raise FitFailure("Independent ratio check failed")
        np.testing.assert_allclose(2*(fit.cost-free.cost), row.delta_chi2, atol=1e-5)
        delta = fit.fun**2 - free.fun**2
        for j, (key, idx, _, _) in enumerate(groups):
            results.append(dict(sample=name, t_abs=x, dataset=key, delta=delta[idx].sum()+delta[len(y)+j]))
    return results


REVIEW_PAIR = ("Full", "omit saylor2018")


def review_controls(full, folder):
    """Independent checks using matched settings, the published t bins and a local identity."""
    checks = []
    for dataset, table in (("jo2015", 102), ("defurne2015", 116)):
        km = {(p.in1energy, p.xB, p.Q2, p.tm) for p in gepard.fits.pts_KM15
              if p.id == table and p.FTn == 0}
        d = full[full.dataset == dataset]
        matched = sum(row in km for row in d[["ebeam", *SETTING]].itertuples(index=False, name=None))
        checks.append(dict(test="KM15 settings", dataset=dataset, n=matched, total=len(d)))
    jo = saved_measurements().query("dataset == 'jo2015'")
    for key in ("net_nonbh_frac", "net_nonbh_frac_6GeV"):
        for i in CUTS_PCT:
            checks.append(dict(test=key, dataset="jo2015", cut_pct=i, n=(jo[key].abs() <= i/100).sum()))

    # A threshold on the published mean transfer can divide a single bin.
    s = selected(pd.read_csv(OUTPUT/"saylor2018/data.csv")).copy()
    s["bin_low"] = pd.cut(s.t_abs, [.09,.13,.18,.23,.30,.39,.52,.72,1.10,2.0],
                          right=False).map(lambda interval: interval.left)
    s["data_over_bh"] = s.cross_section/s.bh_kelly
    s["stat_pct"] = 100*s.stat_error/s.cross_section.abs()
    s["case"] = s.bh_case_5pct.replace({"B":"C", "mixed":"B"})
    np.testing.assert_array_equal(s.nsmallest(2, "stat_pct").source_line, [2029, 2045])
    np.testing.assert_equal([(s.t_abs >= x).sum() for x in (0,.265,.342,.343)], [579,193,160,142])
    s[["source_line","bin_low",*SETTING,"phi_trento_deg","case","data_over_bh","stat_pct"]].to_csv(
        folder/"saylor.csv", index=False)

    # These are point-error weighted ratios at xB near .36 before profiling scales.
    g = full[(full.dataset == "georges2022") & (full.xB < .41)]
    for energy, part in g.groupby("ebeam"):
        sigma = error_model(part, 0.)[0]
        for signal in ("bh_kelly", "km15_ep"):
            w = (part[signal]/sigma)**2
            mean = np.average(part.cross_section/part[signal], weights=w)
            checks.append(dict(test=signal, dataset="georges2022", E=energy, n=len(part),
                               ratio=mean, point_se=1/np.sqrt(w.sum())))

    # Kelly defines the observed BH. The alternative prediction is the denominator here.
    k = 1.15
    D = 1+.335*(k*k-1)
    for label, window in [("Full", full), ("omit saylor2018", full[full.dataset != "saylor2018"])]:
        z = window[window.t_abs.between(.46, .54)]
        bh = (z.bh_wE*(k*z.GE_kelly)**2 + z.bh_wM*z.GM_kelly**2)/D
        np.testing.assert_allclose(bh/z.bh_kelly, (1+z.electric_share*(k*k-1))/D)
        checks.append(dict(test="local 15%", dataset=label, n=len(z), fmin=z.electric_share.min(),
                           fmax=z.electric_share.max(), max_net=abs(1-z.bh_kelly/bh).max()))
    pd.DataFrame(checks).to_csv(folder/"controls.csv", index=False)


def review_curves(data, name, p, external):
    """Predict at external transfers. Evaluate each Zhan center on its own EP-only profile."""
    lo, hi = data.t_abs.min(), data.t_abs.max()
    z = external[external.Q2.between(lo, hi)].copy()
    u = np.unique(np.r_[FF_GRID, lo, hi, z.Q2, .494, .695])
    u = u[(u >= lo) & (u <= hi)]
    ge, gm = SHAPE_MODELS[FF_MODEL][0](-u, *p)
    gd = (1+u/.71)**-2
    curve = pd.DataFrame(dict(sample=name, t_abs=u, GE=ge, GM=gm, R_fit=MU_P*ge/gm,
                              E_fit=ge/gd, M_fit=gm/(MU_P*gd)))
    if name not in REVIEW_PAIR:
        return curve, None
    z = z.merge(curve, left_on="Q2", right_on="t_abs", validate="many_to_one")
    prof, _ = make_profile(data, data.cross_section.to_numpy(), p)
    for i, row in z[z.source == "Zhan"].iterrows():
        z.loc[i, "delta_chi2"] = prof(row.Q2, ratio=row.R)
    return curve, z


def review_pass(full, folder, label):
    """Run the same comparisons on each release. Only the named reference pairs are profiled."""
    summaries, costs, parameters, curves, external = [], [], [], [], []
    hall_fits = {}
    refs = pd.read_csv(INPUT/"elastic_checks.csv")
    diagnostics, endpoints, bands = [], [], []
    for name, data, opts in review_samples(full):
        row, fit = measure_sample(data, name, opts, costs, parameters, hall_fits)
        p = fit.x
        summaries.append(row)
        curve, z = review_curves(data, name, p, refs)
        curves.append(curve)
        if z is not None:
            external.append(z)
            # Δχ² = 1 is a profile width. Coverage requires separate replica trials.
            x = np.unique(np.r_[FF_GRID[::3], z.Q2, .5, row["t_max"]])
            cov = np.linalg.inv(fit.jac.T@fit.jac)
            band, _ = trace_profiles(data, p, cov, grid=x[x <= row["t_max"]], joint_grid=())
            bands.append(band.assign(sample=name))
            diagnostics.extend(verify_ratio_profile(data, name, p, z))
            # Each release stops at its own last measured transfer.
            x = row["t_max"]
            prof, _ = make_profile(data, data.cross_section.to_numpy(), p)
            for model, (ge, m) in elastic_forms(np.array([x])).items():
                if model != "Bernauer":
                    r = (ge/m).item()
                    endpoints.append(dict(sample=name, t_abs=x, model=model, R_fit=curve.R_fit.iloc[-1],
                                          R_ref=r, delta_chi2=prof(x, ratio=r)))
    result = pd.DataFrame(summaries)
    result["reduced"] = result.chi2/result.ndf
    tables = dict(fits=result, scales=pd.DataFrame(costs), parameters=pd.DataFrame(parameters),
                  curves=pd.concat(curves), elastic=pd.concat(external), endpoints=pd.DataFrame(endpoints),
                  profiles=pd.concat(bands), profile_costs=pd.DataFrame(diagnostics))
    for key, table in tables.items():
        table.to_csv(folder/f"{label}_{key}.csv", index=False)
    print(label, result.loc[result["sample"].isin(REVIEW_PAIR), ["N","chi2","T","rE","rM","R0.5"]].round(6))
    return tables


def review_stages():
    """Steps 82–83. Preserve the frozen comparison and keep alternate inputs separate."""
    folder = OUTPUT.parent/"review82"
    folder.mkdir(exist_ok=True)
    eligible = verify_sources()
    full = selected(eligible)
    ref = review_pass(full, folder, "frozen")
    np.testing.assert_allclose(ref["fits"].iloc[0][["chi2","T","R0.5","rE","rM"]].to_numpy(float),
                               [1157.092422, 78.631066, 1.123850, .899920, .856938], atol=1e-5, rtol=0)
    np.testing.assert_allclose(ref["fits"].set_index("sample").loc[REVIEW_PAIR[1], "T"], 61.600226, atol=1e-5)
    review_controls(full, folder)
    hep = hep_defurne(folder)
    keep = eligible[eligible.dataset != "defurne2017"]
    updated = pd.concat([mean_point_errors(keep), hep], ignore_index=True)
    save_review_inputs(eligible, updated, folder)
    updated = selected(updated)
    tables = review_pass(updated, folder, "journal")
    # Isolate the two error changes from adding the new 22.5 degree point.
    common = updated[~(updated.hep_table.eq(39) & updated.hep_row.eq(0))]
    tests = []
    for version, d in [("2015 mean only", mean_point_errors(full)), ("both on common rows", common)]:
        for name in REVIEW_PAIR:
            sample = d if name == "Full" else d[d.dataset != "saylor2018"]
            row, _ = measure_sample(sample, name, {}, [], [], {})
            tests.append(dict(version=version, **row))
    pd.DataFrame(tests).to_csv(folder/"source_tests.csv", index=False)
    review_figures(tables, folder)


def review_figures(tables, folder):
    """Internal journal-input comparisons. External errors never enter the EP fit."""
    refs = tables["elastic"]
    labels = ("EP with restricted Saylor", "EP without Saylor")
    colors = (BLUE, ORANGE)
    grid = np.linspace(.11, .909, 160)
    ge, m = elastic_forms(grid)["Kelly"]
    gd = (1+grid/.71)**-2
    axis = r"$-t$  or elastic $Q^2$  (GeV$^2$)"
    with plt.rc_context({"font.family":"STIXGeneral", "mathtext.fontset":"stix", "font.size":13,
                         "xtick.direction":"in", "ytick.direction":"in", "xtick.top":True, "ytick.right":True}):
        fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.65))
        fig.subplots_adjust(bottom=.20, top=.86, left=.063, right=.985, wspace=.25)
        for j, ax in enumerate(axes):
            for i, sample in enumerate(REVIEW_PAIR):
                d = tables["curves"].query("sample == @sample")
                key = OBSERVABLES[j]
                b = tables["profiles"].query("sample == @sample and observable == @key")
                scale = ((1+b.t_abs/.71)**2, (1+b.t_abs/.71)**2/MU_P, 1)[j]
                ax.fill_between(b.t_abs, b.lower*scale, b.upper*scale, color=colors[i], alpha=.16, lw=0)
                ax.plot(d.t_abs, d[["E_fit","M_fit","R_fit"][j]], ["-","--"][i],
                        color=colors[i], lw=2.2, label=labels[i])
            ax.plot(grid, (ge/gd, m/gd, ge/m)[j], color=TEAL, ls="-.", lw=1.5, label="Kelly")
            ax.set(xlim=(0,1), ylim=(.70, 1.30 if j < 2 else 1.70), xlabel=axis,
                   ylabel=[r"$G_E/G_D$", r"$G_M/(\mu_p G_D)$", r"$\mu_p G_E/G_M$"][j])
            ax.minorticks_on()
        fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=3, frameon=False)
        points = refs[refs["sample"] == "Full"]
        for ax, key in zip(axes[:2], "EM"):
            for src, marker in [("AMT","o"), ("Qattan","s")]:
                d = points[points.source == src]
                ax.errorbar(d.Q2, d["GE_GD" if key == "E" else "GM_muGD"], yerr=d["dG"+key],
                            fmt=marker, ms=4, mfc="white" if src == "Qattan" else "k",
                            color="k", lw=1, capsize=2, label=src)
            ax.legend(handles=ax.get_legend_handles_labels()[0][-2:], loc="upper left", frameon=False, fontsize=11)
        for src, marker, color in [("Zhan","o","k"), ("Ron","s","#79568c"), ("Paolone","D","#79568c"),
                                   ("Punjabi","^","#79568c"), ("Crawford","v","#596267")]:
            d = points[points.source == src]
            axes[2].errorbar(d.Q2, d.R, np.hypot(d.stat, d.sys), fmt=marker, color=color, lw=1,
                             mfc=color if src == "Zhan" else "white", ms=4, capsize=1.6, label=src)
        axes[2].legend(handles=axes[2].get_legend_handles_labels()[0][-5:], loc="upper left",
                       fontsize=10.6, frameon=False, labelspacing=.25, handletextpad=.25)
        fig.text(.5, .018, r"Shading shows pointwise $\Delta\chi^2=1$ profiles for each EP fit.  "
                 "Elastic measurements enter only in the comparison.", ha="center", fontsize=11)
        fig.savefig(folder/"form_factors.png", dpi=260)
        plt.close(fig)

        fig, (a,b) = plt.subplots(1, 2, figsize=(10.8, 4.4))
        fig.subplots_adjust(left=.075, right=.98, wspace=.36, top=.80, bottom=.175)
        changes = tables["profile_costs"].query("t_abs == 0.494")
        names = ["jo2015", "saylor2018", "lee2026", "defurne2015", "defurne2017", "georges2022"]
        b.axvline(0, color=".35", lw=.8)
        for i, sample in enumerate(REVIEW_PAIR):
            d = refs[(refs["sample"] == sample) & refs.source.eq("Zhan")]
            a.plot(d.Q2, d.delta_chi2, ["o","s"][i], color=colors[i], label=labels[i], ms=6)
            costs = changes[changes["sample"] == sample].set_index("dataset").delta.reindex(names)
            b.barh(np.arange(6) + .17*(2*i-1), costs, color=colors[i], height=.32)
        a.set(xlabel=r"$-t$ (GeV$^2$)", ylabel=r"Increase in EP $\chi^2$", xlim=(.25,.75), ylim=(-1,26),
              title="Separate tests at the eight Zhan points")
        b.set_yticks(np.arange(6), ["Jo","Saylor","Lee","Defurne (2015)","Defurne (2017)","Georges"])
        b.invert_yaxis()
        b.set(xlabel=r"Change in EP $\chi^2$ by experiment", xlim=(-13,32),
              title=r"Fixing $R(0.494)=0.9286$")
        fig.legend(*a.get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False)
        fig.savefig(folder/"ratio_tests.png", dpi=260)
        plt.close(fig)


# Stage 3. Keep the source row order fixed for every membership and model comparison.
def reaction_inputs(release="journal"):
    path = OUTPUT.parent/"review82"/f"{release}_rows.csv"
    d = pd.read_csv(path, float_precision="round_trip")
    d["t"] = -d.t_abs
    d["total_error"] = np.hypot(d.stat_error, d.sys_error)
    d["GE_kelly"], d["GM_kelly"] = kelly_proton(d.t.to_numpy())
    np.testing.assert_allclose(error_model(d, .05)[0], d.diagonal)
    if release == "journal" and (len(d), len(selected(d))) != (6256, 1153):
        raise ValueError("Review the journal inputs before Stage 3")
    return d


def reaction_basis(d):
    """Resolve interference into electric and magnetic terms once at each measured angle."""
    cffs = pd.read_csv(OUTPUT.parent/"combined/gk16_cffs.csv")
    gk = cffs[cffs.run == "default"].set_index(SETTING, verify_integrity=True)
    basis = {}
    for name in ("KM15", "GK16"):
        terms = pd.DataFrame(index=d.index, columns=["D", "E", "M", "E23", "M23", "rotE", "rotM",
                                                     "LU_D", "LU_I", "LU_rot"], dtype=float)
        for key, idx in d.groupby(["ebeam", *SETTING]).indices.items():
            group = d.iloc[idx]
            row = group.iloc[0]
            pt = theory_point(row, group.phi_bmk_rad.to_numpy())
            values = (cff_values(km15, pt) if name == "KM15" else
                      {part+k: gk.at[key[1:], part+k] for k in CFF_TERMS for part in ("Re", "Im")})
            model = cff_model(values)
            flux = model.PreFacSigma(pt)
            dv = flux*model.TDVCS2unp(pt)
            terms.loc[idx, "D"] = dv
            original = flux*model.TINTunp(pt)
            tau = row.t_abs/(4*MP**2)
            for rotate in (False, True) if name == "KM15" else (False,):
                if rotate:
                    for k in CFF_TERMS:
                        values["Re"+k], values["Im"+k] = -values["Im"+k], values["Re"+k]
                    model = cff_model(values)
                    np.testing.assert_allclose(flux*model.TDVCS2unp(pt), dv, rtol=1e-9, atol=1e-12)
                if row.dataset in ("georges2022", "defurne2017"):
                    pt.in1polarization = 1
                    odd_d = flux*model.TDVCS2unp(pt)-dv
                    terms.loc[idx, "LU_D"] = odd_d
                    terms.loc[idx, "LU_rot" if rotate else "LU_I"] = model.XLU(pt)-odd_d
                    pt.in1polarization = 0

                # Set (GE,GM) to (1,0) and (0,1) in the linear interference term.
                for k, f1, f2 in (("E", 1., -1.), ("M", tau, 1.)):
                    model.F1 = lambda pt, value=f1/(1+tau): value
                    model.F2 = lambda pt, value=f2/(1+tau): value
                    terms.loc[idx, ("rot" if rotate else "")+k] = flux*model.TINTunp(pt)
                    if not rotate:
                        extra = sum(model.cINTunp(pt, n)*np.cos(n*pt.phi) for n in (2, 3))
                        terms.loc[idx, k+"23"] = -pt.in1charge*flux*model.PreFacINT(pt)*extra
            reconstructed = terms.loc[idx, "E"]*row.GE_kelly + terms.loc[idx, "M"]*row.GM_kelly
            np.testing.assert_allclose(reconstructed, original, rtol=1e-8, atol=1e-11)
        basis[name] = terms
        print(name, "basis checked on", len(d), "rows")
    np.testing.assert_allclose(basis["KM15"].D, d.km15_dvcs, rtol=1e-8, atol=1e-11)
    np.testing.assert_allclose(basis["KM15"].E*d.GE_kelly+basis["KM15"].M*d.GM_kelly,
                               d.km15_int, rtol=1e-8, atol=1e-11)
    return basis


def reaction_rows(data, terms, *, higher=False, amplitude=1+0j):
    """Attach fixed coefficients. Only the experimental fit changes GE and GM."""
    if higher and amplitude.imag:
        raise ValueError("Phase variations use the nominal harmonics")
    d = data.copy()
    d["ep_d"] = abs(amplitude)**2*terms.D
    for key in ("E", "M"):
        v = terms[key] + (terms[key+"23"] if higher else 0.)
        v = amplitude.real*v
        if amplitude.imag:
            v = v + amplitude.imag*terms["rot"+key]
        d["ep_"+key.lower()] = v
    return d


def reaction_fit(d, label, *, h=.05, lee=.31, scales=None, params=None):
    """Keep the same three estimators. Refit all experiment scales and both halls."""
    costs, coefficients = [], []
    try:
        row, fit = measure_sample(d, label, dict(h=h, lee=lee), costs, coefficients, None)
    except FitFailure as exc:
        return dict(sample=label, N=len(d), h=h, status=str(exc)), None
    if scales is not None:
        scales.extend(costs)
    if params is not None:
        params.extend(coefficients)
    row.update(h=h, status="ok", N_HallA=(~d.dataset.isin(CLAS_DATA)).sum())
    for x in (.5, .695):
        if row["t_min"] <= x <= row["t_max"]:
            e, m = SHAPE_MODELS[FF_MODEL][0](-x, *fit.x)
            row[f"GE{x:g}"], row[f"GM{x:g}"] = e, m
    return row, fit.x


def fixed_comparisons(data, basis, folder):
    """Keep the KM15/Kelly membership fixed even for the GK16 and BM10 trials."""
    results, costs, params, curves = [], [], [], []
    for model in ("BH", "KM15", "GK16", "KM15+23", "GK16+23"):
        d = data if model == "BH" else reaction_rows(data, basis[model[:4]], higher="+" in model)
        for sample, part in saylor_pair(selected(d)):
            for h in (.05, 0.):
                label = f"{sample} {model} {h:g}"
                row, p = reaction_fit(part, label, h=h, scales=costs, params=params)
                if p is None:
                    raise FitFailure(row)
                results.append(dict(mask=sample, theory=model, **row))
                x = np.unique(np.r_[FF_GRID, part.t_abs.max(), .494, .695])
                x = x[(x >= part.t_abs.min()) & (x <= part.t_abs.max())]
                ge, gm = SHAPE_MODELS[FF_MODEL][0](-x, *p)
                curves.append(pd.DataFrame(dict(sample=label, t_abs=x, GE=ge, GM=gm, R=MU_P*ge/gm)))
    table = pd.DataFrame(results)
    for key, frame in dict(fixed=table, scales=pd.DataFrame(costs), parameters=pd.DataFrame(params),
                           curves=pd.concat(curves)).items():
        frame.to_csv(folder/f"{key}.csv", index=False)
    print(table[["sample", "N", "chi2", "T", "rE", "rM", "R0.5", "R0.695"]].round(6).to_string(index=False))


def saylor_pair(d):
    yield "restricted", d
    yield "without", d[d.dataset != "saylor2018"]


def reaction_diagnostics(data, basis, folder):
    """Vary the phase on measured data. Separately remove Lee's scale constraint or its rows."""
    from scipy.optimize import minimize_scalar
    phases, lee, ratios = [], [], []
    zhan = pd.read_csv(INPUT/"elastic_checks.csv").query("source == 'Zhan'")
    for sample, part in saylor_pair(selected(data)):
        terms = basis["KM15"].loc[part.index]
        errors = review_errors(part)

        def rotated(angle, modulus=1.):
            z = modulus*np.exp(1j*np.deg2rad(angle))
            return reaction_rows(part, terms, amplitude=z)

        # Optimize the cross-section objective only. No radius or elastic data enter.
        minimum = minimize_scalar(lambda a: review_fit(rotated(a), FF_MODEL, errors).cost,
                                  bounds=(-15, 15), method="bounded")
        if not minimum.success:
            raise FitFailure(minimum.message)
        tests = [(x, 1.) for x in range(-15, 16, 3)] + [(9.4, 1.), (9.4, .884), (minimum.x, 1.)]
        for angle, modulus in tests:
            d = rotated(angle, modulus)
            row, _ = reaction_fit(d, sample)
            # Conversely, inject the same term into noiseless Kelly data and fit BH only.
            y = ep_predictor(d)(part.GE_kelly.to_numpy(), part.GM_kelly.to_numpy())
            fake = part.assign(cross_section=y)
            slopes = [review_fit(fake, m, errors).x for m in E_PAIR]
            injected = np.mean([slope_radii(*p)[0] for p in slopes])
            phases.append(dict(deg=angle, modulus=modulus, minimum=angle == minimum.x,
                               injected_rE=injected, **row))
        for model in ("BH", "KM15", "GK16"):
            d = part if model == "BH" else reaction_rows(part, basis[model].loc[part.index])
            for h in (.05, 0.):
                for name, subset, width in [("nominal", d, .31), ("free", d, None),
                                            ("omit", d[d.dataset != "lee2026"], .31)]:
                    costs = []
                    row, p = reaction_fit(subset, sample, h=h, lee=width, scales=costs)
                    scale = next((v["scale"] for v in costs
                                  if v["dataset"] == "lee2026" and v["model"] == FF_MODEL), np.nan)
                    lee.append(dict(model=model, lee=name, scale=scale, **row))
                    if name == "nominal" and p is not None:
                        prof, _ = make_profile(d, d.cross_section.to_numpy(), p, tolerance=h)
                        for x, r in zip(zhan.Q2, zhan.R):
                            try:
                                delta = prof(x, ratio=r)
                            except FitFailure:
                                delta = np.nan
                            ratios.append(dict(sample=sample, model=model, h=h, t_abs=x, R=r, delta=delta))
    for label, rows in [("phase", phases), ("lee", lee), ("polarization", ratios)]:
        pd.DataFrame(rows).to_csv(folder/f"{label}.csv", index=False)


def prediction_weights(data, basis, folder):
    """Separate h-only changes from rescaling the non-normalization point systematics too."""
    results = []
    for sample, part in saylor_pair(selected(data)):
        for model in ("BH", "KM15", "GK16"):
            d = part if model == "BH" else reaction_rows(part, basis[model].loc[part.index])
            observed = d.cross_section.to_numpy()
            predict = ep_predictor(d)
            elastic = predict(d.GE_kelly.to_numpy(), d.GM_kelly.to_numpy())
            fixed = error_model(d, 0.)[0]
            point = residual_systematic(d)/observed
            for source in ("h only", "multiplicative"):
                for h in ((.05,) if source == "h only" else (.05, 0.)):
                    reference = elastic
                    for step in range(1, 31):
                        # Keep the statistical error fixed. Never subtract a different scale
                        # from the measured total. Reconstruct the residual point error first.
                        sigma = fixed if source == "h only" else np.hypot(d.stat_error, point*reference)
                        fit_data = d.assign(fit_sigma=np.hypot(sigma, h*reference))
                        row, p = reaction_fit(fit_data, sample, h=h)
                        if p is None:
                            raise FitFailure(row)
                        predicted = predict(*SHAPE_MODELS[FF_MODEL][0](d.t.to_numpy(), *p))
                        change = abs(predicted/reference-1).max()
                        if step == 1 or change < 1e-7 or step == 30:
                            results.append(dict(model=model, update=source, iteration=step,
                                                max_change=change, **row))
                        if change < 1e-7:
                            break
                        reference = predicted
                    else:
                        raise FitFailure(f"Unstable prediction weights for {sample}, {model}, {h}")
    pd.DataFrame(results).to_csv(folder/"weights.csv", index=False)


def classify_reaction(d, ge, gm):
    """Use the same trial Sachs pair in both the squared and linear terms."""
    bh = d.bh_wE*ge**2 + d.bh_wM*gm**2
    interference = d.ep_e*ge+d.ep_m*gm
    ep = bh+d.ep_d+interference
    if (ep <= 0).any() or (bh <= 0).any():
        raise FitFailure("Nonpositive selection prediction")
    dv, iv = d.ep_d/ep, interference/ep
    passed = (dv+iv).abs() <= .05
    small = (dv <= .05).astype(int)+(iv.abs() <= .05).astype(int)
    case = small.map({2:"A", 1:"B", 0:"C"}).where(passed, "outside")
    return pd.DataFrame(dict(bh=bh, ep=ep, dv=dv, interference=iv, net=dv+iv, passed=passed,
                             strict=dv+iv.abs() <= .05, case=case, positron=1-2*iv))


def sample_changes(data, basis, folder):
    """First vary the selection alone. Also fit the corresponding reaction after migration."""
    components, membership, rows, moves = {}, [], [], []
    for key in ("KM15", "GK16", "KM15+23", "GK16+23"):
        d = reaction_rows(data, basis[key[:4]], higher="+" in key)
        comp = classify_reaction(d, d.GE_kelly, d.GM_kelly)
        components[key] = comp
        membership.append(comp.add_prefix(key+"_"))
        if "+" in key:
            for sample, part in saylor_pair(d):
                base = components[key[:4]].loc[part.index]
                new = comp.loc[part.index]
                for case in ("all", "A", "B", "C", "outside"):
                    use = base.index if case == "all" else base.index[base.case == case]
                    old, now = base.loc[use], new.loc[use]
                    moves.append(dict(sample=sample, model=key, case=case, old=old.passed.sum(),
                                      lost=(old.passed & ~now.passed).sum(), added=(~old.passed & now.passed).sum(),
                                      new=now.passed.sum(), new_C=now.case.eq("C").sum()))
    ids = data[["dataset", "gepard_id", "hep_table", "hep_row", "source_row", "ebeam", *SETTING, "phi_trento_deg"]]
    pd.concat([ids, *membership], axis=1).to_csv(folder/"membership.csv", index_label="row")
    pd.DataFrame(moves).to_csv(folder/"harmonics.csv", index=False)
    k, g = components["KM15"], components["GK16"]
    np.testing.assert_array_equal(k.case, data.case)
    if not (k.loc[k.case == "C", "positron"] > 1.1).all():
        raise ValueError("Charge sign or Case C definition changed")
    samples = {"KM15":k.passed, "A":k.case.eq("A"), "A prime":k.strict, "A+B":k.case.isin(["A", "B"]),
               "C":k.case.eq("C"), "GK16":g.passed, "both":k.passed & g.passed, "GK16 limited":g.passed & (data.t_abs <= .909),
               "KM15+23":components["KM15+23"].passed, "GK16+23":components["GK16+23"].passed}
    for label, keep in samples.items():
        for sample, part in saylor_pair(data[keep]):
            counts = part.dataset.value_counts().reindex(NORM, fill_value=0).to_dict()
            for theory in (["BH", label] if label in components else ["BH"]):
                d = part if theory == "BH" else reaction_rows(part, basis[theory[:4]], higher="+" in theory)
                row, _ = reaction_fit(d, sample)
                rows.append(dict(selection=label, model=theory, **counts, **row))
    pd.DataFrame(rows).to_csv(folder/"selections.csv", index=False)
    return components


def feedback(data, basis, folder):
    """Use the KM15 cut. Refit a fixed list before each of two possible updates."""
    d = reaction_rows(data, basis["KM15"])
    rows, changes = [], []
    for sample, pool in saylor_pair(d):
        start = pool.case.ne("outside")
        for model in ("AMT", "Ye", "BH", "KM15", "GK16"):
            mask = start
            for step in (1, 2):
                old = pool[mask]
                if model in ("AMT", "Ye"):
                    ge, m = elastic_forms(pool.t_abs.to_numpy())[model]
                    gm = MU_P*m
                else:
                    fit_rows = data.loc[old.index]
                    if model != "BH":
                        fit_rows = reaction_rows(fit_rows, basis[model].loc[old.index])
                    fit = review_fit(fit_rows, FF_MODEL, review_errors(fit_rows))
                    ge, gm = SHAPE_MODELS[FF_MODEL][0](pool.t.to_numpy(), *fit.x)
                passed = classify_reaction(pool, ge, gm).passed
                lost, gained = mask & ~passed, ~mask & passed
                # Keep extrapolated membership changes visible but out of the fit.
                outside = ~pool.t_abs.between(old.t_abs.min(), old.t_abs.max())
                if model in ("AMT", "Ye"):
                    outside = outside & False
                use = passed & ~outside
                # BH isolates membership. A second fit keeps the initiating CFFs in the prediction.
                revised = data.loc[pool.index[use]]
                row, _ = reaction_fit(revised, sample)
                if model in basis:
                    revised = reaction_rows(revised, basis[model])
                    same, _ = reaction_fit(revised, sample)
                else:
                    same = row
                rows.append(dict(input=model, step=step, previous=mask.sum(), lost=lost.sum(),
                                 same_rE=same["rE"], same_rM=same["rM"], same_R=same["R0.5"],
                                 lost_HallA=(lost & ~pool.dataset.isin(CLAS_DATA)).sum(),
                                 added=gained.sum(), outside=(gained&outside).sum(),
                                 changed_from_initial=(use != start).sum(), **row))
                for i in pool.index[lost|gained]:
                    changes.append(dict(input=model, sample=sample, step=step, row=i, dataset=pool.at[i, "dataset"],
                                        added=gained.at[i], outside=outside.at[i], t_abs=pool.at[i, "t_abs"]))
                mask = use
                if model in ("AMT", "Ye"):
                    break
    pd.DataFrame(rows).to_csv(folder/"feedback.csv", index=False)
    pd.DataFrame(changes).to_csv(folder/"feedback_rows.csv", index=False)


def composition(data, components, folder):
    """Summarize the two model predictions on identical kinematics, including charge reversal."""
    rows, matched = [], []
    for sample, part in saylor_pair(data):
        hall_a = ~part.dataset.isin(CLAS_DATA)
        groups = {"total":part, "Hall A":part[hall_a], "Hall B":part[~hall_a],
                  **{name: group for name, group in part.groupby("dataset")}}
        for suffix in ("", "+23"):
            k, g = [components[m+suffix].loc[part.index] for m in ("KM15", "GK16")]
            for label, group in groups.items():
                a, b = k.loc[group.index], g.loc[group.index]
                use = a.passed
                row = dict(sample=sample, harmonics=suffix or "nominal", group=label, eligible=len(group),
                           KM15=use.sum(), GK16=b.passed.sum(), both=(use & b.passed).sum(),
                           opposite=(a.interference[use]*b.interference[use] < 0).sum())
                for case in "ABC":
                    row[case] = a.case.eq(case).sum()
                    row[case+"_both"] = (a.case.eq(case) & b.passed).sum()
                for name, comp in [("KM15", a), ("GK16", b)]:
                    for field in ("dv", "interference", "net", "positron"):
                        row[name+"_"+field] = comp.loc[use, field].median()
                    # The full eligible comparison profiles each normalization only once.
                    if label in NORM:
                        sig, scales = review_errors(group, h=0.)
                        diff, _, cost = profile_scales(group.cross_section.to_numpy(),
                                                       comp.ep.to_numpy(), sig, scales)
                        row[name+"_chi2"] = diff@diff+cost
                rows.append(row)
            # Give A and C the same weight at a given experiment and reported transfer.
            pairs = part.assign(category=k.case, retained=g.passed).query("category in ['A','C']")
            common = pairs.groupby(["dataset", "t_abs", "category"]).retained.agg(["size", "mean"])
            common = common.unstack().dropna()
            for (dataset, t), r in common.iterrows():
                matched.append(dict(sample=sample, harmonics=suffix or "nominal", dataset=dataset, t_abs=t,
                                    weight=r["size"].min(), A=r["mean", "A"], C=r["mean", "C"]))
    pd.DataFrame(rows).to_csv(folder/"composition.csv", index=False)
    pd.DataFrame(matched).to_csv(folder/"common_t.csv", index=False)


def paired_thresholds(data, folder):
    """Each threshold changes the mask. Both weight prescriptions see exactly the same rows."""
    rows = []
    for sample, pool in saylor_pair(data):
        for n in range(4, 41):
            eps = n/400
            d = pool[pool.net_nonbh_frac.abs() <= eps]
            fixed, _ = reaction_fit(d, sample)
            coupled = fixed if n == 20 else reaction_fit(d, sample, h=eps)[0]
            for key, row in [("fixed", fixed), ("coupled", coupled)]:
                rows.append(dict(cut_pct=n/4, weight=key, **row))
    pd.DataFrame(rows).to_csv(folder/"thresholds.csv", index=False)


def helicity_checks(data, basis, folder):
    """Independent signed half differences with Kelly. Never use them to select EP points."""
    rows = []
    keys = ["ebeam", *SETTING, "phi_trento_deg"]
    diff = defurne_release(helicity=True).set_index(keys, verify_integrity=True)
    with ZipFile(INPUT/"E12-06-114.xlsx") as book:
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    values = np.array([[float(c.findtext("{*}v")) for c in row]
                       for row in sheet.findall(".//{*}row")[1:]])
    for name in ("defurne2017", "georges2022"):
        g = data[data.dataset == name]
        if name == "defurne2017":
            matched = diff.reindex(pd.MultiIndex.from_frame(g[keys]))
            y, stat = matched[["cross_section", "stat_error"]].to_numpy().T
            sigma = np.hypot(stat, .032*y)
            width = np.full(len(g), .03)
        else:
            obs = values[g.source_row.to_numpy(int)]
            np.testing.assert_allclose(obs[:, [0, 1, 3, 4]], g[["xB", "Q2", "phi_trento_deg", "cross_section"]])
            y, stat, upper, lower = obs[:, 8:].T
            sigma = np.hypot(stat, (abs(upper)+abs(lower))/2)
            width = np.where(g.source_row.to_numpy() < 120, .037, .032)
        valid = np.isfinite(sigma) & (sigma > 0)
        for sample, mask in [("selected", g.case.ne("outside").to_numpy()), ("all", np.ones(len(g), bool))]:
            ix = valid & mask
            for model, angle, a in [("KM15", 0, 1.), ("KM15", 9.4, 1.), ("KM15", 9.4, .884), ("GK16", 0, 1.)]:
                t = basis[model].loc[g.index[ix]]
                z = a*np.exp(1j*np.deg2rad(angle))
                pred = a*a*t.LU_D+z.real*t.LU_I
                if z.imag:
                    pred = pred+z.imag*t.LU_rot
                groups = [(name, np.arange(ix.sum()), width[ix], 1)]
                res, pulls, penalty = profile_scales(y[ix], pred.to_numpy(), sigma[ix], groups)
                rows.append(dict(dataset=name, sample=sample, model=model, angle=angle, modulus=a, N=ix.sum(),
                                 missing=mask.sum()-ix.sum(), pull=pulls[name], chi2=res@res+penalty,
                                 fixed=np.sum(((y[ix]-pred.to_numpy())/sigma[ix])**2),
                                 reverse_sign=np.sum(((y[ix]+pred.to_numpy())/sigma[ix])**2)))
    pd.DataFrame(rows).to_csv(folder/"helicity.csv", index=False)


def saylor_order(data, folder):
    """All complete-bin subsets, plus random row deletions matched in size to ordered cuts."""
    base = selected(data).query("dataset != 'saylor2018'")
    raw = pd.read_csv(OUTPUT/"saylor2018/data.csv")
    all_s = revised_scales(selected(raw))
    edges = np.array([.09, .13, .18, .23, .30, .39, .52, .72, 1.10])
    bins, random, ordered = [], [], []
    rng = np.random.default_rng(8402)
    np.testing.assert_array_equal(np.sort(all_s.loc[all_s.t_abs >= SAYLOR_MIN, "source_line"]),
                                  np.sort(selected(data).query("dataset == 'saylor2018'").source_line))
    for sample, s in [("all", all_s), ("restricted", all_s[all_s.t_abs >= SAYLOR_MIN])]:
        ids = np.digitize(s.t_abs, edges)
        groups = np.unique(ids)
        # A random order visits every subset of a given size with equal probability.
        sizes = set()
        for n in range(len(groups)+1):
            for subset in combinations(groups, n):
                rows = s[np.isin(ids, subset)]
                part = pd.concat([base, rows], ignore_index=True)
                order = ("both" if n in (0, len(groups)) else "keep high" if subset == tuple(groups[-n:])
                         else "keep low" if subset == tuple(groups[:n]) else "other")
                if order.startswith("keep"):
                    sizes.add(len(rows))
                label = "".join(map(str, subset)) or "none"
                row, _ = reaction_fit(part, label)
                bins.append(dict(pool=sample, kept=label, n_bins=n, order=order, **row))
        if sample == "all":
            sizes.update([142, 193])
        else:
            sizes.update([66, 76])
        # Equal counts in both directions. Resolve tied means in source order.
        for ascending in (True, False):
            ranked = s.sort_values(["t_abs", "source_line"], ascending=[ascending, True])
            for n in sorted(sizes):
                subset = ranked.iloc[:n]
                edge = subset.t_abs.iloc[-1]
                part = pd.concat([base, subset], ignore_index=True)
                row, _ = reaction_fit(part, "keep low" if ascending else "keep high")
                ordered.append(dict(pool=sample, edge=edge, split=edge == ranked.t_abs.iloc[n], **row))
        # Random rows are a size control only. They need not preserve scans.
        for trial in range(200):
            perm = rng.permutation(len(s))
            for n in sorted(sizes):
                part = pd.concat([base, s.iloc[np.sort(perm[:n])]], ignore_index=True)
                fit = review_fit(part, FF_MODEL, review_errors(part))
                ge, gm = SHAPE_MODELS[FF_MODEL][0](-.50, *fit.x)
                pair = s.iloc[perm[:n]].source_line.isin([2029, 2045]).sum()
                random.append(dict(pool=sample, N_saylor=n, trial=trial, pair=pair,
                                   reduced=2*fit.cost/(len(part)-4), ratio=MU_P*ge/gm))
        print("Saylor subsets complete", sample, flush=True)
    bins = pd.DataFrame(bins)
    random = pd.DataFrame(random)
    bins["reduced"] = bins.chi2/bins.ndf
    bins.to_csv(folder/"saylor_bins.csv", index=False)
    random.to_csv(folder/"saylor_random.csv", index=False)
    pd.DataFrame(ordered).to_csv(folder/"saylor_ranked.csv", index=False)


def saylor_window(data, basis, folder):
    """Check whether the middle two retained transfer bins also matter for reaction fits."""
    rows = []
    for model in ("BH", "KM15", "GK16"):
        pool = selected(data if model == "BH" else reaction_rows(data, basis[model]))
        s = pool.dataset.eq("saylor2018")
        mid = (pool.t_abs >= .39) & (pool.t_abs < .72)
        for label, mask in (("6+7", mid), ("5+8", ~mid)):
            for h in (.05, 0.):
                row, _ = reaction_fit(pool[~s|mask], label, h=h)
                rows.append(dict(theory=model, **row))
    pd.DataFrame(rows).to_csv(folder/"saylor_window.csv", index=False)


def saylor_controls(data, basis, folder):
    """Keep original IDs. Only count the repeated final Saylor line once."""
    repeated = data.duplicated(["dataset", "ebeam", *XUU_COLUMNS])
    duplicate = data.loc[repeated]
    if list(zip(duplicate.dataset, duplicate.source_line)) != [("saylor2018", 3011)]:
        raise ValueError("Saylor duplicate check changed. Review the source IDs.")
    unique = data[~repeated]
    np.testing.assert_array_equal(selected(data).index, selected(unique).index)
    checks = []
    for name, pool in (("as supplied", data), ("unique", unique)):
        for key in ("GK16", "GK16+23"):
            d = reaction_rows(pool, basis["GK16"], higher="+" in key)
            take = classify_reaction(d, d.GE_kelly, d.GM_kelly).passed
            for theory, rows in (("BH", pool), (key, d)):
                result, _ = reaction_fit(rows[take], name)
                checks.append(dict(selection=key, theory=theory, **result))
        for n in (37, 38, 39, 40):
            keep = pool.net_nonbh_frac.abs() <= n/400
            for h in (.05, n/400):
                result, _ = reaction_fit(pool[keep], name, h=h)
                checks.append(dict(selection=f"{n/4:g}%", theory="BH", **result))
    pd.DataFrame(checks).to_csv(folder/"duplicate.csv", index=False)
    return unique


def omission_pilot(job):
    """Small BH recovery check. Slice common full-sample draws after generation."""
    d, omit = job
    noise, scales, _ = replica_noise(d, 200, seed=8401)
    keep = d.dataset.ne(omit).to_numpy()
    part = d[keep]
    solvers = {model:grid_solver(part, model) for model in ELECTRIC+MAGNETIC}
    # Use exactly the same evaluation grid even when omitting an endpoint experiment.
    grid = np.arange(13, 91)/100
    if not part.t_abs.min() <= grid[0] < grid[-1] <= part.t_abs.max():
        raise ValueError("Omission changes the common transfer range")
    truths = [(key, bh, key[:2]) for key, bh in envelope_targets(d, pairs=[(.86, .86)])]
    truths.extend((key, bh, r) for key, (bh, r) in empirical_targets(d).items())
    rows = []
    for key, bh, radii in truths:
        targets = (np.asarray(bh)*scales+noise)[:, keep]
        estimate = {name:np.stack([fit(y) for y in targets]) for name, fit in solvers.items()}
        valid = {name:np.isfinite(p).all(axis=1) for name, p in estimate.items()}
        common = np.logical_and.reduce(list(valid.values()))
        if not common.any():
            raise FitFailure(f"No complete draws for {key} without {omit}")
        truth = ff_values(*input_forms(grid, key))
        errors = {}
        for model, params in estimate.items():
            p = params[common]
            ge, gm = np.stack([SHAPE_MODELS[model][0](-grid, *v) for v in p], axis=1)
            rel = 100*(ff_values(ge, gm/MU_P)/truth-1)
            re, rm = slope_radii(*p[:, :2].T)
            errors[model] = re-radii[0]
            e, m, r = np.mean(rel**2, axis=(0, 2))
            rows.append(dict(omit=omit, truth=str(key), model=model, valid=valid[model].sum(),
                             common=common.sum(), E=np.mean(errors[model]**2), M=np.mean((rm-radii[1])**2),
                             GE=e, GM=m, R=r))
        avg = (errors[E_PAIR[0]]+errors[E_PAIR[1]])/2
        rows.append(dict(omit=omit, truth=str(key), model="mean", common=common.sum(), E=np.mean(avg**2)))
    return pd.DataFrame(rows)


def pilot_scores(data, folder):
    jobs = [(selected(data), key) for key in ("none", *NORM)]
    with ProcessPoolExecutor(max_workers=3) as workers:
        cells = pd.concat(workers.map(omission_pilot, jobs), ignore_index=True)
    cells.to_csv(folder/"pilot_mse.csv", index=False)
    cells["source"] = np.where(cells.truth.str.startswith("("), "synthetic",
                               np.where(cells.truth == "Bernauer", "Bernauer", "global"))
    scores = cells.groupby(["omit", "source", "model"])[["E", "M", "GE", "GM", "R"]].mean().pow(.5)
    scores.to_csv(folder/"pilot_rmse.csv")


def reaction_figures(folder):
    """Plot only stored EP results. Draw external data last, with no role in selecting a fit."""
    def read(name):
        return pd.read_csv(folder/f"{name}.csv")

    def finish(fig, ax, name, caption, columns=3):
        for a in ax.flat:
            a.grid(color="#dce3e9", lw=.6)
            a.set_axisbelow(True)
        handles, labels = ax.flat[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", ncol=columns, frameon=False)
        fig.text(.5, .014, caption, ha="center", fontsize=11)
        fig.tight_layout(rect=(.008, .062, .99, .908 if fig.get_figheight() < 5 else .94))
        fig.savefig(folder/f"{name}.png", dpi=220)
        plt.close(fig)

    masks = [("restricted", "With restricted Saylor"), ("without", "Without Saylor")]
    with plt.rc_context({"font.family":"STIXGeneral", "mathtext.fontset":"stix", "font.size":13,
                         "xtick.direction":"in", "ytick.direction":"in", "xtick.top":True, "ytick.right":True}):
        curves = read("curves")
        z = pd.read_csv(INPUT/"elastic_checks.csv").query("source == 'Zhan'")
        fig, ax = plt.subplots(2, 2, figsize=(10, 7.5), sharex=True, sharey=True)
        for j, (mask, title) in enumerate(masks):
            for a, h in zip(ax[:, j], (.05, 0.)):
                for key, color, line in [("BH", BLUE, "-"), ("KM15", ORANGE, "--"), ("GK16", TEAL, "-.")]:
                    v = curves[curves["sample"] == f"{mask} {key} {h:g}"]
                    a.plot(v.t_abs, v.R, line, lw=2, color=color, label=key)
                a.errorbar(z.Q2, z.R, np.hypot(z.stat, z.sys), fmt="ko", ms=3.8, capsize=2, label="Zhan (2011)")
                a.set(xlim=(0, 1), ylim=(.72, 2.14), ylabel=r"$\mu_p G_E/G_M$")
                a.text(.045, .87, rf"$h={h:.2f}$", transform=a.transAxes)
            ax[0, j].set_title(title)
            ax[1, j].set_xlabel(r"$-t$  or elastic $Q^2$  (GeV$^2$)")
        finish(fig, ax, "fixed", "The KM15 selection is fixed in each column. Polarization measurements are shown for comparison.", 4)

        bins, random, ranked = read("saylor_bins"), read("saylor_random"), read("saylor_ranked")
        ranked["reduced"] = ranked.chi2/ranked.ndf
        fig, ax = plt.subplots(2, 2, figsize=(11, 7.6), sharex="col")
        for j, (pool, title) in enumerate([("all", "All 579 selected Saylor points"), ("restricted", "142 after the transfer cut")]):
            b, r, v = [q[q.pool == pool] for q in (bins, random, ranked)]
            ax[0, j].set_title(title)
            ax[1, j].set_xlabel("Saylor measurements retained")
            for a, key, quantity in zip(ax[:, j], ("reduced", "R0.5"), ("reduced", "ratio")):
                q = r.groupby("N_saylor")[quantity].quantile([.025, .5, .975]).unstack()
                a.fill_between(q.index, q[.025], q[.975], color="#c2d1df", alpha=.6, label="Random rows, central 95%")
                a.plot(q.index, q[.5], ":", color="#465b71", label="Random median")
                a.scatter(b.N_saylor, b[key], s=15, color="#797979", alpha=.6, label="Bin subsets")
                for order, color, marker, label in [("keep high", BLUE, "o", "Remove low first"), ("keep low", ORANGE, "s", "Remove high first")]:
                    c = pd.concat([v[v["sample"] == order], b[b.order == "both"]]).sort_values("N_saylor")
                    a.plot(c.N_saylor, c[key], marker+"-", color=color, lw=1.6, ms=4, label=label)
                a.set_ylabel(r"$\chi^2/\mathrm{ndf}$" if key == "reduced" else r"$R(0.50\ \mathrm{GeV}^2)$")
        finish(fig, ax, "saylor", "BH fits at h = 0.05 with 1,011 other measurements fixed. The two columns use different scales.", 5)

        cuts = read("thresholds")
        fig, ax = plt.subplots(2, 3, figsize=(12, 6.9), sharex=True, sharey="col")
        for i, (mask, title) in enumerate(masks):
            for a, field, label in zip(ax[i], ("rE", "rM", "R0.5"), (r"$r_E$ (fm)", r"$r_M$ (fm)", r"$R(0.50\ \mathrm{GeV}^2)$")):
                a.axvline(5, color=".5", lw=.8)
                for method, line, color, text in [("fixed", "-", BLUE, r"$h=0.05$"), ("coupled", "--", ORANGE, r"$h=\epsilon$")]:
                    c = cuts[(cuts["sample"] == mask)&(cuts.weight == method)]
                    a.plot(c.cut_pct, c[field], line, lw=1.9, color=color, label=text)
                a.set(title=title, ylabel=label, xticks=range(1, 11))
                if i:
                    a.set_xlabel(r"Selection threshold $\epsilon$ (%)")
        finish(fig, ax, "thresholds", "At each threshold both fits use the same measurements. The vertical line marks the nominal 5% cut.")

        # Illustrate the opposite questions asked by an injection and a fit to data.
        phase = read("phase").query("modulus==1 and not minimum").sort_values("deg")
        fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.5), sharex=True, sharey=True)
        for a, (mask, title) in zip(ax, masks):
            v = phase[phase["sample"] == mask]
            a.plot(v.deg, v.injected_rE, color=BLUE, lw=2, label="Generate Kelly + KM15, fit BH")
            a.plot(v.deg, v.rE, "--", color=ORANGE, lw=2, label="Fit measured EP with KM15")
            a.axvline(0, color=".5", lw=.8)
            a.set(title=title, xlabel="Common CFF rotation (degrees)", ylabel=r"$r_E$ (fm)")
        finish(fig, ax, "phase", "The same rotation is applied to the generated or fitted amplitude. No spectroscopy input enters either calculation.")

        # Charge ratios compare the same Hall A angles, even when GK16 fails the cut.
        m = read("membership")
        hall = m[m.KM15_passed & ~m.dataset.isin(CLAS_DATA)]
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.7), sharex=True, sharey=True)
        for a, key in zip(ax, ("KM15", "GK16")):
            for source, color, marker in zip(["defurne2015", "defurne2017", "georges2022"], [BLUE, ORANGE, TEAL], "os^"):
                g = hall[hall.dataset == source]
                a.scatter(g.t_abs, g[key+"_positron"], s=22, c=color, marker=marker, alpha=.8,
                          label=source[:-4].title()+" ("+source[-4:]+")")
            a.axhline(1, color=".4", lw=.9)
            a.axhline(1.1, color=".3", lw=1, ls="--", label="Case C lower bound")
            a.set(title=key, xlabel=r"$-t$ (GeV$^2$)", ylabel=r"$\sigma(e^+ p)/\sigma(e^- p)$", xlim=(.1, .75))
        finish(fig, ax, "charge", "Both predictions use the same KM15-selected Hall A rows. Only the selecting model must satisfy the Case C bound.", 4)


def reaction_study():
    """Stage 3 writes outside the frozen manuscript release. No farm run is needed."""
    folder = OUTPUT.parent/"reaction84"
    folder.mkdir(exist_ok=True)
    paths = [OUTPUT.parent/"review82/journal_rows.csv", OUTPUT.parent/"combined/gk16_cffs.csv",
             OUTPUT/"saylor2018/data.csv", INPUT/"elastic_checks.csv", INPUT/"E12-06-114.xlsx",
             INPUT/"Defurne2017-hepdata-v1.csv.tar.gz", Path(__file__)]
    write_hashes(folder, paths)
    data = reaction_inputs()
    basis = reaction_basis(data)
    fixed_comparisons(data, basis, folder)
    data = saylor_controls(data, basis, folder)
    reaction_diagnostics(data, basis, folder)
    prediction_weights(data, basis, folder)
    components = sample_changes(data, basis, folder)
    composition(data, components, folder)
    feedback(data, basis, folder)
    paired_thresholds(data, folder)
    helicity_checks(data, basis, folder)
    saylor_window(data, basis, folder)
    saylor_order(data, folder)
    pilot_scores(data, folder)
    reaction_figures(folder)
    print("Stage 3 results saved in", folder)


# Step 85. One draw per unique row and experiment, then slice by ID for every comparison.
PAIR_SEED = 8501
PAIR_N = 200
PAIR_THEORIES = ("BH", "KM15", "GK16")
PAIR_GRID = np.array([.2, .3, .5, .695])


def paired_inputs():
    """Rebuild the largest required sample. Rows below the Saylor cut lack GK16."""
    source = reaction_inputs()
    membership = pd.read_csv(OUTPUT.parent/"reaction84/membership.csv", index_col="row",
                             float_precision="round_trip")
    d = source.loc[membership.index].copy()
    np.testing.assert_allclose(d[["ebeam", *SETTING, "phi_trento_deg"]],
                               membership[["ebeam", *SETTING, "phi_trento_deg"]])
    np.testing.assert_allclose(d.km15_ep, membership.KM15_ep, rtol=1e-9)
    d["gk16_ep"] = membership.GK16_ep
    d = d[d.net_nonbh_frac.abs() <= .10]
    low = revised_scales(selected(pd.read_csv(OUTPUT/"saylor2018/data.csv")))
    low = low[low.t_abs < SAYLOR_MIN]
    # Preserve the journal row ID for eligible points and use source_line for the rest.
    data = pd.concat([d.assign(row=d.index), low], ignore_index=True)
    data["restricted"] = data.row.notna()
    data["nominal"] = data.restricted & (data.net_nonbh_frac.abs() <= .05)
    if data.duplicated(["dataset", "ebeam", *XUU_COLUMNS]).any():
        raise ValueError("Repeated measured cross section in parent sample")
    if (len(data), data.nominal.sum(), len(low)) != (2203, 1153, 437):
        raise ValueError("Check Stage 3 row definitions")
    return data


def paired_draws(data, count=1000):
    """Form the parent draws before changing a cut. No h fluctuation is generated."""
    noise, scales, z = replica_noise(data, count, PAIR_SEED)
    draws = {name:scales*data[key].to_numpy()+noise for name, key in
             zip(PAIR_THEORIES, ("bh_kelly","km15_ep","gk16_ep"))}
    # Two separate sensitivity checks. Change only the generated covariance or Lee scale.
    shared = scan_noise(data, noise[:PAIR_N], 1., seed=PAIR_SEED+1)
    draws["KM15_scan"] = scales[:PAIR_N]*data.km15_ep.to_numpy()+shared
    lee = data.dataset.eq("lee2026").to_numpy()
    width, = data.norm_fraction[lee].unique()
    v = np.log1p(width**2)
    positive = np.exp(np.sqrt(v)*z.draw_lee2026.to_numpy()-v/2)
    for name in ("KM15","KM15_scan"):
        values = draws[name].copy()
        values[:,lee] += (positive[:len(values),None]-scales[:len(values),lee])*data.km15_ep.to_numpy()[lee]
        draws[name+"_positive"] = values
    return draws, noise, scales


def shape_limits(model, end):
    """Nonnegative slope magnitudes and 1/p in either channel. Keep the CF numerator nonnegative."""
    limits = [0.,0.]+[{"CF2":-1/end,"P-pole":0.}.get(k,-np.inf) for k in model.split("/")]
    return limits+[-np.inf]*(len(SHAPE_MODELS[model][2])-4)


def paired_boundary(residual, seeds, model, end):
    """Reject poles on the fit interval after bounding slope magnitudes."""
    lo = shape_limits(model,end)
    e, m = model.split("/")
    trials = [least_squares(residual, p, bounds=(lo, np.inf), ftol=1e-11) for p in seeds]
    best = min(trials, key=lambda fit:fit.cost)
    p = best.x
    ok = best.success and np.isfinite(best.cost)
    for k, name in enumerate((e, m)):
        if name.startswith("IP"):
            ok &= positive_polynomial(end, p[k], p[k+2], *p[4:])
        if name == "CF2":
            ok &= 1+end*p[k+2] > 0
    return p if ok else np.full_like(p, np.nan)


def fit_batch(d, targets, family=FF_MODEL, h=.05):
    """Return coefficients in replica order. Keep failed IDs as missing throughout."""
    solve = grid_solver(d, family, h, paired=True)
    params = np.full((len(targets), len(SHAPE_MODELS[family][2])), np.nan)
    for i, y in enumerate(targets):
        try:
            params[i] = solve(y)
        except (ValueError, FloatingPointError, np.linalg.LinAlgError):
            if not np.isfinite(y).all():
                raise
    return params


def paired_radii(d, y, joint, h):
    """Both electric estimates must exist for their mean. IP2/CF2 gives rM."""
    ip, cf = (fit_batch(d, y, family, h) for family in E_PAIR)
    radii = [slope_radii(*p[:, :2].T) for p in (ip, cf, joint)]
    a, b = radii[0][0], radii[1][0]
    return dict(IP3=a, CF2=b, rE=(a+b)/2, rM=radii[2][1],
                edge_ip=ip[:,3] < 1e-8, edge_cf=cf[:,3] < 1e-8)


def scan_job(job):
    """All cuts have the same three Kelly inputs and underlying noise IDs."""
    d, targets, sample, eps = job
    y = np.vstack([d.cross_section, *targets.values()])
    out = []
    for kind, h in (("fixed", .05), ("coupled", eps/100)):
        if eps != 5 or kind == "fixed":
            p = fit_batch(d, y, h=h)
            ge, gm = SHAPE_MODELS[FF_MODEL][0](-.5, *p.T)
            table = pd.DataFrame(dict(**paired_radii(d, y, p, h), R=MU_P*ge/gm))
        out.append(table.assign(sample=sample, weight=kind, cut_pct=eps, N=len(d),
                               truth=["data", *np.repeat(list(targets), PAIR_N)],
                               replica=np.r_[-1, np.tile(np.arange(PAIR_N), len(targets))]))
    return pd.concat(out, ignore_index=True)


def paired_cuts(data, draws, folder):
    # Reuse the first 200 draws. Pass only the rows that can enter each nested selection.
    jobs = []
    for n in range(4, 41):
        for name in ("restricted", "without"):
            use = data.restricted & (data.net_nonbh_frac.abs() <= n/400)
            if name == "without":
                use &= data.dataset.ne("saylor2018")
            y = {k:draws[k][:PAIR_N, use] for k in PAIR_THEORIES}
            jobs.append((data[use], y, name, n/4))
    with ProcessPoolExecutor(max_workers=5) as workers:
        rows = pd.concat(workers.map(scan_job, jobs), ignore_index=True)
    rows.to_csv(folder/"cut_trials.csv.gz", index=False)
    return rows


def fixed_axis(d):
    """Use one reference direction for both masks, all predictions and all draws."""
    fit, _ = hall_solver(d)(d.bh_kelly.to_numpy(), "paired reference")
    cov = np.linalg.inv(fit.jac.T @ fit.jac)
    _, err, rho = curve_errors(FF_MODEL, PAIR_GRID[:3], fit.x, cov)
    e, m = err[:2]/np.asarray(kelly_proton(-PAIR_GRID[:3]))
    matrices = np.array([[e*e, rho*e*m], [rho*e*m, m*m]]).transpose(2,0,1)
    v = np.linalg.eigh(matrices)[1][:,:,0]
    weights = v/v.sum(axis=1, keepdims=True)
    if np.any(weights <= 0):
        raise FitFailure("Check the signed short axis")
    return weights


def panel_fit(d, y, family, h, axes):
    """Use identical rows for each target. Sum point costs and the scale penalty by experiment."""
    p = fit_batch(d, y, family, h)
    shape = SHAPE_MODELS[family][0]
    t, predict = d.t.to_numpy(), ep_predictor(d)
    sigma, groups = error_model(d, h)
    columns = ["chi2", *["cost_"+g[0] for g in groups], *["pull_"+g[0] for g in groups]]
    scores = np.full((len(p), len(columns)), np.nan)
    for i, params in enumerate(p):
        if not np.isfinite(params).all():
            continue
        model = predict(*shape(t, *params))
        if np.any(model <= 0) or not np.isfinite(model).all():
            p[i] = np.nan
            continue
        residual, shifts, penalty = profile_scales(y[i], model, sigma, groups)
        pieces = [residual[j]@residual[j] + shifts[k]**2 for k,j,_,_ in groups]
        scores[i] = [residual@residual+penalty, *pieces, *shifts.values()]
    table = pd.DataFrame(scores, columns=columns)
    np.testing.assert_allclose(table.chi2, scores[:,1:1+len(groups)].sum(axis=1), rtol=1e-10)
    table["edge"] = (p[:,:2].min(axis=1) < 1e-8)
    if family == E_PAIR[0]:
        table["edge"] |= p[:,3] < 1e-8
    ge, gm = np.stack([shape(-PAIR_GRID, *q) for q in p], axis=1)
    for j, u in enumerate(PAIR_GRID):
        if not d.t_abs.min() <= u <= d.t_abs.max():
            continue
        table[f"GE{u:g}"], table[f"GM{u:g}"] = ge[:,j], gm[:,j]
        table[f"R{u:g}"] = MU_P*ge[:,j]/gm[:,j]
        if j < len(axes):
            ref = kelly_proton(-u)
            table[f"S{u:g}"] = 100*(axes[j,0]*ge[:,j]/ref[0]+axes[j,1]*gm[:,j]/ref[1]-1)
    return table, p


def panel_job(job):
    """Common and independent hall fits use the same simulated observation, including its scale."""
    label, theory, h, family, d, draws, axes, zhan = job
    ids = np.concatenate([np.arange(len(v)) for v in draws.values()])
    truths = np.repeat(list(draws), [len(v) for v in draws.values()])
    y = np.vstack([d.cross_section, *draws.values()])
    table, p = panel_fit(d, y, family, h, axes)
    b = d.dataset.isin(CLAS_DATA).to_numpy()
    for name, take in (("A",~b), ("B",b)):
        part, _ = panel_fit(d[take], y[:,take], family, h, axes)
        for key in ("chi2","edge","S0.2","S0.3","S0.5"):
            table[name+"_"+key] = part.get(key, np.nan)
    table["T"] = table.chi2-table.A_chi2-table.B_chi2
    for x in PAIR_GRID[:3]:
        table[f"gap{x:g}"] = table[f"B_S{x:g}"]-table[f"A_S{x:g}"]
    # Restrict the more expensive slope and polarization tests to the two principal samples.
    if family == FF_MODEL and label in ("restricted","without"):
        for k,v in paired_radii(d, y, p, h).items():
            table[k] = v
        # Zhan is an external reference. Retain the correlations among all eight ratios.
        ge, gm = SHAPE_MODELS[FF_MODEL][0](-zhan.Q2.to_numpy(), *p.T[:,:,None])
        residual = MU_P*ge/gm-zhan.R.to_numpy()
        table["zhan_RMS"] = np.sqrt(np.mean(residual**2,axis=1))
        for x, r in zip(zhan.Q2, residual.T):
            table[f"delta{x:g}"] = r
    return table.assign(sample=label, fit=theory, h=h, family=family, N=len(d), ndf=len(d)-p.shape[1],
                        truth=np.r_[["data"],truths], replica=np.r_[-1,ids])


def panel_samples(d):
    """Indices refer to the parent draws even after bringing the extra Saylor rows together."""
    saylor = d.dataset.eq("saylor2018")
    yield "restricted", d[d.nominal]
    yield "without", d[d.nominal & ~saylor]
    for cutoff in (0., .265, .30, .342, .344, .39, .52, .72):
        take = (d.nominal & ~saylor) | (saylor & d.t_abs.ge(cutoff) & d.net_nonbh_frac.abs().le(.05))
        yield f"Saylor {cutoff:g}", d[take].sort_values("dataset",kind="stable")
    four = d[d.nominal & ~saylor & d.dataset.ne("lee2026")]
    yield "Jo + A", four
    for name in ("defurne2015","defurne2017","georges2022"):
        yield "Jo + A minus "+name, four[four.dataset.ne(name)]


def panel_tasks(data, ensemble, basis, axes):
    """A fitted null is conditional on its own mask. The three Kelly signals are common to both."""
    zhan = pd.read_csv(INPUT/"elastic_checks.csv").query("source=='Zhan'")
    draws, noise, scales = ensemble
    for label, d in panel_samples(data):
        main = label in ("restricted","without")
        idx = d.index.to_numpy()
        settings = [(m,h,FF_MODEL) for m in PAIR_THEORIES for h in (.05,0.)] if main else [("BH",.05,FF_MODEL)]
        if main:
            settings.extend([("BH",.05,"IP2/IP2"), ("BH",.05,E_PAIR[0])])
        def fitted_signal(rows, h):
            # Generate the fitted prediction before profiled experimental multipliers.
            best = review_fit(rows, FF_MODEL, review_errors(rows, h=h))
            signal = ep_predictor(rows)(*SHAPE_MODELS[FF_MODEL][0](rows.t.to_numpy(), *best.x))
            return scales[:PAIR_N,idx]*signal+noise[:PAIR_N,idx]

        for theory,h,family in settings:
            rows = d if theory == "BH" else reaction_rows(d, basis[theory])
            broad = main and theory == "BH" and h == .05 and family == FF_MODEL
            n = len(noise) if broad else PAIR_N
            targets = {k:draws[k][:n,idx] for k in (draws if broad else PAIR_THEORIES)
                       if np.isfinite(draws[k][0,idx]).all()}
            if family == FF_MODEL:
                targets["fitted"] = fitted_signal(rows, h)
                if main and theory=="BH":
                    # Also fit precisely the same fitted KM15 replicas with BH alone.
                    targets["fitted_KM15"] = fitted_signal(reaction_rows(d,basis["KM15"]), h)
            yield label, theory, h, family, rows, targets, axes, zhan


def paired_panels(data, ensemble, folder):
    nominal = data[data.nominal]
    axes = fixed_axis(nominal)
    pd.DataFrame(dict(t_abs=PAIR_GRID[:3], electric=axes[:,0], magnetic=axes[:,1])).to_csv(
        folder/"axes.csv", index=False)
    basis = reaction_basis(nominal.reset_index(drop=True))
    for name, terms in basis.items():
        terms.index = nominal.index
        ep = ep_predictor(reaction_rows(nominal, terms))(nominal.GE_kelly, nominal.GM_kelly)
        np.testing.assert_allclose(ep, nominal[name.lower()+"_ep"], rtol=1e-9)
    with ProcessPoolExecutor(max_workers=4) as workers:
        rows = pd.concat(workers.map(panel_job, panel_tasks(data, ensemble, basis, axes)), ignore_index=True)
    if rows["T"].min() < -1e-6:
        raise FitFailure("A separate hall fit missed the shared solution")
    rows.to_csv(folder/"trials.csv.gz", index=False)
    return rows, axes


def distributions(frame, keys, fields):
    """Compare an observed scalar with each paired ensemble, never pooling truth models."""
    results = []
    for group, g in frame.groupby(keys, sort=False, dropna=False):
        data = g[g.truth=="data"]
        if len(data)!=1:
            raise ValueError(f"Expected one data row for {group}")
        for truth, replicas in g[g.truth!="data"].groupby("truth",sort=False):
            trials = replicas[replicas.replica>=0]
            exact = replicas[replicas.replica==-2]
            for key in fields:
                observed = data[key].iat[0]
                if not np.isfinite(observed):
                    continue
                x = trials[key].to_numpy(float)
                x = x[np.isfinite(x)]
                record = dict(zip(keys,group), truth=truth, quantity=key, observed=observed,
                              valid=len(x), attempted=len(trials))
                if len(exact):
                    record["noiseless"] = exact[key].iat[0]
                if len(x):
                    q = np.quantile(x,[.025,.5,.95,.975])
                    record.update(mean=x.mean(), sd=x.std(ddof=1), low=q[0], median=q[1], q95=q[2],
                                  high=q[3], minimum=x.min(), maximum=x.max(),
                                  ge=(x>=observed).sum(), abs_ge=(abs(x)>=abs(observed)).sum(),
                                  signed_ge=(x*np.sign(observed)>=abs(observed)).sum())
                results.append(record)
    return pd.DataFrame(results)


def panel_summary(panels, folder):
    keys = ["sample","fit","h","family","N","ndf"]
    # Signed shifts, with minus without. Fitted nulls have different centers, so exclude them.
    v = panels[panels["sample"].isin(["restricted","without"]) & ~panels.truth.str.startswith("fitted")]
    idx = ["fit","h","family","truth","replica"]
    values = ["IP3","CF2","rE","rM","T","gap0.3","gap0.5","zhan_RMS"]
    values += ["chi2"] + [f"{k}{x:g}" for x in PAIR_GRID for k in ("GE","GM","R")]
    v = v.set_index(["sample",*idx])[values]
    shift = (v.loc["restricted"]-v.loc["without"]).reset_index()
    shift["split"] = shift.IP3-shift.CF2
    omission = distributions(shift,idx[:3],values+["split"])
    omission.to_csv(folder/"omission.csv",index=False)

    data = panels[panels.truth=="data"].set_index(keys)
    mc = panels[panels.replica>=0].copy()
    match = data.loc[pd.MultiIndex.from_frame(mc[keys])]
    mc["high_T"] = mc["T"]>=match["T"].to_numpy()
    mc["joint_tail"] = (mc.high_T & (mc["gap0.5"]>=match["gap0.5"].to_numpy())).astype(float)
    mc.loc[mc["gap0.5"].isna() | match["gap0.5"].isna().to_numpy(),"joint_tail"] = None
    mc["failed"] = mc["T"].isna()
    mc["nonpositive_Lee"] = (1+NORM["lee2026"]*mc.pull_lee2026 <= 0).astype(float).where(mc.pull_lee2026.notna())
    mc["failed_radius"] = mc.rE.isna() & (mc.family==FF_MODEL) & mc["sample"].isin(["without","restricted"])
    mc["edge_T"] = mc.high_T & (mc.A_edge|mc.B_edge|mc.edge)
    counts = ["failed","failed_radius","A_edge","B_edge","edge","edge_ip","edge_cf","high_T","edge_T","joint_tail"]
    mc.groupby(keys+["truth"])[counts+["nonpositive_Lee"]].sum(min_count=1).to_csv(folder/"checks.csv")
    fields = ["chi2","T","gap0.2","gap0.3","gap0.5",*values[:4],"R0.5","R0.695","zhan_RMS"]
    fields += [c for c in panels if c.startswith(("cost_","pull_","delta"))]
    summary = distributions(panels,keys,fields)
    # A null estimated from these data cannot validate an external polarization discrepancy.
    summary = summary[~(summary.truth.str.startswith("fitted") & summary.quantity.str.startswith(("zhan","delta")))]
    summary.to_csv(folder/"panels.csv",index=False)
    return summary


def cut_summary(rows, folder):
    """Contrast on the same ID first. Only then summarize over noise realizations."""
    keys = ["sample","weight","truth","replica"]
    fields = ["IP3","CF2","rE","rM","R"]
    cuts = rows.set_index([*keys,"cut_pct"])[fields].unstack()
    contrasts = []
    for lo,hi in [(3.,5.), (4.,4.5), (4.5,6.), (5.,10.)]:
        diff = cuts.xs(hi,level=1,axis=1)-cuts.xs(lo,level=1,axis=1)
        contrasts.append(diff.reset_index().assign(test=f"{hi:g} minus {lo:g}"))
    for lo,hi in [(1,10),(3,7),(4.5,6)]:
        def span(x):
            v = x.loc[:,lo:hi]
            return v.max(axis=1,skipna=False)-v.min(axis=1,skipna=False)
        delta = pd.DataFrame({k:span(cuts[k]) for k in fields})
        contrasts.append(delta.reset_index().assign(test=f"range {lo:g} to {hi:g}"))
    table = distributions(pd.concat(contrasts),["sample","weight","test"],fields)
    table.to_csv(folder/"cut_changes.csv",index=False)
    scores = distributions(rows,["sample","weight","cut_pct","N"],fields)
    scores.to_csv(folder/"cuts.csv",index=False)


def contrast_summary(local, matches, panels, folder):
    mc = panels.query("fit=='BH' and h==.05 and family==@FF_MODEL")
    global_s = mc[mc["sample"].isin(["restricted","without"]) & ~mc.truth.str.startswith("fitted")]
    idx = ["sample","truth","replica"]
    merged = local.copy()
    for u in PAIR_GRID[:3]:
        lookup = global_s.set_index(idx)[f"gap{u:g}"]
        use = merged.center.eq(u)
        merged.loc[use,"global"] = lookup.reindex(pd.MultiIndex.from_frame(merged.loc[use,idx])).to_numpy()
    merged["difference"] = merged["global"]-merged.local
    summary = distributions(merged,["sample","center"],["local","global","difference"])
    summary.to_csv(folder/"bands.csv",index=False)
    keys = ["sample","center","width","scan","links","matchedA","matchedB","scansA","scansB"]
    table = distributions(matches,keys,["raw","corrected"])
    missing = matches.loc[matches.links.eq(0),keys].assign(truth="no links")
    pd.concat([table,missing]).to_csv(folder/"matches.csv",index=False)


def band_job(job):
    """Estimate the Hall B minus Hall A projection with two free strengths in each local band."""
    label, d, targets, axis, center = job
    _, gap, _ = local_solver(d, center, axis, report_edge=True)
    out = []
    for name, y in targets.items():
        for i, draw in enumerate(y[:PAIR_N]):
            try:
                value, edge = gap(draw)
            except FitFailure:
                value, edge = np.nan, False
            out.append(dict(sample=label, center=center, truth=name, replica=i if name!="data" else -1,
                            local=value, edge=edge))
    return pd.DataFrame(out)


def matched_targets(data, draws):
    """Use the original draw IDs after removing Saylor. A reused neighbor fluctuates only once."""
    targets = dict(data=data.cross_section.to_numpy()[None], **draws)
    for label, sample in saylor_pair(data[data.nominal]):
        y = {name:v[:,sample.index] for name,v in targets.items()}
        d = sample.reset_index(drop=True)
        d["scan"] = scan_ids(d)
        d["hallB"] = d.dataset.isin(CLAS_DATA)
        d["f"] = d.bh_wE*d.GE_kelly**2/d.bh_kelly
        yield label, d, y


def paired_local(data, draws, axes, folder):
    jobs = [(label,d,y,v,u) for label,d,y in matched_targets(data, draws)
            for u,v in zip(PAIR_GRID, axes)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        trials = pd.concat(pool.map(band_job, jobs), ignore_index=True)
    trials.to_csv(folder/"local_trials.csv.gz", index=False)
    return trials


def match_vectors(d, label, links):
    """One scalar contrast per window, with separate entries for the five central scans."""
    for center in PAIR_GRID[:3]:
        band = d[(d.t_abs-center).abs() <= .05+1e-10]
        a, b = band[~band.hallB], band[band.hallB]
        dt = np.abs(a.t_abs.to_numpy()[:,None]-b.t_abs.to_numpy())
        df = np.abs(a.f.to_numpy()[:,None]-b.f.to_numpy())
        for width in (.5, 1., 2.):
            i,k = np.where((dt <= .01*width+1e-10) & (df <= .02*width+1e-10))
            main = center == .30 and width == 1.
            scan = a.scan.to_numpy()[i]
            for group in (["all",*np.unique(scan)] if main else ["all"]):
                use = np.ones(len(i),bool) if group == "all" else scan == group
                ii, kk = i[use], k[use]
                counts, weights = link_weights(a, b, ii, kk)
                meta = dict(sample=label, center=center, width=width, scan=group, links=len(ii), **counts)
                if not len(ii):
                    yield meta, None
                    continue
                left, right = a.iloc[ii], b.iloc[kk]
                if group != "all":
                    meta.update(left.iloc[0][["dataset","ebeam",*SETTING]].to_dict())
                elif width == 1.:
                    links.append(pd.DataFrame(dict(sample=label, center=center, scan=scan,
                                 row_A=left.row.to_numpy(int), row_B=right.row.to_numpy(int),
                                 weight=weights, dt=dt[ii,kk], df=df[ii,kk])))
                w = (np.bincount(right.index, weights, minlength=len(d))
                     - np.bincount(left.index, weights, minlength=len(d)))
                yield meta, w


def direct_comparisons(data, draws, panels, folder):
    """Compare raw and scale-corrected yields. Use BH fit multipliers for data and every truth."""
    results, links, profiles = [], [], []
    fixed = panels[(panels.fit=="BH") & (panels.family==FF_MODEL) & (panels.h==.05)]
    for label, d, trials in matched_targets(data,draws):
        fits = fixed[fixed["sample"]==label]
        errors = error_model(d,.05)
        solve = grid_solver(d, FF_MODEL, paired=True)
        bh = d.bh_kelly.to_numpy()
        contrasts = list(match_vectors(d, label, links))
        # Add the noiseless template to the MC comparisons, profiling its own scales.
        for truth, y in trials.items():
            obs = fits[fits.truth==truth].sort_values("replica")
            assert len(y)==len(obs)
            names = ["pull_"+k for k in d.dataset.unique()]
            pulls = obs[names].to_numpy()
            prior = y/bh
            if truth in PAIR_THEORIES:
                mean = d[{"BH":"bh_kelly","KM15":"km15_ep","GK16":"gk16_ep"}[truth]].to_numpy()
                ge, gm = SHAPE_MODELS[FF_MODEL][0](d.t.to_numpy(), *solve(mean))
                _, shift, _ = profile_scales(mean, ep_predictor(d)(ge,gm), *errors)
                pulls = np.vstack([pulls, [shift[k] for k in d.dataset.unique()]])
                prior = np.vstack([prior, mean/bh])
            scale = 1+d.norm_fraction.to_numpy()*pulls[:,pd.factorize(d.dataset)[0]]
            corrected = np.divide(prior, scale, out=np.full_like(prior,np.nan), where=scale>0)
            if truth=="data":
                profiles.append(d[["row","dataset","t_abs","phi_trento_deg","f","case"]].assign(
                    sample=label, raw=prior[0], corrected=corrected[0], KM15=d.km15_ep/bh, GK16=d.gk16_ep/bh))
            for meta,w in contrasts:
                if w is None:
                    if truth=="data":
                        results.append(dict(**meta,truth=truth,replica=-1))
                    continue
                # A nonpositive scale invalidates only contrasts that actually use it.
                used = w!=0
                raw, prof = prior@w, corrected[:,used]@w[used]
                minimum = scale[:,used].min(axis=1)
                for i in range(len(raw)):
                    # -1 identifies data, -2 the exact noiseless model.
                    rid = -1 if truth=="data" else (-2 if i==len(y) else i)
                    results.append(dict(**meta, truth=truth, replica=rid, raw=raw[i],
                                        corrected=prof[i], min_scale=minimum[i]))
    table = pd.DataFrame(results)
    table.to_csv(folder/"match_trials.csv.gz", index=False)
    pd.concat(links).to_csv(folder/"links.csv", index=False)
    profile = pd.concat(profiles, ignore_index=True)
    profile.to_csv(folder/"reduced.csv", index=False)
    return table, profile


def paired_decisions(data, trials, scores, cuts, folder):
    """Verify all measured fits against Stage 3, then summarize the twelve fixed-row tests."""
    path = OUTPUT.parent/"reaction84"
    keys = ["sample","fit","h"]
    main = trials[trials["sample"].isin(["restricted","without"]) & (trials.family==FF_MODEL)]
    measured = main[main.truth=="data"].set_index(keys)
    reference = pd.read_csv(path/"fixed.csv").rename(columns={"sample":"label","mask":"sample","theory":"fit"})
    ref = reference.set_index(keys).loc[measured.index]
    cut_keys = ["sample","weight","cut_pct","N"]
    observed = cuts[cuts.truth=="data"].set_index(cut_keys)
    old = pd.read_csv(path/"thresholds.csv").rename(columns={"R0.5":"R"}).set_index(cut_keys)
    if len(observed)!=148 or len(old)!=148 or len(measured)!=12:
        raise ValueError("Unexpected Stage 3 comparisons")
    for a,b,fields in [(measured,ref,["N","chi2","T","rE","rM","IP3","CF2","R0.5"]),
                       (observed,old.loc[observed.index],["rE","rM","IP3","CF2","R"])]:
        np.testing.assert_allclose(a[fields],b[fields],atol=1e-5,rtol=1e-7)
    # Check the actual paired draws, not just the observed central values.
    idx = ["sample","truth","replica"]
    bh = main[(main.fit=="BH") & (main.h==.05)].set_index(idx)
    for weight, subset in cuts[cuts.cut_pct==5].groupby("weight"):
        v = subset.set_index(idx)
        np.testing.assert_allclose(v[["rE","rM","R"]],bh.loc[v.index,["rE","rM","R0.5"]],atol=1e-9)
    # New rows at 4.5%, and at 5% relative to 3%. These nesting changes are independent of h.
    counts = cuts[cuts.truth=="data"].query("weight=='fixed'").pivot(index="sample",columns="cut_pct",values="N")
    fields = ["N","ndf","chi2","T","gap0.5","R0.5","zhan_RMS","rE","rM"]
    table = measured[fields].copy()
    table["removed_Saylor"] = int(data.nominal.sum())-table.N
    for a,b in [(4,4.5),(3,5)]:
        table[f"added_{a}_to_{b}"] = (counts[b]-counts[a]).reindex(table.index, level="sample")
    fitted = scores[(scores.truth=="fitted") & (scores.family==FF_MODEL)]
    for key in ("chi2","T"):
        s = fitted[fitted.quantity==key].set_index(keys)
        for stat in ("mean","sd","q95","ge","valid"):
            table[f"{key}_null_{stat}"] = s[stat]
    for key in ("rE","rM","R0.5","T"):
        table[key+"_vs_BH"] = table[key]-table[key].xs("BH",level="fit").reindex(table.index.droplevel("fit")).values
        table[key+"_vs_h05"] = table[key]-table[key].xs(.05,level="h").reindex(table.index.droplevel("h")).values
    table.to_csv(folder/"decision.csv")

    # Subtract before summarizing. Limit the comparison to identical observations and draw IDs.
    idx = ["sample","h","truth","replica"]
    paired = main[main.replica<PAIR_N].copy()
    # Alias the KM15 fitted null for this comparison only. The two masks have different inputs.
    paired.loc[(paired.fit=="KM15") & (paired.truth=="fitted"),"truth"] = "fitted_KM15"
    x = paired[paired.truth.isin(["data",*PAIR_THEORIES,"fitted_KM15"])].set_index(["fit",*idx])
    fields = ["chi2","T","IP3","CF2","rE","rM","R0.5","zhan_RMS"]
    rows = []
    for model in PAIR_THEORIES[1:]:
        reaction = x.loc[model,fields]
        diff = reaction-x.loc["BH",fields].loc[reaction.index]
        diff.loc[diff.index.get_level_values("truth")=="fitted_KM15","zhan_RMS"] = np.nan
        rows.append(diff.reset_index().assign(model=model))
    results = distributions(pd.concat(rows),["sample","h","model"],fields)
    results[results.valid>0].to_csv(folder/"reaction_changes.csv",index=False)


def paired_figures(panels, profiles, cuts, folder):
    """All panels show measurements and conditional checks. No external points enter a fit."""
    def save(fig, ax, name, caption, columns=4):
        for a in ax.flat:
            a.grid(color="#dce3e9", lw=.55)
            a.set_axisbelow(True)
        handles, labels = ax.flat[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", ncol=columns, frameon=False, markerscale=1.15)
        fig.text(.5, .012, caption, ha="center", fontsize=11)
        pad = .46/fig.get_figheight()
        fig.tight_layout(rect=(.008, .65*pad, .99, 1-pad))
        fig.savefig(folder/f"{name}.png",dpi=220)
        plt.close(fig)

    masks = [("restricted","With restricted Saylor"), ("without","Without Saylor")]
    colors = dict(BH=TEAL, KM15=BLUE, GK16=ORANGE)
    with plt.rc_context({"font.family":"STIXGeneral", "mathtext.fontset":"stix", "font.size":13,
                         "xtick.direction":"in", "ytick.direction":"in", "xtick.top":True, "ytick.right":True}):
        fig, ax = plt.subplots(1,2,figsize=(11,4.9),sharex=True,sharey=True)
        fixed = panels[(panels.fit=="BH") & (panels.family==FF_MODEL) & (panels.h==.05)]
        for a,(label,title) in zip(ax.flat,masks):
            sub = fixed[fixed["sample"]==label]
            a.axhline(0,color=".45",lw=.8)
            for name,color in colors.items():
                v = sub[sub.truth==name]
                a.scatter(v["T"],v["gap0.5"],color=color,s=7,alpha=.35,rasterized=True)
                a.scatter([],[],color=color,s=24,label=name+" input")
            v = sub[sub.truth=="data"]
            a.scatter(v["T"],v["gap0.5"],color="black",marker="*",s=140,label="Measurements",zorder=5)
            a.set(title=title,xlabel=r"Decrease in $\chi^2$ for separate hall fits, $T$",
                  ylabel=r"$S_{\mathrm{B}}-S_{\mathrm{A}}$ at $-t=0.50$ GeV$^2$ (pp)",xlim=(-2,100),ylim=(-14,14))
        save(fig,ax,"direction","BH fits at h = 0.05. Each input uses the same 1,000 experimental fluctuations. Positive values indicate a larger Hall B result.")

        fig, ax = plt.subplots(2,3,figsize=(12,7),sharex=True,sharey="col")
        for i,(label,title) in enumerate(masks):
            sub = cuts[(cuts["sample"]==label) & cuts.truth.isin(["data","KM15"])]
            for a,key,text in zip(ax[i],["rE","rM","R"],[r"$\Delta r_E$ (fm)",r"$\Delta r_M$ (fm)",r"$\Delta R(0.50)$"]):
                a.axvline(5,color=".45",lw=.8)
                a.axhline(0,color=".45",lw=.8)
                for kind,line,color,legend in [("fixed","-",BLUE,r"$h=0.05$"),("coupled","--",ORANGE,r"$h=\epsilon$")]:
                    q = sub[sub.weight==kind].pivot(index="replica",columns="cut_pct",values=key)
                    change = q.sub(q[5],axis=0)
                    lo,hi = change.drop(-1).quantile([.025,.975]).to_numpy()
                    a.plot(q.columns, change.loc[-1], line, color=color,lw=1.8,label=legend+" data")
                    a.fill_between(q.columns,lo,hi,color=color,alpha=.16,label=legend+" KM15 interval")
                a.set(title=title,ylabel=text,xticks=range(1,11),xlim=(1,10))
                if i:
                    a.set_xlabel(r"Selection threshold $\epsilon$ (%)")
        save(fig,ax,"thresholds","Changes relative to 5% in each BH fit. Shading gives the central 95% of 200 paired KM15 changes at each threshold.")

        fig, ax = plt.subplots(3,4,figsize=(14,9),sharex="col",sharey=True)
        names = ["jo2015","defurne2015","saylor2018","defurne2017","lee2026","georges2022"]
        for j,key in enumerate(names):
            g = profiles[(profiles["sample"]=="restricted") & (profiles.dataset==key)]
            angle = np.minimum(g.phi_trento_deg,360-g.phi_trento_deg)
            for a,x,lim,text in zip(ax[j//2,2*(j%2):], (g.t_abs,angle), (1,180),
                                    (r"$-t$ (GeV$^2$)",r"Folded $\phi$ (degrees)")):
                a.axhline(1,color=".45",lw=.9)
                a.scatter(x,g.raw,s=9,alpha=.45,color=BLUE,label="Measured / Kelly BH")
                a.scatter(x,g.KM15,s=7,alpha=.65,color=ORANGE,label="KM15 / Kelly BH")
                a.set(xlim=(0,lim),ylim=(0,2),xlabel=text,ylabel="Cross section ratio",
                      title=f"{key[:-4].title()} ({key[-4:]})")
        save(fig,ax,"reduced","Selected measurements before fitting experimental normalizations. The plots show the kinematic coverage and scatter of individual ratios.",2)


def paired_study():
    """Review Stage 4. No new selection, estimator choice or manuscript results."""
    folder = OUTPUT.parent/"paired85"
    folder.mkdir(exist_ok=True)
    prior = OUTPUT.parent/"reaction84"
    paths = [Path(__file__), OUTPUT.parent/"review82/journal_rows.csv", OUTPUT.parent/"combined/gk16_cffs.csv",
             OUTPUT/"saylor2018/data.csv", INPUT/"elastic_checks.csv", prior/"membership.csv",
             prior/"fixed.csv", prior/"thresholds.csv"]
    write_hashes(folder, paths)
    data = paired_inputs()
    data[["dataset","row","source_line","nominal","net_nonbh_frac"]].to_csv(
        folder/"parent.csv", index_label="noise_column")
    ensemble = paired_draws(data)
    draws = ensemble[0]
    panels, axes = paired_panels(data, ensemble, folder)
    print("Common and separate fits completed", flush=True)
    scores = panel_summary(panels, folder)
    local = paired_local(data, draws, axes, folder)
    matches, profiles = direct_comparisons(data, draws, panels, folder)
    contrast_summary(local, matches, panels, folder)
    print("Local fits and direct matches completed. Starting paired threshold scans.", flush=True)
    cuts = paired_cuts(data, draws, folder)
    cut_summary(cuts, folder)
    paired_decisions(data, panels, scores, cuts, folder)
    paired_figures(panels, profiles, cuts, folder)
    print(f"Stage 4 complete. See {folder/'decision.csv'}")


# Step 86. Compress only repeated evaluations of the same form factors. Every
# measured row still has its own angle, kinematic weights, errors and draw.
class RecoveryFit:
    """Batched Gauss–Newton with exact profiling of the experimental scales."""

    def __init__(self, data, h):
        self.data, self.h = data, h
        self.sigma = error_model(data, h)[0]
        exp = pd.factorize(data.dataset)[0]
        key, self.row = np.unique(np.column_stack((exp, data.t_abs)), axis=0, return_inverse=True)
        self.u, self.group = key[:,1], key[:,0].astype(int)
        self.first = np.r_[0, 1+np.flatnonzero(np.diff(self.group))]
        self.prior = data.groupby('dataset',sort=False).norm_fraction.first().to_numpy()**-2
        # The whitened prediction is B times (GE², GM², GE, GM, 1).
        cols = ["bh_wE","bh_wM"]
        if "ep_d" in data:
            cols += ["ep_e","ep_m","ep_d"]
        self.B = data[cols].to_numpy().T/self.sigma
        self.gram = np.array([[np.bincount(self.row,a*b) for b in self.B] for a in self.B])

    def compress(self, y):
        """Sufficient statistics Bᵀy by experiment and transfer, plus the overall yᵀy."""
        obs = y/self.sigma
        order = np.argsort(self.row)
        first = np.r_[0, np.cumsum(np.bincount(self.row))[:-1]]
        by = np.array([np.add.reduceat((obs*b)[:,order],first,axis=1) for b in self.B])
        return by, np.sum(obs**2,axis=1)

    def equations(self, e, m, de, dm, by):
        # Compute the exact profiled cost minus constants. Subscripts refer to
        # the two Sachs amplitudes, with the shape derivatives supplied below.
        gram = self.gram
        ee, mm = e*e, m*m
        w = [a[0]*ee+a[1]*mm for a in gram]
        xy = by[0]*ee+by[1]*mm
        if len(w)>2:
            for a,b in zip(w,gram):
                a += b[2]*e+b[3]*m+b[4]
            xy += by[2]*e+by[3]*m+by[4]
        xx = w[0]*ee+w[1]*mm
        xe, xm = 2*e*w[0], 2*m*w[1]
        ye, ym = 2*e*by[0], 2*m*by[1]
        he, hm, cross = 4*ee*gram[0,0], 4*mm*gram[1,1], 4*e*m*gram[0,1]
        if len(w)>2:
            xx += w[2]*e+w[3]*m+w[4]
            xe += w[2]
            xm += w[3]
            ye += by[2]
            ym += by[3]
            he += 4*e*gram[0,2]+gram[2,2]
            hm += 4*m*gram[1,3]+gram[3,3]
            cross += 2*e*gram[0,3]+2*m*gram[1,2]+gram[2,3]
        a,b = [np.add.reduceat(x,self.first,axis=1)+self.prior for x in (xx,xy)]
        scale = (b/a)[:,self.group]
        cost = -(b*b/a).sum(axis=1)
        # Eliminate each scale from the normal equations by a Schur complement.
        de, dm = de*scale[:,None], dm*scale[:,None]
        mul = lambda j,k: j @ k.swapaxes(1,2)
        rhs = (de @ (ye-scale*xe)[...,None]) + (dm @ (ym-scale*xm)[...,None])
        mat = mul(de*he[:,None]+dm*cross[:,None],de)+mul(dm*hm[:,None]+de*cross[:,None],dm)
        mix = np.add.reduceat(de*xe[:,None]+dm*xm[:,None],self.first,axis=2)
        # Exact normal matrix of the profiled residuals, including the derivative
        # of each optimal multiplier away from a zero-residual solution.
        rem = np.add.reduceat(de*(ye-scale*xe)[:,None]+dm*(ym-scale*xm)[:,None],self.first,axis=2)
        rem /= (b/a)[:,None]
        return cost, rhs, mat-mul(mix/a[:,None],mix)+mul(rem/a[:,None],rem)

    def solve(self, family, stats, start=None, lock=None):
        """One row per experiment replica. Failed solves keep their original index."""
        by, y2 = stats
        kinds = family.split("/")
        p = (np.tile(list(SHAPE_MODELS[family][2].values()),(len(y2),1))
             if start is None else start.copy())
        idx = np.arange(len(p))
        chi = np.full(len(p),np.nan)
        prev = np.full(len(p),np.inf)
        anchor = p.copy()
        info = np.full((len(p),p.shape[1],p.shape[1]),np.nan) if lock is None else None
        with np.errstate(all="ignore"):
            for step in range(32):
                q = p[idx]
                basis = np.broadcast_to(np.eye(p.shape[1]),(len(q),p.shape[1],p.shape[1]))
                if lock is not None:
                    basis = impose_profile(q,*lock)
                e,de = shape_gradient(self.u,q,0,kinds[0],basis)
                m,dm = shape_gradient(self.u,q,1,kinds[1],basis)
                cost,rhs,H = self.equations(e,m,de,dm,by[:,idx])
                try:
                    direction = np.linalg.solve(H,rhs)
                except np.linalg.LinAlgError:
                    break
                gain = (direction*rhs).sum(axis=(1,2))
                done = (gain>=0)&(gain<1e-8)
                ok = done.copy()
                if done.any():
                    ok[done] = regular_fit(q[done],kinds,self.u.max())
                chi[idx[ok]] = cost[ok]+self.prior.sum()+y2[idx[ok]]
                p[idx[ok]] = q[ok]
                if info is not None:
                    info[idx[ok]] = H[ok]
                # Backtrack steps that worsen the objective. A final independent
                # least-squares pass handles poles and difficult boundary solutions.
                keep = ~done
                if not keep.any():
                    break
                good = (cost<=prev[idx]+1e-9) & np.isfinite(gain)
                take = idx[good]
                anchor[take], prev[take] = q[good], cost[good]
                p[take] = q[good]+(basis[good]@direction[good])[...,0]
                fail = idx[~good]
                p[fail] = .5*(anchor[fail]+p[fail])
                idx = idx[keep]
        p[~np.isfinite(chi)] = np.nan
        return p,chi,info


def shape_gradient(u, p, k, family, basis):
    """Return G and its analytic derivatives with respect to free parameters."""
    a,b = p[:,k,None],p[:,k+2,None]
    norm = 1. if not k else MU_P
    if family.startswith("IP"):
        c = p[:,4,None] if family=="IP3" else 0.
        g = norm/(1+u*(a+u*(b+u*c)))
        da = -u*g*g/norm
        db = da*u
    elif family=="CF2":
        z = 1+u*(a+b)
        g = norm*(1+b*u)/z
        da,db = -u*g/z,norm*a*(u/z)**2
    else:
        z = a*u
        g = norm*np.exp(-np.log1p(b*z)/b)
        da = -g*u/(1+b*z)
        db = g*(np.log1p(b*z)-b*z/(1+b*z))/b**2
    jac = basis[:,k,:,None]*da[:,None]+basis[:,k+2,:,None]*db[:,None]
    if family=="IP3":
        jac += basis[:,4,:,None]*(db*u)[:,None]
    return g,jac


def regular_fit(p, kinds, end):
    ok = np.isfinite(p).all(axis=1) & (p[:,:2].min(axis=1)>0)
    for k,name in enumerate(kinds):
        b = p[:,k+2]
        if name=="P-pole":
            ok &= b>1e-7
        elif name=="CF2":
            ok &= 1+end*b>0
        elif name=="IP2":
            ok &= 1+end*(p[:,k]+end*b)>0
        else:
            ok &= np.array([positive_polynomial(end,a,c,d) for a,c,d in p[:,[0,2,4]]])
    return ok


# All four calibrations have the same generator labels and draw IDs. No interval
# or model ranking is transferred between samples, reactions or covariances.
REVIEW_RADII = (.72,.76,.80,.84,.88,.92,.96,1.)
RECOVERY_GRID = list(product(REVIEW_RADII, REVIEW_RADII, SHAPE_LABELS, SHAPE_LABELS))
CANDIDATES = ELECTRIC+MAGNETIC
DEDICATED = [*E_PAIR,FF_MODEL]
RECOVERY_RUNS = {"train":(8601,200), "test":(8602,200), "scan":(8603,200), "stress":(8604,1000)}


def calibration_inputs():
    d = paired_inputs()
    d = d[d.nominal].reset_index(drop=True)
    terms = reaction_basis(d)["KM15"]
    return d, reaction_rows(d,terms)


def recovery_context(data, mask, reaction):
    keep = (data.dataset!="saylor2018").to_numpy() if mask=="without" else np.ones(len(data),bool)
    return RecoveryFit(data[keep], .05 if reaction=="BH" else 0.), keep


def recovery_truths(data, central):
    # Separate stress rows never set the grid quantiles or the estimator choice.
    stress = {name:r for name,(_,r) in empirical_targets(data).items()}
    stress["spectroscopy"] = (.84087,KELLY_RADII[1])
    for name,p in central.items():
        stress[name] = slope_radii(*p[:2])
    extra = [(.86,.86,a,b) for a,b in product((.5,1.4),repeat=2)]
    return list(stress)+extra, np.array([*stress.values(),*[x[:2] for x in extra]])


def recovery_forms(u, key, central):
    """Return physical GE and GM including the magnetic moment exactly once."""
    if isinstance(key,str) and key in central:
        return SHAPE_MODELS[FF_MODEL][0](-u,*central[key])
    if isinstance(key,str) and key=="spectroscopy":
        return (kelly_proton(-u*(.84087/KELLY_RADII[0])**2)[0],kelly_proton(-u)[1])
    if isinstance(key,tuple) and isinstance(key[2],float):
        x = u*.86**2/(6*HBARC**2)
        e,m = [modified_dipole(x,(1+x/2)**-2,.30,b) for b in key[2:]]
    else:
        e,m = input_forms(u,key)
    return e,MU_P*m


def recovery_noise(data, run):
    seed,n = RECOVERY_RUNS[run]
    noise,scale,_ = replica_noise(data,n,seed)
    if run=="scan":
        noise = scan_noise(data,noise,1.,seed=8613)
    return noise,scale


def local_magnetic(slope, info):
    """Propagate the fitted slope error to rM without rescaling by the reduced objective."""
    return .5*HBARC*np.sqrt(6*np.linalg.inv(info)[...,1,1]/slope)


def solve_family(fit, y, stats, family):
    """Repeat unconverged or nonphysical batch solutions with the original fitter."""
    p,cost,info = fit.solve(family,stats)
    retry = ~np.isfinite(cost)
    if retry.any():
        p[retry] = fit_batch(fit.data,y[retry],family,fit.h)
        residual = form_residuals(fit.data,fit.h,model=family)
        for i in np.where(retry & np.isfinite(p).all(axis=1))[0]:
            r = residual(p[i],y[i])
            cost[i] = r@r
            if family==FF_MODEL:
                jac = np.array([residual(p[i]+1j*v,y[i]).imag/1e-20 for v in np.eye(4)*1e-20])
                info[i] = jac@jac.T
    local = np.full(len(y),np.nan)
    if family==FF_MODEL:
        ok = (p[:,1]>0) & np.isfinite(info).all(axis=(1,2))
        local[ok] = local_magnetic(p[ok,1],info[ok])
    return p,cost,local,retry


def check_minima(fit, y, stats, models, block, key):
    """Check the CF branch and the nested IP2/IP3 minima on the same targets."""
    changed = np.zeros(block.shape[:2],dtype=bool)
    for j,model in enumerate(models):
        v = block[j]
        # Recover the rare iteration-limit failures on the exact same draw.
        for r in np.flatnonzero(~np.isfinite(v[:,5])):
            residual = form_residuals(fit.data,fit.h,model=model)
            initial = list(SHAPE_MODELS[model][2].values())
            lower = shape_limits(model,fit.u.max())
            alt = least_squares(residual,initial,args=(y[r],),bounds=(lower,np.inf),
                                ftol=1e-13,max_nfev=3000)
            if not alt.success or not regular_fit(alt.x[None],model.split("/"),fit.u.max())[0]:
                raise FitFailure(f"Missing {model} draw {r}, input {key}")
            v[r,:len(initial)],v[r,5],changed[j,r] = alt.x,2*alt.cost,True
            if model==FF_MODEL:
                v[r,6] = local_magnetic(alt.x[1],alt.jac.T@alt.jac)
        if model==FF_MODEL:
            # Opposite ends of the CF branch can give distinct stationary points.
            start = np.where((v[:,3]<-.64)[:,None],[2.,4.,1.,-.4],[4.,2.8,-2.,-.93])
        elif model==E_PAIR[0] and ELECTRIC[2] in models:
            start = np.column_stack((block[models.index(ELECTRIC[2]),:,:4],np.zeros(len(y))))
        elif model=="P-pole/CF2":
            start = np.tile([2.,4.,.5,-.4],(len(y),1))
        else:
            continue
        q,c,H = fit.solve(model,stats,start)
        use = np.isfinite(c) & (c<v[:,5]-1e-6)
        changed[j] |= use
        v[use,:q.shape[1]],v[use,5] = q[use],c[use]
        if model==FF_MODEL and use.any():
            v[use,6] = local_magnetic(q[use,1],H[use])
        if model==E_PAIR[0]:
            for r in np.flatnonzero(v[:,5]>block[models.index(ELECTRIC[2]),:,5]+1e-6):
                # The IP2 solution is feasible for IP3 at zero cubic coefficient.
                residual = form_residuals(fit.data,fit.h,model=model)
                result = least_squares(residual,start[r],args=(y[r],),ftol=1.e-13,max_nfev=3000,
                                       bounds=(shape_limits(model,fit.u.max()),np.inf))
                if (not result.success or not positive_polynomial(fit.u.max(),*result.x[[0,2,4]])
                        or 2*result.cost>block[models.index(ELECTRIC[2]),r,5]+1.e-6):
                    raise FitFailure(f"Review nested minimum for {key}, draw {r}")
                v[r,:5],v[r,5],changed[j,r] = result.x,2*result.cost,True
    return changed


def fit_truths(job):
    """A worker handles a block of truths, reusing the same fluctuations throughout."""
    fit,noise,scales,keys,central,models = job
    predict = ep_predictor(fit.data)
    rows,changes = [],[]
    for key in keys:
        signal = predict(*recovery_forms(fit.data.t_abs.to_numpy(),key,central))
        if np.any(signal<=0):
            raise ValueError(f"Nonpositive generated cross section for {key}")
        y = signal*scales+noise
        stats = fit.compress(y)
        block = np.full((len(models),len(y),8),np.nan)
        for j,model in enumerate(models):
            p,cost,local,retry = solve_family(fit,y,stats,model)
            block[j,:,:p.shape[1]] = p
            block[j,:,5:] = np.column_stack((cost,local,retry))
        changes.append(check_minima(fit,y,stats,models,block,key))
        rows.append(block)
    return np.stack(rows),np.stack(changes)


def review_cases(data):
    cases = {}
    for theory,d in zip(("BH","KM15"),data):
        for mask in ("without","restricted"):
            cases[mask+"_"+theory] = recovery_context(d,mask,theory)
    central = {k:review_fit(f.data,FF_MODEL,error_model(f.data,f.h)).x for k,(f,_) in cases.items()}
    return cases,central


def recovery_production(data, cases, central, folder, *, grid=RECOVERY_GRID, runs=("train","stress","test","scan")):
    """Each archive preserves cell, family and replica order. No regenerated replacements."""
    stress,radii = recovery_truths(data,central)
    if "stress" in runs:
        pd.DataFrame(dict(truth=list(map(str,stress)),rE=radii[:,0],rM=radii[:,1])).to_csv(
            folder/"stress_inputs.csv",index=False)
    fields = ENVELOPE_KEYS + (["extra"] if len(grid[0])==5 else [])
    pd.DataFrame(grid,columns=fields).to_csv(folder/"grid.csv",index=False)
    with ProcessPoolExecutor(max_workers=8) as pool:
        for run in runs:
            keys = stress if run=="stress" else grid
            models = DEDICATED if run=="scan" else CANDIDATES
            step = 1 if run=="stress" else 8
            noise,scales = recovery_noise(data,run)
            for label,(fit,keep) in cases.items():
                z,s = noise[:,keep],scales[:,keep]
                jobs = [(fit,z,s,keys[j:j+step],central,models) for j in range(0,len(keys),step)]
                results,changed = [np.concatenate(a) for a in zip(*pool.map(fit_truths,jobs))]
                np.savez(folder/f"{label}_{run}.npz",results=results,models=models,changed=changed)
                print(label,run,"alternate minima by family",changed.sum(axis=(0,2)),flush=True)


def recovery_scales(results, truth):
    """Inversion uses a raw signed charge error and a locally scaled magnetic error."""
    electric = np.mean([np.sqrt(6*HBARC**2*results[k][...,0]) for k in E_PAIR],axis=0)
    joint = results[FF_MODEL]
    magnetic = np.sqrt(6*HBARC**2*joint[...,1])
    return {"E":electric-truth[:,0,None], "M":(magnetic-truth[:,1,None])/joint[...,6]}


def central_radii(fit):
    d = fit.data
    best = {m:review_fit(d,m,error_model(d,fit.h)) for m in DEDICATED}
    joint = best[FF_MODEL]
    e,m = slope_radii(*joint.x[:2])
    ip,cf = [slope_radii(*best[k].x[:2])[0] for k in E_PAIR]
    local = local_magnetic(joint.x[1],joint.jac.T@joint.jac)
    return dict(IP3=ip,CF2=cf,rE=(ip+cf)/2,rM=m,curve_E=e,local_M=local,
                tmin=fit.u.min(),tmax=fit.u.max(),CF_zero=-1/joint.x[3] if joint.x[3]<0 else np.nan)


def paired_rate(hits):
    # Noise ID is the independent sampling unit. A fresh draw moves all truths together.
    v = np.nanmean(hits,axis=0)
    return np.nanmean(v),np.nanstd(v,ddof=1)/np.sqrt(np.isfinite(v).sum())


def interval_review(label, fit, folder, stress, native, baseline=None):
    """Report coverage at each truth, the equal-grid average and independent stress tests."""
    truth = np.array([k[:2] for k in RECOVERY_GRID])
    keys = np.arange(len(truth))%len(SHAPE_LABELS)**2
    center = central_radii(fit)
    # When testing wider shapes, also transfer the interval rules in both
    # directions. Held-out stress targets are identical in the two studies.
    errors = {run:recovery_scales(read_results(folder,label,run),truth) for run in ("train","test")}
    errors["stress"] = recovery_scales(read_results(baseline or folder,label,"stress"),native)
    methods = {"fresh":("train","test"),"held shape":("train","test"),"stress":("train","stress")}
    if baseline is None:
        errors["scan"] = recovery_scales(read_results(folder,label,"scan"),truth)
        methods.update({"shared":("train","scan"),"shared calibrated":("scan","scan")})
    else:
        for run in ("train","test"):
            errors["old "+run] = recovery_scales(read_results(baseline,label,run),truth)
        methods.update({"original on wider":("old train","test"),"wider on original":("train","old test")})
    summary,cells = [],[]
    for ch,level in product(("E","M"),(.68,.95)):
        estimate = center["r"+ch]
        unit = center["local_M"] if ch=="M" else 1.
        q = [(1-level)/2,(1+level)/2]
        for method,(cal,run) in methods.items():
            train = errors[cal][ch]
            test = errors[run][ch]
            if not np.isfinite(train).all():
                raise FitFailure(f"Review missing calibration draws for {label} {ch}")
            lo,hi = np.quantile(train,q)
            low,high = radius_limits("Studentized",(lo,hi),estimate,unit)
            # Estimate numerical precision of the endpoints by deleting blocks
            # of complete fluctuation IDs, preserving all inter-truth correlations.
            jk = np.array([np.quantile(train[:,np.arange(train.shape[1])%10!=j],q) for j in range(10)])
            high_se,low_se = 3*unit*jk.std(axis=0)
            hit = (test>=lo)&(test<=hi)
            if method=="held shape":
                # All 64 pairs of radii of the test shape are absent from training.
                for k in np.unique(keys):
                    a,b = np.quantile(train[keys!=k],q)
                    hit[keys==k] = (test[keys==k]>=a)&(test[keys==k]<=b)
            if method=="shared calibrated":
                # No independent shared panel. Cross-fit the quantiles by full draw IDs.
                for i in range(5):
                    take = np.arange(test.shape[1])%5==i
                    a,b = np.quantile(train[:,~take],q)
                    hit[:,take] = (test[:,take]>=a)&(test[:,take]<=b)
            flags = np.where(np.isfinite(test),hit,np.nan)
            coverage = np.nanmean(flags,axis=1)
            meta = dict(case=label,channel=ch,level=level,method=method)
            if run!="stress":
                avg,se = paired_rate(flags)
                summary.append(dict(**meta,**center,estimate=estimate,low=low,high=high,qlo=lo,qhi=hi,
                                    low_se=low_se,high_se=high_se,coverage=avg,mc_se=se,worst=coverage.min(),best=coverage.max()))
            source = native if run=="stress" else truth
            for i,key in enumerate(stress if run=="stress" else RECOVERY_GRID):
                cells.append(dict(**meta,input=str(key),rE=source[i,0],rM=source[i,1],
                                  bias_units=np.nanmean(test[i]),valid=np.isfinite(test[i]).sum(),
                                  at_least_observed=np.sum(test[i]>=(estimate-source[i,0])/unit)
                                  if ch=="E" else np.nan,
                                  coverage=coverage[i]))
    return summary,cells


def form_predictions(model,params,grid):
    n = len(SHAPE_MODELS[model][2])
    args = np.moveaxis(params[...,:n],-1,0)[...,None]
    ge,gm = SHAPE_MODELS[model][0](-grid,*args)
    return ff_values(ge,gm/MU_P)


def score_candidates(label, central, folder, stress, native, end, grid_keys=RECOVERY_GRID):
    """Compare all seven simultaneous fits using the same draws in every model."""
    scores,diagnostics = [],[]
    grid = np.arange(11,91)/100
    runs = RECOVERY_RUNS if grid_keys == RECOVERY_GRID else ("train","test")
    for run in runs:
        results = read_results(folder,label,run)
        for name,x in results.items():
            n = len(SHAPE_MODELS[name][2])
            limit = (x[...,:2]<1e-8).any(axis=-1)
            for k,kind in enumerate(name.split("/")):
                if kind=="P-pole":
                    limit |= x[...,k+2]<1e-8
                elif kind=="CF2":
                    limit |= 1+end*x[...,k+2]<=1e-8
            keys = stress if run=="stress" else grid_keys
            for j,key in enumerate(keys):
                row = dict(case=label,run=run,model=name,input=str(key),attempted=x.shape[1],
                           failed=np.isnan(x[j,:,5]).sum(),boundary=limit[j].sum(),retried=int(x[j,:,7].sum()))
                diagnostics.append(row)
        if run=="scan":
            continue
        truth = native if run=="stress" else np.array([k[:2] for k in keys])
        common = np.logical_and.reduce([np.isfinite(x[...,5]) for x in results.values()])
        ref = np.stack([ff_values(e,m/MU_P) for e,m in (recovery_forms(grid,k,central) for k in keys)])
        # Hold the reference estimator fixed. Pair the RMSE differences by
        # noise ID so cancellation of common statistical noise is retained.
        reference = {}
        order = ["Mean E",FF_MODEL]+[name for name in results if name!=FF_MODEL]
        for name in order:
            if name=="Mean E":
                diff = recovery_scales(results,truth)["E"][...,None]
                metrics = ["rE"]
            else:
                x = results[name]
                radii = np.sqrt(6*HBARC**2*x[...,:2])-truth[:,None]
                # Mean squared fractional errors across a common 80-transfer grid.
                sums = []
                for i in range(0,len(keys),16):
                    pred = form_predictions(name,x[i:i+16],grid)
                    rel = 100*(pred/ref[i:i+16,None]-1)
                    squared = rel**2
                    windows = (slice(None),slice(40),slice(40,60),slice(60,None))
                    sums.append(np.concatenate([squared[...,w].mean(axis=-1) for w in windows],axis=-1))
                diff = np.concatenate([radii,np.sqrt(np.concatenate(sums))],axis=-1)
                metrics = ["rE","rM"]+[k+"_pct"+suffix for suffix in ("","_11_50","_51_70","_71_90")
                                        for k in OBSERVABLES]
            for j,field in enumerate(metrics):
                err = np.where(common,diff[...,j],np.nan)
                mse = np.nanmean(err**2,axis=1)
                labels = list(map(str,keys)) if run=="stress" else ["grid"]
                for i,source in enumerate(labels):
                    pick = slice(i,i+1) if run=="stress" else slice(None)
                    rmse = np.sqrt(mse[pick].mean())
                    by_id = np.nanmean(err[pick]**2,axis=0)
                    influence = (by_id-rmse**2)/(2*rmse)
                    baseline,other = reference.setdefault((source,field),(rmse,influence))
                    contrast = influence-other
                    scores.append(dict(case=label,run=run,model=name,quantity=field,input=source,
                        valid=common[pick].sum(),rmse=rmse,worst=np.sqrt(mse[pick].max()),
                        vs_reference=rmse-baseline,paired_se=np.nanstd(contrast,ddof=1)/np.sqrt(np.isfinite(contrast).sum()),
                        mc_se=np.nanstd(by_id,ddof=1)/(2*rmse*np.sqrt(np.isfinite(by_id).sum())),
                        bias=np.nanmean(err[pick]) if field in ("rE","rM") else np.nan))
    return scores,diagnostics


def finite_review(label,fit,central,folder,grid_keys=RECOVERY_GRID):
    """Invert fitted/true quantiles. Coverage of the band at each point differs
    from coverage at every grid point in the measured interval simultaneously."""
    grid = np.r_[FF_GRID[FF_GRID<=.9], fit.u.max()]
    truths = np.stack([ff_values(e,m/MU_P) for e,m in
                       (recovery_forms(grid,key,central) for key in grid_keys)])
    evals = [read_results(folder,label,run) for run in ("train","test")]
    rows,spans = [],[]
    for model in (FF_MODEL,"IP2/IP2"):
        p = (central[label] if model==FF_MODEL else
             review_fit_ip2(fit).x)
        center = form_predictions(model,p,grid)
        x,y = [v[model] for v in evals]
        inside = np.ones((*y.shape[:2],3),dtype=bool)
        for start in range(0,len(grid),8):
            sl = slice(start,start+8)
            ref = truths[:,None,:,sl]
            train,test = [form_predictions(model,params,grid[sl])/ref for params in (x,y)]
            def edge_count(z):
                if model==FF_MODEL:
                    return (1+grid[sl]*z[...,3,None]<=1e-8).sum(axis=(0,1))
                return np.zeros(len(grid[sl]),int)
            edge_train,edge_test = map(edge_count,(x,y))
            for level in (.68,.95):
                lo,hi = np.nanquantile(train,[(1-level)/2,(1+level)/2],axis=(0,1))
                valid = np.isfinite(test)
                hits = valid & (test>=lo) & (test<=hi)
                if level==.68:
                    inside &= hits.all(axis=-1)
                for k,obs in enumerate(OBSERVABLES):
                    for j,u in enumerate(grid[sl]):
                        v = test[:,:,k,j]
                        rate,se = paired_rate(np.where(valid[:,:,k,j],hits[:,:,k,j],np.nan))
                        val = center[k,start+j]
                        # The ratio has no finite endpoint interpretation if GM reaches zero.
                        rmse = 100*np.sqrt(np.nanmean((v-1)**2))
                        rows.append(dict(case=label,model=model,t_abs=u,observable=obs,level=level,
                            value=val,low=val/hi[k,j],high=val/lo[k,j],coverage=rate,mc_se=se,
                            valid=np.isfinite(v).sum(),magnetic_edge=edge_test[j],train_edge=edge_train[j],
                            rmse_pct=np.nan if obs=="ratio" and edge_test[j] else rmse,
                            q95_abs_pct=100*np.nanquantile(np.abs(v-1),.95)))
        for k,obs in enumerate(OBSERVABLES):
            rate,se = paired_rate(inside[:,:,k])
            spans.append(dict(case=label,model=model,observable=obs,coverage=rate,mc_se=se,n=len(grid)))
    return rows,spans


def review_fit_ip2(fit):
    """Positive inverse quadratics in both channels provide a finite-transfer control."""
    r = form_residuals(fit.data,fit.h,model="IP2/IP2")
    sol = least_squares(r,[3.,3.,2.,2.],args=(fit.data.cross_section.to_numpy(),),
                        bounds=([0,0,-np.inf,-np.inf],np.inf),ftol=1e-13)
    if not sol.success or not regular_fit(sol.x[None],["IP2","IP2"],fit.u.max())[0]:
        raise FitFailure("IP2/IP2 control")
    return sol


def profile_report(folder,cases,stress):
    rows,cells = [],[]
    for label,run in product(cases,("test","stress")):
        keys = RECOVERY_GRID if run=="test" else stress
        with np.load(folder/f"{label}_profile_{run}.npz") as pack:
            delta,grid = pack["delta"],pack["grid"]
        for level,(single,joint) in PROFILE_CUTS.items():
            for k,obs in enumerate((*OBSERVABLES,"joint")):
                bound = single if k<3 else joint
                v = delta[:,:,k]
                hits = np.where(np.isfinite(v),v<=bound,np.nan)
                for j,u in enumerate([*grid,"all six"]):
                    # No product of pointwise probabilities. Check each entire draw.
                    mask = hits[:,j] if j<len(grid) else hits.min(axis=1)
                    meta = dict(case=label,run=run,level=level,observable=obs,t_abs=u)
                    valid = np.isfinite(mask).sum(axis=1)
                    cov = np.nanmean(mask,axis=1)
                    if run=="test":
                        rate,se = paired_rate(mask)
                        rows.append(dict(**meta,coverage=rate,mc_se=se,worst=cov.min(),best=cov.max(),
                                         valid=valid.sum(),attempted=mask.size))
                    cells.append(pd.DataFrame(dict(**meta,input=list(map(str,keys)),valid=valid,coverage=cov)))
    pd.DataFrame(rows).to_csv(folder/"profile_coverage.csv",index=False)
    pd.concat(cells).to_csv(folder/"profile_cells.csv.gz",index=False)


def recovery_report(data,cases,central,folder,*,grid_keys=RECOVERY_GRID,baseline=None):
    stress,native = recovery_truths(data,central)
    names = ["radii","radius_cells","scores","numerics","bands","pointwise_all"]
    tables = {key:[] for key in names}
    for label,(fit,_) in cases.items():
        blocks = [*interval_review(label,fit,folder,stress,native,baseline),
                  *score_candidates(label,central,folder,stress,native,fit.u.max(),grid_keys),
                  *finite_review(label,fit,central,folder,grid_keys)]
        for name,block in zip(names,blocks,strict=True):
            tables[name].extend(block)
    for name,entries in tables.items():
        suffix = ".csv.gz" if name in ("radius_cells","numerics") else ".csv"
        pd.DataFrame(entries).to_csv(folder/(name+suffix),index=False)


def bounded_profile(fit, y, p, u, quantity, e, m, seed):
    """Retry difficult profiles in the physical domain, with exact elimination."""
    res = form_residuals(fit.data,fit.h)
    end = fit.u.max()
    free = [quantity=="GM",quantity in ("GE","ratio"),True,True]

    def unpack(x):
        v = p.copy()
        v[free] = x
        impose_profile(v[None],u,quantity,e,m)
        return v

    def domain(x):
        a,b,c,d = unpack(x)
        return np.array([a,b,1+end*(a+end*c)-1.e-8,1+end*d-1.e-8])

    def cost(x):
        r = res(unpack(x),y)
        return r@r
    ref = res(p,y)
    trial = minimize(cost,seed[free],method="SLSQP",constraints={"type":"ineq","fun":domain},
                     options={"ftol":1.e-9,"maxiter":300})
    diff = trial.fun-ref@ref
    if trial.success and np.min(domain(trial.x))>=-1.e-9 and diff>=-1.e-6:
        return max(diff,0.),unpack(trial.x)
    return np.nan,p


def repair_profiles(fit, y, p, u, e, m, tests):
    """A joint fit is feasible for any single constraint. Check this nesting."""
    retry = ~np.isfinite(tests).all(axis=0) | (tests[:3]>tests[3]+1.e-5).any(axis=0)
    for i in np.flatnonzero(retry):
        both,seed = bounded_profile(fit,y[i],p[i],u,"joint",e,m,p[i])
        tests[3,i] = np.fmin(tests[3,i],both)
        for k,obs in enumerate(OBSERVABLES):
            for start in (p[i],seed):
                value,_ = bounded_profile(fit,y[i],p[i],u,obs,e,m,start)
                tests[k,i] = np.fmin(tests[k,i],value)


def impose_profile(p,u,quantity,e,m):
    """Eliminate the constrained slope(s) exactly. Return d(full)/d(free)."""
    free = [quantity=="GM",quantity in ("GE","ratio"),True,True]
    basis = np.broadcast_to(np.eye(4)[:,free],(len(p),4,sum(free))).copy()
    if quantity in ("GM","joint"):
        p[:,1] = (MU_P/m-1)*(1/u+p[:,3])
        basis[:,1,-1] = MU_P/m-1
    if quantity!="GM":
        p[:,0] = (1/e-1)/u-u*p[:,2]
        basis[:,0,-2] = -u
    if quantity=="ratio":
        r = MU_P*e/m
        a = 1+u*p[:,3]
        p[:,0] = (1/r-1)/u + p[:,1]/(r*a)-u*p[:,2]
        basis[:,0,0] = 1/(r*a)
        basis[:,0,-1] = -u*p[:,1]/(r*a*a)
    return basis


def profile_truth(job):
    """Only the costs at the true values are needed to check profile inclusion."""
    fit,noise,scale,keys,central,params,grid = job
    predict = ep_predictor(fit.data)
    tests = np.full((len(keys),len(grid),4,len(noise)),np.nan)
    for j,key in enumerate(keys):
        y = predict(*recovery_forms(fit.data.t_abs.to_numpy(),key,central))*scale+noise
        stats = fit.compress(y)
        p,cost = params[j,:,:4],params[j,:,5]
        for k,(u,e,m) in enumerate(zip(grid,*recovery_forms(grid,key,central))):
            constraints = [dict(ge=e),dict(gm=m),dict(ratio=MU_P*e/m),dict(ge=e,gm=m)]
            for l,quantity in enumerate((*OBSERVABLES,"joint")):
                q,c,_ = fit.solve(FF_MODEL,stats,p,(u,quantity,e,m))
                delta = c-cost
                for i in np.flatnonzero((~np.isfinite(delta) | (delta < -1e-6)) & np.isfinite(cost)):
                    try:
                        profile,_ = make_profile(fit.data,y[i],p[i],tolerance=fit.h)
                        delta[i] = profile(u,**constraints[l])
                    except FitFailure:
                        delta[i] = np.nan
                tests[j,k,l] = np.maximum(0,delta)
            repair_profiles(fit,y,p,u,e,m,tests[j,k])
    return tests


def read_results(folder,label,run):
    with np.load(folder/f"{label}_{run}.npz") as f:
        return dict(zip(f["models"],f["results"].swapaxes(0,1),strict=True))


def profile_production(data,cases,central,folder):
    with ProcessPoolExecutor(max_workers=8) as pool:
        for label,(fit,keep) in cases.items():
            grid = PROFILE_GRID.copy()
            grid[-1] = fit.u.max()
            for run in ("test","stress"):
                keys = RECOVERY_GRID if run=="test" else recovery_truths(data,central)[0]
                noise,scale = [a[:200,keep] for a in recovery_noise(data,run)]
                p = read_results(folder,label,run)[FF_MODEL][:,:200]
                jobs = [(fit,noise,scale,keys[j:j+6],central,p[j:j+6],grid) for j in range(0,len(keys),6)]
                tests = np.concatenate(list(pool.map(profile_truth,jobs)))
                bad = tests[:,:,3:]+1.e-5 < tests[:,:,:3]
                tests[:,:,:3][bad] = np.nan
                np.savez(folder/f"{label}_profile_{run}.npz",delta=tests,grid=grid)
                print(label,run,"profile failures",np.isnan(tests).sum(),flush=True)


def overlap_job(job):
    """Use each eligible row once. Refit the joint curve and each hall separately."""
    label,method,part,h,noise,scales = job
    b = part.dataset.isin(CLAS_DATA).to_numpy()
    rows, costs, edges = [], [], []
    grid = np.array([.25,.30,.35,.40])
    common = np.full((len(noise)+1,4),np.nan)
    for group,use in (("common",np.ones(len(part),bool)),("A",~b),("B",b)):
        d = part[use]
        errors = error_model(d,h)
        best = review_fit(d,FF_MODEL,errors)
        if group=="common":
            signal = ep_predictor(d)(*SHAPE_MODELS[FF_MODEL][0](d.t.to_numpy(),*best.x))
            y = signal*scales+noise
            common[0] = best.x
        # Normalization pulls belong to one hall only, so the common cost splits exactly.
        residual = form_residuals(d,h,errors=errors)
        part_res = residual(common[0],d.cross_section.to_numpy())
        cov = np.linalg.inv(best.jac.T@best.jac)
        value,se,rho = curve_errors(FF_MODEL,grid,best.x,cov)
        for u,v,s,r in zip(grid,value.T,se.T,rho):
            rows.append(dict(hall=group,N=len(d),tmin=d.t_abs.min(),tmax=d.t_abs.max(),
                             t_abs=u,GE=v[0],GM=v[1],R=v[2],local_GE=s[0],local_GM=s[1],local_R=s[2],
                             rho=r,common_chi2=part_res@part_res,chi2=2*best.cost,edge=min(best.x[:2])<1e-8))
        # A narrow range often gives a vanishing slope. Use the bounded two-start
        # solver for every replica. Retain failed IDs when forming the difference.
        solve = hall_solver(d,errors=errors)
        c = np.full(len(y)+1,np.nan)
        c[0] = 2*best.cost
        limit = np.zeros(len(c),bool)
        limit[0] = min(best.x[:2])<1.e-8
        for j,target in enumerate(y[:,use],1):
            try:
                fit,_ = solve(target,group)
            except FitFailure:
                fit = None
            # A separate fit cannot cost more than using the common parameters.
            seed = common[j] if group!="common" else best.x
            if not np.isfinite(seed).all():
                continue
            ref = residual(seed,target)
            if fit is None or (group!="common" and 2*fit.cost>ref@ref+1.e-6):
                end = d.t_abs.max()
                fit = least_squares(residual,seed,args=(target,),jac="3-point",max_nfev=3000,
                                    bounds=([0,0,-np.inf,-.999999999/end],np.inf),ftol=1.e-13)
                if not fit.success or not positive_polynomial(end,fit.x[0],fit.x[2]):
                    continue
            c[j] = 2*fit.cost
            limit[j] = min(fit.x[:2])<1e-8 or 1+d.t_abs.max()*fit.x[3]<1e-8
            if group=="common":
                common[j] = fit.x
        costs.append(c)
        edges.append(limit)
    t = costs[0]-costs[1]-costs[2]
    if t[0]<-1e-5:
        raise FitFailure("Separate fits missed shared minimum in overlap test")
    good = t[1:]>=-1.e-5
    draws = t[1:][good]
    trials = pd.DataFrame(dict(case=label,method=method,draw=np.arange(-1,len(y)),common=costs[0],
                               hall_A=costs[1],hall_B=costs[2],T=t,boundary=np.any(edges,axis=0)))
    return trials,pd.DataFrame(rows).assign(case=label,method=method,T=t[0],valid=len(draws),
            q95=np.quantile(draws,.95),ge=(draws>=t[0]).sum(),
            boundary=np.any(edges,axis=0)[1:][good].sum())


def overlap_fits(data,cases,folder):
    # Freeze proximity using the same Kelly fractions as Step 85. Search the
    # entire common support without window boundaries or duplicated links.
    n,s = recovery_noise(data,"test")
    jobs,ids,links = [],[],[]
    for label,(fit,keep) in cases.items():
        d = fit.data
        hall_b = d.dataset.isin(CLAS_DATA).to_numpy()
        f = (d.bh_wE*d.GE_kelly**2/d.bh_kelly).to_numpy()
        distance = lambda x: np.abs(x[~hall_b,None]-x[hall_b])
        close_t = distance(d.t_abs.to_numpy())<=.01+1e-10
        near = close_t & (distance(f)<=.02+1e-10)
        # Record separations for auditing the match. Links are never fit as extra rows.
        gaps = {k:distance(d[k].to_numpy())[close_t] for k in ("ebeam",*SETTING,"phi_trento_deg")}
        phi = gaps["phi_trento_deg"]
        gaps["phi_trento_deg"] = np.minimum(phi,360-phi)
        a,b = np.where(close_t)
        links.append(pd.DataFrame(dict(case=label,row_A=d.row[~hall_b].to_numpy()[a],row_B=d.row[hall_b].to_numpy()[b],
                                       fE=distance(f)[close_t],matched=near[close_t],**gaps)))
        t_only = ~hall_b
        t_only[hall_b] = close_t.any(axis=0)
        matched = np.empty(len(d),bool)
        matched[hall_b], matched[~hall_b] = near.any(axis=0),near.any(axis=1)
        for mode,use in (("t only",t_only),("all A",matched | ~hall_b),("matched A",matched)):
            g = d[use]
            ids.append(g[["row","dataset","ebeam",*SETTING,"phi_trento_deg"]].assign(case=label,method=mode))
            jobs.append((label,mode,g,fit.h,n[:,keep][:,use],s[:,keep][:,use]))
    pd.concat(ids).to_csv(folder/"nearby_rows.csv",index=False)
    pd.concat(links).to_csv(folder/"nearby_gaps.csv.gz",index=False)
    with ProcessPoolExecutor(max_workers=4) as pool:
        draws,table = zip(*pool.map(overlap_job,jobs))
    pd.concat(draws).to_csv(folder/"nearby_trials.csv",index=False)
    pd.concat(table).to_csv(folder/"nearby.csv",index=False)


def radius_change(u,shift):
    z = z_map(u)
    return 4*T_CUT*shift*z*(1-z)**4*(1-2*z)*(1-4*z)


def spacelike_check(label,fit,p):
    """Change GE in both BH and interference, keeping scales fixed to their reference fit."""
    d = fit.data
    predict = ep_predictor(d)
    y = d.cross_section.to_numpy()
    ge,gm = SHAPE_MODELS[FF_MODEL][0](d.t.to_numpy(),*p)
    ref = predict(ge,gm)
    errors = error_model(d,fit.h)
    r,pulls,penalty = profile_scales(y,ref,*errors)
    scale = 1+d.norm_fraction.to_numpy()*d.dataset.map(pulls).to_numpy()
    radius = 6*HBARC**2
    shift = p[0]-.84087**2/radius
    u = np.linspace(fit.u.min(),fit.u.max(),100001)
    delta = radius_change(u,shift)
    gap = np.sqrt(1+2*delta)-np.sqrt(1-2*delta)
    for sign in (-1,0,1):
        factor = np.sqrt(1+2*sign*radius_change(d.t_abs.to_numpy(),shift))
        pred = predict(ge*factor,gm)
        cost = np.sum(((y-scale*pred)/errors[0])**2)+penalty
        yield dict(case=label,theta=sign,rE=np.sqrt(radius*(p[0]-sign*shift)),
                   max_pct=100*np.max(abs(np.sqrt(1+2*sign*delta)-1)),
                   pair_pct=100*np.max(abs(gap)),at_003_pct=100*(np.sqrt(1+2*sign*radius_change(.03,shift))-1),
                   fixed_chi2=cost,delta=cost-r@r-penalty)


def observed_checks(cases,central,folder):
    curves,contours,rows,changes = [],[],[],[]
    for label,(fit,_) in cases.items():
        d,h = fit.data,fit.h
        y = d.cross_section.to_numpy()
        for share in (0.,.5,1.):
            errors = error_model(d,h)
            solutions = {k:review_fit(d,k,errors,share=share) for k in DEDICATED}
            joint = solutions[FF_MODEL]
            a,b = [slope_radii(*solutions[k].x[:2])[0] for k in E_PAIR]
            ge,gm = SHAPE_MODELS[FF_MODEL][0](-.50,*joint.x)
            rows.append(dict(case=label,shared=share,IP3=a,CF2=b,rE=(a+b)/2,rM=slope_radii(*joint.x[:2])[1],
                             R=MU_P*ge/gm,chi2=2*joint.cost))
            if not share:
                np.testing.assert_allclose(central[label],joint.x)
                anchor = PROFILE_GRID.copy()
                anchor[-1] = fit.u.max()
                grid = np.unique(np.r_[FF_GRID[FF_GRID<=fit.u.max()],anchor,.494,.695])
                x,z = trace_profiles(d,joint.x,np.linalg.inv(joint.jac.T@joint.jac),grid=grid,joint_grid=anchor,h=h)
                curves.append(x.assign(case=label))
                contours.append(z.assign(case=label))
        changes.extend(spacelike_check(label,fit,central[label]))
    pd.concat(curves).to_csv(folder/"measured_profiles.csv",index=False)
    pd.concat(contours).to_csv(folder/"contours.csv",index=False)
    pd.DataFrame(rows).to_csv(folder/"covariance.csv",index=False)
    pd.DataFrame(changes).to_csv(folder/"counterexample.csv",index=False)


def calibration_checks(cases,central,folder):
    """Confirm the data solutions against Stage 4 and record the available extrapolation."""
    prior = pd.read_csv(OUTPUT.parent/"paired85/decision.csv")
    fits = pd.read_csv(folder/"covariance.csv").query("shared == 0").set_index("case")
    change = pd.read_csv(folder/"counterexample.csv").query("theta == 0").set_index("case")
    rows = []
    for label,(fit,_) in cases.items():
        mask,theory = label.split("_")
        v = prior[(prior["sample"]==mask)&(prior.fit==theory)&(prior.h==fit.h)]
        assert len(v)==1 and v.N.iloc[0]==len(fit.data)
        np.testing.assert_allclose(fits.loc[label,["rE","rM","R","chi2"]],v[["rE","rM","R0.5","chi2"]].iloc[0],
                                   rtol=0,atol=1.e-5)
        np.testing.assert_allclose(change.loc[label,"delta"],0,atol=1.e-8)
        u = np.array([.03,fit.u.max()])
        ge,gm = recovery_forms(u,label,central)
        for k,(channel,g,r) in enumerate(zip("EM",(ge,gm/MU_P),slope_radii(*central[label][:2]))):
            shapes = np.array(list(envelope(u,r,channel).values()))
            world = np.array(list(normalized_forms(u).values()))[:,k]
            rows.append(dict(case=label,channel=channel,curve_radius=r,tmax=u[-1],
                             fitted=g[-1],min_same_radius=shapes[:,-1].min(),max_same_radius=shapes[:,-1].max(),
                             at_003=g[0],elastic_low=world[:,0].min(),elastic_high=world[:,0].max()))
    pd.DataFrame(rows).to_csv(folder/"curve_check.csv",index=False)


def calibration_figures(folder):
    """Show pointwise intervals, the external checks and fixed-truth coverage separately."""
    bands = pd.read_csv(folder/"bands.csv")
    elastic = pd.read_csv(INPUT/"elastic_checks.csv")
    cells = pd.read_csv(folder/"radius_cells.csv.gz")
    cfg = {"font.family":"STIXGeneral","mathtext.fontset":"stix","font.size":13,
           "xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True}
    styles = [("without","Without Saylor",BLUE,"-"),("restricted","With restricted Saylor",ORANGE,"--")]

    def finish(fig,axes,name,caption):
        for a in axes.flat:
            a.grid(color="#dce3e9",lw=.55)
            a.set_axisbelow(True)
        handles = {}
        for a in axes.flat:
            lines,names = a.get_legend_handles_labels()
            handles.update(zip(names,lines))
        fig.legend(handles.values(),handles.keys(),loc="upper center",ncol=len(handles),frameon=False)
        fig.text(.5,.012,caption,ha="center",fontsize=11)
        fig.tight_layout(rect=(.005,.045,.995,.94))
        fig.savefig(folder/f"{name}.png",dpi=220)
        plt.close(fig)

    with plt.rc_context(cfg):
        fig,axes = plt.subplots(2,3,figsize=(13,7.6),sharex=True,sharey="col")
        for row,theory in enumerate(("BH","KM15")):
            for col,(obs,ylabel) in enumerate(zip(OBSERVABLES,(r"$G_E/G_D$",r"$G_M/(\mu_p G_D)$",r"$\mu_p G_E/G_M$"))):
                ax = axes[row,col]
                for mask,label,color,ls in styles:
                    v = bands[(bands.case==mask+"_"+theory)&(bands.level==.68)&
                              (bands.model==FF_MODEL)&(bands.observable==obs)]
                    t = v.t_abs.to_numpy()
                    dip = (1+t/.71)**-2
                    norm = (dip,MU_P*dip,1.)[col]
                    ax.fill_between(t,v.low/norm,v.high/norm,color=color,alpha=.16,lw=0)
                    ax.plot(t,v.value/norm,color=color,ls=ls,label=label,lw=2)
                ge,gm = kelly_proton(-t)
                ax.plot(t,(ge,gm,MU_P*ge/gm)[col]/norm,":",color="black",lw=1.7,label="Kelly")
                for source,marker in (("AMT","o"),("Qattan","s")) if col<2 else (("Zhan","^"),("Ron","D")):
                    v = elastic[elastic.source==source]
                    val,err = ((v.GE_GD,v.dGE),(v.GM_muGD,v.dGM),(v.R,np.hypot(v.stat,v.sys)))[col]
                    ax.errorbar(v.Q2,val,yerr=err,fmt=marker,color=".23",mfc="white" if marker in ("s","D") else ".23",
                                ms=4,lw=.9,capsize=1.6,label=source)
                ax.set(ylabel=ylabel,xlim=(0,1),title="BH only" if not row else "BH + DVCS + interference (KM15)")
                ax.tick_params(labelleft=True)
                if row:
                    ax.set_xlabel(r"$-t$ (GeV$^2$)")
        finish(fig,axes,"forms","IP2/CF2 fits. Shading gives conditional pointwise 68% intervals. Elastic data are shown for comparison only.")

        fig,axes = plt.subplots(2,2,figsize=(10.5,7),sharex=True,sharey=True)
        for row,theory in enumerate(("BH","KM15")):
            for col,ch in enumerate("EM"):
                ax = axes[row,col]
                for mask,label,color,ls in styles:
                    use = (cells.case==mask+"_"+theory)&(cells.level==.68)&(cells.method=="fresh")&(cells.channel==ch)
                    freq = np.sort(cells.loc[use,"coverage"])*100
                    ax.plot(np.linspace(0,100,len(freq)),freq,color=color,label=label,ls=ls,lw=2)
                ax.axhline(68,lw=1,color="black",ls=":",label="Nominal 68%")
                ax.set(xlim=(0,100),ylim=(0,100),ylabel="Truth inside interval (%)",
                       title=("BH only" if not row else "Full KM15")+r"   $r_"+ch+"$")
                ax.tick_params(labelleft=True)
                if row:
                    ax.set_xlabel("Percentile of generating configurations")
        finish(fig,axes,"coverage","Coverage for 576 inputs, each tested with 200 fresh draws. Each curve is ordered from lowest to highest coverage.")


def recovery_manifest(folder,archives=()):
    paths = [Path(__file__), INPUT/"elastic_checks.csv", OUTPUT/"saylor2018/data.csv"]
    paths += [OUTPUT.parent/name for name in ("review82/journal_rows.csv","combined/gk16_cffs.csv",
                                              "reaction84/membership.csv","paired85/decision.csv")]
    write_hashes(folder,[*paths,*archives])


def calibrate_review():
    """Stage 5. Refit every truth for each prescription and Saylor choice."""
    folder = OUTPUT.parent/"calibration86"
    folder.mkdir(exist_ok=True)
    recovery_manifest(folder)
    inputs = calibration_inputs()
    data = inputs[0]
    cases,central = review_cases(inputs)
    overlap_fits(data,cases,folder)
    observed_checks(cases,central,folder)
    recovery_production(data,cases,central,folder)
    profile_production(data,cases,central,folder)
    recovery_report(data,cases,central,folder)
    profile_report(folder,cases,recovery_truths(data,central)[0])
    calibration_checks(cases,central,folder)
    calibration_figures(folder)


# Step 87. Keep each experiment and its normalization together. The first
# experiment breaks the symmetry between (one, two) and (two, one).
def experiment_splits(names):
    first,*rest = sorted(names)
    for size in range(len(rest)):
        for block in combinations(rest,size):
            left = frozenset((first,*block))
            yield left,names-left


def subset_solutions(job):
    """Refit one subset once for all its uses in a comparison."""
    names,d,h,y,parent = job
    f = RecoveryFit(d,h)
    stats = f.compress(y)
    p,cost,_ = f.solve(FF_MODEL,stats)
    seeds = [np.tile(seed,(len(y),1)) for seed in ([4.,2.8,-2.,-.93],[2.,4.,1.,-.4])]
    if parent is not None:
        seeds.append(parent)
    for seed in seeds:
        other,second,_ = f.solve(FF_MODEL,stats,seed)
        use = np.isfinite(second) & (~np.isfinite(cost) | (second<cost))
        p[use],cost[use] = other[use],second[use]

    # Narrow samples sometimes put a slope on the boundary. Use the value at
    # the last transfer to impose positivity everywhere and avoid large CF
    # coefficients for a nearly flat magnetic curve.
    end = f.u.max()
    residual = form_residuals(d,h)
    def unpack(v):
        a,D,k,m = v
        return np.array([a,(1-m)/(k*end),(D-1-a*end)/end**2,(m/k-1)/end])

    def evaluate(v,target):
        return residual(unpack(v),target)

    retry = ~np.isfinite(cost)
    retry[0] = True
    if parent is not None:
        common = np.array([r@r for r in map(residual,parent,y)])
        retry |= cost>common+1.e-6
    for i in np.flatnonzero(retry):
        starts = ([3.,1+3*end+2*end**2,1/(1+3*end),1/(1+3*end)],
                  [4.,1+4*end-2*end**2,.6,.12])
        if parent is not None:
            a,b,c,g = parent[i]
            k = 1/(1+(b+g)*end)
            starts = (*starts,[a,1+end*(a+end*c),k,k*(1+g*end)])
        for start in starts:
            start = np.maximum(start,[0.,1.e-8,1.e-8,1.e-8])
            r = least_squares(evaluate,start,args=(y[i],),ftol=1.e-11,max_nfev=1200,
                              bounds=([0,1.e-8,1.e-8,1.e-8],[np.inf,np.inf,1.e8,1.]))
            if r.success and (not np.isfinite(cost[i]) or 2*r.cost<cost[i]):
                p[i],cost[i] = unpack(r.x),2*r.cost
    if not np.isfinite(cost).all():
        raise FitFailure(f"Check partition {names}, draws {np.where(~np.isfinite(cost))[0]-1}")
    edge = (p[:,:2].min(axis=1)<1.e-7) | (1+end*p[:,3]<1.e-6) | (end*(p[:,1]+p[:,3])>1.e6)
    return names,cost,edge,p


def split_name(names):
    return "+".join(sorted(names))


def partition_trial(fit,noise,scale,splits,pool):
    """The null uses one fitted shape for the complete parent of these splits."""
    d,h = fit.data,fit.h
    all_names = frozenset(d.dataset)
    best = review_fit(d,FF_MODEL,error_model(d,h))
    signal = ep_predictor(d)(*SHAPE_MODELS[FF_MODEL][0](d.t.to_numpy(),*best.x))
    y = np.vstack([d.cross_section,signal*scale+noise])
    _,base,base_edge,parent = subset_solutions((all_names,d,h,y,None))
    groups = set().union(*splits)
    jobs = []
    for names in sorted(groups,key=split_name):
        take = d.dataset.isin(names).to_numpy()
        jobs.append((names,d[take],h,y[:,take],parent))
    result = {k:(cost,edge) for k,cost,edge,_ in pool.map(subset_solutions,jobs)}
    np.testing.assert_allclose(base[0],2*best.cost,atol=1.e-5,rtol=0)
    trials,rows = [],[]
    for a,b in splits:
        left,ea = result[a]
        right,eb = result[b]
        T = base-left-right
        if np.min(T)<-1.e-5:
            raise FitFailure(f"Separate fits missed common minimum for {a},{b}, {np.min(T)}")
        edge = ea|eb|base_edge
        desc = dict(group1=split_name(a),group2=split_name(b))
        trials.append(pd.DataFrame(dict(**desc,draw=np.arange(len(T))-1,T=T,edge=edge)))
        rows.append(dict(**desc,n1=d.dataset.isin(a).sum(),n2=d.dataset.isin(b).sum(),
                         balanced=abs(len(a)-len(b))<=1,common=base[0],left=left[0],right=right[0],
                         T=T[0],edge=edge[0],boundary=edge[1:].sum(),q95=np.quantile(T[1:],.95),
                         exceed=(T[1:]>=T[0]).sum(),valid=len(noise)))
    return pd.DataFrame(rows),pd.concat(trials,ignore_index=True)


def compare_partitions(data,cases,folder):
    """A full search and a separate contrast on a smaller, explicitly named sample."""
    noise,scale = recovery_noise(data,"test")
    tables,draws,energies = [],[],[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for label,(fit,keep) in cases.items():
            energies.append(energy_check(fit,noise[:,keep],scale[:,keep]).assign(case=label))
            all_names = frozenset(fit.data.dataset)
            halls = split_name(all_names.difference(CLAS_DATA))
            era = split_name(all_names.difference(("georges2022","lee2026")))
            for subset in ("full","omit Jo"):
                mask = fit.data.dataset.ne("jo2015").to_numpy() if subset!="full" else np.ones(len(fit.data),bool)
                sample = fit if subset=="full" else RecoveryFit(fit.data[mask],fit.h)
                names = frozenset(sample.data.dataset)
                if subset=="full":
                    splits = list(experiment_splits(names))
                    assert len(splits)==2**(len(names)-1)-1
                else:
                    # Use both Defurne releases. The same reduced parent also
                    # supplies the hall and era comparisons without Jo.
                    b = names.intersection(("georges2022","saylor2018"))
                    splits = [(names-b,b),(names.difference(CLAS_DATA),names.intersection(CLAS_DATA)),
                              (names.difference(("georges2022","lee2026")),names.intersection(("georges2022","lee2026")))]
                a,t = partition_trial(sample,noise[:,keep][:,mask],scale[:,keep][:,mask],splits,pool)
                if subset=="full":
                    a["division"] = np.select([a.group1==halls,a.group1==era],["halls","eras"],default="other")
                    a["rank"] = a["T"].rank(ascending=False,method="min").astype(int)
                    maximum = t[t.draw>=0].groupby("draw")["T"].max().to_numpy()
                    a["max95"] = np.quantile(maximum,.95)
                    a["max_ge"] = (maximum[:,None]>=a["T"].to_numpy()).sum(axis=0)
                else:
                    a["division"] = ["crossed","halls","eras"]
                tables.append(a.assign(case=label,parent=subset))
                draws.append(t.assign(case=label,parent=subset))
                print(label,subset,"partitions",len(a),"observed range",a["T"].min(),a["T"].max(),flush=True)
    table = pd.concat(tables,ignore_index=True)
    pd.concat(energies).to_csv(folder/"energy.csv",index=False)
    table.to_csv(folder/"partitions.csv",index=False)
    pd.concat(draws).to_csv(folder/"split_trials.csv.gz",index=False)


def energy_check(fit,noise,scale):
    """The beam-energy cut divides Georges. Profile its scale once over both arms."""
    d,h = fit.data,fit.h
    high = (d.ebeam>6.).to_numpy()
    sigma,groups = error_model(d,h)
    predict = ep_predictor(d)
    t = d.t.to_numpy()
    shape = SHAPE_MODELS[FF_MODEL][0]
    def residual(p,y):
        params = p.reshape(2,4)[high.astype(int)].T
        return scale_residuals(y,predict(*shape(t,*params)),sigma,groups)

    solve = hall_solver(d,errors=(sigma,groups))
    y = d.cross_section.to_numpy()
    best,_ = solve(y,"energy")
    signal = predict(*shape(t,*best.x))
    both = np.vstack([y,signal*scale+noise])
    ends = [d.t_abs[high==k].max() for k in (0,1)]
    lower = [bound for end in ends for bound in shape_limits(FF_MODEL,end)]
    rows = []
    for i,target in enumerate(both):
        common,_ = solve(target,"energy")
        starts = [np.tile(common.x,2),[4.,2.8,-2.,-.93]*2]
        results = [least_squares(residual,start,args=(target,),bounds=(lower,np.inf),ftol=1.e-11)
                   for start in starts]
        best = min(results,key=lambda r:r.cost)
        T = 2*(common.cost-best.cost)
        if not best.success or T < -1.e-5 or any(not positive_polynomial(end,a,c) or 1+end*g<=0
                for (a,b,c,g),end in zip(best.x.reshape(2,4),ends)):
            raise FitFailure(f"Check beam-energy draw {i-1}")
        rows.append(dict(draw=i-1,low=(~high).sum(),high=high.sum(),common=2*common.cost,
                         separate=2*best.cost,T=T))
    return pd.DataFrame(rows)


# One stress envelope chosen after the four data fits. These curves do not
# enter the Stage 5 calibration. The coefficient is in GeV^-4 for u=-t in GeV².
EXTRA_CURVATURE = .25
WIDE_SHAPES = [(*key,EXTRA_CURVATURE) for key in RECOVERY_GRID]


def check_wide_shapes(cases,central,folder):
    """Check inclusion on the fit interval and monotonicity back to the origin."""
    u = np.linspace(0,.909,10001)
    rows = []
    for label,(fit,_) in cases.items():
        x = np.linspace(fit.u.min(),fit.u.max(),10001)
        e,m = recovery_forms(x,label,central)
        for ch,r,g in zip("EM",slope_radii(*central[label][:2]),(e,m/MU_P)):
            for extra in (0.,EXTRA_CURVATURE):
                low,mid,high = envelope(x,r,ch,extra).values()
                excess = np.maximum(0,np.maximum(g/high-1,1-g/low))
                rows.append(dict(case=label,channel=ch,radius=r,extra=extra,max_pct=100*excess.max(),
                                 tmax=x[-1],low=low[-1],curve=g[-1],high=high[-1]))
                if extra and excess.max()>1.e-10:
                    raise ValueError(f"Curve outside stress envelope for {label}, {ch}")
    for ch,r in product("EM",REVIEW_RADII):
        forms = np.array(list(envelope(u,r,ch,EXTRA_CURVATURE).values()))
        if not ((forms[:,0]==1).all() and (forms>0).all() and (np.diff(forms)<0).all()
                and (np.diff(forms,axis=0)>=0).all()):
            raise ValueError(f"Invalid stress shape for {ch}, {r}")
    pd.DataFrame(rows).to_csv(folder/"shape_bounds.csv",index=False)


def hall_shapes(data,cases,central,folder):
    """A common generating curve outside IP2/CF2 can still favor separate fits."""
    noise,scale = recovery_noise(data,"test")
    rows = []
    for label,(fit,keep) in cases.items():
        d,h = fit.data,fit.h
        names = frozenset(d.dataset)
        predict = ep_predictor(d)
        t = d.t_abs.to_numpy()

        def costs(y):
            _,base,edge,p = subset_solutions((names,d,h,y,None))
            separate = np.zeros_like(base)
            for group in (names.intersection(CLAS_DATA),names.difference(CLAS_DATA)):
                take = d.dataset.isin(group).to_numpy()
                _,cost,limit,_ = subset_solutions((group,d[take],h,y[:,take],p))
                separate += cost
                edge |= limit
            if np.min(base-separate)<-1.e-5:
                raise FitFailure(f"Check hall comparison for {label}")
            return pd.DataFrame(dict(case=label,common=base,separate=separate,T=base-separate,edge=edge))

        for extra,keys in ((0.,RECOVERY_GRID),(EXTRA_CURVATURE,WIDE_SHAPES)):
            y = np.stack([predict(*recovery_forms(t,key,central)) for key in keys])
            grid = costs(y)
            # Pick the largest noiseless gain before adding any fluctuations.
            cell = grid["T"].idxmax()
            test = costs(y[cell]*scale[:,keep]+noise[:,keep])
            rows.extend([grid.assign(extra=extra,cell=grid.index,draw=-1),
                         test.assign(extra=extra,cell=cell,draw=test.index)])
    pd.concat(rows).to_csv(folder/"hall_shapes.csv",index=False)


def shape_figure(cases,central,folder):
    """Match each comparison to the slope of the fitted curve in that panel."""
    fig,axes = plt.subplots(2,4,figsize=(13,6),sharex=True,sharey=True)
    for col,(label,(fit,_)) in enumerate(cases.items()):
        u = np.linspace(fit.u.min(),fit.u.max(),200)
        e,m = recovery_forms(u,label,central)
        mask,theory = label.split("_")
        axes[0,col].set_title(theory+(" without Saylor" if mask=="without" else " with restricted Saylor"),fontsize=12)
        for ax,ch,r,y in zip(axes[:,col],"EM",slope_radii(*central[label][:2]),(e,m/MU_P)):
            for extra,color,name in ((EXTRA_CURVATURE,"#d9e7ef","Wider shapes"),(0.,"#80b7cd","Original shapes")):
                lo,mid,hi = envelope(u,r,ch,extra).values()
                ax.fill_between(u,lo/mid,hi/mid,color=color,label=name)
            ax.plot(u,y/mid,color="#993a1b",lw=2,label="IP2/CF2 fit")
            ax.axhline(1,color=".35",lw=.7,ls="--")
            ax.set(xlim=(0,1),ylim=(.70,1.30),xticks=[0,.25,.50,.75,1])
            ax.tick_params(labelleft=True)
            ax.set_ylabel(r"$G_{"+ch+r"}/G_{"+ch+r",\mathrm{mid}}$")
        axes[1,col].set_xlabel(r"$-t$ (GeV$^2$)")
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="upper center",ncol=3,frameon=False)
    fig.tight_layout(rect=(0,0,1,.93))
    fig.savefig(folder/"shapes.png",dpi=210)
    plt.close(fig)


def partition_figure(folder):
    """Rank full partitions independently in each panel. The line includes the search."""
    full = pd.read_csv(folder/"partitions.csv").query("parent == 'full'")
    fig,axes = plt.subplots(2,2,figsize=(11,7),sharex="col",sharey=True)
    for row,theory in enumerate(("BH","KM15")):
        for col,mask in enumerate(("without","restricted")):
            ax = axes[row,col]
            g = full[full.case==mask+"_"+theory].sort_values("rank")
            legacy = "jo2015" if col==0 else "jo2015+saylor2018"
            ax.plot(g["rank"],g["T"],color=".7",lw=1,zorder=1)
            for select,color,symbol,title in (
                ((g.division=="other")&(g.group2!=legacy),".55","o","Other"),
                (g.division=="eras",TEAL,"D","6 vs 12 GeV era"),
                (g.group2==legacy,ORANGE,"^","6 GeV CLAS vs rest"),
                (g.division=="halls",BLUE,"s","Hall A vs Hall B")):
                ax.scatter(g["rank"][select],g["T"][select],color=color,marker=symbol,
                           label=title,s=52 if color!=".55" else 18,zorder=3)
            ax.axhline(g.max95.iloc[0],color=".25",lw=1,ls="--",label="95th percentile of maxima")
            ax.set(title=("BH" if not row else "Full KM15")+(" without Saylor" if not col else " with restricted Saylor"),
                   ylabel=r"$T = \chi^2_{\mathrm{common}}-\chi^2_{\mathrm{separate}}$",
                   xlim=(0,len(g)+1),ylim=(0,95),xticks=[1,5,10,15] if not col else [1,5,10,15,20,25,31])
            ax.tick_params(labelleft=True)
            ax.grid(color="#dce3e9",lw=.55)
            ax.set_axisbelow(True)
            if row:
                ax.set_xlabel("Rank of experiment split")
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="upper center",ncol=3,frameon=False)
    fig.tight_layout(rect=(0,0,1,.90))
    fig.savefig(folder/"partitions.png",dpi=210)
    plt.close(fig)


def split_checks():
    """Stage 5 follow-up. The prior calibration is read only."""
    folder = OUTPUT.parent/"checks87"
    prior = OUTPUT.parent/"calibration86"
    folder.mkdir(exist_ok=True)
    inputs = calibration_inputs()
    cases,central = review_cases(inputs)
    archives = [prior/f"{label}_{run}.npz" for label in cases for run in ("train","test","stress")]
    recovery_manifest(folder,archives)
    compare_partitions(inputs[0],cases,folder)
    check_wide_shapes(cases,central,folder)
    hall_shapes(inputs[0],cases,central,folder)
    cfg = {"font.family":"STIXGeneral","mathtext.fontset":"stix","font.size":13,
           "xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True}
    with plt.rc_context(cfg):
        partition_figure(folder)
        shape_figure(cases,central,folder)
    recovery_production(inputs[0],cases,central,folder,grid=WIDE_SHAPES,runs=("train","test"))
    recovery_report(inputs[0],cases,central,folder,grid_keys=WIDE_SHAPES,baseline=prior)


def main():
    global OUTPUT, FINAL, STABILITY_DIR
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replicas", action="store_true", help="also run 200 paired Kelly replicas")
    parser.add_argument("--paired", action="store_true", help="compare Kelly and three fixed-curvature inputs with revised scales")
    parser.add_argument("--mixed", action="store_true", help="fit nine Sachs pairs to four elastic and nine synthetic inputs at full range")
    parser.add_argument("--orders", action="store_true", help="compare orders 2–4 on 200 paired draws per elastic input")
    parser.add_argument("--order-cuts", action="store_true", help="scan five upper |t| limits with CF2–3, IP2–3 and P2–4")
    parser.add_argument("--z-replicas", action="store_true", help="test five bounded z settings on 200 paired draws per truth")
    parser.add_argument("--selection", action="store_true", help="compare paired full-range fits from --mixed and --orders")
    parser.add_argument("--electric-weights", action="store_true", help="test four electric-radius weighting rules after --selection")
    parser.add_argument("--magnetic-weights", action="store_true", help="test five magnetic-radius weighting rules after --mixed")
    parser.add_argument("--matched-magnetic", action="store_true", help="compare native and 0.85 fm magnetic radii on common support")
    parser.add_argument("--fixed-electric", action="store_true", help="hold Kelly GE fixed at common magnetic radius")
    parser.add_argument("--envelope", action="store_true", help="cross synthetic shapes and independent radii without noise")
    parser.add_argument("--envelope-replicas", action="store_true", help="run 200 paired draws on all 81 envelope inputs")
    parser.add_argument("--envelope-weights", action="store_true", help="validate weights on fresh draws after --envelope-replicas and both radius weighting runs")
    parser.add_argument("--coverage", action="store_true", help="check 68 percent intervals using saved paired replicas")
    parser.add_argument("--radii", action="store_true", help="fit all omissions and calibrate Lee and Saylor omissions after Steps 36–37")
    parser.add_argument("--reuse-omissions", action="store_true", help="use saved Lee and Saylor draws with unchanged inputs")
    parser.add_argument("--consistency", action="store_true", help="compare held-out CLAS cross sections and BH cases")
    parser.add_argument("--case-replicas", action="store_true", help="fit paired A, B and A+B draws after Steps 36–37")
    parser.add_argument("--case-summary", action="store_true", help="rescore saved case draws without refitting")
    parser.add_argument("--jo-influence", action="store_true", help="refit mixed Jo settings and vary the elastic selection input")
    parser.add_argument("--local-coverage", action="store_true", help="check frozen Step 43 intervals near the measured radii")
    parser.add_argument("--form-factors", action="store_true", help="fit finite-|t| IP2/CF2 curves after Step 44")
    parser.add_argument("--elastic-selection", action="store_true", help="vary the elastic inputs to BH and interference")
    parser.add_argument("--wide-coverage", action="store_true", help="test Step 43 intervals over the wider radius grid")
    parser.add_argument("--pointwise", action="store_true", help="validate IP2/CF2 curves from saved fits")
    parser.add_argument("--compare-forms", action="store_true", help="compare the seven paired form-factor fits")
    parser.add_argument("--profile-forms", action="store_true", help="profile IP2/CF2 observables and joint contours")
    parser.add_argument("--profile-coverage", action="store_true", help="validate profiles on 200 paired draws per elastic input")
    parser.add_argument("--wide-profile-coverage", action="store_true", help="test profiles on the 144 wide synthetic inputs")
    parser.add_argument("--contamination", action="store_true", help="noiseless KM15 component tests on fixed BH selections")
    parser.add_argument("--cff-stability", type=Path, help="compare tolerance ZIP against --cff-pilot")
    parser.add_argument("--radius-calibration", action="store_true", help="Step 59 paired prescription A intervals")
    parser.add_argument("--normalization", action="store_true", help="Step 57 scale scan and radius profiles")
    parser.add_argument("--expanded-grid", action="store_true", help="324 input shapes and radii, seven candidate pairs")
    parser.add_argument("--order-controls", action="store_true", help="Kelly controls from P1 through fourth order")
    parser.add_argument("--stability", action="store_true", help="validate adaptive cuts with saved paired fits")
    parser.add_argument("--prepare-release", action="store_true", help="prepare corrected Georges tables")
    parser.add_argument("--covariance", action="store_true", help="refit with correlated systematic errors")
    parser.add_argument("--hall-gain", action="store_true", help="calibrate the improvement from separate hall fits")
    parser.add_argument("--gof", action="store_true", help="calibrate the global and experiment costs")
    parser.add_argument("--final-checks", action="store_true", help="test common support, slopes and charge reversal")
    parser.add_argument("--scan-intervals", action="store_true", help="calibrate both radii with shared scan errors")
    parser.add_argument("--setting-errors", action="store_true", help="test shared systematic errors within phi scans")
    parser.add_argument("--coherent", action="store_true", help="validate KM15 variations at fixed 5%%")
    parser.add_argument("--stability-draws", action="store_true", help="fit paired samples for the cut study")
    parser.add_argument("--threshold-study", action="store_true", help="separate purity cuts, weights and residual contributions")
    parser.add_argument("--freeze-draft", action="store_true", help="Step 66 prescription A result tables and profiles")
    parser.add_argument("--form-directions", action="store_true", help="Step 65 common electric and magnetic directions")
    parser.add_argument("--low-t-pilot", type=Path, help="binning CSV or Alvarado v9 layout text")
    parser.add_argument("--scan-replicas", action="store_true", help="Step 64 paired Saylor scan search")
    parser.add_argument("--setting-influence", action="store_true", help="Step 63 Saylor B and Hall A setting refits")
    parser.add_argument("--hall-replicas", action="store_true", help="Step 62 paired CLAS and Hall A comparisons")
    parser.add_argument("--ratio-influence", action="store_true", help="Step 61 IP2/CF2 data and Kelly subset fits")
    parser.add_argument("--contamination-replicas", action="store_true", help="Step 60 paired Kelly contamination tests")
    parser.add_argument("--normalization-replicas", action="store_true", help="Step 58 paired Kelly scale tests")
    parser.add_argument("--gk16-production", type=Path, help="validate paired GK16 CFF production ZIP")
    parser.add_argument("--cff-pilot", type=Path, help="compare 12 Lee settings from a PARTONS CFF ZIP")
    parser.add_argument("--partons-bh-check", action="store_true", help="check the cached CLAS12 angular scan against elastic models")
    parser.add_argument("--universality", action="store_true", help="match residuals using saved Step 45 fit and data tables")
    parser.add_argument("--lee-disagreement", action="store_true", help="score Lee using saved Step 52 predictions")
    parser.add_argument("--fixed-models", action="store_true", help="vary CFFs with fixed KM15 masks")
    parser.add_argument("--partons-table", type=Path, help="add an aligned PARTONS table to the fixed study")
    parser.add_argument("--average-calibration", action="store_true", help="Step 81 paired electric intervals")
    parser.add_argument("--average-cuts", action="store_true", help="Step 81 thresholds and small radius")
    parser.add_argument("--average-checks", type=Path, help="Step 81 sensitivity tests and v9 projection")
    parser.add_argument("--review-stages", action="store_true", help="Steps 82–83 source checks and EP fits")
    parser.add_argument("--reaction", action="store_true", help="Step 84, review Stage 3")
    parser.add_argument("--paired-review", action="store_true", help="Step 85, paired Stage 4 diagnostics")
    parser.add_argument("--calibrate-review",action="store_true",help="Stage 5, independent recovery tests")
    parser.add_argument("--split-checks", action="store_true", help="Step 87, experiment partitions and wider shapes")
    args = parser.parse_args()
    single = sum(map(bool, vars(args).values())) == 1
    standalone = {"split_checks": split_checks, "calibrate_review": calibrate_review,
                  "paired_review": paired_study, "reaction": reaction_study, "review_stages": review_stages,
                  "average_checks": lambda: average_checks(args.average_checks),
                  "average_cuts": lambda: threshold_study(average=True),
                  "average_calibration": average_calibration, "prepare_release": prepare_release,
                  "covariance": covariance_study, "hall_gain": hall_gain, "gof": goodness_of_fit,
                  "final_checks": final_checks, "scan_intervals": scan_intervals, "setting_errors": setting_errors,
                  "coherent": coherent_study, "stability": stability_report, "stability_draws": stability_draws,
                  "expanded_grid": expanded_grid, "order_controls": order_controls,
                  "threshold_study": threshold_study, "freeze_draft": freeze_draft, "form_directions": form_directions,
                  "low_t_pilot": lambda: low_t_pilot(args.low_t_pilot),
                  "scan_replicas": scan_replicas,
                  "setting_influence": setting_influence,
                  "hall_replicas": hall_replicas, "ratio_influence": ratio_influence,
                  "contamination_replicas": contamination_replicas,
                  "radius_calibration": radius_calibration, "normalization": normalization_study,
                  "normalization_replicas": normalization_replicas,
                  "gk16_production": lambda: gk16_production(args.gk16_production)}
    for key, run in standalone.items():
        if vars(args)[key]:
            if not single:
                parser.error("Run this study separately")
            if key != "gk16_production":
                OUTPUT = OUTPUT/"confirmed"
                FINAL = OUTPUT/"combined"/"final_checks"
                STABILITY_DIR = OUTPUT/"combined"/"stability"
            return run()
    if args.cff_stability and not args.cff_pilot:
        parser.error("--cff-stability requires --cff-pilot BASELINE_ZIP")
    if args.cff_pilot:
        cff_pilot(args.cff_pilot, args.cff_stability)
        if not any(v for k,v in vars(args).items() if k not in ("cff_pilot", "cff_stability")):
            return
    if args.partons_bh_check:
        partons_bh_check()
        if single:
            return
    if args.universality and single:
        return universality()
    if args.lee_disagreement and not (args.fixed_models or args.partons_table):
        lee_disagreement()
        if single:
            return
    if args.pointwise and single:
        return pointwise_study()
    if args.case_summary and not args.case_replicas:
        case_study()
        if single:
            return
    if args.coverage and single:
        return interval_study()
    jo = analyze(load_table(98), "CLAS 2015", [(x, q, t) for x, q in [(.184, 1.45), (.215, 1.88)]
                                     for t in [.11, .20, .45]])
    fits, baseline = moradi_benchmark(jo)
    fits.to_csv(OUTPUT / "jo2015" / "moradi_dipole.csv", index=False, float_format="%.15g")
    plot_experimental_precision(jo)
    compare_bh_cases(jo)

    hall = analyze(load_tables([107, 108, 112, 113]), "Hall A 2015", [
        (.343, 1.820, .172), (.375, 1.964, .278), (.381, 1.999, .371),
        (.345, 2.218, .176), (.368, 2.348, .279), (.373, 2.375, .372),
    ])
    prior = compare_experiments(jo, hall, baseline)
    hall17 = analyze(load_tables(range(129, 135)), "Hall A 2017")
    saylor = analyze(load_saylor(), "CLAS 2018")
    era6 = scan_saylor(prior, hall17, saylor)
    georges = analyze(load_georges(), "Hall A 2022")
    lee = analyze(load_lee(), "CLAS12 2026")
    full = compare_jlab12(era6, georges, lee)
    if args.jo_influence:
        jo_influence(full)
    if args.form_factors:
        form_factors(full)
    if args.universality:
        universality()
    if args.jo_influence or args.elastic_selection or args.fixed_models or args.partons_table:
        pool = pd.concat([jo, hall, hall17, saylor, georges, lee], ignore_index=True)
        if args.jo_influence:
            selection_check(pool)
        if args.elastic_selection:
            selection_check(pool, vary_interference=True)
        if args.fixed_models or args.partons_table:
            fixed_models(pool, full, args.partons_table)
            if args.lee_disagreement:
                lee_disagreement()
    if args.wide_coverage:
        local_coverage(full, wide=True)
    if args.pointwise:
        pointwise_study()
    if args.contamination:
        contamination_study(full)
    if args.wide_profile_coverage:
        profile_coverage(full, wide=True)
    if args.profile_coverage:
        profile_coverage(full)
    if args.profile_forms:
        profile_forms(full)
    if args.compare_forms:
        pointwise_study(full)
    if args.local_coverage:
        local_coverage(full)
    if args.consistency or args.case_replicas:
        consistency_study(full)
        if args.case_replicas:
            case_study(full)
    studies = {"cff_stability", "cff_pilot", "partons_bh_check", "universality", "lee_disagreement", "fixed_models", "partons_table", "contamination", "consistency", "case_replicas", "jo_influence", "local_coverage", "pointwise",
               "wide_coverage", "form_factors", "elastic_selection", "compare_forms", "profile_forms", "profile_coverage", "wide_profile_coverage"}
    if any(vars(args).values()) and not any(v for k, v in vars(args).items() if k not in studies):
        return
    kelly_closure(full)
    shape_studies(full, BENCHMARK_RADIUS)
    compare_elastic(full, BENCHMARK_RADIUS)
    order_study(full)
    z_study(full)
    for enabled, study in [(args.replicas, "kelly"), (args.paired, "paired"), (args.mixed, "mixed"),
                           (args.orders, "orders"), (args.order_cuts, "order_cuts"), (args.z_replicas, "z")]:
        if enabled:
            replica_study(full, study)
    if args.selection:
        selection_study(full)
    if args.electric_weights:
        replica_study(full, "electric")
    if args.magnetic_weights:
        replica_study(full, "magnetic")
    if args.matched_magnetic:
        matched_magnetic(full)
    if args.fixed_electric:
        matched_magnetic(full, fixed_e=True)
    if args.envelope:
        envelope_study(full)
    if args.envelope_replicas:
        replica_study(full, "envelope")
    if args.envelope_weights:
        replica_study(full, "envelope", validate=True)
    if args.coverage:
        interval_study()
    if args.radii or args.reuse_omissions:
        radius_results(full, reuse=args.reuse_omissions)


if __name__ == "__main__":
    main()
