"""Steps 1–54. Proton EMFF benchmark with JLab 6 and 12 GeV era XUU.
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
    data["scale_ok"] = data.norm_error <= data.sys_error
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
        model = copy(km15)
        model.m = model
        for key, value in values.items():
            setattr(model, key, lambda pt, value=value: value)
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


SHAPE_MODELS = {**MODELS, **PAIRS, **ORDER_MODELS,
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


def revised_scales(sample):
    """Use published scales from Step 20 onward without changing historical runs."""
    fractions = sample.dataset.map({**NORM, "jo2015": .05, "saylor2018": .05})
    return sample.assign(norm_fraction=fractions, norm_error=fractions*sample.cross_section)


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
        delta, pulls, _ = profile_scales(target, bh_target(we, wm, ge, gm), *errors)
        prior = coeff[penalized]
        return np.concatenate((delta, list(pulls.values()), prior.ravel()/width))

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


def z_rows(name, sample, draws, truth, *, replicas):
    """Reuse the basis, fit weights and reference grid across all draws."""
    u, we, wm = sample[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    errors = error_model(sample, .05)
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
    # Append Jo last so the four original groups retain their Step 19 draws.
    for name, idx, width, _ in sorted(groups, key=lambda g: g[0] == "jo2015"):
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
    shapes = ["Low", "Mid", "High"]
    index = pd.MultiIndex.from_product([shapes, shapes, RADII, RADII, range(200)],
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


def local_coverage(full, *, wide=False):
    """Freeze Step 43 intervals and test nine shapes near the measured radii on fresh noise."""
    folder = OUTPUT / "combined"
    bands = pd.read_csv(folder/"case_intervals.csv").query("case == 'net'").set_index("channel")
    data = revised_scales(full)
    count, seed = (200, WIDE_SEED) if wide else (500, 4401)
    pairs = product(WIDE_RADII, repeat=2) if wide else [(.860, .857), (.915, .857)]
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
    """Return GE and GM/μp for an elastic name or a synthetic (rE, rM, E, M) key."""
    if isinstance(key, str):
        return normalized_forms(u)[key]
    re, rm, e, m = key
    return envelope(u, re, "E")[e], envelope(u, rm, "M")[m]


def pointwise_errors(draws, u, keys, model):
    """One row per generating configuration, one column per shared noise ID."""
    draws = draws.sort_values(keys + ["replica"])
    groups = draws.groupby(keys).size()
    if keys == ENVELOPE_KEYS:
        radii = RADII if len(groups) == 81 else WIDE_RADII
        shapes = ("Low", "Mid", "High")
        if set(groups.index) != set(product(radii, radii, shapes, shapes)):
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
    """Profile the scales, then propagate the shape covariance to GE, GM and R."""
    fit, pulls, params = fit_bh(sample, .05, model=model, shape_test=True, nested=nested)
    fit.hesse()
    if not fit.valid or not fit.accurate or fit.fmin.has_parameters_at_limit:
        raise FitFailure(f"Review {model} covariance")
    evaluate = SHAPE_MODELS[model][0]

    def curves(p):
        ge, gm = evaluate(-u, *p)
        return ff_values(ge, gm/MU_P)

    p, cov = np.array(fit.values), np.asarray(fit.covariance)
    # Complex-step derivatives retain GE–GM covariance in the ratio.
    jac = np.array([curves(p + 1j*step).imag for step in np.eye(len(p))*1e-20])/1e-20
    error = np.sqrt(np.einsum("iku,ij,jku->ku", jac, cov, jac))
    rho = np.sum(jac[:, 0]*(cov @ jac[:, 1]), axis=0)/(error[0]*error[1])
    info = dict(N=len(sample), chi2=fit.fval, ndof=len(sample)-len(p), **params, **pulls)
    return curves(p), error, rho, info, cov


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


def make_profile(sample, y, p0, *, tolerance=.05):
    """Return Δχ² at fixed form factors for either data or one simulated experiment."""
    u, we, wm = sample[["t_abs", "bh_wE", "bh_wM"]].to_numpy().T
    errors = error_model(sample, tolerance)
    evaluate = SHAPE_MODELS[FF_MODEL][0]

    def residual(p):
        # The scale pulls are fitted analytically at every trial. Append their
        # Gaussian penalties so the objective matches the unconstrained BH fit.
        e, m = evaluate(-u, *p)
        delta, pulls, _ = profile_scales(y, we*e**2 + wm*m**2, *errors)
        return np.concatenate((delta, list(pulls.values())))

    # Recompute the unconstrained cost at this draw's saved optimum, once per draw.
    r0 = residual(p0)
    minimum = r0 @ r0

    def profile(x, *, ge=None, gm=None, ratio=None):
        # p = (c1E, b1M, c2E, b2M). Fixing GE or GM eliminates its slope.
        # For a ratio constraint GM remains free, so GE must follow each trial GM.
        free = [ge is None and ratio is None, gm is None, True, True]

        def unpack(q):
            p = p0.copy()
            p[free] = q
            if gm is not None:
                p[1] = (MU_P/gm - 1)*(1/x + p[3])
            if ratio is not None:
                ge_x = ratio*(1+p[3]*x)/(1+(p[1]+p[3])*x)
            else:
                ge_x = ge
            if ge_x is not None:
                p[0] = (1/ge_x - 1)/x - p[2]*x
            return p

        result = least_squares(lambda q: residual(unpack(q)), p0[free], method="lm", ftol=1e-12)
        c, b, d, h = unpack(result.x)
        # SciPy returns half the sum of squares. A materially negative Δχ²
        # means that the supposed unconstrained optimum must be investigated.
        diff = 2*result.cost - minimum
        if (not result.success or not np.isfinite(diff) or diff < -1e-6 or min(c, b) <= 0
                or 1+h*u.max() <= 0 or not positive_polynomial(u.max(), c, d)):
            raise FitFailure(f"Review constrained minimum at {x}")
        return diff

    return profile, minimum


def profile_forms(full):
    """Trace the experimental intervals and contours by finding threshold crossings."""
    sample = revised_scales(full)
    values, se, rho, fit, _ = measured_curves(sample, FF_MODEL, FF_GRID)
    p0 = np.array([fit[k] for k in SHAPE_MODELS[FF_MODEL][2]])
    profile, _ = make_profile(sample, sample.cross_section.to_numpy(), p0)
    intervals, contours = [], []
    for x, center, sigma, corr in zip(FF_GRID, values.T, se.T, rho):
        for name, value, width in zip(OBSERVABLES, center, sigma):
            def objective(z):
                return profile(x, **{name.lower(): value + z*width}) - 1

            lo, hi = [value + width*brentq(objective, 0, side, xtol=1e-7) for side in (-2, 2)]
            intervals.append(dict(t_abs=x, observable=name, estimate=value, lower=lo,
                                  upper=hi, local_error=width, rho_EM=corr))

        if x not in PROFILE_GRID:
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

    bands, loops = pd.DataFrame(intervals), pd.DataFrame(contours)
    for stem, frame in [("profiles", bands), ("contours", loops)]:
        frame.to_csv(OUTPUT/"combined"/f"form_{stem}.csv", index=False, float_format="%.12g")
    plot_profiles(bands, loops)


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
    shapes = ["Low", "Mid", "High"]
    factors = [WIDE_RADII, WIDE_RADII, shapes, shapes] if wide else [REFERENCES]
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
        for shape, color, marker in zip(["Low", "Mid", "High"], [BLUE, TEAL, "#964579"], "o^s"):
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
        triangle = {f"cov_{a}_{b}": cov[i,j] for i,a in enumerate(start)
                    for j,b in enumerate(start) if i <= j}
        fits.append(dict(sample=name, **info, **triangle))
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
    data["km15_passed"] = data.bh_case_5pct != "outside"
    np.testing.assert_array_equal(data.km15_passed, (1-data.km15_bh/data.km15_ep).abs() <= .05)
    data["disagree"] = data.default_passed != data.km15_passed
    print(data.groupby("dataset")[["km15_passed", "default_passed", "tight_passed", "flipped", "disagree"]].sum())
    print("Largest absolute changes", data[["shift_pp", "ep_change_pct"]].abs().max().to_dict())
    pd.concat(tables).to_csv(folder/"gk16_cffs.csv", index=False)
    data.to_csv(folder/"gk16_points.csv", index=False)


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


def universality():
    """Check the common Step 45 fit without reselecting points or fitting subgroups."""
    folder = OUTPUT/"combined"
    pool = pd.concat([pd.read_csv(OUTPUT/k/"data.csv") for k in NORM], ignore_index=True)
    d = revised_scales(selected(eligible_points(pool))).reset_index(drop=True)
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
        d["band"] = np.floor(d.t_abs/width + 1e-9) if width else d.t_abs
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
    points["dataset"] = data.dataset.replace({"lee2026": "pass1", "defurne2015": "halla_defurne2015",
        "defurne2017": "halla_defurne2017", "georges2022": "halla_georges2022"})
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
    scores = pd.DataFrame(rows)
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


def contamination_study(full, generators=None):
    """Inject KM15 terms on fixed masks and recover each target with pure BH."""
    folder = OUTPUT / "combined"
    fits, curves = [], []
    data = revised_scales(full)
    for label in (*CASE_LABELS, "Full"):
        sample = data if label == "Full" else data[case_mask(data, label)]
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
        targets = {"BH": bh}
        if generators:
            targets.update({name: sample[name].to_numpy() for name in generators})
        else:
            targets.update({"BH+D": bh+d, "BH+I": bh+i, "EP": ep})
        for scenario, y in targets.items():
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
                fits.append(dict(case=label, scenario=scenario, channel=ch, model=model, **check,
                                 N=len(sample), mean_net=net.mean(),
                                 rms_net=np.sqrt(np.mean(net**2)),
                                 shift_fm=fit[radius]-baseline[model][radius], **fit))
            # Changes from BH isolate contamination. Deviations from Kelly
            # additionally include the fitting family's own approximation error.
            for key, v, v0, exact in zip(OBSERVABLES, values, base_values, truth):
                curves.append(pd.DataFrame(dict(case=label, scenario=scenario, observable=key,
                    t_abs=u, estimate=v, kelly=exact, shift=v-v0, relative_shift=v/v0-1)))

    fits, curves = pd.DataFrame(fits), pd.concat(curves, ignore_index=True)
    prefix = "fixed" if generators else "contamination"
    for stem, frame in [("fits", fits), ("curves", curves)]:
        frame.to_csv(folder/f"{prefix}_{stem}.csv", index=False, float_format="%.15g")
    if generators:
        return fits, curves
    plot_contamination(fits, curves)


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


def interference_weights(pool):
    """At fixed KM15 Compton form factors, I is linear in F1 and F2."""
    model = copy(km15)
    model.m = model
    weights = np.empty((2, len(pool)))
    for _, loc in pool.groupby(["ebeam", *SETTING]).indices.items():
        group = pool.iloc[loc]
        pt = theory_point(group.iloc[0], group.phi_bmk_rad.to_numpy())
        for k in range(2):
            model.F1 = lambda pt, k=k: 1. - k
            model.F2 = lambda pt, k=k: float(k)
            weights[k, loc] = model.PreFacSigma(pt)*model.TINTunp(pt)
    return weights


def eligible_points(pool):
    """Use independent Hall A settings and the common Saylor cutoff before any model cut."""
    pool = pool[(pool.dataset != "defurne2015") | pool.setting.isin(["Kin2", "Kin3"])]
    return pool[(pool.dataset != "saylor2018") | (pool.t_abs >= SAYLOR_MIN)]


def selection_check(pool, *, vary_interference=False):
    """Compare elastic inputs with fixed KM15 CFFs. Retain the Step 44 BH-only control."""
    pool = eligible_points(pool)
    if vary_interference:
        w1, w2 = interference_weights(pool)
        tau = pool.t_abs.to_numpy()/(4*MP**2)
    original = pool.net_nonbh_frac.abs() <= .05
    rows = []
    for name, (ge, gm) in elastic_forms(pool.t_abs.to_numpy()).items():
        if name == "Bernauer":
            continue
        bh = bh_target(pool.bh_wE, pool.bh_wM, ge, gm)
        interference = pool.km15_int
        if vary_interference:
            # elastic_forms returns GM divided by the proton magnetic moment.
            f1 = (ge + tau*MU_P*gm)/(1+tau)
            f2 = (MU_P*gm - ge)/(1+tau)
            interference = w1*f1 + w2*f2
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
                                      (["Low", "Mid", "High"], RADII), ("Shape pair", "Radius pair (fm)")):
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


def envelope(u, radius, channel):
    x = u*radius**2/(6*HBARC**2)
    dip = benchmark_shapes(x)[1]
    low = modified_dipole(x, dip, .10, .8)
    upper = {"E": (.60, 1.5), "M": (.35, 1.)}
    high = modified_dipole(x, dip, *upper[channel])
    pad = ENVELOPE_PAD*(high-low)
    return {"Low": low-pad, "Mid": (low+high)/2, "High": high+pad}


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
    plot_curvature(central, .86, ["Low", "Mid", "High"], "envelope_bias", "Noiseless radius bias by input shape and fit pair")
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


def main():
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
    parser.add_argument("--gk16-production", type=Path, help="validate paired GK16 CFF production ZIP")
    parser.add_argument("--cff-pilot", type=Path, help="compare 12 Lee settings from a PARTONS CFF ZIP")
    parser.add_argument("--partons-bh-check", action="store_true", help="check the cached CLAS12 angular scan against elastic models")
    parser.add_argument("--universality", action="store_true", help="match residuals using saved Step 45 fit and data tables")
    parser.add_argument("--lee-disagreement", action="store_true", help="score Lee using saved Step 52 predictions")
    parser.add_argument("--fixed-models", action="store_true", help="vary CFFs with fixed KM15 masks")
    parser.add_argument("--partons-table", type=Path, help="add an aligned PARTONS table to the fixed study")
    args = parser.parse_args()
    if args.gk16_production:
        if sum(map(bool, vars(args).values())) != 1:
            parser.error("Run --gk16-production separately")
        return gk16_production(args.gk16_production)
    if args.cff_stability and not args.cff_pilot:
        parser.error("--cff-stability requires --cff-pilot BASELINE_ZIP")
    if args.cff_pilot:
        cff_pilot(args.cff_pilot, args.cff_stability)
        if not any(v for k,v in vars(args).items() if k not in ("cff_pilot", "cff_stability")):
            return
    if args.partons_bh_check:
        partons_bh_check()
        if sum(map(bool, vars(args).values())) == 1:
            return
    if args.universality and sum(map(bool, vars(args).values())) == 1:
        return universality()
    if args.lee_disagreement and not (args.fixed_models or args.partons_table):
        lee_disagreement()
        if sum(map(bool, vars(args).values())) == 1:
            return
    if args.pointwise and not any(v for k,v in vars(args).items() if k != "pointwise"):
        return pointwise_study()
    if args.case_summary and not args.case_replicas:
        case_study()
        if not any(v for k, v in vars(args).items() if k != "case_summary"):
            return
    if args.coverage and not any(v for k, v in vars(args).items() if k != "coverage"):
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
