"""Where Lempo's outer moon (Paha) should be on the Webb date.

Lempo is a triple, so a simple orbit is not enough. This integrates three point masses from the
best fit of Ragozzine et al. 2024 (arXiv:2403.12785, Table 2; relative to Lempo, J2000 ecliptic,
epoch JD 2453880.0), with Paha's elements read as relative to the inner pair's centre of mass.

Before running it forward, Paha's six elements are refitted to the nine Hubble positions of
Benecchi et al. 2010 (arXiv:0912.2074, Tables 1-2), so that the uncertainty at the Webb date is known.
Data for that fit: Paha relative to the inner pair's centre of mass = Paha - f * Hiisi (both measured
from Lempo), f = Hiisi's share of the inner mass. Masses and the inner orbit stay as printed.

Run: python3 lempo.py   (about 2 minutes; writes lempo_prediction.json)
"""
import json
import numpy as np
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

G = 6.6743e-20 * 86400**2  # km^3 kg^-1 day^-2
AU = 149597870.7
C = 299792.458 * 86400
EPOCH = 2453880.0
OBLIQUITY = np.radians(23.4392911)
BEST = dict(m1=5.960e18, m2=7.610e18, m3=0.070e18, a2=850, e2=0.1084, i2=68.229, w2=86.0, O2=324.89, M2=165.7,
            a3=7599, e3=0.2902, i3=59.524, w3=358.53, O3=324.65, M3=190.43)
OUTER = ["a3", "e3", "i3", "w3", "O3", "M3"]
F2 = BEST["m2"] / (BEST["m1"] + BEST["m2"])
# date, UT hour, RA (h m s), Dec (d m s, all south), distance au, then for Paha and for Hiisi: dRA, error, dDec, error (arcsec)
HUBBLE = [
    ("2001-12-08", 21.71786, (0, 10, 33.41), (8, 2, 43.9), 31.147, 0.0019, 0.0088, 0.3812, 0.0084, -0.0247, 0.0182, 0.0367, 0.0124),
    ("2001-12-09", 7.34166, (0, 10, 32.99), (8, 2, 32.5), 31.316, 0.0385, 0.0114, 0.3750, 0.0082, 0.0324, 0.0113, 0.0244, 0.0218),
    ("2003-06-30", 1.7088, (0, 36, 49.57), (5, 11, 28.2), 31.165, 0.2715, 0.0009, 0.1839, 0.0005, -0.0238, 0.0008, -0.0084, 0.0010),
    ("2003-07-09", 19.41372, (0, 37, 0.11), (5, 13, 14.5), 31.013, 0.2278, 0.0003, -0.1081, 0.0007, -0.0210, 0.0007, 0.0154, 0.0008),
    ("2003-07-25", 17.93292, (0, 36, 53.80), (5, 18, 29.9), 30.756, -0.1576, 0.0014, -0.0296, 0.0003, 0.0236, 0.0013, 0.0040, 0.0017),
    ("2003-08-23", 13.35984, (0, 35, 33.71), (5, 33, 53.5), 30.380, 0.3146, 0.0015, 0.0447, 0.0014, 0.0228, 0.0025, -0.0214, 0.0021),
    ("2004-05-26", 18.3228, (0, 43, 6.70), (4, 21, 34.9), 31.661, -0.1431, 0.0005, 0.1474, 0.0013, -0.0192, 0.0018, -0.0241, 0.0012),
    ("2005-08-12", 23.4522, (0, 53, 20.19), (3, 36, 42.1), 30.363, -0.0249, 0.0031, -0.2734, 0.0021, 0.0223, 0.0028, 0.0167, 0.0028),
    ("2006-07-06", 12.9678, (1, 2, 14.64), (2, 27, 58.6), 30.880, 0.2583, 0.0019, 0.2702, 0.0019, -0.0174, 0.0011, 0.0258, 0.0004),
]


def state(a, e, i, w, O, M, mu):
    M = np.radians(M)
    E = M
    for _ in range(80):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    n, r = np.sqrt(mu / a**3), 1 - e * np.cos(E)
    xp, yp = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E)
    vx, vy = -a * n * np.sin(E) / r, a * n * np.sqrt(1 - e * e) * np.cos(E) / r
    w, O, i = np.radians([w, O, i])
    cw, sw, cO, sO, ci, si = np.cos(w), np.sin(w), np.cos(O), np.sin(O), np.cos(i), np.sin(i)
    R = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci], [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci], [sw * si, cw * si]])
    return R @ [xp, yp], R @ [vx, vy]


def rhs(t, y, m):
    p = y[:9].reshape(3, 3)
    d01, d02, d12 = p[1] - p[0], p[2] - p[0], p[2] - p[1]
    k01, k02, k12 = (G / np.dot(d, d) ** 1.5 for d in (d01, d02, d12))
    return np.r_[y[9:], m[1] * k01 * d01 + m[2] * k02 * d02, -m[0] * k01 * d01 + m[2] * k12 * d12, -m[0] * k02 * d02 - m[1] * k12 * d12]


def paha(P, times):
    """Paha relative to the inner pair's centre of mass (ecliptic, km) at the given object-clock JDs."""
    m = np.array([P["m1"], P["m2"], P["m3"]])
    r2, v2 = state(P["a2"], P["e2"], P["i2"], P["w2"], P["O2"], P["M2"], G * (m[0] + m[1]))
    r3, v3 = state(P["a3"], P["e3"], P["i3"], P["w3"], P["O3"], P["M3"], G * m.sum())
    y0 = np.r_[np.zeros(3), r2, r3 + F2 * r2, np.zeros(3), v2, v3 + F2 * v2]
    out = {}
    for sign in (-1, 1):
        tt = sorted((t - EPOCH for t in times if (t - EPOCH) * sign > 0), key=abs)
        if tt:
            s = solve_ivp(rhs, (0, tt[-1]), y0, t_eval=tt, args=(m,), method="DOP853", rtol=1e-11, atol=1e-6)
            for t, y in zip(tt, s.y.T):
                out[t + EPOCH] = y[6:9] - y[0:3] - F2 * (y[3:6] - y[0:3])
    return [out[t] for t in times]


def sky(r, ra, dec, dist):
    co, so = np.cos(OBLIQUITY), np.sin(OBLIQUITY)
    r = np.array([r[0], r[1] * co - r[2] * so, r[1] * so + r[2] * co])
    a, d = np.radians(ra), np.radians(dec)
    k = 206264.806 / (dist * AU)
    return np.array([r @ [-np.sin(a), np.cos(a), 0] * k, r @ [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)] * k])


OBS = []
for date, hour, ra, dec, dist, *v in HUBBLE:
    OBS.append((Time(date).jd + hour / 24 - dist * AU / C, (ra[0] + ra[1] / 60 + ra[2] / 3600) * 15, -(dec[0] + dec[1] / 60 + dec[2] / 3600), dist, np.array(v)))


def residuals(x):
    P = {**BEST, **dict(zip(OUTER, x))}
    r = []
    for (t, ra, dec, dist, v), q in zip(OBS, paha(P, [o[0] for o in OBS])):
        s = sky(q, ra, dec, dist)
        r += [(s[0] - (v[0] - F2 * v[4])) / np.hypot(v[1], F2 * v[5]), (s[1] - (v[2] - F2 * v[6])) / np.hypot(v[3], F2 * v[7])]
    return np.array(r)


def main():
    e = next(v for k, v in json.load(open("eph.json")).items() if k.startswith("1999TC36|"))
    webb = lambda x: sky(paha({**BEST, **dict(zip(OUTER, x))}, [e["jd"] - e["delta"] * AU / C])[0], e["ra"], e["dec"], e["delta"])
    describe = lambda w: f'{np.hypot(*w):.3f}" PA {np.degrees(np.arctan2(w[0], w[1])) % 360:.1f}'
    x0 = np.array([BEST[k] for k in OUTER])
    print("elements as printed: chi2 %.0f over 18 numbers; Webb date %s" % ((residuals(x0) ** 2).sum(), describe(webb(x0))))
    s = least_squares(residuals, x0, x_scale=[5, 0.002, 0.3, 0.5, 0.3, 0.5], diff_step=1e-5, max_nfev=40)
    chi2, dof = (s.fun**2).sum(), len(s.fun) - 6
    print("refit: chi2 %.1f for %d degrees of freedom" % (chi2, dof), dict(zip(OUTER, np.round(s.x, 4))))
    cov = np.linalg.inv(s.jac.T @ s.jac) * max(1, chi2 / dof)
    w = webb(s.x)
    J = np.array([(webb(s.x + np.eye(6)[i] * h) - w) / h for i, h in enumerate([0.2, 1e-4, 0.01, 0.02, 0.01, 0.02])]).T
    ev = np.sqrt(np.linalg.eigvalsh(J @ cov @ J.T))
    print('refit, Webb date: %s; 1-sigma error ellipse %.3f" x %.3f"' % (describe(w), ev[1], ev[0]))
    json.dump(dict(elements=dict(zip(OUTER, s.x)), chi2=chi2, dof=dof, east_arcsec=w[0], north_arcsec=w[1], sep_arcsec=np.hypot(*w),
                   PA_deg=np.degrees(np.arctan2(w[0], w[1])) % 360, ellipse_arcsec=[ev[1], ev[0]]), open("lempo_prediction.json", "w"), indent=1)


if __name__ == "__main__":
    main()
