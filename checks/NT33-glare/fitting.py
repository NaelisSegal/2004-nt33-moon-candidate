from readcube import *
from scipy.optimize import least_squares


def psf(x, y, sx, sy, rho, beta):
    d = (x / sx) ** 2 + (y / sy) ** 2 + 2 * rho * (x / sx) * (y / sy)
    return (1 + d * (2 ** (1 / beta) - 1)) ** (-beta)


def model(x, y, p):
    a, b, c, d, t, rho, beta, o = p[:8]
    z = psf(x - a, y - b, d, t, rho, beta)
    if len(p) > 8:
        rad, ang, q = p[8:]
        z += q * psf(
            x - a - rad * np.sin(ang), y - b - rad * np.cos(ang), d, t, rho, beta
        )
    return o + c * z


def fit(x, y, z, p0=None, init=None, limits=(1.95, 3.35), scale=0.02):
    if p0 is None:
        p0 = [0, 0, 1, 0.75, 0.75, 0, 3, 0.002]
    lo = [p0[0] - 1.1, p0[1] - 1.1, 0.25, 0.32, 0.32, -0.48, 1.15, -0.06]
    hi = [p0[0] + 1.1, p0[1] + 1.1, 3, 1.45, 1.45, 0.48, 16, 0.06]
    if init is not None:
        p0 = list(p0) + list(init)
        lo += [limits[0], -np.inf, 0]
        hi += [limits[1], np.inf, 0.6]
    res = least_squares(
        lambda p: model(x, y, p) - z,
        p0,
        bounds=(lo, hi),
        loss="soft_l1",
        f_scale=scale,
        max_nfev=200,
    )
    return res.x, res.cost
