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


def fitimage(img):
    y, x = peak(img)
    iy, ix = np.indices(img.shape)
    keep = (np.hypot(ix - x, iy - y) < 5.75) & np.isfinite(img)
    e = x - ix[keep]
    n = iy[keep] - y
    z = img[keep].astype(float) / img[y, x]
    p, c = fit(e, n, z)
    candidates = [
        fit(e, n, z, p, [2.6, t, 0.06]) for t in np.arange(0.0, 6.28, np.pi / 4)
    ]
    q, f = min(candidates, key=lambda a: a[1])
    return (x, y), p, q, c, f


def report(q):
    rad, ang, flux = q[-3:]
    return [
        rad * 0.1,
        np.rad2deg(ang) % 360,
        flux,
        rad * np.sin(ang) * 0.1,
        rad * np.cos(ang) * 0.1,
    ]


def main():
    import csv

    with open("cube_fits.csv", "w") as out:
        writer = csv.writer(out)
        writer.writerow(
            "product name aperture_PA wave_low wave_high sep_arcsec PA_deg flux_ratio east_arcsec north_arcsec primary_x primary_y single_cost double_cost".split()
        )
        for fn in sorted(glob.glob("jw*.fits") + glob.glob("ref/*.fits")):
            w, z, h, p = read(fn)
            bands = [(0.85, 2.45)] if w[0] < 1 else [(3.35, 4.35)]
            if "-o" in fn and not fn.startswith("ref"):
                bands += (
                    [(0.75, 1.3), (1.3, 1.8), (1.8, 2.4), (2.4, 2.8), (3.35, 4.35)]
                    if w[0] < 1
                    else []
                ) + [(3.3, 3.7), (3.7, 4.1), (4.1, 4.5), (4.5, 5.0)]
            for a, b in bands:
                r = band(w, z, a, b)
                (x, y), ps, qs, c, f = fitimage(r)
                print(
                    p["TARGPROP"],
                    p.get("EXPOSURE"),
                    a,
                    b,
                    "sep, PA, ratio, E, N",
                    np.round(report(qs), 3),
                    "cost drop",
                    round(1 - f / c, 2),
                    "shape",
                    np.round(qs[3:7], 2),
                    flush=True,
                )
                writer.writerow(
                    [
                        fn,
                        p["TARGPROP"],
                        h["PA_APER"],
                        a,
                        b,
                        *report(qs),
                        x - qs[0],
                        y + qs[1],
                        c,
                        f,
                    ]
                )


if __name__ == "__main__":
    main()
