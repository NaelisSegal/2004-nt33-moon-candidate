from fitting import *
from scipy.stats import binned_statistic
import csv


def reduce(fn):
    d = np.load(fn)
    e, n, u, v, w, s, x, y, sl = d["d"]
    pa = d["pa"].item()
    prism = w.min() < 1
    u0, v0 = (1.84, 2.05) if prism else (-1.16, 1.39)
    dis = np.hypot(u - u0, v - v0)
    # Remove diffuse sky in small wavelength bins. Normalize to the smoothed aperture spectrum.
    grid = (
        np.array(
            [
                0.62,
                0.70,
                0.80,
                0.90,
                1.0,
                1.10,
                1.2,
                1.3,
                1.4,
                1.5,
                1.6,
                1.7,
                1.8,
                1.9,
                2.0,
                2.1,
                2.2,
                2.3,
                2.4,
                2.5,
                2.6,
                2.7,
                2.8,
                2.9,
                3.0,
                3.1,
                3.2,
                3.3,
                3.4,
                3.5,
                3.6,
                3.7,
                3.8,
                3.9,
                4.0,
                4.1,
                4.2,
                4.3,
                4.4,
                4.5,
                4.6,
                4.7,
                4.8,
                4.9,
                5.0,
                5.1,
                5.2,
                5.3,
            ]
        )
        if prism
        else np.arange(2.86, 5.32, 0.03)
    )
    mid = (grid[1:] + grid[:-1]) / 2
    off = (dis > 6) & (dis < 12)
    sky = binned_statistic(w[off], s[off], "median", bins=grid)[0]
    s = s - np.interp(w, mid, sky)
    near = dis < 3.9
    clean = near & (s < (80 if prism else 12)) & (s > (-4 if prism else -2))
    flux = binned_statistic(w[clean], s[clean], "mean", bins=grid)[0]
    flux = np.interp(w, mid, flux)
    g = (dis < 5) & (flux > 0.015) & np.isfinite(s)
    return u[g], v[g], w[g], s[g] / flux[g], sl[g], pa, u0, v0


def detsample(d, a, b, dv=0.16):
    u, v, w, s, sl, pa, u0, v0 = d
    g = (w >= a) & (w < b)
    # Group neighboring samples along each trace. The native detector samples are unresampled.
    key = sl[g] * 1000 + np.round(v[g] / dv)
    bins = np.r_[np.unique(key) - 0.5, key.max() + 0.5]
    pts = binned_statistic(key, [u[g], v[g], s[g], sl[g]], "median", bins=bins)[0]
    counts = np.histogram(key, bins)[0]
    pts = pts[:, counts >= max(2, int(g.sum() / 3500))]
    x, y, z, sl = pts
    peak = np.percentile(z, 99.5)
    return x, y, z / peak, sl, pa, u0, v0


def detfit(d, a, b, scan=True):
    u, v, z, sl, pa, u0, v0 = detsample(d, a, b)
    p, c = fit(u, v, z, p0=[u0, v0, 1, 0.6, 0.65, 0, 3, 0.001], scale=0.012)
    candidates = [
        fit(u, v, z, p, [2.55, t, 0.08], limits=(1.8, 3.3), scale=0.012)
        for t in (
            np.arange(0.0, 6.28, np.pi / 4) if scan else [(-0.31 if u0 > 0 else 2.7)]
        )
    ]
    q, f = min(candidates, key=lambda a: a[1])
    return p, q, c, f, pa


def run():
    with open("detector_fits.csv", "w") as out:
        writer = csv.writer(out)
        writer.writerow(
            "cal_file wave_low wave_high sep_arcsec PA_deg flux_ratio east_arcsec north_arcsec single_cost double_cost primary_u primary_v hwhm_u hwhm_v rho beta".split()
        )
        for fn in sorted(glob.glob("det/*.npz")):
            d = reduce(fn)
            np.savez(
                fn.replace(".npz", "_b.npz").replace("det/", "binned/"),
                **dict(zip("uvwslaij", d)),
            )
            bands = (
                [(0.85, 2.45), (0.8, 1.4), (1.4, 2.4), (2.4, 2.8), (3.35, 4.35)]
                if d[-2] > 0
                else [(3.35, 4.35), (3.3, 3.7), (3.7, 4.1), (4.1, 4.5), (4.5, 5.0)]
            )
            for a, b in bands:
                p, q, c, f, pa = detfit(d, a, b)
                r = q.copy()
                r[9] += pa
                print(
                    fn[6:10],
                    fn[-10],
                    a,
                    "sep, PA, ratio, E, N",
                    np.round(report(r), 3),
                    "drop",
                    round(1 - f / c, 2),
                    "shape",
                    np.round(q[[0, 1, 3, 4, 5, 6]], 2),
                    flush=True,
                )
                writer.writerow(
                    [
                        fn.replace(".npz", "_cal.fits"),
                        a,
                        b,
                        *report(r),
                        c,
                        f,
                        *q[[0, 1, 3, 4, 5, 6]],
                    ]
                )


if __name__ == "__main__":
    os.makedirs("binned", exist_ok=True)
    run()
