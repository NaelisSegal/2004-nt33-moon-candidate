"""Rotate and register real control images, then subtract them in turn."""

import csv
import numpy as np
from pathlib import Path
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from fitting import fit
from readcube import read, band, peak

tests = [
    (2022, 0.85, 2.45),
    (2024, 3.35, 4.35),
    (2022, 3.35, 4.35),
    (2022, 2.9, 3.05),
    (2024, 2.9, 3.05),
]


def archive():
    images = {}
    for fn in sorted(Path("ref").glob("*.fits")) + sorted(
        Path("../NT33-review").glob("jw*-o*.fits")
    ):
        w, z, h, p = read(fn)
        epoch = 2022 if min(w) < 1 else 2024
        for yr, a, b in tests:
            if yr != epoch:
                continue
            im = band(w, z, a, b)
            y, x = peak(im)
            cut = im[y - 8 : y + 9, x - 8 : x + 9].astype(float)
            assert cut.shape == (17, 17)
            name = p["TARGPROP"]
            images[f"{yr}_{a}_{name}"] = cut
            images[f"{yr}_{name}_PA"] = h["PA_APER"]
    np.savez_compressed("images.npz", **images)


def center(im):
    yy, xx = np.indices(im.shape)
    x = 8 - xx
    y = yy - 8
    k = np.hypot(x, y) < 4.5
    m = im / im[8, 8]
    p, _ = fit(x[k], y[k], m[k])
    return p[0], p[1]


def align(tar, pa, ref, pr):
    # Rotate by the aperture angle difference to match the IFU axes.
    ey, nx = np.indices(tar.shape)
    a, b = center(tar)
    c, d = center(ref)
    x = 8 - nx - a
    y = ey - 8 - b
    t = np.deg2rad(pr - pa)
    u = x * np.cos(t) + y * np.sin(t)
    v = y * np.cos(t) - x * np.sin(t)
    k = np.hypot(x, y) < 1.5
    t0 = tar / tar[8, 8]
    spline = spline_filter(np.nan_to_num(ref / ref[8, 8]), order=3)

    def proj(p):
        e, n, h = p
        return h * map_coordinates(
            spline, [8 + d + v + n, 8 - c - u - e], order=3, prefilter=False
        )

    p = least_squares(
        lambda p: (proj(p) - t0)[k],
        [0.0, 0.0, 1.0],
        bounds=([-0.55, -0.55, 0.25], [0.55, 0.55, 3.0]),
    ).x
    return x, y, t0, proj(p)


def scanweights(x, y, r, ang):
    # Exact fractional-area approximation for identical circular apertures.
    s = np.arange(15) / 15 - 7 / 15
    ex, ny = np.meshgrid(s, s)
    i = np.hypot(x, y) < 4.0
    xs = x[i, None] + ex.ravel()
    ys = y[i, None] + ny.ravel()

    def ap(dx, dy):
        return np.mean((xs - dx) ** 2 + (ys - dy) ** 2 < 0.95**2, axis=1)

    primary = ap(0, 0)
    apertures = np.array([ap(r * np.sin(a), r * np.cos(a)) for a in ang])
    return i, primary, apertures


def run():
    if not Path("images.npz").exists():
        archive()
    data = dict(np.load("images.npz"))
    target = "2004NT33"
    ras = []
    with open("subtractions.csv", "w") as f:
        out = csv.writer(f)
        out.writerow(
            "epoch wave_low wave_high source template excess_at_angle max_abs_any_angle PA_max_signed".split()
        )
        for yr, a, b in tests:
            prefix = f"{yr}_{a}_"
            names = [k[len(prefix) :] for k in data if k.startswith(prefix)]
            pa = lambda nm: float(data[f"{yr}_{nm}_PA"])
            r, angle = (2.54, 184.37) if yr == 2022 else (2.24, 20.57)
            for name in names:
                ang = (angle + pa(name) - pa(target) + np.arange(0, 360, 5)) % 360
                arr = []
                m = None
                for rn in names:
                    if rn == name or rn == target:
                        continue
                    x, y, meas, ref = align(
                        data[prefix + name], pa(name), data[prefix + rn], pa(rn)
                    )
                    if m is None:
                        m, w0, w = scanweights(x, y, r, np.deg2rad(ang))
                    residual = meas - ref
                    arr.append(residual)
                    excess = w @ residual[m] / (w0 @ meas[m])
                    out.writerow(
                        [
                            yr,
                            a,
                            b,
                            name,
                            rn,
                            excess[0],
                            max(abs(excess)),
                            ang[np.argmax(excess)],
                        ]
                    )
                residual = np.median(arr, axis=0)
                excess = w @ residual[m] / (w0 @ meas[m])
                ras.append(
                    [
                        yr,
                        a,
                        b,
                        name,
                        excess[0],
                        max(abs(excess)),
                        ang[np.argmax(excess)],
                    ]
                )
                if name == target:
                    np.savez(
                        f"predictions/image_{yr}_{a}.npz",
                        x=x,
                        y=y,
                        meas=meas,
                        ref=meas - residual,
                        resid=residual,
                    )
            gg = [row for row in ras if row[0] == yr and row[1] == a]
            assert len(gg) == (10 if yr == 2022 else 3)
            print(
                yr,
                a,
                "target / worst comparison at any angle",
                [row[4:] for row in gg if row[3] == target],
                max(row[5] for row in gg if row[3] != target),
            )
    with open("median_subtractions.csv", "w") as f:
        w = csv.writer(f)
        w.writerow(
            "epoch wave_low wave_high source excess_at_angle max_abs_any_angle PA_max_signed".split()
        )
        w.writerows(ras)


if __name__ == "__main__":
    Path("predictions").mkdir(exist_ok=True)
    run()
