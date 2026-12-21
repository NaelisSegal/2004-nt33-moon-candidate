"""The empirical subtraction (empirical.py, unchanged) on 2003 FY128 and 2005 CC79.

These are the two objects with no known moon whose pair-fit direction stays near the IFU slice
axis, on one end, in all four exposures (../NT33-known-moons/slice_axis.csv). Each of them, NT33
and the nine 2022 PRISM controls is subtracted by every control other than itself; the three
are never used as templates. Spots: NT33 as in empirical.py; FY128 and CC79 from the known-moons
pair fit (0.195", the inner edge of its window, at the mean direction).
Writes suspects.csv. Needs suspects.npz (built by archive() from the two cubes in ref/suspects, see products.txt)."""

import csv
from pathlib import Path
import numpy as np
from empirical import align, scanweights, tests
from readcube import read, band, peak

SUSPECTS = {"2004NT33": (2.54, 184.37), "2003FY128": (1.95, 261.9), "2005CC79": (1.95, 262.1)}
CUBES = ["jw02418-o116_t018_nirspec_prism-clear_s3d.fits", "jw02418-o048_t047_nirspec_prism-clear_s3d.fits"]


def archive():
    images = {}
    for name in CUBES:
        w, z, h, p = read(Path("ref/suspects") / name)
        for yr, a, b in tests:
            if yr != 2022:
                continue
            im = band(w, z, a, b)
            y, x = peak(im)
            images[f"{yr}_{a}_{p['TARGPROP']}"] = im[y - 8 : y + 9, x - 8 : x + 9].astype(float)
        images[f"2022_{p['TARGPROP']}_PA"] = h["PA_APER"]
    np.savez_compressed("suspects.npz", **images)


def run():
    if not Path("suspects.npz").exists():
        archive()
    data = dict(np.load("images.npz")) | dict(np.load("suspects.npz"))
    rows = []
    for yr, a, b in tests:
        if yr != 2022:
            continue
        pre = f"{yr}_{a}_"
        names = [k[len(pre) :] for k in data if k.startswith(pre)]
        controls = [n for n in names if n not in SUSPECTS]
        pa = lambda n: float(data[f"{yr}_{n}_PA"])
        for target in names:
            # own spot for the three; for every object also each suspect's spot carried into its
            # instrument frame (same distance, same angle to the slices)
            todo = [(target, *SUSPECTS[target], target)] if target in SUSPECTS else []
            todo += [("as " + s, r, ang, s) for s, (r, ang) in SUSPECTS.items() if s != target]
            for which, r, ang0, frame in todo:
                ang = (ang0 + pa(target) - pa(frame) + np.arange(0, 360, 5)) % 360
                res, m = [], None
                for rn in controls:
                    if rn == target:
                        continue
                    x, y, meas, ref = align(data[pre + target], pa(target), data[pre + rn], pa(rn))
                    if m is None:
                        m, w0, w = scanweights(x, y, r, np.deg2rad(ang))
                    res.append(meas - ref)
                each = np.array([w @ q[m] / (w0 @ meas[m]) for q in res])[:, 0]
                med = w @ np.median(res, axis=0)[m] / (w0 @ meas[m])
                rows.append([yr, a, b, target, "own spot" if which == target else which, r, ang[0],
                             med[0], each.min(), each.max(), max(abs(med)), ang[np.argmax(abs(med))]])
    with open("suspects.csv", "w") as f:
        out = csv.writer(f)
        out.writerow("epoch wave_low wave_high source spot radius_px PA excess_at_angle "
                     "min_template max_template max_abs_any_angle PA_max_abs".split())
        out.writerows(rows)


if __name__ == "__main__":
    run()
