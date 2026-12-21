"""The NT33 pair fit (../NT33-review/fitting.py, unchanged) on every exposure of every object, 0.85-2.45 um.

The fit is not told where a moon should be: it starts from eight directions and keeps the best.
  NT33 window: separations 0.195-0.335", as used for NT33.
  wide window: 0.10-0.50", chosen before running.
Needs the cubes from ../../search (python3 download.py there). Writes fits.csv.
"""
import csv, glob, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

sys.path.insert(0, "../NT33-review")
from fitting import band, fit, peak, read, report

NAMES = {fn[:13]: target for target, program, fn, exptime, mjd in json.load(open("../../search/manifest.json"))}
NAMES.update({"jw04665001001": "2012VP113", "jw04665002001": "2016QV89", "jw04665003001": "2014OS394", "jw04665004001": "2013RA109",
              "jw04665005001": "ALICANTO", "jw04665006001": "2013SL102", "jw01272008001": "SEDNA", "jw02418006001": "1999TC36",
              "jw02418045001": "MORS-SOMNUS", "jw02418049001": "2001QY297", "jw01191015001": "2007OR10"})


def pair(img, limits, radii):
    y, x = peak(img)
    iy, ix = np.indices(img.shape)
    keep = (np.hypot(ix - x, iy - y) < 5.75) & np.isfinite(img)
    e, n, z = x - ix[keep], iy[keep] - y, img[keep].astype(float) / img[y, x]
    p, c = fit(e, n, z)
    q, f = min((fit(e, n, z, p, [r, t, 0.06], limits=limits) for r in radii for t in np.arange(0, 6.28, np.pi / 4)), key=lambda a: a[1])
    return report(q)[:3] + [1 - f / c]


def one(fn):
    base = os.path.basename(fn)
    try:
        w, z, h, p = read(fn)
        img = band(w, z, 0.85, 2.45)
        return [NAMES.get(base[:13], base[:13]), base[:25], *pair(img, (1.95, 3.35), [2.6]), *pair(img, (1.0, 5.0), [1.5, 2.6, 4.0])]
    except Exception:
        return [NAMES.get(base[:13], base[:13]), base[:25]] + [float("nan")] * 8


if __name__ == "__main__":
    # programme 4627 used a different grating with no light in this band, so it is left out
    files = sorted(f for f in glob.glob("../../search/data/jw*_nrs1_s3d.fits") if os.path.getsize(f) % 2880 == 0 and "jw04627" not in f)
    with ProcessPoolExecutor(6) as ex:
        rows = list(ex.map(one, files))
    with open("fits.csv", "w") as f:
        w = csv.writer(f)
        w.writerow("object exposure sep_arcsec PA_deg flux_ratio cost_drop wide_sep_arcsec wide_PA_deg wide_flux_ratio wide_cost_drop".split())
        w.writerows([r[:2] + [f"{v:.4f}" for v in r[2:]] for r in rows])
    print(len(rows), "exposures")
