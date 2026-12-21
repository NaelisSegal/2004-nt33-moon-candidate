"""Is the second source the fit finds tied to the IFU slice direction?

For every exposure: the angle between the fitted direction and the slice axis (the PA_APER direction, see
../NT33-review/native.py: v runs along PA_APER and along the slices), which end of that axis it is on, and
the direction in which the single-source fit is widest. Writes slice_axis.csv"""
import csv, glob, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

sys.path.insert(0, "../NT33-review")
from fitting import band, fit, peak, read


def one(fn):
    w, z, h, p = read(fn)
    img = band(w, z, 0.85, 2.45)
    y, x = peak(img)
    iy, ix = np.indices(img.shape)
    keep = (np.hypot(ix - x, iy - y) < 5.75) & np.isfinite(img)
    q, c = fit(x - ix[keep], iy[keep] - y, img[keep].astype(float) / img[y, x])
    sx, sy, rho = q[3:6]
    val, vec = np.linalg.eigh(np.array([[1 / sx**2, rho / (sx * sy)], [rho / (sx * sy), 1 / sy**2]]))
    wide = np.degrees(np.arctan2(vec[0, 0], vec[1, 0])) % 180  # PA of the widest direction (east, north)
    return os.path.basename(fn)[:25], h["PA_APER"], wide, np.sqrt(val[1] / val[0])


if __name__ == "__main__":
    fold = lambda a: abs((a + 90) % 180 - 90)  # undirected angle between two axes, 0-90
    fits = {r["exposure"]: r for r in csv.DictReader(open("fits.csv"))}
    files = sorted(f for f in glob.glob("../../search/data/jw*_nrs1_s3d.fits") if os.path.basename(f)[:25] in fits)
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(one, files))
    with open("slice_axis.csv", "w") as f:
        w = csv.writer(f)
        w.writerow("object exposure PA_APER fit_PA angle_from_slice_axis end widest_PA widest_from_slice_axis width_ratio".split())
        for e, pa_aper, wide, ratio in res:
            r = fits[e]
            pa = float(r["PA_deg"])
            w.writerow([r["object"], e, f"{pa_aper:.2f}", f"{pa:.1f}", f"{fold(pa - pa_aper):.1f}",
                        "+" if np.cos(np.radians(pa - pa_aper)) > 0 else "-", f"{wide:.1f}", f"{fold(wide - pa_aper):.1f}", f"{ratio:.3f}"])
