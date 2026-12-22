"""The spot's brightness against 2004 NT33, and its distance, in steps of wavelength.

Written separately from the other checks: it shares no code with them. Each exposure cube is centred on the
object and resampled into the instrument's frame. The four exposures are averaged. The glare is the median of the
12 comparison objects that best match the core (r < 0.15"), each shifted and scaled to it, and is subtracted.
Comparison objects never include the object being measured.
Needs the cubes from ../../search (python3 download.py there). Writes spectrum.csv. Takes about a minute.
"""
import collections, csv, glob, os, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, map_coordinates, shift, uniform_filter
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
STEP = 0.05
G = np.arange(-14, 15) * STEP
X, Y = np.meshgrid(G, G)  # arcsec; Y runs along PA_APER, X 90 degrees further east
RR = np.hypot(X, Y)
BINS = [(0.80, 1.25), (1.25, 1.70), (1.70, 2.15), (2.15, 2.60), (2.60, 2.80), (2.80, 2.90), (2.90, 3.00), (3.00, 3.10), (3.10, 3.20),
        (3.20, 3.40), (3.40, 3.70), (3.70, 4.00), (4.00, 4.30), (4.30, 4.60), (4.60, 4.90), (4.90, 5.20)]
# year: visit, spot distance and PA from ../NT33-review (detector fits)
NT33 = {"2022": ("jw02418124001", 0.250, 186.0), "2024": ("jw04627002001", 0.222, 20.0)}
# set aside by eye: a star or a bright stripe crosses the image
SPOILED = {"jw02418033001": "2005 QU182", "jw02418023001": "2007 OC10", "jw02418017001": "2010 KR59", "jw02418035001": "2003 UR292"}


def fill(a):
    bad = ~np.isfinite(a)
    if not bad.any():
        return a
    near = uniform_filter(np.where(bad, 0, a), 3) / np.maximum(uniform_filter((~bad).astype(float), 3), 1e-6)
    return np.where(bad, near, a)


def load(fn):
    """One exposure: an instrument-frame image for each wavelength step."""
    with fits.open(fn, memmap=False) as f:
        h, z = f[1].header, f[1].data.astype(float)
        z[f["DQ"].data & 1 > 0] = np.nan
        w = f["WCS-TABLE"].data[0][0].ravel() if "WCS-TABLE" in f else h["CRVAL3"] + np.arange(len(z)) * h["CDELT3"]
    px = h["CDELT2"] * 3600
    z -= np.nanmedian(z, axis=(1, 2))[:, None, None]
    lo, hi = (1.0, 2.4) if w[0] < 2 else (3.3, 4.3)
    im = fill(np.nanmedian(z[(w > lo) & (w < hi)], 0))
    s = gaussian_filter(im, 1)
    s[:6] = s[-6:] = s[:, :6] = s[:, -6:] = -np.inf
    cy, cx = np.unravel_index(np.argmax(s), s.shape)
    iy, ix = np.indices(im.shape)
    q = np.hypot(iy - cy, ix - cx) < 1.8

    def miss(t):
        dx, dy = ix[q] - t[0], iy[q] - t[1]
        return t[2] * np.exp(-(t[3] * dx**2 + t[4] * dy**2 + t[5] * dx * dy)) - im[q] / im[cy, cx]

    t = least_squares(miss, [cx, cy, 1, 0.3, 0.3, 0]).x
    pa = np.radians(h["PA_APER"])
    east, north = Y * np.sin(pa) + X * np.cos(pa), Y * np.cos(pa) - X * np.sin(pa)
    out = []
    for a, b in BINS:
        k = (w >= a) & (w < b)
        if a < w[0] - 0.02 or b > w[-1] + 0.12 or k.sum() < 3:
            out.append(np.full(X.shape, np.nan))
            continue
        d = z[k]
        m = np.nanmedian(d, 0)
        d = np.where(abs(d - m) > 5 * 1.4826 * np.nanmedian(abs(d - m), 0), np.nan, d)
        out.append(map_coordinates(fill(np.nanmean(d, 0)), [t[1] + north / px, t[0] - east / px], order=3, mode="nearest"))
    return os.path.basename(fn)[:13], h["PA_APER"], np.array(out)


def unit(im):
    return im / im[RR < 0.1].mean()


def glare(target, refs):
    q, fits_ = RR < 0.15, []
    for r in refs:
        model = lambda p: p[0] * shift(r, (p[2] / STEP, p[1] / STEP), order=3, mode="nearest")
        p = least_squares(lambda p: (model(p) - target)[q], [1, 0, 0], diff_step=1e-3).x
        fits_.append((np.mean((model(p) - target)[q] ** 2), model(p)))
    fits_.sort(key=lambda f: f[0])
    return np.median([f[1] for f in fits_[:12]], 0)


def light(im, r, t):
    return im[np.hypot(X - r * np.sin(t), Y - r * np.cos(t)) < 0.095].mean()


def distance(res, r, t):
    """Distance of the leftover light from the object: a round Gaussian fitted near the expected place."""
    x0, y0 = r * np.sin(t), r * np.cos(t)
    q = np.hypot(X - x0, Y - y0) < 0.13
    p = least_squares(lambda p: (p[0] * np.exp(-((X - p[1]) ** 2 + (Y - p[2]) ** 2) / 2 / p[3] ** 2) - res)[q], [0.1, x0, y0, 0.07]).x
    return np.hypot(p[1], p[2])


def measure(job):
    year, k, target, exposures, refs, r, t = job
    refs = [x for x in refs if np.isfinite(x).all()]
    if not np.isfinite(target).all() or not refs:
        return None
    ratio = lambda im: (lambda u: light(u - glare(u, refs), r, t) / u[RR < 0.095].mean())(unit(im))
    u = unit(target)
    each = [ratio(e) for e in exposures]
    left = []
    if len(refs) > 2:  # the same place beside each comparison object, measured the same way
        for i, x in enumerate(refs):
            left.append(light(x - glare(x, refs[:i] + refs[i + 1 :]), r, t) / x[RR < 0.095].mean())
    return [year, *BINS[k], ratio(target), np.std(each, ddof=1) / 2, distance(u - glare(u, refs), r, t),
            *(np.quantile(left, [0.05, 0.95]) if left else ("", "")), len(refs)]


if __name__ == "__main__":
    table = csv.DictReader(open("../../measurements/known-moons-test.csv"))
    none = {r["visit"] for r in table if r["kind"] == "no known moon" and r["exposures"] == "4"} - set(SPOILED)
    groups = {"2022": none, "2024": {"jw04627004001", "jw04627005001"}}
    want = set().union(*groups.values()) | {v[0] for v in NT33.values()}
    files = sorted(f for f in glob.glob("../../search/data/jw*_nrs1_s3d.fits") if os.path.basename(f)[:13] in want)
    with ProcessPoolExecutor(6) as ex:
        cubes, angle = collections.defaultdict(list), {}
        for visit, pa, im in ex.map(load, files):
            cubes[visit].append(im)
            angle[visit] = pa
        jobs = []
        for year, (visit, r, pa) in NT33.items():
            t = np.radians(pa - angle[visit])
            for k in range(len(BINS)):
                refs = [unit(np.nanmean([e[k] for e in cubes[v]], 0)) for v in sorted(groups[year])]
                jobs.append((year, k, np.nanmean([e[k] for e in cubes[visit]], 0), [e[k] for e in cubes[visit]], refs, r, t))
        rows = [r for r in ex.map(measure, jobs) if r]
    with open("spectrum.csv", "w") as f:
        w = csv.writer(f)
        w.writerow("visit wave_low wave_high spot_over_NT33 error_from_4_exposures distance_arcsec comparison_5pct comparison_95pct comparison_objects".split())
        w.writerows([[f"{v:.4f}" if isinstance(v, float) and i > 2 else v for i, v in enumerate(r)] for r in rows])
    print(open("spectrum.csv").read())
