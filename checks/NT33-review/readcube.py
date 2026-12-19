import glob, numpy as np, os, warnings
from astropy.io import fits

warnings.filterwarnings("ignore", category=RuntimeWarning)


def read(fn):
    with fits.open(fn, memmap=False) as f:
        h = f[1].header
        p = f[0].header
        z = f[1].data.copy()
        z[f["DQ"].data & 1 > 0] = np.nan
        wave = (
            f["WCS-TABLE"].data[0][0].ravel()
            if "WCS-TABLE" in f
            else h["CRVAL3"] + np.arange(len(z)) * h["CDELT3"]
        )
    return wave, z, h, p


def band(w, z, a, b):
    d = z[(w >= a) & (w < b)]
    d = d - np.nanmedian(d, axis=(1, 2))[:, None, None]
    m = np.nanmedian(d, axis=0)
    s = np.nanmedian(abs(d - m), axis=0) * 1.4826
    d[abs(d - m) > 5 * s] = np.nan
    r = np.nanmean(d, axis=0)
    r[np.sum(np.isfinite(d), axis=0) < 0.5 * len(d)] = np.nan
    return r


def peak(r):
    y, x = np.indices(r.shape)
    return np.unravel_index(
        np.nanargmax(np.where(np.hypot(y - y.mean(), x - x.mean()) < 10, r, np.nan)),
        r.shape,
    )


