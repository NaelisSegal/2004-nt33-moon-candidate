import glob, os
from stdatamodels.jwst import datamodels
from jwst.assign_wcs import nirspec
import numpy as np
from gwcs.wcstools import grid_from_bounding_box
from astropy.io import fits


def extract(fn):
    out = fn.replace("_cal.fits", ".npz")
    if os.path.exists(out):
        return
    with datamodels.open(fn) as m:
        pa = np.deg2rad(fits.getheader(fn, 1)["PA_APER"])
        data = []
        for n in range(30):
            wc = nirspec.nrs_wcs_set_input(m, n)
            x, y = grid_from_bounding_box(wc.bounding_box)
            ra, de, w = wc(x, y)
            ok = (
                np.isfinite(w)
                & (w > 0.62)
                & (w < 5.28)
                & (x >= 0)
                & (x < 2048)
                & (y >= 0)
                & (y < 2048)
            )
            if not ok.any():
                continue
            east = (
                (ra[ok] - m.meta.target.ra)
                * np.cos(np.deg2rad(m.meta.target.dec))
                * 36000
            )
            north = (de[ok] - m.meta.target.dec) * 36000
            u = east * np.cos(pa) - north * np.sin(pa)
            v = east * np.sin(pa) + north * np.cos(pa)
            s = m.data[y[ok].astype(int), x[ok].astype(int)]
            data.append(
                np.array([east, north, u, v, w[ok], s, x[ok], y[ok], n + 0 * s])
            )
        d = np.hstack(data)
        d = d[:, np.isfinite(d[5])]
        np.savez_compressed(out, d=d, pa=pa)
        print(fn, d.shape, flush=True)


if __name__ == "__main__":
    for fn in sorted(glob.glob("det/*cal.fits")):
        extract(fn)
