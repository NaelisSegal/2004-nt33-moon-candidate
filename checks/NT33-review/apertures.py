from readcube import *
import csv
from scipy.stats import binned_statistic


def ap(x, y, rad, shape):
    yy, xx = np.indices(shape)
    s = np.zeros(shape)
    offsets = (np.arange(25) + 0.5) / 25 - 0.5
    for oy in offsets:
        for ox in offsets:
            s += (xx + ox - x) ** 2 + (yy + oy - y) ** 2 < rad**2
    return s / 625.0


def check(w, z, x, y, e, n, rad=0.95):
    weights = [
        ap(x + dx, y + dy, rad, z.shape[1:]) for dx, dy in [(0, 0), (-e, n), (e, -n)]
    ]
    sky = np.nanmedian(z, axis=(1, 2))

    def extract(k):
        flux = np.nansum(z * k, axis=(1, 2)) - np.sum(k) * sky
        flux[np.sum(k * np.isfinite(z), axis=(1, 2)) < 0.94 * np.sum(k)] = np.nan
        return flux

    main, comp, anti = map(extract, weights)
    return main, comp, anti
