import numpy as np
from scipy.stats import binned_statistic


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
