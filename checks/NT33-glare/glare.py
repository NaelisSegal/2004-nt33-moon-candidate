"""Leave-one-exposure-out test of asymmetric glare against a compact second peak."""

from detfit import detsample
import numpy as np
from scipy.optimize import least_squares
import glob, csv, sys
from pathlib import Path


def samples(epoch, band):
    a, b = band
    code = {2022: "jw02418", 2024: "jw04627"}[epoch]
    S = []
    for fn in sorted(glob.glob("binned/" + code + "*.npz")):
        with np.load(fn) as f:
            d = tuple(f[k] if f[k].size > 1 else f[k].item() for k in "uvwslaij")
        u, v, z, sl, pa, u0, v0 = detsample(d, a, b)
        S.append((u - u0, v - v0, z, sl, pa))
    assert len(S) == 4
    return S


def stack(S):
    return np.concatenate(
        [np.array([u, v, z, 0 * sl + i]) for i, (u, v, z, sl, pa) in enumerate(S)],
        axis=1,
    )


def skew(x, y, s):
    a, b, r, beta, k, l = s[:6]
    x = x / a
    y = y / b
    x = x / (1 + k * np.tanh(2 * x))
    y = y / (1 + l * np.tanh(2 * y))
    return (1 + (2 ** (1 / beta) - 1) * (x * x + y * y + 2 * r * x * y)) ** (-beta)


def pred(s, p, d):
    u, v, _, i = d
    x, y, A, sky = np.asarray(p).reshape(-1, 4)[i.astype(int)].T
    u = u - x
    v = v - y
    f = skew(u, v, s)
    if len(s) > 6:
        radius, ang, h = s[6:9]
        t = s[9] if len(s) > 9 else 1.0
        f += h * skew((u - radius * np.sin(ang)) / t, (v - radius * np.cos(ang)) / t, s)
    return A * f + sky


def solver(res, x, lb, ub, scale=0.012, steps=120):
    return least_squares(
        res,
        x,
        bounds=(lb, ub),
        loss="soft_l1",
        f_scale=scale,
        max_nfev=steps,
        ftol=2e-7,
        xtol=2e-7,
    )


pmin = [-0.6, -0.6, 0.3, -0.045]
pmax = [0.6, 0.6, 3.0, 0.045]
smin = [0.28, 0.28, -0.5, 1.15, -0.4, -0.4]
smax = [1.3, 1.3, 0.5, 15, 0.4, 0.4]


def train(S):
    n = len(S)
    d = stack(S)

    def solve(s, p, lo=smin, hi=smax):
        k = len(s)
        o = solver(
            lambda a: pred(a[:k], a[k:], d) - d[2],
            list(s) + list(p),
            lo + pmin * n,
            hi + pmax * n,
        )
        return (o.cost, o.x[:k], o.x[k:])

    base = solve([0.55, 0.68, 0, 3, 0, 0], [0, 0, 1, 0] * n)
    models = {"skew": base}
    c, s, p = base
    # Eight starting directions with no position angle fixed.
    low = smin + [0.05, -np.inf, 0.0]
    high = smax + [4.0, np.inf, 0.65]
    starts = np.arange(8) * np.pi / 4
    opts = [solve([*s, 2.5, theta, 0.09], p, low, high) for theta in starts]
    models["compact"] = min(opts, key=lambda a: a[0])
    # A separate halo with a freely moving center and a larger width.
    for k in (1.5, 1.25, 2.0, 0.45):
        lo = low + [k]
        hi = high + [5.0]
        first = solve(
            [*models["compact"][1], max(1.0, k)], models["compact"][2], lo, hi
        )
        alt = (
            [solve([*s, 1.8, t, 0.07, max(1.7, k)], p, lo, hi) for t in starts[::2]]
            if k == 1.5
            else []
        )
        if k != 1.5:
            _, s2, p2 = models["halo1.5"]
            alt.append(solve([*s2[:9], max(s2[9], k)], p2, lo, hi))
        models["free" if k == 0.45 else "halo" + str(k)] = min(
            [first, *alt], key=lambda a: a[0]
        )
    return models


def validate(item, models):
    d = stack([item])
    u, v, z, i = d
    # Same mask for all models. Use an estimated core from the initial pointing.
    r = np.hypot(u, v)
    use = (r < 1.5) | (r > 3.5)
    test = ~use
    out = {}
    for key, (cost, s, p) in models.items():
        fit = solver(lambda a: (pred(s, a, d) - z)[use], [0, 0, 1, 0], pmin, pmax)
        zh = pred(s, fit.x, d)
        diff = zh - z
        mse = np.mean(diff[test] ** 2)
        out[key] = (np.sqrt(mse), np.mean(abs(diff[test])), s, fit.x, zh)
    return out


def run(epoch, band):
    S = samples(epoch, band)
    rows = []
    for j in range(4):
        models = train([S[i] for i in range(4) if i != j])
        out = validate(S[j], models)
        u, v, z, sl, pa = S[j]
        np.savez(
            f"predictions/{epoch}_{band[0]}_{j + 1}.npz",
            u=u,
            v=v,
            z=z,
            sl=sl,
            cen=out["compact"][3],
            params=out["compact"][2],
            **{k: val[4] for k, val in out.items()},
        )
        for key, (rmse, mae, s, p, zh) in out.items():
            rad, ang, q = s[6:9] if len(s) > 6 else [np.nan] * 3
            width = s[9] if len(s) > 9 else 1.0 if len(s) == 9 else np.nan
            rows.append(
                [
                    epoch,
                    *band,
                    j + 1,
                    key,
                    rmse,
                    mae,
                    rad * 0.1,
                    np.degrees(ang + pa) % 360,
                    q,
                    width,
                    *s[:6],
                    *p,
                ]
            )
        print(
            epoch,
            band,
            j + 1,
            "errors in %",
            *[f"{k} {v[0] * 100:.3f}" for k, v in out.items()],
            "free model width",
            round(out["free"][2][9], 3),
            flush=True,
        )
    with open(f"predictions/{epoch}_{band[0]}.csv", "w") as f:
        w = csv.writer(f)
        w.writerow(
            "epoch wave_low wave_high held_out model rmse mae separation PA peak_ratio width_ratio xwidth ywidth rho beta xskew yskew center_u center_v amplitude sky".split()
        )
        w.writerows(rows)


if __name__ == "__main__":
    Path("predictions").mkdir(exist_ok=True)
    tests = [
        (2022, (0.85, 2.45)),
        (2024, (3.35, 4.35)),
        (2022, (3.35, 4.35)),
        (2022, (2.9, 3.05)),
        (2024, (2.9, 3.05)),
    ]
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(run, *arg) for arg in tests]
        for future in futures:
            future.result()
