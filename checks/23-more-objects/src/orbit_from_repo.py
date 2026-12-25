"""Where a known moon should be on the sky, from its published orbit.

Offsets are moon minus main body: dx east (RA times cos Dec), dy north, in arcsec.
orbits.json holds the published elements (angles in J2000 equatorial coordinates),
their sources, and the Hubble positions used here to check this code.
Run: python3 orbit.py   (reads eph.json, writes predictions.csv)
"""
import csv, json
import numpy as np

AU = 149597870.7  # km
C = 299792.458 * 86400  # km per day


def predict(el, jd, ra, dec, dist):
    t = jd - dist * AU / C  # light time
    M = np.radians(el["eps"] - el["w"]) + 2 * np.pi / el["P"] * (t - el["epoch"])
    E = M
    for _ in range(60):
        E = E - (E - el["e"] * np.sin(E) - M) / (1 - el["e"] * np.cos(E))
    xp = el["a"] * (np.cos(E) - el["e"])
    yp = el["a"] * np.sqrt(1 - el["e"] ** 2) * np.sin(E)
    Om, inc, w = np.radians([el["Om"], el["i"], el["w"] - el["Om"]])
    cw, sw, cO, sO, ci, si = np.cos(w), np.sin(w), np.cos(Om), np.sin(Om), np.cos(inc), np.sin(inc)
    r = np.array(
        [
            (cO * cw - sO * sw * ci) * xp + (-cO * sw - sO * cw * ci) * yp,
            (sO * cw + cO * sw * ci) * xp + (-sO * sw + cO * cw * ci) * yp,
            sw * si * xp + cw * si * yp,
        ]
    )
    a, d = np.radians(ra), np.radians(dec)
    east = np.array([-np.sin(a), np.cos(a), 0])
    north = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    k = 206264.806 / (dist * AU)
    return r @ east * k, r @ north * k


def main():
    orbits = json.load(open("orbits.json"))
    eph = json.load(open("eph.json"))
    rows = []
    for name, o in orbits.items():
        el = o["elements"]
        miss = [
            np.hypot(*(np.array(predict(el, h["jd"], h["ra"], h["dec"], h["dist_au"])) - [h["dx"], h["dy"]]))
            for h in o["hubble_positions"]
        ]
        check = f'{len(miss)} Hubble positions, median miss {np.median(miss):.3f}"' if miss else "no positions to check against"
        e = next(v for k, v in eph.items() if k.startswith(o["manifest_name"] + "|"))
        # how far the orbit phase can have drifted since the epoch
        dph = o["sigma_eps"] + 360 * (e["jd"] - el["epoch"]) / el["P"] ** 2 * o["sigma_P"]
        dx, dy = predict(el, e["jd"], e["ra"], e["dec"], e["delta"])
        alt = [predict({**el, "eps": el["eps"] + s * dph}, e["jd"], e["ra"], e["dec"], e["delta"]) for s in (-1, 1)]
        unc = max(np.hypot(a[0] - dx, a[1] - dy) for a in alt)
        sep, pa = np.hypot(dx, dy), np.degrees(np.arctan2(dx, dy)) % 360
        ratio = 10 ** (-0.4 * o["delta_mag"])
        print(f'{name:24s} {sep:.2f}" PA {pa:5.1f} (+-{unc:.2f}" from phase drift of {dph:.1f} deg), {100*ratio:.0f}% as bright | code check: {check}')
        rows.append([name, o["manifest_name"], f"{e['jd']:.4f}", f"{sep:.3f}", f"{pa:.1f}", f"{dx:.3f}", f"{dy:.3f}", f"{unc:.3f}", f"{ratio:.3f}"])
    with open("predictions.csv", "w") as f:
        w = csv.writer(f)
        w.writerow("object manifest_name JD sep_arcsec PA_deg east_arcsec north_arcsec phase_uncertainty_arcsec visible_brightness_ratio".split())
        w.writerows(rows)


if __name__ == "__main__":
    main()
