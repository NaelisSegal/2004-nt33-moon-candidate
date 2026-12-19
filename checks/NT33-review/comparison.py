from apertures import *
from fitting import *


def run():
    rows = list(csv.DictReader(open("cube_fits.csv")))
    with open("aperture_checks.csv", "w") as out:
        writer = csv.writer(out)
        writer.writerow(
            "product target low high radius_arcsec detector_PA aperture_at_NT33_angle max_absolute_over_angles".split()
        )
        for fn in sorted(glob.glob("jw*-o*.fits") + glob.glob("ref/*.fits")):
            w, z, h, p = read(fn)
            name = p["TARGPROP"]
            row = next(r for r in rows if r["product"] == fn)
            x, y = [float(row[k]) for k in ["primary_x", "primary_y"]]
            isprism = w.min() < 1
            ref = next(
                r
                for r in rows
                if r["product"].startswith("jw02418-o" if isprism else "jw04627-o")
            )
            rad = float(ref["sep_arcsec"]) * 10
            delta = (float(ref["PA_deg"]) - float(ref["aperture_PA"])) % 360
            ang = np.deg2rad(np.arange(0, 360, 5) + h["PA_APER"] + delta)
            # Fractional aperture area in 25 x 25 subsamples per spaxel.
            iy, ix = np.indices(z.shape[1:])
            mask = np.hypot(ix - x, iy - y) < 4
            grid = np.arange(25) / 25 - 0.48
            sy, sx = np.meshgrid(grid, grid)
            ee = x - ix[mask, None] - sx.ravel()
            nn = iy[mask, None] + sy.ravel() - y
            wt = np.stack(
                [
                    np.mean(
                        (ee - rad * np.sin(t)) ** 2 + (nn - rad * np.cos(t)) ** 2
                        < 0.95**2,
                        axis=1,
                    )
                    for t in ang
                ]
            )
            primary = np.mean(ee**2 + nn**2 < 0.95**2, axis=1)
            for a, b in ([(0.85, 2.45)] if isprism else []) + [
                (2.9, 3.05),
                (3.35, 4.35),
            ]:
                im = band(w, z, a, b)
                z0 = im[mask]
                flux = wt @ z0
                ratio = (flux - np.roll(flux, 36)) / (primary @ z0)
                writer.writerow(
                    [fn, name, a, b, rad * 0.1, delta, ratio[0], np.max(abs(ratio))]
                )
                print(name, a, round(ratio[0], 3), round(np.max(abs(ratio)), 3))


if __name__ == "__main__":
    run()
