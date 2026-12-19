from fitting import *
import csv
from scipy.ndimage import shift


def run():
    out = open("injections.csv", "w")
    writer = csv.writer(out)
    writer.writerow(
        "file target grating injected_sep injected_PA injected_flux fitted_sep fitted_PA fitted_flux PA_error".split()
    )
    for fn in sorted(glob.glob("ref/*.fits")):
        w, z, h, p = read(fn)
        prism = w.min() < 1
        a, b, rad, pa = (
            (0.85, 2.45, 2.54, 184.37) if prism else (3.35, 4.35, 2.24, 20.57)
        )
        image = band(w, z, a, b)
        y, x = peak(image)
        yy, xx = np.indices(image.shape)
        template = np.where(np.hypot(yy - y, xx - x) < 6, np.nan_to_num(image), 0.0)
        for theta in np.arange(0, 360, 45):
            deg = (theta + pa + h["PA_APER"] - (202.955 if prism else 225.781)) % 360
            angle = np.deg2rad(deg)
            new = image + 0.1 * shift(
                template, (rad * np.cos(angle), -rad * np.sin(angle)), order=3
            )
            q = fitimage(new)[2]
            rs, rpa, rflux = report(q)[:3]
            error = (rpa - deg + 180) % 360 - 180
            writer.writerow(
                [
                    fn,
                    p["TARGPROP"],
                    p["GRATING"],
                    rad * 0.1,
                    deg,
                    0.1,
                    rs,
                    rpa,
                    rflux,
                    error,
                ]
            )
        print(fn, flush=True)
    out.close()
    from astropy.table import Table

    t = Table.read("injections.csv")
    for gr in ("PRISM", "G395M"):
        g = t[t["grating"] == gr]
        print(gr, len(g))
        for metric in (
            g["fitted_sep"] - g["injected_sep"],
            g["PA_error"],
            g["fitted_flux"],
        ):
            print(np.round(np.percentile(metric, [0, 16, 50, 84, 100]), 4))


if __name__ == "__main__":
    run()
