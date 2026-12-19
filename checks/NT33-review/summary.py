from readcube import *
import csv
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import SkyCoord


def summarize():
    rows = list(csv.DictReader(open("detector_fits.csv")))
    ep = Table.read("horizons.ecsv")
    with open("NT33-positions.csv", "w") as f:
        writer = csv.writer(f)
        writer.writerow(
            "UTC_midpoint program observation dither wavelength_um separation_arcsec PA_deg_E_of_N flux_ratio east_arcsec north_arcsec PA_aperture_deg target_motion_from_first_arcsec JWST_distance_au projected_km cal_product".split()
        )
        for pg in ["jw02418", "jw04627"]:
            for i, fn in enumerate(sorted(glob.glob(pg + "*nrs1_s3d.fits"))):
                h = fits.getheader(fn, 1)
                p = fits.getheader(fn)
                cal = fn.replace("_s3d", "_cal")
                r = next(row for row in rows if row["cal_file"].endswith(cal))
                time = Time(h["MJD-AVG"], format="mjd", scale="utc")
                delta = float(ep["delta"][np.argmin(abs(ep["datetime_jd"] - time.jd))])
                c = SkyCoord(h["MT_RA"], h["MT_DEC"], unit="deg")
                if not i:
                    first = c
                writer.writerow(
                    [
                        time.isot,
                        p["PROGRAM"],
                        p["OBSERVTN"],
                        p["EXPOSURE"],
                        r["wave_low"] + "-" + r["wave_high"],
                        *[
                            round(float(r[k]), 4)
                            for k in [
                                "sep_arcsec",
                                "PA_deg",
                                "flux_ratio",
                                "east_arcsec",
                                "north_arcsec",
                            ]
                        ],
                        round(h["PA_APER"], 4),
                        round(first.separation(c).arcsec, 4),
                        round(delta, 5),
                        round(
                            delta * 149597870.7 * float(r["sep_arcsec"]) / 206264.806
                        ),
                        cal,
                    ]
                )


if __name__ == "__main__":
    summarize()
