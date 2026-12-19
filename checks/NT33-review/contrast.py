from apertures import *


def compute():
    rows = list(csv.DictReader(open("cube_fits.csv")))
    with open("contrast.csv", "w") as out, open("spectral_bins.csv", "w") as profile:
        wt, wp = map(csv.writer, [out, profile])
        for f in wt, wp:
            f.writerow(
                "product aperture_radius_arcsec wave_low wave_high primary candidate_side opposite_side median_ratio channels".split()
            )
        for fn in sorted(glob.glob("jw*.fits")):
            row = next(r for r in rows if r["product"] == fn)
            w, z, h, p = read(fn)
            x, y, e, n = [
                float(row[k])
                for k in ["primary_x", "primary_y", "east_arcsec", "north_arcsec"]
            ]
            for rad in [0.75, 0.95, 1.15]:
                main, cand, opp = check(w, z, x, y, e * 10, n * 10, rad)

                def store(writer, start, end):
                    pick = (w >= start) & (w < end) & np.isfinite(cand + opp + main)
                    if pick.sum() > 0:
                        writer.writerow(
                            [
                                fn,
                                rad / 10,
                                round(start, 3),
                                round(end, 3),
                                *[
                                    np.nanmedian(j[pick])
                                    for j in (main, cand, opp, (cand - opp) / main)
                                ],
                                pick.sum(),
                            ]
                        )

                for a, b in [(2.90, 3.05), (3.07, 3.13), (3.35, 3.7), (3.35, 4.35)]:
                    store(wt, a, b)
                if "-o" in fn and rad == 0.95:
                    for a in np.arange(2.9, 4.10, 0.05):
                        store(wp, a, a + 0.05)


if __name__ == "__main__":
    compute()
