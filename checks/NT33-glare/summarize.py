from pathlib import Path
import numpy as np
from astropy.table import Table
import csv

with open("glare_summary.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(
        "epoch low high skew_RMSE point_RMSE halo125_RMSE halo150_RMSE halo200_RMSE point_better_skew_n point_better_halo150_n point_vs_skew_reduction point_vs_halo150_reduction free_width_low free_width_high point_median_PA point_median_separation".split()
    )
    for fn in sorted(Path("predictions").glob("*.csv")):
        t = Table.read(fn)

        def a(k, metric="rmse"):
            return t[t["model"] == k][metric].data

        def avg(k, metric="rmse"):
            return np.mean(a(k, metric))

        keys = ["skew", "compact", "halo1.25", "halo1.5", "halo2.0"]
        widths = a("free", "width_ratio")
        r = [
            t["epoch"][0],
            t["wave_low"][0],
            t["wave_high"][0],
            *[avg(k) for k in keys],
            sum(a("compact") < a("skew")),
            sum(a("compact") < a("halo1.5")),
            1 - avg("compact") / avg("skew"),
            1 - avg("compact") / avg("halo1.5"),
            min(widths),
            max(widths),
            np.median(a("compact", "PA")),
            np.median(a("compact", "separation")),
        ]
        w.writerow(r)
        print(
            fn,
            np.round(r[3:], 4),
            "MAE fractions",
            np.round([1 - avg("compact", "mae") / avg(k, "mae") for k in keys], 3),
        )
