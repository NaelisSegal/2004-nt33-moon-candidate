"""One row per visit: do the exposures agree on a direction, and does it match the orbit?

Rule, fixed on 21 December 2026 after the first 17 objects and before the rest were run:
  pass   = NT33 window, 4 exposures, every direction within 10 degrees of their mean
  strict = pass, and no exposure's separation within 0.03" of the window's inner edge
Writes ../../measurements/known-moons-test.csv
"""
import collections, csv, json
import numpy as np

# Listed as multiple (or ringed) in Johnston's archive, or the candidate itself. Everything else counts as "no known moon".
KNOWN = {"SALACIA", "2002UX25", "1999RZ253", "2003MW12", "2007UK126", "1999TC36", "2001QY297", "MORS-SOMNUS", "TYPHON", "HUYA",
         "SILA-NUMAN", "QUAOAR", "2007OR10", "1995TL8", "2004PF115", "2002TC302", "2013XZ8", "CHARIKLO",
         "2005EF298", "2002MS4"}  # these two are listed there by name (|=Kagara and !Haunu, Mani); added 22 December 2026
SPOILED = {"jw02418033001": "bright stripe across the image; the fit locked onto the stripe"}
pred = {r["manifest_name"]: r for r in csv.DictReader(open("predictions.csv")) if "mirror" not in r["object"]}
lempo = json.load(open("lempo_prediction.json"))
pred["1999TC36"] = dict(sep_arcsec=f"{lempo['sep_arcsec']:.3f}", PA_deg=f"{lempo['PA_deg']:.1f}", visible_brightness_ratio="0.131")


def spread(pa):
    a = np.radians(pa)
    m = np.arctan2(np.sin(a).mean(), np.cos(a).mean())
    return np.degrees(m) % 360, np.degrees(np.abs(np.angle(np.exp(1j * (a - m))))).max()


visits = collections.OrderedDict()
for r in csv.DictReader(open("fits.csv")):
    visits.setdefault((r["object"], r["exposure"][:13]), []).append([float(r[k]) for k in ("sep_arcsec", "PA_deg", "flux_ratio")])
rows, count = [], collections.Counter()
for (obj, visit), R in visits.items():
    R = np.array(R)
    kind = "candidate" if obj == "2004NT33" else "known moon or partner" if obj in KNOWN else "no known moon"
    p = pred.get(obj, {})
    if not np.isfinite(R).all():
        rows.append([obj, visit, kind, len(R)] + [""] * 9 + ["fit failed"])
        continue
    mean, sp = spread(R[:, 1])
    ok = len(R) == 4 and sp <= 10
    strict = ok and (R[:, 0] >= 0.225).all()
    note = SPOILED.get(visit, "")
    if kind == "no known moon" and len(R) == 4:
        count["visits"] += 1
        count["pass"] += ok
        count["strict"] += strict
        count["strict, spoiled image set aside"] += strict and not note
    rows.append([obj, visit, kind, len(R), p.get("sep_arcsec", ""), p.get("PA_deg", ""), p.get("visible_brightness_ratio", ""),
                 " ".join(f"{v:.0f}" for v in R[:, 1]), f"{mean:.1f}", f"{sp:.1f}", f"{R[:,0].min():.3f}-{R[:,0].max():.3f}",
                 f"{R[:,2].min():.3f}-{R[:,2].max():.3f}", "strict" if strict else "pass" if ok else "no" if len(R) == 4 else "not applied", note])
order = {"candidate": 0, "known moon or partner": 1, "no known moon": 2}
rows.sort(key=lambda r: (order[r[2]], r[0], r[1]))
with open("../../measurements/known-moons-test.csv", "w") as f:
    w = csv.writer(f)
    w.writerow("object visit kind exposures orbit_sep_arcsec orbit_PA_deg orbit_brightness_ratio fit_PA_each_exposure_deg fit_PA_mean_deg "
               "fit_PA_max_deviation_deg fit_sep_range_arcsec fit_flux_ratio_range direction_rule note".split())
    w.writerows(rows)
print(dict(count))
for r in rows:
    if r[2] != "no known moon" or r[12] in ("pass", "strict"):
        print(" | ".join(str(x) for x in r))
