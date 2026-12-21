"""Known moons against the spots listed by the 81-object search (needs ../../search/out/v2find.pkl from v2run.py).
The search works in x = west, y = north and ignores anything inside 0.25"."""
import csv, pickle
import numpy as np

SEARCH_NAME = {"2001QY297": "QY297", "MORS-SOMNUS": "MorsSomnus", "2002UX25": "2002UX25", "SALACIA": "SALACIA", "2007UK126": "2007UK126",
               "1999RZ253": "1999RZ253", "TYPHON": "TYPHON"}
found = {r[0]: r for r in pickle.load(open("../../search/out/v2find.pkl", "rb"))}
for p in csv.DictReader(open("predictions.csv")):
    if p["manifest_name"] not in SEARCH_NAME:
        continue
    spots = found[SEARCH_NAME[p["manifest_name"]]][2]
    east, north = float(p["east_arcsec"]), float(p["north_arcsec"])
    line = f'{p["object"]:12s} orbit: {float(p["sep_arcsec"]):.2f}" PA {float(p["PA_deg"]):5.1f} | search: '
    if spots:
        s = min(spots, key=lambda s: min(np.hypot(-s["x"] - east, s["y"] - north), np.hypot(s["x"] - east, -s["y"] - north)))
        line += f'{s["r"]:.2f}" PA {np.degrees(np.arctan2(-s["x"], s["y"])) % 360:5.1f}, {s["sn"]:.1f} sigma, {10 ** (-0.4 * s["dm"]) * 100:.0f}% as bright'
    else:
        line += "no spot listed"
    print(line)
