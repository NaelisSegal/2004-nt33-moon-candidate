"""Draws ../../images/nt33-ice-band.png from spectrum.csv."""
import csv
import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, SOFT, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e4e4e4"
rows = list(csv.DictReader(open("spectrum.csv")))
get = lambda year, key: np.array([float(r[key]) for r in rows if r["visit"] == year])
mid = lambda year: (get(year, "wave_low") + get(year, "wave_high")) / 2
plt.rcParams["font.family"] = ["Helvetica", "Arial", "DejaVu Sans"]
fig = plt.figure(figsize=(11, 6.6), facecolor="white")
fig.text(0.05, 0.93, "Is the spot just a reflection of 2004 NT33?", fontsize=20, weight="bold", color=INK)
fig.text(0.05, 0.88, "A reflection would dim along with NT33 where water ice absorbs light. The spot dims much less, in both years.", fontsize=11.5, color=INK)
a, b = fig.add_axes([0.075, 0.13, 0.4, 0.58]), fig.add_axes([0.565, 0.13, 0.4, 0.58])
for ax, title in ((a, "Spot's brightness compared with NT33"), (b, "Distance from NT33")):
    ax.axvspan(2.8, 3.1, color="#eef2f6", lw=0, zorder=0)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#bbbbbb")
    ax.tick_params(length=0, labelsize=10, labelcolor=SOFT)
    ax.set_xlim(0.8, 5.25)
    ax.set_xlabel("Wavelength (µm)", fontsize=10.5, color=SOFT)
    ax.set_title(title, loc="left", fontsize=13, weight="bold", color=INK, pad=34)
c = [r for r in rows if r["comparison_5pct"]]
x = [(float(r["wave_low"]) + float(r["wave_high"])) / 2 for r in c]
a.fill_between(x, [100 * float(r["comparison_5pct"]) for r in c], [100 * float(r["comparison_95pct"]) for r in c], color="#dddddd", lw=0, zorder=1)
a.text(1.0, 4.9, "same place beside 46 other objects (middle 90%)", fontsize=9.5, color=SOFT)
for year, col, mark in (("2022", BLUE, "o"), ("2024", ORANGE, "s")):
    a.errorbar(mid(year), 100 * get(year, "spot_over_NT33"), 100 * get(year, "error_from_4_exposures"), color=col, lw=1.8, marker=mark, ms=6.5, mec="white", mew=1, elinewidth=1.2, zorder=3, label=year)
    b.plot(mid(year), get(year, "distance_arcsec"), color=col, lw=1.8, marker=mark, ms=6.5, mec="white", mew=1, zorder=3, label=year)
a.set_ylim(-6, 32); a.set_yticks([0, 10, 20, 30], ["0%", "10%", "20%", "30%"])
a.text(2.76, 30.3, "ice band", ha="right", va="center", fontsize=9.5, color=SOFT)
w = np.array([0.8, 5.2])
b.plot(w, 0.25 * w / 3.85, color=SOFT, lw=1.3, ls=(0, (5, 4)), zorder=2)
b.text(1.75, 0.075, "how a glare pattern would grow", fontsize=9.5, color=SOFT)
b.set_ylim(0, 0.36); b.set_yticks([0, 0.1, 0.2, 0.3], ["0″", "0.1″", "0.2″", "0.3″"])
for ax in (a, b):
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, frameon=False, fontsize=10.5, labelcolor=INK, handlelength=1.6, columnspacing=1.6)
fig.savefig("../../images/nt33-ice-band.png", dpi=130)
