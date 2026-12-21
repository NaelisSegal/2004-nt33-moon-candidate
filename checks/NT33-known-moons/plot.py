"""Picture for the front page: the direction the fit finds in each exposure, against the orbit's prediction.
Writes ../../images/nt33-known-moons-test.png"""
import csv
import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

FOUND, ORBIT, INK, SOFT, RING = "#257de0", "#f47230", "#191919", "#666666", "#d9d9d9"
rows = {r["visit"]: r for r in csv.DictReader(open("../../measurements/known-moons-test.csv"))}
TOP = [("jw02418006001", "Lempo", "known moon, 13% as bright"), ("jw02418007001", "2002 UX25", "known moon, 10% as bright"),
       ("jw01191016001", "Salacia", "known moon, 11% as bright\n(only 2 exposures)"), ("jw02418056001", "Borasisi", "known partner, 66% as bright\n(one exposure swaps the two)"),
       ("jw02418124001", "2004 NT33", "the possible moon")]
BOTTOM = ["jw02418001001", "jw02418009001", "jw02418011001", "jw02418012001", "jw02418013001", "jw02418022001", "jw02418025001",
          "jw02418027001", "jw02418032001", "jw02418116001"]
plt.rcParams["font.family"] = ["Helvetica", "Arial", "DejaVu Sans"]
fig = plt.figure(figsize=(11, 9.4), facecolor="white")


def dial(ax, r, name, sub, big):
    t = np.linspace(0, 2 * np.pi, 200)
    ax.plot(np.sin(t), np.cos(t), color=RING, lw=1)
    ax.plot(0, 0, "o", color=INK, ms=3.5)
    for k, pa in enumerate(float(v) for v in r["fit_PA_each_exposure_deg"].split()):
        rad, a = 0.62 + 0.125 * k, np.radians(pa)
        ax.plot([0, -rad * np.sin(a)], [0, rad * np.cos(a)], color=FOUND, lw=1.6, solid_capstyle="round", zorder=3)
        ax.plot(-rad * np.sin(a), rad * np.cos(a), "o", color=FOUND, ms=8.5 if big else 7, mec="white", mew=1.4, zorder=4)
    if r["orbit_PA_deg"]:
        a = np.radians(float(r["orbit_PA_deg"]))
        ax.plot(-1.2 * np.sin(a), 1.2 * np.cos(a), marker=(3, 0, np.degrees(a) + 180), color=ORBIT, ms=13, mec="white", mew=1.2, zorder=5, clip_on=False)
    ax.text(0, 1.1, "N", ha="center", va="bottom", fontsize=8.5, color=SOFT)
    ax.text(-1.1, 0, "E", ha="right", va="center", fontsize=8.5, color=SOFT)
    ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.45, 1.45); ax.set_aspect("equal"); ax.axis("off")
    ax.text(0, -1.5, name, ha="center", va="top", fontsize=13 if big else 10.5, weight="bold" if big else "normal", color=INK)
    if sub:
        ax.text(0, -1.86, sub, ha="center", va="top", fontsize=9.5, color=SOFT, linespacing=1.3)


for i, (v, name, sub) in enumerate(TOP):
    ax = fig.add_axes([0.035 + 0.19 * i + (0.025 if i == 4 else 0), 0.575, 0.165, 0.165 * 11 / 9.4])
    dial(ax, rows[v], name, sub, True)
for i, v in enumerate(BOTTOM):
    r = rows[v]
    ax = fig.add_axes([0.05 + 0.19 * (i % 5), 0.235 - 0.19 * (i // 5), 0.115, 0.115 * 11 / 9.4])
    o = r["object"]
    dial(ax, r, o[:4] + " " + o[4:], "passed the rule by chance" if v == "jw02418116001" else "", False)
fig.text(0.035, 0.955, "Does the method find moons that are already known?", fontsize=20, weight="bold", color=INK)
fig.text(0.035, 0.915, "Each blue dot is one Webb exposure: the direction in which the fit puts a second source beside the object.", fontsize=11.5, color=INK)
fig.text(0.035, 0.885, "A real companion gets the same direction every time. With no companion the direction jumps around.", fontsize=11.5, color=INK)
lx = fig.add_axes([0.035, 0.825, 0.9, 0.04]); lx.axis("off"); lx.set_xlim(0, 1); lx.set_ylim(0, 1)
lx.plot(0.012, 0.5, "o", color=FOUND, ms=8.5, mec="white", mew=1.4); lx.text(0.03, 0.5, "direction found in one exposure", va="center", fontsize=10.5, color=INK)
lx.plot(0.335, 0.5, marker=(3, 0, 180), color=ORBIT, ms=12, mec="white", mew=1.2); lx.text(0.353, 0.5, "where the published orbit puts the moon on that date", va="center", fontsize=10.5, color=INK)
fig.text(0.035, 0.79, "Known moons, and 2004 NT33", fontsize=13, weight="bold", color=INK)
fig.add_artist(plt.Line2D([0.805, 0.805], [0.50, 0.775], color=RING, lw=1))
fig.text(0.035, 0.435, "Objects with no known moon", fontsize=13, weight="bold", color=INK)
fig.text(0.035, 0.408, "The nine comparison objects from the earlier checks, plus the one object out of 51 that passed the same-direction rule by chance.", fontsize=10, color=SOFT)
fig.savefig("../../images/nt33-known-moons-test.png", dpi=130)
