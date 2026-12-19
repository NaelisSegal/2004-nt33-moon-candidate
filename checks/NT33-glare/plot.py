import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from astropy.table import Table

ink = "#102438"
note = "#425971"
red = "#b84805"
blue = "#006c80"
mpl.rcParams.update(
    {
        "font.size": 11,
        "axes.labelcolor": note,
        "axes.edgecolor": note,
        "text.color": ink,
        "xtick.color": note,
        "ytick.color": note,
    }
)
fig = plt.figure(figsize=(12, 10), facecolor="white")


def label(x, y, s, size=11, c=ink, b=False, **kwargs):
    fig.text(
        x, y, s, fontsize=size, color=c, fontweight="bold" if b else "normal", **kwargs
    )


label(
    0.043, 0.944, "Does the excess survive subtraction of measured glare?", 21, b=True
)
label(
    0.043,
    0.911,
    "2004 NT33    /    JWST NIRSpec IFU    •    Same band in both visits, 3.35–4.35 µm    •    North up, east left",
    12,
    note,
)
cols = [0.24, 0.483, 0.726]
width = 0.22
for x, title in zip(
    cols, ["Observed target", "Reference light pattern", "After subtraction"]
):
    label(x + width / 2, 0.86, title, 12, b=True, ha="center")
tab = Table.read("median_subtractions.csv")
for j, yr in enumerate((2022, 2024)):
    data = np.load(f"predictions/image_{yr}_3.35.npz")
    e = data["x"] * 0.1
    n = data["y"] * 0.1
    ext = (e[0, 0] + 0.05, e[0, -1] - 0.05, n[0, 0] - 0.05, n[-1, 0] + 0.05)
    y0 = [0.575, 0.29][j]
    sub = tab[(tab["epoch"] == yr) & (tab["wave_low"] == 3.35)]
    target = sub[sub["source"] == "2004NT33"][0]
    controls = sub[sub["source"] != "2004NT33"]
    label(
        0.043,
        y0 + 0.199,
        str(yr) + "   /   " + ["PRISM", "G395M"][j],
        14,
        [red, blue][j],
        True,
    )
    label(0.043, y0 + 0.168, f"{len(controls)} reference targets", 11, note)
    label(0.043, y0 + 0.11, f"{target['excess_at_angle']:.1%} excess", 15, b=True)
    label(0.043, y0 + 0.083, "at the candidate", 11, note)
    label(
        0.043,
        y0 + 0.041,
        f"{max(controls['max_abs_any_angle']):.1%} largest residual",
        11,
        note,
    )
    label(0.043, y0 + 0.018, "among comparisons", 11, note)
    for k, key in enumerate(("meas", "ref", "resid")):
        ax = fig.add_axes([cols[k], y0, width, 1.2 * width])
        if k == 2:
            im2 = ax.imshow(
                100 * data[key],
                origin="lower",
                extent=ext,
                interpolation="nearest",
                cmap="RdBu_r",
                vmin=-13,
                vmax=13,
            )
            d, pa = [(0.254, 184.37), (0.224, 20.57)][j]
            ax.scatter(0, 0, c=ink, marker="+", s=115, lw=1.5)
            ax.add_patch(
                Circle(
                    (d * np.sin(np.deg2rad(pa)), d * np.cos(np.deg2rad(pa))),
                    0.095,
                    ec=ink,
                    ls="--",
                    lw=1.4,
                    fc="none",
                )
            )
        else:
            im1 = ax.imshow(
                100 * data[key],
                origin="lower",
                extent=ext,
                interpolation="nearest",
                cmap="magma",
                norm=mpl.colors.PowerNorm(0.45, vmin=0, vmax=100),
            )
            if k == 0:
                ax.plot(
                    [0.45, 0.25],
                    [-0.45, -0.45],
                    color="white",
                    lw=2,
                    solid_capstyle="butt",
                )
                ax.text(0.35, -0.413, "0.2″", ha="center", color="white", fontsize=10)
        ax.set_xlim(0.55, -0.55)
        ax.set_ylim(-0.55, 0.55)
        ax.set_axis_off()
for l, w, im, ticks in [
    (0.25, 0.44, im1, [0, 10, 40, 100]),
    (0.742, 0.187, im2, [-13, 0, 13]),
]:
    ax = fig.add_axes([l, 0.266, w, 0.009])
    cb = fig.colorbar(
        im,
        cax=ax,
        orientation="horizontal",
        ticks=ticks,
        format=mpl.ticker.PercentFormatter(100, decimals=0),
    )
    cb.ax.tick_params(labelsize=9, length=2)
label(0.043, 0.26, "Pixel light / target peak", 10.7, note)
label(0.043, 0.19, "How to read the comparison", 13, b=True)
label(
    0.043,
    0.153,
    "Each reference was rotated to match the instrument and aligned using only the central 0.15″. The middle column",
    11.2,
    note,
)
label(
    0.043,
    0.127,
    "shows the median reference. The residual shows what remains when that pattern is subtracted from NT33.",
    11.2,
    note,
)
label(
    0.043,
    0.081,
    "The percentages at left compare the light in a 0.095″ aperture with the central aperture. For NT33, the dashed circle",
    11.2,
    note,
)
label(
    0.043,
    0.055,
    "marks the test aperture. For each comparison target, the aperture was moved around the same radius in 5° steps.",
    11.2,
    note,
)
fig.savefig("NT33-glare.png", dpi=175)
fig.savefig("preview.png", dpi=86)
