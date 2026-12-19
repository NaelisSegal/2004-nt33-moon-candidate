from fitting import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Circle
from astropy.table import Table

ink = "#142539"
note = "#455b71"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.labelcolor": note,
        "text.color": ink,
        "xtick.color": note,
        "ytick.color": note,
        "axes.edgecolor": "#afbecd",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
    }
)
fig = plt.figure(figsize=(12, 11.6), facecolor="white")


def label(x, y, msg, size=11, c=ink, weight="normal", **kwargs):
    fig.text(x, y, msg, fontsize=size, color=c, fontweight=weight, **kwargs)


label(0.045, 0.955, "A candidate satellite of (444030) 2004 NT33", 23, weight="bold")
label(
    0.045,
    0.926,
    "JWST  /  NIRSpec IFU      •      North up, east left      •      Each panel spans 1.1″ at 0.10″ per pixel",
    12,
    note,
)
cols = [0.255, 0.492, 0.729]
width = 0.214
for x, l in zip(cols, ["Observed light", "One-source residual", "Two-source residual"]):
    label(x + width / 2, 0.883, l, 12, weight="bold", ha="center")
colors = ["#b44c09", "#006d85"]
for i, fn in enumerate(sorted(glob.glob("jw*-o*.fits"))):
    w, z, h, p = read(fn)
    a, b = [(0.85, 2.45), (3.35, 4.35)][i]
    im = band(w, z, a, b)
    (x, y), one, two, c, f = fitimage(im)
    s, pa, ratio, de, dn = report(two)
    yy, xx = np.indices(im.shape)
    e = x - xx
    n = yy - y
    obs = im / im[y, x]
    imglist = [obs, obs - model(e, n, one), obs - model(e, n, two)]
    y0 = [0.645, 0.405][i]
    mid = y0 + width * 12 / 11.6 / 2
    label(0.045, mid + 0.053, ["06 Dec 2022", "07 Nov 2024"][i], 15, colors[i], "bold")
    label(
        0.045,
        mid + 0.027,
        ["2418 / 124   ·   PRISM", "4627 / 002   ·   G395M"][i],
        10.8,
        note,
    )
    label(0.045, mid + 0.004, f"{a:.2f}–{b:.2f} µm", 11, note)
    label(0.045, mid - 0.038, f"{s:.3f}″  at  {pa:.0f}°", 14, weight="bold")
    label(0.045, mid - 0.062, f"{ratio:.0%} of primary flux", 11, note)
    for j, img in enumerate(imglist):
        ax = fig.add_axes([cols[j], y0, width, width * 12 / 11.6])
        extent = [
            (x - two[0] + 0.5) * 0.1,
            (x - two[0] - img.shape[1] + 0.5) * 0.1,
            (-y - two[1] - 0.5) * 0.1,
            (img.shape[0] - y - two[1] - 0.5) * 0.1,
        ]
        if not j:
            raw = ax.imshow(
                img * 100,
                origin="lower",
                extent=extent,
                cmap="magma",
                norm=mpl.colors.PowerNorm(0.45, vmin=0, vmax=100),
                interpolation="nearest",
            )
            ax.plot(
                [0.475, 0.275],
                [-0.463, -0.463],
                lw=2,
                color="white",
                solid_capstyle="butt",
            )
            ax.text(0.375, -0.43, "0.2″", ha="center", color="white", fontsize=10)
        else:
            resid = ax.imshow(
                img * 100,
                origin="lower",
                extent=extent,
                cmap="RdBu_r",
                vmin=-13,
                vmax=13,
                interpolation="nearest",
            )
            ax.scatter(0, 0, marker="+", s=90, linewidths=1.3, c=ink)
            ax.add_patch(Circle((de, dn), 0.139, fc="none", ec=ink, lw=1.15, ls="--"))
        ax.set_xlim(0.55, -0.55)
        ax.set_ylim(-0.55, 0.55)
        ax.set_axis_off()
for l, r, mp, ticks in [
    (0.261, 0.202, raw, [0, 10, 40, 100]),
    (0.505, 0.425, resid, [-13, -5, 0, 5, 13]),
]:
    ax = fig.add_axes([l, 0.383, r, 0.009])
    cb = fig.colorbar(mp, cax=ax, orientation="horizontal", ticks=ticks)
    cb.ax.tick_params(labelsize=9, length=2)
    cb.ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(xmax=100, decimals=0))
label(0.045, 0.377, "Fraction of peak light", 10.5, note)
label(
    0.045,
    0.334,
    "Dashed circles mark the fitted secondary. Crosses mark the primary. The residuals use the same color scale.",
    10.8,
    note,
)
label(
    0.045,
    0.287,
    "The contrast change near 3 µm repeats in both visits",
    15,
    weight="bold",
)
ax = fig.add_axes([0.116, 0.112, 0.824, 0.146])
ax.axvspan(2.9, 3.05, color="#e4eaf0", lw=0)
t = Table.read("spectral_bins.csv")
for i, fn in enumerate(sorted(glob.glob("jw*-o*.fits"))):
    r = t[t["product"] == fn]
    ax.plot(
        (r["wave_low"] + r["wave_high"]) / 2,
        r["median_ratio"] * 100,
        color=colors[i],
        marker=["o", "s"][i],
        ms=4.5,
        lw=1.7,
        label=["2022  PRISM", "2024  G395M"][i],
    )
ax.set(
    xlim=(2.9, 4.1),
    ylim=(0, 35),
    yticks=[0, 10, 20, 30],
    xticks=np.arange(2.9, 4.11, 0.1),
    ylabel="Excess / primary",
    xlabel="Wavelength (µm)",
)
ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(xmax=100, decimals=0))
ax.grid(axis="y", lw=0.6, color="#ced9e0")
ax.set_axisbelow(True)
ax.legend(frameon=False, ncol=2, loc="upper right", fontsize=10.5)
label(
    0.045,
    0.048,
    "For each channel, subtract the opposite aperture from the candidate aperture and divide by the primary aperture.",
    10.5,
    note,
)
label(
    0.045,
    0.029,
    "Aperture radius 0.095″. Points show medians in 0.05 µm bins. This contrast is approximate and includes PSF uncertainty.",
    10.5,
    note,
)
fig.savefig("NT33-evidence.png", dpi=185)
