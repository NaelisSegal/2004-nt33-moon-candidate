from detfit import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

ink = "#142539"
note = "#455b71"
red = "#ba4902"
blue = "#007486"
plt.rcParams.update(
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


def loadb(fn):
    with np.load(fn) as f:
        return tuple(f[k] if f[k].size > 1 else f[k].item() for k in "uvwslaij")


def draw():
    fig, axs = plt.subplots(2, 4, figsize=(14, 7.9))
    fig.subplots_adjust(
        left=0.08, right=0.978, bottom=0.196, top=0.78, hspace=0.65, wspace=0.25
    )
    fig.text(
        0.036,
        0.937,
        "The excess is present before cube reconstruction",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.036,
        0.89,
        "JWST / NIRSpec NRS1     •     Calibrated detector samples from the IFU slice nearest the fitted companion in each exposure",
        fontsize=12,
        color=note,
    )
    fig.legend(
        [
            Line2D([0], [0], c=ink, marker="o", ls=""),
            Line2D([0], [0], c=red, ls="--"),
            Line2D([0], [0], c=blue),
            Line2D([0], [0], c="#7c8e9e", ls=":"),
        ],
        [
            "Data, binned along slice",
            "One-source model",
            "Two-source model",
            "Fitted secondary position",
        ],
        loc="center",
        bbox_to_anchor=(0.51, 0.839),
        frameon=False,
        ncol=4,
    )
    for i, fn in enumerate(sorted(glob.glob("binned/*.npz"))):
        row, col = divmod(i, 4)
        ax = axs[row, col]
        d = loadb(fn)
        a, b = (0.85, 2.45) if row == 0 else (3.35, 4.35)
        u, v, z, sl, pa, _, _ = detsample(d, a, b)
        p, q, _, _, _ = detfit(d, a, b)
        du, dv = q[8] * np.sin(q[9]), q[8] * np.cos(q[9])
        ss = sl[np.argmin(abs(u - q[0] - du))]
        idx = sl == ss
        us = np.median(u[idx])
        grid = np.linspace(-4, 4, 320)
        ax.axvline(dv * 0.1, c="#7c8e9e", ls=":", lw=1.7)
        ax.axhline(0, c="#d0d9e0", lw=1)
        for k, c, ls in [(p, red, "--"), (q, blue, "-")]:
            ax.plot(
                grid * 0.1, model(us, grid + q[1], k) / q[2], color=c, ls=ls, lw=1.8
            )
        ax.scatter(
            (v[idx] - q[1]) * 0.1,
            z[idx] / q[2],
            s=12,
            c=ink,
            lw=0.2,
            edgecolor="white",
            zorder=5,
        )
        top = [0.08, 0.40, 0.08, 0.20, 0.30, 0.15, 0.30, 0.60][i]
        ax.set(
            xlim=(-0.38, 0.38),
            ylim=(-0.066 * top, 1.07 * top),
            xticks=[-0.3, 0, 0.3],
            yticks=np.linspace(0, top, 4 if row else 5),
        )
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        if col == 0:
            ax.set_ylabel("Light / primary peak")
        if row:
            ax.set_xlabel("Along slice (arcsec)")
        ax.set_title(
            f"Exposure {col + 1}   ·   slice {int(ss)}", fontsize=11, color=note, pad=7
        )
    for y, t in [(0.792, "2022"), (0.432, "2024")]:
        fig.text(0.029, y, t, fontsize=12, weight="bold")
    fig.text(
        0.036,
        0.087,
        "The fitted primary is at zero along the slice. The vertical scale varies by panel. The fits use samples within 0.5″ of the estimated primary.",
        color=note,
        fontsize=11.5,
    )
    fig.text(
        0.036,
        0.051,
        "The horizontal axis follows the instrument at each visit. Points are medians after sky subtraction and spectral normalization.",
        color=note,
        fontsize=11.5,
    )
    fig.savefig("NT33-detector.png", dpi=170)


if __name__ == "__main__":
    draw()
