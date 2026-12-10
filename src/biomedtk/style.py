"""Shared matplotlib style. Colours are a fixed, colour-vision-deficiency validated order."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
GREY, INK, INK2 = "#b5b5b5", "#191919", "#666666"
SERIES = [BLUE, ORANGE, AQUA, "#f2a600"]


def apply():
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
        "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
        "legend.frameon": False, "lines.linewidth": 2,
    })


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)
