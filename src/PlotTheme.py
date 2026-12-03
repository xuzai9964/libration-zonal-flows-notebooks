import matplotlib.pyplot as plt
from matplotlib import rc


def set_publication_theme():
    plt.style.use("default")
    plt.rcParams.update(
        {
            "font.size": 24,
            "font.family": "serif",
            "font.serif": ["Computer Modern Roman"],
            "text.usetex": True,
            "axes.labelsize": 24,
            "legend.fontsize": 12,
            "xtick.labelsize": 22,
            "ytick.labelsize": 22,
            "lines.linewidth": 2,
            "lines.markersize": 8,
            "figure.figsize": [10, 8],
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.1,
            "axes.grid": True,
            "grid.alpha": 0.4,
            "grid.linestyle": "--",
            "axes.axisbelow": True,
        }
    )

    rc("text", usetex=True)
    rc("font", family="serif")
