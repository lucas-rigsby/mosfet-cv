"""Shared Matplotlib [matplotlib2007] style for report figures (IEEE single column ~3.5 in)."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Categorical slots (fixed order, never cycled). Slots 1-3 are safe together
# for colour-vision deficiency; pair any 4th series with a distinct linestyle.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#6250d6"]
INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#e4e3df"

IEEE_COL = 3.5   # inches, single column
IEEE_2COL = 7.16


def use_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 8,
        "legend.fontsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.edgecolor": INK_2,
        "axes.labelcolor": INK,
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "lines.linewidth": 1.4,
        "legend.frameon": False,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "figure.dpi": 150,
    })


def fig(width=IEEE_COL, aspect=0.72):
    use_style()
    return plt.subplots(figsize=(width, width * aspect))


def log_axis_plain(ax, axis="y"):
    """Log axis with plain tick labels (2, 5, 10, 20 ...) instead of 2x10^0."""
    from matplotlib.ticker import FuncFormatter, LogLocator

    fmt = FuncFormatter(lambda v, _: f"{v:g}")
    a = ax.yaxis if axis == "y" else ax.xaxis
    a.set_major_formatter(fmt)
    a.set_minor_locator(LogLocator(subs=(2, 5)))
    a.set_minor_formatter(fmt)


def legend_below(ax, ncol=3, note=None):
    """Legend in a row under the axes (keeps it off the curves); optional note as title."""
    if note:
        ax.set_title(note, loc="left", fontsize=7, color=INK_2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=ncol)
