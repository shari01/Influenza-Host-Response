"""Shared matplotlib style and save helper (PNG at 300 dpi + vector PDF)."""
from __future__ import annotations

import logging
from pathlib import Path

import matplotlib

logging.getLogger("fontTools").setLevel(logging.ERROR)

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

import config as C  # noqa: E402


def set_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Segoe UI", "Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "axes.labelsize": 9,
        "axes.labelcolor": C.INK,
        "axes.edgecolor": C.AXIS,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "grid.color": C.GRID,
        "grid.linewidth": 0.6,
        "xtick.color": C.INK_SECONDARY,
        "ytick.color": C.INK_SECONDARY,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "text.color": C.INK,
        "figure.dpi": 100,
        "savefig.dpi": C.FIG_DPI,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,   # editable text in Illustrator / Inkscape
        "ps.fonttype": 42,
    })


def save(fig: plt.Figure, name: str, outdir: Path | None = None) -> list[Path]:
    """Save `fig` as <name>.png (300 dpi) and <name>.pdf; close it."""
    outdir = outdir or C.FIGURES_DIR
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in ("png", "pdf"):
        p = outdir / f"{name}.{ext}"
        fig.savefig(p, dpi=C.FIG_DPI, facecolor="white")
        paths.append(p)
    plt.close(fig)
    print(f"  saved {outdir.name}/{name}.png|pdf")
    return paths


def diverging_cmap() -> LinearSegmentedColormap:
    """Blue <-> grey <-> red diverging colormap (validated reference poles)."""
    return LinearSegmentedColormap.from_list(
        "blue_grey_red", ["#0e3d7e", "#257de0", "#9dc8f7", C.DIVERGING_MID,
                          "#f5a3a3", "#ec4647", "#9b1c1d"], N=256)


def sequential_cmap() -> LinearSegmentedColormap:
    return LinearSegmentedColormap.from_list("seq_blue", C.SEQ_BLUE, N=256)


def group_legend_handles(groups=None, marker="o"):
    from matplotlib.lines import Line2D
    groups = groups or C.GROUP_ORDER
    return [Line2D([0], [0], marker=marker, linestyle="", markersize=7,
                   markerfacecolor=C.GROUP_COLORS[g], markeredgecolor="white",
                   label=g) for g in groups]
