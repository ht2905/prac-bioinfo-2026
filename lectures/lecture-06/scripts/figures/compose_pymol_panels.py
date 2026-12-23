"""Compose 3-panel PyMOL structural figures for RecA (P0A7G6) and CysP (P16700).

Reads:  lectures/lecture-06/work/results/figures/pymol_raw/<name>_{secondary,hydrophobic,electrostatic}.png
Writes: lectures/lecture-06/work/results/figures/fig4_reca_pymol_3views.{pdf,png}
        lectures/lecture-06/work/results/figures/fig5_cysp_pymol_3views.{pdf,png}
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.patches import Patch


L06_DIR = Path(__file__).resolve().parent.parent.parent
RAW_DIR = L06_DIR / "work/results/figures/pymol_raw"
OUT_DIR = L06_DIR / "work/results/figures"
STYLE_PATH = Path.home() / ".gemini/config/skills/scientific-figures/resources/pub_journal.mplstyle"

COL_INK = "#111827"
COL_MUTED = "#4B5563"

# Eisenberg (1984) rank-ordered palette matching color_h.py (20 evenly spaced steps)
# Index 0 = Arg (-2.53), index 8/19 ≈ 0.421 = Thr (-0.05), index 19/19 = Ile (+1.38)
CMAP_HPHOB = LinearSegmentedColormap.from_list(
    "eisenberg_color_h",
    [
        (0.0, (0.899, 0.969, 0.969)),      # Arg (-2.53, rank 0/19)
        (8 / 19, (0.980, 0.586, 0.586)),   # Thr (-0.05, rank 8/19)
        (1.0, (0.996, 0.062, 0.062)),      # Ile (+1.38, rank 19/19)
    ],
)

# APBS electrostatic potential (-5 to +5 kBT/e)
CMAP_ESP = LinearSegmentedColormap.from_list(
    "apbs_rwb",
    [
        (0.0, "#D62728"),   # negative (-5)
        (0.5, "#FFFFFF"),   # neutral (0)
        (1.0, "#1F77B4"),   # positive (+5)
    ],
)

PANELS = [
    (
        "reca_p0a7g6",
        "fig4_reca_pymol_3views",
        "RecA (UniProt P0A7G6, 353 aa) — Upregulated SOS recombinase (pTM = 0.88, mean pLDDT = 88.0)",
    ),
    (
        "cysp_p16700",
        "fig5_cysp_pymol_3views",
        "CysP (UniProt P16700, 338 aa) — Downregulated sulfate/thiosulfate-binding protein (pTM = 0.86, mean pLDDT = 92.1)",
    ),
]


def trim_white(img, pad: int = 36):
    """Crop excess solid-white border around a PyMOL render with a uniform pad."""
    rgb = img[..., :3]
    mask = (rgb < 0.985).any(axis=-1)
    if not mask.any():
        return img
    ys, xs = mask.nonzero()
    h, w = rgb.shape[:2]
    y0 = max(0, int(ys.min()) - pad)
    y1 = min(h, int(ys.max()) + pad)
    x0 = max(0, int(xs.min()) - pad)
    x1 = min(w, int(xs.max()) + pad)
    return img[y0:y1, x0:x1]


def compose_one(name: str, out_stem: str, suptitle: str) -> None:
    imgs = [
        trim_white(mpimg.imread(RAW_DIR / f"{name}_secondary.png")),
        trim_white(mpimg.imread(RAW_DIR / f"{name}_hydrophobic.png")),
        trim_white(mpimg.imread(RAW_DIR / f"{name}_electrostatic.png")),
    ]
    titles = [
        "A. Secondary structure",
        "B. Hydrophobicity (Eisenberg 1984)",
        "C. Electrostatic potential (APBS)",
    ]

    fig = plt.figure(figsize=(10.5, 4.45), facecolor="white", layout="none")
    gs = fig.add_gridspec(3, 3, height_ratios=[0.12, 1.0, 0.16], hspace=0.06, wspace=0.05,
                          left=0.02, right=0.98, top=0.87, bottom=0.05)

    for i, (img, title) in enumerate(zip(imgs, titles)):
        ax_t = fig.add_subplot(gs[0, i])
        ax_t.axis("off")
        ax_t.text(0.5, 0.35, title, ha="center", va="center",
                  fontsize=9.3, fontweight="bold", color=COL_INK)

        ax = fig.add_subplot(gs[1, i])
        ax.set_facecolor("white")
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)

    # Bottom row A: Secondary structure legend
    ax_leg = fig.add_subplot(gs[2, 0])
    ax_leg.axis("off")
    handles = [
        Patch(facecolor="#0072B2", edgecolor="none", label="α-helix"),
        Patch(facecolor="#E69F00", edgecolor="none", label="β-sheet"),
        Patch(facecolor="#6B7280", edgecolor="none", label="Loop / coil"),
    ]
    ax_leg.legend(handles=handles, loc="center", ncol=3, frameon=False,
                  fontsize=8.0, handlelength=1.1, columnspacing=1.2)

    # Bottom row B: Hydrophobicity colorbar
    ax_cb1 = fig.add_subplot(gs[2, 1])
    ax_cb1.axis("off")
    cax1 = ax_cb1.inset_axes([0.14, 0.45, 0.72, 0.28])
    sm1 = ScalarMappable(norm=Normalize(vmin=0.0, vmax=1.0), cmap=CMAP_HPHOB)
    cb1 = fig.colorbar(sm1, cax=cax1, orientation="horizontal")
    cb1.set_ticks([0.0, 8 / 19, 1.0])
    cb1.set_ticklabels(["Hydrophilic\n(Arg)", "Neutral\n(Thr)", "Hydrophobic\n(Ile)"])
    cb1.ax.tick_params(labelsize=7.0, length=2.0, pad=2.0)
    cb1.outline.set_linewidth(0.5)
    cb1.outline.set_edgecolor(COL_MUTED)

    # Bottom row C: APBS electrostatic colorbar
    ax_cb2 = fig.add_subplot(gs[2, 2])
    ax_cb2.axis("off")
    cax2 = ax_cb2.inset_axes([0.14, 0.45, 0.72, 0.28])
    sm2 = ScalarMappable(norm=Normalize(vmin=-5.0, vmax=5.0), cmap=CMAP_ESP)
    cb2 = fig.colorbar(sm2, cax=cax2, orientation="horizontal")
    cb2.set_ticks([-5.0, 0.0, 5.0])
    cb2.set_ticklabels(["−5", "0", "+5 kBT/e"])
    cb2.ax.tick_params(labelsize=7.2, length=2.0, pad=2.0)
    cb2.outline.set_linewidth(0.5)
    cb2.outline.set_edgecolor(COL_MUTED)

    fig.text(0.5, 0.94, suptitle, ha="center", va="center",
             fontsize=10.8, fontweight="bold", color=COL_INK)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{out_stem}.{ext}", dpi=300, facecolor="white", transparent=False)
    plt.close(fig)
    print(f"Saved {OUT_DIR / out_stem}.{{pdf,png}}")


def main() -> None:
    if STYLE_PATH.exists():
        plt.style.use(STYLE_PATH)
    plt.rcParams["figure.constrained_layout.use"] = False
    for name, out_stem, suptitle in PANELS:
        compose_one(name, out_stem, suptitle)


if __name__ == "__main__":
    main()
