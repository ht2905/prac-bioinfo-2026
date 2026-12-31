"""Compose 3-panel PyMOL structural figures for MarA (P0ACH5) and CysH (P17854).

Reads:  final-exam-prep/results/figures/pymol_raw/<name>_{secondary,hydrophobic,electrostatic}.png
Writes: final-exam-prep/results/figures/fig_mara_p0ach5_3views.{pdf,png}
        final-exam-prep/results/figures/fig_cysh_p17854_3views.{pdf,png}
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch

EXAM_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = EXAM_DIR / "results/figures/pymol_raw"
OUT_DIR = EXAM_DIR / "results/figures"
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

# APBS electrostatic potential (-5 to +5 kBT/e), matching PyMOL's ["red", "white", "blue"] ramp
CMAP_ESP = LinearSegmentedColormap.from_list(
    "apbs_rwb",
    [
        (0.0, "#FF0000"),   # negative (-5)
        (0.5, "#FFFFFF"),   # neutral (0)
        (1.0, "#0000FF"),   # positive (+5)
    ],
)

PANELS = [
    (
        "mara_p0ach5",
        "fig_mara_p0ach5_3views",
        "MarA (UniProt P0ACH5, 127 aa) — Upregulated efflux regulator (pTM = 0.86, mean pLDDT = 91.4)",
        False,
        2.95,
    ),
    (
        "cysh_p17854",
        "fig_cysh_p17854_3views",
        "CysH (UniProt P17854, 244 aa) — Downregulated PAPS reductase (pTM = 0.95, mean pLDDT = 95.7)",
        True,
        3.35,
    ),
]


def shared_crop(imgs: list, pad: int = 36) -> list:
    """Crop all 3 views with one shared union bounding box to preserve 1:1 scale & alignment."""
    h, w = imgs[0].shape[:2]
    union_mask = None
    for img in imgs:
        mask = (img[..., :3] < 0.985).any(axis=-1)
        union_mask = mask if union_mask is None else (union_mask | mask)
    if union_mask is None or not union_mask.any():
        return imgs
    ys, xs = union_mask.nonzero()
    y0 = max(0, int(ys.min()) - pad)
    y1 = min(h, int(ys.max()) + pad)
    x0 = max(0, int(xs.min()) - pad)
    x1 = min(w, int(xs.max()) + pad)
    return [img[y0:y1, x0:x1] for img in imgs]


def compose_one(name: str, out_stem: str, suptitle: str, has_sheet: bool, fig_height: float) -> None:
    raw_imgs = [
        mpimg.imread(RAW_DIR / f"{name}_secondary.png"),
        mpimg.imread(RAW_DIR / f"{name}_hydrophobic.png"),
        mpimg.imread(RAW_DIR / f"{name}_electrostatic.png"),
    ]
    imgs = shared_crop(raw_imgs, pad=36)
    titles = [
        "A. Secondary structure",
        "B. Hydrophobicity (Eisenberg 1984)",
        "C. Electrostatic potential (APBS)",
    ]

    fig = plt.figure(figsize=(7.2, fig_height), facecolor="white", layout="none")
    gs = fig.add_gridspec(3, 3, height_ratios=[0.13, 1.0, 0.24], hspace=0.05, wspace=0.04,
                          left=0.015, right=0.985, top=0.87, bottom=0.04)

    for i, (img, title) in enumerate(zip(imgs, titles)):
        ax_t = fig.add_subplot(gs[0, i])
        ax_t.axis("off")
        ax_t.text(0.5, 0.35, title, ha="center", va="center",
                  fontsize=8.4, fontweight="bold", color=COL_INK)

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
    handles = [Patch(facecolor="#0072B2", edgecolor="none", label="α-helix")]
    if has_sheet:
        handles.append(Patch(facecolor="#E69F00", edgecolor="none", label="β-sheet"))
    handles.append(Patch(facecolor="#6B7280", edgecolor="none", label="Loop / coil"))
    ax_leg.legend(handles=handles, loc="center", ncol=len(handles), frameon=False,
                  fontsize=7.6, handlelength=1.1, columnspacing=1.1, handletextpad=0.5)

    # Bottom row B: Hydrophobicity colorbar
    ax_cb1 = fig.add_subplot(gs[2, 1])
    ax_cb1.axis("off")
    cax1 = ax_cb1.inset_axes([0.10, 0.56, 0.80, 0.24])
    sm1 = ScalarMappable(norm=Normalize(vmin=0.0, vmax=1.0), cmap=CMAP_HPHOB)
    cb1 = fig.colorbar(sm1, cax=cax1, orientation="horizontal")
    cb1.set_ticks([0.0, 8 / 19, 1.0])
    cb1.set_ticklabels(["Hydrophilic\n(Arg)", "Neutral\n(Thr)", "Hydrophobic\n(Ile)"])
    cb1.ax.tick_params(labelsize=7.2, length=2.0, pad=2.0)
    cb1.outline.set_linewidth(0.5)
    cb1.outline.set_edgecolor(COL_MUTED)

    # Bottom row C: APBS electrostatic colorbar
    ax_cb2 = fig.add_subplot(gs[2, 2])
    ax_cb2.axis("off")
    cax2 = ax_cb2.inset_axes([0.10, 0.56, 0.80, 0.24])
    sm2 = ScalarMappable(norm=Normalize(vmin=-5.0, vmax=5.0), cmap=CMAP_ESP)
    cb2 = fig.colorbar(sm2, cax=cax2, orientation="horizontal")
    cb2.set_ticks([-5.0, 0.0, 5.0])
    cb2.set_ticklabels(["−5", "0", "+5"])
    cb2.set_label(r"$k_{\mathrm{B}}T/e$", fontsize=7.4, labelpad=2.0, color=COL_INK)
    cb2.ax.tick_params(labelsize=7.2, length=2.0, pad=2.0)
    cb2.outline.set_linewidth(0.5)
    cb2.outline.set_edgecolor(COL_MUTED)

    fig.text(0.5, 0.94, suptitle, ha="center", va="center",
             fontsize=9.2, fontweight="bold", color=COL_INK)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{out_stem}.{ext}", dpi=300, facecolor="white", transparent=False)
    plt.close(fig)
    print(f"Saved {OUT_DIR / out_stem}.{{pdf,png}}")


def main() -> None:
    if STYLE_PATH.exists():
        plt.style.use(STYLE_PATH)
    plt.rcParams["figure.constrained_layout.use"] = False
    for name, out_stem, suptitle, has_sheet, fig_height in PANELS:
        compose_one(name, out_stem, suptitle, has_sheet, fig_height)


if __name__ == "__main__":
    main()
