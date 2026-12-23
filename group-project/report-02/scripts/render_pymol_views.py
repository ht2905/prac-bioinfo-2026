"""Render standardized publication-ready PyMOL views for BT338IU Lab Report 2 (Group 04).

Outputs (into group-project/report-02/pymol/):
  - Hoang (all 4 views x 2 proteins = 8 PNGs):
      secondary_structure, hydrophobicity, electrostatics (APBS), polar_contacts
  - Anh Truc, Y Nhi & Dong Truc (4th view x 2 proteins = 6 PNGs):
      polar_contacts (aligned to Hoang for identical camera angle)

Run via:
  mamba run -n sbvs python3 group-project/report-02/scripts/render_pymol_views.py
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from PIL import Image
from pymol import cmd

SCRIPT_DIR = Path(__file__).resolve().parent
REPORT_DIR = SCRIPT_DIR.parent
REPO_ROOT = REPORT_DIR.parent.parent
STRUCT_DIR = REPORT_DIR / "structures"
OUT_DIR = REPORT_DIR / "pymol"
APBS_DIR = REPO_ROOT / ".scratch" / "apbs"

TARGETS = {
    "rs04560": {"resi_window": "265-268", "label": "T285_RS04560 (Asn265–Asn268)"},
    "rs02655": {"resi_window": "371-374", "label": "T285_RS02655 (Asp371–Asp374)"},
}

WIDTH, HEIGHT = 1800, 1350
DPI = 300
RAW_TMP = APBS_DIR / "_raw_render.png"

# Colorblind-safe matte palettes
SS_COLORS = {
    "helix": [0.000, 0.447, 0.698],   # #0072B2 steel blue
    "sheet": [0.902, 0.624, 0.000],   # #E69F00 warm amber
    "loop":  [0.580, 0.639, 0.722],   # #94A3B8 slate grey
}

# Eisenberg (1984) normalized consensus hydrophobicity scale
EISENBERG_SCALE = {
    "ARG": -2.53, "LYS": -1.50, "ASP": -0.90, "GLN": -0.85, "ASN": -0.78,
    "GLU": -0.74, "HIS": -0.40, "SER": -0.18, "THR": -0.05, "PRO":  0.12,
    "TYR":  0.26, "CYS":  0.29, "GLY":  0.48, "ALA":  0.62, "MET":  0.64,
    "TRP":  0.81, "LEU":  1.06, "VAL":  1.08, "PHE":  1.19, "ILE":  1.38,
}
HYD_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "hyd_teal_ochre",
    ["#0F766E", "#F5F5F0", "#B45309"],
)
HYD_NORM = mcolors.TwoSlopeNorm(vmin=-2.53, vcenter=0.0, vmax=1.38)

APBS_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "apbs_matte",
    ["#B2182B", "#FFFFFF", "#2166AC"],
)
APBS_NORM = mcolors.Normalize(vmin=-10.0, vmax=10.0)


def setup_scene() -> None:
    cmd.bg_color("white")
    cmd.set("opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("depth_cue", 0)
    cmd.set("spec_reflect", 0.20)
    cmd.set("surface_quality", 1)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("dash_radius", 0.11)
    cmd.set("dash_gap", 0.28)
    cmd.set("dash_length", 0.22)
    cmd.set("label_size", 15)
    cmd.set("label_font_id", 7)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("label_bg_transparency", 1.0)
    cmd.set("label_position", [0, 1.8, 3.0])
    cmd.set("stick_radius", 0.15)


def ray_to_raw() -> Path:
    APBS_DIR.mkdir(parents=True, exist_ok=True)
    cmd.ray(WIDTH, HEIGHT)
    cmd.png(str(RAW_TMP), width=WIDTH, height=HEIGHT, dpi=DPI, ray=0)
    return RAW_TMP


def compose_with_footer(raw_path: Path, out_path: Path, draw_footer) -> None:
    """Attach a crisp flat vector legend/colorbar footer below the ray-traced PNG."""
    img = np.asarray(Image.open(raw_path).convert("RGB"))
    fig_w = WIDTH / DPI
    fig_h = (HEIGHT + 210) / DPI
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=DPI, facecolor="white")
    ax_img = fig.add_axes([0.0, 210 / (HEIGHT + 210), 1.0, HEIGHT / (HEIGHT + 210)])
    ax_img.imshow(img)
    ax_img.axis("off")

    ax_ft = fig.add_axes([0.08, 0.015, 0.84, 175 / (HEIGHT + 210)])
    ax_ft.set_facecolor("white")
    draw_footer(ax_ft)

    fig.savefig(out_path, dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Saved: {out_path.relative_to(REPO_ROOT)}")


def footer_ss(ax) -> None:
    ax.axis("off")
    handles = [
        mpatches.Patch(facecolor="#0072B2", edgecolor="none", label="α-Helix"),
        mpatches.Patch(facecolor="#E69F00", edgecolor="none", label="β-Sheet"),
        mpatches.Patch(facecolor="#94A3B8", edgecolor="none", label="Loop / coil"),
    ]
    ax.legend(
        handles=handles,
        loc="center",
        ncol=3,
        frameon=False,
        fontsize=10,
        handlelength=1.6,
        columnspacing=2.4,
    )


def footer_colorbar(cmap, norm, title: str, ticks: list[float], tick_labels: list[str]):
    def _draw(ax) -> None:
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cax = ax.inset_axes([0.12, 0.42, 0.76, 0.24])
        cb = plt.colorbar(sm, cax=cax, orientation="horizontal")
        cb.outline.set_edgecolor("#475569")
        cb.outline.set_linewidth(0.75)
        cb.set_ticks(ticks)
        cb.set_ticklabels(tick_labels)
        cb.ax.tick_params(labelsize=8.5, colors="#1A2024", length=3)
        cax.set_title(title, fontsize=9.5, color="#1A2024", pad=5)
        ax.axis("off")
    return _draw


def footer_polar(motif_text: str, avg_dist: float):
    def _draw(ax) -> None:
        ax.axis("off")
        handles = [
            mpatches.Patch(facecolor="#00C4CC", edgecolor="none", label="Focus motif"),
            mpatches.Patch(facecolor="#C7CBD1", edgecolor="none", label="Neighbors (≤ 3.3 Å)"),
            plt.Line2D([0], [0], color="#EAB308", lw=2.2, ls=(0, (3, 2)), label="Polar contacts (mode=2)"),
        ]
        ax.legend(
            handles=handles,
            loc="upper center",
            bbox_to_anchor=(0.5, 0.96),
            ncol=3,
            frameon=False,
            fontsize=8.5,
            handlelength=1.8,
            columnspacing=1.8,
        )
        ax.text(
            0.5,
            0.16,
            f"Motif: {motif_text}   |   Mean H-bond distance: {avg_dist:.2f} Å",
            ha="center",
            va="center",
            fontsize=8.5,
            color="#334155",
            transform=ax.transAxes,
        )
    return _draw


def apply_hydrophobicity(obj: str) -> None:
    """Color residues by Eisenberg (1984) scale using a teal-white-ochre matte ramp."""
    for resn, val in EISENBERG_SCALE.items():
        r, g, b, _ = HYD_CMAP(HYD_NORM(val))
        cname = f"hyd_{resn.lower()}"
        cmd.set_color(cname, [round(r, 3), round(g, 3), round(b, 3)])
        cmd.color(cname, f"({obj} and resn {resn})")


def run_apbs(cif_path: Path, stem: str) -> tuple[Path, Path]:
    """Convert mmCIF -> PDB -> PQR (pdb2pqr) and compute APBS .dx potential grid."""
    APBS_DIR.mkdir(parents=True, exist_ok=True)
    pdb_path = APBS_DIR / f"{stem}.pdb"
    pqr_path = APBS_DIR / f"{stem}.pqr"
    in_path = APBS_DIR / f"{stem}.in"
    dx_prefix = APBS_DIR / stem
    dx_path = APBS_DIR / f"{stem}.dx"

    if pqr_path.exists() and dx_path.exists() and dx_path.stat().st_size > 0:
        print(f"APBS cached: {dx_path.relative_to(REPO_ROOT)} ({dx_path.stat().st_size / 1e6:.1f} MB)")
        return pqr_path, dx_path

    cmd.reinitialize()
    cmd.load(str(cif_path), "tmp_mol")
    cmd.save(str(pdb_path), "tmp_mol and polymer")
    cmd.reinitialize()

    subprocess.run(
        ["pdb2pqr", "--ff=PARSE", "--with-ph=7.0", "--drop-water", str(pdb_path), str(pqr_path)],
        check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )

    xs, ys, zs = [], [], []
    for line in pqr_path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            xs.append(float(line[30:38]))
            ys.append(float(line[38:46]))
            zs.append(float(line[46:54]))
    span_x, span_y, span_z = max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)
    cglen = (span_x * 1.7 + 20.0, span_y * 1.7 + 20.0, span_z * 1.7 + 20.0)
    fglen = (span_x + 20.0, span_y + 20.0, span_z + 20.0)

    apbs_in = f"""read
    mol pqr {pqr_path.name}
end
elec
    mg-auto
    dime 129 129 129
    cglen {cglen[0]:.2f} {cglen[1]:.2f} {cglen[2]:.2f}
    fglen {fglen[0]:.2f} {fglen[1]:.2f} {fglen[2]:.2f}
    cgcent mol 1
    fgcent mol 1
    mol 1
    lpbe
    bcfl sdh
    pdie 2.0
    sdie 78.54
    srfm smol
    chgm spl2
    sdens 10.0
    srad 1.4
    swin 0.3
    temp 298.15
    ion charge +1 conc 0.15 radius 2.0
    ion charge -1 conc 0.15 radius 2.0
    calcenergy total
    calcforce no
    write pot dx {dx_prefix.name}
end
quit
"""
    in_path.write_text(apbs_in)
    subprocess.run(
        ["apbs", in_path.name],
        cwd=str(APBS_DIR), check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    assert dx_path.exists() and dx_path.stat().st_size > 0, f"Missing APBS grid: {dx_path}"
    return pqr_path, dx_path


def render_polar_contacts(obj: str, resi_window: str, out_path: Path) -> None:
    """Render clean zoomed polar contacts with residue labels and vector footer."""
    cmd.hide("everything", "all")
    cmd.show("cartoon", obj)
    cmd.color("grey85", obj)
    cmd.set("cartoon_transparency", 0.72, obj)

    focus = f"{obj}_focus"
    neighbors = f"{obj}_neighbors"
    cmd.select(focus, f"{obj} and resi {resi_window}")
    cmd.select(
        neighbors,
        f"byres (({obj} and not ({focus})) within 3.3 of (({focus}) and elem N+O))",
    )

    cmd.show("sticks", f"{focus} or {neighbors}")
    cmd.set("cartoon_transparency", 0.50, focus)
    cmd.util.cbac(focus)
    cmd.util.cbaw(neighbors)
    cmd.set("cartoon_color", "cyan", focus)
    cmd.hide("sticks", "hydro")

    hb = "hbonds"
    avg_dist = cmd.distance(
        hb, f"({focus}) and elem N+O", f"({neighbors}) and elem N+O", cutoff=3.3, mode=2
    )
    cmd.color("yellow", hb)
    cmd.hide("labels", hb)

    # Label focus motif C-alpha atoms only (keeps view uncluttered)
    cmd.label(f"{focus} and name CA", 'f"{resn.title()}{resi}"')
    focus_cas = sorted(
        {(int(a.resi), f"{a.resn.title()}{a.resi}") for a in cmd.get_model(f"{focus} and name CA").atom}
    )
    motif_text = "–".join(name for _, name in focus_cas)

    cmd.select("polar_view", f"{focus} or {neighbors}")
    cmd.orient("polar_view")
    cmd.zoom("polar_view", buffer=3.0, complete=1)
    cmd.deselect()

    raw = ray_to_raw()
    compose_with_footer(raw, out_path, footer_polar(motif_text, avg_dist))

    cmd.delete(hb)
    cmd.delete(focus)
    cmd.delete(neighbors)
    cmd.delete("polar_view")


def render_hoang_all_views(tag: str, resi_window: str) -> None:
    stem = f"af3_hoang_{tag}"
    cif_path = STRUCT_DIR / stem / f"{stem}_model_0.cif"
    assert cif_path.exists(), f"Missing structure: {cif_path}"
    pqr_path, dx_path = run_apbs(cif_path, stem)

    cmd.reinitialize()
    setup_scene()
    cmd.load(str(cif_path), "prot")
    cmd.orient("prot")
    cmd.zoom("prot", buffer=1.8, complete=1)
    base_view = cmd.get_view()

    # View 1: Secondary structure (colorblind-safe matte palette)
    cmd.hide("everything", "prot")
    cmd.show("cartoon", "prot")
    for k, rgb in SS_COLORS.items():
        cmd.set_color(f"ss_{k}", rgb)
    cmd.color("ss_helix", "prot and ss h")
    cmd.color("ss_sheet", "prot and ss s")
    cmd.color("ss_loop", "prot and ss l+''")
    cmd.set_view(base_view)
    compose_with_footer(ray_to_raw(), OUT_DIR / f"{stem}_secondary_structure.png", footer_ss)

    # View 2: Hydrophobicity (Eisenberg 1984, teal-white-ochre matte scale)
    cmd.hide("everything", "prot")
    cmd.show("surface", "prot")
    apply_hydrophobicity("prot")
    cmd.set_view(base_view)
    compose_with_footer(
        ray_to_raw(),
        OUT_DIR / f"{stem}_hydrophobicity.png",
        footer_colorbar(
            HYD_CMAP,
            HYD_NORM,
            "Eisenberg (1984) Normalized Hydrophobicity",
            [-2.53, -1.0, 0.0, 0.7, 1.38],
            ["−2.5 (Arg, hydrophilic)", "−1.0", "0.0", "+0.7", "+1.4 (Ile, hydrophobic)"],
        ),
    )

    # View 4: Polar contacts / H-bonds
    render_polar_contacts("prot", resi_window, OUT_DIR / f"{stem}_polar_contacts.png")

    # View 3: APBS Electrostatic potential (matte red-white-blue + vector colorbar)
    cmd.reinitialize()
    setup_scene()
    cmd.load(str(pqr_path), "apbs_mol")
    cmd.load(str(dx_path), "apbs_map")
    cmd.set_view(base_view)
    cmd.hide("everything", "apbs_mol")
    cmd.show("surface", "apbs_mol")
    cmd.set_color("apbs_neg", [0.698, 0.094, 0.169])   # #B2182B
    cmd.set_color("apbs_pos", [0.129, 0.400, 0.675])   # #2166AC
    cmd.ramp_new("e_lvl", "apbs_map", [-10, 0, 10], ["apbs_neg", "white", "apbs_pos"])
    cmd.set("surface_color", "e_lvl", "apbs_mol")
    cmd.set("surface_ramp_above_mode", 1)
    cmd.disable("e_lvl")
    compose_with_footer(
        ray_to_raw(),
        OUT_DIR / f"{stem}_electrostatics.png",
        footer_colorbar(
            APBS_CMAP,
            APBS_NORM,
            "APBS Electrostatic Potential ($k_B T / e$, pH 7.0)",
            [-10, -5, 0, 5, 10],
            ["−10", "−5", "0", "+5", "+10"],
        ),
    )


def render_teammate_polar_contacts(member: str, tag: str, resi_window: str) -> None:
    ref_stem = f"af3_hoang_{tag}"
    mem_stem = f"af3_{member}_{tag}"
    ref_cif = STRUCT_DIR / ref_stem / f"{ref_stem}_model_0.cif"
    mem_cif = STRUCT_DIR / mem_stem / f"{mem_stem}_model_0.cif"
    assert mem_cif.exists(), f"Missing structure: {mem_cif}"

    cmd.reinitialize()
    setup_scene()
    cmd.load(str(ref_cif), "ref_prot")
    cmd.orient("ref_prot")
    cmd.load(str(mem_cif), "mem_prot")
    rmsd = cmd.align("mem_prot", "ref_prot")[0]
    cmd.delete("ref_prot")
    print(f"Aligned {mem_stem} to {ref_stem}: RMSD = {rmsd:.3f} A")

    render_polar_contacts("mem_prot", resi_window, OUT_DIR / f"{mem_stem}_polar_contacts.png")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for tag, cfg in TARGETS.items():
        print(f"\n=== {cfg['label']} ===")
        render_hoang_all_views(tag, cfg["resi_window"])
        for member in ("anh-truc", "y-nhi", "dong-truc"):
            render_teammate_polar_contacts(member, tag, cfg["resi_window"])
    RAW_TMP.unlink(missing_ok=True)
    print("\nAll 14 PyMOL renders complete.")


if __name__ == "__main__":
    main()
