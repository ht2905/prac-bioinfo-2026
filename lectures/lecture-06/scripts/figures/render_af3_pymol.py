"""Render 3 standardized PyMOL views for AF3 RecA (P0A7G6) and CysP (P16700).

Produces:
  - lectures/lecture-06/work/structures/apbs/<name>/<name>.{pdb,pqr,in,dx}
  - lectures/lecture-06/work/results/figures/pymol_raw/<name>_{secondary,hydrophobic,electrostatic}.png

Run via:
  mamba run -n sbvs python3 lectures/lecture-06/scripts/figures/render_af3_pymol.py
"""

from pathlib import Path
import importlib.util
import subprocess

import pymol
pymol.finish_launching(["pymol", "-cq"])
from pymol import cmd


L06_DIR = Path(__file__).resolve().parent.parent.parent
STRUCT_DIR = L06_DIR / "work/structures"
APBS_DIR = STRUCT_DIR / "apbs"
RAW_OUT = L06_DIR / "work/results/figures/pymol_raw"
COLOR_H_PATH = L06_DIR.parent / "lecture-02-03/scripts/color_h.py"

TARGETS = [
    ("reca_p0a7g6", STRUCT_DIR / "fold_reca_p0a7g6/fold_reca_p0a7g6_model_0.cif"),
    ("cysp_p16700", STRUCT_DIR / "fold_cysp_p16700/fold_cysp_p16700_model_0.cif"),
]

# Colorblind-safe Okabe-Ito matte secondary-structure palette
COL_HELIX = [0.000, 0.447, 0.698]   # #0072B2 blue
COL_SHEET = [0.902, 0.624, 0.000]   # #E69F00 amber
COL_LOOP = [0.420, 0.447, 0.502]    # #6B7280 neutral gray

IMG_W, IMG_H = 1400, 1200


def load_color_h():
    spec = importlib.util.spec_from_file_location("color_h", COLOR_H_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.color_h


def run_pdb2pqr_apbs(name: str, pdb_path: Path) -> Path:
    work = APBS_DIR / name
    work.mkdir(parents=True, exist_ok=True)
    pqr_path = work / f"{name}.pqr"
    in_path = work / f"{name}.in"
    dx_path = work / f"{name}.dx"

    subprocess.run(
        [
            "pdb2pqr",
            "--ff=PARSE",
            "--with-ph=7.4",
            "--apbs-input", str(in_path),
            str(pdb_path),
            str(pqr_path),
        ],
        check=True,
        cwd=work,
    )
    # APBS writes <pqr_name>.dx in cwd; capture actual output name
    subprocess.run(["apbs", in_path.name], check=True, cwd=work)

    # Find generated .dx file (pdb2pqr typically names it <name>.pqr.dx)
    dx_files = sorted(work.glob("*.dx"))
    assert dx_files, f"No APBS .dx file produced in {work}"
    if dx_files[0] != dx_path:
        dx_files[0].rename(dx_path)
    return dx_path


def configure_scene() -> None:
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.38)
    cmd.set("direct", 0.52)
    cmd.set("spec_reflect", 0.12)
    cmd.set("shininess", 10)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("surface_quality", 1)
    cmd.set("surface_solvent", 0)


def render_target(name: str, cif_path: Path, color_h_fn) -> None:
    assert cif_path.exists(), f"Missing AF3 model: {cif_path}"
    RAW_OUT.mkdir(parents=True, exist_ok=True)
    work = APBS_DIR / name
    work.mkdir(parents=True, exist_ok=True)
    pdb_path = work / f"{name}.pdb"

    # 1. Convert CIF -> PDB and compute APBS electrostatics
    cmd.reinitialize()
    cmd.load(str(cif_path), name)
    cmd.remove("not polymer.protein")
    cmd.save(str(pdb_path), name)
    dx_path = run_pdb2pqr_apbs(name, pdb_path)

    # 2. Load PDB + DX and lock one clean camera view across all 3 renders
    cmd.reinitialize()
    configure_scene()
    cmd.load(str(pdb_path), name)
    cmd.orient(name)
    cmd.zoom(name, buffer=3.5, complete=1)
    locked_view = cmd.get_view()

    # View A: Secondary structure (cartoon colored by ss)
    cmd.hide("everything", name)
    cmd.show("cartoon", name)
    cmd.set_color("oi_helix", COL_HELIX)
    cmd.set_color("oi_sheet", COL_SHEET)
    cmd.set_color("oi_loop", COL_LOOP)
    cmd.color("oi_loop", name)
    cmd.color("oi_helix", f"{name} and ss h")
    cmd.color("oi_sheet", f"{name} and ss s")
    cmd.set_view(locked_view)
    cmd.ray(IMG_W, IMG_H)
    cmd.png(str(RAW_OUT / f"{name}_secondary.png"), dpi=300)
    print(f"Rendered {name}_secondary.png")

    # View B: Hydrophobicity (Eisenberg 1984 normalized consensus scale via color_h)
    cmd.hide("everything", name)
    cmd.show("surface", name)
    cmd.set("surface_color", "default", name)
    color_h_fn(name)
    cmd.set_view(locked_view)
    cmd.ray(IMG_W, IMG_H)
    cmd.png(str(RAW_OUT / f"{name}_hydrophobic.png"), dpi=300)
    print(f"Rendered {name}_hydrophobic.png")

    # View C: APBS electrostatic potential (-5 to +5 kBT/e)
    cmd.load(str(dx_path), f"{name}_esp")
    cmd.ramp_new(
        "esp_ramp",
        f"{name}_esp",
        [-5.0, 0.0, 5.0],
        ["red", "white", "blue"],
    )
    cmd.disable("esp_ramp")  # hide PyMOL overlay ramp; compose vector colorbar cleanly
    cmd.hide("everything", name)
    cmd.show("surface", name)
    cmd.set("surface_color", "esp_ramp", name)
    cmd.set_view(locked_view)
    cmd.ray(IMG_W, IMG_H)
    cmd.png(str(RAW_OUT / f"{name}_electrostatic.png"), dpi=300)
    print(f"Rendered {name}_electrostatic.png")


def main() -> None:
    color_h_fn = load_color_h()
    for name, cif_path in TARGETS:
        print(f"\n=== Rendering {name} ===")
        render_target(name, cif_path, color_h_fn)


if __name__ == "__main__":
    main()
