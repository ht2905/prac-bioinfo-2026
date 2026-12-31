"""Headless Step 10 renderer for MarA (P0ACH5) and CysH (P17854) using pymol_presets.py.

Run:
    mamba run -n sbvs pymol -cq -r final-exam-prep/scripts/render_pymol_3views.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

from pymol import cmd

_THIS_FILE = globals().get("__script__") or __file__
EXAM_DIR = Path(_THIS_FILE).expanduser().resolve().parent.parent
STRUCT_DIR = EXAM_DIR / "results/structures"
APBS_DIR = STRUCT_DIR / "apbs"
RAW_DIR = EXAM_DIR / "results/figures/pymol_raw"

TARGETS = [
    ("mara_p0ach5", STRUCT_DIR / "fold_mara_p0ach5/fold_p0ach5_model_0.cif", ("x", 180)),
    ("cysh_p17854", STRUCT_DIR / "fold_cysh_p17854/fold_p17854_model_0.cif", None),
]


def _load_presets():
    path = EXAM_DIR / "pymol_presets.py"
    spec = importlib.util.spec_from_file_location("pymol_presets", path)
    mod = importlib.util.module_from_spec(spec)
    mod.__script__ = str(path)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    presets = _load_presets()
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    APBS_DIR.mkdir(parents=True, exist_ok=True)

    for name, cif_path, rot in TARGETS:
        assert cif_path.exists(), f"Missing CIF: {cif_path}"
        print(f"\n==================== {name} ====================")
        cmd.reinitialize()
        cif_obj = f"{name}_cif"
        cmd.load(str(cif_path), cif_obj)
        cmd.orient(cif_obj)
        if rot is not None:
            cmd.turn(rot[0], rot[1])
        cmd.zoom(cif_obj, buffer=3.5, complete=1)

        presets.p_plddt(cif_obj)
        presets.p_3views(cif_obj, str(RAW_DIR / name), ray=1)

        presets.p_apbs(name, str(cif_path), out_dir=str(APBS_DIR), ph=7.4, salt=0.15, max_spacing=0.50)
        presets.p_apply()
        presets.p_shot(str(RAW_DIR / f"{name}_electrostatic.png"), width=1600, height=1200, ray=1)


main()
