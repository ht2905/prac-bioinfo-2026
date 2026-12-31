"""One-word PyMOL visualization presets for BT338IU practical exams & reports.

Loads clean studio screenshot defaults, imports course helpers (color_h.py and
InterfaceResidues.py), and registers fast CLI commands + F1-F6 shortcuts.

Launch (GUI, recommended on Linux/Wayland):
    QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol -r final-exam-prep/pymol_presets.py model_0.cif

Or inside an already-open PyMOL window:
    run final-exam-prep/pymol_presets.py
    p_help
"""

from __future__ import annotations

import importlib.util
import math
import re
import statistics
import subprocess
from pathlib import Path

from pymol import cmd, stored

# PyMOL's `run` executes scripts with __script__ set (while __file__ points to pymol/parsing.py)
_THIS_FILE = globals().get("__script__") or __file__
SCRIPT_DIR = Path(_THIS_FILE).expanduser().resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
HELPERS_DIR = REPO_ROOT / "lectures/lecture-02-03/scripts"

# Colorblind-safe Okabe-Ito matte secondary-structure palette
SS_COLORS = {
    "helix": [0.000, 0.447, 0.698],  # #0072B2 blue
    "sheet": [0.902, 0.624, 0.000],  # #E69F00 amber
    "loop":  [0.420, 0.447, 0.502],  # #6B7280 slate gray
}

# Standard AlphaFold 3 pLDDT confidence colors
PLDDT_COLORS = {
    "very_high": [0.000, 0.325, 0.839],  # > 90  (#0053D6 dark blue)
    "confident": [0.396, 0.796, 0.953],  # 70-90 (#65CBF3 cyan)
    "low":       [1.000, 0.859, 0.075],  # 50-70 (#FFDB13 yellow)
    "very_low":  [1.000, 0.490, 0.271],  # <= 50 (#FF7D45 orange)
}

# Eisenberg (1984) normalized consensus hydrophobicity (continuous mode)
EISENBERG = {
    "ARG": -2.53, "LYS": -1.50, "ASP": -0.90, "GLN": -0.85, "ASN": -0.78,
    "GLU": -0.74, "HIS": -0.40, "SER": -0.18, "THR": -0.05, "PRO":  0.12,
    "TYR":  0.26, "CYS":  0.29, "GLY":  0.48, "ALA":  0.62, "MET":  0.64,
    "TRP":  0.81, "LEU":  1.06, "VAL":  1.08, "PHE":  1.19, "ILE":  1.38,
}

_LOCKED_VIEW = None


def _load_helper(filename: str, attr: str):
    path = HELPERS_DIR / filename
    assert path.exists(), f"Missing helper script: {path}"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return getattr(mod, attr)


_COLOR_H = _load_helper("color_h.py", "color_h")
_INTERFACE_RES = _load_helper("InterfaceResidues.py", "interfaceResidues")


def _default_obj(obj: str) -> str:
    objs = cmd.get_object_list("(all)")
    assert objs, "No molecular objects loaded yet."
    if obj:
        assert obj in objs, f"Object '{obj}' not found. Loaded objects: {objs}"
        return obj
    return objs[0]


def _register_colors() -> None:
    for name, rgb in SS_COLORS.items():
        cmd.set_color(f"p_ss_{name}", rgb)
    for name, rgb in PLDDT_COLORS.items():
        cmd.set_color(f"p_plddt_{name}", rgb)


def p_scene() -> None:
    """Apply clean, matte white-background screenshot defaults."""
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("opaque_background", 1)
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
    cmd.set("surface_solvent", 0)          # molecular (solvent-excluded) surface
    cmd.set("surface_ramp_above_mode", 1)  # prevent APBS surface color distortion
    cmd.set("dash_radius", 0.08)
    cmd.set("dash_gap", 0.25)
    cmd.set("label_color", "black")
    cmd.set("label_size", 16)
    _register_colors()
    print("[preset] Studio white/matte defaults applied.")


def p_ss(obj: str = "") -> None:
    """View A: Secondary structure cartoon (Okabe-Ito DSSP colors)."""
    obj = _default_obj(obj)
    p_scene()
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)
    cmd.color("p_ss_loop", obj)
    cmd.color("p_ss_helix", f"({obj}) and ss h")
    cmd.color("p_ss_sheet", f"({obj}) and ss s")
    cmd.disable("esp_ramp")

    stored.ss = []
    cmd.iterate(f"({obj}) and name CA", "stored.ss.append(ss)")
    n = len(stored.ss)
    if n:
        nh = stored.ss.count("H")
        ns = stored.ss.count("S")
        nl = n - nh - ns
        print(f"[p_ss] {obj}: {n} CA | Helix {nh} ({nh/n:.1%}), Sheet {ns} ({ns/n:.1%}), Loop {nl} ({nl/n:.1%})")


def p_hphob(obj: str = "", mode: str = "rank") -> None:
    """View B: Eisenberg (1984) hydrophobicity on molecular surface (surface_solvent=0).

    mode='rank' (default): color_h.py rank-ordered palette (matches Lecture 06).
    mode='cont':           continuous diverging teal -> cream -> ochre (matches Report 02).
    """
    obj = _default_obj(obj)
    p_scene()
    cmd.set("surface_solvent", 0)
    cmd.hide("everything", obj)
    cmd.show("surface", obj)
    cmd.set("surface_color", "default", obj)
    cmd.disable("esp_ramp")

    if mode == "rank":
        _COLOR_H(obj)
        print(f"[p_hphob] {obj}: molecular surface, color_h.py (Arg cyan-white -> Ile red).")
    elif mode == "cont":
        for resn, val in EISENBERG.items():
            if val < 0:
                t = min(1.0, abs(val) / 2.53)
                rgb = [0.96 - t * (0.96 - 0.06), 0.96 - t * (0.96 - 0.46), 0.94 - t * (0.94 - 0.43)]
            else:
                t = min(1.0, val / 1.38)
                rgb = [0.96 - t * (0.96 - 0.71), 0.96 - t * (0.96 - 0.33), 0.94 - t * (0.94 - 0.04)]
            cmd.set_color(f"p_eis_{resn.lower()}", rgb)
            cmd.color(f"p_eis_{resn.lower()}", f"({obj}) and resn {resn}")
        print(f"[p_hphob] {obj}: molecular surface, continuous Eisenberg (teal hydrophilic -> ochre hydrophobic).")
    else:
        raise ValueError(f"Unknown mode '{mode}'; use 'rank' or 'cont'.")


def p_esp(obj: str = "", dx_path: str = "", limit: float = 5.0, show_ramp: int = 0) -> None:
    """View C: APBS electrostatic surface on protonated .pqr ([-limit, 0, +limit] kBT/e)."""
    obj = _default_obj(obj)
    limit = float(limit)
    show_ramp = int(show_ramp)
    p_scene()

    n_h = cmd.count_atoms(f"({obj}) and elem H")
    if n_h == 0:
        print(f"[WARNING] '{obj}' has 0 hydrogens! Load the protonated .pqr (or run p_apbs) for valid APBS mapping.")

    map_name = f"{obj}_esp"
    if dx_path:
        path = Path(dx_path).expanduser().resolve()
        assert path.exists(), f"Missing DX file: {path}"
        if map_name in cmd.get_names("objects"):
            cmd.delete(map_name)
        cmd.load(str(path), map_name, format="dx")
        cmd.refresh()
    assert map_name in cmd.get_names("objects"), (
        f"No DX map loaded for '{obj}'. Call: p_esp {obj}, path/to/file.dx"
    )

    cmd.delete("esp_ramp")
    cmd.ramp_new("esp_ramp", map_name, [-limit, 0.0, limit], ["red", "white", "blue"])
    cmd.enable("esp_ramp") if show_ramp else cmd.disable("esp_ramp")

    cmd.hide("everything", obj)
    cmd.show("surface", obj)
    cmd.set("surface_solvent", 0)
    cmd.set("surface_ramp_above_mode", 1)
    cmd.set("surface_color", "esp_ramp", obj)
    print(f"[p_esp] {obj}: +/-{limit:g} kBT/e (red=-, white=0, blue=+; H atoms={n_h}; ramp={'on' if show_ramp else 'off'}).")


def _collapse_ranges(resis: list[int]) -> str:
    if not resis:
        return "none"
    resis = sorted(set(resis))
    spans = []
    start = prev = resis[0]
    for r in resis[1:]:
        if r == prev + 1:
            prev = r
        else:
            spans.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = prev = r
    spans.append(f"{start}-{prev}" if start != prev else f"{start}")
    return ", ".join(spans)


def p_plddt(obj: str = "") -> None:
    """AlphaFold 3 pLDDT bands on cartoon + print summary stats for exam tables."""
    obj = _default_obj(obj)
    p_scene()
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)
    cmd.disable("esp_ramp")
    cmd.color("p_plddt_very_low", obj)
    cmd.color("p_plddt_low", f"({obj}) and b > 50")
    cmd.color("p_plddt_confident", f"({obj}) and b > 70")
    cmd.color("p_plddt_very_high", f"({obj}) and b > 90")

    stored.plddt = []
    cmd.iterate(f"({obj}) and name CA", "stored.plddt.append((resv, b))")
    vals = [b for _, b in stored.plddt]
    assert vals, f"No CA atoms found in {obj}"
    n = len(vals)
    vh = sum(v > 90 for v in vals)
    cf = sum(70 < v <= 90 for v in vals)
    lo = sum(50 < v <= 70 for v in vals)
    vl = sum(v <= 50 for v in vals)
    low_resis = [r for r, v in stored.plddt if v <= 70]
    print(
        f"[p_plddt] {obj}: n={n} CA | mean={statistics.mean(vals):.2f}, "
        f"median={statistics.median(vals):.2f}, range={min(vals):.2f}-{max(vals):.2f}"
    )
    print(
        f"  >90: {vh} ({vh/n:.1%}) | 70-90: {cf} ({cf/n:.1%}) | "
        f"50-70: {lo} ({lo/n:.1%}) | <=50: {vl} ({vl/n:.1%})"
    )
    print(f"  pLDDT <= 70 residues: {_collapse_ranges(low_resis)}")


def p_focus(sel: str, obj: str = "", dist_cutoff: float = 3.5) -> None:
    """Zoom on active site / motif residues with sticks and polar contacts."""
    obj = _default_obj(obj)
    dist_cutoff = float(dist_cutoff)
    p_scene()
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)
    cmd.color("gray85", obj)
    cmd.set("cartoon_transparency", 0.55, obj)
    target = f"({obj}) and ({sel})"
    assert cmd.count_atoms(target) > 0, f"Selection matched 0 atoms: {target}"
    neighbors = f"(byres ({target} around {dist_cutoff})) and ({obj})"

    cmd.show("sticks", target)
    cmd.color("p_ss_sheet", f"{target} and elem C")
    cmd.util.cnc(target)
    cmd.show("sticks", neighbors)
    cmd.set("stick_radius", 0.14, neighbors)
    cmd.delete("p_hbonds")
    cmd.distance("p_hbonds", target, f"({obj}) and not ({target})", mode=2, cutoff=dist_cutoff)
    cmd.hide("labels", "p_hbonds")
    cmd.color("yellow", "p_hbonds")
    cmd.zoom(f"({target}) or ({neighbors})", buffer=4.0, complete=1)
    print(f"[p_focus] Focused on '{sel}' in {obj} (polar contacts <= {dist_cutoff:g} A).")


def p_interface(obj: str = "", chain_a: str = "A", chain_b: str = "B", cutoff: float = 1.0) -> None:
    """Highlight dimer/complex interface residues and cross-chain H-bonds."""
    obj = _default_obj(obj)
    p_scene()
    sel_a = f"chain {chain_a}"
    sel_b = f"chain {chain_b}"
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)
    cmd.color("p_ss_helix", f"({obj}) and ({sel_a})")
    cmd.color("tv_orange", f"({obj}) and ({sel_b})")

    iface = _INTERFACE_RES(obj, cA=sel_a, cB=sel_b, cutoff=float(cutoff), selName="p_iface")
    cmd.show("sticks", "p_iface")
    cmd.util.cnc("p_iface")
    cmd.delete("p_iface_hbonds")
    cmd.distance(
        "p_iface_hbonds",
        f"({obj}) and ({sel_a})",
        f"({obj}) and ({sel_b})",
        mode=2,
        cutoff=3.5,
    )
    cmd.hide("labels", "p_iface_hbonds")
    cmd.color("yellow", "p_iface_hbonds")
    cmd.zoom("p_iface", buffer=5.0, complete=1)
    print(f"[p_interface] {obj} ({chain_a} vs {chain_b}): {len(iface)} interface residues (dASA >= {cutoff} A^2).")


def p_align(mobile: str, target: str) -> None:
    """Align two structures on CA atoms and color target (blue) vs mobile (vermilion)."""
    p_scene()
    res = cmd.align(f"({mobile}) and name CA", f"({target}) and name CA")
    cmd.hide("everything", f"({mobile}) or ({target})")
    cmd.show("cartoon", f"({mobile}) or ({target})")
    cmd.color("p_ss_helix", target)
    cmd.set_color("p_mobile", [0.835, 0.369, 0.000])  # #D55E00 vermilion
    cmd.color("p_mobile", mobile)
    cmd.zoom(f"({mobile}) or ({target})", buffer=4.0, complete=1)
    print(f"[p_align] {mobile} -> {target}: RMSD = {res[0]:.3f} A over {res[1]} aligned CA atoms.")


def p_lock() -> None:
    """Save current camera view for pixel-matched multi-view screenshots."""
    global _LOCKED_VIEW
    _LOCKED_VIEW = cmd.get_view()
    print("[p_lock] Camera view locked.")


def p_apply() -> None:
    """Restore previously locked camera view."""
    assert _LOCKED_VIEW is not None, "No view locked yet. Position camera and run: p_lock"
    cmd.set_view(_LOCKED_VIEW)
    print("[p_apply] Locked camera view restored.")


def p_shot(out_path: str, width: int = 1600, height: int = 1200, ray: int = 1) -> None:
    """Save a crisp 300 DPI white-background PNG screenshot (ray=0 instant, ray=1 ray-traced)."""
    path = Path(out_path).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    cmd.png(str(path), width=int(width), height=int(height), dpi=300, ray=int(ray))
    print(f"[p_shot] Saved {path} ({width}x{height}, ray={int(ray)}).")


def p_3views(obj: str = "", out_prefix: str = "pymol_view", dx_path: str = "", limit: float = 5.0, ray: int = 1) -> None:
    """Lock current camera view and save secondary, hydrophobic, and (optional) APBS electrostatic PNGs."""
    obj = _default_obj(obj)
    p_lock()
    p_ss(obj)
    p_apply()
    p_shot(f"{out_prefix}_secondary.png", ray=ray)

    p_hphob(obj)
    p_apply()
    p_shot(f"{out_prefix}_hydrophobic.png", ray=ray)

    if dx_path:
        p_esp(obj, dx_path=dx_path, limit=limit)
        p_apply()
        p_shot(f"{out_prefix}_electrostatic.png", ray=ray)
    print(f"[p_3views] Done with prefix '{out_prefix}'.")


def _next_apbs_dime(length: float, max_spacing: float, current: int) -> int:
    """Return smallest valid APBS mg-auto grid size (32*k + 1 >= 65) with spacing <= max_spacing."""
    k = max(2, math.ceil((length / max_spacing) / 32.0))
    return max(current, 32 * k + 1)


def p_apbs(
    name: str,
    structure_file: str,
    out_dir: str = ".scratch/apbs_exam",
    ph: float = 7.4,
    salt: float = 0.15,
    max_spacing: float = 0.50,
) -> None:
    """Run audit-compliant PDB2PQR + APBS (0.15 M salt, <=0.50 A grid) and load protonated .pqr + .dx."""
    src = Path(structure_file).expanduser().resolve()
    assert src.exists(), f"Missing structure file: {src}"
    ph = float(ph)
    salt = float(salt)
    max_spacing = float(max_spacing)
    work = Path(out_dir).expanduser().resolve() / name
    work.mkdir(parents=True, exist_ok=True)
    pdb_path = work / f"{name}.pdb"
    pqr_path = work / f"{name}.pqr"
    in_path = work / f"{name}.in"
    dx_path = work / f"{name}.dx"

    # Strip non-protein atoms and write clean PDB for PDB2PQR
    cmd.load(str(src), f"{name}_src")
    cmd.remove(f"({name}_src) and not polymer.protein")
    cmd.save(str(pdb_path), f"{name}_src")
    cmd.delete(f"{name}_src")

    subprocess.run(
        ["pdb2pqr", "--ff=PARSE", f"--with-ph={ph}", "--apbs-input", str(in_path), str(pdb_path), str(pqr_path)],
        check=True,
        cwd=work,
    )

    # Inject physiological salt (pdb2pqr --apbs-input defaults to 0 M!)
    txt = in_path.read_text(encoding="utf-8")
    if "ion charge" not in txt:
        ion_block = (
            f"    ion charge +1 conc {salt} radius 2.0\n"
            f"    ion charge -1 conc {salt} radius 2.0\n"
        )
        txt = txt.replace("    temp ", f"{ion_block}    temp ", 1)

    # Enforce fine-grid spacing <= max_spacing by bumping dime to next 32*k + 1 if needed
    dm = re.search(r"dime\s+(\d+)\s+(\d+)\s+(\d+)", txt)
    fm = re.search(r"fglen\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", txt)
    if dm and fm:
        dims = [int(d) for d in dm.groups()]
        fglens = [float(f) for f in fm.groups()]
        new_dims = [_next_apbs_dime(f, max_spacing, d) for d, f in zip(dims, fglens)]
        if new_dims != dims:
            txt = re.sub(
                r"dime\s+\d+\s+\d+\s+\d+",
                f"dime {new_dims[0]} {new_dims[1]} {new_dims[2]}",
                txt,
                count=1,
            )
            print(f"[p_apbs] Bumped dime {dims} -> {new_dims} to keep fine-grid spacing <= {max_spacing:.2f} A.")
            dims = new_dims
        spacings = [f / (d - 1) for d, f in zip(dims, fglens)]
        print(f"[p_apbs] Fine-grid spacing (A): x={spacings[0]:.3f}, y={spacings[1]:.3f}, z={spacings[2]:.3f}")
    in_path.write_text(txt, encoding="utf-8")

    # Remove stale .dx files so re-runs never load a previous grid
    for old_dx in work.glob("*.dx"):
        old_dx.unlink()

    subprocess.run(["apbs", in_path.name], check=True, cwd=work)
    dx_files = sorted(work.glob("*.dx"))
    assert dx_files, f"No APBS .dx file produced in {work}"
    if dx_files[0] != dx_path:
        dx_files[0].replace(dx_path)

    # Disable other loaded objects (e.g. original model_0 CIF) to prevent surface overlay
    cmd.disable("all")
    cmd.delete(name)
    cmd.load(str(pqr_path), name)
    cmd.orient(name)
    cmd.zoom(name, buffer=3.5, complete=1)
    p_esp(name, str(dx_path))
    print(f"[p_apbs] Loaded protonated {pqr_path.name} + {dx_path.name} (pH={ph}, salt={salt} M).")


def p_help() -> None:
    print(
        "\n=== BT338IU PyMOL Presets ===\n"
        "  p_ss [obj]                             View A: DSSP secondary structure (F1)\n"
        "  p_hphob [obj], [mode=rank|cont]        View B: Eisenberg hydrophobicity (F2)\n"
        "  p_esp [obj], [dx_path], [limit=5]      View C: APBS electrostatic surface\n"
        "  p_plddt [obj]                          AF3 pLDDT bands + console stats (F3)\n"
        "  p_focus <sel>, [obj], [dist=3.5]       Active-site sticks & H-bonds\n"
        "  p_interface [obj], [A], [B], [cut=1]   Dimer/complex interface + H-bonds\n"
        "  p_align <mobile>, <target>             3D alignment + RMSD coloring\n"
        "  p_lock / p_apply                       Lock / restore camera view (F4 / F5)\n"
        "  p_scene                                Re-apply matte white defaults (F6)\n"
        "  p_shot <file.png>, [w=1600], [h=1200]  Save 300 DPI PNG (ray=1|0)\n"
        "  p_3views [obj], [prefix], [dx], [lim]  Lock + export all 3 views at once\n"
        "  p_apbs <name>, <cif|pdb>, [out_dir]    PDB2PQR + APBS (0.15 M) + load PQR\n"
        "  p_help                                 Show this summary\n"
    )


for _fn in (p_scene, p_ss, p_hphob, p_esp, p_plddt, p_focus, p_interface,
            p_align, p_lock, p_apply, p_shot, p_3views, p_apbs, p_help):
    cmd.extend(_fn.__name__, _fn)

cmd.set_key("F1", p_ss)
cmd.set_key("F2", p_hphob)
cmd.set_key("F3", p_plddt)
cmd.set_key("F4", p_lock)
cmd.set_key("F5", p_apply)
cmd.set_key("F6", p_scene)

p_scene()
p_help()
