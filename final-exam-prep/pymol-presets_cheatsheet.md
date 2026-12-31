# BT338IU PyMOL Presets — Exam Quick Sheet

Script: [pymol_presets.py](pymol_presets.py) (reuses [color_h.py](../lectures/lecture-02-03/scripts/color_h.py) and [InterfaceResidues.py](../lectures/lecture-02-03/scripts/InterfaceResidues.py)).

## Launch

```bash
# Open a structure with presets auto-loaded (Linux/Wayland GUI)
QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol -r final-exam-prep/pymol_presets.py path/to/model_0.cif

# Or inside an already-open PyMOL window
run final-exam-prep/pymol_presets.py
```

## Function Keys (Zero Typing)

| Key | Command | What It Does |
| :--- | :--- | :--- |
| **`F1`** | `p_ss` | View A: Secondary structure (Okabe-Ito blue helix, amber sheet, gray loop) + % counts |
| **`F2`** | `p_hphob` | View B: Eisenberg (1984) hydrophobicity on molecular surface (`surface_solvent=0`) |
| **`F3`** | `p_plddt` | AF3 `pLDDT` bands + prints mean, median, range, `%`, and `<=70` residue spans |
| **`F4`** | `p_lock` | Lock current camera angle |
| **`F5`** | `p_apply` | Restore locked camera angle |
| **`F6`** | `p_scene` | Reset clean matte white studio defaults |

## Copy-Paste Recipes

### 1. Full 3-View AF3 + APBS Export (Audit-Compliant)
```text
# 1) Orient your loaded protein (model_0) nicely in the GUI, then:
p_3views , final-exam-prep/fig_my_prot

# 2) Run PDB2PQR + APBS (0.15 M salt, auto-bumps dime <= 0.50 A, disables model_0, loads .pqr + .dx):
p_apbs my_prot, path/to/model_0.cif

# 3) Re-apply the locked camera angle and shoot View C (red=-, white=0, blue=+):
p_apply
p_shot final-exam-prep/fig_my_prot_electrostatic.png
```
*(Optional: add `p_esp my_prot, , 5, 1` before `p_shot` to show the built-in colorbar without reloading `.dx`, or use `p_hphob , cont` for the continuous teal–cream–ochre hydrophobicity scale.)*

### 2. Active Site / Mutation Zoom + H-Bonds
```text
p_focus resi 265-268
p_shot final-exam-prep/fig_active_site.png
```

### 3. Complex Interface (e.g., Chain A vs B)
```text
p_interface my_complex, A, B
p_shot final-exam-prep/fig_interface.png
```

### 4. 3D Structure Alignment + RMSD
```text
p_align mobile_obj, target_obj
p_shot final-exam-prep/fig_align.png
```

## 3 Audit Traps Prevented Automatically

1. **Electrostatics use `.pqr` (not `.pdb`) + `surface_ramp_above_mode = 1`.** `p_esp` warns loudly if an object has zero hydrogens.
2. **`p_apbs` injects `0.15 M` NaCl** (`pdb2pqr --apbs-input` defaults to `0 M`), **auto-bumps `dime`** to keep fine-grid spacing `<= 0.50 Å`, clears stale `.dx` files on re-runs, and disables other loaded objects to prevent surface overlay.
3. **`p_hphob` sets `surface_solvent = 0`** — describe it as a **molecular (solvent-excluded) surface**, *not* solvent-accessible surface.
