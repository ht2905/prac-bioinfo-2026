# BT338IU PyMOL Presets — Exam Quick Sheet

Script: [pymol_presets.py](pymol_presets.py) (reuses [color_h.py](../lectures/lecture-02-03/scripts/color_h.py) and [InterfaceResidues.py](../lectures/lecture-02-03/scripts/InterfaceResidues.py)).

## Launch

```bash
# Open a structure with presets auto-loaded (Linux/Wayland GUI)
QT_QPA_PLATFORM=xcb mamba run -n sbvs pymol -r final-exam/pymol_presets.py path/to/model_0.cif

# Or inside an already-open PyMOL window
run final-exam/pymol_presets.py
```

## Function Keys (Zero Typing)

| Key | Command | What It Does |
| :--- | :--- | :--- |
| **`F1`** | `p_ss` | View A: Secondary structure (Okabe-Ito blue helix, amber sheet, gray loop) + % counts |
| **`F2`** | `p_hphob` | View B: Eisenberg (1984) hydrophobicity on molecular surface (`surface_solvent=0`) |
| **`F3`** | `p_plddt` | AF3 `pLDDT` bands + prints mean, median, range, `%`, and `<70` residue spans |
| **`F4`** | `p_lock` | Lock current camera angle |
| **`F5`** | `p_apply` | Restore locked camera angle |
| **`F6`** | `p_scene` | Reset clean matte white studio defaults |

## Copy-Paste Recipes

### 1. Full 3-View AF3 + APBS Export (Audit-Compliant)
```text
# 1) Orient your protein nicely in the GUI, then:
p_3views my_prot, final-exam/fig_my_prot

# 2) Run PDB2PQR + APBS with 0.15 M salt, auto-load protonated .pqr + .dx:
p_apbs my_prot, path/to/model_0.cif

# 3) Re-apply the locked camera angle and shoot View C (red=-, white=0, blue=+):
p_apply
p_shot final-exam/fig_my_prot_electrostatic.png
```
*(Optional: add `show_ramp=1` to `p_esp my_prot, path/to/my_prot.dx, 5, 1` to show the colorbar inside PyMOL, or use `p_hphob my_prot, cont` for the continuous teal–cream–ochre hydrophobicity scale.)*

### 2. Active Site / Mutation Zoom + H-Bonds
```text
p_focus resi 265-268
p_shot final-exam/fig_active_site.png
```

### 3. Complex Interface (e.g., Chain A vs B)
```text
p_interface my_complex, A, B
p_shot final-exam/fig_interface.png
```

### 4. 3D Structure Alignment + RMSD
```text
p_align mobile_obj, target_obj
p_shot final-exam/fig_align.png
```

## 3 Audit Traps Prevented Automatically

1. **Electrostatics use `.pqr` (not `.pdb`) + `surface_ramp_above_mode = 1`.** `p_esp` warns loudly if an object has zero hydrogens.
2. **`p_apbs` injects `0.15 M` NaCl** (`pdb2pqr --apbs-input` defaults to `0 M`) and prints the fine-grid spacing (`<= 0.50 Å` check).
3. **`p_hphob` sets `surface_solvent = 0`** — describe it as a **molecular (solvent-excluded) surface**, *not* solvent-accessible surface.
