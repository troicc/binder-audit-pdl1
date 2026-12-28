import os
import subprocess

BASE = "/home/antigravity/binder_audit_analysis/flow_blender"
MESH_DIR = f"{BASE}/meshes"
SHIM_DIR = f"{BASE}/pyshim"
os.makedirs(MESH_DIR, exist_ok=True)
os.makedirs(SHIM_DIR, exist_ok=True)

# Python 3.12 compatibility shim for Ubuntu 24.04 PyMOL 2.5 (imports removed stdlib `imp`)
with open(f"{SHIM_DIR}/imp.py", "w") as f:
    f.write(
        "import importlib.util, importlib.machinery, sys\n"
        "def find_module(name, path=None):\n"
        "    spec = importlib.util.find_spec(name)\n"
        "    return (None, spec.origin if spec else None, ('', '', 0))\n"
        "def load_module(name, file, pathname, description):\n"
        "    return importlib.import_module(name)\n"
    )

VF_XT_PDB = "/home/antigravity/binder_audit_analysis/flow_traj/fm_hero_vf_ode_flow_Xt_traj.pdb"
FM07_AF3  = "/home/antigravity/binder_audit_analysis/af3/unpacked/fm_self_bb07/fold_fm_self_bb07_model_0.cif"
FM07_B2   = "/home/antigravity/binder_audit_analysis/boltz2/fm_self_bb07/fm_self_bb07_model_0.cif"
FM40_AF3  = "/home/antigravity/binder_audit_analysis/af3/unpacked/fm_self_bb40/fold_fm_self_bb40_model_0.cif"
FM40_B2   = "/home/antigravity/binder_audit_analysis/boltz2/fm_self_bb40/fm_self_bb40_model_0.cif"

LOCK_VIEW = "set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 50,150,-20)"
RIBBON_STYLE = """
set cartoon_fancy_helices, 1
set cartoon_fancy_sheets, 1
set cartoon_flat_sheets, 1
set cartoon_helix_radius, 2.25
set cartoon_rect_width, 0.52
set cartoon_rect_length, 1.50
set cartoon_oval_width, 0.35
set cartoon_oval_length, 1.35
set cartoon_loop_radius, 0.34
set cartoon_sampling, 20
set cartoon_smooth_loops, 1
"""


def extract_final_model_pdb(traj_pdb, out_pdb):
    """Extract the final MODEL block cleanly into a standalone single-model PDB.

    CRITICAL: All-Atom Flow Matching trajectories change residue identities (resn)
    and start from dispersed Gaussian noise in MODEL 1 (0/63 peptide bonds).
    Loading the 50-model trajectory into PyMOL with default discrete=0 inherits
    MODEL 1's broken bond graph and mismatched resn table, causing `dss` to fail
    (0 H / 0 S) and `show cartoon` to emit broken wire loops + dashed gaps.
    """
    with open(traj_pdb) as f:
        raw = f.read()
    models = raw.split("MODEL")[1:]
    if not models:
        raise ValueError(f"No MODEL blocks found in {traj_pdb}")
    final_block = models[-1]
    clean_lines = [ln for ln in final_block.splitlines() if ln.startswith(("ATOM", "TER"))]
    with open(out_pdb, "w") as f:
        f.write("\n".join(clean_lines) + "\nEND\n")
    return out_pdb


FINAL_SINGLE_PDB = extract_final_model_pdb(VF_XT_PDB, f"{MESH_DIR}/flow_final_single.pdb")

lines = [
    "reinitialize",
    "set max_threads, 4",
    LOCK_VIEW,
    RIBBON_STYLE,
    # 1. Load clean standalone final Flow Matching frame (MODEL 50) as reference PD-L1 coordinate frame
    f"load {FINAL_SINGLE_PDB}, flow_ref",
    f"save {MESH_DIR}/flow_final_aligned.pdb, flow_ref",
    # Export watertight PD-L1 Chain A surface mesh
    "create pdl1_a, flow_ref and chain A",
    "hide everything",
    "set surface_quality, 1",
    "set solvent_radius, 1.4",
    LOCK_VIEW,
    "show surface, pdl1_a",
    f"save {MESH_DIR}/pdl1_flow_surface.obj, pdl1_a",
    "delete pdl1_a",
    # Export final Flow Matching Chain B sculpted alpha+beta ribbon with intact covalent bonds & DSS
    "create flow_b, flow_ref and chain B",
    "dss flow_b",
    "python",
    "from pymol import cmd",
    "ss_map = {}",
    "cmd.iterate('flow_b and name CA', 'ss_map[int(resi)] = ss', space={'ss_map': ss_map})",
    "ss_str = ''.join(ss_map[r] or 'L' for r in sorted(ss_map))",
    "print(f'[PYMOL-DSS] flow_b ({len(ss_str)} aa): H={ss_str.count(\"H\")} S={ss_str.count(\"S\")} L={ss_str.count(\"L\")} | {ss_str}')",
    "assert ss_str.count('H') + ss_str.count('S') >= 20, f'DSS failed on flow_b: {ss_str}'",
    "python end",
    "hide everything",
    LOCK_VIEW,
    "show cartoon, flow_b",
    f"save {MESH_DIR}/flow_final_ribbon.obj, flow_b",
    "delete flow_b",
]

# 2. Export AF3 & Boltz-2 ribbons for #8 fm_self_bb07 (1.11 A consensus / 1.23 A #1 MD)
#    and fm_self_bb40 (21.09 A Boltz-2 Optimism Trap pose-flip) when available
specs = [
    ("fm07_af3", FM07_AF3, True),
    ("fm07_b2",  FM07_B2,  False),
    ("fm40_af3", FM40_AF3, False),
    ("fm40_b2",  FM40_B2,  False),
]
for tag, cif_path, save_complex_pdb in specs:
    if not os.path.exists(cif_path):
        print(f"[SKIP] Optional CIF not present locally: {cif_path}")
        continue
    lines += [
        f"load {cif_path}, o_{tag}",
        f"align o_{tag} and chain A and name CA, flow_ref and chain A and name CA",
        f"create ob_{tag}, o_{tag} and chain B",
        f"dss ob_{tag}",
        "hide everything",
        LOCK_VIEW,
        f"show cartoon, ob_{tag}",
        f"save {MESH_DIR}/{tag}.obj, ob_{tag}",
        f"save {MESH_DIR}/{tag}.pdb, ob_{tag}",
    ]
    if save_complex_pdb:
        lines.append(f"save {MESH_DIR}/{tag}_complex.pdb, o_{tag}")
    lines += [
        f"delete o_{tag}",
        f"delete ob_{tag}",
    ]

pml_path = f"{BASE}/export_flow_meshes.pml"
with open(pml_path, "w") as f:
    f.write("\n".join(lines) + "\n")

env = os.environ.copy()
env["PYTHONPATH"] = SHIM_DIR + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
env["PATH"] = "/usr/bin:" + env.get("PATH", "")
print("Running PyMOL batch mesh export for Flow Matching suite...")
subprocess.run(["pymol", "-cq", pml_path], env=env, check=True)
for fn in sorted(os.listdir(MESH_DIR)):
    p = os.path.join(MESH_DIR, fn)
    print(f"  {fn:<32} {os.path.getsize(p)/1024:7.1f} KB")
print("ALL FLOW MATCHING MESHES EXPORTED SUCCESSFULLY!")
