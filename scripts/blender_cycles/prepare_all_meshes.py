import os, subprocess

MESH_DIR = "/home/antigravity/binder_audit_analysis/blender_studio/meshes"
MORPH_DIR = f"{MESH_DIR}/morph"
MD_DIR    = f"{MESH_DIR}/md"
ORTH_DIR  = f"{MESH_DIR}/orth"
for d in (MORPH_DIR, MD_DIR, ORTH_DIR):
    os.makedirs(d, exist_ok=True)

AF3_REF = f"{MESH_DIR}/final_af3_aligned.pdb"
MORPH_PDB = "/home/antigravity/binder_audit_analysis/pymol_renders/v5_cinema/morph_rfd_to_af3.pdb"
MD_PDB    = "/home/antigravity/binder_audit_analysis/pymol_renders/rank1_50frames.pdb"
AF3_49_CIF   = "/home/antigravity/binder_audit_analysis/af3/unpacked/rfd_bb49_seq1/fold_rfd_bb49_seq1_model_0.cif"
B2_49_CIF    = "/home/antigravity/binder_audit_analysis/boltz2/rfd_bb49_seq1/rfd_bb49_seq1_model_0.cif"
AF3_FLIP_CIF = "/home/antigravity/binder_audit_analysis/af3/unpacked/bc_pdl1_4zqk_l71_s897918_mpnn2/fold_bc_pdl1_4zqk_l71_s897918_mpnn2_model_0.cif"
B2_FLIP_CIF  = "/home/antigravity/binder_audit_analysis/boltz2/bc_PDL1_4zqk_l71_s897918_mpnn2/bc_PDL1_4zqk_l71_s897918_mpnn2_model_0.cif"

LOCK_VIEW = "set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 50,150,-20)"
RIBBON_STYLE = """
set cartoon_fancy_helices, 1
set cartoon_helix_radius, 2.25
set cartoon_rect_width, 0.52
set cartoon_rect_length, 1.50
set cartoon_loop_radius, 0.34
set cartoon_sampling, 20
set cartoon_smooth_loops, 1
"""

lines = [
    "reinitialize",
    "set max_threads, 4",
    f"load {AF3_REF}, ref",
    LOCK_VIEW,
    RIBBON_STYLE,
]

# 1. Export 12 sculpted morph ribbons (states 1..18 sampled smoothly from morph_rfd_to_af3.pdb)
#    Explicitly copy AF3 helix secondary structure onto poly-glycine morph states so ribbon is thick & sculpted!
morph_states = [1, 2, 3, 5, 6, 8, 9, 11, 13, 15, 17, 18]
lines += [
    f"load {MORPH_PDB}, morph",
    "dss ref",
    # Assign exact twin-helix SS of #1 rfd_bb49_seq1 (residues 2-27 and 32-58) to morph Chain B
    "alter morph and chain B, ss='L'",
    "alter morph and chain B and resi 2-27, ss='H'",
    "alter morph and chain B and resi 32-58, ss='H'",
]
for idx, st in enumerate(morph_states):
    lines += [
        f"create m_{idx:02d}, morph and chain B, {st}, 1",
        "hide everything",
        LOCK_VIEW,
        f"show cartoon, m_{idx:02d}",
        f"save {MORPH_DIR}/morph_{idx:02d}.obj, m_{idx:02d}",
        f"delete m_{idx:02d}",
    ]
lines.append("delete morph")

# 2. Export 24 sculpted MD ribbons (states 1..50 evenly sampled from rank1_50frames.pdb, each Chain A aligned to ref!)
md_states = [int(round(1 + i * 49 / 23.0)) for i in range(24)]
lines += [f"load {MD_PDB}, mdtraj"]
for idx, st in enumerate(md_states):
    lines += [
        f"create mdc_{idx:02d}, mdtraj, {st}, 1",
        f"align mdc_{idx:02d} and chain A and name CA, ref and chain A and name CA",
        f"create mdb_{idx:02d}, mdc_{idx:02d} and chain B",
        f"dss mdb_{idx:02d}",
        # Keep helix SS consistent so ribbon doesn't flicker between loop/helix on terminal wobble
        f"alter mdb_{idx:02d} and resi 2-27, ss='H'",
        f"alter mdb_{idx:02d} and resi 32-58, ss='H'",
        "hide everything",
        LOCK_VIEW,
        f"show cartoon, mdb_{idx:02d}",
        f"save {MD_DIR}/md_{idx:02d}.obj, mdb_{idx:02d}",
        f"save {MD_DIR}/md_{idx:02d}.pdb, mdb_{idx:02d}",
        f"delete mdc_{idx:02d}",
        f"delete mdb_{idx:02d}",
    ]
lines.append("delete mdtraj")

# 3. Export Orthogonal Audit ribbons (AF3 & Boltz-2 for both Rank #1 consensus 0.70 A and Pose-Flip 26.92 A)
orth_specs = [
    ("rank1_af3", AF3_49_CIF),
    ("rank1_b2",  B2_49_CIF),
    ("flip_af3",  AF3_FLIP_CIF),
    ("flip_b2",   B2_FLIP_CIF),
]
for tag, cif_path in orth_specs:
    lines += [
        f"load {cif_path}, o_{tag}",
        f"align o_{tag} and chain A and name CA, ref and chain A and name CA",
        f"create ob_{tag}, o_{tag} and chain B",
        f"dss ob_{tag}",
        "hide everything",
        LOCK_VIEW,
        f"show cartoon, ob_{tag}",
        f"save {ORTH_DIR}/{tag}.obj, ob_{tag}",
        f"save {ORTH_DIR}/{tag}.pdb, ob_{tag}",
        f"delete o_{tag}",
        f"delete ob_{tag}",
    ]

pml_path = "/home/antigravity/binder_audit_analysis/blender_studio/export_all_meshes.pml"
with open(pml_path, "w") as f:
    f.write("\n".join(lines) + "\n")

env = os.environ.copy()
env["PYTHONPATH"] = "/home/antigravity/binder_audit_analysis/pymol_renders/pyshim"
env["PATH"] = "/usr/bin:" + env.get("PATH", "")
print("Running PyMOL batch mesh export...")
subprocess.run(["pymol", "-cq", pml_path], env=env, check=True)
print("ALL MESHES EXPORTED SUCCESSFULLY!")
