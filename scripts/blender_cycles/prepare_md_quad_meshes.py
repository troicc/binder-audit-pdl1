"""Prepare PBC-unwrapped, target-aligned 10 ns MD meshes for the 2x2 3-Paradigm Cycles PBR Cinema.

Panels:
  1. #1  rfd_bb49_seq1               (RFdiffusion Lead   | Pose 1.70 A, Fold 1.16 A, BSA 1008 A^2)
  2. #3  bc_PDL1_4zqk_l61_s608649    (BindCraft Lead     | Pose 1.60 A, Fold 1.37 A, 13.5 H-bonds)
  3. #8  fm_self_bb07                (Flow Matching #1 MD| Pose 1.23 A, Fold 0.77 A, f_nat 90.7%)
  4. #12 bc_PDL1_4zqk_l80_s126955    (MD Unfold Control  | Pose 5.39 A, Fold 4.04 A, Tier 3 Caught)

All 4 trajectories share one canonical PD-L1 Chain A coordinate frame (rfd_bb49 frame 0)
with exact fractional + 27-neighbor minimum-image PBC unwrapping and per-frame standalone
PyMOL DSS ribbon export (so #12 bc_l80 visibly unravels its C-terminal alpha-helix).
"""
import json
import math
import os
import struct
import subprocess
from pathlib import Path

import numpy as np

RAW_DIR = Path("/tmp/md_quad/raw")
WORK_DIR = Path("/tmp/md_quad/work")
MESH_DIR = WORK_DIR / "meshes"
PDB_DIR = WORK_DIR / "pdbs"
MESH_DIR.mkdir(parents=True, exist_ok=True)
PDB_DIR.mkdir(parents=True, exist_ok=True)

N_FRAMES_OUT = 24
TARGET_LEN = 115

SPECS = [
    ("rfd_bb49", "rfd_bb49_seq1", "rfd_bb49_seq1_protein"),
    ("bc_l61",   "bc_PDL1_4zqk_l61_s608649_mpnn1", "bc_l61_protein"),
    ("fm_bb07",  "fm_self_bb07", "fm_bb07_protein"),
    ("bc_l80",   "bc_PDL1_4zqk_l80_s126955_mpnn6", "bc_l80_protein"),
]


def parse_top_pdb(pdb_path: Path):
    """Parse protein_top.pdb atom lines, chain splits, and CA indices."""
    atom_lines = []
    chains = []
    ca_a, ca_b = [], []
    idx_a, idx_b = [], []
    cur_chain_order = []
    for ln in pdb_path.read_text().splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            ch = ln[21]
            if ch not in cur_chain_order:
                cur_chain_order.append(ch)
            is_a = (ch == cur_chain_order[0])
            idx = len(atom_lines)
            atom_lines.append(ln)
            chains.append("A" if is_a else "B")
            aname = ln[12:16].strip()
            if is_a:
                idx_a.append(idx)
                if aname == "CA":
                    ca_a.append(idx)
            else:
                idx_b.append(idx)
                if aname == "CA":
                    ca_b.append(idx)
    assert len(ca_a) == TARGET_LEN, f"{pdb_path}: expected {TARGET_LEN} target CAs, got {len(ca_a)}"
    return atom_lines, np.array(idx_a), np.array(idx_b), np.array(ca_a), np.array(ca_b)


def _cell_to_vectors(a, b, c, alpha_deg, beta_deg, gamma_deg):
    """Convert unit cell lengths (A) and angles (deg) to 3x3 row-vector matrix (A)."""
    # OpenMM DCD stores cos(angle) if in [-1, 1], else degrees
    def to_rad(v):
        if -1.0 <= v <= 1.0:
            return math.acos(max(-1.0, min(1.0, v)))
        return math.radians(v)

    al, be, ga = to_rad(alpha_deg), to_rad(beta_deg), to_rad(gamma_deg)
    ca, cb, cg = math.cos(al), math.cos(be), math.cos(ga)
    sg = math.sin(ga)
    v1 = np.array([a, 0.0, 0.0], dtype=np.float64)
    v2 = np.array([b * cg, b * sg, 0.0], dtype=np.float64)
    cx = c * cb
    cy = c * (ca - cb * cg) / sg
    cz = math.sqrt(max(0.0, c * c - cx * cx - cy * cy))
    v3 = np.array([cx, cy, cz], dtype=np.float64)
    return np.vstack([v1, v2, v3])


def read_dcd_frames(dcd_path: Path, frame_indices: list[int]):
    """Exact CHARMM/OpenMM DCD binary reader extracting selected frames (Angstrom) + unitcell boxes."""
    wanted = set(frame_indices)
    max_idx = max(frame_indices)
    out = {}
    with open(dcd_path, "rb") as f:
        def read_block():
            sz_b = f.read(4)
            if not sz_b:
                return None
            sz = struct.unpack("<i", sz_b)[0]
            data = f.read(sz)
            sz2 = struct.unpack("<i", f.read(4))[0]
            assert sz == sz2, f"DCD block size mismatch: {sz} != {sz2}"
            return data

        hdr = read_block()
        assert hdr[:4] == b"CORD", f"Bad DCD magic: {hdr[:4]}"
        has_unitcell = struct.unpack("<i", hdr[44:48])[0] != 0
        _title = read_block()
        natoms_blk = read_block()
        natoms = struct.unpack("<i", natoms_blk)[0]

        for fi in range(max_idx + 1):
            box = None
            if has_unitcell:
                uc = read_block()
                if uc is None:
                    break
                # CHARMM order: A, gamma, B, beta, alpha, C (6 float64)
                A, gamma, B, beta, alpha, C = struct.unpack("<6d", uc)
                box = _cell_to_vectors(A, B, C, alpha, beta, gamma)
            bx = read_block()
            by = read_block()
            bz = read_block()
            if bx is None or by is None or bz is None:
                break
            if fi in wanted:
                xs = np.frombuffer(bx, dtype="<f4")
                ys = np.frombuffer(by, dtype="<f4")
                zs = np.frombuffer(bz, dtype="<f4")
                xyz = np.column_stack([xs, ys, zs]).astype(np.float64)
                out[fi] = (xyz, box)
    return natoms, out


def unwrap_pbc(xyz: np.ndarray, box: np.ndarray | None, ca_a: np.ndarray, ca_b: np.ndarray, idx_b: np.ndarray):
    """Exact fractional + 27-neighbor minimum-image PBC unwrapping (Angstrom)."""
    if box is None:
        return xyz
    xyz = xyz.copy()
    neighbors = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64)
    box_inv = np.linalg.inv(box)
    ct = xyz[ca_a].mean(axis=0)
    cb = xyz[ca_b].mean(axis=0)
    delta_frac = (cb - ct) @ box_inv
    base_shift = (-np.round(delta_frac)) @ box
    cb0 = cb + base_shift
    cand_shifts = neighbors @ box
    dists = np.linalg.norm((cb0 + cand_shifts) - ct, axis=1)
    best_extra = cand_shifts[int(np.argmin(dists))]
    xyz[idx_b] += (base_shift + best_extra)
    return xyz


def kabsch_align(mob_pts: np.ndarray, ref_pts: np.ndarray):
    """Return rotation R and translation t mapping mob_pts -> ref_pts: (X - c_m) @ R.T + c_r."""
    cm = mob_pts.mean(axis=0)
    cr = ref_pts.mean(axis=0)
    P = mob_pts - cm
    Q = ref_pts - cr
    H = P.T @ Q
    U, _S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    return R, cm, cr


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    diff = a - b
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def write_pdb_frame(atom_lines: list[str], xyz: np.ndarray, out_pdb: Path, binder_only: bool = False):
    """Write single-model PDB with canonical Chain A (18..132) / Chain B numbering."""
    lines_out = []
    cur_ch_order = []
    for ln, (x, y, z) in zip(atom_lines, xyz):
        ch = ln[21]
        if ch not in cur_ch_order:
            cur_ch_order.append(ch)
        is_a = (ch == cur_ch_order[0])
        if binder_only and is_a:
            continue
        new_ch = "A" if is_a else "B"
        resseq = int(ln[22:26].strip())
        if is_a and resseq <= TARGET_LEN:
            resseq = resseq + 17  # normalize 1..115 -> 18..132
        new_ln = f"{ln[:21]}{new_ch}{resseq:4d}{ln[26:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:]}"
        lines_out.append(new_ln)
    lines_out.append("END")
    out_pdb.write_text("\n".join(lines_out) + "\n")


def main():
    sample_indices = [int(round(i * 999 / (N_FRAMES_OUT - 1))) for i in range(N_FRAMES_OUT)]
    canonical_ref_a = None
    telemetry = {"sample_indices": sample_indices, "time_ns": [round(10.0 * idx / 999.0, 2) for idx in sample_indices], "panels": {}}

    pml_lines = [
        "reinitialize",
        "set max_threads, 4",
        "set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 50,150,-20)",
        "set cartoon_fancy_helices, 1",
        "set cartoon_fancy_sheets, 1",
        "set cartoon_flat_sheets, 1",
        "set cartoon_helix_radius, 2.25",
        "set cartoon_rect_width, 0.52",
        "set cartoon_rect_length, 1.50",
        "set cartoon_loop_radius, 0.34",
        "set cartoon_sampling, 18",
        "set cartoon_smooth_loops, 1",
    ]

    for tag, design_id, stem in SPECS:
        top_pdb = RAW_DIR / f"{stem}_top.pdb"
        dcd_path = RAW_DIR / f"{stem}.dcd"
        atom_lines, idx_a, idx_b, ca_a, ca_b = parse_top_pdb(top_pdb)
        natoms, raw_frames = read_dcd_frames(dcd_path, sample_indices)
        assert natoms == len(atom_lines), f"{tag}: natoms {natoms} != {len(atom_lines)}"

        # Unwrap frame 0 and align onto canonical PD-L1 reference frame
        xyz0_raw, box0 = raw_frames[sample_indices[0]]
        xyz0_uw = unwrap_pbc(xyz0_raw, box0, ca_a, ca_b, idx_b)
        if canonical_ref_a is None:
            canonical_ref_a = xyz0_uw[ca_a].copy()
            ref_pdb = WORK_DIR / "canonical_pdl1_ref.pdb"
            write_pdb_frame(atom_lines, xyz0_uw, ref_pdb, binder_only=False)
            # Export watertight PD-L1 surface mesh once
            pml_lines += [
                f"load {ref_pdb}, ref_complex",
                "create pdl1_a, ref_complex and chain A",
                "hide everything",
                "set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 50,150,-20)",
                "set surface_quality, 1",
                "set solvent_radius, 1.4",
                "show surface, pdl1_a",
                f"save {MESH_DIR}/pdl1_md_surface.obj, pdl1_a",
                "delete ref_complex",
                "delete pdl1_a",
            ]

        R0, cm0, cr0 = kabsch_align(xyz0_uw[ca_a], canonical_ref_a)
        xyz0_al = (xyz0_uw - cm0) @ R0.T + cr0
        b_ca_ref = xyz0_al[ca_b].copy()
        a_ca_ref = xyz0_al[ca_a].copy()

        pose_series = []
        fold_series = []
        com_series = []

        for k, fi in enumerate(sample_indices):
            xyz_raw, box = raw_frames[fi]
            xyz_uw = unwrap_pbc(xyz_raw, box, ca_a, ca_b, idx_b)
            # Align frame onto canonical PD-L1 A CA
            Rk, cmk, crk = kabsch_align(xyz_uw[ca_a], canonical_ref_a)
            xyz_al = (xyz_uw - cmk) @ Rk.T + crk

            # Exact Pose RMSD (relative to this complex's frame 0 in target-aligned frame)
            p_rmsd = rmsd(xyz_al[ca_b], b_ca_ref)
            # Exact Fold RMSD (binder aligned onto its own frame 0)
            Rb, cmb, crb = kabsch_align(xyz_al[ca_b], b_ca_ref)
            b_self = (xyz_al[ca_b] - cmb) @ Rb.T + crb
            f_rmsd = rmsd(b_self, b_ca_ref)
            com_d = float(np.linalg.norm(xyz_al[ca_b].mean(0) - xyz_al[ca_a].mean(0)))

            pose_series.append(round(p_rmsd, 2))
            fold_series.append(round(f_rmsd, 2))
            com_series.append(round(com_d, 2))

            fpdb = PDB_DIR / f"{tag}_f{k:02d}.pdb"
            write_pdb_frame(atom_lines, xyz_al, fpdb, binder_only=True)
            obj_out = MESH_DIR / f"{tag}_f{k:02d}.obj"
            pml_lines += [
                f"load {fpdb}, obj_b",
                "dss obj_b",
                "hide everything",
                "set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 50,150,-20)",
                "show cartoon, obj_b",
                f"save {obj_out}, obj_b",
                "delete obj_b",
            ]

        # Save binder frame 0 CA coordinates for bounding box / camera framing
        np.save(WORK_DIR / f"{tag}_ca0.npy", b_ca_ref)
        last5_p = float(np.mean(pose_series[N_FRAMES_OUT // 2:]))
        last5_f = float(np.mean(fold_series[N_FRAMES_OUT // 2:]))
        print(f"[OK] {tag:10s} ({design_id}): COM={np.mean(com_series):.1f}A | last5ns Pose={last5_p:.2f}A | Fold={last5_f:.2f}A | maxPose={max(pose_series):.2f}A")
        telemetry["panels"][tag] = {
            "design_id": design_id,
            "pose_rmsd_A": pose_series,
            "fold_rmsd_A": fold_series,
            "com_dist_A": com_series,
        }

    (WORK_DIR / "md_quad_telemetry.json").write_text(json.dumps(telemetry, indent=2))
    pml_path = WORK_DIR / "export_md_quad.pml"
    pml_path.write_text("\n".join(pml_lines) + "\nquit\n")
    print(f"Running PyMOL headless export ({len(SPECS) * N_FRAMES_OUT} sculpted ribbon meshes + watertight PD-L1)...")
    res = subprocess.run(["/usr/bin/python3", "-m", "pymol", "-cq", str(pml_path)], capture_output=True, text=True)
    if res.returncode != 0:
        print(res.stdout[-1500:])
        print(res.stderr[-1500:])
        raise RuntimeError(f"PyMOL failed with code {res.returncode}")
    n_objs = len(list(MESH_DIR.glob("*.obj")))
    print(f"DONE: Exported {n_objs} watertight OBJ meshes to {MESH_DIR}")


if __name__ == "__main__":
    main()
