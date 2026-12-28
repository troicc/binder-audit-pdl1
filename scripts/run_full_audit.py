import argparse
import json
import math
import re
from pathlib import Path

import mdtraj as md
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.stats import pearsonr, spearmanr

BASE = Path("/home/antigravity/binder_audit_analysis")
B2_DIR = BASE / "boltz2"
AF3_DIR = BASE / "af3" / "unpacked"
MD_DIR = BASE / "md_outputs"
OUT_DIR = BASE / "final_audit"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_LEN = 115
TARGET_RES_OFFSET = 17  # resid 18..132 -> 0-based index 0..114 -> resid = idx + 18
HOTSPOTS = [54, 56, 115]  # Ile54, Tyr56, Met115 (PDB 4ZQK numbering)
EXTENDED_EPITOPE = [19, 20, 54, 56, 66, 68, 113, 115, 117, 121, 122, 123, 124, 125]


def compute_dunbrack_ipsae(pae: np.ndarray, len_a: int, pae_cutoff: float = 10.0):
    """Exact Dunbrack ipSAE (PAE cutoff 10 A, row-wise dynamic d0)."""
    pae = np.asarray(pae, dtype=np.float64)
    ab = pae[:len_a, len_a:]
    ba = pae[len_a:, :len_a]

    def one_dir(mat):
        best = 0.0
        for row in mat:
            valid = row[row < pae_cutoff]
            n0 = len(valid)
            if n0 == 0:
                continue
            d0 = 1.24 * (max(n0, 27) - 15.0) ** (1.0 / 3.0) - 1.8
            d0 = max(1.0, d0)
            score = float(np.mean(1.0 / (1.0 + (valid / d0) ** 2)))
            if score > best:
                best = score
        return best

    s_ab = one_dir(ab)
    s_ba = one_dir(ba)
    inter = np.concatenate([ab.ravel(), ba.ravel()])
    return {
        "ipsae_ab": round(s_ab, 4),
        "ipsae_ba": round(s_ba, 4),
        "ipsae_min": round(min(s_ab, s_ba), 4),
        "ipsae_max": round(max(s_ab, s_ba), 4),
        "min_inter_pae": round(float(inter.min()), 2),
        "mean_inter_pae": round(float(inter.mean()), 2),
    }


def extract_ca_coords_cif(cif_path: Path):
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure("m", str(cif_path))
    model = next(struct.get_models())
    chains = list(model.get_chains())
    # Chain A = target (115), Chain B = binder
    ca_a, ca_b = [], []
    for ch in chains:
        cas = [res["CA"].get_coord() for res in ch if "CA" in res]
        if len(cas) == TARGET_LEN and not ca_a:
            ca_a = np.array(cas, dtype=np.float64)
        else:
            ca_b = np.array(cas, dtype=np.float64)
    return ca_a, ca_b


def kabsch_pose_rmsd(ref_a, ref_b, mob_a, mob_b):
    """Superpose mob_a onto ref_a (Kabsch), then compute RMSD(mob_b_aligned, ref_b)."""
    if len(ref_a) != len(mob_a) or len(ref_b) != len(mob_b):
        return np.nan
    c_ref = ref_a.mean(axis=0)
    c_mob = mob_a.mean(axis=0)
    P = mob_a - c_mob
    Q = ref_a - c_ref
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    mob_b_aligned = (mob_b - c_mob) @ R.T + c_ref
    diff = mob_b_aligned - ref_b
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def seq_identity(s1: str, s2: str) -> float:
    from Bio.Align import PairwiseAligner
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1.0
    aligner.mismatch_score = 0.0
    aligner.open_gap_score = -1.0
    aligner.extend_gap_score = -0.5
    score = aligner.score(s1, s2)
    return float(score / max(len(s1), len(s2)))


def parse_md_log(log_path: Path):
    import io
    text = log_path.read_text()
    has_nan = "nan" in text.lower() or "inf" in text.lower()
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return {"n_log_rows": 0, "has_nan": has_nan}
    # OpenMM StateDataReporter writes header starting with #"Step",...
    lines[0] = lines[0].lstrip("#")
    df = pd.read_csv(io.StringIO("\n".join(lines)))
    df.columns = [c.strip().strip('"') for c in df.columns]

    temp_col = next((c for c in df.columns if "temp" in c.lower()), None)
    pe_col = next((c for c in df.columns if "potential" in c.lower()), None)
    speed_col = next((c for c in df.columns if "speed" in c.lower()), None)
    step_col = next((c for c in df.columns if "step" in c.lower()), None)

    # Filter out step 0 speed=0 when taking median speed
    speed_vals = df[speed_col][df[speed_col] > 0] if speed_col and len(df) else pd.Series([], dtype=float)
    final_step = int(df[step_col].iloc[-1]) if step_col and len(df) else None
    # 4 fs timestep (HMR) -> steps * 4e-6 ns
    total_ns = round(final_step * 4e-6, 2) if final_step else None

    return {
        "n_log_rows": len(df),
        "has_nan": has_nan,
        "final_step": final_step,
        "total_time_ns": total_ns,
        "temp_mean_K": round(float(df[temp_col].mean()), 2) if temp_col and len(df) else None,
        "temp_std_K": round(float(df[temp_col].std()), 2) if temp_col and len(df) else None,
        "pe_mean_kJ": round(float(df[pe_col].mean()), 1) if pe_col and len(df) else None,
        "pe_std_kJ": round(float(df[pe_col].std()), 1) if pe_col and len(df) else None,
        "speed_ns_day": round(float(speed_vals.median()), 1) if len(speed_vals) else None,
    }


def analyze_md_trajectory(design_id: str):
    top_path = MD_DIR / f"{design_id}_protein_top.pdb"
    dcd_path = MD_DIR / f"{design_id}_protein.dcd"
    log_path = MD_DIR / f"{design_id}.log"

    log_stats = parse_md_log(log_path)
    traj = md.load(str(dcd_path), top=str(top_path))
    top = traj.topology

    chains = list(top.chains)
    assert len(chains) == 2, f"{design_id}: expected 2 chains, got {len(chains)}"
    ch0_res = list(chains[0].residues)
    ch1_res = list(chains[1].residues)
    assert len(ch0_res) == TARGET_LEN, f"{design_id}: chain 0 len {len(ch0_res)} != {TARGET_LEN}"

    target_atoms = top.select("chainid 0")
    binder_atoms = top.select("chainid 1")
    target_ca = top.select("chainid 0 and name CA")
    binder_ca = top.select("chainid 1 and name CA")

    # Check PBC jump & apply exact fractional + 27-neighbor Minimum-Image PBC unwrapping
    def com_dist_series(t):
        ca_t = t.xyz[:, target_ca, :].mean(axis=1)
        ca_b = t.xyz[:, binder_ca, :].mean(axis=1)
        return np.linalg.norm(ca_b - ca_t, axis=1) * 10.0  # nm -> A

    raw_com = com_dist_series(traj)
    pbc_jumped_raw = bool((raw_com.max() - raw_com.min()) > 15.0)
    has_unitcell = traj.unitcell_vectors is not None

    if has_unitcell:
        neighbor_shifts = np.array(
            [[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)],
            dtype=np.float64,
        )
        xyz = traj.xyz.copy()
        for f in range(traj.n_frames):
            box = traj.unitcell_vectors[f].astype(np.float64)  # rows are a, b, c
            box_inv = np.linalg.inv(box)
            ct = xyz[f, target_ca].mean(axis=0).astype(np.float64)
            cb = xyz[f, binder_ca].mean(axis=0).astype(np.float64)
            # Step 1: exact fractional rounding handles arbitrary multi-box drift
            delta_frac = (cb - ct) @ box_inv
            base_shift = (-np.round(delta_frac)) @ box
            cb0 = cb + base_shift
            # Step 2: check all 27 neighboring lattice images (exact for triclinic/octahedral boxes)
            cand_shifts = neighbor_shifts @ box
            dists = np.linalg.norm((cb0 + cand_shifts) - ct, axis=1)
            best_extra = cand_shifts[np.argmin(dists)]
            xyz[f, binder_atoms] += (base_shift + best_extra).astype(np.float32)
        traj.xyz = xyz

    post_com = com_dist_series(traj)
    pbc_clean = bool((post_com.max() - post_com.min()) < 15.0)

    # Align trajectory on Target Chain A CA (frame 0 as reference)
    traj_on_target = traj.superpose(traj, frame=0, atom_indices=target_ca)

    # Compute RMSDs (convert nm -> Angstrom)
    # 1. Target backbone stability
    diff_t = traj_on_target.xyz[:, target_ca, :] - traj_on_target.xyz[0:1, target_ca, :]
    target_rmsd_A = np.sqrt(np.mean(np.sum(diff_t ** 2, axis=2), axis=1)) * 10.0

    # 2. Binder Pose / Interface RMSD (aligned on Target CA, measured on Binder CA)
    diff_b_pose = traj_on_target.xyz[:, binder_ca, :] - traj_on_target.xyz[0:1, binder_ca, :]
    pose_rmsd_A = np.sqrt(np.mean(np.sum(diff_b_pose ** 2, axis=2), axis=1)) * 10.0

    # 3. Binder Internal Fold RMSD (aligned on Binder CA itself)
    traj_on_binder = traj.superpose(traj, frame=0, atom_indices=binder_ca)
    diff_b_fold = traj_on_binder.xyz[:, binder_ca, :] - traj_on_binder.xyz[0:1, binder_ca, :]
    binder_fold_rmsd_A = np.sqrt(np.mean(np.sum(diff_b_fold ** 2, axis=2), axis=1)) * 10.0

    # 4. Binder RMSF (in Angstrom) in target-aligned frame
    mean_b_xyz = traj_on_target.xyz[500:, binder_ca, :].mean(axis=0, keepdims=True)
    binder_rmsf_A = np.sqrt(np.mean(np.sum((traj_on_target.xyz[500:, binder_ca, :] - mean_b_xyz) ** 2, axis=2), axis=0)) * 10.0

    # 5. Disulfide Cys40-Cys114 SG-SG distance (0-based resid 40-18=22, 114-18=96)
    sg40 = top.select("chainid 0 and resid 22 and name SG")
    sg114 = top.select("chainid 0 and resid 96 and name SG")
    if len(sg40) == 1 and len(sg114) == 1:
        ss_dist_A = md.compute_distances(traj_on_target, [[sg40[0], sg114[0]]])[:, 0] * 10.0
        ss_mean, ss_max = float(ss_dist_A.mean()), float(ss_dist_A.max())
    else:
        ss_mean, ss_max = np.nan, np.nan

    # 6. Residue-residue minimum heavy-atom contacts (Chain 0 vs Chain 1)
    # Use md.compute_contacts with scheme='closest-heavy' for exact inter-chain contacts
    n_t = len(ch0_res)
    n_b = len(ch1_res)
    pairs = [(i, n_t + j) for i in range(n_t) for j in range(n_b)]
    # Subsample 200 frames (every 5th frame = 50 ps) for full all-pair contact matrix, fast & exact!
    stride = max(1, traj_on_target.n_frames // 200)
    t_sub = traj_on_target[::stride]
    dists_nm, pair_arr = md.compute_contacts(t_sub, contacts=pairs, scheme="closest-heavy", periodic=False)
    dists_A = dists_nm * 10.0  # shape (n_sub, n_t * n_b)
    dists_3d = dists_A.reshape(t_sub.n_frames, n_t, n_b)

    # Native contacts in frame 0 (< 4.5 A)
    native_mask = dists_3d[0] < 4.5
    n_native_contacts = int(native_mask.sum())
    if n_native_contacts > 0:
        fnat_series = (dists_3d[:, native_mask] < 4.5).mean(axis=1)
    else:
        fnat_series = np.zeros(t_sub.n_frames)
    total_contacts_series = (dists_3d < 4.5).sum(axis=(1, 2))

    # Hotspot minimum distance to ANY binder residue (< 4.5 A = in contact)
    hotspot_stats = {}
    hotspot_barcode = {}
    for hs_pdb in HOTSPOTS:
        idx_t = hs_pdb - 18
        min_d_series = dists_3d[:, idx_t, :].min(axis=1)  # (n_sub,)
        in_contact = min_d_series < 4.5
        hotspot_stats[f"A{hs_pdb}_occ_pct"] = round(float(in_contact.mean() * 100.0), 1)
        hotspot_stats[f"A{hs_pdb}_min_d_mean"] = round(float(min_d_series.mean()), 2)
        # Downsample to 100 bins (0.1 ns each) for crisp barcode visualization
        bins = np.array_split(in_contact.astype(float), 100)
        hotspot_barcode[f"A{hs_pdb}"] = [round(float(b.mean()), 2) for b in bins]

    # Extended PD-1 epitope contact occupancy (how many PD-1 epitope residues stay contacted)
    ext_occ = {}
    for ep_pdb in EXTENDED_EPITOPE:
        idx_t = ep_pdb - 18
        min_d = dists_3d[:, idx_t, :].min(axis=1)
        ext_occ[f"A{ep_pdb}"] = round(float((min_d < 4.5).mean() * 100.0), 1)

    # 7. Inter-chain H-bonds (Baker-Hubbard on 100 frames)
    t_hb = traj_on_target[::max(1, traj_on_target.n_frames // 100)]
    hbonds_all = md.baker_hubbard(t_hb, freq=0.1, periodic=False)
    target_set = set(target_atoms.tolist())
    binder_set = set(binder_atoms.tolist())
    inter_hbonds_persistent = 0
    for d, h, a in hbonds_all:
        if (d in target_set and a in binder_set) or (d in binder_set and a in target_set):
            inter_hbonds_persistent += 1
    # Count average instantaneous inter-chain H-bonds per frame (using persistent pool or direct geometry)
    # Quick exact count on 50 frames
    hb_counts = []
    for fi in range(0, t_hb.n_frames, 2):
        hbs = md.baker_hubbard(t_hb[fi], freq=0.5, periodic=False)
        cnt = sum(1 for d, h, a in hbs if (d in target_set and a in binder_set) or (d in binder_set and a in target_set))
        hb_counts.append(cnt)

    # 8. Interface Buried Surface Area (BSA = (SASA_A + SASA_B - SASA_AB)/2) in A^2 on 50 frames
    t_sasa = traj_on_target[::max(1, traj_on_target.n_frames // 50)]
    sasa_ab = md.shrake_rupley(t_sasa, mode="residue").sum(axis=1) * 100.0  # nm^2 -> A^2
    sasa_a = md.shrake_rupley(t_sasa.atom_slice(target_atoms), mode="residue").sum(axis=1) * 100.0
    sasa_b = md.shrake_rupley(t_sasa.atom_slice(binder_atoms), mode="residue").sum(axis=1) * 100.0
    bsa_series = 0.5 * (sasa_a + sasa_b - sasa_ab)

    # 9. Binder Secondary Structure (DSSP on frame 0 and last frame)
    dssp = md.compute_dssp(traj_on_target.atom_slice(binder_atoms)[::max(1, traj_on_target.n_frames // 20)], simplified=True)
    helix_frac = float((dssp == "H").mean() * 100.0)
    sheet_frac = float((dssp == "E").mean() * 100.0)
    coil_frac = float((dssp == "C").mean() * 100.0)

    # Downsample RMSD curves to 100 points (0.1 ns resolution) for JSON plotting
    idx_100 = np.linspace(0, traj.n_frames - 1, 100, dtype=int)
    time_ns_100 = np.round(np.linspace(0.0, 10.0, 100), 2).tolist()
    fnat_100 = np.interp(np.linspace(0, len(fnat_series) - 1, 100), np.arange(len(fnat_series)), fnat_series)

    half = traj.n_frames // 2
    half_sub = len(fnat_series) // 2

    summary = {
        "design_id": design_id,
        "n_frames": int(traj.n_frames),
        "pbc_jumped_raw": pbc_jumped_raw,
        "pbc_clean_post": pbc_clean,
        "com_dist_mean_A": round(float(post_com.mean()), 2),
        "com_dist_std_A": round(float(post_com.std()), 2),
        "target_rmsd_mean_A": round(float(target_rmsd_A.mean()), 2),
        "binder_fold_rmsd_mean_A": round(float(binder_fold_rmsd_A.mean()), 2),
        "binder_fold_rmsd_last5ns_A": round(float(binder_fold_rmsd_A[half:].mean()), 2),
        "pose_rmsd_all_mean_A": round(float(pose_rmsd_A.mean()), 2),
        "pose_rmsd_last5ns_mean_A": round(float(pose_rmsd_A[half:].mean()), 2),
        "pose_rmsd_last5ns_std_A": round(float(pose_rmsd_A[half:].std()), 2),
        "pose_rmsd_max_A": round(float(pose_rmsd_A.max()), 2),
        "pose_rmsd_final_A": round(float(pose_rmsd_A[-1]), 2),
        "binder_rmsf_mean_A": round(float(binder_rmsf_A.mean()), 2),
        "binder_rmsf_max_A": round(float(binder_rmsf_A.max()), 2),
        "n_native_contacts": n_native_contacts,
        "fnat_all_mean": round(float(fnat_series.mean()), 3),
        "fnat_last5ns_mean": round(float(fnat_series[half_sub:].mean()), 3),
        "contacts_mean": round(float(total_contacts_series.mean()), 1),
        "bsa_mean_A2": round(float(bsa_series.mean()), 1),
        "bsa_last5ns_A2": round(float(bsa_series[len(bsa_series)//2:].mean()), 1),
        "hbonds_persistent_gt10pct": int(inter_hbonds_persistent),
        "hbonds_mean_per_frame": round(float(np.mean(hb_counts)), 2),
        "disulfide_SG_mean_A": round(ss_mean, 2),
        "disulfide_SG_max_A": round(ss_max, 2),
        "dssp_helix_pct": round(helix_frac, 1),
        "dssp_sheet_pct": round(sheet_frac, 1),
        "dssp_coil_pct": round(coil_frac, 1),
        **hotspot_stats,
        **log_stats,
    }
    hotspot_mean_occ = round(float(np.mean([hotspot_stats[f"A{h}_occ_pct"] for h in HOTSPOTS])), 1)
    summary["hotspot_mean_occ_pct"] = hotspot_mean_occ

    timeseries = {
        "time_ns": time_ns_100,
        "pose_rmsd_A": np.round(pose_rmsd_A[idx_100], 3).tolist(),
        "fold_rmsd_A": np.round(binder_fold_rmsd_A[idx_100], 3).tolist(),
        "target_rmsd_A": np.round(target_rmsd_A[idx_100], 3).tolist(),
        "fnat": np.round(fnat_100, 3).tolist(),
        "hotspot_barcode": hotspot_barcode,
        "extended_epitope_occ": ext_occ,
        "binder_rmsf_A": np.round(binder_rmsf_A, 2).tolist(),
    }
    return summary, timeseries


def _analyze_md_worker(args_tuple):
    global MD_DIR
    did, md_dir_str = args_tuple
    MD_DIR = Path(md_dir_str)
    return analyze_md_trajectory(did)


def main():
    global BASE, B2_DIR, AF3_DIR, MD_DIR, OUT_DIR
    ap = argparse.ArgumentParser(description="End-to-end multi-generator binder audit (RFD / BindCraft / Flow Matching).")
    ap.add_argument("--base-dir", type=str, default=str(BASE), help="Root directory containing Stage 1-3 outputs")
    args = ap.parse_args()
    BASE = Path(args.base_dir)
    B2_DIR = BASE / "boltz2"
    AF3_DIR = BASE / "af3" / "unpacked"
    MD_DIR = BASE / "md_outputs"
    OUT_DIR = BASE / "final_audit"
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("=== 1. Loading Stage 1A (RFdiffusion), Stage 1B (BindCraft) & Optional Stage 1C (Flow Matching) ===")
    rfd_df = pd.read_csv(BASE / "rfdiffusion_all_metrics.csv")
    bc_final = pd.read_csv(BASE / "bindcraft_final_stats.csv")
    bc_traj = pd.read_csv(BASE / "bindcraft_trajectory_stats.csv")
    bc_mpnn = pd.read_csv(BASE / "bindcraft_mpnn_stats.csv")
    bc_fail = pd.read_csv(BASE / "bindcraft_failure_csv.csv")

    rfd_stats = {
        "total_backbones": 50,
        "total_sequences": len(rfd_df),
        "any_free_cys": bool(rfd_df["sequence"].str.contains("C").any()),
        "af2_iptm_mean": round(float(rfd_df["af2_iptm"].mean()), 4),
        "af2_iptm_max": round(float(rfd_df["af2_iptm"].max()), 4),
        "pass_iptm_06": int((rfd_df["af2_iptm"] >= 0.6).sum()),
        "pass_iptm_07": int((rfd_df["af2_iptm"] >= 0.7).sum()),
        "pass_iptm_08": int((rfd_df["af2_iptm"] >= 0.8).sum()),
        "pass_ipae_10": int((rfd_df["af2_i_pae"] <= 10.0).sum()),
        "pass_ipae_5": int((rfd_df["af2_i_pae"] <= 5.0).sum()),
        "unique_bb_ge_075": int(rfd_df.loc[rfd_df["af2_iptm"] >= 0.75, "backbone_pdb"].nunique()) if "backbone_pdb" in rfd_df.columns else None,
        "mean_ala_pct": round(float(rfd_df["sequence"].apply(lambda s: 100.0 * str(s).count("A") / max(len(str(s)), 1)).mean()), 1),
    }
    bc_stats = {
        "total_trajectories": len(bc_traj),
        "total_mpnn_evaluated": len(bc_mpnn),
        "total_accepted": len(bc_final),
        "unique_accepted_backbones": int(bc_final["Design"].str.replace(r"_mpnn\d+$", "", regex=True).nunique()),
        "traj_to_accepted_rate_pct": round(100.0 * len(bc_final) / max(len(bc_traj), 1), 1),
        "mpnn_to_accepted_rate_pct": round(100.0 * len(bc_final) / max(len(bc_mpnn), 1), 1),
        "af2_iptm_mean": round(float(bc_final["Average_i_pTM"].mean()), 4),
        "af2_iptm_max": round(float(bc_final["Average_i_pTM"].max()), 4),
        "mean_dG": round(float(bc_final["Average_dG"].mean()), 2) if "Average_dG" in bc_final.columns else None,
        "mean_shape_comp": round(float(bc_final["Average_ShapeComplementarity"].mean()), 3) if "Average_ShapeComplementarity" in bc_final.columns else None,
        "failure_breakdown": bc_fail.iloc[0].to_dict() if len(bc_fail) else {},
    }

    # Optional Stage 1C: Proteina-Complexa Flow Matching (+ Poly-Ala Causal Ablation & ODE Convergence)
    fm_stats = None
    fm_csv = BASE / "flowmatching_all_metrics.csv"
    if fm_csv.exists():
        fm_df = pd.read_csv(fm_csv)
        fm_zero_cys = fm_df[~fm_df["sequence"].astype(str).str.contains("C", na=False)]
        fm_ala = fm_df["sequence"].apply(lambda s: 100.0 * str(s).count("A") / max(len(str(s)), 1))
        fm_stats = {
            "model": "Proteina-Complexa (Partially Latent All-Atom Flow Matching)",
            "total_generated": int(len(fm_df)),
            "zero_cys_count": int(len(fm_zero_cys)),
            "natural_cys_pct": round(100.0 * float((fm_df["sequence"].astype(str).str.contains("C", na=False)).mean()), 1),
            "af2_iptm_mean": round(float(fm_df["af2_iptm"].mean()), 4),
            "af2_iptm_max": round(float(fm_df["af2_iptm"].max()), 4),
            "pass_iptm_06": int((fm_df["af2_iptm"] >= 0.6).sum()),
            "pass_iptm_07": int((fm_df["af2_iptm"] >= 0.7).sum()),
            "pass_iptm_08": int((fm_df["af2_iptm"] >= 0.8).sum()),
            "pass_ipae_10": int((fm_df["af2_i_pae"] <= 10.0).sum()),
            "pass_ipae_5": int((fm_df["af2_i_pae"] <= 5.0).sum()),
            "unique_bb_ge_075": int(fm_zero_cys.loc[fm_zero_cys["af2_iptm"] >= 0.75, "backbone_pdb"].nunique()) if "backbone_pdb" in fm_zero_cys.columns else int((fm_zero_cys["af2_iptm"] >= 0.75).sum()),
            "mean_ala_pct": round(float(fm_ala.mean()), 1),
            "mean_gravy": round(float(fm_df["gravy"].mean()), 3) if "gravy" in fm_df.columns else None,
            "mean_raw_clashes_2A": round(float(fm_df["raw_inter_clashes_2A"].mean()), 2) if "raw_inter_clashes_2A" in fm_df.columns else None,
        }
        gen_log_path = BASE / "stage1c_generation_log.json"
        if gen_log_path.exists():
            fm_stats["telemetry"] = json.loads(gen_log_path.read_text())
        mpnn_abl_csv = BASE / "flowmatching_mpnn_ablation_metrics.csv"
        if mpnn_abl_csv.exists():
            abl_df = pd.read_csv(mpnn_abl_csv)
            abl_ala = abl_df["sequence"].apply(lambda s: 100.0 * str(s).count("A") / max(len(str(s)), 1))
            fm_stats["mpnn_ablation"] = {
                "n_sequences": int(len(abl_df)),
                "mean_ala_pct": round(float(abl_ala.mean()), 1),
                "mean_gravy": round(float(abl_df["gravy"].mean()), 3) if "gravy" in abl_df.columns else None,
                "af2_iptm_mean": round(float(abl_df["af2_iptm"].mean()), 4),
                "self_ala_series": [round(float(x), 1) for x in fm_ala.tolist()],
                "self_gravy_series": [round(float(x), 3) for x in fm_df["gravy"].tolist()] if "gravy" in fm_df.columns else [],
                "mpnn_ala_series": [round(float(x), 1) for x in abl_ala.tolist()],
                "mpnn_gravy_series": [round(float(x), 3) for x in abl_df["gravy"].tolist()] if "gravy" in abl_df.columns else [],
            }
        print("Flow Matching (Stage 1C):", {k: v for k, v in fm_stats.items() if k not in ("telemetry", "mpnn_ablation")})

    flow_convergence = {}
    for conv_path in sorted((BASE / "flow_traj").glob("*_flow_convergence.json")) if (BASE / "flow_traj").exists() else []:
        data = json.loads(conv_path.read_text())
        flow_convergence[data.get("tag", conv_path.stem)] = data

    print("RFdiffusion:", rfd_stats)
    print("BindCraft:", {k: v for k, v in bc_stats.items() if k != "failure_breakdown"})

    print("\n=== 2. Computing Exact Boltz-2 Dunbrack ipSAE_min ===")
    b2_df = pd.read_csv(BASE / "boltz2_summary.csv")
    b2_rows = []
    for _, row in b2_df.iterrows():
        did = row["design_id"]
        seq = row["sequence"]
        ddir = B2_DIR / did
        pae_files = list(ddir.glob("pae_*_model_0.npz")) if ddir.exists() else []
        cif_files = list(ddir.glob("*_model_0.cif")) if ddir.exists() else []
        if pae_files:
            npz = np.load(pae_files[0])
            pae_mat = npz["pae"] if "pae" in npz else npz[npz.files[0]]
            ips = compute_dunbrack_ipsae(pae_mat, TARGET_LEN, pae_cutoff=10.0)
        else:
            pre_ipsae = float(row["boltz_ipsae_min"]) if "boltz_ipsae_min" in row and pd.notna(row["boltz_ipsae_min"]) else np.nan
            ips = {
                "ipsae_ab": np.nan,
                "ipsae_ba": np.nan,
                "ipsae_min": pre_ipsae,
                "ipsae_max": np.nan,
                "min_inter_pae": np.nan,
                "mean_inter_pae": np.nan,
            }

        pa = ProteinAnalysis(seq)
        b2_rows.append({
            **row.to_dict(),
            "boltz_ipsae_min": ips["ipsae_min"],
            "boltz_ipsae_max": ips["ipsae_max"],
            "boltz_min_inter_pae": ips["min_inter_pae"],
            "boltz_mean_inter_pae": ips["mean_inter_pae"],
            "boltz_cif": str(cif_files[0]) if cif_files else "",
            "delta_b2_af2_iptm": round(float(row["boltz_iptm"] - row["af2_iptm"]), 4),
            "cys_count": seq.count("C"),
            "ala_pct": round(100.0 * seq.count("A") / max(len(seq), 1), 1),
            "mw_kda": round(pa.molecular_weight() / 1000.0, 2),
            "pI": round(pa.isoelectric_point(), 2),
            "gravy": round(pa.gravy(), 3),
            "net_charge_pH7": round(pa.charge_at_pH(7.4), 2),
        })
    b2_full = pd.DataFrame(b2_rows)
    b2_full.to_csv(OUT_DIR / "boltz2_all43_with_ipsae.csv", index=False)
    print(f"Computed Boltz-2 ipSAE_min for {b2_full['boltz_ipsae_min'].notna().sum()}/{len(b2_full)} candidates")

    # Correlation AF2 vs Boltz-2 (global & per-generator)
    r_af2_b2, p_af2_b2 = spearmanr(b2_full["af2_iptm"], b2_full["boltz_iptm"])
    r_af2_b2_ipsae, _ = spearmanr(b2_full["af2_iptm"], b2_full["boltz_ipsae_min"])
    print(f"AF2 ipTM vs Boltz-2 ipTM Spearman r={r_af2_b2:.3f} (p={p_af2_b2:.4g}); vs Boltz-2 ipSAE_min r={r_af2_b2_ipsae:.3f}")

    # Determine canonical ordered list of active generators
    canonical_order = ["rfdiffusion", "bindcraft", "flowmatching"]
    present_gens = list(b2_full["generator"].dropna().unique())
    ordered_gens = [g for g in canonical_order if g in present_gens] + [g for g in present_gens if g not in canonical_order]

    per_gen_corr = {}
    for gen in ordered_gens:
        sub = b2_full[b2_full["generator"] == gen].dropna(subset=["af2_iptm", "boltz_iptm", "boltz_ipsae_min"])
        if len(sub) >= 3:
            rg_iptm, pg_iptm = spearmanr(sub["af2_iptm"], sub["boltz_iptm"])
            rg_ipsae, pg_ipsae = spearmanr(sub["af2_iptm"], sub["boltz_ipsae_min"])
            per_gen_corr[gen] = {
                "n": int(len(sub)),
                "af2_vs_b2_iptm_spearman": round(float(rg_iptm), 3),
                "af2_vs_b2_iptm_p": round(float(pg_iptm), 4),
                "af2_vs_b2_ipsae_spearman": round(float(rg_ipsae), 3),
                "af2_vs_b2_ipsae_p": round(float(pg_ipsae), 4),
            }

    print("\n=== 3. Merging AF3 Consensus + Computing AF3 <-> Boltz-2 Pose RMSD ===")
    af3_df = pd.read_csv(BASE / "triple_consensus_af3_top15.csv")
    # Separate duplicate seed run rfd_bb03_seq1_2 for reproducibility check
    dup_row = af3_df[af3_df["folder"] == "rfd_bb03_seq1_2"]
    af3_uniq = af3_df[af3_df["folder"] != "rfd_bb03_seq1_2"].copy()

    merged15 = af3_uniq.merge(
        b2_full[[
            "design_id", "sequence", "af2_i_pae_angstrom", "boltz_ptm", "boltz_confidence",
            "boltz_plddt", "boltz_ipsae_min", "boltz_ipsae_max", "boltz_min_inter_pae",
            "boltz_mean_inter_pae", "boltz_cif", "cys_count", "ala_pct", "mw_kda", "pI", "gravy", "net_charge_pH7"
        ]],
        on="design_id",
        how="left",
    )

    pose_rmsds = []
    for _, row in merged15.iterrows():
        af3_cif = Path(str(row.get("cif_path", "")))
        if not af3_cif.exists():
            fdir = AF3_DIR / str(row.get("folder", row["design_id"]))
            hits = list(fdir.glob("*_model_0.cif")) if fdir.exists() else []
            if not hits:
                hits = list((AF3_DIR / f"fold_{str(row.get('folder', row['design_id'])).lower()}").glob("*_model_0.cif"))
            af3_cif = hits[0] if hits else af3_cif
        b2_cif = Path(row["boltz_cif"]) if isinstance(row["boltz_cif"], str) and row["boltz_cif"] else None
        if af3_cif.exists() and b2_cif and b2_cif.exists():
            a1, b1 = extract_ca_coords_cif(af3_cif)
            a2, b2 = extract_ca_coords_cif(b2_cif)
            rmsd = round(kabsch_pose_rmsd(a1, b1, a2, b2), 2)
        else:
            rmsd = np.nan
        pose_rmsds.append(rmsd)
    merged15["af3_vs_boltz2_pose_rmsd_A"] = pose_rmsds
    merged15["delta_af3_b2_iptm"] = (merged15["af3_iptm"] - merged15["boltz_iptm"]).round(4)
    merged15["delta_af3_b2_ipsae"] = (merged15["af3_ipsae_min"] - merged15["boltz_ipsae_min"]).round(4)
    merged15.to_csv(OUT_DIR / "stage2_top15_full_consensus.csv", index=False)

    r_b2_af3_ipsae, _ = spearmanr(merged15["boltz_ipsae_min"], merged15["af3_ipsae_min"])
    print(f"AF3 Consensus (n={len(merged15)}) Boltz-2 ipSAE_min vs AF3 ipSAE_min Spearman r={r_b2_af3_ipsae:.3f}")
    print(merged15[["design_id", "generator", "af2_iptm", "boltz_iptm", "boltz_ipsae_min", "af3_iptm", "af3_ipsae_min", "af3_vs_boltz2_pose_rmsd_A"]].to_string(index=False))

    print("\n=== 4. Running PBC-Safe OpenMM 10 ns MD Analysis ===")
    md_design_ids = sorted([p.name.replace("_protein.dcd", "") for p in MD_DIR.glob("*_protein.dcd")])
    md_summaries = []
    md_timeseries = {}
    from concurrent.futures import ProcessPoolExecutor
    n_workers = min(4, max(1, len(md_design_ids)))
    print(f"  Analyzing {len(md_design_ids)} MD trajectories across {n_workers} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for did, (s, ts) in zip(md_design_ids, ex.map(_analyze_md_worker, [(did, str(MD_DIR)) for did in md_design_ids])):
            print(f"    [OK] {did}: pose_RMSD={s['pose_rmsd_last5ns_mean_A']}A, f_nat={s['fnat_last5ns_mean']}, hot={s['hotspot_mean_occ_pct']}%", flush=True)
            md_summaries.append(s)
            md_timeseries[did] = ts

    md_df = pd.DataFrame(md_summaries)
    # Merge MD with full Stage 1-2 consensus metrics
    master8 = merged15.merge(md_df, on="design_id", how="inner")

    # Add BindCraft Rosetta dG / ShapeComplementarity where available
    bc_map = bc_final.copy()
    bc_map["design_id"] = "bc_" + bc_map["Design"].astype(str)
    bc_cols = [c for c in ["design_id", "Average_dG", "Average_ShapeComplementarity", "Average_dSASA", "Average_n_InterfaceResidues", "Average_n_InterfaceHbonds"] if c in bc_map.columns]
    master8 = master8.merge(bc_map[bc_cols], on="design_id", how="left")

    # Compute transparent multi-objective Pareto & Composite Audit Score (0-100)
    # Four orthogonal pillars using absolute physical anchors:
    s_af3_ipsae = np.clip((master8["af3_ipsae_min"] - 0.50) / 0.35, 0, 1)
    s_b2_ipsae = np.clip((master8["boltz_ipsae_min"] - 0.50) / 0.35, 0, 1)
    s_pose_agree = np.clip((5.0 - master8["af3_vs_boltz2_pose_rmsd_A"].fillna(3.0)) / 4.0, 0, 1)
    pillar_struct = 25.0 * (0.45 * s_af3_ipsae + 0.35 * s_b2_ipsae + 0.20 * s_pose_agree)

    s_md_pose = np.clip((6.0 - master8["pose_rmsd_last5ns_mean_A"]) / 4.5, 0, 1)
    s_md_fold = np.clip((4.0 - master8["binder_fold_rmsd_last5ns_A"]) / 3.0, 0, 1)
    s_md_rmsf = np.clip((3.5 - master8["binder_rmsf_mean_A"]) / 2.5, 0, 1)
    pillar_md_stab = 30.0 * (0.55 * s_md_pose + 0.25 * s_md_fold + 0.20 * s_md_rmsf)

    s_fnat = np.clip((master8["fnat_last5ns_mean"] - 0.30) / 0.60, 0, 1)
    s_hot = np.clip((master8["hotspot_mean_occ_pct"] - 50.0) / 50.0, 0, 1)
    s_bsa = np.clip((master8["bsa_last5ns_A2"] - 500.0) / 500.0, 0, 1)
    pillar_iface = 30.0 * (0.40 * s_fnat + 0.40 * s_hot + 0.20 * s_bsa)

    s_af2 = np.clip((master8["af2_iptm"] - 0.60) / 0.30, 0, 1)
    s_sol = np.clip((0.2 - master8["gravy"]) / 1.0, 0, 1)
    s_hb = np.clip(master8["hbonds_mean_per_frame"] / 5.0, 0, 1)
    pillar_dev = 15.0 * (0.45 * s_af2 + 0.30 * s_sol + 0.25 * s_hb)

    master8["score_struct_25"] = pillar_struct.round(2)
    master8["score_md_stab_30"] = pillar_md_stab.round(2)
    master8["score_iface_30"] = pillar_iface.round(2)
    master8["score_dev_15"] = pillar_dev.round(2)
    master8["audit_composite_score"] = (pillar_struct + pillar_md_stab + pillar_iface + pillar_dev).round(2)

    # Exact Pareto Frontier on 4 core objectives (gated on physical fold stability Fold RMSD <= 2.5 A)
    objs = np.column_stack([
        master8["af3_ipsae_min"].values,
        -master8["pose_rmsd_last5ns_mean_A"].values,
        master8["fnat_last5ns_mean"].values,
        master8["hotspot_mean_occ_pct"].values,
    ])
    fold_ok = master8["binder_fold_rmsd_last5ns_A"].values <= 2.5
    is_pareto = []
    for i in range(len(objs)):
        if not fold_ok[i]:
            is_pareto.append(False)
            continue
        dominated = False
        for j in range(len(objs)):
            if i == j or not fold_ok[j]:
                continue
            if np.all(objs[j] >= objs[i]) and np.any(objs[j] > objs[i]):
                dominated = True
                break
        is_pareto.append(not dominated)
    master8["pareto_optimal"] = is_pareto

    master8 = master8.sort_values("audit_composite_score", ascending=False).reset_index(drop=True)
    master8.insert(0, "final_rank", range(1, len(master8) + 1))

    # Pairwise sequence identity matrix among MD candidates
    seqs = master8["sequence"].tolist()
    ids = master8["design_id"].tolist()
    seq_id_mat = np.zeros((len(seqs), len(seqs)))
    for i in range(len(seqs)):
        for j in range(len(seqs)):
            seq_id_mat[i, j] = 1.0 if i == j else round(seq_identity(seqs[i], seqs[j]), 3)
    max_other_seq_id = [round(float(np.max(np.delete(seq_id_mat[i], i))) * 100.0, 1) for i in range(len(seqs))] if len(seqs) > 1 else [0.0]
    master8["max_pairwise_seq_id_pct"] = max_other_seq_id

    master8.to_csv(OUT_DIR / "stage3_md_master_ranking.csv", index=False)

    print(f"\n================ FINAL TOP {len(master8)} MD-AUDITED RANKING ================")
    disp_cols = [
        "final_rank", "design_id", "generator", "audit_composite_score", "pareto_optimal",
        "af2_iptm", "boltz_ipsae_min", "af3_ipsae_min", "af3_vs_boltz2_pose_rmsd_A",
        "pose_rmsd_last5ns_mean_A", "binder_fold_rmsd_last5ns_A", "fnat_last5ns_mean",
        "hotspot_mean_occ_pct", "bsa_last5ns_A2", "hbonds_mean_per_frame", "temp_mean_K", "has_nan"
    ]
    print(master8[disp_cols].to_string(index=False))

    # Dynamic multi-generator comparison stats across all 4 stages
    def safe_mean(series, ndigits=4):
        s = series.dropna()
        return round(float(s.mean()), ndigits) if len(s) else None

    gen_summary = {}
    for gen in ordered_gens:
        sub43 = b2_full[b2_full["generator"] == gen]
        sub15 = merged15[merged15["generator"] == gen]
        sub8 = master8[master8["generator"] == gen]
        gen_summary[gen] = {
            "n_stage2a": int(len(sub43)),
            "af2_iptm_mean_43": safe_mean(sub43["af2_iptm"], 4),
            "b2_iptm_mean_43": safe_mean(sub43["boltz_iptm"], 4),
            "b2_ipsae_mean_43": safe_mean(sub43["boltz_ipsae_min"], 4),
            "b2_pass_090_pct": round(float((sub43["boltz_iptm"] >= 0.90).mean() * 100.0), 1) if len(sub43) else None,
            "ala_pct_mean_43": safe_mean(sub43["ala_pct"], 1),
            "gravy_mean_43": safe_mean(sub43["gravy"], 3),
            "n_stage2b": int(len(sub15)),
            "af3_iptm_mean_15": safe_mean(sub15["af3_iptm"], 4),
            "af3_ipsae_mean_15": safe_mean(sub15["af3_ipsae_min"], 4),
            "af3_b2_rmsd_mean_15": safe_mean(sub15["af3_vs_boltz2_pose_rmsd_A"], 2),
            "n_stage3_md": int(len(sub8)),
            "md_pose_rmsd_mean_8": safe_mean(sub8["pose_rmsd_last5ns_mean_A"], 2),
            "md_fnat_mean_8": safe_mean(sub8["fnat_last5ns_mean"], 3),
            "md_hotspot_occ_mean_8": safe_mean(sub8["hotspot_mean_occ_pct"], 1),
            "md_bsa_mean_8": safe_mean(sub8["bsa_last5ns_A2"], 1),
            "md_hbonds_mean_8": safe_mean(sub8["hbonds_mean_per_frame"], 2),
            "audit_score_mean_8": safe_mean(sub8["audit_composite_score"], 2),
        }

    master_json = {
        "target": {
            "pdb": "4ZQK",
            "chain": "A",
            "residues": "18-132",
            "length": 115,
            "hotspots": ["Ile54 (A54)", "Tyr56 (A56)", "Met115 (A115)"],
            "disulfide": "Cys40-Cys114",
        },
        "active_generators": ordered_gens,
        "stage1a_rfd": rfd_stats,
        "stage1b_bc": bc_stats,
        "stage1c_fm": fm_stats,
        "generator_comparison": gen_summary,
        "correlations": {
            "af2_vs_b2_iptm_spearman": round(float(r_af2_b2), 3),
            "af2_vs_b2_ipsae_spearman": round(float(r_af2_b2_ipsae), 3),
            "b2_vs_af3_ipsae_spearman": round(float(r_b2_af3_ipsae), 3),
            "per_generator": per_gen_corr,
        },
        "seed_reproducibility": {
            "design_id": "rfd_bb03_seq1",
            "run1_af3_iptm": float(merged15.loc[merged15["design_id"] == "rfd_bb03_seq1", "af3_iptm"].iloc[0]) if (merged15["design_id"] == "rfd_bb03_seq1").any() else None,
            "run2_af3_iptm": float(dup_row["af3_iptm"].iloc[0]) if len(dup_row) else None,
            "run1_ipsae_min": float(merged15.loc[merged15["design_id"] == "rfd_bb03_seq1", "af3_ipsae_min"].iloc[0]) if (merged15["design_id"] == "rfd_bb03_seq1").any() else None,
            "run2_ipsae_min": float(dup_row["af3_ipsae_min"].iloc[0]) if len(dup_row) else None,
        },
        "boltz2_all43": json.loads(b2_full.drop(columns=["boltz_cif"]).to_json(orient="records")),
        "top15_consensus": json.loads(merged15.drop(columns=["cif_path", "boltz_cif"]).to_json(orient="records")),
        "top8_md_ranked": json.loads(master8.drop(columns=["cif_path", "boltz_cif"]).to_json(orient="records")),
        "md_timeseries": md_timeseries,
        "flow_convergence": flow_convergence,
        "seq_identity_matrix": {
            "ids": ids,
            "matrix": np.round(seq_id_mat * 100.0, 1).tolist(),
        },
    }
    (OUT_DIR / "audit_master_summary.json").write_text(json.dumps(master_json, indent=2))
    print(f"\nSaved complete master audit JSON & CSVs to {OUT_DIR}")


if __name__ == "__main__":
    main()
