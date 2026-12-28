import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

DEFAULT_JSON = Path("/home/antigravity/binder_audit_analysis/final_audit/audit_master_summary.json")
DEFAULT_FIG_DIR = Path("/home/antigravity/binder_audit_analysis/local_render_kit/figures")

# Publication-grade global styling (Nature/Science clean aesthetic)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.0,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})

# Colorblind-safe Okabe-Ito inspired palette
C_RFD = "#0072B2"   # Deep scientific blue
C_BC = "#E69F00"    # Warm amber/orange
C_FM = "#009E73"    # Emerald teal (Stage 1C Flow Matching)
C_GREEN = "#059669" # Threshold / ideal-zone green
C_RED = "#D55E00"   # Vermilion alert
C_PURP = "#CC79A7"  # Muted magenta
C_GRAY = "#64748B"  # Slate gray

GEN_META = {
    "rfdiffusion": {
        "label": "RFdiffusion + SolubleMPNN (L4)",
        "short": "RFD",
        "axis_label": "RFD\n(L4)",
        "color": C_RFD,
        "text_color": C_RFD,
        "marker": "o",
    },
    "bindcraft": {
        "label": "BindCraft Default (A100)",
        "short": "BC",
        "axis_label": "BindCraft\n(A100)",
        "color": C_BC,
        "text_color": "#B45309",
        "marker": "s",
    },
    "flowmatching": {
        "label": "Proteina-Complexa Flow (Self)",
        "short": "FM",
        "axis_label": "Complexa\n(Flow)",
        "color": C_FM,
        "text_color": "#047857",
        "marker": "^",
    },
}

D = None
FIG_DIR = DEFAULT_FIG_DIR


def get_gen_meta(gen: str) -> dict:
    return GEN_META.get(gen, {
        "label": gen,
        "short": gen[:3].upper(),
        "axis_label": gen,
        "color": C_PURP,
        "text_color": C_PURP,
        "marker": "D",
    })


def get_active_gens() -> list[str]:
    gc = D.get("generator_comparison", {})
    if "active_generators" in D:
        return [g for g in D["active_generators"] if g in gc]
    canonical = ["rfdiffusion", "bindcraft", "flowmatching"]
    return [g for g in canonical if g in gc] + [g for g in gc if g not in canonical]


def short_design_id(design_id: str, gen: str) -> str:
    if gen == "rfdiffusion":
        return design_id.replace("rfd_", "")
    if gen == "bindcraft":
        parts = design_id.split("_")
        return parts[3] if len(parts) > 3 else design_id.replace("bc_", "")
    if gen == "flowmatching":
        return design_id.replace("fm_self_", "fm_")
    return design_id[:14]


def save_fig(fig, stem):
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300)
    fig.savefig(FIG_DIR / f"{stem}.svg")
    plt.close(fig)
    print(f"Saved {stem}.png (300 DPI) & .svg")


# ==============================================================================
# FIG 1: Generator Head-to-Head Benchmark, Compute Cost & Developability Trade-off
# ==============================================================================
def make_fig1():
    import matplotlib.gridspec as gridspec

    gens = get_active_gens()
    n_gens = len(gens)
    fig = plt.figure(figsize=(14.8, 9.3))
    outer = gridspec.GridSpec(2, 2, figure=fig, wspace=0.32, hspace=0.36,
                              width_ratios=[1.12, 1.08], height_ratios=[1.0, 1.05])

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Stage 1-3 Grouped Bar Comparison (2 or 3+ generators)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(outer[0, 0])
    gc = D["generator_comparison"]
    labels = ["AF2\nipTM", "Boltz-2\nipSAE_min", "AF3\nipSAE_min", "MD\nf_nat", "Composite\nScore/100"]
    x = np.arange(len(labels))
    total_w = 0.76
    w = total_w / max(n_gens, 1)

    for gi, gen in enumerate(gens):
        m = get_gen_meta(gen)
        g = gc[gen]
        vals = [
            g.get("af2_iptm_mean_43") or 0.0,
            g.get("b2_ipsae_mean_43") or 0.0,
            g.get("af3_ipsae_mean_15") or 0.0,
            g.get("md_fnat_mean_8") or 0.0,
            (g.get("audit_score_mean_8") or 0.0) / 100.0,
        ]
        offset = (gi - (n_gens - 1) / 2.0) * w
        bars = ax.bar(x + offset, vals, w * 0.94, label=m["label"], color=m["color"], edgecolor="white", linewidth=0.8)
        for bar in bars:
            h = bar.get_height()
            if h > 0:
                ax.text(bar.get_x() + bar.get_width() / 2, h + 0.015, f"{h:.2f}",
                        ha="center", va="bottom", fontsize=7.6 if n_gens >= 3 else 8.3)

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylim(0, 1.26 if n_gens >= 3 else 1.15)
    ax.set_ylabel("Mean Normalized Score")
    title_names = " vs ".join(get_gen_meta(g)["short"] for g in gens)
    ax.set_title(f"A. {title_names} Across Audit Stages", loc="left", pad=10)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.legend(frameon=False, fontsize=8.1, loc="upper left", ncol=1)

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Measured Compute Cost & Backbone Efficiency
    # ------------------------------------------------------------------
    inner_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], wspace=0.42)

    cu_entries = [
        ("rfdiffusion", 3.0, 15, "~3 CU\n(1.5 h L4)", "0.20 CU\n(15 hits · 6m)"),
        ("bindcraft", 35.0, 10, "~35 CU\n(3.8 h A100*)", "3.50 CU\n(10 hits · 23m)"),
    ]
    fm_s1 = D.get("stage1c_fm") or {}
    if "flowmatching" in gens and fm_s1:
        tel = fm_s1.get("telemetry") or {}
        fm_cu = float(tel.get("est_50_designs_colab_cu", 4.5))
        fm_hrs = float(tel.get("est_50_designs_gpu_hours", 0.5))
        fm_hits = max(1, int(fm_s1.get("unique_bb_ge_075") or 10))
        gpu_tag = "A100" if "A100" in str(tel.get("gpu_name", "")) else "L4"
        fm_cu_hit = fm_cu / fm_hits
        cu_entries.append((
            "flowmatching",
            fm_cu,
            fm_hits,
            f"~{fm_cu:.1f} CU\n({fm_hrs:.2f} h {gpu_tag})",
            f"{fm_cu_hit:.2f} CU\n({fm_hits} hits)",
        ))

    xs_b = np.arange(len(cu_entries))
    cols_b = [get_gen_meta(e[0])["color"] for e in cu_entries]
    lbls_b = [get_gen_meta(e[0])["axis_label"] for e in cu_entries]

    ax_b1 = fig.add_subplot(inner_b[0, 0])
    cu_vals = [e[1] for e in cu_entries]
    ax_b1.bar(xs_b, cu_vals, width=0.52, color=cols_b, edgecolor="white", linewidth=0.9)
    for i, e in enumerate(cu_entries):
        ax_b1.text(i, e[1] + 1.2, e[3], ha="center", va="bottom",
                   fontsize=7.8 if len(cu_entries) >= 3 else 8.4, fontweight="bold", color=get_gen_meta(e[0])["text_color"])
    ax_b1.set_xticks(xs_b)
    ax_b1.set_xticklabels(lbls_b, fontsize=8.3)
    ax_b1.set_xlim(-0.58, len(cu_entries) - 0.42)
    ax_b1.set_ylim(0, max(cu_vals) * 1.32)
    ax_b1.set_ylabel("Est. Total Compute (Colab CU)")
    ax_b1.grid(axis="y", linestyle="--", alpha=0.35)
    ax_b1.set_title("B. Measured Compute Cost & Yield", loc="left", pad=10)
    ax_b1.text(0.03, 0.96, "*BC: 2.66 h full trajs\n(n=33, 4.83m/traj)+relax", transform=ax_b1.transAxes,
               fontsize=7.1, color=C_GRAY, va="top", ha="left")

    ax_b2 = fig.add_subplot(inner_b[0, 1])
    cu_per_hit = [e[1] / max(e[2], 1) for e in cu_entries]
    ax_b2.bar(xs_b, cu_per_hit, width=0.50, color=cols_b, edgecolor="white", linewidth=0.9)
    for i, e in enumerate(cu_entries):
        ax_b2.text(i, cu_per_hit[i] + 0.14, e[4], ha="center", va="bottom",
                   fontsize=7.6 if len(cu_entries) >= 3 else 8.1, fontweight="bold", color=get_gen_meta(e[0])["text_color"])
    if len(cu_entries) == 2:
        ax_b2.annotate("17.5x lower\ncost / backbone", xy=(0.0, 1.15), xytext=(0.10, 2.80),
                       ha="center", fontsize=8.1, fontweight="bold", color=C_GREEN,
                       bbox=dict(boxstyle="round,pad=0.3", fc="#ECFDF5", ec=C_GREEN, lw=0.9),
                       arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2))
    ax_b2.set_xticks(xs_b)
    ax_b2.set_xticklabels(lbls_b, fontsize=8.3)
    ax_b2.set_xlim(-0.58, len(cu_entries) - 0.42)
    ax_b2.set_ylim(0, max(cu_per_hit) * 1.32)
    ax_b2.set_ylabel("Compute Cost / Unique Hit (CU)")
    ax_b2.grid(axis="y", linestyle="--", alpha=0.35)

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): BindCraft Filter Bottleneck
    # ------------------------------------------------------------------
    ax = fig.add_subplot(outer[1, 0])
    fails = [
        ("AF2 i_pAE (>0.35)", 370, C_RED),
        ("AF2 i_pTM (<0.50)", 346, C_RED),
        ("AF2 pLDDT (<0.80)", 106, C_RED),
        ("Surface Hydrophob.", 92, C_BC),
        ("Unsat. H-bonds", 46, C_PURP),
        ("Interface H-bonds", 25, C_PURP),
        ("Shape Comp. (SC)", 24, C_PURP),
        ("Interface Met", 17, C_GRAY),
    ][::-1]
    y = np.arange(len(fails))
    ax.barh(y, [f[1] for f in fails], color=[f[2] for f in fails], height=0.66, alpha=0.92)
    for i, (_, val, _) in enumerate(fails):
        ax.text(val + 7, i, str(val), va="center", fontsize=8.6, fontweight="bold", color="#1E293B")
    ax.set_yticks(y)
    ax.set_yticklabels([f[0] for f in fails], fontsize=9.0)
    ax.set_xlim(0, 435)
    ax.set_xlabel("Model-Level Filter Rejections (155 MPNN Evaluated)")
    ax.set_title("C. BindCraft Bottleneck (18/155 Accepted)", loc="left", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.35)

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Developability Trade-off (Ala% vs GRAVY)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(outer[1, 1])
    ax.axvspan(-1.82, 0.0, ymin=0, ymax=0.36, color=C_GREEN, alpha=0.08)
    ax.axvline(0.0, color=C_RED, linestyle=":", linewidth=1.1, alpha=0.7)
    ax.axhline(25.0, color=C_BC, linestyle=":", linewidth=1.1, alpha=0.7)
    default_offsets = {
        1: (-0.88, 34.8),
        2: (-0.72, 43.5),
        3: (-0.36, 12.2),
        4: (-0.96, 14.0),
        5: (-1.74, 8.2),
        6: (-0.98, 27.0),
        7: (0.04, 53.0),
        8: (-1.35, 13.5),
    }
    offsets_12 = {
        1: (-0.82, 35.8),
        2: (-0.68, 43.8),
        3: (-0.34, 0.8),
        4: (-0.98, 0.8),
        5: (-1.75, 10.5),
        6: (-0.98, 28.0),
        7: (0.10, 54.0),
        8: (-0.54, 17.5),
        9: (-1.68, 17.5),
        10: (-1.12, 17.5),
        11: (0.04, 11.2),
        12: (-1.38, -2.0),
    }
    md_rows = D["top8_md_ranked"]
    for idx_r, r in enumerate(md_rows):
        ala = r.get("ala_pct", 100.0 * r["sequence"].count("A") / len(r["sequence"]))
        gr = r["gravy"]
        m = get_gen_meta(r["generator"])
        ax.scatter(gr, ala, s=110, color=m["color"], marker=m["marker"], edgecolor="black", linewidth=0.95, zorder=4)
        rank = r["final_rank"]
        if len(md_rows) == 8 and rank in default_offsets:
            tx, ty = default_offsets[rank]
        elif len(md_rows) == 12 and rank in offsets_12:
            tx, ty = offsets_12[rank]
        else:
            tx = gr + (0.08 if idx_r % 2 == 0 else -0.42)
            ty = ala + (3.2 if idx_r % 2 == 0 else -4.2)
        ax.annotate(
            f"#{rank} ({m['short']})",
            (gr, ala), xytext=(tx, ty), fontsize=7.9, fontweight="bold",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.75),
        )
    ax.text(-1.74, 21.8, "Ideal Soluble Low-Ala Zone", fontsize=8.3, color=C_GREEN, fontweight="bold")
    ax.text(0.06, 36.5, "Poly-Ala\nAgg. Risk", fontsize=8.4, color=C_RED, fontweight="bold")
    ax.set_xlim(-1.82, 0.72)
    ax.set_ylim(-3.5, 59)
    ax.set_xlabel("Kyte–Doolittle GRAVY (More Negative = More Soluble)")
    ax.set_ylabel("Alanine Composition (%)")
    ax.set_title(f"D. Solubility & Poly-Ala Bias (Top {len(md_rows)} MD)", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)

    save_fig(fig, "fig1_generator_benchmark")


# ==============================================================================
# FIG 2: Orthogonal Validation Drop-off & Cross-Model Pose Consistency
# ==============================================================================
def make_fig2():
    gens = get_active_gens()
    b2_rows = D["boltz2_all43"]
    md_rows = D["top8_md_ranked"]
    t15 = sorted(D["top15_consensus"], key=lambda r: r["af3_ipsae_min"])

    fig, axes = plt.subplots(1, 2, figsize=(15.0, max(5.4, 0.34 * len(t15))), gridspec_kw={"width_ratios": [1.05, 1.15]})
    fig.subplots_adjust(wspace=0.46)

    # Panel A: AF2 ipTM vs Boltz-2 Dunbrack ipSAE_min
    ax = axes[0]
    md_ids = {r["design_id"] for r in md_rows}
    gen_counts = {g: 0 for g in gens}
    for r in b2_rows:
        g = r["generator"]
        gen_counts[g] = gen_counts.get(g, 0) + 1
        m = get_gen_meta(g)
        in_md = r["design_id"] in md_ids
        ax.scatter(
            r["af2_iptm"], r["boltz_ipsae_min"],
            s=95 if in_md else 50,
            color=m["color"],
            marker=m["marker"],
            alpha=0.95 if in_md else 0.58,
            edgecolor="black" if in_md else "white",
            linewidth=1.1 if in_md else 0.5,
            zorder=4 if in_md else 2,
        )
    for g in gens:
        m = get_gen_meta(g)
        ax.scatter([], [], s=70, color=m["color"], marker=m["marker"], label=f"{m['short']} (n={gen_counts.get(g, 0)})")
    ax.scatter([], [], s=90, facecolors="none", edgecolor="black", linewidth=1.2, label=f"Selected for 10 ns MD (n={len(md_rows)})")

    b2_map = {r["design_id"]: r for r in b2_rows}
    if "rfd_bb49_seq1" in b2_map:
        p1 = b2_map["rfd_bb49_seq1"]
        ax.annotate("#1 rfd_bb49_seq1\n(B2 ipSAE=0.897)", (p1["af2_iptm"], p1["boltz_ipsae_min"]),
                    xytext=(0.56, 0.915), fontsize=8.2, fontweight="bold", color=C_RFD,
                    arrowprops=dict(arrowstyle="->", color=C_RFD, lw=1.1))
    if "bc_PDL1_4zqk_l65_s963251_mpnn4" in b2_map:
        p_drop = b2_map["bc_PDL1_4zqk_l65_s963251_mpnn4"]
        ax.annotate(f"BindCraft AF2 #1 Trap!\nAF2 0.86 → B2 ipSAE {p_drop['boltz_ipsae_min']:.2f}",
                    (p_drop["af2_iptm"], p_drop["boltz_ipsae_min"]),
                    xytext=(0.43, 0.445), fontsize=8.1, fontweight="bold", color=C_RED,
                    arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.2))
    if "bc_PDL1_4zqk_l65_s810476_mpnn1" in b2_map:
        p_res = b2_map["bc_PDL1_4zqk_l65_s810476_mpnn1"]
        ax.annotate("Low-AF2 Rescues (#5 BC & #8 FM)\nAF2 0.68 → MD 1.39 / 1.23 Å", (p_res["af2_iptm"], p_res["boltz_ipsae_min"]),
                    xytext=(0.14, 0.878), fontsize=7.9, fontweight="bold", color=C_GREEN,
                    arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.15))
    if "fm_self_bb40" in b2_map:
        p_fm40 = b2_map["fm_self_bb40"]
        ax.annotate("fm_bb40: B2 #1 (0.864)\n→ AF3 0.095 (21.1 Å Flip!)", (p_fm40["af2_iptm"], p_fm40["boltz_ipsae_min"]),
                    xytext=(0.18, 0.775), fontsize=7.8, fontweight="bold", color=C_RED,
                    arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1, connectionstyle="arc3,rad=-0.10"))

    pg = D["correlations"].get("per_generator", {})
    r_rfd = pg.get("rfdiffusion", {}).get("af2_vs_b2_ipsae_spearman", 0.32)
    r_bc = pg.get("bindcraft", {}).get("af2_vs_b2_ipsae_spearman", 0.31)
    r_fm = pg.get("flowmatching", {}).get("af2_vs_b2_ipsae_spearman", 0.29)
    ax.text(0.08, 0.275,
            f"Pooled Spearman r = {D['correlations']['af2_vs_b2_ipsae_spearman']:.3f} (n={len(b2_rows)})\n"
            f"Within-paradigm (all p > 0.11):\n"
            f"  RFD {r_rfd:.2f} · BC {r_bc:.2f} · FM {r_fm:.2f}",
            fontsize=7.6, bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    ax.set_xlim(min(0.625, min(r["af2_iptm"] for r in b2_rows) - 0.03), max(0.895, max(r["af2_iptm"] for r in b2_rows) + 0.03))
    ax.set_ylim(min(0.38, min(r["boltz_ipsae_min"] for r in b2_rows) - 0.04), 0.965)
    ax.set_xlabel("Stage 1 AlphaFold2 ipTM")
    ax.set_ylabel("Stage 2A Boltz-2 Dunbrack ipSAE_min")
    ax.set_title("A. Orthogonal Audit Catches AF2 & Boltz-2 Traps", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(frameon=False, fontsize=7.9, loc="lower right")

    # Panel B: Top N AF3 vs Boltz-2 Pose RMSD & AF3 ipSAE_min
    ax = axes[1]
    y = np.arange(len(t15))
    rmsds = [r["af3_vs_boltz2_pose_rmsd_A"] for r in t15]
    rmsds_disp = [min(v, 7.2) for v in rmsds]
    cols = [C_RED if v > 4.0 else (C_GREEN if v <= 1.5 else get_gen_meta(r["generator"])["color"]) for r, v in zip(t15, rmsds)]
    ax.barh(y, rmsds_disp, color=cols, height=0.64, alpha=0.88)
    ax.axvline(2.0, color=C_GREEN, linestyle="--", linewidth=1.1, alpha=0.8)
    ax.text(2.12, len(t15) - 0.45, "2.0 Å Consensus Cutoff", fontsize=8.2, color=C_GREEN, fontweight="bold", va="bottom")
    for i, r in enumerate(t15):
        v = r["af3_vs_boltz2_pose_rmsd_A"]
        lbl = f"{v:.2f} Å  (POSE FLIP!)" if v > 10 else f"{v:.2f} Å  (ipSAE {r['af3_ipsae_min']:.3f})"
        ax.text(min(v, 7.2) + 0.16, i, lbl, va="center", fontsize=8,
                fontweight="bold" if (v > 10 or v <= 0.8) else "normal",
                color=C_RED if v > 10 else "#1E293B")
    short_names = [r["design_id"].replace("bc_PDL1_4zqk_", "bc_").replace("fm_self_", "fm_") for r in t15]
    ax.set_yticks(y)
    ax.set_yticklabels(short_names, fontsize=8.2, family="monospace")
    ax.set_xlim(0, 11.8)
    ax.set_ylim(-0.7, len(t15) + 0.2)
    ax.set_xlabel("AF3 vs Boltz-2 Inter-Model Binder Pose RMSD (Å)")
    ax.set_title(f"B. Top {len(t15)} Cross-Model Pose Agreement (Sorted by AF3 ipSAE)", loc="left", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.3)

    save_fig(fig, "fig2_orthogonal_validation")


# ==============================================================================
# FIG 3: 10 ns PBC-Corrected OpenMM MD Trajectories & Hotspot Barcodes
# ==============================================================================
def make_fig3():
    md_rows = D["top8_md_ranked"]
    n_md = len(md_rows)
    fig, axes = plt.subplots(1, 2, figsize=(15.4, max(5.5, 0.68 * n_md)), gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.subplots_adjust(wspace=0.42)

    # Panel A: 10 ns Pose RMSD trajectories (paradigm-coded, flagship 4 emphasized to prevent spaghetti)
    ax = axes[0]
    max_rmsd = 0.0
    min_pose_id = min(md_rows, key=lambda r: r["pose_rmsd_last5ns_mean_A"])["design_id"]
    flagship_ids = {"rfd_bb49_seq1", "bc_PDL1_4zqk_l61_s608649_mpnn1", "fm_self_bb07", "bc_PDL1_4zqk_l80_s126955_mpnn6"}
    # Plot backups first (low zorder, thin muted paradigm color), then flagships on top
    ordered_rows = [r for r in md_rows if r["design_id"] not in flagship_ids] + [r for r in md_rows if r["design_id"] in flagship_ids]
    handles_by_rank = {}
    for r in ordered_rows:
        ts = D["md_timeseries"][r["design_id"]]
        t = np.array(ts["time_ns"])
        y = np.array(ts["pose_rmsd_A"])
        max_rmsd = max(max_rmsd, float(y.max()))
        is_unfold = r["binder_fold_rmsd_last5ns_A"] > 2.5
        is_best_md = r["design_id"] == min_pose_id
        is_flag = r["design_id"] in flagship_ids
        col = C_RED if is_unfold else get_gen_meta(r["generator"])["color"]
        lw = 2.4 if is_flag else 1.0
        alpha = 0.96 if is_flag else 0.34
        ls = "-" if is_flag else "--"
        zord = 5 if is_flag else 2
        star = " ★" if is_best_md else (" ✕" if is_unfold else "")
        lbl = f"#{r['final_rank']} {r['design_id'].replace('bc_PDL1_4zqk_', 'bc_').replace('fm_self_', 'fm_')} ({r['pose_rmsd_last5ns_mean_A']:.2f} Å){star}"
        ln, = ax.plot(t, y, color=col, lw=lw, alpha=alpha, ls=ls, zorder=zord, label=lbl)
        handles_by_rank[r["final_rank"]] = (ln, lbl)

    ax.axhline(2.5, color=C_GREEN, linestyle="--", lw=1.1, alpha=0.85, zorder=3)
    ax.text(9.85, 2.66, "2.5 Å Stable Threshold", ha="right", fontsize=8.0, color=C_GREEN, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.88), zorder=6)
    ax.axvspan(5.0, 10.0, color="#94A3B8", alpha=0.08, zorder=1)
    ymax = max(7.55, max_rmsd * 1.12)
    ax.text(7.5, ymax * 0.94, "Equilibrated Window (5–10 ns)", ha="center", fontsize=8.3, color=C_GRAY)
    for r in md_rows:
        if r["binder_fold_rmsd_last5ns_A"] > 2.5:
            ax.annotate(f"#{r['final_rank']} Fold Unfolding (Fold RMSD {r['binder_fold_rmsd_last5ns_A']:.2f} Å)",
                        (7.6, min(r["pose_rmsd_last5ns_mean_A"] + 0.25, ymax - 0.8)),
                        xytext=(4.95, ymax * 0.85),
                        fontsize=8.2, fontweight="bold", color=C_RED,
                        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1))
            break

    ax.set_xlim(0, 10)
    ax.set_ylim(0, ymax)
    ax.set_xlabel("Simulation Time (ns) — OpenMM 8+ Explicit TIP3P Solvent, 300.9 K")
    ax.set_ylabel("Binder Pose Cα RMSD (Å, Target-Aligned)")
    ax.set_title(f"A. 10 ns PBC-Corrected Binding Pose Stability (n={n_md})", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)
    ranks_sorted = sorted(handles_by_rank.keys())
    ax.legend([handles_by_rank[k][0] for k in ranks_sorted], [handles_by_rank[k][1] for k in ranks_sorted],
              frameon=True, facecolor="white", framealpha=0.95, fontsize=7.2, loc="upper left", ncol=1)

    # Panel B: Hotspot Contact Persistence Barcodes (Ile54, Tyr56, Met115)
    ax = axes[1]
    y_cursor = 0
    yticks, ylabels = [], []
    for r in reversed(md_rows):
        bc = D["md_timeseries"][r["design_id"]]["hotspot_barcode"]
        for hi, hs in enumerate(["A115", "A56", "A54"]):
            arr = np.array(bc[hs])[None, :]
            y0 = y_cursor + hi * 0.26
            ax.imshow(arr, aspect="auto", cmap="RdYlGn", vmin=0.0, vmax=1.0,
                      extent=[0, 10, y0, y0 + 0.21], interpolation="nearest")
            ax.text(-0.20, y0 + 0.10, hs, ha="right", va="center", fontsize=6.8, color=C_GRAY, family="monospace")
        yticks.append(y_cursor + 0.36)
        ylabels.append(f"#{r['final_rank']} {r['design_id'].replace('bc_PDL1_4zqk_', 'bc_').replace('fm_self_', 'fm_')[:14]}")
        ax.text(10.18, y_cursor + 0.36, f"{r['hotspot_mean_occ_pct']:.0f}% | BSA {r['bsa_last5ns_A2']:.0f}Å²",
                va="center", fontsize=7.8, family="monospace", color="#1E293B")
        y_cursor += 1.05

    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8.2, family="monospace")
    ax.tick_params(axis="y", pad=28)
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.15, y_cursor - 0.1)
    ax.set_xlabel("Simulation Time (ns) · Green = Heavy-Atom Contact < 4.5 Å")
    ax.set_title("B. Hotspot Contact Barcodes (Ile54 / Tyr56 / Met115)", loc="left", pad=10)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)

    save_fig(fig, "fig3_md_stability_barcodes")


# ==============================================================================
# FIG 4: Pareto Wet-Lab Selection & Sequence Diversity Matrix
# ==============================================================================
def make_fig4():
    gens = get_active_gens()
    md_rows = D["top8_md_ranked"]
    n_md = len(md_rows)

    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.4), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.subplots_adjust(wspace=0.30)

    # Panel A: Pareto Frontier (AF3 ipSAE_min vs MD Pose RMSD, bubble size = BSA)
    ax = axes[0]
    ax.axvline(0.61, color=C_GRAY, linestyle=":", lw=1.2, alpha=0.85, zorder=1)
    ax.text(0.614, 5.75, "Overath 2025\nF1 = 0.61", fontsize=7.4, color=C_GRAY, va="top", ha="left")
    rect = patches.Rectangle((0.66, 0.5), 0.17, 2.45, facecolor=C_GREEN, alpha=0.07, edgecolor=C_GREEN, linestyle="--", lw=1.0)
    ax.add_patch(rect)
    ax.text(0.664, 0.60, "Static+MD Consensus Zone\n(AF3 ipSAE ≥ 0.66 & MD < 2.9 Å)", fontsize=7.6, color=C_GREEN, fontweight="bold")

    # Draw dashed 2D Pareto frontier connecting non-dominated stable leads (#8 -> #2 -> #1)
    pareto_2d = sorted([r for r in md_rows if r.get("pareto_optimal", False) and r["binder_fold_rmsd_last5ns_A"] <= 2.5], key=lambda r: r["af3_ipsae_min"])
    if len(pareto_2d) >= 2:
        # Filter to true 2D (AF3, -MD Pose) frontier for clean visual guide
        f2d = []
        best_y = 999.0
        for r in reversed(pareto_2d):
            if r["pose_rmsd_last5ns_mean_A"] < best_y:
                f2d.append(r)
                best_y = r["pose_rmsd_last5ns_mean_A"]
        f2d.reverse()
        ax.plot([r["af3_ipsae_min"] for r in f2d], [r["pose_rmsd_last5ns_mean_A"] for r in f2d],
                color="#0F172A", ls="--", lw=1.1, alpha=0.55, zorder=2, label="Pareto Frontier (Fold ≤ 2.5 Å)")

    pareto_offsets = {
        1: (0.768, 2.08), 2: (0.758, 1.15), 3: (0.673, 1.72), 4: (0.767, 2.75),
        5: (0.706, 1.48), 6: (0.713, 3.05), 7: (0.713, 2.38), 8: (0.695, 5.38),
    }
    pareto_offsets_12 = {
        1: (0.752, 2.08),
        2: (0.748, 1.02),
        3: (0.618, 1.88),
        4: (0.765, 3.05),
        5: (0.688, 1.02),
        6: (0.618, 3.30),
        7: (0.616, 2.42),
        8: (0.486, 0.85),
        9: (0.550, 1.92),
        10: (0.495, 2.86),
        11: (0.395, 3.34),
        12: (0.708, 5.38),
    }
    for idx_r, r in enumerate(md_rows):
        x = r["af3_ipsae_min"]
        y = r["pose_rmsd_last5ns_mean_A"]
        sz = max(60.0, (r["bsa_last5ns_A2"] - 550) * 0.72)
        m = get_gen_meta(r["generator"])
        is_unfold = r["binder_fold_rmsd_last5ns_A"] > 2.5
        is_star = (not is_unfold) and r.get("pareto_optimal", False)
        ax.scatter(x, y, s=sz, color=C_RED if is_unfold else m["color"],
                   marker="X" if is_unfold else m["marker"], alpha=0.90,
                   edgecolor="black" if is_star else (C_RED if is_unfold else "#334155"),
                   linewidth=2.0 if is_star else 1.0, zorder=4)
        short = f"#{r['final_rank']} {short_design_id(r['design_id'], r['generator'])}"
        if is_unfold:
            short += " (Unfolded!)"
        elif is_star:
            short += " ★"
        if n_md == 8 and r["final_rank"] in pareto_offsets:
            tx, ty = pareto_offsets[r["final_rank"]]
        elif n_md == 12 and r["final_rank"] in pareto_offsets_12:
            tx, ty = pareto_offsets_12[r["final_rank"]]
        else:
            tx = x + 0.006
            ty = y + (0.25 if idx_r % 2 == 0 else -0.35)
        ax.annotate(short, (x, y), xytext=(tx, ty), fontsize=7.8,
                    fontweight="bold" if (is_star or is_unfold) else "normal",
                    color=C_RED if is_unfold else "#0F172A",
                    arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.65) if n_md == 12 else None)

    for g in gens:
        m = get_gen_meta(g)
        ax.scatter([], [], s=95, color=m["color"], marker=m["marker"], edgecolor="black", label=f"{m['short']} (Size = BSA)")
    ax.scatter([], [], s=85, color=C_RED, marker="X", edgecolor=C_RED, label="Tier 3 Unfolded (Fold > 2.5 Å)")
    ax.set_xlim(min(0.645, min(r["af3_ipsae_min"] for r in md_rows) - 0.025), max(0.845, max(r["af3_ipsae_min"] for r in md_rows) + 0.055))
    ax.set_ylim(0.4, max(6.0, max(r["pose_rmsd_last5ns_mean_A"] for r in md_rows) + 0.6))
    ax.set_xlabel("AF3 Dunbrack ipSAE_min (Higher = Stronger Consensus)")
    ax.set_ylabel("10 ns MD Pose RMSD, Last 5 ns (Å, Lower = More Stable)")
    ax.set_title("A. Multi-Objective Pareto Frontier for Wet-Lab Selection", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5, loc="upper left")

    # Panel B: NxN Pairwise Sequence Identity Matrix
    ax = axes[1]
    mat = np.array(D["seq_identity_matrix"]["matrix"])
    n_seq = len(mat)
    im = ax.imshow(mat, cmap="YlGnBu", vmin=0, vmax=60)
    gen_by_id = {r["design_id"]: r["generator"] for r in md_rows}
    ids = [f"#{i+1} {get_gen_meta(gen_by_id.get(s, 'rfdiffusion'))['short']}" for i, s in enumerate(D["seq_identity_matrix"]["ids"])]
    ax.set_xticks(range(n_seq))
    ax.set_yticks(range(n_seq))
    ax.set_xticklabels(ids, rotation=45, ha="right", fontsize=8.2, family="monospace")
    ax.set_yticklabels(ids, fontsize=8.2, family="monospace")
    for i in range(n_seq):
        for j in range(n_seq):
            val = mat[i, j]
            ax.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=7.6 if n_seq > 8 else 8.0,
                    color="white" if val >= 35 else "#0F172A",
                    fontweight="bold" if i == j else "normal")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Global Sequence Identity (%)", fontsize=9)
    ax.set_title(f"B. Top {n_seq} Pairwise Sequence Diversity", loc="left", pad=10)

    save_fig(fig, "fig4_pareto_wetlab_shortlist")


# ==============================================================================
# FIG 5 (NEW): Flow Matching ODE Mechanics & Poly-Ala Causal Ablation
# ==============================================================================
def make_fig5_flow_matching():
    fm_s1 = D.get("stage1c_fm")
    flow_conv = D.get("flow_convergence") or {}
    if not fm_s1 and not flow_conv:
        return

    fig, axes = plt.subplots(1, 2, figsize=(14.8, 5.2), gridspec_kw={"width_ratios": [1.12, 1.0]})
    fig.subplots_adjust(wspace=0.40)

    # Panel A: Flow Matching Fold Convergence & Sequence Crystallization Curve (sc + pure ODE vf)
    ax = axes[0]
    if flow_conv:
        sc_key = next((k for k in flow_conv if "sc" in k.lower()), next(iter(flow_conv.keys())))
        vf_key = next((k for k in flow_conv if "vf" in k.lower() or "ode" in k.lower()), None)
        conv = flow_conv[sc_key]
        frames = conv["frames"]
        t_arr = [f["t_ca"] for f in frames]
        rmsd_xt = [f["ca_rmsd_Xt_to_final_A"] for f in frames]
        rmsd_x1 = [f["ca_rmsd_x1hat_to_final_A"] for f in frames]
        seq_cryst = [f["seq_crystallization_x1hat_pct"] for f in frames]

        ax.axvspan(0.53, 0.63, color=C_FM, alpha=0.09)
        ax.axvspan(0.78, 0.99, color=C_BC, alpha=0.08)
        ax.plot(t_arr, rmsd_xt, color=C_RFD, lw=2.2, label="sc Live $X_t$ RMSD (Å)")
        ax.plot(t_arr, rmsd_x1, color=C_FM, lw=2.2, ls="--", label="sc Clean $\\hat{X}_1$ RMSD (Å)")
        if vf_key and vf_key != sc_key:
            vf = flow_conv[vf_key]
            t_vf = [f["t_ca"] for f in vf["frames"]]
            r_vf = [f["ca_rmsd_x1hat_to_final_A"] for f in vf["frames"]]
            ax.plot(t_vf, r_vf, color="#0F766E", lw=1.6, ls=":", label=f"vf Pure ODE $\\hat{{X}}_1$ (Tort.={vf.get('path_tortuosity_ratio', 1.04):.2f})")

        ax.set_xlabel("Flow Time $t_{\\mathrm{C\\alpha}}$ (0 = Gaussian Prior → 1 = All-Atom Binder)")
        ax.set_ylabel("Binder Cα RMSD to Final $X_1$ (Å)")
        ax.set_ylim(-0.5, 28.5)
        ax.grid(True, linestyle="--", alpha=0.3)

        ax2 = ax.twinx()
        ax2.spines["top"].set_visible(False)
        ax2.plot(t_arr, seq_cryst, color=C_BC, lw=2.2, label="sc $\\hat{X}_1$ Seq Crystallization (%)")
        if vf_key and vf_key != sc_key:
            s_vf = [f["seq_crystallization_x1hat_pct"] for f in flow_conv[vf_key]["frames"]]
            ax2.plot(t_vf, s_vf, color=C_RED, lw=1.6, ls=":", label="vf ODE Seq Crystallization (%)")
        ax2.set_ylabel("$\\hat{X}_1$ Sequence Match to Final (%)", color="#B45309")
        ax2.set_ylim(-2, 114)

        ax.text(0.58, 25.2, "Backbone Lock\n($t_{\\mathrm{lat}}≈0.03$)", ha="center", va="top", fontsize=7.4, fontweight="bold", color="#047857")
        ax.text(0.885, 25.2, "Seq Crystallize\n($t_{\\mathrm{lat}}:0.20→0.66$)", ha="center", va="top", fontsize=7.4, fontweight="bold", color="#B45309")

        tort_sc = conv.get("path_tortuosity_ratio", np.nan)
        if vf_key and vf_key != sc_key:
            tort_vf = flow_conv[vf_key].get("path_tortuosity_ratio", np.nan)
            ax.set_title(f"A. Flow Phase Transition (ODE Tortuosity={tort_vf:.2f} vs sc={tort_sc:.2f})", loc="left", pad=48, fontsize=10.2)
        else:
            ax.set_title(f"A. Flow Convergence & Seq Crystallization (Tortuosity={tort_sc:.2f})", loc="left", pad=48, fontsize=10.4)
        l1, lb1 = ax.get_legend_handles_labels()
        l2, lb2 = ax2.get_legend_handles_labels()
        ax.legend(l1 + l2, lb1 + lb2, frameon=False, fontsize=7.2, loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, columnspacing=1.0)
    else:
        ax.text(0.5, 0.5, "No flow_convergence JSON found", ha="center", va="center", color=C_GRAY)
        ax.set_title("A. All-Atom Flow Convergence", loc="left", pad=10)

    # Panel B: Poly-Ala Causal Ablation (Same Flow Backbones: Self vs SolubleMPNN T=0.1)
    ax = axes[1]
    abl = (fm_s1 or {}).get("mpnn_ablation")
    if abl and abl.get("self_ala_series") and abl.get("mpnn_ala_series"):
        s_ala = abl["self_ala_series"]
        s_gr = abl["self_gravy_series"]
        m_ala = abl["mpnn_ala_series"]
        m_gr = abl["mpnn_gravy_series"]
        rfd_ala = float((D.get("stage1a_rfd") or {}).get("mean_ala_pct", 35.4))
        ax.axvspan(-1.85, 0.0, ymin=0, ymax=0.38, color=C_GREEN, alpha=0.08)
        ax.axhline(25.0, color=C_BC, ls=":", lw=1.1)
        ax.axhline(rfd_ala, color=C_RFD, ls="--", lw=1.5, alpha=0.85, label=f"RFdiffusion + SolubleMPNN T=0.1 (Mean {rfd_ala:.1f}%)")
        ax.axvline(0.0, color=C_RED, ls=":", lw=1.1)
        ax.scatter(s_gr, s_ala, color=C_FM, marker="^", edgecolor="black", s=62, alpha=0.88, zorder=4,
                   label=f"Complexa-Self (Mean Ala {np.mean(s_ala):.1f}%)")
        ax.scatter(m_gr, m_ala, color=C_RFD, marker="o", edgecolor="black", s=50, alpha=0.68, zorder=3,
                   label=f"Complexa BBs + SolubleMPNN T=0.1 (Mean {np.mean(m_ala):.1f}%)")
        ax.text(0.68, rfd_ala + 0.9, f"RFD+MPNN Mean ({rfd_ala:.1f}%): p = 2.4e-37 vs Complexa+MPNN",
                ha="right", va="bottom", fontsize=7.6, fontweight="bold", color=C_RFD)
        ax.text(-1.42, 26.2, "Self vs Complexa+MPNN:\np = 0.954 (No Ala shift!)",
                fontsize=7.8, fontweight="bold", color=C_GREEN,
                bbox=dict(boxstyle="round,pad=0.3", fc="#ECFDF5", ec=C_GREEN, lw=0.8))
        ax.set_ylim(-2, max(44, rfd_ala + 8.5))
        ax.set_xlabel("Kyte–Doolittle GRAVY (More Negative = More Soluble)")
        ax.set_ylabel("Alanine Composition (%)")
        ax.set_title("B. Causal Ablation: Backbone Geometry Drives Poly-Ala", loc="left", pad=10)
        ax.legend(frameon=True, facecolor="white", framealpha=0.92, fontsize=7.7, loc="upper left")
        ax.grid(True, ls="--", alpha=0.3)
    else:
        ax.text(0.5, 0.5, "Run Stage 1C with RUN_MPNN_ABLATION=True\nto populate Poly-Ala Causal Ablation", ha="center", va="center", color=C_GRAY)
        ax.set_title("B. Poly-Ala Causal Ablation", loc="left", pad=10)

    save_fig(fig, "fig5_flow_matching_mechanics_ablation")


def main():
    global D, FIG_DIR
    ap = argparse.ArgumentParser(description="Generate publication-grade figures (2- or 3-generator compatible).")
    ap.add_argument("--audit-json", type=str, default=str(DEFAULT_JSON))
    ap.add_argument("--out-dir", type=str, default=str(DEFAULT_FIG_DIR))
    args = ap.parse_args()

    FIG_DIR = Path(args.out_dir)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    D = json.load(open(args.audit_json))

    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5_flow_matching()
    print(f"ALL PUBLICATION-GRADE FIGURES GENERATED -> {FIG_DIR}")


if __name__ == "__main__":
    main()
