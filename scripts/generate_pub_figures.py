import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

BASE = Path("/home/antigravity/binder_audit_analysis/final_audit")
FIG_DIR = Path("/home/antigravity/binder_audit_analysis/local_render_kit/figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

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
C_GREEN = "#009E73" # Emerald teal
C_RED = "#D55E00"   # Vermilion alert
C_PURP = "#CC79A7"  # Muted magenta
C_GRAY = "#64748B"  # Slate gray

D = json.load(open(BASE / "audit_master_summary.json"))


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

    fig = plt.figure(figsize=(14.6, 9.2))
    outer = gridspec.GridSpec(2, 2, figure=fig, wspace=0.32, hspace=0.36,
                              width_ratios=[1.12, 1.08], height_ratios=[1.0, 1.05])

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Stage 1-3 Grouped Bar Comparison
    # ------------------------------------------------------------------
    ax = fig.add_subplot(outer[0, 0])
    gc = D["generator_comparison"]
    labels = ["AF2\nipTM", "Boltz-2\nipSAE_min", "AF3\nipSAE_min", "MD\nf_nat", "Composite\nScore/100"]
    rfd_v = [gc["rfdiffusion"]["af2_iptm_mean_43"], gc["rfdiffusion"]["b2_ipsae_mean_43"],
             gc["rfdiffusion"]["af3_ipsae_mean_15"], gc["rfdiffusion"]["md_fnat_mean_8"],
             gc["rfdiffusion"]["audit_score_mean_8"] / 100.0]
    bc_v = [gc["bindcraft"]["af2_iptm_mean_43"], gc["bindcraft"]["b2_ipsae_mean_43"],
            gc["bindcraft"]["af3_ipsae_mean_15"], gc["bindcraft"]["md_fnat_mean_8"],
            gc["bindcraft"]["audit_score_mean_8"] / 100.0]
    x = np.arange(len(labels))
    w = 0.36
    b1 = ax.bar(x - w/2, rfd_v, w, label="RFdiffusion + SolubleMPNN (L4)", color=C_RFD, edgecolor="white", linewidth=0.8)
    b2 = ax.bar(x + w/2, bc_v, w, label="BindCraft Default (A100)", color=C_BC, edgecolor="white", linewidth=0.8)
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2, h + 0.016, f"{h:.2f}", ha="center", va="bottom", fontsize=8.3)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Mean Normalized Score")
    ax.set_title("A. RFdiffusion vs BindCraft Across Stages", loc="left", pad=10)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.legend(frameon=False, fontsize=8.6, loc="upper right")

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Measured Compute Cost & Backbone Efficiency
    # Two clean side-by-side linear sub-axes inside outer[0, 1]
    # ------------------------------------------------------------------
    inner_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], wspace=0.42)

    # B1: Total Compute Burn (Colab Compute Units) with measured GPU-hours
    ax_b1 = fig.add_subplot(inner_b[0, 0])
    gens_short = ["RFdiffusion\n(L4 GPU)", "BindCraft\n(A100 GPU)"]
    cu_total = [3.0, 35.0]  # L4: ~1.5 h x ~2 CU/h = ~3 CU; A100: ~3.8 h x ~9.2 CU/h = ~35 CU (2.66h full trajs + early-stop/relax)
    bars_b1 = ax_b1.bar([0, 1], cu_total, width=0.52, color=[C_RFD, C_BC], edgecolor="white", linewidth=0.9)
    ax_b1.text(0, 3.0 + 1.2, "~3 CU\n(1.5 h L4)", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=C_RFD)
    ax_b1.text(1, 35.0 + 1.2, "~35 CU\n(3.8 h A100*)", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#B45309")
    ax_b1.set_xticks([0, 1])
    ax_b1.set_xticklabels(gens_short, fontsize=8.8)
    ax_b1.set_xlim(-0.58, 1.58)
    ax_b1.set_ylim(0, 45)
    ax_b1.set_ylabel("Est. Total Compute (Colab CU)")
    ax_b1.grid(axis="y", linestyle="--", alpha=0.35)
    ax_b1.set_title("B. Measured Compute Cost & Yield", loc="left", pad=10)
    ax_b1.text(0.03, 0.95, "*2.66 h full trajs (n=33,\n4.83 min/traj) + relax", transform=ax_b1.transAxes,
               fontsize=7.3, color=C_GRAY, va="top", ha="left")

    # B2: Cost per Unique High-Confidence Backbone (CU / Unique Hit)
    ax_b2 = fig.add_subplot(inner_b[0, 1])
    cu_per_hit = [3.0 / 15.0, 35.0 / 10.0]  # 0.20 vs 3.50 CU per unique hit (15 vs 10 backbones)
    ax_b2.bar([0, 1], cu_per_hit, width=0.50, color=[C_RFD, C_BC], edgecolor="white", linewidth=0.9)
    ax_b2.text(0, 0.20 + 0.14, "0.20 CU\n(15 hits · 6m)", ha="center", va="bottom", fontsize=8.1, fontweight="bold", color=C_RFD)
    ax_b2.text(1, 3.50 + 0.14, "3.50 CU\n(10 hits · 23m)", ha="center", va="bottom", fontsize=8.1, fontweight="bold", color="#B45309")
    ax_b2.annotate("17.5x lower\ncost / backbone", xy=(0.0, 1.15), xytext=(0.10, 2.80),
                   ha="center", fontsize=8.1, fontweight="bold", color=C_GREEN,
                   bbox=dict(boxstyle="round,pad=0.3", fc="#ECFDF5", ec=C_GREEN, lw=0.9),
                   arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2))
    ax_b2.set_xticks([0, 1])
    ax_b2.set_xticklabels(gens_short, fontsize=8.8)
    ax_b2.set_xlim(-0.58, 1.58)
    ax_b2.set_ylim(0, 4.55)
    ax_b2.set_ylabel("Compute Cost / Unique Hit (CU)")
    ax_b2.grid(axis="y", linestyle="--", alpha=0.35)

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): BindCraft Filter Bottleneck (Outer Left Margin!)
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
    offsets_c = {
        1: (-0.88, 34.8),
        2: (-0.72, 43.5),
        3: (-0.36, 12.2),
        4: (-0.96, 14.0),
        5: (-1.74, 8.2),
        6: (-0.98, 27.0),
        7: (0.04, 53.0),
        8: (-1.35, 13.5),
    }
    for r in D["top8_md_ranked"]:
        ala = 100.0 * r["sequence"].count("A") / len(r["sequence"])
        gr = r["gravy"]
        col = C_RFD if r["generator"] == "rfdiffusion" else C_BC
        ax.scatter(gr, ala, s=110, color=col, edgecolor="black", linewidth=0.95, zorder=4)
        tx, ty = offsets_c[r["final_rank"]]
        ax.annotate(
            f"#{r['final_rank']} ({'RFD' if r['generator']=='rfdiffusion' else 'BC'})",
            (gr, ala), xytext=(tx, ty), fontsize=8.4, fontweight="bold",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.75),
        )
    ax.text(-1.74, 18.2, "Ideal Soluble\nLow-Ala Zone", fontsize=8.5, color=C_GREEN, fontweight="bold")
    ax.text(0.05, 41.0, "Poly-Ala\nAgg. Risk", fontsize=8.4, color=C_RED, fontweight="bold")
    ax.set_xlim(-1.82, 0.72)
    ax.set_ylim(-3, 59)
    ax.set_xlabel("Kyte–Doolittle GRAVY (More Negative = More Soluble)")
    ax.set_ylabel("Alanine Composition (%)")
    ax.set_title("D. Solubility & Poly-Ala Bias (Top 8 MD)", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)

    save_fig(fig, "fig1_generator_benchmark")


# ==============================================================================
# FIG 2: Orthogonal Validation Drop-off & Cross-Model Pose Consistency
# ==============================================================================
def make_fig2():
    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.2), gridspec_kw={"width_ratios": [1.05, 1.15]})
    fig.subplots_adjust(wspace=0.38)

    # Panel A: AF2 ipTM vs Boltz-2 Dunbrack ipSAE_min (n=43)
    ax = axes[0]
    md_ids = {r["design_id"] for r in D["top8_md_ranked"]}
    for r in D["boltz2_all43"]:
        is_rfd = r["generator"] == "rfdiffusion"
        in_md = r["design_id"] in md_ids
        ax.scatter(
            r["af2_iptm"], r["boltz_ipsae_min"],
            s=95 if in_md else 48,
            color=C_RFD if is_rfd else C_BC,
            alpha=0.95 if in_md else 0.55,
            edgecolor="black" if in_md else "white",
            linewidth=1.1 if in_md else 0.5,
            zorder=4 if in_md else 2,
        )
    ax.scatter([], [], s=70, color=C_RFD, label="RFdiffusion (n=25)")
    ax.scatter([], [], s=70, color=C_BC, label="BindCraft (n=18)")
    ax.scatter([], [], s=90, facecolors="none", edgecolor="black", linewidth=1.2, label="Selected for 10 ns MD (n=8)")

    b2_map = {r["design_id"]: r for r in D["boltz2_all43"]}
    p1 = b2_map["rfd_bb49_seq1"]
    ax.annotate("#1 rfd_bb49_seq1\n(B2 ipSAE=0.897)", (p1["af2_iptm"], p1["boltz_ipsae_min"]),
                xytext=(0.745, 0.915), fontsize=8.5, fontweight="bold", color=C_RFD,
                arrowprops=dict(arrowstyle="->", color=C_RFD, lw=1.1))
    p_drop = b2_map["bc_PDL1_4zqk_l65_s963251_mpnn4"]
    ax.annotate(f"BindCraft AF2 #1 Trap!\nAF2 0.86 → B2 ipSAE {p_drop['boltz_ipsae_min']:.2f}",
                (p_drop["af2_iptm"], p_drop["boltz_ipsae_min"]),
                xytext=(0.685, 0.55), fontsize=8.5, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.2))
    p_res = b2_map["bc_PDL1_4zqk_l65_s810476_mpnn1"]
    ax.annotate("Low-AF2 Rescue (#5)\nAF2 0.68 → MD 1.39 Å", (p_res["af2_iptm"], p_res["boltz_ipsae_min"]),
                xytext=(0.635, 0.715), fontsize=8.5, fontweight="bold", color=C_GREEN,
                arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2))

    ax.text(0.635, 0.405, f"Spearman r = {D['correlations']['af2_vs_b2_ipsae_spearman']:.3f} (n=43)\nAF2 ipTM vs B2 ipTM r = {D['correlations']['af2_vs_b2_iptm_spearman']:.3f}",
            fontsize=8.3, bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    ax.set_xlim(0.625, 0.885)
    ax.set_ylim(0.38, 0.965)
    ax.set_xlabel("Stage 1 AlphaFold2 ipTM")
    ax.set_ylabel("Stage 2A Boltz-2 Dunbrack ipSAE_min")
    ax.set_title("A. Orthogonal Audit Catches AF2 Over-Optimization", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(frameon=False, fontsize=8.3, loc="lower right")

    # Panel B: Top 15 AF3 vs Boltz-2 Pose RMSD & AF3 ipSAE_min
    ax = axes[1]
    t15 = sorted(D["top15_consensus"], key=lambda r: r["af3_ipsae_min"])
    y = np.arange(len(t15))
    rmsds = [r["af3_vs_boltz2_pose_rmsd_A"] for r in t15]
    rmsds_disp = [min(v, 7.2) for v in rmsds]
    cols = [C_RED if v > 4.0 else (C_GREEN if v <= 1.5 else C_RFD) for v in rmsds]
    ax.barh(y, rmsds_disp, color=cols, height=0.64, alpha=0.88)
    ax.axvline(2.0, color=C_GREEN, linestyle="--", linewidth=1.1, alpha=0.8)
    ax.text(2.12, 14.55, "2.0 Å Consensus Cutoff", fontsize=8.2, color=C_GREEN, fontweight="bold", va="bottom")
    for i, r in enumerate(t15):
        v = r["af3_vs_boltz2_pose_rmsd_A"]
        lbl = f"{v:.2f} Å  (POSE FLIP!)" if v > 10 else f"{v:.2f} Å  (ipSAE {r['af3_ipsae_min']:.3f})"
        ax.text(min(v, 7.2) + 0.16, i, lbl, va="center", fontsize=8,
                fontweight="bold" if (v > 10 or v <= 0.8) else "normal",
                color=C_RED if v > 10 else "#1E293B")
    short_names = [r["design_id"].replace("bc_PDL1_4zqk_", "bc_") for r in t15]
    ax.set_yticks(y)
    ax.set_yticklabels(short_names, fontsize=8.2, family="monospace")
    ax.set_xlim(0, 11.6)
    ax.set_ylim(-0.7, 15.2)
    ax.set_xlabel("AF3 vs Boltz-2 Inter-Model Binder Pose RMSD (Å)")
    ax.set_title("B. Top 15 Cross-Model Pose Agreement (Sorted by AF3 ipSAE)", loc="left", pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.3)

    save_fig(fig, "fig2_orthogonal_validation")


# ==============================================================================
# FIG 3: 10 ns PBC-Corrected OpenMM MD Trajectories & Hotspot Barcodes
# ==============================================================================
def make_fig3():
    fig, axes = plt.subplots(1, 2, figsize=(15.4, 5.5), gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.subplots_adjust(wspace=0.42)

    # Panel A: 10 ns Pose RMSD trajectories
    ax = axes[0]
    line_cols = [C_RFD, "#0284C7", C_GREEN, C_BC, "#8B5CF6", "#64748B", "#94A3B8", C_RED]
    for idx, r in enumerate(D["top8_md_ranked"]):
        ts = D["md_timeseries"][r["design_id"]]
        t = np.array(ts["time_ns"])
        y = np.array(ts["pose_rmsd_A"])
        lw = 2.3 if r["final_rank"] in (1, 2, 3, 8) else 1.4
        alpha = 0.95 if r["final_rank"] in (1, 2, 3, 5, 8) else 0.65
        lbl = f"#{r['final_rank']} {r['design_id'].replace('bc_PDL1_4zqk_', 'bc_')} ({r['pose_rmsd_last5ns_mean_A']:.2f} Å)"
        ax.plot(t, y, color=line_cols[idx], lw=lw, alpha=alpha, label=lbl)

    ax.axhline(2.5, color=C_GREEN, linestyle="--", lw=1.1, alpha=0.8)
    ax.text(0.2, 2.66, "2.5 Å Stable Threshold", fontsize=8.3, color=C_GREEN, fontweight="bold")
    ax.axvspan(5.0, 10.0, color="#94A3B8", alpha=0.08)
    ax.text(7.5, 7.15, "Equilibrated Window (5–10 ns)", ha="center", fontsize=8.3, color=C_GRAY)
    ax.annotate("#8 Fold Unfolding (Fold RMSD 4.04 Å)", (7.6, 5.65), xytext=(5.15, 6.52),
                fontsize=8.3, fontweight="bold", color=C_RED,
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1))

    ax.set_xlim(0, 10)
    ax.set_ylim(0, 7.55)
    ax.set_xlabel("Simulation Time (ns) — OpenMM 8+ Explicit TIP3P Solvent, 300.9 K")
    ax.set_ylabel("Binder Pose Cα RMSD (Å, Target-Aligned)")
    ax.set_title("A. 10 ns PBC-Corrected Binding Pose Stability (n=8)", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(frameon=True, facecolor="white", framealpha=0.94, fontsize=7.6, loc="upper left", ncol=1)

    # Panel B: Hotspot Contact Persistence Barcodes (Ile54, Tyr56, Met115)
    ax = axes[1]
    top8 = D["top8_md_ranked"]
    y_cursor = 0
    yticks, ylabels = [], []
    for r in reversed(top8):
        bc = D["md_timeseries"][r["design_id"]]["hotspot_barcode"]
        for hi, hs in enumerate(["A115", "A56", "A54"]):
            arr = np.array(bc[hs])[None, :]
            y0 = y_cursor + hi * 0.26
            ax.imshow(arr, aspect="auto", cmap="RdYlGn", vmin=0.0, vmax=1.0,
                      extent=[0, 10, y0, y0 + 0.21], interpolation="nearest")
            ax.text(-0.20, y0 + 0.10, hs, ha="right", va="center", fontsize=6.8, color=C_GRAY, family="monospace")
        yticks.append(y_cursor + 0.36)
        ylabels.append(f"#{r['final_rank']} {r['design_id'].replace('bc_PDL1_4zqk_', 'bc_')[:14]}")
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
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.1), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.subplots_adjust(wspace=0.30)

    # Panel A: Pareto Frontier (AF3 ipSAE_min vs MD Pose RMSD, bubble size = BSA)
    ax = axes[0]
    rect = patches.Rectangle((0.66, 0.5), 0.155, 2.45, facecolor=C_GREEN, alpha=0.08, edgecolor=C_GREEN, linestyle="--", lw=1.0)
    ax.add_patch(rect)
    ax.text(0.664, 0.62, "Tier-1 Wet-Lab Sweet Spot\n(AF3 ipSAE ≥ 0.66 & MD Pose < 2.9 Å)", fontsize=8.3, color=C_GREEN, fontweight="bold")

    pareto_offsets = {
        1: (0.768, 2.08),
        2: (0.758, 1.15),
        3: (0.673, 1.72),
        4: (0.767, 2.75),
        5: (0.706, 1.48),
        6: (0.713, 3.05),
        7: (0.713, 2.38),
        8: (0.695, 5.38),
    }
    for r in D["top8_md_ranked"]:
        x = r["af3_ipsae_min"]
        y = r["pose_rmsd_last5ns_mean_A"]
        sz = (r["bsa_last5ns_A2"] - 550) * 0.72
        col = C_RFD if r["generator"] == "rfdiffusion" else C_BC
        ax.scatter(x, y, s=sz, color=col, alpha=0.88,
                   edgecolor="black" if r["final_rank"] <= 3 else "#334155",
                   linewidth=1.8 if r["final_rank"] <= 3 else 0.9, zorder=4)
        short = f"#{r['final_rank']} " + (r["design_id"].replace("rfd_", "") if r["generator"] == "rfdiffusion" else r["design_id"].split("_")[3])
        tx, ty = pareto_offsets[r["final_rank"]]
        ax.annotate(short, (x, y), xytext=(tx, ty), fontsize=8.5, fontweight="bold")

    ax.scatter([], [], s=110, color=C_RFD, edgecolor="black", label="RFdiffusion (Bubble Size = BSA)")
    ax.scatter([], [], s=110, color=C_BC, edgecolor="black", label="BindCraft (Bold Ring = Top 3 Pareto)")
    ax.set_xlim(0.645, 0.822)
    ax.set_ylim(0.4, 6.0)
    ax.set_xlabel("AF3 Dunbrack ipSAE_min (Higher = Stronger Consensus)")
    ax.set_ylabel("10 ns MD Pose RMSD, Last 5 ns (Å, Lower = More Stable)")
    ax.set_title("A. Multi-Objective Pareto Frontier for Wet-Lab Selection", loc="left", pad=10)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.legend(frameon=False, fontsize=8.3, loc="upper right")

    # Panel B: 8x8 Pairwise Sequence Identity Matrix
    ax = axes[1]
    mat = np.array(D["seq_identity_matrix"]["matrix"])
    im = ax.imshow(mat, cmap="YlGnBu", vmin=0, vmax=60)
    ids = [f"#{i+1} " + ("RFD" if "rfd" in s else "BC ") for i, s in enumerate(D["seq_identity_matrix"]["ids"])]
    ax.set_xticks(range(8))
    ax.set_yticks(range(8))
    ax.set_xticklabels(ids, rotation=45, ha="right", fontsize=8.3, family="monospace")
    ax.set_yticklabels(ids, fontsize=8.3, family="monospace")
    for i in range(8):
        for j in range(8):
            val = mat[i, j]
            ax.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=8,
                    color="white" if val >= 35 else "#0F172A",
                    fontweight="bold" if i == j else "normal")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Global Sequence Identity (%)", fontsize=9)
    ax.set_title("B. Top 8 Pairwise Sequence Diversity (<19% Cross-Generator)", loc="left", pad=10)

    save_fig(fig, "fig4_pareto_wetlab_shortlist")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("ALL 4 PUBLICATION-GRADE FIGURES GENERATED!")
