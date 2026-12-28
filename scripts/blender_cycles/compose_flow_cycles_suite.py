import os
import sys
import json
import math
import subprocess
from PIL import Image, ImageDraw, ImageFont

BASE = "/home/antigravity/binder_audit_analysis/flow_blender"
FRAMES = f"{BASE}/frames"
OUT = "/home/antigravity/troicc/binder-audit-pdl1/assets"
VF_JSON = "/home/antigravity/binder_audit_analysis/flow_traj/fm_hero_vf_ode_flow_convergence.json"
SC_JSON = "/home/antigravity/binder_audit_analysis/flow_traj/fm_hero_sc_flow_convergence.json"
os.makedirs(OUT, exist_ok=True)

INK = (17, 24, 39)
MUTED = (100, 116, 139)
FAINT = (148, 163, 184)
RULE = (226, 232, 240)
EMERALD = (5, 150, 105)
AMBER = (217, 119, 6)
TERRACOTTA = (217, 92, 36)


def load_font(paths, size):
    for p in paths:
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


SERIF = lambda s: load_font([
    "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf",
    "/usr/share/fonts/truetype/ibm-plex/IBMPlexSerif-Regular.ttf",
], s)
SANS_M = lambda s: load_font([
    "/usr/share/fonts/opentype/inter/Inter-Medium.otf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
], s)
SANS_R = lambda s: load_font([
    "/usr/share/fonts/opentype/inter/Inter-Regular.otf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
], s)
MONO = lambda s: load_font([
    "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    "/usr/share/fonts/truetype/ibm-plex/IBMPlexMono-Regular.ttf",
], s)


def load_white(path):
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return Image.alpha_composite(bg, im).convert("RGB")


def encode_mp4_and_gif(frame_dir, base_name, fps, gif_width=880):
    mp4_path = f"{OUT}/{base_name}.mp4"
    gif_path = f"{OUT}/{base_name}.gif"
    pal_path = f"{BASE}/{base_name}_pal.png"
    pattern = f"{frame_dir}/c_%04d.png"

    subprocess.run([
        "ffmpeg", "-y", "-loglevel", "warning",
        "-framerate", str(fps), "-i", pattern,
        "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2",
        "-c:v", "libx264", "-crf", "18", "-preset", "slow",
        "-pix_fmt", "yuv420p", "-movflags", "+faststart",
        mp4_path,
    ], check=True)

    scale_f = f"scale={gif_width}:-1:flags=lanczos," if gif_width else ""
    subprocess.run([
        "ffmpeg", "-y", "-loglevel", "warning",
        "-framerate", str(fps), "-i", pattern,
        "-vf", f"{scale_f}palettegen=max_colors=192:stats_mode=diff",
        pal_path,
    ], check=True)
    subprocess.run([
        "ffmpeg", "-y", "-loglevel", "warning",
        "-framerate", str(fps), "-i", pattern, "-i", pal_path,
        "-lavfi", f"{scale_f}paletteuse=dither=bayer:bayer_scale=3:diff_mode=rectangle",
        gif_path,
    ], check=True)
    if os.path.exists(pal_path):
        os.remove(pal_path)
    print(f"[ENCODED] {base_name}.mp4 ({os.path.getsize(mp4_path)/1e6:.2f} MB) | .gif ({os.path.getsize(gif_path)/1e6:.2f} MB)")


# ==============================================================================
# 1. STUDIO 4K HERO COMPOSITE OF #8 fm_self_bb07 (PARETO FLOW MD #1 CHAMPION)
# ==============================================================================
def compose_hero_4k():
    raw_p = f"{FRAMES}/hero_4k/hero_rank8_fm_self_bb07_raw.png"
    im = load_white(raw_p)
    W, H = im.size
    canvas = im.copy()
    draw = ImageDraw.Draw(canvas)
    f_serif, f_sm, f_sr, f_m = SERIF(34), SANS_M(20), SANS_R(18), MONO(17)

    # Clean architectural Swiss title block at top-left & metrics ribbon at bottom
    draw.text((48, 36), "#8 (Pareto FM) · fm_self_bb07", font=f_serif, fill=INK)
    draw.text((48, 82), "Proteina-Complexa All-Atom Flow Matching (64 aa, 0 Cys)  ×  hPD-L1 IgV (4ZQK)", font=f_sr, fill=MUTED)
    tag = "MD #1 / 12  ·  CYCLES 48 SPP"
    draw.text((W - 48 - draw.textlength(tag, font=f_m), 46), tag, font=f_m, fill=EMERALD)

    # Bottom quiet metrics footer
    by = H - 64
    draw.line([(48, by - 14), (W - 48, by - 14)], fill=RULE, width=2)
    stats = "10 ns MD Pose: 1.23 Å (#1/12)   ·   f_nat: 90.7% (#1/12)   ·   Fold RMSD: 0.77 Å   ·   AF3↔Boltz-2: 1.11 Å   ·   Ala: 10.9%   ·   ~0.98 CU"
    draw.text((48, by), stats, font=f_m, fill=INK)
    out_p = f"{OUT}/hero_rank8_fm_self_bb07_4K.png"
    canvas.save(out_p, optimize=True)
    print(f"[SAVED] hero_rank8_fm_self_bb07_4K.png ({os.path.getsize(out_p)/1024:.0f} KB)")


# ==============================================================================
# 2. 6-FRAME FLOW MATCHING PHASE-TRANSITION STORYBOARD
# ==============================================================================
def compose_storyboard():
    vf = json.load(open(VF_JSON))
    frames_meta = vf["frames"]

    W, H = 2640, 1340
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_serif, f_sm, f_sr, f_m, f_ms = SERIF(34), SANS_M(18), SANS_R(14), MONO(14), MONO(13)
    PAD_X = 64

    draw.text((PAD_X, 34), "All-Atom Flow Matching Phase Transition on hPD-L1", font=f_serif, fill=INK)
    draw.text(
        (PAD_X, 82),
        "Proteina-Complexa Pure ODE Flow (64 aa, Path Tortuosity = 1.041 vs sc 8.226)  ·  hPD-L1 IgV (4ZQK, Ile54 / Tyr56 / Met115)  ·  Blender 4.0 Cycles PBR",
        font=f_sr, fill=MUTED,
    )
    rtag = "STAGE 1C  ·  CYCLES 36 SPP  ·  AGX"
    draw.text((W - PAD_X - draw.textlength(rtag, font=f_ms), 48), rtag, font=f_ms, fill=EMERALD)
    draw.line([(PAD_X, 114), (W - PAD_X, 114)], fill=RULE, width=1)

    panels = [
        ("fm_sb_0.png", "01", "t = 0.01", 0,  "Gaussian Prior · Xt 28.2 Å"),
        ("fm_sb_1.png", "02", "t = 0.44", 6,  "Straight ODE · CoM 9.2 Å"),
        ("fm_sb_2.png", "03", "t = 0.68", 12, "Backbone Lock (X̂₁ 0.90 Å)"),
        ("fm_sb_3.png", "04", "t = 0.82", 18, "Pocket Packing · Seq 36%"),
        ("fm_sb_4.png", "05", "t = 0.90", 24, "Seq Crystallizing (62.5%)"),
        ("fm_sb_5.png", "06", "t = 1.00", 49, "All-Atom α+β Complex (100%)"),
    ]
    GAP = 20
    PW = (W - 2 * PAD_X - 5 * GAP) // 6
    PH = int(round(PW * 840 / 960))
    TOP_Y = 172

    col_centers = []
    for i, (fn, idx_s, t_lbl, m_idx, cap) in enumerate(panels):
        x0 = PAD_X + i * (PW + GAP)
        col_centers.append(x0 + PW // 2)
        if i > 0:
            vx = x0 - GAP // 2
            draw.line([(vx, 132), (vx, TOP_Y + PH + 38)], fill=RULE, width=1)
        draw.text((x0, 132), idx_s, font=f_m, fill=FAINT)
        draw.text((x0 + 28, 130), t_lbl, font=f_sm, fill=INK)
        im = load_white(f"{FRAMES}/storyboard/{fn}").resize((PW, PH), Image.Resampling.LANCZOS)
        canvas.paste(im, (x0, TOP_Y))
        draw.text((x0, TOP_Y + PH + 10), cap, font=f_sr, fill=MUTED)

    # Bottom aligned phase-transition curve (X axis = frame index / flow progress so panels align nicely!)
    PLOT_TOP = TOP_Y + PH + 82
    PLOT_BOT = H - 148
    PL_X0, PL_X1 = col_centers[0], col_centers[-1]
    draw.line([(PAD_X, PLOT_TOP - 26), (W - PAD_X, PLOT_TOP - 26)], fill=RULE, width=1)

    # Map flow time t_ca (0..1) smoothly onto x-axis
    def map_x_t(t_val):
        return PL_X0 + float(t_val) * (PL_X1 - PL_X0)

    def map_y_rmsd(v):
        return PLOT_BOT - (min(30.0, float(v)) / 30.0) * (PLOT_BOT - PLOT_TOP)

    def map_y_seq(v):
        return PLOT_BOT - (float(v) / 100.0) * (PLOT_BOT - PLOT_TOP)

    # Subtle gridlines
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        yy = PLOT_BOT - frac * (PLOT_BOT - PLOT_TOP)
        draw.line([(PL_X0, yy), (PL_X1, yy)], fill=(241, 245, 249), width=1)
        draw.text((PL_X0 - 52, yy - 8), f"{frac*30.0:4.1f}", font=f_ms, fill=INK)
        draw.text((PL_X1 + 14, yy - 8), f"{int(round(frac*100)):3d}%", font=f_ms, fill=AMBER)

    # Tick marks along flow time t = 0.0 .. 1.0
    for tv in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
        xx = map_x_t(tv)
        draw.line([(xx, PLOT_BOT), (xx, PLOT_BOT + 6)], fill=INK, width=2)
        tl = f"t = {tv:.1f}"
        draw.text((xx - draw.textlength(tl, font=f_m) / 2, PLOT_BOT + 12), tl, font=f_m, fill=INK)

    # Shaded backbone-lock & sequence-crystallization vertical markers
    x_lock = map_x_t(0.538)
    x_seq50 = map_x_t(0.883)
    for xx, col, lbl, side in [
        (x_lock, EMERALD, "X̂₁ < 2 Å Lock (t=0.54)", "right"),
        (x_seq50, AMBER, "Seq ≥ 50% (t=0.88)", "left"),
    ]:
        for yy in range(int(PLOT_TOP), int(PLOT_BOT), 10):
            draw.line([(xx, yy), (xx, min(yy + 4, PLOT_BOT))], fill=col, width=2)
        tx = xx + 10 if side == "right" else xx - draw.textlength(lbl, font=f_ms) - 10
        draw.text((tx, PLOT_TOP + 6), lbl, font=f_ms, fill=col)

    # Axis spines & labels
    draw.line([(PL_X0, PLOT_BOT), (PL_X1, PLOT_BOT)], fill=INK, width=2)
    draw.line([(PL_X0, PLOT_TOP), (PL_X0, PLOT_BOT)], fill=INK, width=2)
    draw.line([(PL_X1, PLOT_TOP), (PL_X1, PLOT_BOT)], fill=AMBER, width=2)
    draw.text((PL_X0 - 90, PLOT_TOP - 22), "Cα RMSD to Final X₁ (Å)", font=f_sr, fill=INK)
    r_ax = "X̂₁ Sequence Match (%)"
    draw.text((PL_X1 - draw.textlength(r_ax, font=f_sr) + 86, PLOT_TOP - 22), r_ax, font=f_sr, fill=AMBER)

    pts_xt = [(map_x_t(f["t_ca"]), map_y_rmsd(f["ca_rmsd_Xt_to_final_A"])) for f in frames_meta]
    pts_x1 = [(map_x_t(f["t_ca"]), map_y_rmsd(f["ca_rmsd_x1hat_to_final_A"])) for f in frames_meta]
    pts_sq = [(map_x_t(f["t_ca"]), map_y_seq(f["seq_crystallization_x1hat_pct"])) for f in frames_meta]

    draw.line(pts_xt, fill=INK, width=4, joint="curve")
    draw.line(pts_x1, fill=EMERALD, width=4, joint="curve")
    draw.line(pts_sq, fill=AMBER, width=4, joint="curve")

    for _, _, _, m_idx, _ in panels:
        for pts, col in ((pts_xt, INK), (pts_x1, EMERALD), (pts_sq, AMBER)):
            px, py = pts[m_idx]
            draw.ellipse([(px - 6, py - 6), (px + 6, py + 6)], fill=(255, 255, 255), outline=col, width=3)

    # Legend
    leg_y = PLOT_BOT + 46
    cx = W // 2
    items = [
        (INK, "Live ODE State Xₜ RMSD (Å)"),
        (EMERALD, "One-Step Clean Prediction X̂₁ RMSD (Å)"),
        (AMBER, "X̂₁ Sequence Crystallization (%)"),
    ]
    total_w = sum(50 + draw.textlength(lbl, font=f_sr) + 46 for _, lbl in items) - 46
    lx = cx - total_w / 2
    for col, lbl in items:
        draw.line([(lx, leg_y + 9), (lx + 38, leg_y + 9)], fill=col, width=4)
        draw.text((lx + 48, leg_y), lbl, font=f_sr, fill=col)
        lx += 50 + draw.textlength(lbl, font=f_sr) + 46

    BOT_Y = H - 46
    draw.line([(PAD_X, BOT_Y - 12), (W - PAD_X, BOT_Y - 12)], fill=RULE, width=1)
    draw.text(
        (PAD_X, BOT_Y),
        "PD-L1 Surface: Blown Frosted Glass → Alabaster Porcelain   ·   Hotspots (Ile54 / Tyr56 / Met115): Terracotta Amber   ·   Binder N → C: Emerald to Cerulean",
        font=f_sr, fill=MUTED,
    )
    rfoot = "5.04 s/SAMPLE · ~0.98 CU · 100% HOTSPOTS · 12.0% ALA"
    draw.text((W - PAD_X - draw.textlength(rfoot, font=f_ms), BOT_Y + 2), rfoot, font=f_ms, fill=FAINT)

    out_p = f"{OUT}/cycles_storyboard_flowmatching_nature.png"
    canvas.save(out_p, optimize=True)
    print(f"[SAVED] cycles_storyboard_flowmatching_nature.png ({os.path.getsize(out_p)/1024:.0f} KB)")


# ==============================================================================
# 3. DUAL FLOW MATCHING CINEMA: LIVE ODE Xt vs ONE-STEP CLEAN X̂₁(Xt)
# ==============================================================================
def compose_dual_flow():
    vf = json.load(open(VF_JSON))["frames"]
    comp_dir = f"{FRAMES}/dual_flow_comp"
    os.makedirs(comp_dir, exist_ok=True)
    for fn in os.listdir(comp_dir):
        if fn.startswith("c_") and fn.endswith(".png"):
            os.remove(os.path.join(comp_dir, fn))
    W, H = 1440, 810
    PAD_X = 46
    f_serif, f_sm, f_sr, f_m, f_ms = SERIF(26), SANS_M(16), SANS_R(14), MONO(14), MONO(12)

    traj_idxs = [int(round(i * 49 / 25.0)) for i in range(26)]
    seq = []
    for _ in range(3):
        seq.append(("traj", 0, 0, 0.0))
    for k, fidx in enumerate(traj_idxs):
        seq.append(("traj", k, fidx, (k + 1) / 32.0))
    for m in range(6):
        seq.append(("final", 26 + m, 49, (27 + m) / 32.0))
    for _ in range(8):
        seq.append(("final", 31, 49, 1.0))

    PW, PH = 656, 574
    L_X0, R_X0, MID_X, TOP_Y = PAD_X, W - PAD_X - PW, W // 2, 144

    for out_i, (kind, src_k, fidx, prog) in enumerate(seq):
        fm = vf[fidx]
        t_ca = fm["t_ca"]
        xt_r = fm["ca_rmsd_Xt_to_final_A"]
        x1_r = fm["ca_rmsd_x1hat_to_final_A"]
        sq_p = fm["seq_crystallization_x1hat_pct"]

        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)
        draw.text((PAD_X, 24), "Flow Matching Trajectory Mechanics  ·  Live Xₜ vs. Predicted X̂₁", font=f_serif, fill=INK)
        draw.text((PAD_X, 60), "Pure ODE straight-line transport (Path Tortuosity = 1.041) compared with neural one-step clean target prediction X̂₁(Xₜ)", font=f_sr, fill=MUTED)
        rtag = f"FLOW t = {t_ca:.2f}  ·  SEQ {sq_p:4.0f}%" if kind == "traj" else "t = 1.00  ·  ALL-ATOM α+β COMPLEX"
        draw.text((W - PAD_X - draw.textlength(rtag, font=f_m), 34), rtag, font=f_m, fill=EMERALD if kind == "final" else INK)
        draw.line([(PAD_X, 90), (W - PAD_X, 90)], fill=RULE, width=1)

        draw.text((L_X0, 106), "01", font=f_m, fill=FAINT)
        draw.text((L_X0 + 28, 104), "Xₜ  ·  Live Pure-ODE Flow Transport", font=f_sm, fill=INK)
        draw.text((R_X0, 106), "02", font=f_m, fill=FAINT)
        draw.text((R_X0 + 28, 104), "X̂₁(Xₜ)  ·  One-Step Clean Target Prediction", font=f_sm, fill=EMERALD)
        draw.line([(MID_X, 106), (MID_X, TOP_Y + PH + 14)], fill=RULE, width=1)

        im_l = load_white(f"{FRAMES}/dual_xt/f_{src_k:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
        im_r = load_white(f"{FRAMES}/dual_x1hat/f_{src_k:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
        canvas.paste(im_l, (L_X0, TOP_Y))
        canvas.paste(im_r, (R_X0, TOP_Y))

        st_l = f"Xₜ Cα RMSD to final X₁: {xt_r:5.2f} Å  ·  CoM {fm['com_dist_Xt_A']:4.1f} Å"
        st_r = f"X̂₁ Cα RMSD: {x1_r:5.2f} Å  ·  Sequence Crystallization: {sq_p:5.1f}%"
        draw.text((L_X0, TOP_Y + PH + 8), st_l, font=f_m, fill=MUTED)
        draw.text((R_X0, TOP_Y + PH + 8), st_r, font=f_m, fill=EMERALD if x1_r < 2.0 else MUTED)

        BAR_Y = H - 48
        draw.line([(PAD_X, BAR_Y), (W - PAD_X, BAR_Y)], fill=RULE, width=2)
        draw.line([(PAD_X, BAR_Y), (PAD_X + int((W - 2 * PAD_X) * prog), BAR_Y)], fill=EMERALD, width=3)
        draw.text((PAD_X, BAR_Y + 12), "Proteina-Complexa (64 aa) × hPD-L1 (4ZQK)  ·  Backbone Locks Early (t ≈ 0.54) while Sequence Crystallizes Late (t ≈ 0.88–0.98)", font=f_sr, fill=FAINT)
        canvas.save(f"{comp_dir}/c_{out_i:04d}.png")

    encode_mp4_and_gif(comp_dir, "cycles_flow_Xt_vs_X1hat", fps=10, gif_width=880)


# ==============================================================================
# 4. FLOW MATCHING 360° ORTHOGONAL AUDIT: 1.11 Å MD #1 vs 21.09 Å OPTIMISM TRAP
# ==============================================================================
def compose_orthogonal_360():
    comp_dir = f"{FRAMES}/orth_fm_comp"
    os.makedirs(comp_dir, exist_ok=True)
    W, H = 1440, 810
    PAD_X = 46
    f_serif, f_sm, f_sr, f_m, f_ms = SERIF(26), SANS_M(16), SANS_R(14), MONO(14), MONO(12)

    PW, PH = 656, 590
    L_X0, R_X0, MID_X, TOP_Y = PAD_X, W - PAD_X - PW, W // 2, 140

    N_ROT = 30
    for i in range(N_ROT):
        deg = int(round(360.0 * i / N_ROT))
        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)

        draw.text((PAD_X, 24), "Flow Matching Orthogonal Audit  ·  360° Turntable", font=f_serif, fill=INK)
        draw.text((PAD_X, 60), "Exposing the Boltz-2 Optimism Trap: AlphaFold 3 vs Boltz-2 on identical hPD-L1 IgV coordinates", font=f_sr, fill=MUTED)
        rtag = f"ORBIT  {deg:03d}° / 360°"
        draw.text((W - PAD_X - draw.textlength(rtag, font=f_m), 34), rtag, font=f_m, fill=FAINT)
        draw.line([(PAD_X, 90), (W - PAD_X, 90)], fill=RULE, width=1)

        draw.text((L_X0, 106), "01", font=f_m, fill=FAINT)
        draw.text((L_X0 + 28, 104), "#8 fm_self_bb07  ·  1.11 Å Consensus & #1 MD (1.23 Å)", font=f_sm, fill=EMERALD)
        draw.text((R_X0, 106), "02", font=f_m, fill=FAINT)
        draw.text((R_X0 + 28, 104), "fm_self_bb40  ·  Boltz-2 #1 Optimism Trap (21.09 Å Flip!)", font=f_sm, fill=TERRACOTTA)
        draw.line([(MID_X, 106), (MID_X, TOP_Y + PH + 16)], fill=RULE, width=1)

        im_l = load_white(f"{FRAMES}/orth_fm_left/f_{i:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
        im_r = load_white(f"{FRAMES}/orth_fm_right/f_{i:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
        canvas.paste(im_l, (L_X0, TOP_Y))
        canvas.paste(im_r, (R_X0, TOP_Y))

        draw.text((L_X0, TOP_Y + PH + 6), "B2 ipSAE 0.854 · AF3↔B2 1.11 Å · 10 ns MD 1.23 Å / f_nat 90.7% (PARETO PASS)", font=f_sr, fill=MUTED)
        draw.text((R_X0, TOP_Y + PH + 6), "B2 ipSAE 0.864 (FM #1) → AF3 ipSAE 0.095 · 21.09 Å Pose Collapse (INTERCEPTED)", font=f_sr, fill=MUTED)

        BOT_Y = H - 38
        draw.line([(PAD_X, BOT_Y - 12), (W - PAD_X, BOT_Y - 12)], fill=RULE, width=1)
        x = PAD_X
        for col, lbl in [
            (EMERALD, "AlphaFold 3 (Emerald Jade)"),
            (AMBER, "Boltz-2 (Burnished Gold)"),
            (TERRACOTTA, "hPD-L1 Hotspots (Ile54 / Tyr56 / Met115)"),
        ]:
            draw.ellipse([(x, BOT_Y + 4), (x + 10, BOT_Y + 14)], fill=col)
            draw.text((x + 18, BOT_Y), lbl, font=f_sr, fill=MUTED)
            x += int(draw.textlength(lbl, font=f_sr)) + 44
        rfoot = "TRUE 1:1 3D ROTATION (12°/FRAME)"
        draw.text((W - PAD_X - draw.textlength(rfoot, font=f_ms), BOT_Y + 2), rfoot, font=f_ms, fill=FAINT)
        canvas.save(f"{comp_dir}/c_{i:04d}.png")

    encode_mp4_and_gif(comp_dir, "cycles_flow_orthogonal_360", fps=10, gif_width=840)


if __name__ == "__main__":
    targets = sys.argv[1:] if len(sys.argv) > 1 else ["hero", "storyboard", "dual", "orth"]
    if "hero" in targets:
        compose_hero_4k()
    if "storyboard" in targets:
        compose_storyboard()
    if "dual" in targets:
        compose_dual_flow()
    if "orth" in targets:
        compose_orthogonal_360()
    print("=== FLOW MATCHING CYCLES COMPOSITION COMPLETE! ===")
