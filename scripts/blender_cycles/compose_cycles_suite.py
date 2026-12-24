import os, math, shutil, subprocess
from PIL import Image, ImageDraw, ImageFont

FRAMES = "/home/antigravity/binder_audit_analysis/blender_studio/frames"
OUT    = "/home/antigravity/binder_audit_analysis/blender_studio/final"
ART    = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/dbed748f-000a-4cad-b769-ac379e311e00"
XT1_PDB = "/home/antigravity/binder_audit_analysis/local_render_kit/trajectories/rfd_bb49_Xt1_chimerax.pdb"
os.makedirs(OUT, exist_ok=True)

INK   = (17, 24, 39)      # #111827 charcoal gallery ink
MUTED = (100, 116, 139)   # #64748B architectural slate
FAINT = (148, 163, 184)   # #94A3B8 subtle metadata
RULE  = (226, 232, 240)   # #E2E8F0 1px hairline
ACCENT_INK = (30, 41, 59) # #1E293B progress bar ink

def load_font(paths, size):
    for p in paths:
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()

SERIF  = lambda s: load_font(["/usr/share/fonts/truetype/ibm-plex/IBMPlexSerif-Regular.ttf"], s)
SANS_M = lambda s: load_font(["/usr/share/fonts/opentype/inter/Inter-Medium.otf", "/usr/share/fonts/truetype/ibm-plex/IBMPlexSans-Medium.ttf"], s)
SANS_R = lambda s: load_font(["/usr/share/fonts/opentype/inter/Inter-Regular.otf", "/usr/share/fonts/truetype/ibm-plex/IBMPlexSans-Regular.ttf"], s)
MONO   = lambda s: load_font(["/usr/share/fonts/truetype/ibm-plex/IBMPlexMono-Regular.ttf"], s)

def load_white(path):
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return Image.alpha_composite(bg, im).convert("RGB")

def encode_mp4_and_gif(frame_dir, base_name, fps, gif_width=None):
    mp4_path = f"{OUT}/{base_name}.mp4"
    gif_path = f"{OUT}/{base_name}.gif"
    pal_path = f"{OUT}/{base_name}_pal.png"
    pattern  = f"{frame_dir}/c_%04d.png"

    subprocess.run([
        "ffmpeg", "-y", "-loglevel", "warning",
        "-framerate", str(fps), "-i", pattern,
        "-c:v", "libx264", "-crf", "16", "-preset", "slow",
        "-pix_fmt", "yuv420p", "-movflags", "+faststart",
        mp4_path
    ], check=True)

    scale_f = f"scale={gif_width}:-1:flags=lanczos," if gif_width else ""
    subprocess.run([
        "ffmpeg", "-y", "-loglevel", "warning",
        "-framerate", str(fps), "-i", pattern,
        "-vf", f"{scale_f}palettegen=max_colors=256:stats_mode=diff",
        pal_path
    ], check=True)
    subprocess.run([
        "ffmpeg", "-y", "-loglevel", "warning",
        "-framerate", str(fps), "-i", pattern, "-i", pal_path,
        "-lavfi", f"{scale_f}paletteuse=dither=bayer:bayer_scale=3:diff_mode=rectangle",
        gif_path
    ], check=True)
    if os.path.exists(pal_path):
        os.remove(pal_path)

    shutil.copy2(mp4_path, f"{ART}/{base_name}.mp4")
    shutil.copy2(gif_path, f"{ART}/{base_name}.gif")
    print(f"[ENCODED] {base_name}.mp4 ({os.path.getsize(mp4_path)/1e6:.2f} MB) | .gif ({os.path.getsize(gif_path)/1e6:.2f} MB)")

# ==============================================================================
# 1. STORYBOARD WITH EXACT 1:1 ALIGNED PHYSICS CURVE (t = 50, 38, 25, 12, 04, 00)
# ==============================================================================
def compose_storyboard():
    def mean3(pts):
        n = len(pts)
        return [sum(p[k] for p in pts)/n for k in range(3)]
    def dist3(a, b):
        return math.sqrt(sum((a[k]-b[k])**2 for k in range(3)))

    models_a, models_b = [], []
    ca_a, ca_b = [], []
    with open(XT1_PDB) as f:
        for ln in f:
            if ln.startswith("ENDMDL"):
                if ca_a and ca_b:
                    models_a.append(ca_a); models_b.append(ca_b)
                ca_a, ca_b = [], []
            elif ln.startswith("ATOM") and ln[12:16].strip() == "CA":
                xyz = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
                if ln[21] == "A": ca_a.append(xyz)
                elif ln[21] == "B": ca_b.append(xyz)
    if ca_a and ca_b:
        models_a.append(ca_a); models_b.append(ca_b)

    n_m = len(models_b)
    t_vals = [50.0 * (1.0 - i / (n_m - 1)) for i in range(n_m)]
    com_dists = [dist3(mean3(models_b[i]), mean3(models_a[i])) for i in range(n_m)]
    ref_b = models_b[-1]
    rmsds = [math.sqrt(sum(sum((models_b[i][j][k] - ref_b[j][k])**2 for k in range(3)) for j in range(len(ref_b))) / len(ref_b)) for i in range(n_m)]

    W, H = 2880, 1420
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_serif, f_sm, f_sr, f_m, f_ms = SERIF(36), SANS_M(19), SANS_R(15), MONO(15), MONO(13)
    PAD_X = 68

    draw.text((PAD_X, 38), "Reverse-Diffusion Genesis of De Novo hPD-L1 Binder #1", font=f_serif, fill=INK)
    draw.text((PAD_X, 88), "RFdiffusion SE(3) Denoising Trajectory (rfd_bb49_seq1, 60 aa)  ·  hPD-L1 IgV (PDB 4ZQK, Ile54 / Tyr56 / Met115)  ·  Blender 4.0 Cycles PBR", font=f_sr, fill=MUTED)
    rtag = "FIG. 1  ·  CYCLES 48 SPP  ·  AGX"
    draw.text((W - PAD_X - draw.textlength(rtag, font=f_ms), 52), rtag, font=f_ms, fill=FAINT)
    draw.line([(PAD_X, 124), (W - PAD_X, 124)], fill=RULE, width=1)

    frames = [
        ("sb_0_t50.png", "01", "t = 50", 0,  "Gaussian Prior · CoM 0.69 Å"),
        ("sb_1_t38.png", "02", "t = 38", 12, "Steric Extrusion · Rg 15.1 Å"),
        ("sb_2_t25.png", "03", "t = 25", 25, "Pocket Guidance · Coil"),
        ("sb_3_t12.png", "04", "t = 12", 38, "Twin-Helix Nucleation"),
        ("sb_4_t04.png", "05", "t = 04", 46, "Backbone Convergence"),
        ("sb_5_t00.png", "06", "t = 00", 49, "AF3 Full-Atom Complex"),
    ]
    GAP = 22
    PW = (W - 2 * PAD_X - 5 * GAP) // 6
    PH = int(round(PW * 840 / 960))
    TOP_Y = 186

    col_centers = []
    for i, (fn, idx_s, t_lbl, m_idx, cap) in enumerate(frames):
        x0 = PAD_X + i * (PW + GAP)
        col_centers.append(x0 + PW // 2)
        if i > 0:
            vx = x0 - GAP // 2
            draw.line([(vx, 144), (vx, TOP_Y + PH + 42)], fill=RULE, width=1)
        draw.text((x0, 144), idx_s, font=f_m, fill=FAINT)
        draw.text((x0 + 30, 142), t_lbl, font=f_sm, fill=INK)
        im = load_white(f"{FRAMES}/storyboard/{fn}").resize((PW, PH), Image.Resampling.LANCZOS)
        canvas.paste(im, (x0, TOP_Y))
        draw.text((x0, TOP_Y + PH + 12), cap, font=f_sr, fill=MUTED)

    # Pure vector PIL physics curve aligned 1:1 horizontally with t=50 -> t=00!
    PLOT_TOP = TOP_Y + PH + 84
    PLOT_BOT = H - 156
    PL_X0, PL_X1 = col_centers[0], col_centers[-1]
    draw.line([(PAD_X, PLOT_TOP - 28), (W - PAD_X, PLOT_TOP - 28)], fill=RULE, width=1)

    # Axes & subtle horizontal gridlines
    y_max_com = 20.0
    y_max_rmsd = 25.0
    def map_x(t_val):
        return PL_X0 + (50.0 - t_val) / 50.0 * (PL_X1 - PL_X0)
    def map_y_com(v):
        return PLOT_BOT - (v / y_max_com) * (PLOT_BOT - PLOT_TOP)
    def map_y_rmsd(v):
        return PLOT_BOT - (v / y_max_rmsd) * (PLOT_BOT - PLOT_TOP)

    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        yy = PLOT_BOT - frac * (PLOT_BOT - PLOT_TOP)
        draw.line([(PL_X0, yy), (PL_X1, yy)], fill=(241, 245, 249), width=1)
        lbl_l = f"{frac * y_max_com:4.1f}"
        draw.text((PL_X0 - 52, yy - 8), lbl_l, font=f_ms, fill=INK)
        lbl_r = f"{frac * y_max_rmsd:4.1f}"
        draw.text((PL_X1 + 14, yy - 8), lbl_r, font=f_ms, fill=(13, 128, 114))

    # Vertical dashed guides at the 6 exact panel timesteps (t=50, 38, 25, 12, 04, 00)
    key_ts = [50, 38, 25, 12, 4, 0]
    for tv in key_ts:
        xx = map_x(tv)
        for yy in range(int(PLOT_TOP), int(PLOT_BOT), 10):
            draw.line([(xx, yy), (xx, min(yy + 4, PLOT_BOT))], fill=(226, 232, 240), width=1)
        tl = f"t = {tv:02d}"
        tw = draw.textlength(tl, font=f_m)
        draw.text((xx - tw / 2, PLOT_BOT + 12), tl, font=f_m, fill=INK)

    # Axis spines
    draw.line([(PL_X0, PLOT_BOT), (PL_X1, PLOT_BOT)], fill=INK, width=2)
    draw.line([(PL_X0, PLOT_TOP), (PL_X0, PLOT_BOT)], fill=INK, width=2)
    draw.line([(PL_X1, PLOT_TOP), (PL_X1, PLOT_BOT)], fill=(13, 128, 114), width=2)

    # Axis titles
    draw.text((PL_X0 - 115, PLOT_TOP - 22), "Target–Binder CoM (Å)", font=f_sr, fill=INK)
    r_ax = "Backbone RMSD to X₀ (Å)"
    draw.text((PL_X1 - draw.textlength(r_ax, font=f_sr) + 95, PLOT_TOP - 22), r_ax, font=f_sr, fill=(13, 128, 114))

    # Plot curves (solid charcoal = CoM distance; dashed celadon-jade = RMSD to X0)
    pts_com  = [(map_x(t_vals[i]), map_y_com(com_dists[i])) for i in range(n_m)]
    pts_rmsd = [(map_x(t_vals[i]), map_y_rmsd(rmsds[i])) for i in range(n_m)]
    draw.line(pts_com, fill=INK, width=4, joint="curve")
    # Dashed jade curve
    for i in range(len(pts_rmsd) - 1):
        if i % 2 == 0:
            draw.line([pts_rmsd[i], pts_rmsd[i+1]], fill=(13, 128, 114), width=4)

    # Crisp open circle markers at exact 6 storyboard timesteps!
    for _, _, _, m_idx, _ in frames:
        for (px, py), col in ((pts_com[m_idx], INK), (pts_rmsd[m_idx], (13, 128, 114))):
            r = 7
            draw.ellipse([(px-r, py-r), (px+r, py+r)], fill=(255, 255, 255), outline=col, width=3)

    # Centered clean curve legend below ticks
    leg_y = PLOT_BOT + 48
    cx = W // 2
    draw.line([(cx - 390, leg_y + 9), (cx - 348, leg_y + 9)], fill=INK, width=4)
    draw.text((cx - 336, leg_y), "Target–binder CoM separation (Å)", font=f_sr, fill=INK)
    draw.line([(cx + 30, leg_y + 9), (cx + 46, leg_y + 9)], fill=(13, 128, 114), width=4)
    draw.line([(cx + 54, leg_y + 9), (cx + 70, leg_y + 9)], fill=(13, 128, 114), width=4)
    draw.text((cx + 84, leg_y), "Backbone Cα RMSD to converged fold X₀ (Å)", font=f_sr, fill=(13, 128, 114))

    # Monochrome footer
    BOT_Y = H - 52
    draw.line([(PAD_X, BOT_Y - 14), (W - PAD_X, BOT_Y - 14)], fill=RULE, width=1)
    draw.text((PAD_X, BOT_Y), "PD-L1 Surface: Blown Frosted Glass → Warm Alabaster Porcelain   ·   Hotspot Cleft (Ile54 / Tyr56 / Met115): Celadon Jade   ·   Binder N → C: Sapphire to Rose", font=f_sr, fill=MUTED)
    rfoot = "AF3 ipSAE 0.873  ·  BOLTZ-2 CONSENSUS 0.70 Å  ·  10 NS MD 1.29 Å"
    draw.text((W - PAD_X - draw.textlength(rfoot, font=f_ms), BOT_Y + 2), rfoot, font=f_ms, fill=FAINT)

    out_p = f"{OUT}/cycles_storyboard_diffusion_nature.png"
    canvas.save(out_p, quality=96)
    shutil.copy2(out_p, f"{ART}/cycles_storyboard_diffusion_nature.png")
    print("[SAVED] cycles_storyboard_diffusion_nature.png (1:1 aligned physics curve)")

# ==============================================================================
# 2. HERO ANIMATION: GENESIS -> 3D AF3 MORPH -> 10 NS MD -> 3D ORBIT
# ==============================================================================
def compose_hero_md():
    comp_dir = f"{FRAMES}/hero_md_comp"
    os.makedirs(comp_dir, exist_ok=True)
    W, H = 1040, 920
    PAD_X = 56
    f_serif, f_sm, f_sr, f_m, f_ms = SERIF(26), SANS_M(16), SANS_R(14), MONO(15), MONO(13)
    DIFF_36_IDXS = [int(round(i * 49 / 35.0)) for i in range(36)]

    # Build clean timeline with subtle holds at key moments (total 106 frames @ 12 fps = 8.8s)
    seq = []
    # Act I: Diffusion (0..35) + 3-frame pause at t=50 start so eye settles on blown-glass core
    for _ in range(3): seq.append((0, 0, "I · Reverse-Diffusion Genesis", "t = 50  ·  Gaussian prior inside target core"))
    for k in range(36):
        t_step = 50 - DIFF_36_IDXS[k]
        if t_step > 35: sub = f"t = {t_step:02d}  ·  Steric extrusion from frosted PD-L1 core"
        elif t_step > 15: sub = f"t = {t_step:02d}  ·  Hotspot-guided condensation & solidification"
        else: sub = f"t = {t_step:02d}  ·  Twin-helix nucleation onto jade cleft"
        seq.append((k, k / 95.0, "I · Reverse-Diffusion Genesis", sub))
    # Act II: 3D Full-Ribbon Morph Xt1 -> AF3 (36..47)
    for m in range(12):
        pct = int(round(100 * m / 11.0))
        seq.append((36 + m, (36 + m) / 95.0, "II · Full-Atom Sidechain Packing (AF3)", f"Relaxation {pct:3d}%  ·  4.01 Å pocket settling · fold 0.82 Å"))
    # Act III: 10 ns OpenMM MD (48..71)
    for md in range(24):
        ns = 10.0 * md / 23.0
        seq.append((48 + md, (48 + md) / 95.0, "III · 10 ns Explicit-Solvent MD (300 K)", f"Time {ns:4.1f} ns  ·  Complex CA RMSD 1.29 Å  ·  0 dissociation"))
    # Act IV: 3D Orbital Inspection (72..95) + 4-frame hero hold
    for r in range(24):
        ang = int(round(38.0 * math.sin(2.0 * math.pi * r / 24.0)))
        seq.append((72 + r, (72 + r) / 95.0, "IV · 3D Structural Pocket Inspection", f"Azimuth {ang:+3d}°  ·  AF3 / Boltz-2 Consensus 0.70 Å"))
    for _ in range(4):
        seq.append((72, 1.0, "IV · 3D Structural Pocket Inspection", "AF3 ipSAE 0.873  ·  Boltz-2 0.70 Å  ·  10 ns MD 1.29 Å"))

    for out_i, (src_k, prog, phase, status) in enumerate(seq):
        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)
        # Monochrome Swiss header (zero colored bars)
        draw.text((PAD_X, 30), "De Novo hPD-L1 Binder #1  ·  Genesis to 10 ns Dynamics", font=f_serif, fill=INK)
        draw.text((PAD_X, 66), "rfd_bb49_seq1 (60 aa)  ×  hPD-L1 IgV (PDB 4ZQK, Ile54 / Tyr56 / Met115)", font=f_sr, fill=MUTED)
        rtag = "CYCLES PBR  ·  AGX"
        draw.text((W - PAD_X - draw.textlength(rtag, font=f_ms), 40), rtag, font=f_ms, fill=FAINT)
        draw.line([(PAD_X, 96), (W - PAD_X, 96)], fill=RULE, width=1)

        # Center 800x700 3D Cycles viewport
        im = load_white(f"{FRAMES}/hero_md/f_{src_k:03d}.png")
        canvas.paste(im, ((W - im.width) // 2, 112))

        # Subtle monochrome phase label + live technical status below viewport
        BAR_Y = 838
        draw.text((PAD_X, BAR_Y - 26), phase, font=f_sm, fill=INK)
        sw = draw.textlength(status, font=f_m)
        draw.text((W - PAD_X - sw, BAR_Y - 25), status, font=f_m, fill=MUTED)

        # Ultra-clean 2px monochrome hairline progress track
        draw.line([(PAD_X, BAR_Y + 4), (W - PAD_X, BAR_Y + 4)], fill=RULE, width=2)
        px = PAD_X + int((W - 2 * PAD_X) * prog)
        draw.line([(PAD_X, BAR_Y + 4), (px, BAR_Y + 4)], fill=ACCENT_INK, width=2)
        # 4 quiet act markers on progress track
        for frac in (36/95.0, 48/95.0, 72/95.0):
            mx = PAD_X + int((W - 2 * PAD_X) * frac)
            draw.line([(mx, BAR_Y), (mx, BAR_Y + 8)], fill=FAINT, width=1)

        # Quiet bottom legend
        draw.text((PAD_X, 868), "PD-L1: Frosted Glass → Alabaster Porcelain   ·   Hotspot: Celadon Jade   ·   Binder N → C: Sapphire to Rose", font=f_sr, fill=FAINT)
        canvas.save(f"{comp_dir}/c_{out_i:04d}.png")

    encode_mp4_and_gif(comp_dir, "cycles_hero_genesis_to_md", fps=12, gif_width=760)

# ==============================================================================
# 3. DUAL COMPARISON: Xt-1 STEPWISE DIFFUSION vs pX0 ONE-STEP PREDICTION
# ==============================================================================
def compose_dual_xt1_vs_px0():
    comp_dir = f"{FRAMES}/dual_comp"
    os.makedirs(comp_dir, exist_ok=True)
    W, H = 1640, 910
    PAD_X = 52
    f_serif, f_sm, f_sr, f_m, f_ms = SERIF(28), SANS_M(17), SANS_R(14), MONO(15), MONO(13)
    DIFF_36_IDXS = [int(round(i * 49 / 35.0)) for i in range(36)]

    # Build timeline: 3-frame start hold + 36 denoising + 12 converged morph + 8 final hold = 59 frames @ 10 fps (5.9s)
    seq = []
    for _ in range(3): seq.append(("diff", 0, 50, 0.0))
    for k in range(36): seq.append(("diff", k, 50 - DIFF_36_IDXS[k], (k + 1) / 48.0))
    for m in range(12): seq.append(("morph", 36 + m, 0, (37 + m) / 48.0))
    for _ in range(8): seq.append(("morph", 47, 0, 1.0))

    PW, PH = 750, 656
    L_X0 = PAD_X
    R_X0 = W - PAD_X - PW
    MID_X = W // 2
    TOP_Y = 152

    for out_i, (kind, idx, t_step, prog) in enumerate(seq):
        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)

        draw.text((PAD_X, 28), "RFdiffusion Trajectory Mechanics  ·  Xt-1 vs. Predicted X₀", font=f_serif, fill=INK)
        draw.text((PAD_X, 66), "Actual reverse-diffusion noise state (left) compared with neural network single-step clean blueprint prediction (right)", font=f_sr, fill=MUTED)
        rtag = f"STEP  t = {t_step:02d}" if kind == "diff" else "CONVERGED  ·  AF3 FULL-ATOM"
        draw.text((W - PAD_X - draw.textlength(rtag, font=f_m), 40), rtag, font=f_m, fill=INK)
        draw.line([(PAD_X, 98), (W - PAD_X, 98)], fill=RULE, width=1)

        # Panel titles + vertical hairline divider
        draw.text((L_X0, 114), "01", font=f_m, fill=FAINT)
        draw.text((L_X0 + 30, 112), "Xₜ₋₁  ·  Stepwise Noisy Diffusion State", font=f_sm, fill=INK)
        draw.text((R_X0, 114), "02", font=f_m, fill=FAINT)
        draw.text((R_X0 + 30, 112), "pX₀  ·  Single-Step Clean Fold Prediction", font=f_sm, fill=INK)
        draw.line([(MID_X, 114), (MID_X, TOP_Y + PH + 12)], fill=RULE, width=1)

        if kind == "diff":
            im_l = load_white(f"{FRAMES}/hero_md/f_{idx:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
            im_r = load_white(f"{FRAMES}/dual_px0/f_{idx:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
            status_l = "Isotropic prior → gradual pocket condensation" if t_step > 15 else "Backbone locking into twin-helix bundle"
            status_r = "Early helical blueprint hallucinated at t ≈ 38" if t_step > 15 else "Blueprint & actual trajectory converging (Δ → 0.00 Å)"
        else:
            im_both = load_white(f"{FRAMES}/hero_md/f_{idx:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
            im_l, im_r = im_both, im_both
            status_l = "Converged fold (0.00 Å agreement) → AF3 relaxation"
            status_r = "Converged fold (0.00 Å agreement) → AF3 relaxation"

        canvas.paste(im_l, (L_X0, TOP_Y))
        canvas.paste(im_r, (R_X0, TOP_Y))
        draw.text((L_X0, TOP_Y + PH + 8), status_l, font=f_sr, fill=MUTED)
        draw.text((R_X0, TOP_Y + PH + 8), status_r, font=f_sr, fill=MUTED)

        # Clean progress hairline at bottom
        BAR_Y = H - 56
        draw.line([(PAD_X, BAR_Y), (W - PAD_X, BAR_Y)], fill=RULE, width=2)
        draw.line([(PAD_X, BAR_Y), (PAD_X + int((W - 2 * PAD_X) * prog), BAR_Y)], fill=ACCENT_INK, width=2)
        draw.text((PAD_X, BAR_Y + 14), "rfd_bb49_seq1 (60 aa)  ×  hPD-L1 IgV (4ZQK)  ·  Synchronized Fresnel Frosted-Glass → Porcelain Solidification", font=f_sr, fill=FAINT)
        canvas.save(f"{comp_dir}/c_{out_i:04d}.png")

    encode_mp4_and_gif(comp_dir, "cycles_dual_Xt1_vs_pX0", fps=10, gif_width=960)

# ==============================================================================
# 4. 360° ORTHOGONAL AUDIT TURNTABLE: CONSENSUS 0.70 Å vs POSE-FLIP 26.92 Å
# ==============================================================================
def compose_orthogonal_360():
    comp_dir = f"{FRAMES}/orth_comp"
    os.makedirs(comp_dir, exist_ok=True)
    W, H = 1480, 840
    PAD_X = 48
    f_serif, f_sm, f_sr, f_m, f_ms = SERIF(27), SANS_M(17), SANS_R(14), MONO(15), MONO(13)

    PW, PH = 668, 609
    L_X0 = PAD_X
    R_X0 = W - PAD_X - PW
    MID_X = W // 2
    TOP_Y = 148

    N_ROT = 60
    for i in range(N_ROT):
        deg = int(round(360.0 * i / N_ROT))
        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)

        draw.text((PAD_X, 26), "Orthogonal Cross-Model Structural Audit  ·  360° Turntable", font=f_serif, fill=INK)
        draw.text((PAD_X, 64), "Independent co-folding verification comparing AlphaFold 3 against Boltz-2 on identical hPD-L1 IgV coordinate frame", font=f_sr, fill=MUTED)
        rtag = f"ORBIT  {deg:03d}° / 360°"
        draw.text((W - PAD_X - draw.textlength(rtag, font=f_m), 38), rtag, font=f_m, fill=FAINT)
        draw.line([(PAD_X, 94), (W - PAD_X, 94)], fill=RULE, width=1)

        # Panel headers
        draw.text((L_X0, 110), "01", font=f_m, fill=FAINT)
        draw.text((L_X0 + 30, 108), "#1 rfd_bb49_seq1  ·  Cross-Model Consensus (0.70 Å)", font=f_sm, fill=INK)
        draw.text((R_X0, 110), "02", font=f_m, fill=FAINT)
        draw.text((R_X0 + 30, 108), "bc_l71_s897918_mpnn2  ·  Pose-Flip Failure (26.92 Å)", font=f_sm, fill=INK)
        draw.line([(MID_X, 110), (MID_X, TOP_Y + PH + 16)], fill=RULE, width=1)

        im_l = load_white(f"{FRAMES}/orth_left/f_{i:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
        im_r = load_white(f"{FRAMES}/orth_right/f_{i:03d}.png").resize((PW, PH), Image.Resampling.LANCZOS)
        canvas.paste(im_l, (L_X0, TOP_Y))
        canvas.paste(im_r, (R_X0, TOP_Y))

        draw.text((L_X0, TOP_Y + PH + 6), "AF3 ipSAE 0.873  ·  Boltz-2 ipSAE 0.858  ·  10 ns MD 1.29 Å (PASS)", font=f_sr, fill=MUTED)
        draw.text((R_X0, TOP_Y + PH + 6), "AF3 ipTM 0.88  ·  Boltz-2 docks to opposite pole  ·  26.92 Å shift (REJECTED)", font=f_sr, fill=MUTED)

        # Quiet bottom legend with minimal 8px color decode dots (zero bars/pills)
        BOT_Y = H - 40
        draw.line([(PAD_X, BOT_Y - 12), (W - PAD_X, BOT_Y - 12)], fill=RULE, width=1)
        x = PAD_X
        for col, lbl in [
            ((37, 99, 235),  "AlphaFold 3 (Cobalt Sapphire)"),
            ((217, 119, 6),  "Boltz-2 (Burnished Gold)"),
            ((19, 140, 121), "hPD-L1 Hotspot (Ile54 / Tyr56 / Met115)"),
        ]:
            draw.ellipse([(x, BOT_Y + 4), (x + 10, BOT_Y + 14)], fill=col)
            draw.text((x + 18, BOT_Y), lbl, font=f_sr, fill=MUTED)
            x += int(draw.textlength(lbl, font=f_sr)) + 48
        rfoot = "TRUE 1:1 3D ROTATION (6°/FRAME)"
        draw.text((W - PAD_X - draw.textlength(rfoot, font=f_ms), BOT_Y + 2), rfoot, font=f_ms, fill=FAINT)
        canvas.save(f"{comp_dir}/c_{i:04d}.png")

    encode_mp4_and_gif(comp_dir, "cycles_orthogonal_consensus_360", fps=15, gif_width=960)

if __name__ == "__main__":
    import sys
    targets = sys.argv[1:] if len(sys.argv) > 1 else ["storyboard", "hero", "dual", "orth"]
    if "storyboard" in targets: compose_storyboard()
    if "hero" in targets: compose_hero_md()
    if "dual" in targets: compose_dual_xt1_vs_px0()
    if "orth" in targets: compose_orthogonal_360()
    print("=== ALL SELECTED CYCLES COMPOSITIONS COMPLETE! ===")
