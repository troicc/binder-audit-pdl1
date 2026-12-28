"""Swiss minimalist editorial compositor for the 2x2 Three-Paradigm 10 ns Explicit-Solvent MD Cinema.

Outputs:
  - assets/cycles_md_10ns_3paradigm_quad.mp4 & docs/assets/cycles_md_10ns_3paradigm_quad.mp4
  - assets/cycles_md_10ns_3paradigm_quad.gif
  - assets/cycles_md_10ns_3paradigm_snapshot.png & docs/assets/cycles_md_10ns_3paradigm_snapshot.png
"""
import json
import os
import shutil
import subprocess
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

REPO = Path("/home/antigravity/troicc/binder-audit-pdl1")
WORK_DIR = Path("/tmp/md_quad/work")
FRAME_DIR = WORK_DIR / "frames"
COMP_DIR = WORK_DIR / "composed"
COMP_DIR.mkdir(parents=True, exist_ok=True)
TELEMETRY = json.loads((WORK_DIR / "md_quad_telemetry.json").read_text())

W, H = 1440, 960
PAD_X = 44
PW, PH = 660, 380

INK = (15, 23, 42)
MUTED = (100, 116, 139)
RULE = (226, 232, 240)
TRACK_BG = (241, 245, 249)

C_RFD = (0, 114, 178)
C_BC = (180, 83, 9)
C_FM = (0, 158, 115)
C_RED = (213, 94, 0)

PANEL_META = [
    {
        "tag": "rfd_bb49",
        "code": "01 · RFDIFFUSION LEAD",
        "title": "#1 rfd_bb49_seq1  (Locked · Score 92.38)",
        "static_note": "Last 5 ns: Pose 1.70 A  |  Fold 1.16 A  |  f_nat 82.9%  |  BSA 1008 A^2",
        "color": C_RFD,
        "pos": (PAD_X, 118),
    },
    {
        "tag": "bc_l61",
        "code": "02 · BINDCRAFT LEAD",
        "title": "#3 bc_l61_s608649  (Locked · 13.5 H-bonds)",
        "static_note": "Last 5 ns: Pose 1.60 A  |  Fold 1.37 A  |  f_nat 88.3%  |  Ala 4.9%",
        "color": C_BC,
        "pos": (W - PAD_X - PW, 118),
    },
    {
        "tag": "fm_bb07",
        "code": "03 · FLOW MATCHING (PARETO #1 MD)",
        "title": "#8 fm_self_bb07  (#1 MD Pose 1.23 A · #1 f_nat)",
        "static_note": "Last 5 ns: Pose 1.23 A  |  Fold 0.77 A  |  f_nat 90.7%  |  Ala 10.9%",
        "color": C_FM,
        "pos": (PAD_X, 522),
    },
    {
        "tag": "bc_l80",
        "code": "04 · MD UNFOLDING CONTROL (TIER 3)",
        "title": "#12 bc_l80_s126955  (C-Term Helix Unravels)",
        "static_note": "Last 5 ns: Pose 5.39 A  |  Fold 4.04 A  |  H-bonds 4.6  |  INTERCEPTED",
        "color": C_RED,
        "pos": (W - PAD_X - PW, 522),
    },
]


def load_font(paths, size):
    for p in paths:
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


SERIF = lambda s: load_font([
    "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf",
    "/usr/share/fonts/truetype/ibm-plex/IBMPlexSerif-Bold.ttf",
], s)
SANS_B = lambda s: load_font([
    "/usr/share/fonts/opentype/inter/Inter-SemiBold.otf",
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


def main():
    f_serif = SERIF(22)
    f_sub = SANS_R(13)
    f_code = MONO(11)
    f_title = SANS_B(14)
    f_mono = MONO(12)
    f_mono_b = MONO(13)

    n_frames = len(TELEMETRY["time_ns"])
    # Build smooth playback sequence: 2 hold frames at 0 ns + 24 MD frames + 5 hold frames at 10 ns
    seq = [0, 0] + list(range(n_frames)) + [n_frames - 1] * 5

    for out_i, fi in enumerate(seq):
        t_ns = TELEMETRY["time_ns"][fi]
        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)

        # Header
        draw.text((PAD_X, 22), "10 ns Explicit-Solvent MD · Three-Paradigm Champions vs. Unfolding Control", font=f_serif, fill=INK)
        draw.text((PAD_X, 55), "PBC 27-neighbor minimum-image unwrapped (AMBER14 / TIP3P, 300.9 K, 4 fs HMR) · Canonical PD-L1 (4ZQK) Alabaster Porcelain + Celadon Hotspots", font=f_sub, fill=MUTED)
        rtag = f"MD TIME  t = {t_ns:5.2f} / 10.00 ns"
        draw.text((W - PAD_X - draw.textlength(rtag, font=f_mono_b), 26), rtag, font=f_mono_b, fill=INK)
        draw.line([(PAD_X, 84), (W - PAD_X, 84)], fill=RULE, width=1)

        # Grid hairlines
        mid_x = W // 2
        mid_y = 496
        draw.line([(mid_x, 94), (mid_x, 898)], fill=RULE, width=1)
        draw.line([(PAD_X, mid_y), (W - PAD_X, mid_y)], fill=RULE, width=1)

        for pm in PANEL_META:
            x0, y0 = pm["pos"]
            tag = pm["tag"]
            col = pm["color"]
            p_rmsd = TELEMETRY["panels"][tag]["pose_rmsd_A"][fi]
            f_rmsd = TELEMETRY["panels"][tag]["fold_rmsd_A"][fi]

            # Panel top metadata
            draw.rectangle([(x0, y0 - 16), (x0 + 10, y0 - 6)], fill=col)
            draw.text((x0 + 16, y0 - 19), pm["code"], font=f_code, fill=col)
            live_txt = f"Pose {p_rmsd:4.2f} A  |  Fold {f_rmsd:4.2f} A"
            lw = draw.textlength(live_txt, font=f_mono)
            draw.text((x0 + PW - lw, y0 - 19), live_txt, font=f_mono, fill=C_RED if (tag == "bc_l80" and f_rmsd > 2.5) else INK)
            draw.text((x0, y0 - 2), pm["title"], font=f_title, fill=INK)

            # Paste Cycles PBR transparent render centered in panel box
            img_path = FRAME_DIR / tag / f"f_{fi:02d}.png"
            im = Image.open(img_path).convert("RGBA")
            # Resize slightly if needed to fit comfortably beneath header & above footer
            box_h = 336
            scale = min(PW / im.width, box_h / im.height)
            nw, nh = int(im.width * scale), int(im.height * scale)
            im_r = im.resize((nw, nh), Image.Resampling.LANCZOS)
            px = x0 + (PW - nw) // 2
            py = y0 + 20 + (box_h - nh) // 2
            canvas.paste(im_r, (px, py), im_r)

            # Panel bottom static summary
            draw.text((x0, y0 + 358), pm["static_note"], font=f_code, fill=MUTED)

        # Bottom synchronized progress bar (0 -> 10 ns)
        bar_y = 918
        bar_w = W - 2 * PAD_X
        draw.line([(PAD_X, 902), (W - PAD_X, 902)], fill=RULE, width=1)
        draw.rounded_rectangle([(PAD_X, bar_y), (PAD_X + bar_w, bar_y + 8)], radius=4, fill=TRACK_BG)
        prog = t_ns / 10.0
        if prog > 0.005:
            draw.rounded_rectangle([(PAD_X, bar_y), (PAD_X + int(bar_w * prog), bar_y + 8)], radius=4, fill=C_RFD)
        draw.text((PAD_X, 932), "0.0 ns (AF3 Equilibrated Complex)", font=f_code, fill=MUTED)
        mid_lbl = "5.0 ns (Equilibrated Window Start)"
        draw.text((PAD_X + bar_w // 2 - draw.textlength(mid_lbl, font=f_code) / 2, 932), mid_lbl, font=f_code, fill=MUTED)
        end_lbl = "10.0 ns (2.5M Steps · 0 NaN · Cys40-Cys114 2.04 A)"
        draw.text((W - PAD_X - draw.textlength(end_lbl, font=f_code), 932), end_lbl, font=f_code, fill=MUTED)

        canvas.save(COMP_DIR / f"c_{out_i:03d}.png")
        if fi == n_frames - 1 and out_i == len(seq) - 1:
            snap_a = REPO / "assets" / "cycles_md_10ns_3paradigm_snapshot.png"
            snap_d = REPO / "docs" / "assets" / "cycles_md_10ns_3paradigm_snapshot.png"
            canvas.save(snap_a, optimize=True)
            shutil.copyfile(snap_a, snap_d)

    # Encode MP4 (H.264, faststart, crisp) & GIF (palettegen/paletteuse)
    mp4_a = REPO / "assets" / "cycles_md_10ns_3paradigm_quad.mp4"
    mp4_d = REPO / "docs" / "assets" / "cycles_md_10ns_3paradigm_quad.mp4"
    gif_a = REPO / "assets" / "cycles_md_10ns_3paradigm_quad.gif"

    subprocess.run([
        "ffmpeg", "-y", "-v", "error", "-framerate", "8",
        "-i", str(COMP_DIR / "c_%03d.png"),
        "-c:v", "libx264", "-crf", "18", "-pix_fmt", "yuv420p",
        "-movflags", "+faststart", str(mp4_a),
    ], check=True)
    shutil.copyfile(mp4_a, mp4_d)

    pal = WORK_DIR / "palette.png"
    subprocess.run([
        "ffmpeg", "-y", "-v", "error", "-framerate", "8",
        "-i", str(COMP_DIR / "c_%03d.png"),
        "-vf", "scale=1080:-1:flags=lanczos,palettegen=max_colors=192:stats_mode=diff",
        str(pal),
    ], check=True)
    subprocess.run([
        "ffmpeg", "-y", "-v", "error", "-framerate", "8",
        "-i", str(COMP_DIR / "c_%03d.png"), "-i", str(pal),
        "-lavfi", "scale=1080:-1:flags=lanczos[x];[x][1:v]paletteuse=dither=bayer:bayer_scale=3",
        str(gif_a),
    ], check=True)

    print(f"DONE! MP4={mp4_a.stat().st_size/1e6:.2f} MB | GIF={gif_a.stat().st_size/1e6:.2f} MB | Snapshot saved!")


if __name__ == "__main__":
    main()
