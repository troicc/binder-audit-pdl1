import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

KIT = Path("/home/antigravity/binder_audit_analysis/local_render_kit")
RENDER_DIR = Path("/home/antigravity/binder_audit_analysis/pymol_renders")
RENDER_DIR.mkdir(parents=True, exist_ok=True)
AUDIT = json.load(open("/home/antigravity/binder_audit_analysis/final_audit/audit_master_summary.json"))

FONT_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
FONT_REG = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
FONT_MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"


def get_font(path, size):
    try:
        return ImageFont.truetype(path, size)
    except Exception:
        return ImageFont.load_default()


def run_pymol_script(pml_text: str, name: str):
    pml_path = RENDER_DIR / f"{name}.pml"
    pml_path.write_text(pml_text)
    env = os.environ.copy()
    env["PYTHONPATH"] = str(RENDER_DIR / "pyshim")
    subprocess.run(
        ["/usr/bin/python3", "-m", "pymol", "-cq", str(pml_path)],
        check=True,
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


# ==============================================================================
# 1. RE-RENDER #1 HERO 4K (Front-facing binder on coral hotspots, zero clip)
# ==============================================================================
def render_hero1_front():
    tag = "hero_rank1_rfd_bb49_seq1"
    pdb_path = KIT / "structures" / "rfd_bb49_seq1.pdb"
    raw_png = RENDER_DIR / f"{tag}_raw.png"
    out_png = RENDER_DIR / f"{tag}_4K.png"
    pml = f"""
reinitialize
set max_threads, 4
bg_color white
set ray_opaque_background, 1
load {pdb_path}, cpx

hide everything
show cartoon, cpx
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set cartoon_highlight_color, grey85
set cartoon_oval_length, 1.40
set cartoon_oval_width, 0.34

color 0xCBD5E1, chain A
create target_surf, chain A
show surface, target_surf
color 0xE2E8F0, target_surf
set surface_quality, 1
set transparency, 0.36, target_surf

select hotspots, chain A and resi 54+56+115
show sticks, hotspots
color 0xEF4444, hotspots
set stick_radius, 0.22, hotspots
color 0xF87171, target_surf and resi 54+56+115

select ss_bond, chain A and resi 40+114
show sticks, ss_bond
color 0xF59E0B, ss_bond

color 0x0072B2, chain B
dist iface_hb, chain A, chain B, mode=2, cutoff=3.5
hide labels, iface_hb
color 0xF59E0B, iface_hb
set dash_width, 3.0
set dash_gap, 0.35

set ray_trace_mode, 1
set ray_trace_gain, 0.08
set ray_shadows, 1
set ambient, 0.42
set direct, 0.55
set spec_reflect, 0.35
set spec_power, 60
set antialias, 2
set orthoscopic, 1
set depth_cue, 0

orient cpx
turn y, 200
turn x, 14
zoom cpx, 6.5
move y, -1.8
ray 1800, 1350
png {raw_png}, dpi=300
"""
    print("[Hero #1] Rendering front-facing 4K rfd_bb49_seq1 ...", flush=True)
    run_pymol_script(pml, "static_hero1_front")
    im = Image.open(raw_png).convert("RGB")
    draw = ImageDraw.Draw(im)
    W, H = im.size
    draw.rectangle([0, 0, W, 108], fill=(255, 255, 255))
    draw.text((40, 20), "#1 Overall Lead: rfd_bb49_seq1 (RFdiffusion + SolubleMPNN, 60 aa)", fill=(15, 23, 42), font=get_font(FONT_BOLD, 34))
    draw.text((40, 66), "AF3 ipSAE 0.793 | AF3<->Boltz-2 0.70 A | 10 ns MD Pose 1.70 A | BSA 1008 A^2", fill=(71, 85, 105), font=get_font(FONT_MONO, 22))
    draw.rectangle([36, H - 64, 980, H - 18], fill=(248, 250, 252), outline=(203, 213, 225), width=2)
    f_l = get_font(FONT_BOLD, 20)
    draw.ellipse([54, H - 50, 74, H - 30], fill=(203, 213, 225), outline=(100, 116, 139))
    draw.text((84, H - 52), "PD-L1 (4ZQK)", fill=(51, 65, 85), font=f_l)
    draw.ellipse([255, H - 50, 275, H - 30], fill=(0, 114, 178))
    draw.text((285, H - 52), "De Novo Binder", fill=(51, 65, 85), font=f_l)
    draw.ellipse([485, H - 50, 505, H - 30], fill=(239, 68, 68))
    draw.text((515, H - 52), "Hotspots I54/Y56/M115", fill=(51, 65, 85), font=f_l)
    draw.ellipse([785, H - 50, 805, H - 30], fill=(245, 158, 11))
    draw.text((815, H - 52), "H-bonds / S-S", fill=(51, 65, 85), font=f_l)
    im.save(out_png)
    print(f"[Hero #1] Saved {out_png}", flush=True)


# ==============================================================================
# 2. RFDIFFUSION DENOISING CINEMA MOVIE (4-Worker Parallel PyMOL Ray-Tracing!)
# ==============================================================================
def render_denoising_parallel():
    frames_dir = RENDER_DIR / "denoise_full"
    frames_dir.mkdir(parents=True, exist_ok=True)
    traj_pdb = KIT / "trajectories" / "rfd_bb49_Xt1_chimerax.pdb"
    w, h = 880, 660

    # Build full frame specs:
    # 50 denoising steps (t=50 -> t=1) + 24 showcase orbit frames (360-deg smooth rotation!) = 74 frames
    specs = []
    for st in range(1, 51):
        angle_y = 200.0 + (st - 1) * 0.4
        specs.append((len(specs), st, "denoise", 51 - st, (st - 1) / 49.0, angle_y))
    base_ang = 200.0 + 49 * 0.4
    for oi in range(24):
        angle_y = base_ang + (oi + 1) * 4.5
        specs.append((len(specs), 50, "orbit", 0, 1.0, angle_y))

    # Split across 4 parallel workers (each uses 1 thread -> 4x parallel speed!)
    chunks = [specs[i::4] for i in range(4)]

    def worker(wid, my_specs):
        lines = [
            "reinitialize",
            "set max_threads, 1",
            "set_color bg_dark, [0.043, 0.067, 0.125]",
            "bg_color bg_dark",
            "set ray_opaque_background, 1",
            f"load {traj_pdb}, traj",
            "hide everything",
            "show cartoon, traj and chain A",
            "color 0x94A3B8, traj and chain A",
            "create target_surf, traj and chain A, 50, 1",
            "show surface, target_surf",
            "color 0xCBD5E1, target_surf",
            "set surface_quality, 0",
            "set transparency, 0.42, target_surf",
            "select hs, target_surf and resi 54+56+115",
            "color 0xF43F5E, hs",
            "create hs_sticks, traj and chain A and resi 54+56+115, 50, 1",
            "show spheres, hs_sticks",
            "color 0xFB7185, hs_sticks",
            "set sphere_scale, 0.48, hs_sticks",
            "select binder, traj and chain B",
            "select binder_ca, traj and chain B and name CA",
            *[f"bond (traj and chain B and resi {i} and name C), (traj and chain B and resi {i+1} and name N)" for i in range(1, 60)],
            *[f"bond (traj and chain B and resi {i} and name N), (traj and chain B and resi {i} and name CA)" for i in range(1, 61)],
            *[f"bond (traj and chain B and resi {i} and name CA), (traj and chain B and resi {i} and name C)" for i in range(1, 61)],
            *[f"bond (traj and chain B and resi {i} and name C), (traj and chain B and resi {i} and name O)" for i in range(1, 61)],
            "alter binder, ss='L'",
            "alter binder and resi 2-26+31-58, ss='H'",
            "set cartoon_fancy_helices, 1",
            "set cartoon_smooth_loops, 1",
            "set cartoon_oval_length, 1.45",
            "set cartoon_oval_width, 0.38",
            "set cartoon_tube_radius, 0.50",
            "spectrum count, 0x38BDF8 0x14B8A6 0xFBBF24, binder",
            "rebuild",
            "set ray_shadows, 1",
            "set ambient, 0.42",
            "set direct, 0.68",
            "set spec_reflect, 0.48",
            "set spec_power, 65",
            "set antialias, 1",
            "set orthoscopic, 1",
            "set depth_cue, 0",
            "create final_ref, traj, 50, 1",
            "orient final_ref",
            "turn x, 14",
            "zoom final_ref, 10.5",
            "move y, -2.2",
            "delete final_ref",
        ]
        prev_ang = 0.0
        for f_idx, st, phase, t_step, prog, ang_y in my_specs:
            d_ang = ang_y - prev_ang
            prev_ang = ang_y
            lines.append(f"turn y, {d_ang:.2f}")
            lines.append(f"frame {st}")
            if phase == "denoise":
                if st <= 24:
                    sph_scale = 0.72 - 0.12 * (st / 24.0)
                    lines.append("show spheres, binder_ca")
                    lines.append(f"set sphere_scale, {sph_scale:.3f}, binder_ca")
                    lines.append("hide cartoon, binder")
                elif st <= 40:
                    frac = (st - 24) / 16.0
                    sph_scale = 0.60 * (1.0 - frac) + 0.12
                    cart_transp = 0.72 * (1.0 - frac)
                    lines.append("show spheres, binder_ca")
                    lines.append(f"set sphere_scale, {sph_scale:.3f}, binder_ca")
                    lines.append("show cartoon, binder")
                    lines.append(f"set cartoon_transparency, {cart_transp:.3f}, binder")
                else:
                    lines.append("hide spheres, binder_ca")
                    lines.append("show cartoon, binder")
                    lines.append("set cartoon_transparency, 0.0, binder")
            else:
                lines.append("hide spheres, binder_ca")
                lines.append("show cartoon, binder")
                lines.append("set cartoon_transparency, 0.0, binder")
            lines.append(f"ray {w}, {h}")
            lines.append(f"png {frames_dir / f'raw_{f_idx:03d}.png'}")
        run_pymol_script("\n".join(lines), f"denoise_w{wid}")
        return f"denoise worker {wid} done ({len(my_specs)} frames)"

    print("[Denoise] Launching 4 parallel PyMOL ray-tracing workers (74 frames)...", flush=True)
    with ThreadPoolExecutor(max_workers=4) as ex:
        for msg in ex.map(lambda a: worker(*a), enumerate(chunks)):
            print(" ", msg, flush=True)

    # Composite HUD cleanly on all 74 frames
    f_title = get_font(FONT_BOLD, 20)
    f_sub = get_font(FONT_REG, 13)
    f_mono = get_font(FONT_MONO, 14)
    f_sm = get_font(FONT_BOLD, 13)
    for f_idx, st, phase, t_step, prog, _ in specs:
        im = Image.open(frames_dir / f"raw_{f_idx:03d}.png").convert("RGB")
        draw = ImageDraw.Draw(im)
        W, H = im.size
        draw.text((24, 18), "RFdiffusion De Novo Generation · rfd_bb49", fill=(248, 250, 252), font=f_title)
        draw.text((24, 45), "Target: Human PD-L1 IgV (4ZQK)  |  Hotspots: Ile54, Tyr56, Met115 (Coral)", fill=(148, 163, 184), font=f_sub)
        if phase == "denoise":
            badge = f"DIFFUSION  t = {t_step:02d} / 50"
            bcol = (56, 189, 248)
        else:
            badge = "FOLDED · 0.70 Å AF3↔B2 · 1.70 Å MD"
            bcol = (16, 185, 129)
        bw = draw.textlength(badge, font=f_mono) + 22
        draw.rounded_rectangle([W - bw - 22, 16, W - 22, 46], radius=9, fill=(15, 23, 42), outline=bcol, width=2)
        draw.text((W - bw - 11, 22), badge, fill=bcol, font=f_mono)

        bx0, bx1, by = 24, W - 24, H - 30
        draw.rounded_rectangle([bx0, by, bx1, by + 9], radius=5, fill=(30, 41, 59))
        fw = max(10, int((bx1 - bx0) * prog))
        draw.rounded_rectangle([bx0, by, bx0 + fw, by + 9], radius=5, fill=(56, 189, 248) if phase == "denoise" else (16, 185, 129))
        draw.text((24, H - 52), "Gaussian Noise (t=50)", fill=(148, 163, 184), font=f_sm)
        rlbl = "2-Helix Binder Locked (t=0 · Score 92.38/100)"
        rw = draw.textlength(rlbl, font=f_sm)
        draw.text((W - rw - 24, H - 52), rlbl, fill=(45, 212, 191), font=f_sm)
        im.save(frames_dir / f"frame_{f_idx:03d}.png")

    mp4 = RENDER_DIR / "hero_rfdiffusion_denoising_dark.mp4"
    gif = RENDER_DIR / "hero_rfdiffusion_denoising_dark.gif"
    subprocess.run([
        "ffmpeg", "-y", "-framerate", "16", "-i", str(frames_dir / "frame_%03d.png"),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "17", str(mp4)
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([
        "ffmpeg", "-y", "-framerate", "15", "-i", str(frames_dir / "frame_%03d.png"),
        "-vf", "scale=840:-1:flags=lanczos,split[s0][s1];[s0]palettegen=max_colors=256:stats_mode=diff[p];[s1][p]paletteuse=dither=bayer:bayer_scale=3",
        "-loop", "0", str(gif)
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"[Denoise] DONE -> {mp4.name} ({mp4.stat().st_size/1e6:.2f} MB), {gif.name} ({gif.stat().st_size/1e6:.2f} MB)", flush=True)


# ==============================================================================
# 3. SIDE-BY-SIDE 10 NS MD STABILITY MOVIE (4-Worker Parallel!)
# ==============================================================================
def render_md_parallel():
    md_dir = RENDER_DIR / "md_frames"
    md_dir.mkdir(parents=True, exist_ok=True)
    # 50 frames (0.0 -> 10.0 ns @ 0.2 ns/frame), 480x460 per side -> 972x568 crisp side-by-side!
    w, h = 480, 460

    def render_one_parallel(tag, top_pdb, dcd_file, b_col, rot_y):
        sub = md_dir / tag
        sub.mkdir(parents=True, exist_ok=True)
        idxs = list(range(50))
        chunks = [idxs[k::4] for k in range(4)]

        def worker(wid, my_idxs):
            lines = [
                "reinitialize",
                "set max_threads, 1",
                "bg_color white",
                "set ray_opaque_background, 1",
                f"load {top_pdb}, cpx",
                f"load_traj {dcd_file}, cpx, start=1, stop=100, interval=2",
                "hide everything",
                "show cartoon, cpx",
                "set cartoon_fancy_helices, 1",
                "set cartoon_smooth_loops, 1",
                "set cartoon_oval_length, 1.35",
                "set cartoon_oval_width, 0.34",
                "color 0xCBD5E1, chain A",
                "create target_surf, chain A, 1, 1",
                "show surface, target_surf",
                "color 0xE2E8F0, target_surf",
                "set surface_quality, 0",
                "set transparency, 0.40, target_surf",
                "color 0xF87171, target_surf and resi 54+56+115",
                "create hs, chain A and resi 54+56+115, 1, 1",
                "show sticks, hs",
                "color 0xEF4444, hs",
                f"color {b_col}, chain B",
                "set ray_trace_mode, 1",
                "set ray_trace_gain, 0.06",
                "set ray_shadows, 1",
                "set ambient, 0.42",
                "set direct, 0.55",
                "set spec_reflect, 0.30",
                "set antialias, 1",
                "set orthoscopic, 1",
                "create ref0, cpx, 1, 1",
                "orient ref0",
                f"turn y, {rot_y}",
                "turn x, 12",
                "zoom ref0, 8.5",
                "delete ref0",
            ]
            for i in my_idxs:
                st = i + 2
                lines.append(f"frame {st}")
                lines.append(f"ray {w}, {h}")
                lines.append(f"png {sub / f'f_{i:03d}.png'}")
            run_pymol_script("\n".join(lines), f"md_{tag}_w{wid}")
            return f"md {tag} w{wid} done"

        print(f"[MD] Rendering 50 frames for {tag} (4 workers)...", flush=True)
        with ThreadPoolExecutor(max_workers=4) as ex:
            for msg in ex.map(lambda a: worker(*a), enumerate(chunks)):
                print(" ", msg, flush=True)
        return sub

    d_pass = render_one_parallel("rank1", KIT / "trajectories/md_rank1_rfd_bb49_seq1_top.pdb", KIT / "trajectories/md_rank1_rfd_bb49_seq1_100frames.dcd", "0x0072B2", 200)
    d_fail = render_one_parallel("rank8", KIT / "trajectories/md_rank8_unfolding_bc_l80_top.pdb", KIT / "trajectories/md_rank8_unfolding_bc_l80_100frames.dcd", "0xD55E00", 200)

    ts1 = AUDIT["md_timeseries"]["rfd_bb49_seq1"]["pose_rmsd_A"][::2]
    ts8 = AUDIT["md_timeseries"]["bc_PDL1_4zqk_l80_s126955_mpnn6"]["pose_rmsd_A"][::2]

    f_hdr = get_font(FONT_BOLD, 18)
    f_sub = get_font(FONT_MONO, 13)
    f_bar = get_font(FONT_BOLD, 14)

    comp_dir = md_dir / "combined"
    comp_dir.mkdir(parents=True, exist_ok=True)
    W, H = w * 2 + 12, h + 112
    for i in range(50):
        t_ns = (i / 49.0) * 10.0
        canvas = Image.new("RGB", (W, H), (255, 255, 255))
        canvas.paste(Image.open(d_pass / f"f_{i:03d}.png").convert("RGB"), (0, 64))
        canvas.paste(Image.open(d_fail / f"f_{i:03d}.png").convert("RGB"), (w + 12, 64))
        draw = ImageDraw.Draw(canvas)
        draw.line([(w + 6, 12), (w + 6, H - 50)], fill=(226, 232, 240), width=2)

        draw.rounded_rectangle([14, 10, w - 8, 58], radius=8, fill=(239, 246, 255), outline=(0, 114, 178), width=2)
        draw.text((24, 15), "PASS · #1 rfd_bb49_seq1 (Locked!)", fill=(0, 114, 178), font=f_hdr)
        draw.text((24, 38), f"Pose RMSD: {ts1[i]:.2f} Å | Fold 1.16 Å | BSA 1008 Å²", fill=(30, 41, 59), font=f_sub)

        draw.rounded_rectangle([w + 20, 10, W - 14, 58], radius=8, fill=(255, 247, 237), outline=(213, 94, 0), width=2)
        draw.text((w + 30, 15), "CAUGHT · #8 bc_l80_mpnn6 (Unfolding!)", fill=(213, 94, 0), font=f_hdr)
        draw.text((w + 30, 38), f"Pose RMSD: {ts8[i]:.2f} Å | Fold 4.04 Å | H-bond 4.6", fill=(30, 41, 59), font=f_sub)

        bx0, bx1, by = 20, W - 20, H - 24
        draw.rounded_rectangle([bx0, by, bx1, by + 9], radius=5, fill=(226, 232, 240))
        fw = max(10, int((bx1 - bx0) * (i / 49.0)))
        draw.rounded_rectangle([bx0, by, bx0 + fw, by + 9], radius=5, fill=(15, 23, 42))
        draw.text((20, H - 46), f"OpenMM 8+ Explicit Solvent MD (300.9 K, 4 fs HMR, PBC Unwrapped)   |   t = {t_ns:4.1f} / 10.0 ns", fill=(51, 65, 85), font=f_bar)
        canvas.save(comp_dir / f"c_{i:03d}.png")

    mp4 = RENDER_DIR / "md_10ns_stable_vs_unfolding.mp4"
    gif = RENDER_DIR / "md_10ns_stable_vs_unfolding.gif"
    subprocess.run([
        "ffmpeg", "-y", "-framerate", "14", "-i", str(comp_dir / "c_%03d.png"),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "17", str(mp4)
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([
        "ffmpeg", "-y", "-framerate", "14", "-i", str(comp_dir / "c_%03d.png"),
        "-vf", "scale=900:-1:flags=lanczos,split[s0][s1];[s0]palettegen=max_colors=256:stats_mode=diff[p];[s1][p]paletteuse=dither=bayer:bayer_scale=3",
        "-loop", "0", str(gif)
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"[MD] DONE -> {mp4.name} ({mp4.stat().st_size/1e6:.2f} MB), {gif.name} ({gif.stat().st_size/1e6:.2f} MB)", flush=True)


if __name__ == "__main__":
    render_hero1_front()
    render_denoising_parallel()
    render_md_parallel()
    print("ALL CINEMA PYMOL RENDERS & GIF/MP4 ENCODING COMPLETE!", flush=True)
