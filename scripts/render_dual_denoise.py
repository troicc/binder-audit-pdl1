import json
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

KIT = Path("/home/antigravity/binder_audit_analysis/local_render_kit")
RENDER_DIR = Path("/home/antigravity/binder_audit_analysis/pymol_renders")
ART = Path("/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/dbed748f-000a-4cad-b769-ac379e311e00")
OUT = RENDER_DIR / "dual_denoise_full"
OUT.mkdir(parents=True, exist_ok=True)
XT1 = KIT / "trajectories" / "rfd_bb49_Xt1_chimerax.pdb"
PX0 = KIT / "trajectories" / "rfd_bb49_pX0_chimerax.pdb"

FONT_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
FONT_MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"


def gf(p, s):
    try:
        return ImageFont.truetype(p, s)
    except Exception:
        return ImageFont.load_default()


def run_pymol(pml_text, name):
    p = RENDER_DIR / f"{name}.pml"
    p.write_text(pml_text)
    env = os.environ.copy()
    env["PYTHONPATH"] = str(RENDER_DIR / "pyshim")
    subprocess.run(
        ["/usr/bin/python3", "-m", "pymol", "-cq", str(p)],
        check=True,
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def render_side(tag, pdb_path, is_xt1, w=480, h=460):
    sub = OUT / tag
    sub.mkdir(parents=True, exist_ok=True)
    # Render all 50 unique denoising states (1..50) ONCE across 4 parallel workers!
    # Then we apply cinematic slow-motion pacing (frame repeats/holds) in Pillow/ffmpeg with ZERO extra ray-trace cost!
    states = list(range(1, 51))
    chunks = [states[k::4] for k in range(4)]

    def worker(wid, my_states):
        lines = [
            "reinitialize",
            "set max_threads, 1",
            "bg_color white",
            "set ray_opaque_background, 1",
            f"load {pdb_path}, traj",
            "hide everything",
            "show cartoon, traj and chain A",
            "color 0xCBD5E1, traj and chain A",
            "create target_surf, traj and chain A, 50, 1",
            "show surface, target_surf",
            "color 0xE2E8F0, target_surf",
            "set surface_quality, 0",
            "set transparency, 0.45, target_surf",
            "color 0xF87171, target_surf and resi 54+56+115",
            "create hs, traj and chain A and resi 54+56+115, 50, 1",
            "show sticks, hs",
            "color 0xEF4444, hs",
            "set stick_radius, 0.22, hs",
            "select binder, traj and chain B",
            "select binder_ca, traj and chain B and name CA",
            *[f"bond (traj and chain B and resi {i} and name N), (traj and chain B and resi {i} and name CA)" for i in range(1, 61)],
            *[f"bond (traj and chain B and resi {i} and name CA), (traj and chain B and resi {i} and name C)" for i in range(1, 61)],
            *[f"bond (traj and chain B and resi {i} and name C), (traj and chain B and resi {i} and name O)" for i in range(1, 61)],
            *[f"bond (traj and chain B and resi {i} and name C), (traj and chain B and resi {i+1} and name N)" for i in range(1, 60)],
            "alter binder, ss='L'",
            "alter binder and resi 2-26+31-58, ss='H'",
            "set cartoon_fancy_helices, 1",
            "set cartoon_smooth_loops, 1",
            "set cartoon_highlight_color, 0xE0F2FE",
            "set cartoon_oval_length, 1.40",
            "set cartoon_oval_width, 0.36",
            "set cartoon_tube_radius, 0.44",
            "spectrum count, 0x0072B2 0x0EA5E9 0x009E73, binder",
            "rebuild",
            "set ray_trace_mode, 1",
            "set ray_trace_gain, 0.06",
            "set ray_shadows, 1",
            "set ambient, 0.42",
            "set direct, 0.56",
            "set spec_reflect, 0.30",
            "set antialias, 1",
            "set orthoscopic, 1",
            "set depth_cue, 0",
            "create final_ref, traj, 50, 1",
            "orient final_ref",
            "turn y, 225",
            "turn x, 10",
            "zoom final_ref, 6.5",
            "delete final_ref",
        ]
        for st in my_states:
            lines.append(f"frame {st}")
            if is_xt1:
                if st <= 26:
                    lines.append("hide cartoon, binder")
                    lines.append("show spheres, binder_ca")
                    lines.append("set sphere_scale, 0.30, binder_ca")
                elif st <= 40:
                    frac = (st - 26) / 14.0
                    lines.append("show spheres, binder_ca")
                    lines.append(f"set sphere_scale, {0.30*(1-frac)+0.08:.3f}, binder_ca")
                    lines.append("show cartoon, binder")
                    lines.append(f"set cartoon_transparency, {0.70*(1-frac):.3f}, binder")
                else:
                    lines.append("hide spheres, binder_ca")
                    lines.append("show cartoon, binder")
                    lines.append("set cartoon_transparency, 0.0, binder")
            else:
                lines.append("hide spheres, binder_ca")
                lines.append("show cartoon, binder")
                tr = max(0.0, 0.40 * (1.0 - (st - 1) / 15.0))
                lines.append(f"set cartoon_transparency, {tr:.3f}, binder")
            lines.append(f"ray {w}, {h}")
            lines.append(f"png {sub / f'st_{st:02d}.png'}")
        run_pymol("\n".join(lines), f"dual_{tag}_w{wid}")
        return f"dual {tag} w{wid} done"

    print(f"[Dual Denoise] Rendering 50 states for {tag} (4 workers)...", flush=True)
    with ThreadPoolExecutor(max_workers=4) as ex:
        for msg in ex.map(lambda a: worker(*a), enumerate(chunks)):
            print(" ", msg, flush=True)
    return sub


def main():
    w, h = 480, 460
    d_xt1 = render_side("xt1", XT1, True, w, h)
    d_px0 = render_side("px0", PX0, False, w, h)

    # Smart slow-motion timeline (at 12 fps = ~7.5 seconds total, crystal-clear and NEVER rushed!):
    # - Hold t=50 (state 1) for 8 frames (0.67s) so viewer sees initial noise vs initial prediction
    # - Play states 1..18 (t=50..33, where pX0 unfolds rapidly) with 2x slow-mo (each state shown 2 frames = 3.0s)
    # - Play states 19..50 (t=32..1, where Xt-1 emerges & crystallizes into solid helices) at 1 frame/step (2.67s)
    # - Hold final folded state 50 for 16 frames (1.33s) so viewer appreciates final locked complex!
    timeline = [1] * 6
    for st in range(1, 19):
        timeline.extend([st, st])
    for st in range(19, 51):
        timeline.append(st)
    timeline.extend([50] * 16)

    comp_dir = OUT / "combined"
    comp_dir.mkdir(parents=True, exist_ok=True)
    W, H = w * 2 + 12, h + 112
    f_hdr = gf(FONT_BOLD, 17)
    f_sub = gf(FONT_MONO, 12)
    f_bar = gf(FONT_BOLD, 13)

    # Pre-compose each unique state 1..50 once, then copy along timeline!
    state_imgs = {}
    for st in range(1, 51):
        t_step = 51 - st
        c = Image.new("RGB", (W, H), (255, 255, 255))
        c.paste(Image.open(d_xt1 / f"st_{st:02d}.png").convert("RGB"), (0, 64))
        c.paste(Image.open(d_px0 / f"st_{st:02d}.png").convert("RGB"), (w + 12, 64))
        d = ImageDraw.Draw(c)
        d.line([(w + 6, 12), (w + 6, H - 50)], fill=(226, 232, 240), width=2)

        d.rounded_rectangle([14, 10, w - 8, 58], radius=8, fill=(239, 246, 255), outline=(0, 114, 178), width=2)
        d.text((24, 15), "True Noisy State (Xt-1 Trajectory)", fill=(0, 114, 178), font=f_hdr)
        d.text((24, 38), f"Prior N(0,I) -> Denoised Backbone  |  t = {t_step:02d} / 50", fill=(30, 41, 59), font=f_sub)

        d.rounded_rectangle([w + 20, 10, W - 14, 58], radius=8, fill=(236, 253, 245), outline=(0, 158, 115), width=2)
        d.text((w + 30, 15), "Model Clean Prediction (pX0 Trajectory)", fill=(0, 158, 115), font=f_hdr)
        d.text((w + 30, 38), "Predicted Final Fold at Step t (0 Clashes)", fill=(30, 41, 59), font=f_sub)

        bx0, bx1, by = 20, W - 20, H - 24
        d.rounded_rectangle([bx0, by, bx1, by + 9], radius=5, fill=(226, 232, 240))
        fw = max(10, int((bx1 - bx0) * ((st - 1) / 49.0)))
        d.rounded_rectangle([bx0, by, bx0 + fw, by + 9], radius=5, fill=(0, 158, 115) if st == 50 else (0, 114, 178))
        lbl = (f"RFdiffusion Reverse Diffusion (#1 rfd_bb49 on PD-L1 4ZQK)  |  t = {t_step:02d} -> 00"
               if st < 50 else
               "CONVERGED (t = 00)  |  AF3 ipSAE 0.793 · AF3<->B2 0.70 A · 10 ns MD 1.70 A · BSA 1008 A^2")
        d.text((20, H - 46), lbl, fill=(0, 158, 115) if st == 50 else (51, 65, 85), font=f_bar)
        state_imgs[st] = c

    for fi, st in enumerate(timeline):
        state_imgs[st].save(comp_dir / f"f_{fi:03d}.png")

    mp4 = RENDER_DIR / "hero_rfdiffusion_dual_Xt1_vs_pX0.mp4"
    gif = RENDER_DIR / "hero_rfdiffusion_dual_Xt1_vs_pX0.gif"
    subprocess.run([
        "ffmpeg", "-y", "-framerate", "12", "-i", str(comp_dir / "f_%03d.png"),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "17", str(mp4)
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([
        "ffmpeg", "-y", "-framerate", "12", "-i", str(comp_dir / "f_%03d.png"),
        "-vf", "scale=900:-1:flags=lanczos,split[s0][s1];[s0]palettegen=max_colors=256:stats_mode=diff[p];[s1][p]paletteuse=dither=bayer:bayer_scale=3",
        "-loop", "0", str(gif)
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"[Dual Denoise] DONE -> {mp4.name} ({mp4.stat().st_size/1e6:.2f} MB), {gif.name} ({gif.stat().st_size/1e6:.2f} MB)", flush=True)

    for f in (mp4, gif):
        shutil.copy2(f, ART / f.name)
        shutil.copy2(f, KIT / "cinema_renders" / f.name)

    cf_id = "1P9D0Eb1C8AnrSpBQBdw0tReU3mkD2qFz"
    existing = {x["name"]: x["id"] for x in json.loads(subprocess.check_output(["gdrive", "readonly", "ls", cf_id, "--json"], text=True))}
    for f in (mp4, gif):
        if f.name in existing:
            subprocess.run(["gdrive", "mutate", "update", existing[f.name], str(f)], check=True)
        else:
            subprocess.run(["gdrive", "mutate", "upload", str(f), "--parent", cf_id], check=True)
        print(f"Synced to Drive cinema_renders/: {f.name}", flush=True)


if __name__ == "__main__":
    main()
