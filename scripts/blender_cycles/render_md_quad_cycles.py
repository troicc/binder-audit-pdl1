"""Blender 4.0 Cycles PBR studio renderer for the 2x2 Three-Paradigm + Unfolding Control 10 ns MD Cinema.

Renders 24 synchronized frames (0.0 -> 10.0 ns) for:
  - rfd_bb49: #1 RFdiffusion Lead      (#0072B2 Cobalt Sapphire lacquer)
  - bc_l61:   #3 BindCraft Lead        (#D98A00 Burnished Amber Gold lacquer)
  - fm_bb07:  #8 Flow Matching #1 MD   (#009E73 Emerald Jade lacquer)
  - bc_l80:   #12 BindCraft Unfolding  (#D55E00 Vermilion Coral lacquer)

All 4 panels share identical PD-L1 alabaster porcelain + celadon-jade hotspots (Ile54/Tyr56/Met115),
identical camera orientation, AgX filmic tone mapping, and deterministic seed = 0 (zero flicker).
"""
import math
import os
import sys
import time
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Vector

WORK_DIR = Path("/tmp/md_quad/work")
MESH_DIR = WORK_DIR / "meshes"
FRAME_DIR = WORK_DIR / "frames"
REF_PDB = WORK_DIR / "canonical_pdl1_ref.pdb"

N_FRAMES = 24
RES_X, RES_Y = 660, 380
SAMPLES = 16
AO_SAMPLES = 4

PANELS = [
    ("rfd_bb49", "#0072B2"),
    ("bc_l61",   "#D98A00"),
    ("fm_bb07",  "#009E73"),
    ("bc_l80",   "#D55E00"),
]


def srgb_to_lin(c: float) -> float:
    return ((c + 0.055) / 1.055) ** 2.4 if c > 0.04045 else c / 12.92


def hex_to_lin(h: str):
    h = h.lstrip("#")
    r, g, b = int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0
    return (srgb_to_lin(r), srgb_to_lin(g), srgb_to_lin(b), 1.0)


def parse_ref_pdb(path: Path):
    a_coords, hs_coords, b_ca = [], [], []
    for ln in path.read_text().splitlines():
        if not ln.startswith("ATOM"):
            continue
        aname = ln[12:16].strip()
        if aname.startswith("H"):
            continue
        ch = ln[21]
        resnum = int(ln[22:26])
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
        if ch == "A":
            a_coords.append(xyz)
            if resnum in (54, 56, 115):
                hs_coords.append(xyz)
        elif ch == "B" and aname == "CA":
            b_ca.append(xyz)
    return np.array(a_coords), np.array(hs_coords), np.array(b_ca)


def setup_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = SAMPLES
    scene.cycles.use_adaptive_sampling = True
    scene.cycles.adaptive_threshold = 0.025
    scene.cycles.use_denoising = False
    scene.cycles.sample_clamp_direct = 8.0
    scene.cycles.sample_clamp_indirect = 3.5
    scene.cycles.caustics_reflective = False
    scene.cycles.caustics_refractive = False
    scene.cycles.seed = 0
    scene.cycles.use_animated_seed = False
    scene.cycles.max_bounces = 3
    scene.cycles.diffuse_bounces = 2
    scene.cycles.glossy_bounces = 2
    scene.cycles.transmission_bounces = 1
    scene.cycles.transparent_max_bounces = 2
    scene.render.resolution_x = RES_X
    scene.render.resolution_y = RES_Y
    scene.render.resolution_percentage = 100
    scene.render.film_transparent = True
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGBA"
    scene.use_nodes = False
    try:
        scene.view_settings.view_transform = "AgX"
        scene.view_settings.look = "AgX - Medium High Contrast"
    except Exception:
        scene.view_settings.view_transform = "Filmic"
    scene.view_settings.exposure = 0.16

    world = bpy.data.worlds.new("StudioWorld")
    scene.world = world
    world.use_nodes = True
    wn = world.node_tree.nodes
    wn["Background"].inputs[0].default_value = (0.94, 0.96, 0.99, 1.0)
    wn["Background"].inputs[1].default_value = 0.62
    return scene


def build_pdl1_porcelain(hs_coords: np.ndarray):
    bpy.ops.wm.obj_import(filepath=str(MESH_DIR / "pdl1_md_surface.obj"), forward_axis="Y", up_axis="Z")
    pdl1_obj = bpy.context.selected_objects[0]
    pdl1_obj.name = "PDL1_Porcelain"
    bpy.ops.object.shade_smooth()

    mesh = pdl1_obj.data
    v_coords = np.empty(len(mesh.vertices) * 3, dtype=np.float32)
    mesh.vertices.foreach_get("co", v_coords)
    v_coords = v_coords.reshape(-1, 3)

    dists = np.min(np.linalg.norm(v_coords[:, None, :] - hs_coords[None, :, :], axis=2), axis=1)
    hs_w = np.clip((4.3 - dists) / (4.3 - 2.5), 0.0, 1.0)
    hs_w = hs_w * hs_w * (3.0 - 2.0 * hs_w)

    col_attr = mesh.color_attributes.new(name="HS_Mask", type="FLOAT_COLOR", domain="POINT")
    rgba = np.zeros((len(mesh.vertices), 4), dtype=np.float32)
    rgba[:, 0] = hs_w
    rgba[:, 3] = 1.0
    col_attr.data.foreach_set("color", rgba.ravel())

    mat = bpy.data.materials.new("PDL1_Porcelain_Celadon")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out_n = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    attr_n = nt.nodes.new("ShaderNodeAttribute")
    attr_n.attribute_name = "HS_Mask"
    sep_c = nt.nodes.new("ShaderNodeSeparateColor")
    ao_node = nt.nodes.new("ShaderNodeAmbientOcclusion")
    ao_node.samples = AO_SAMPLES
    ao_node.inputs["Distance"].default_value = 8.5

    mix_col = nt.nodes.new("ShaderNodeMix")
    mix_col.data_type = "RGBA"
    # Warm alabaster porcelain + kiln-glazed celadon-jade hotspots (Ile54/Tyr56/Met115)
    mix_col.inputs[6].default_value = (srgb_to_lin(0.86), srgb_to_lin(0.855), srgb_to_lin(0.845), 1.0)
    mix_col.inputs[7].default_value = (srgb_to_lin(0.24), srgb_to_lin(0.62), srgb_to_lin(0.56), 1.0)
    nt.links.new(attr_n.outputs["Color"], sep_c.inputs["Color"])
    nt.links.new(sep_c.outputs["Red"], mix_col.inputs["Factor"])

    ao_ramp = nt.nodes.new("ShaderNodeMapRange")
    ao_ramp.inputs["From Min"].default_value = 0.0
    ao_ramp.inputs["From Max"].default_value = 1.0
    ao_ramp.inputs["To Min"].default_value = 0.58
    ao_ramp.inputs["To Max"].default_value = 1.0

    mix_ao = nt.nodes.new("ShaderNodeMix")
    mix_ao.data_type = "RGBA"
    mix_ao.blend_type = "MULTIPLY"
    mix_ao.inputs["Factor"].default_value = 1.0
    nt.links.new(ao_node.outputs["AO"], ao_ramp.inputs["Value"])
    nt.links.new(mix_col.outputs[2], mix_ao.inputs[6])
    nt.links.new(ao_ramp.outputs["Result"], mix_ao.inputs[7])
    nt.links.new(mix_ao.outputs[2], princ.inputs["Base Color"])

    princ.inputs["Roughness"].default_value = 0.34
    princ.inputs["IOR"].default_value = 1.50
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = 0.28
        princ.inputs["Coat Roughness"].default_value = 0.16
    if "Sheen Weight" in princ.inputs:
        princ.inputs["Sheen Weight"].default_value = 0.16
        princ.inputs["Sheen Roughness"].default_value = 0.42

    nt.links.new(princ.outputs[0], out_n.inputs["Surface"])
    pdl1_obj.data.materials.append(mat)
    return pdl1_obj, v_coords


def make_lacquer_material(name: str, hex_color: str):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out_n = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    princ.inputs["Base Color"].default_value = hex_to_lin(hex_color)
    princ.inputs["Roughness"].default_value = 0.20
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = 0.72
        princ.inputs["Coat Roughness"].default_value = 0.08
    nt.links.new(princ.outputs[0], out_n.inputs["Surface"])
    return mat


def setup_camera_and_lights(scene, center_adj, cam_dir, v_front, v_right, v_up, cam_dist, lens_mm=85.0):
    cam_data = bpy.data.cameras.new("StudioCam")
    cam_data.lens = lens_mm
    cam_data.sensor_width = 36.0
    cam_data.clip_start = 1.0
    cam_data.clip_end = 1500.0
    cam_obj = bpy.data.objects.new("StudioCam", cam_data)
    scene.collection.objects.link(cam_obj)
    scene.camera = cam_obj

    cz = Vector(cam_dir).normalized()
    cx = Vector(v_up).cross(cz).normalized()
    cy = cz.cross(cx).normalized()
    cam_obj.location = Vector(center_adj + np.array(cz) * cam_dist)
    rm = Matrix(((cx.x, cy.x, cz.x), (cx.y, cy.y, cz.y), (cx.z, cy.z, cz.z)))
    cam_obj.rotation_mode = "QUATERNION"
    cam_obj.rotation_quaternion = rm.to_quaternion()

    def add_softbox(name, rel_dir, dist, size, energy, color):
        ld = bpy.data.lights.new(name, type="AREA")
        ld.shape = "DISK"
        ld.size = size
        ld.energy = energy
        ld.color = color
        lo = bpy.data.objects.new(name, ld)
        scene.collection.objects.link(lo)
        d = np.array(rel_dir)
        d /= np.linalg.norm(d)
        loc = Vector(center_adj + d * dist)
        lo.location = loc
        lo.rotation_euler = (Vector(center_adj) - loc).to_track_quat("-Z", "Y").to_euler()

    add_softbox("KeySoftbox", 0.55 * v_front - 0.62 * v_right + 0.65 * v_up, 85.0, 42.0, 68000.0, (1.0, 0.985, 0.955))
    add_softbox("FillSoftbox", 0.30 * v_front + 0.90 * v_right - 0.22 * v_up, 90.0, 72.0, 17000.0, (0.89, 0.95, 1.0))
    add_softbox("RimLight", -0.82 * v_front + 0.12 * v_right + 0.55 * v_up, 80.0, 36.0, 48000.0, (0.98, 0.99, 1.0))


def main():
    a_coords, hs_coords, b_ca0 = parse_ref_pdb(REF_PDB)
    pdl1_com = a_coords.mean(0)
    hs_center = hs_coords.mean(0)
    # Canonical front axis: PD-L1 center -> hotspot pocket center
    v_front = hs_center - pdl1_com
    v_front /= np.linalg.norm(v_front)
    v_seed = b_ca0[-1] - b_ca0[0]
    v_right = np.cross(v_seed, v_front)
    v_right /= np.linalg.norm(v_right)
    v_up = np.cross(v_front, v_right)
    v_up /= np.linalg.norm(v_up)

    cam_dir = 0.86 * v_front + 0.36 * v_right + 0.24 * v_up
    cam_dir /= np.linalg.norm(cam_dir)

    scene = setup_scene()
    _pdl1_obj, v_coords = build_pdl1_porcelain(hs_coords)

    # Compute ONE shared global bounding box covering PD-L1 + ALL 4 binders (incl. unfolded #12!)
    all_pts = [v_coords[::4]]
    for tag, _hex in PANELS:
        for fi in (0, N_FRAMES // 2, N_FRAMES - 1):
            bpy.ops.wm.obj_import(filepath=str(MESH_DIR / f"{tag}_f{fi:02d}.obj"), forward_axis="Y", up_axis="Z")
            o = bpy.context.selected_objects[0]
            rv = np.empty(len(o.data.vertices) * 3, dtype=np.float32)
            o.data.vertices.foreach_get("co", rv)
            all_pts.append(rv.reshape(-1, 3)[::6])
            mesh_tmp = o.data
            bpy.data.objects.remove(o, do_unlink=True)
            bpy.data.meshes.remove(mesh_tmp, do_unlink=True)
    pts = np.vstack(all_pts)
    c0 = 0.5 * (pts.min(0) + pts.max(0))
    cz = Vector(cam_dir).normalized()
    cx = Vector(v_up).cross(cz).normalized()
    cy = cz.cross(cx).normalized()
    rel = pts - c0
    px, py, pz = rel @ np.array(cx), rel @ np.array(cy), rel @ np.array(cz)
    center_adj = c0 + 0.5 * (px.min() + px.max()) * np.array(cx) + 0.5 * (py.min() + py.max()) * np.array(cy)
    span_x = float(px.max() - px.min())
    span_y = float(py.max() - py.min())
    front_z = float(pz.max())
    lens_mm, sensor_w = 85.0, 36.0
    sensor_h = sensor_w * (RES_Y / RES_X)
    fill = 0.82
    cam_dist = max(
        (span_x / fill) * (lens_mm / sensor_w) + front_z,
        (span_y / fill) * (lens_mm / sensor_h) + front_z,
    )
    setup_camera_and_lights(scene, center_adj, cam_dir, v_front, v_right, v_up, cam_dist, lens_mm=lens_mm)

    mats = {tag: make_lacquer_material(f"Mat_{tag}", hx) for tag, hx in PANELS}

    t0 = time.time()
    total = len(PANELS) * N_FRAMES
    done = 0
    for tag, _hex in PANELS:
        out_dir = FRAME_DIR / tag
        out_dir.mkdir(parents=True, exist_ok=True)
        for fi in range(N_FRAMES):
            out_png = out_dir / f"f_{fi:02d}.png"
            done += 1
            if out_png.exists() and out_png.stat().st_size > 2000:
                continue
            bpy.ops.wm.obj_import(filepath=str(MESH_DIR / f"{tag}_f{fi:02d}.obj"), forward_axis="Y", up_axis="Z")
            robj = bpy.context.selected_objects[0]
            robj.name = f"Rib_{tag}_{fi:02d}"
            bpy.ops.object.shade_smooth()
            if hasattr(robj.data, "use_auto_smooth"):
                robj.data.use_auto_smooth = True
                robj.data.auto_smooth_angle = math.radians(38.0)
            robj.data.materials.append(mats[tag])

            scene.render.filepath = str(out_png)
            bpy.ops.render.render(write_still=True)

            rmesh = robj.data
            bpy.data.objects.remove(robj, do_unlink=True)
            bpy.data.meshes.remove(rmesh, do_unlink=True)
            if done % 8 == 0 or done == total:
                elapsed = time.time() - t0
                print(f"  [{done:2d}/{total}] {tag} f_{fi:02d} ({elapsed:.1f}s elapsed, {elapsed/done:.2f}s/frame)", flush=True)

    print(f"ALL {total} CYCLES PBR MD FRAMES COMPLETE in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
