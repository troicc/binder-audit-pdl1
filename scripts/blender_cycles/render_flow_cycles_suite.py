import os
import sys
import math
import time
import numpy as np
import bpy
from mathutils import Vector, Matrix

BASE = "/home/antigravity/binder_audit_analysis/flow_blender"
MESH_DIR = f"{BASE}/meshes"
FRAME_DIR = f"{BASE}/frames"
XT_PDB = "/home/antigravity/binder_audit_analysis/flow_traj/fm_hero_vf_ode_flow_Xt_traj.pdb"
X1_PDB = "/home/antigravity/binder_audit_analysis/flow_traj/fm_hero_vf_ode_flow_x1hat_traj.pdb"
FLOW_REF_PDB = f"{MESH_DIR}/flow_final_aligned.pdb"
FM07_REF_PDB = f"{MESH_DIR}/fm07_af3_complex.pdb"

argv = sys.argv
mode = argv[argv.index("--") + 1] if "--" in argv and len(argv) > argv.index("--") + 1 else "storyboard"
print(f"=== BLENDER 4.0 CYCLES FLOW MATCHING SUITE | MODE = {mode} ===")


def srgb_to_lin(c):
    return ((c + 0.055) / 1.055) ** 2.4 if c > 0.04045 else c / 12.92


def hex_to_lin(h):
    h = h.lstrip("#")
    r, g, b = int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0
    return (srgb_to_lin(r), srgb_to_lin(g), srgb_to_lin(b), 1.0)


# Signature Flow Matching N->C lacquer ceramic palette: Deep Emerald -> Jade Teal -> Lagoon Cyan -> Cerulean Sky
FM_PALETTE_SRGB = [
    (0.015, 0.470, 0.340),
    (0.035, 0.625, 0.515),
    (0.050, 0.675, 0.740),
    (0.145, 0.505, 0.890),
]


def ramp_color(u):
    u = max(0.0, min(1.0, u))
    pos = u * (len(FM_PALETTE_SRGB) - 1)
    i0 = int(math.floor(pos))
    i1 = min(len(FM_PALETTE_SRGB) - 1, i0 + 1)
    t = pos - i0
    rgb = [FM_PALETTE_SRGB[i0][k] * (1 - t) + FM_PALETTE_SRGB[i1][k] * t for k in range(3)]
    return (srgb_to_lin(rgb[0]), srgb_to_lin(rgb[1]), srgb_to_lin(rgb[2]), 1.0)


def parse_pdb_chain(path, chain=None):
    atoms, ca, hs = [], {}, []
    with open(path) as f:
        for ln in f:
            if not ln.startswith("ATOM"):
                continue
            aname = ln[12:16].strip()
            if aname.startswith("H"):
                continue
            ch = ln[21]
            if chain is not None and ch != chain:
                continue
            resnum = int(ln[22:26])
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            atoms.append((ch, resnum, aname, xyz))
            if aname == "CA":
                ca[(ch, resnum)] = xyz
            if ch == "A" and resnum in (54, 56, 115):
                hs.append(xyz)
    return atoms, ca, np.array(hs) if hs else np.zeros((0, 3))


def parse_traj_backbone_frames(path):
    """Parse Flow Matching trajectory respecting partially-latent two-modality physics.

    In Proteina-Complexa, `bb_ca` (CA) is an explicit Euclidean flow defined at all
    t in [0, 1], whereas N/C/O are decoded from `local_latents` (which stay near
    t_latent = 0 until late in the trajectory, producing unphysical 15-227 A offsets
    when decoded prematurely). We therefore:
      1. Always retain all 64 exact CA coordinates (`ca_atoms`).
      2. Retain N/C/O atoms (`nco_atoms`) ONLY for residues whose decoded (N, CA, C, O)
         frame satisfies physical covalent geometry (N-CA, CA-C, C-O, CA-O bounds).
      3. Record consecutive CA(i)-CA(i+1) links (`ca_links`) whenever 2.9 < d < 4.6 A.
    """
    raw_frames, cur = [], {}
    keep_atoms = {"N", "CA", "C", "O"}
    with open(path) as f:
        for ln in f:
            if ln.startswith("ENDMDL"):
                if cur:
                    raw_frames.append(cur)
                cur = {}
            elif ln.startswith("ATOM") and ln[21] == "B":
                aname = ln[12:16].strip()
                if aname not in keep_atoms:
                    continue
                resnum = int(ln[22:26])
                xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                cur.setdefault(resnum, {})[aname] = xyz
    if cur:
        raw_frames.append(cur)

    frames = []
    for res_map in raw_frames:
        res_ids = sorted(res_map.keys())
        ca_atoms = []
        nco_atoms = []
        ca_links = []
        for r in res_ids:
            amap = res_map[r]
            if "CA" not in amap:
                continue
            ca = amap["CA"]
            ca_atoms.append((r, "CA", ca))
            if "N" in amap and "C" in amap and "O" in amap:
                d_nca = float(np.linalg.norm(amap["N"] - ca))
                d_cac = float(np.linalg.norm(amap["C"] - ca))
                d_co = float(np.linalg.norm(amap["C"] - amap["O"]))
                d_cao = float(np.linalg.norm(amap["O"] - ca))
                if (1.10 < d_nca < 1.85) and (1.15 < d_cac < 1.90) and (0.95 < d_co < 1.60) and (d_cao < 2.80):
                    nco_atoms.append((r, "N", amap["N"]))
                    nco_atoms.append((r, "C", amap["C"]))
                    nco_atoms.append((r, "O", amap["O"]))
        for idx in range(len(res_ids) - 1):
            r1, r2 = res_ids[idx], res_ids[idx + 1]
            if r2 == r1 + 1 and "CA" in res_map[r1] and "CA" in res_map[r2]:
                p1, p2 = res_map[r1]["CA"], res_map[r2]["CA"]
                d = float(np.linalg.norm(p2 - p1))
                if 2.9 < d < 4.6:
                    ca_links.append((r1, p1, p2, d))
        frames.append({"ca": ca_atoms, "nco": nco_atoms, "links": ca_links})
    return frames


def smoothstep(x):
    x = max(0.0, min(1.0, x))
    return x * x * (3.0 - 2.0 * x)


ref_atoms, ref_ca, hs_coords = parse_pdb_chain(FLOW_REF_PDB)
a_coords = np.array([xyz for ch, r, an, xyz in ref_atoms if ch == "A"])
b_atoms_flow = [(r, an, xyz) for ch, r, an, xyz in ref_atoms if ch == "B"]
b_ca_flow = np.array([ref_ca[("B", r)] for r in sorted(r for ch, r in ref_ca if ch == "B")])
pdl1_com = a_coords.mean(0)
binder_com = b_ca_flow.mean(0)

# Orthonormal gallery axes anchored on PD-L1 -> hotspot pocket -> Flow binder
v_front = binder_com - pdl1_com
v_front /= np.linalg.norm(v_front)
hs_center = hs_coords.mean(0)
v_seed = b_ca_flow[-1] - b_ca_flow[0]
if np.linalg.norm(np.cross(v_seed, v_front)) < 1e-3:
    v_seed = np.array([0.0, 0.0, 1.0])
v_right = np.cross(v_seed, v_front)
v_right /= np.linalg.norm(v_right)
v_up = np.cross(v_front, v_right)
v_up /= np.linalg.norm(v_up)


def setup_scene(res_x, res_y, samples, ao_samples, max_bounces=3, trans_bounces=5):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = samples
    scene.cycles.use_adaptive_sampling = True
    scene.cycles.adaptive_threshold = 0.024 if samples <= 24 else 0.015
    scene.cycles.use_denoising = False
    scene.cycles.sample_clamp_direct = 8.0
    scene.cycles.sample_clamp_indirect = 4.0
    scene.cycles.caustics_reflective = False
    scene.cycles.caustics_refractive = False
    scene.cycles.seed = 0
    scene.cycles.use_animated_seed = False
    scene.cycles.max_bounces = max_bounces
    scene.cycles.diffuse_bounces = 2
    scene.cycles.glossy_bounces = 2
    scene.cycles.transmission_bounces = 2
    scene.cycles.transparent_max_bounces = trans_bounces
    scene.render.resolution_x = res_x
    scene.render.resolution_y = res_y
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
    wn["Background"].inputs[1].default_value = 0.60
    return scene


def build_pdl1(ao_samples=8, hotspot_srgb=(0.86, 0.36, 0.14)):
    """Alabaster porcelain PD-L1 surface with warm terracotta-amber glazed hotspots (Ile54/Tyr56/Met115)."""
    bpy.ops.wm.obj_import(filepath=f"{MESH_DIR}/pdl1_flow_surface.obj", forward_axis="Y", up_axis="Z")
    pdl1_obj = bpy.context.selected_objects[0]
    pdl1_obj.name = "PDL1_Surface"
    bpy.ops.object.shade_smooth()

    mesh = pdl1_obj.data
    v_coords = np.empty(len(mesh.vertices) * 3, dtype=np.float32)
    mesh.vertices.foreach_get("co", v_coords)
    v_coords = v_coords.reshape(-1, 3)

    dists = np.min(np.linalg.norm(v_coords[:, None, :] - hs_coords[None, :, :], axis=2), axis=1)
    hs_w = np.clip((4.3 - dists) / (4.3 - 2.5), 0.0, 1.0)
    hs_w = hs_w * hs_w * (3.0 - 2.0 * hs_w)

    col_attr = mesh.color_attributes.new(name="HS_Mask", type="FLOAT_COLOR", domain="POINT")
    rgba_arr = np.zeros((len(mesh.vertices), 4), dtype=np.float32)
    rgba_arr[:, 0] = hs_w
    rgba_arr[:, 3] = 1.0
    col_attr.data.foreach_set("color", rgba_arr.ravel())

    mat = bpy.data.materials.new("PDL1_Porcelain_Glass")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out_n = nt.nodes.new("ShaderNodeOutputMaterial")
    mix_sh = nt.nodes.new("ShaderNodeMixShader")
    trans_bsdf = nt.nodes.new("ShaderNodeBsdfTransparent")
    trans_bsdf.inputs["Color"].default_value = (1.0, 1.0, 1.0, 1.0)

    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    attr_n = nt.nodes.new("ShaderNodeAttribute")
    attr_n.attribute_name = "HS_Mask"
    sep_c = nt.nodes.new("ShaderNodeSeparateColor")

    ao_node = nt.nodes.new("ShaderNodeAmbientOcclusion")
    ao_node.samples = ao_samples
    ao_node.inputs["Distance"].default_value = 8.5

    mix_col = nt.nodes.new("ShaderNodeMix")
    mix_col.data_type = "RGBA"
    mix_col.inputs[6].default_value = (srgb_to_lin(0.84), srgb_to_lin(0.845), srgb_to_lin(0.87), 1.0)
    mix_col.inputs[7].default_value = (
        srgb_to_lin(hotspot_srgb[0]),
        srgb_to_lin(hotspot_srgb[1]),
        srgb_to_lin(hotspot_srgb[2]),
        1.0,
    )
    nt.links.new(attr_n.outputs["Color"], sep_c.inputs["Color"])
    nt.links.new(sep_c.outputs["Red"], mix_col.inputs["Factor"])

    ao_ramp = nt.nodes.new("ShaderNodeMapRange")
    ao_ramp.inputs["From Min"].default_value = 0.0
    ao_ramp.inputs["From Max"].default_value = 1.0
    ao_ramp.inputs["To Min"].default_value = 0.56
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
        princ.inputs["Coat Weight"].default_value = 0.32
        princ.inputs["Coat Roughness"].default_value = 0.16
    if "Sheen Weight" in princ.inputs:
        princ.inputs["Sheen Weight"].default_value = 0.18
        princ.inputs["Sheen Roughness"].default_value = 0.42

    geom_n = nt.nodes.new("ShaderNodeNewGeometry")
    lw = nt.nodes.new("ShaderNodeLayerWeight")
    lw.inputs["Blend"].default_value = 0.36
    val_solid = nt.nodes.new("ShaderNodeValue")
    val_solid.name = "SolidFactor"
    val_solid.outputs[0].default_value = 1.0

    math_pow = nt.nodes.new("ShaderNodeMath")
    math_pow.operation = "POWER"
    math_pow.inputs[1].default_value = 1.45
    math_mul = nt.nodes.new("ShaderNodeMath")
    math_mul.operation = "MULTIPLY"
    math_mul.inputs[1].default_value = 0.50
    math_add = nt.nodes.new("ShaderNodeMath")
    math_add.operation = "ADD"
    math_add.inputs[1].default_value = 0.06
    nt.links.new(lw.outputs["Facing"], math_pow.inputs[0])
    nt.links.new(math_pow.outputs[0], math_mul.inputs[0])
    nt.links.new(math_mul.outputs[0], math_add.inputs[0])

    bf_scale = nt.nodes.new("ShaderNodeMix")
    bf_scale.data_type = "FLOAT"
    bf_scale.inputs[2].default_value = 1.0
    bf_scale.inputs[3].default_value = 0.22
    nt.links.new(geom_n.outputs["Backfacing"], bf_scale.inputs["Factor"])

    frosted_clean = nt.nodes.new("ShaderNodeMath")
    frosted_clean.operation = "MULTIPLY"
    nt.links.new(math_add.outputs[0], frosted_clean.inputs[0])
    nt.links.new(bf_scale.outputs[0], frosted_clean.inputs[1])

    mix_alpha = nt.nodes.new("ShaderNodeMix")
    mix_alpha.data_type = "FLOAT"
    mix_alpha.inputs[3].default_value = 1.0
    nt.links.new(val_solid.outputs[0], mix_alpha.inputs["Factor"])
    nt.links.new(frosted_clean.outputs[0], mix_alpha.inputs[2])

    hs_front = nt.nodes.new("ShaderNodeMath")
    hs_front.operation = "MULTIPLY"
    nt.links.new(sep_c.outputs["Red"], hs_front.inputs[0])
    nt.links.new(bf_scale.outputs[0], hs_front.inputs[1])
    math_hs_boost = nt.nodes.new("ShaderNodeMath")
    math_hs_boost.operation = "MULTIPLY"
    math_hs_boost.inputs[1].default_value = 0.50
    nt.links.new(hs_front.outputs[0], math_hs_boost.inputs[0])

    math_max = nt.nodes.new("ShaderNodeMath")
    math_max.operation = "MAXIMUM"
    nt.links.new(mix_alpha.outputs[0], math_max.inputs[0])
    nt.links.new(math_hs_boost.outputs[0], math_max.inputs[1])

    nt.links.new(math_max.outputs[0], mix_sh.inputs["Fac"])
    nt.links.new(trans_bsdf.outputs[0], mix_sh.inputs[1])
    nt.links.new(princ.outputs[0], mix_sh.inputs[2])
    nt.links.new(mix_sh.outputs[0], out_n.inputs["Surface"])
    pdl1_obj.data.materials.append(mat)
    return pdl1_obj, v_coords, val_solid


def make_nc_ribbon_material():
    mat = bpy.data.materials.new("FM_Lacquered_Ceramic")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    attr = nt.nodes.new("ShaderNodeAttribute")
    attr.attribute_name = "NC_Grad"
    nt.links.new(attr.outputs["Color"], princ.inputs["Base Color"])
    princ.inputs["Roughness"].default_value = 0.20
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = 0.74
        princ.inputs["Coat Roughness"].default_value = 0.08
    nt.links.new(princ.outputs[0], out.inputs["Surface"])
    return mat


def make_solid_lacquer_material(name, hex_color, roughness=0.20, coat=0.72, metallic=0.0):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    princ.inputs["Base Color"].default_value = hex_to_lin(hex_color)
    princ.inputs["Roughness"].default_value = roughness
    princ.inputs["Metallic"].default_value = metallic
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = coat
        princ.inputs["Coat Roughness"].default_value = 0.09
    nt.links.new(princ.outputs[0], out.inputs["Surface"])
    return mat


def make_obj_color_material():
    mat = bpy.data.materials.new("ObjColor_FM_Ceramic")
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    info = nt.nodes.new("ShaderNodeObjectInfo")
    nt.links.new(info.outputs["Color"], princ.inputs["Base Color"])
    princ.inputs["Roughness"].default_value = 0.22
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = 0.60
        princ.inputs["Coat Roughness"].default_value = 0.10
    nt.links.new(princ.outputs[0], out.inputs["Surface"])
    return mat


def import_ribbon(obj_path, name, mat, ca_ref=None):
    bpy.ops.wm.obj_import(filepath=obj_path, forward_axis="Y", up_axis="Z")
    obj = bpy.context.selected_objects[0]
    obj.name = name
    bpy.ops.object.shade_smooth()
    if hasattr(obj.data, "use_auto_smooth"):
        obj.data.use_auto_smooth = True
        obj.data.auto_smooth_angle = math.radians(38.0)
    rmesh = obj.data
    rv = np.empty(len(rmesh.vertices) * 3, dtype=np.float32)
    rmesh.vertices.foreach_get("co", rv)
    rv = rv.reshape(-1, 3)
    if ca_ref is not None:
        nearest_idx = np.argmin(np.linalg.norm(rv[:, None, :] - ca_ref[None, :, :], axis=2), axis=1)
        r_cols = np.array([ramp_color(i / max(1, len(ca_ref) - 1)) for i in nearest_idx], dtype=np.float32)
        rc_attr = rmesh.color_attributes.new(name="NC_Grad", type="FLOAT_COLOR", domain="POINT")
        rc_attr.data.foreach_set("color", r_cols.ravel())
    obj.data.materials.append(mat)
    return obj, rv


def setup_camera_and_lights(scene, center_adj, cam_dir, v_up_axis, cam_dist, lens_mm=85.0):
    cam_data = bpy.data.cameras.new("StudioCam")
    cam_data.lens = lens_mm
    cam_data.sensor_width = 36.0
    cam_data.clip_start = 1.0
    cam_data.clip_end = 1500.0
    cam_obj = bpy.data.objects.new("StudioCam", cam_data)
    scene.collection.objects.link(cam_obj)
    scene.camera = cam_obj

    def aim_camera(c_dir, c_dist):
        cz = Vector(c_dir).normalized()
        cx = Vector(v_up_axis).cross(cz).normalized()
        cy = cz.cross(cx).normalized()
        cam_obj.location = Vector(center_adj + np.array(cz) * c_dist)
        rm = Matrix(((cx.x, cy.x, cz.x), (cx.y, cy.y, cz.y), (cx.z, cy.z, cz.z)))
        cam_obj.rotation_mode = "QUATERNION"
        cam_obj.rotation_quaternion = rm.to_quaternion()

    aim_camera(cam_dir, cam_dist)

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
        return lo

    add_softbox("KeySoftbox", 0.55 * v_front - 0.62 * v_right + 0.65 * v_up, 85.0, 42.0, 68000.0, (1.0, 0.985, 0.955))
    add_softbox("FillSoftbox", 0.30 * v_front + 0.90 * v_right - 0.22 * v_up, 90.0, 72.0, 17000.0, (0.89, 0.95, 1.0))
    add_softbox("RimLight", -0.82 * v_front + 0.12 * v_right + 0.55 * v_up, 80.0, 36.0, 48000.0, (0.98, 0.99, 1.0))
    return cam_obj, aim_camera


def compute_framing(v_coords, rv, cam_dir, res_x, res_y, fill=0.80, lens_mm=85.0):
    all_pts = np.vstack([v_coords[::5], rv[::5]])
    c0 = 0.5 * (all_pts.min(axis=0) + all_pts.max(axis=0))
    cz = Vector(cam_dir).normalized()
    cx = Vector(v_up).cross(cz).normalized()
    cy = cz.cross(cx).normalized()
    rel = all_pts - c0
    px = rel @ np.array(cx)
    py = rel @ np.array(cy)
    pz = rel @ np.array(cz)
    center_adj = c0 + 0.5 * (px.min() + px.max()) * np.array(cx) + 0.5 * (py.min() + py.max()) * np.array(cy)
    span_x = float(px.max() - px.min())
    span_y = float(py.max() - py.min())
    front_z = float(pz.max())
    sensor_w = 36.0
    sensor_h = sensor_w * (res_y / res_x)
    cam_dist = max(
        (span_x / fill) * (lens_mm / sensor_w) + front_z,
        (span_y / fill) * (lens_mm / sensor_h) + front_z,
    )
    return center_adj, cam_dist


def build_sticks_helper(scene, mat_obj_grad, n_res=64):
    sticks_col = bpy.data.collections.new("InterfaceSticks")
    scene.collection.children.link(sticks_col)
    bpy.ops.mesh.primitive_uv_sphere_add(segments=12, ring_count=8, radius=0.22)
    ps = bpy.context.active_object
    bpy.ops.object.shade_smooth()
    sph_mesh = ps.data
    sph_mesh.materials.append(mat_obj_grad)
    bpy.data.objects.remove(ps)

    bpy.ops.mesh.primitive_cylinder_add(vertices=10, radius=0.19, depth=1.0)
    pc = bpy.context.active_object
    bpy.ops.object.shade_smooth()
    cyl_mesh = pc.data
    cyl_mesh.materials.append(mat_obj_grad)
    bpy.data.objects.remove(pc)

    def set_sticks(b_atoms, scale=1.0):
        for o in list(sticks_col.objects):
            bpy.data.objects.remove(o)
        if b_atoms is None or scale <= 0.01:
            return
        iface_res = set()
        for rnum, aname, xyz in b_atoms:
            if np.min(np.linalg.norm(a_coords - xyz, axis=1)) < 4.3:
                iface_res.add(rnum)
        by_res = {}
        for rnum, aname, xyz in b_atoms:
            if rnum in iface_res and aname not in ("N", "C", "O"):
                by_res.setdefault(rnum, []).append((aname, xyz))
        for rnum, alist in by_res.items():
            col_rgba = ramp_color((rnum - 1) / max(1.0, float(n_res - 1)))
            for aname, xyz in alist:
                o = bpy.data.objects.new(f"st_s_{rnum}_{aname}", sph_mesh)
                o.location = Vector(xyz)
                o.scale = (scale, scale, scale)
                o.color = col_rgba
                sticks_col.objects.link(o)
            for i in range(len(alist)):
                for j in range(i + 1, len(alist)):
                    p1, p2 = alist[i][1], alist[j][1]
                    v = p2 - p1
                    d = float(np.linalg.norm(v))
                    if 0.8 < d < 1.85:
                        o = bpy.data.objects.new(f"st_c_{rnum}_{i}_{j}", cyl_mesh)
                        o.location = Vector(0.5 * (p1 + p2))
                        o.scale = (scale, scale, d * scale)
                        o.rotation_mode = "QUATERNION"
                        o.rotation_quaternion = Vector((0, 0, 1)).rotation_difference(Vector(v / d))
                        o.color = col_rgba
                        sticks_col.objects.link(o)
    return set_sticks


def build_beads_helper(scene, mat_obj_grad, n_res=64):
    beads_col = bpy.data.collections.new("FlowBeads")
    scene.collection.children.link(beads_col)

    bpy.ops.mesh.primitive_uv_sphere_add(segments=14, ring_count=10, radius=0.62)
    bp_ca = bpy.context.active_object
    bpy.ops.object.shade_smooth()
    ca_mesh = bp_ca.data
    ca_mesh.materials.append(mat_obj_grad)
    bpy.data.objects.remove(bp_ca)

    bpy.ops.mesh.primitive_uv_sphere_add(segments=12, ring_count=8, radius=0.44)
    bp_nco = bpy.context.active_object
    bpy.ops.object.shade_smooth()
    nco_mesh = bp_nco.data
    nco_mesh.materials.append(mat_obj_grad)
    bpy.data.objects.remove(bp_nco)

    bpy.ops.mesh.primitive_cylinder_add(vertices=12, radius=0.22, depth=1.0)
    bp_cyl = bpy.context.active_object
    bpy.ops.object.shade_smooth()
    link_mesh = bp_cyl.data
    link_mesh.materials.append(mat_obj_grad)
    bpy.data.objects.remove(bp_cyl)

    def set_beads(frame_data, scale=1.0):
        for o in list(beads_col.objects):
            bpy.data.objects.remove(o)
        if frame_data is None or scale <= 0.01:
            return
        for idx_a, (rnum, aname, xyz) in enumerate(frame_data["ca"]):
            o = bpy.data.objects.new(f"bd_ca_{idx_a}", ca_mesh)
            o.location = Vector(xyz)
            o.scale = (scale, scale, scale)
            o.color = ramp_color((rnum - 1) / max(1.0, float(n_res - 1)))
            beads_col.objects.link(o)
        for idx_a, (rnum, aname, xyz) in enumerate(frame_data["nco"]):
            o = bpy.data.objects.new(f"bd_nco_{idx_a}", nco_mesh)
            o.location = Vector(xyz)
            o.scale = (scale, scale, scale)
            o.color = ramp_color((rnum - 1) / max(1.0, float(n_res - 1)))
            beads_col.objects.link(o)
        for idx_l, (r1, p1, p2, d) in enumerate(frame_data["links"]):
            v = p2 - p1
            o = bpy.data.objects.new(f"bd_lnk_{idx_l}", link_mesh)
            o.location = Vector(0.5 * (p1 + p2))
            o.scale = (scale, scale, d * scale)
            o.rotation_mode = "QUATERNION"
            o.rotation_quaternion = Vector((0, 0, 1)).rotation_difference(Vector(v / d))
            o.color = ramp_color((r1 - 0.5) / max(1.0, float(n_res - 1)))
            beads_col.objects.link(o)
    return set_beads


CAM_BASE_DIR = 0.90 * v_front + 0.30 * v_right + 0.22 * v_up
CAM_BASE_DIR /= np.linalg.norm(CAM_BASE_DIR)


def render_if_needed(scene, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 5000:
        print(f"[SKIP] {os.path.basename(out_path)} exists")
        return
    t0 = time.time()
    scene.render.filepath = out_path
    bpy.ops.render.render(write_still=True)
    print(f"[DONE] {os.path.basename(out_path)} in {time.time() - t0:.1f}s")


# ==============================================================================
# MODE 1: STUDIO 4K HERO RENDER OF #8 fm_self_bb07 (PARETO FLOW MD #1 CHAMPION)
# ==============================================================================
if mode == "hero_4k":
    out_dir = f"{FRAME_DIR}/hero_4k"
    os.makedirs(out_dir, exist_ok=True)
    scene = setup_scene(1800, 1350, samples=48, ao_samples=10, max_bounces=4, trans_bounces=4)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=10)
    val_solid.outputs[0].default_value = 1.0
    mat_rib = make_nc_ribbon_material()
    mat_obj = make_obj_color_material()
    fm07_atoms, fm07_ca, _ = parse_pdb_chain(FM07_REF_PDB)
    fm07_b_atoms = [(r, an, xyz) for ch, r, an, xyz in fm07_atoms if ch == "B"]
    fm07_b_ca = np.array([fm07_ca[("B", r)] for r in sorted(r for ch, r in fm07_ca if ch == "B")])
    fm07_rib, rv = import_ribbon(f"{MESH_DIR}/fm07_af3.obj", "FM07_Hero_Ribbon", mat_rib, ca_ref=fm07_b_ca)
    # Aim specifically at fm07's pocket side
    vf07 = fm07_b_ca.mean(0) - pdl1_com
    vf07 /= np.linalg.norm(vf07)
    vr07 = np.cross(v_up, vf07)
    vr07 /= np.linalg.norm(vr07)
    cam_dir_07 = 0.80 * vf07 + 0.52 * vr07 + 0.25 * v_up
    cam_dir_07 /= np.linalg.norm(cam_dir_07)
    center_adj, cam_dist = compute_framing(v_coords, rv, cam_dir_07, 1800, 1350, fill=0.80)
    setup_camera_and_lights(scene, center_adj, cam_dir_07, v_up, cam_dist)
    set_sticks = build_sticks_helper(scene, mat_obj, n_res=len(fm07_b_ca))
    set_sticks(fm07_b_atoms, 1.0)
    render_if_needed(scene, f"{out_dir}/hero_rank8_fm_self_bb07_raw.png")

# ==============================================================================
# MODE 2: 6-FRAME FLOW MATCHING PHASE-TRANSITION STORYBOARD (960 x 840, 36 SPP)
# ==============================================================================
elif mode == "storyboard":
    out_dir = f"{FRAME_DIR}/storyboard"
    os.makedirs(out_dir, exist_ok=True)
    scene = setup_scene(960, 840, samples=36, ao_samples=8, max_bounces=4, trans_bounces=6)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=8)
    mat_rib = make_nc_ribbon_material()
    mat_obj = make_obj_color_material()
    final_rib, rv = import_ribbon(f"{MESH_DIR}/flow_final_ribbon.obj", "Flow_Final_Ribbon", mat_rib, ca_ref=b_ca_flow)
    center_adj, cam_dist = compute_framing(v_coords, rv, CAM_BASE_DIR, 960, 840, fill=0.78)
    setup_camera_and_lights(scene, center_adj, CAM_BASE_DIR, v_up, cam_dist)
    set_sticks = build_sticks_helper(scene, mat_obj, n_res=len(b_ca_flow))
    set_beads = build_beads_helper(scene, mat_obj, n_res=len(b_ca_flow))
    xt_frames = parse_traj_backbone_frames(XT_PDB)

    specs = [
        ("fm_sb_0.png", 0,  0.00, False),
        ("fm_sb_1.png", 6,  0.10, False),
        ("fm_sb_2.png", 12, 0.28, False),
        ("fm_sb_3.png", 18, 0.56, False),
        ("fm_sb_4.png", 24, 0.82, False),
        ("fm_sb_5.png", 49, 1.00, True),
    ]
    for fn, fidx, sf, is_final in specs:
        val_solid.outputs[0].default_value = sf
        if is_final:
            set_beads(None)
            final_rib.hide_render = False
            set_sticks(b_atoms_flow, 1.0)
        else:
            final_rib.hide_render = True
            set_sticks(None, 0.0)
            set_beads(xt_frames[fidx], 1.0)
        render_if_needed(scene, f"{out_dir}/{fn}")

# ==============================================================================
# MODE 3: DUAL FLOW MATCHING CINEMA (Live Xt vs Clean X1hat, 32 frames @ 656x574, 20 SPP)
# ==============================================================================
elif mode == "dual_flow":
    import shutil
    out_l = f"{FRAME_DIR}/dual_xt"
    out_r = f"{FRAME_DIR}/dual_x1hat"
    os.makedirs(out_l, exist_ok=True)
    os.makedirs(out_r, exist_ok=True)
    scene = setup_scene(656, 574, samples=20, ao_samples=6, max_bounces=3, trans_bounces=5)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=6)
    mat_rib = make_nc_ribbon_material()
    mat_obj = make_obj_color_material()
    final_rib, rv = import_ribbon(f"{MESH_DIR}/flow_final_ribbon.obj", "Flow_Final_Ribbon", mat_rib, ca_ref=b_ca_flow)
    center_adj, cam_dist = compute_framing(v_coords, rv, CAM_BASE_DIR, 656, 574, fill=0.78)
    setup_camera_and_lights(scene, center_adj, CAM_BASE_DIR, v_up, cam_dist)
    set_sticks = build_sticks_helper(scene, mat_obj, n_res=len(b_ca_flow))
    set_beads = build_beads_helper(scene, mat_obj, n_res=len(b_ca_flow))
    xt_frames = parse_traj_backbone_frames(XT_PDB)
    x1_frames = parse_traj_backbone_frames(X1_PDB)

    # 26 evenly spaced trajectory frames spanning the full ODE (0..49)
    traj_idxs = [int(round(i * 49 / 25.0)) for i in range(26)]
    for k, fidx in enumerate(traj_idxs):
        sf = 0.0 if fidx <= 5 else 0.88 * smoothstep((fidx - 5.0) / 44.0)
        val_solid.outputs[0].default_value = sf
        final_rib.hide_render = True
        set_sticks(None, 0.0)
        set_beads(xt_frames[fidx], 1.0)
        render_if_needed(scene, f"{out_l}/f_{k:03d}.png")
        set_beads(x1_frames[fidx], 1.0)
        render_if_needed(scene, f"{out_r}/f_{k:03d}.png")

    # Frames 26..31: smooth bead+trace dissolve -> sculpted alpha+beta ribbon + sidechain bloom
    for m_idx in range(6):
        k = 26 + m_idx
        u = m_idx / 5.0
        val_solid.outputs[0].default_value = 0.88 + 0.12 * smoothstep(u)
        bead_sc = max(0.0, 1.0 - m_idx / 3.0)
        set_beads(xt_frames[49] if bead_sc > 0.01 else None, bead_sc)
        final_rib.hide_render = False
        st_sc = smoothstep((m_idx - 2.0) / 3.0) if m_idx >= 2 else 0.0
        set_sticks(b_atoms_flow if st_sc > 0.01 else None, st_sc)
        lp = f"{out_l}/f_{k:03d}.png"
        rp = f"{out_r}/f_{k:03d}.png"
        render_if_needed(scene, lp)
        shutil.copyfile(lp, rp)

# ==============================================================================
# MODE 4: FLOW MATCHING 360° ORTHOGONAL AUDIT (30 frames x 2 @ 500x450, 14 SPP)
#         Left:  #8 fm_self_bb07 (AF3 Emerald vs Boltz-2 Gold, 1.11 A Consensus / 1.23 A #1 MD)
#         Right: fm_self_bb40    (AF3 Emerald vs Boltz-2 Gold, 21.09 A Boltz-2 Optimism Trap!)
# ==============================================================================
elif mode == "orthogonal_360":
    out_l = f"{FRAME_DIR}/orth_fm_left"
    out_r = f"{FRAME_DIR}/orth_fm_right"
    os.makedirs(out_l, exist_ok=True)
    os.makedirs(out_r, exist_ok=True)
    scene = setup_scene(500, 450, samples=14, ao_samples=4, max_bounces=3, trans_bounces=2)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=4)
    val_solid.outputs[0].default_value = 1.0

    # AF3 = Rich Emerald Jade (#059669), Boltz-2 = Burnished Champagne Gold (#D97706)
    mat_af3 = make_solid_lacquer_material("AF3_Emerald", "#059669", roughness=0.19, coat=0.74)
    mat_b2 = make_solid_lacquer_material("Boltz2_Gold", "#D97706", roughness=0.22, coat=0.70, metallic=0.18)

    c_af3, rv1 = import_ribbon(f"{MESH_DIR}/fm07_af3.obj", "FM07_AF3", mat_af3)
    c_b2, rv2 = import_ribbon(f"{MESH_DIR}/fm07_b2.obj", "FM07_B2", mat_b2)
    f_af3, rv3 = import_ribbon(f"{MESH_DIR}/fm40_af3.obj", "FM40_AF3", mat_af3)
    f_b2, rv4 = import_ribbon(f"{MESH_DIR}/fm40_b2.obj", "FM40_B2", mat_b2)

    all_pts = np.vstack([v_coords[::6], rv1[::6], rv2[::6], rv3[::6], rv4[::6]])
    pivot = pdl1_com.copy()
    max_r = float(np.max(np.linalg.norm(all_pts - pivot, axis=1)))
    lens_mm = 85.0
    sensor_w = 36.0
    sensor_h = sensor_w * (450.0 / 500.0)
    cam_dist = (2.0 * max_r / 0.84) * (lens_mm / min(sensor_w, sensor_h)) + max_r * 0.45
    print(f"[FM-ORTH-360] max_r={max_r:.1f} A | exact 360-safe cam_dist={cam_dist:.1f} A")

    turntable = bpy.data.objects.new("TurntablePivot", None)
    scene.collection.objects.link(turntable)
    turntable.location = Vector(pivot)
    for o in (pdl1_obj, c_af3, c_b2, f_af3, f_b2):
        o.parent = turntable
        o.matrix_parent_inverse = turntable.matrix_world.inverted()

    cam_dir = 0.90 * v_front + 0.34 * v_right + 0.27 * v_up
    cam_dir /= np.linalg.norm(cam_dir)
    setup_camera_and_lights(scene, pivot, cam_dir, v_up, cam_dist, lens_mm=lens_mm)

    axis_vec = Vector(v_up).normalized()
    n_rot = 30
    for idx in range(n_rot):
        ang = 2.0 * math.pi * (idx / float(n_rot))
        turntable.rotation_mode = "AXIS_ANGLE"
        turntable.rotation_axis_angle = (ang, axis_vec.x, axis_vec.y, axis_vec.z)
        bpy.context.view_layer.update()

        c_af3.hide_render = False
        c_b2.hide_render = False
        f_af3.hide_render = True
        f_b2.hide_render = True
        render_if_needed(scene, f"{out_l}/f_{idx:03d}.png")

        c_af3.hide_render = True
        c_b2.hide_render = True
        f_af3.hide_render = False
        f_b2.hide_render = False
        render_if_needed(scene, f"{out_r}/f_{idx:03d}.png")

print(f"=== FINISHED MODE: {mode} ===")
