import os, sys, math, time
import numpy as np
import bpy
from mathutils import Vector, Matrix

MESH_DIR = "/home/antigravity/binder_audit_analysis/blender_studio/meshes"
BASE_OUT = "/home/antigravity/binder_audit_analysis/blender_studio/frames"
XT1_PDB  = "/home/antigravity/binder_audit_analysis/local_render_kit/trajectories/rfd_bb49_Xt1_chimerax.pdb"
PX0_PDB  = "/home/antigravity/binder_audit_analysis/local_render_kit/trajectories/rfd_bb49_pX0_chimerax.pdb"
AF3_PDB  = f"{MESH_DIR}/final_af3_aligned.pdb"

# Parse CLI mode: blender -b -P render_cycles_suite.py -- <mode>
argv = sys.argv
mode = argv[argv.index("--") + 1] if "--" in argv and len(argv) > argv.index("--") + 1 else "storyboard"
print(f"=== BLENDER 4.0 CYCLES STUDIO SUITE | MODE = {mode} ===")

def srgb_to_lin(c):
    return ((c + 0.055) / 1.055) ** 2.4 if c > 0.04045 else c / 12.92

def hex_to_lin(h):
    h = h.lstrip("#")
    r, g, b = int(h[0:2], 16)/255.0, int(h[2:4], 16)/255.0, int(h[4:6], 16)/255.0
    return (srgb_to_lin(r), srgb_to_lin(g), srgb_to_lin(b), 1.0)

PALETTE_SRGB = [
    (0.115, 0.340, 0.900),  # deep sapphire
    (0.320, 0.305, 0.895),  # royal indigo
    (0.555, 0.175, 0.885),  # amethyst
    (0.840, 0.220, 0.515),  # rose coral
]
def ramp_color(u):
    u = max(0.0, min(1.0, u))
    pos = u * (len(PALETTE_SRGB) - 1)
    i0 = int(math.floor(pos))
    i1 = min(len(PALETTE_SRGB) - 1, i0 + 1)
    t = pos - i0
    rgb = [PALETTE_SRGB[i0][k]*(1-t) + PALETTE_SRGB[i1][k]*t for k in range(3)]
    return (srgb_to_lin(rgb[0]), srgb_to_lin(rgb[1]), srgb_to_lin(rgb[2]), 1.0)

def parse_pdb_chain(path, chain=None):
    atoms = []
    ca = {}
    hs = []
    with open(path) as f:
        for ln in f:
            if not ln.startswith("ATOM"): continue
            aname = ln[12:16].strip()
            if aname.startswith("H"): continue
            ch = ln[21]
            if chain is not None and ch != chain: continue
            resnum = int(ln[22:26])
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            atoms.append((ch, resnum, aname, xyz))
            if aname == "CA":
                ca[(ch, resnum)] = xyz
            if ch == "A" and resnum in (54, 56, 115):
                hs.append(xyz)
    return atoms, ca, np.array(hs) if hs else np.zeros((0, 3))

def parse_traj_all_frames(path):
    frames = []
    cur = []
    with open(path) as f:
        for ln in f:
            if ln.startswith("ENDMDL"):
                if cur:
                    frames.append(cur)
                cur = []
            elif ln.startswith("ATOM") and ln[21] == "B":
                resnum = int(ln[22:26])
                aname = ln[12:16].strip()
                xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                cur.append((resnum, aname, xyz))
    if cur:
        frames.append(cur)
    return frames

def smoothstep(x):
    x = max(0.0, min(1.0, x))
    return x * x * (3.0 - 2.0 * x)

# Reference coordinates (shared across all modes!)
ref_atoms, ref_ca, hs_coords = parse_pdb_chain(AF3_PDB)
a_coords = np.array([xyz for ch, r, an, xyz in ref_atoms if ch == "A"])
b_atoms_af3 = [(r, an, xyz) for ch, r, an, xyz in ref_atoms if ch == "B"]
b_ca_sorted = np.array([ref_ca[("B", r)] for r in sorted(r for ch, r in ref_ca if ch == "B")])
pdl1_com = a_coords.mean(0)
binder_com = b_ca_sorted.mean(0)

# Orthonormal gallery axes
v_front = binder_com - pdl1_com; v_front /= np.linalg.norm(v_front)
v_helix = ref_ca[("B", 25)] - ref_ca[("B", 2)]; v_helix /= np.linalg.norm(v_helix)
v_right = np.cross(v_helix, v_front); v_right /= np.linalg.norm(v_right)
v_up = np.cross(v_front, v_right); v_up /= np.linalg.norm(v_up)

def setup_scene(res_x, res_y, samples, ao_samples, max_bounces=3, trans_bounces=5):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = samples
    scene.cycles.use_adaptive_sampling = True
    scene.cycles.adaptive_threshold = 0.022 if samples <= 28 else 0.014
    scene.cycles.use_denoising = False
    scene.cycles.sample_clamp_direct = 8.0
    scene.cycles.sample_clamp_indirect = 4.0
    scene.cycles.caustics_reflective = False
    scene.cycles.caustics_refractive = False
    scene.cycles.seed = 0               # 100% deterministic — ZERO frame-to-frame flicker!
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
    scene.view_settings.exposure = 0.15

    world = bpy.data.worlds.new("StudioWorld")
    scene.world = world
    world.use_nodes = True
    wn = world.node_tree.nodes
    wn["Background"].inputs[0].default_value = (0.93, 0.95, 0.99, 1.0)
    wn["Background"].inputs[1].default_value = 0.58
    return scene

def build_pdl1(ao_samples=8):
    bpy.ops.wm.obj_import(filepath=f"{MESH_DIR}/pdl1_watertight.obj", forward_axis="Y", up_axis="Z")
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
    nt = mat.node_tree; nt.nodes.clear()
    out_n = nt.nodes.new("ShaderNodeOutputMaterial")
    mix_sh = nt.nodes.new("ShaderNodeMixShader")
    trans_bsdf = nt.nodes.new("ShaderNodeBsdfTransparent")
    trans_bsdf.inputs["Color"].default_value = (1.0, 1.0, 1.0, 1.0)

    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    attr_n = nt.nodes.new("ShaderNodeAttribute"); attr_n.attribute_name = "HS_Mask"
    sep_c = nt.nodes.new("ShaderNodeSeparateColor")

    ao_node = nt.nodes.new("ShaderNodeAmbientOcclusion")
    ao_node.samples = ao_samples
    ao_node.inputs["Distance"].default_value = 8.5

    mix_col = nt.nodes.new("ShaderNodeMix"); mix_col.data_type = "RGBA"
    mix_col.inputs[6].default_value = (srgb_to_lin(0.84), srgb_to_lin(0.845), srgb_to_lin(0.87), 1.0)
    mix_col.inputs[7].default_value = (srgb_to_lin(0.075), srgb_to_lin(0.55), srgb_to_lin(0.475), 1.0)
    nt.links.new(attr_n.outputs["Color"], sep_c.inputs["Color"])
    nt.links.new(sep_c.outputs["Red"], mix_col.inputs["Factor"])

    ao_ramp = nt.nodes.new("ShaderNodeMapRange")
    ao_ramp.inputs["From Min"].default_value = 0.0
    ao_ramp.inputs["From Max"].default_value = 1.0
    ao_ramp.inputs["To Min"].default_value = 0.56
    ao_ramp.inputs["To Max"].default_value = 1.0

    mix_ao = nt.nodes.new("ShaderNodeMix"); mix_ao.data_type = "RGBA"; mix_ao.blend_type = "MULTIPLY"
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
    lw = nt.nodes.new("ShaderNodeLayerWeight"); lw.inputs["Blend"].default_value = 0.36
    val_solid = nt.nodes.new("ShaderNodeValue"); val_solid.name = "SolidFactor"; val_solid.outputs[0].default_value = 1.0

    math_pow = nt.nodes.new("ShaderNodeMath"); math_pow.operation = "POWER"; math_pow.inputs[1].default_value = 1.45
    math_mul = nt.nodes.new("ShaderNodeMath"); math_mul.operation = "MULTIPLY"; math_mul.inputs[1].default_value = 0.50
    math_add = nt.nodes.new("ShaderNodeMath"); math_add.operation = "ADD"; math_add.inputs[1].default_value = 0.06
    nt.links.new(lw.outputs["Facing"], math_pow.inputs[0])
    nt.links.new(math_pow.outputs[0], math_mul.inputs[0])
    nt.links.new(math_mul.outputs[0], math_add.inputs[0])

    bf_scale = nt.nodes.new("ShaderNodeMix"); bf_scale.data_type = "FLOAT"
    bf_scale.inputs[2].default_value = 1.0
    bf_scale.inputs[3].default_value = 0.22
    nt.links.new(geom_n.outputs["Backfacing"], bf_scale.inputs["Factor"])

    frosted_clean = nt.nodes.new("ShaderNodeMath"); frosted_clean.operation = "MULTIPLY"
    nt.links.new(math_add.outputs[0], frosted_clean.inputs[0])
    nt.links.new(bf_scale.outputs[0], frosted_clean.inputs[1])

    mix_alpha = nt.nodes.new("ShaderNodeMix"); mix_alpha.data_type = "FLOAT"
    mix_alpha.inputs[3].default_value = 1.0
    nt.links.new(val_solid.outputs[0], mix_alpha.inputs["Factor"])
    nt.links.new(frosted_clean.outputs[0], mix_alpha.inputs[2])

    hs_front = nt.nodes.new("ShaderNodeMath"); hs_front.operation = "MULTIPLY"
    nt.links.new(sep_c.outputs["Red"], hs_front.inputs[0])
    nt.links.new(bf_scale.outputs[0], hs_front.inputs[1])
    math_hs_boost = nt.nodes.new("ShaderNodeMath"); math_hs_boost.operation = "MULTIPLY"; math_hs_boost.inputs[1].default_value = 0.48
    nt.links.new(hs_front.outputs[0], math_hs_boost.inputs[0])

    math_max = nt.nodes.new("ShaderNodeMath"); math_max.operation = "MAXIMUM"
    nt.links.new(mix_alpha.outputs[0], math_max.inputs[0])
    nt.links.new(math_hs_boost.outputs[0], math_max.inputs[1])

    nt.links.new(math_max.outputs[0], mix_sh.inputs["Fac"])
    nt.links.new(trans_bsdf.outputs[0], mix_sh.inputs[1])
    nt.links.new(princ.outputs[0], mix_sh.inputs[2])
    nt.links.new(mix_sh.outputs[0], out_n.inputs["Surface"])
    pdl1_obj.data.materials.append(mat)
    return pdl1_obj, v_coords, val_solid

def make_nc_ribbon_material():
    mat = bpy.data.materials.new("Binder_Lacquered_Ceramic")
    mat.use_nodes = True
    nt = mat.node_tree; nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    attr = nt.nodes.new("ShaderNodeAttribute"); attr.attribute_name = "NC_Grad"
    nt.links.new(attr.outputs["Color"], princ.inputs["Base Color"])
    princ.inputs["Roughness"].default_value = 0.20
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = 0.72
        princ.inputs["Coat Roughness"].default_value = 0.08
    nt.links.new(princ.outputs[0], out.inputs["Surface"])
    return mat

def make_solid_lacquer_material(name, hex_color, roughness=0.22, coat=0.68, metallic=0.0):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    nt = mat.node_tree; nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    princ.inputs["Base Color"].default_value = hex_to_lin(hex_color)
    princ.inputs["Roughness"].default_value = roughness
    princ.inputs["Metallic"].default_value = metallic
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = coat
        princ.inputs["Coat Roughness"].default_value = 0.10
    nt.links.new(princ.outputs[0], out.inputs["Surface"])
    return mat

def make_obj_color_material():
    mat = bpy.data.materials.new("ObjColor_Lacquered_Ceramic")
    mat.use_nodes = True
    nt = mat.node_tree; nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    princ = nt.nodes.new("ShaderNodeBsdfPrincipled")
    info = nt.nodes.new("ShaderNodeObjectInfo")
    nt.links.new(info.outputs["Color"], princ.inputs["Base Color"])
    princ.inputs["Roughness"].default_value = 0.22
    if "Coat Weight" in princ.inputs:
        princ.inputs["Coat Weight"].default_value = 0.58
        princ.inputs["Coat Roughness"].default_value = 0.11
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
    cam_z = Vector(cam_dir).normalized()
    cam_x = Vector(v_up_axis).cross(cam_z).normalized()
    cam_y = cam_z.cross(cam_x).normalized()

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
        ld.shape = "DISK"; ld.size = size; ld.energy = energy; ld.color = color
        lo = bpy.data.objects.new(name, ld)
        scene.collection.objects.link(lo)
        d = np.array(rel_dir); d /= np.linalg.norm(d)
        loc = Vector(center_adj + d * dist)
        lo.location = loc
        lo.rotation_euler = (Vector(center_adj) - loc).to_track_quat("-Z", "Y").to_euler()
        return lo

    add_softbox("KeySoftbox",  0.55*v_front - 0.62*v_right + 0.65*v_up, 85.0, 42.0, 68000.0, (1.0, 0.985, 0.955))
    add_softbox("FillSoftbox", 0.30*v_front + 0.90*v_right - 0.22*v_up, 90.0, 72.0, 16000.0, (0.89, 0.945, 1.0))
    add_softbox("RimLight",   -0.82*v_front + 0.12*v_right + 0.55*v_up, 80.0, 36.0, 48000.0, (0.98, 0.99, 1.0))
    return cam_obj, aim_camera

def compute_framing(v_coords, rv, cam_dir, res_x, res_y, fill=0.80, lens_mm=85.0):
    all_pts = np.vstack([v_coords[::5], rv[::5]])
    c0 = 0.5 * (all_pts.min(axis=0) + all_pts.max(axis=0))
    cz = Vector(cam_dir).normalized()
    cx = Vector(v_up).cross(cz).normalized()
    cy = cz.cross(cx).normalized()
    rel = all_pts - c0
    px = rel @ np.array(cx); py = rel @ np.array(cy); pz = rel @ np.array(cz)
    center_adj = c0 + 0.5*(px.min()+px.max())*np.array(cx) + 0.5*(py.min()+py.max())*np.array(cy)
    span_x = float(px.max() - px.min()); span_y = float(py.max() - py.min()); front_z = float(pz.max())
    sensor_w = 36.0; sensor_h = sensor_w * (res_y / res_x)
    cam_dist = max((span_x / fill) * (lens_mm / sensor_w) + front_z,
                   (span_y / fill) * (lens_mm / sensor_h) + front_z)
    return center_adj, cam_dist

def build_sticks_helper(scene, mat_obj_grad):
    sticks_col = bpy.data.collections.new("InterfaceSticks")
    scene.collection.children.link(sticks_col)
    bpy.ops.mesh.primitive_uv_sphere_add(segments=12, ring_count=8, radius=0.22)
    ps = bpy.context.active_object; bpy.ops.object.shade_smooth()
    sph_mesh = ps.data; sph_mesh.materials.append(mat_obj_grad); bpy.data.objects.remove(ps)

    bpy.ops.mesh.primitive_cylinder_add(vertices=10, radius=0.19, depth=1.0)
    pc = bpy.context.active_object; bpy.ops.object.shade_smooth()
    cyl_mesh = pc.data; cyl_mesh.materials.append(mat_obj_grad); bpy.data.objects.remove(pc)

    def set_sticks_from_atoms(b_atoms, scale=1.0):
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
            col_rgba = ramp_color((rnum - 1) / 59.0)
            for aname, xyz in alist:
                o = bpy.data.objects.new(f"st_s_{rnum}_{aname}", sph_mesh)
                o.location = Vector(xyz); o.scale = (scale, scale, scale); o.color = col_rgba
                sticks_col.objects.link(o)
            for i in range(len(alist)):
                for j in range(i + 1, len(alist)):
                    p1, p2 = alist[i][1], alist[j][1]
                    v = p2 - p1; d = float(np.linalg.norm(v))
                    if 0.8 < d < 1.85:
                        o = bpy.data.objects.new(f"st_c_{rnum}_{i}_{j}", cyl_mesh)
                        o.location = Vector(0.5 * (p1 + p2))
                        o.scale = (scale, scale, d * scale)
                        o.rotation_mode = "QUATERNION"
                        o.rotation_quaternion = Vector((0, 0, 1)).rotation_difference(Vector(v / d))
                        o.color = col_rgba
                        sticks_col.objects.link(o)
    return set_sticks_from_atoms

def build_beads_helper(scene, mat_obj_grad):
    beads_col = bpy.data.collections.new("DiffusionBeads")
    scene.collection.children.link(beads_col)
    bpy.ops.mesh.primitive_uv_sphere_add(segments=14, ring_count=10, radius=0.56)
    bp = bpy.context.active_object; bpy.ops.object.shade_smooth()
    bead_mesh = bp.data; bead_mesh.materials.append(mat_obj_grad); bpy.data.objects.remove(bp)

    def set_beads(atoms, scale=1.0):
        for o in list(beads_col.objects):
            bpy.data.objects.remove(o)
        if atoms is None or scale <= 0.01:
            return
        for idx_a, (rnum, aname, xyz) in enumerate(atoms):
            o = bpy.data.objects.new(f"bd_{idx_a}", bead_mesh)
            o.location = Vector(xyz)
            o.scale = (scale, scale, scale)
            o.color = ramp_color((rnum - 1) / 59.0)
            beads_col.objects.link(o)
    return set_beads

# Standard 36-frame diffusion index schedule across models 0..49 (t=50 -> t=0)
DIFF_36_IDXS = [int(round(i * 49 / 35.0)) for i in range(36)]
def solid_factor_for_step(step_0_to_49):
    # Blown glass (0.00) from t=50..36 (idx 0..14), then smoothstep ceramic solidification 0.00 -> 0.88 from t=36..0 (idx 14..49)
    if step_0_to_49 <= 12:
        return 0.0
    u = (step_0_to_49 - 12.0) / (49.0 - 12.0)
    return 0.88 * smoothstep(u)

CAM_BASE_DIR = 0.78 * v_front + 0.56 * v_right + 0.24 * v_up
CAM_BASE_DIR /= np.linalg.norm(CAM_BASE_DIR)

def render_if_needed(scene, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 5000:
        print(f"[SKIP] {os.path.basename(out_path)} exists")
        return
    t0 = time.time()
    scene.render.filepath = out_path
    bpy.ops.render.render(write_still=True)
    print(f"[DONE] {os.path.basename(out_path)} in {time.time()-t0:.1f}s")

# ==============================================================================
# MODE 1: HIGH-RES 6-FRAME STORYBOARD (960 x 840, 48 SPP)
# ==============================================================================
if mode == "storyboard":
    out_dir = f"{BASE_OUT}/storyboard"
    os.makedirs(out_dir, exist_ok=True)
    scene = setup_scene(960, 840, samples=48, ao_samples=10, max_bounces=4, trans_bounces=6)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=10)
    mat_rib = make_nc_ribbon_material()
    mat_obj = make_obj_color_material()
    af3_rib, rv = import_ribbon(f"{MESH_DIR}/af3_ribbon_sculpted.obj", "AF3_Ribbon", mat_rib, ca_ref=b_ca_sorted)
    center_adj, cam_dist = compute_framing(v_coords, rv, CAM_BASE_DIR, 960, 840, fill=0.80)
    setup_camera_and_lights(scene, center_adj, CAM_BASE_DIR, v_up, cam_dist)
    set_sticks = build_sticks_helper(scene, mat_obj)
    set_beads = build_beads_helper(scene, mat_obj)
    xt1_frames = parse_traj_all_frames(XT1_PDB)

    # 6 iconic panels: t=50, 38, 25, 12, 04, 00 (AF3 final)
    specs = [
        ("sb_0_t50.png", 0,  0.00, False),
        ("sb_1_t38.png", 12, 0.08, False),
        ("sb_2_t25.png", 25, 0.25, False),
        ("sb_3_t12.png", 38, 0.52, False),
        ("sb_4_t04.png", 46, 0.80, False),
        ("sb_5_t00.png", 49, 1.00, True),
    ]
    for fn, fidx, sf, is_final in specs:
        val_solid.outputs[0].default_value = sf
        if is_final:
            set_beads(None)
            af3_rib.hide_render = False
            set_sticks(b_atoms_af3, 1.0)
        else:
            af3_rib.hide_render = True
            set_sticks(None, 0.0)
            set_beads(xt1_frames[fidx], 1.0)
        render_if_needed(scene, f"{out_dir}/{fn}")

# ==============================================================================
# MODE 2: HERO GENESIS -> 3D AF3 MORPH -> 10 NS MD -> 3D SWAY (96 frames @ 800x700, 24 SPP)
# ==============================================================================
elif mode == "hero_md":
    out_dir = f"{BASE_OUT}/hero_md"
    os.makedirs(out_dir, exist_ok=True)
    scene = setup_scene(800, 700, samples=24, ao_samples=6, max_bounces=3, trans_bounces=5)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=6)
    mat_rib = make_nc_ribbon_material()
    mat_obj = make_obj_color_material()
    af3_rib, rv = import_ribbon(f"{MESH_DIR}/af3_ribbon_sculpted.obj", "AF3_Ribbon", mat_rib, ca_ref=b_ca_sorted)
    center_adj, cam_dist = compute_framing(v_coords, rv, CAM_BASE_DIR, 800, 700, fill=0.78)
    cam_obj, aim_camera = setup_camera_and_lights(scene, center_adj, CAM_BASE_DIR, v_up, cam_dist)
    set_sticks = build_sticks_helper(scene, mat_obj)
    set_beads = build_beads_helper(scene, mat_obj)
    xt1_frames = parse_traj_all_frames(XT1_PDB)

    # Act I: 36 frames of Xt-1 diffusion (000..035)
    af3_rib.hide_render = True
    set_sticks(None, 0.0)
    for k, fidx in enumerate(DIFF_36_IDXS):
        val_solid.outputs[0].default_value = solid_factor_for_step(fidx)
        set_beads(xt1_frames[fidx], 1.0)
        render_if_needed(scene, f"{out_dir}/f_{k:03d}.png")

    # Act II: 12 frames of smooth 3D Morph Xt1_f50 -> AF3 (036..047)
    for m_idx in range(12):
        k = 36 + m_idx
        u = m_idx / 11.0
        val_solid.outputs[0].default_value = 0.88 + 0.12 * smoothstep(u)
        # Beads dissolve cleanly over first 3 morph frames while sculpted morph_00..02 ribbon emerges!
        bead_sc = max(0.0, 1.0 - m_idx / 3.0)
        set_beads(xt1_frames[49] if bead_sc > 0.01 else None, bead_sc)
        # Import current morph ribbon (colored via current morph CA approximation -> b_ca_sorted works cleanly since fold RMSD 0.82 A, or use morph vertex projection!)
        m_obj, _ = import_ribbon(f"{MESH_DIR}/morph/morph_{m_idx:02d}.obj", f"Morph_{m_idx}", mat_rib, ca_ref=b_ca_sorted)
        # Sidechains bloom smoothly on frames 8..11
        st_sc = smoothstep((m_idx - 7.0) / 4.0) if m_idx >= 8 else 0.0
        set_sticks(b_atoms_af3 if st_sc > 0.01 else None, st_sc)
        render_if_needed(scene, f"{out_dir}/f_{k:03d}.png")
        bpy.data.objects.remove(m_obj, do_unlink=True)

    # Act III: 24 frames of 10 ns OpenMM MD (048..071)
    set_beads(None)
    val_solid.outputs[0].default_value = 1.0
    for md_idx in range(24):
        k = 48 + md_idx
        md_atoms, md_ca_dict, _ = parse_pdb_chain(f"{MESH_DIR}/md/md_{md_idx:02d}.pdb", chain="B")
        md_b_atoms = [(r, an, xyz) for ch, r, an, xyz in md_atoms]
        md_ca_arr = np.array([md_ca_dict[("B", r)] for r in sorted(r for ch, r in md_ca_dict)])
        md_obj, _ = import_ribbon(f"{MESH_DIR}/md/md_{md_idx:02d}.obj", f"MD_{md_idx}", mat_rib, ca_ref=md_ca_arr)
        set_sticks(md_b_atoms, 1.0)
        render_if_needed(scene, f"{out_dir}/f_{k:03d}.png")
        bpy.data.objects.remove(md_obj, do_unlink=True)

    # Act IV: 24 frames of true 1:1 3D sculptural orbital sway around final AF3 complex (072..095)
    af3_rib.hide_render = False
    set_sticks(b_atoms_af3, 1.0)
    # Build orthonormal horizontal rotation basis around v_up starting at CAM_BASE_DIR
    d_horiz = CAM_BASE_DIR - np.dot(CAM_BASE_DIR, v_up) * v_up
    d_vert  = np.dot(CAM_BASE_DIR, v_up) * v_up
    d_h_len = np.linalg.norm(d_horiz)
    e1 = d_horiz / d_h_len
    e2 = np.cross(v_up, e1)
    for r_idx in range(24):
        k = 72 + r_idx
        # Smooth sinusoidal +-38 deg sculptural gallery sway (true 3D camera orbit, max ~4 deg/frame, zero 2D blend!)
        phase = 2.0 * math.pi * (r_idx / 24.0)
        az = math.radians(38.0) * math.sin(phase)
        el_boost = 0.08 * math.sin(2.0 * phase)
        c_dir = d_h_len * (math.cos(az) * e1 + math.sin(az) * e2) + d_vert + el_boost * v_up
        c_dir /= np.linalg.norm(c_dir)
        aim_camera(c_dir, cam_dist)
        render_if_needed(scene, f"{out_dir}/f_{k:03d}.png")

# ==============================================================================
# MODE 3: DUAL COMPARISON RIGHT PANEL (pX0, 36 frames @ 800x700, 24 SPP)
#         Reuses hero_md/f_000..035 for Left (Xt-1) and hero_md/f_036..047 for convergence!
# ==============================================================================
elif mode == "dual_px0":
    out_dir = f"{BASE_OUT}/dual_px0"
    os.makedirs(out_dir, exist_ok=True)
    scene = setup_scene(800, 700, samples=24, ao_samples=6, max_bounces=3, trans_bounces=5)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=6)
    mat_rib = make_nc_ribbon_material()
    mat_obj = make_obj_color_material()
    af3_rib, rv = import_ribbon(f"{MESH_DIR}/af3_ribbon_sculpted.obj", "AF3_Ribbon", mat_rib, ca_ref=b_ca_sorted)
    af3_rib.hide_render = True
    center_adj, cam_dist = compute_framing(v_coords, rv, CAM_BASE_DIR, 800, 700, fill=0.78)
    setup_camera_and_lights(scene, center_adj, CAM_BASE_DIR, v_up, cam_dist)
    set_beads = build_beads_helper(scene, mat_obj)
    px0_frames = parse_traj_all_frames(PX0_PDB)

    for k, fidx in enumerate(DIFF_36_IDXS):
        val_solid.outputs[0].default_value = solid_factor_for_step(fidx)
        set_beads(px0_frames[fidx], 1.0)
        render_if_needed(scene, f"{out_dir}/f_{k:03d}.png")

# ==============================================================================
# MODE 4: ORTHOGONAL AUDIT 360° TURNTABLE (60 frames x 2 panels = 120 opaque frames @ 680x620, 20 SPP)
# ==============================================================================
elif mode == "orthogonal_360":
    out_l = f"{BASE_OUT}/orth_left"
    out_r = f"{BASE_OUT}/orth_right"
    os.makedirs(out_l, exist_ok=True)
    os.makedirs(out_r, exist_ok=True)
    # 100% opaque ceramic turntable -> super fast (~8-10s/frame)!
    scene = setup_scene(680, 620, samples=20, ao_samples=6, max_bounces=3, trans_bounces=2)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=6)
    val_solid.outputs[0].default_value = 1.0

    # Distinctive luxury ceramic lacquer colors for AF3 vs Boltz-2 comparison:
    # AF3 = Deep Cobalt Sapphire (#2563EB), Boltz-2 = Burnished Champagne Gold (#D97706)
    mat_af3 = make_solid_lacquer_material("AF3_Sapphire", "#2563EB", roughness=0.20, coat=0.72)
    mat_b2  = make_solid_lacquer_material("Boltz2_Gold",  "#D97706", roughness=0.22, coat=0.70, metallic=0.18)

    r1_af3, rv1 = import_ribbon(f"{MESH_DIR}/orth/rank1_af3.obj", "R1_AF3", mat_af3)
    r1_b2,  rv2 = import_ribbon(f"{MESH_DIR}/orth/rank1_b2.obj",  "R1_B2",  mat_b2)
    fl_af3, rv3 = import_ribbon(f"{MESH_DIR}/orth/flip_af3.obj",  "FL_AF3", mat_af3)
    fl_b2,  rv4 = import_ribbon(f"{MESH_DIR}/orth/flip_b2.obj",   "FL_B2",  mat_b2)

    # Compute 360-degree safe bounding radius covering ALL objects in BOTH panels so neither panel clips at any angle!
    all_pts = np.vstack([v_coords[::6], rv1[::6], rv2[::6], rv3[::6], rv4[::6]])
    pivot = pdl1_com.copy()
    max_r = float(np.max(np.linalg.norm(all_pts - pivot, axis=1)))
    lens_mm = 85.0
    sensor_w = 36.0; sensor_h = sensor_w * (620.0 / 680.0)
    # Fit sphere of diameter 2*max_r into 82% of shorter dimension
    cam_dist = (2.0 * max_r / 0.82) * (lens_mm / min(sensor_w, sensor_h)) + max_r * 0.45
    print(f"[ORTH-360] max_r={max_r:.1f} A | exact 360-safe cam_dist={cam_dist:.1f} A")

    # Parent all molecular meshes to an empty turntable pivot so rotating pivot smoothly orbits molecule under studio softboxes!
    turntable = bpy.data.objects.new("TurntablePivot", None)
    scene.collection.objects.link(turntable)
    turntable.location = Vector(pivot)
    for o in (pdl1_obj, r1_af3, r1_b2, fl_af3, fl_b2):
        o.parent = turntable
        o.matrix_parent_inverse = Matrix.Translation(-Vector(pivot))

    setup_camera_and_lights(scene, pivot, CAM_BASE_DIR, v_up, cam_dist, lens_mm=lens_mm)
    rot_axis = Vector(v_up).normalized()

    N_ROT = 60  # 6 deg/frame -> 15 fps = crisp 4.0s infinite 360° seamless turntable!
    # Render Left Panel (Rank #1 Consensus 0.70 A)
    fl_af3.hide_render = True; fl_b2.hide_render = True
    r1_af3.hide_render = False; r1_b2.hide_render = False
    for i in range(N_ROT):
        ang = 2.0 * math.pi * (i / float(N_ROT))
        turntable.rotation_mode = "AXIS_ANGLE"
        turntable.rotation_axis_angle = (ang, rot_axis.x, rot_axis.y, rot_axis.z)
        render_if_needed(scene, f"{out_l}/f_{i:03d}.png")

    # Render Right Panel (Pose-Flip Anti-Example 26.92 A)
    r1_af3.hide_render = True; r1_b2.hide_render = True
    fl_af3.hide_render = False; fl_b2.hide_render = False
    for i in range(N_ROT):
        ang = 2.0 * math.pi * (i / float(N_ROT))
        turntable.rotation_mode = "AXIS_ANGLE"
        turntable.rotation_axis_angle = (ang, rot_axis.x, rot_axis.y, rot_axis.z)
        render_if_needed(scene, f"{out_r}/f_{i:03d}.png")

# ==============================================================================
# MODE 5: SURGICAL FULL-WIDTH RIBBON RIGID-GLIDE FIX FOR MORPH FRAMES f_036..f_047
# ==============================================================================
elif mode == "hero_morph_fix":
    out_dir = f"{BASE_OUT}/hero_md"
    scene = setup_scene(800, 700, samples=24, ao_samples=6, max_bounces=3, trans_bounces=5)
    pdl1_obj, v_coords, val_solid = build_pdl1(ao_samples=6)
    mat_rib = make_nc_ribbon_material()
    mat_obj = make_obj_color_material()
    af3_rib, rv = import_ribbon(f"{MESH_DIR}/af3_ribbon_sculpted.obj", "AF3_Ribbon", mat_rib, ca_ref=b_ca_sorted)
    center_adj, cam_dist = compute_framing(v_coords, rv, CAM_BASE_DIR, 800, 700, fill=0.78)
    setup_camera_and_lights(scene, center_adj, CAM_BASE_DIR, v_up, cam_dist)
    set_sticks = build_sticks_helper(scene, mat_obj)
    set_beads = build_beads_helper(scene, mat_obj)
    xt1_frames = parse_traj_all_frames(XT1_PDB)

    # Compute exact Kabsch rigid-body (R0, c_xt1) mapping AF3 CA -> Xt1_f50 CA (0.82 A fold RMSD!)
    xt1_ca_map = {r: xyz for r, an, xyz in xt1_frames[49] if an == "CA"}
    xt1_ca = np.array([xt1_ca_map[r] for r in sorted(xt1_ca_map.keys())])
    c_af3 = b_ca_sorted.mean(0)
    c_xt1 = xt1_ca.mean(0)
    P = b_ca_sorted - c_af3
    Q = xt1_ca - c_xt1
    U, S, Vt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R0 = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    rm_init = Matrix((
        (R0[0,0], R0[0,1], R0[0,2]),
        (R0[1,0], R0[1,1], R0[1,2]),
        (R0[2,0], R0[2,1], R0[2,2]),
    ))
    q_start = rm_init.to_quaternion()
    q_end   = Matrix.Identity(3).to_quaternion()

    af3_rib.hide_render = False
    for m_idx in range(12):
        k = 36 + m_idx
        u = smoothstep(m_idx / 11.0)
        val_solid.outputs[0].default_value = 0.88 + 0.12 * u
        # Beads smoothly dissolve over frames 0..3 as full sculpted ribbon materializes in exact Xt1_f50 pose!
        bead_sc = max(0.0, 1.0 - m_idx / 3.0)
        set_beads(xt1_frames[49] if bead_sc > 0.01 else None, bead_sc)
        # Smooth slerp + lerp rigid-body glide of full sculpted wide AF3 ribbon from Xt1_f50 -> AF3!
        q_cur = q_start.slerp(q_end, u)
        c_cur = Vector((1.0 - u) * c_xt1 + u * c_af3)
        af3_rib.matrix_world = Matrix.Translation(c_cur) @ q_cur.to_matrix().to_4x4() @ Matrix.Translation(-Vector(c_af3))
        # Interface sidechain sticks bloom smoothly on frames 8..11
        st_sc = smoothstep((m_idx - 7.0) / 4.0) if m_idx >= 8 else 0.0
        set_sticks(b_atoms_af3 if st_sc > 0.01 else None, st_sc)
        out_p = f"{out_dir}/f_{k:03d}.png"
        t0 = time.time()
        scene.render.filepath = out_p
        bpy.ops.render.render(write_still=True)
        print(f"[MORPH-FIX] f_{k:03d}.png in {time.time()-t0:.1f}s")

print(f"=== MODE {mode} COMPLETE! ===")
