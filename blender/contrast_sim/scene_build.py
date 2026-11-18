"""
scene_build.py  ―  シーン一式の構築（血管・臓器プロキシ・カテーテル・ライト・Cアームカメラ）
"""
import json
import math
import os

import numpy as np

import bmesh
import bpy
from mathutils import Euler, Vector

from . import vessel_data as vd
from . import shading, gn_vessel, sim, catheter


def ensure_collection(name, parent):
    col = bpy.data.collections.get(name)
    if col is None:
        col = bpy.data.collections.new(name)
    if col.name not in parent.children:
        parent.children.link(col)
    return col


def ensure_empty(name, col, display="PLAIN_AXES", size=0.05):
    o = bpy.data.objects.get(name)
    if o is None:
        o = bpy.data.objects.new(name, None)
        o.empty_display_type = display
        o.empty_display_size = size
        col.objects.link(o)
    return o


def build_scene(context):
    scene = context.scene
    s = scene.contrast_sim
    net = sim.get_network(fresh=True)
    top = ensure_collection("CS_ContrastSim", scene.collection)
    col_v = ensure_collection("CS_Vessels", top)
    col_t = ensure_collection("CS_Organs", top)
    col_c = ensure_collection("CS_Catheter", top)
    ensure_collection("CS_Bones", top)

    lut = shading.ensure_lut()
    shading.build_params_group(scene)
    mats = shading.build_materials(lut)
    gn_vessel.build(mats["vessel"], mats["particle"], lut)

    root = ensure_empty("CS_VesselRoot", col_v, "ARROWS", 0.1)

    # ---- 血管（Curves + GN） ----
    obj = bpy.data.objects.get(sim.VESSEL_OBJ)
    if obj is None:
        cv = bpy.data.hair_curves.new(sim.VESSEL_OBJ)
        obj = bpy.data.objects.new(sim.VESSEL_OBJ, cv)
        col_v.objects.link(obj)
    obj.parent = root
    pt = sim.patient_from(s)
    net.compute_flows(pt.cardiac_output())
    sim.write_curves(obj.data, net)
    obj["cs_seg_names"] = json.dumps(list(net.segs.keys()))
    mod = obj.modifiers.get("CS_Vessel") or obj.modifiers.new("CS_Vessel", "NODES")
    mod.node_group = bpy.data.node_groups[gn_vessel.TREE]
    if not obj.data.materials:
        obj.data.materials.append(mats["vessel"])

    # ---- 臓器（精密版は BodyParts3D の実メッシュ、簡易版は楕円体）と心腔 ----
    n_seg = len(net.segs)
    npz = np.load(vd.MESHES_NPZ) if os.path.exists(vd.MESHES_NPZ) else None
    for i, (key, tp) in enumerate(vd.TISSUE_PROXIES.items()):
        o = _organ_object(f"CS_Organ_{key}", key, tp, npz, col_t, mats["tissue"])
        o.parent = root
        o.color = (*tp["color"], 1.0)
        o["cs_row"] = shading.row_v(n_seg + i)
        o["cs_organ"] = key
    chamber_col = {"heart_ra": (0.40, 0.80, 1.00), "heart_rv": (0.40, 0.80, 1.00),
                   "heart_la": (0.86, 0.10, 0.10), "heart_lv": (0.86, 0.10, 0.10)}
    for key, segname in vd.CHAMBERS.items():
        if npz is None or f"{key}_V" not in npz or segname not in net.segs:
            continue
        tp = dict(jp=net.segs[segname].jp, mesh=key)
        o = _organ_object(f"CS_Heart_{key}", key, tp, npz, col_t, mats["tissue"])
        o.parent = root
        o.color = (*chamber_col.get(key, (0.8, 0.2, 0.2)), 1.0)
        o["cs_row"] = shading.row_v(net.segs[segname].row)
        o["cs_thick"] = 0.02

    # ---- 骨（精密版はユーザーの骨透かしアプリと同じ skeleton.glb を同梱） ----
    col_b = bpy.data.collections.get("CS_Bones")
    if os.path.exists(vd.SKELETON_GLB) and len(col_b.all_objects) == 0:
        import_bones(context, vd.SKELETON_GLB, 1.0)
        for o in list(col_b.all_objects):
            if o.name.lower().startswith("skin"):
                o.hide_viewport = o.hide_render = True

    # ---- カテーテル ----
    catheter.ensure_objects(col_c, mats["catheter"])

    # ---- ライト・Cアーム ----
    light = bpy.data.objects.get("CS_Light")
    if light is None:
        ld = bpy.data.lights.new("CS_Light", "SUN")
        ld.energy = 3.0
        light = bpy.data.objects.new("CS_Light", ld)
        top.objects.link(light)
        light.rotation_euler = Euler((math.radians(50), math.radians(10), math.radians(-30)))
        light["cs_role"] = "light"
    iso = ensure_empty("CS_CArm", top, "SPHERE", 0.03)
    iso.parent = root
    iso.location = vd.ISO_CENTER
    cam = bpy.data.objects.get("CS_Camera")
    if cam is None:
        cd = bpy.data.cameras.new("CS_Camera")
        cd.lens = 50
        cd.clip_start = 0.01
        cam = bpy.data.objects.new("CS_Camera", cd)
        top.objects.link(cam)
    scene.camera = cam
    apply_carm(scene)

    # ---- レンダー・ビューポート ----
    scene.render.engine = "BLENDER_EEVEE"
    for area in (context.screen.areas if context.screen else []):
        if area.type == "VIEW_3D":
            sp = area.spaces.active
            sp.shading.type = "MATERIAL"
            sp.shading.use_scene_world = True
            sp.shading.use_scene_lights = True
            sp.clip_start = 0.002
    set_frame_range(scene)
    sim.recompute(scene)
    return obj


def _organ_object(name, key, tp, npz, col, mat):
    """臓器オブジェクト（既存なら再利用）。メッシュが無い簡易版は楕円体"""
    o = bpy.data.objects.get(name)
    if o is not None:
        return o
    me = bpy.data.meshes.new(name)
    if npz is not None and tp.get("mesh") and f"{tp['mesh']}_V" in npz:
        V = npz[f"{tp['mesh']}_V"].astype(np.float64)
        F = npz[f"{tp['mesh']}_F"]
        me.from_pydata(V.tolist(), [], F.tolist())
        thick = float(np.min(np.ptp(V, axis=0))) / 2
    else:
        bm = bmesh.new()
        bmesh.ops.create_uvsphere(bm, u_segments=32, v_segments=16, radius=1.0)
        bm.to_mesh(me)
        bm.free()
        thick = min(tp["radii"])
    for p in me.polygons:
        p.use_smooth = True
    me.materials.append(mat)
    o = bpy.data.objects.new(name, me)
    col.objects.link(o)
    if "center" in tp:
        o.location = tp["center"]
        o.scale = tp["radii"]
    o["cs_thick"] = thick
    return o


def set_frame_range(scene):
    s = scene.contrast_sim
    t_max, _dt = sim.sim_window(s)
    fps = scene.render.fps / scene.render.fps_base
    scene.frame_start = 0
    scene.frame_end = int(math.ceil(t_max / max(s.time_scale, 1e-3) * fps))


def apply_carm(scene):
    """LAO(+)/RAO(−), CRA(+)/CAU(−) → カメラ位置。患者は z 上向き・前面 −Y（立位の解剖学的正位）"""
    s = scene.contrast_sim
    iso = bpy.data.objects.get("CS_CArm")
    cam = bpy.data.objects.get("CS_Camera")
    if not iso or not cam:
        return
    th, ph = math.radians(s.carm_lao), math.radians(s.carm_cra)
    d = s.carm_distance
    # matrix_world は depsgraph 更新まで古いので、親の行列 × location で求める
    target = (iso.parent.matrix_world @ iso.location) if iso.parent else iso.location.copy()
    off = Vector((d * math.cos(ph) * math.sin(th), -d * math.cos(ph) * math.cos(th), d * math.sin(ph)))
    cam.location = target + off
    cam.rotation_euler = (-off).to_track_quat("-Z", "Y").to_euler()
    cam.data.type = "PERSP"
    cam.data.sensor_width = 36
    cam.data.lens = 36 * d / max(s.carm_fov, 1e-3)    # 視野 FOV[m] を検出器サイズとして表示


def import_bones(context, filepath, scale=1.0):
    """既存の骨モデルを読み込み CS_Bones に入れ、骨用マテリアルを割り当てる"""
    import os
    ext = os.path.splitext(filepath)[1].lower()
    before = set(bpy.data.objects)
    if ext == ".blend":
        with bpy.data.libraries.load(filepath, link=False) as (src, dst):
            dst.objects = [n for n in src.objects]
        for o in dst.objects:
            if o is not None:
                context.scene.collection.objects.link(o)
    elif ext == ".obj":
        bpy.ops.wm.obj_import(filepath=filepath)
    elif ext == ".stl":
        bpy.ops.wm.stl_import(filepath=filepath)
    elif ext == ".ply":
        bpy.ops.wm.ply_import(filepath=filepath)
    elif ext == ".fbx":
        bpy.ops.import_scene.fbx(filepath=filepath)
    elif ext in (".glb", ".gltf"):
        bpy.ops.import_scene.gltf(filepath=filepath)
    else:
        raise ValueError(f"未対応の形式: {ext}")
    new = [o for o in bpy.data.objects if o not in before]
    col = bpy.data.collections.get("CS_Bones")
    mat = bpy.data.materials.get("CS_Bone")
    for o in new:
        for c in list(o.users_collection):
            c.objects.unlink(o)
        col.objects.link(o)
        if o.parent is None and scale != 1.0:
            o.scale = tuple(v * scale for v in o.scale)
            o.location = tuple(v * scale for v in o.location)
        if o.type == "MESH" and mat:
            o.data.materials.clear()
            o.data.materials.append(mat)
            o.display_type = "TEXTURED"
    return new


def add_landmarks(context):
    col = bpy.data.collections.get("CS_ContrastSim") or context.scene.collection
    root = bpy.data.objects.get("CS_VesselRoot")
    for key, (jp, p) in vd.LANDMARKS.items():
        name = f"LM_{key}"
        o = bpy.data.objects.get(name)
        if o is None:
            o = bpy.data.objects.new(name, None)
            o.empty_display_type = "SINGLE_ARROW"
            o.empty_display_size = 0.03
            o.show_name = True
            col.objects.link(o)
            o.location = (root.matrix_world @ Vector(p)) if root else Vector(p)


def align_to_landmarks():
    """LM_* の位置（骨モデル上に置いたもの）に血管モデルを相似変換で合わせる（Umeyama 法）"""
    import numpy as np
    from mathutils import Matrix
    src, dst = [], []
    for key, (jp, p) in vd.LANDMARKS.items():
        o = bpy.data.objects.get(f"LM_{key}")
        if o is not None:
            src.append(p)
            dst.append(tuple(o.matrix_world.translation))
    if len(src) < 3:
        raise ValueError("ランドマークが 3 点以上必要です")
    X, Y = np.asarray(src), np.asarray(dst)
    mx, my = X.mean(0), Y.mean(0)
    Xc, Yc = X - mx, Y - my
    U, D, Vt = np.linalg.svd(Yc.T @ Xc / len(X))
    S = np.eye(3)
    if np.linalg.det(U) * np.linalg.det(Vt) < 0:
        S[2, 2] = -1
    R = U @ S @ Vt
    c = np.trace(np.diag(D) @ S) / (Xc ** 2).sum(1).mean()
    t = my - c * R @ mx
    M = np.eye(4)
    M[:3, :3] = c * R
    M[:3, 3] = t
    root = bpy.data.objects.get("CS_VesselRoot")
    root.matrix_world = Matrix(M.tolist())
    rms = float(np.sqrt(((c * (R @ X.T).T + t - Y) ** 2).sum(1).mean()))
    return c, rms
