"""
catheter.py  ―  カテーテル: 先端ハンドル（Empty）→ 最寄り動脈へスナップ → 経路生成
=====================================================================================
・ユーザーは 3D ビューで「CS_CatheterTip」を G キーで自由に動かす
・depsgraph ハンドラが移動を検知 → 最寄りの動脈中心線にスナップ → 穿刺部位から先端までの
  経路（逆行で共通の親血管まで上り、順行で目的血管へ下る）を Blender カーブとして再生成
・同時に cath_target / cath_pos を更新 → 選択的造影の再計算が走る
"""
import bpy
import numpy as np
from mathutils import Vector

from . import vessel_data as vd

CATH_OBJ = "CS_Catheter"
TIP_OBJ = "CS_CatheterTip"
_GUARD = {"from_handler": False, "last": None}


def vessel_root():
    return bpy.data.objects.get("CS_VesselRoot")


def to_local(p_world):
    root = vessel_root()
    return (root.matrix_world.inverted() @ Vector(p_world)) if root else Vector(p_world)


def to_world(p_local):
    root = vessel_root()
    return (root.matrix_world @ Vector(p_local)) if root else Vector(p_local)


def ensure_objects(collection, material):
    cath = bpy.data.objects.get(CATH_OBJ)
    if cath is None:
        cu = bpy.data.curves.new(CATH_OBJ, "CURVE")
        cu.dimensions = "3D"
        cu.bevel_resolution = 3
        cu.use_fill_caps = True
        cath = bpy.data.objects.new(CATH_OBJ, cu)
        collection.objects.link(cath)
        cath.data.materials.append(material)
    tip = bpy.data.objects.get(TIP_OBJ)
    if tip is None:
        tip = bpy.data.objects.new(TIP_OBJ, None)
        tip.empty_display_type = "SPHERE"
        tip.empty_display_size = 0.012
        tip.show_in_front = True
        collection.objects.link(tip)
    root = vessel_root()
    if root:
        cath.parent = root
    return cath, tip


def update_catheter(scene, net):
    s = scene.contrast_sim
    cath = bpy.data.objects.get(CATH_OBJ)
    if cath is None:
        return
    access, frac = vd.ACCESS_SITES[s.access]
    tip_name = s.cath_target if s.cath_target in net.segs else vd.DEFAULT_TARGET
    tip_s = s.cath_pos * net.segs[tip_name].L
    pts = net.catheter_path(access, frac * net.segs[access].L, tip_name, tip_s)
    cu = cath.data
    cu.splines.clear()
    sp = cu.splines.new("POLY")
    sp.points.add(len(pts) - 1)
    co = np.hstack([pts, np.ones((len(pts), 1))]).astype(np.float32)
    sp.points.foreach_set("co", co.ravel())
    cu.bevel_depth = s.cath_fr / 3.0 / 2.0 * 1e-3       # Fr → 直径 mm → 半径 m
    if not _GUARD["from_handler"]:
        tip = bpy.data.objects.get(TIP_OBJ)
        if tip is not None:
            _GUARD["last"] = tuple(to_world(pts[-1]))
            tip.location = _GUARD["last"]
    for o in (cath, bpy.data.objects.get(TIP_OBJ)):
        if o:
            o.hide_viewport = o.hide_render = s.modality != "ANGIO"
            if o is cath:
                o.hide_render = s.modality != "ANGIO"


def on_depsgraph(scene, depsgraph):
    """先端 Empty が動かされたら最寄りの動脈にスナップして再計算"""
    if scene.contrast_sim.modality != "ANGIO":
        return
    tip = bpy.data.objects.get(TIP_OBJ)
    if tip is None:
        return
    loc = tuple(round(v, 5) for v in tip.matrix_world.translation)
    if _GUARD["last"] is not None and np.allclose(loc, _GUARD["last"], atol=1e-5):
        return
    moved = any(u.id.original == tip and u.is_updated_transform for u in depsgraph.updates
                if isinstance(u.id, bpy.types.Object))
    if not moved:
        return
    _GUARD["last"] = loc
    from . import sim
    net = sim.get_network()
    name, s_q, _p = net.snap_to_artery(np.array(to_local(loc)))
    if name is None:
        return
    from . import props
    _GUARD["from_handler"] = True
    props._LOCK["busy"] = True                       # 2 回再計算しないよう一時停止
    try:
        st = scene.contrast_sim
        st.cath_target = name
        st.cath_pos = float(s_q / max(net.segs[name].L, 1e-6))
    finally:
        props._LOCK["busy"] = False
    try:
        sim.recompute(scene)
    finally:
        _GUARD["from_handler"] = False
