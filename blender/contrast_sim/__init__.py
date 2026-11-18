"""
Contrast & Catheter Simulator（造影・カテーテルシミュレーター）
Blender 5.2 LTS 以降用アドオン（Extension 形式・旧来の Add-on 形式どちらでも導入可）

  pk_model.py   全身の造影剤動態（PBPK コンパートメント）… bpy 非依存
  network.py    血管ネットワーク上の輸送・選択的動注・カテーテル経路 … bpy 非依存
  vessel_data.py 血管データの読み込み（精密版 data/vessels_precise.json を優先、無ければ簡易版）
  data/          精密版の血管・臓器・骨（出典とライセンスは data/LICENSE-ASSETS.md）
  shading.py    LUT 画像とマテリアル（カラー / CT・MRI 白黒 / X線・DSA）
  gn_vessel.py  Geometry Nodes（チューブ化・流れの粒子）
  sim.py        パラメータ → 再計算 → LUT 更新
  catheter.py   先端ハンドルのスナップと経路生成
  scene_build.py, props.py, ops.py, ui.py
"""
bl_info = {
    "name": "Contrast & Catheter Simulator",
    "author": "",
    "version": (0, 2, 0),
    "blender": (5, 2, 0),
    "location": "3D ビュー > サイドバー > 造影Sim",
    "description": "造影CT/MRI の造影剤動態とカテーテル造影の可視化（教育用）",
    "category": "3D View",
}

if "bpy" in locals():
    import importlib
    for _m in ("pk_model", "vessel_data_simple", "vessel_data", "network", "nodes_util", "shading", "gn_vessel", "sim", "catheter",
               "scene_build", "props", "ops", "ui"):
        if _m in locals():
            importlib.reload(locals()[_m])

import bpy
from bpy.app.handlers import persistent

from . import pk_model, vessel_data_simple, vessel_data, network, nodes_util, shading, gn_vessel, sim, catheter, scene_build
from . import props, ops, ui


@persistent
def _on_load(_dummy):
    sim.STATE["net"] = None
    scene = bpy.context.scene
    if scene and bpy.data.objects.get(sim.VESSEL_OBJ):
        sim.recompute(scene)


@persistent
def _on_depsgraph(scene, depsgraph):
    try:
        catheter.on_depsgraph(scene, depsgraph)
    except Exception as e:  # ハンドラ内の例外で UI を止めない
        print("contrast_sim:", e)


def register():
    props.register()
    for c in ops.CLASSES + ui.CLASSES:
        bpy.utils.register_class(c)
    bpy.app.handlers.load_post.append(_on_load)
    bpy.app.handlers.depsgraph_update_post.append(_on_depsgraph)


def unregister():
    for h, f in ((bpy.app.handlers.load_post, _on_load), (bpy.app.handlers.depsgraph_update_post, _on_depsgraph)):
        if f in h:
            h.remove(f)
    for c in reversed(ops.CLASSES + ui.CLASSES):
        bpy.utils.unregister_class(c)
    props.unregister()
