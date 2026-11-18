"""ops.py  ―  オペレーター（ボタン）"""
import csv

import bpy
from bpy.props import FloatProperty, StringProperty
from bpy_extras.io_utils import ExportHelper, ImportHelper

from . import scene_build, sim, catheter
from . import pk_model as pk
from . import vessel_data as vd


class CS_OT_build_scene(bpy.types.Operator):
    bl_idname = "contrast_sim.build_scene"
    bl_label = "シーンを構築 / 再構築"
    bl_description = "血管・臓器プロキシ・カテーテル・マテリアル・LUT を生成する"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        scene_build.build_scene(context)
        try:
            context.scene.contrast_sim.cath_target = vd.DEFAULT_TARGET
        except TypeError:
            pass
        self.report({"INFO"}, f"構築完了（再計算 {sim.STATE['ms']:.0f} ms）")
        return {"FINISHED"}


class CS_OT_import_bones(bpy.types.Operator, ImportHelper):
    bl_idname = "contrast_sim.import_bones"
    bl_label = "骨モデルを読み込む"
    bl_options = {"REGISTER", "UNDO"}
    filter_glob: StringProperty(default="*.blend;*.obj;*.stl;*.ply;*.fbx;*.glb;*.gltf", options={"HIDDEN"})
    scale: FloatProperty(name="倍率", default=0.001, description="mm 単位なら 0.001")

    def execute(self, context):
        new = scene_build.import_bones(context, self.filepath, self.scale)
        self.report({"INFO"}, f"{len(new)} オブジェクトを CS_Bones に追加")
        return {"FINISHED"}


class CS_OT_add_landmarks(bpy.types.Operator):
    bl_idname = "contrast_sim.add_landmarks"
    bl_label = "ランドマークを配置"
    bl_description = "LM_* の Empty を標準位置に置く。骨モデル上の対応点へ動かしてから「位置合わせ」"

    def execute(self, context):
        scene_build.add_landmarks(context)
        return {"FINISHED"}


class CS_OT_align(bpy.types.Operator):
    bl_idname = "contrast_sim.align_landmarks"
    bl_label = "ランドマークで位置合わせ"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        try:
            c, rms = scene_build.align_to_landmarks()
        except ValueError as e:
            self.report({"ERROR"}, str(e))
            return {"CANCELLED"}
        self.report({"INFO"}, f"倍率 {c:.3f}, 残差 RMS {rms * 1000:.1f} mm")
        return {"FINISHED"}


class CS_OT_sync_edits(bpy.types.Operator):
    bl_idname = "contrast_sim.sync_edits"
    bl_label = "血管の編集を反映"
    bl_description = "CS_Vessels の制御点・半径を編集した後に押す（遅延時間・分岐位置・カテーテル経路を再計算）"

    def execute(self, context):
        obj = bpy.data.objects.get(sim.VESSEL_OBJ)
        if obj is None:
            return {"CANCELLED"}
        net = sim.get_network()
        if not sim.sync_from_object(net, obj):
            self.report({"ERROR"}, "カーブの本数が変わっています（削除・追加はデータ側で行ってください）")
            return {"CANCELLED"}
        sim.recompute(context.scene)
        return {"FINISHED"}


class CS_OT_angio_preset(bpy.types.Operator):
    bl_idname = "contrast_sim.angio_preset"
    bl_label = "目安の注入条件を適用"
    bl_description = "先端の血管に応じた代表的な注入速度・量（目安。施設プロトコルで要確認）"

    def execute(self, context):
        s = context.scene.contrast_sim
        key = s.cath_target
        b1, b2 = vd.base_name(key)
        hit = next((vd.ANGIO_PRESETS[k] for k in (key, b1, b2) if k in vd.ANGIO_PRESETS), None)
        if hit is None and key.endswith("_L"):      # 簡易版の名前
            hit = vd.ANGIO_PRESETS.get(key[:-2] + "_R")
        rate, vol = hit or (3.0, 8.0)
        s.angio_rate, s.angio_volume = rate, vol
        return {"FINISHED"}


class CS_OT_dose_by_weight(bpy.types.Operator):
    bl_idname = "contrast_sim.dose_by_weight"
    bl_label = "体重から注入量を計算"
    per_kg: FloatProperty(name="mgI/kg（CT）", default=600.0, min=100, max=1000)

    def execute(self, context):
        s = context.scene.contrast_sim
        if s.modality == "MRI":
            ag = pk.MRI_AGENTS[s.mri_agent]
            s.volume = round(ag[3] * s.weight / ag[2], 1)
        else:
            s.volume = round(self.per_kg * s.weight / s.concentration, 0)
        return {"FINISHED"}

    def invoke(self, context, event):
        if context.scene.contrast_sim.modality == "MRI":
            return self.execute(context)
        return context.window_manager.invoke_props_dialog(self)


class CS_OT_carm_preset(bpy.types.Operator):
    bl_idname = "contrast_sim.carm_preset"
    bl_label = "Cアーム角度"
    lao: FloatProperty()
    cra: FloatProperty()

    def execute(self, context):
        s = context.scene.contrast_sim
        s.carm_lao, s.carm_cra = self.lao, self.cra
        return {"FINISHED"}


class CS_OT_iso_to_tip(bpy.types.Operator):
    bl_idname = "contrast_sim.iso_to_tip"
    bl_label = "回転中心をカテーテル先端へ"

    def execute(self, context):
        tip = bpy.data.objects.get(catheter.TIP_OBJ)
        iso = bpy.data.objects.get("CS_CArm")
        if tip and iso:
            iso.matrix_world.translation = tip.matrix_world.translation
            scene_build.apply_carm(context.scene)
        return {"FINISHED"}


class CS_OT_view_carm(bpy.types.Operator):
    bl_idname = "contrast_sim.view_carm"
    bl_label = "Cアーム視点で見る"

    def execute(self, context):
        for area in context.screen.areas:
            if area.type == "VIEW_3D":
                area.spaces.active.region_3d.view_perspective = "CAMERA"
        return {"FINISHED"}


class CS_OT_export_tdc(bpy.types.Operator, ExportHelper):
    bl_idname = "contrast_sim.export_tdc"
    bl_label = "TDC を CSV 出力"
    filename_ext = ".csv"

    def execute(self, context):
        rows = sim.STATE.get("rows")
        if rows is None:
            return {"CANCELLED"}
        with open(self.filepath, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(["t_s"] + rows.names)
            for k, t in enumerate(rows.t):
                w.writerow([f"{t:.3f}"] + [f"{rows.disp[i, k]:.4g}" for i in range(len(rows.names))])
        self.report({"INFO"}, f"{len(rows.names)} 系列を書き出しました")
        return {"FINISHED"}


CLASSES = (CS_OT_build_scene, CS_OT_import_bones, CS_OT_add_landmarks, CS_OT_align, CS_OT_sync_edits,
           CS_OT_angio_preset, CS_OT_dose_by_weight, CS_OT_carm_preset, CS_OT_iso_to_tip, CS_OT_view_carm,
           CS_OT_export_tdc)
