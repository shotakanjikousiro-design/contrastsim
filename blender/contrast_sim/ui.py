"""ui.py  ―  3D ビューのサイドバー（N パネル）「造影Sim」タブ"""
import bpy

from . import sim

CAT = "造影Sim"


class _Base:
    bl_space_type = "VIEW_3D"
    bl_region_type = "UI"
    bl_category = CAT


class CS_PT_main(_Base, bpy.types.Panel):
    bl_label = "造影シミュレーション"

    def draw(self, context):
        s = context.scene.contrast_sim
        L = self.layout
        L.operator("contrast_sim.build_scene", icon="OUTLINER_OB_CURVES")
        if bpy.data.objects.get(sim.VESSEL_OBJ) is None:
            L.label(text="まず「シーンを構築」を押してください", icon="INFO")
            return
        L.row().prop(s, "modality", expand=True)
        L.row().prop(s, "display", expand=True)
        box = L.box()
        row = box.row(align=True)
        row.prop(s, "sim_time")
        row.operator("screen.animation_play", text="", icon="PLAY")
        box.prop(s, "time_scale")
        L.label(text=f"再計算 {sim.STATE['ms']:.0f} ms", icon="TIME")


class CS_PT_patient(_Base, bpy.types.Panel):
    bl_label = "患者"
    bl_parent_id = "CS_PT_main"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        s = context.scene.contrast_sim
        c = self.layout.column(align=True)
        for p in ("weight", "height", "sex", "cardiac_index", "egfr", "hematocrit"):
            c.prop(s, p)
        info = sim.STATE.get("summary", {}).get("_patient")
        if info:
            self.layout.label(text=f"CO {info['co']:.1f} L/min / 血液量 {info['bv']:.1f} L / BSA {info['bsa']:.2f}")


class CS_PT_injection(_Base, bpy.types.Panel):
    bl_label = "造影剤・注入"
    bl_parent_id = "CS_PT_main"

    @classmethod
    def poll(cls, context):
        return context.scene.contrast_sim.modality in ("CT", "MRI")

    def draw(self, context):
        s = context.scene.contrast_sim
        L = self.layout
        if s.modality == "CT":
            L.prop(s, "concentration")
            L.prop(s, "kvp")
        else:
            L.prop(s, "mri_agent")
            row = L.row(align=True)
            row.prop(s, "mri_field", expand=True)
            row = L.row(align=True)
            row.prop(s, "mri_tr")
            row.prop(s, "mri_flip")
        c = L.column(align=True)
        c.prop(s, "rate")
        c.prop(s, "volume")
        c.prop(s, "duration")
        L.row().prop(s, "inj_lock", expand=True)
        L.operator("contrast_sim.dose_by_weight", icon="MODIFIER")
        row = L.row(align=True)
        row.prop(s, "use_flush")
        row.prop(s, "flush_volume", text="")
        L.prop(s, "inj_side", expand=True)
        inj = sim.STATE.get("summary", {}).get("_inj")
        if inj and s.modality == "CT":
            L.label(text=f"総ヨード {inj['iodine_g']:.1f} g / {inj['mgi_kg']:.0f} mgI/kg")
            L.label(text=f"IDR {inj['idr']:.2f} gI/s / 注入時間 {inj['dur']:.1f} s")
        elif inj:
            L.label(text=f"Gd {inj['mmol']:.2f} mmol / {inj['mmol_kg']:.3f} mmol/kg")


class CS_PT_catheter(_Base, bpy.types.Panel):
    bl_label = "カテーテル（選択的造影）"
    bl_parent_id = "CS_PT_main"

    @classmethod
    def poll(cls, context):
        return context.scene.contrast_sim.modality == "ANGIO"

    def draw(self, context):
        s = context.scene.contrast_sim
        L = self.layout
        L.label(text="3D ビューで CS_CatheterTip を G で動かすと自動スナップ", icon="EMPTY_SINGLE_ARROW")
        L.prop(s, "cath_target")
        L.prop(s, "cath_pos", slider=True)
        row = L.row(align=True)
        row.prop(s, "access", text="")
        row.prop(s, "cath_fr")
        c = L.column(align=True)
        c.prop(s, "angio_conc")
        c.prop(s, "angio_rate")
        c.prop(s, "angio_volume")
        c.prop(s, "angio_tmax")
        L.operator("contrast_sim.angio_preset", icon="PRESET")
        info = sim.STATE.get("info", {})
        if info:
            L.label(text=f"先端の血流 {info.get('q_tip', 0):.1f} mL/s / 注入 {s.angio_rate:.1f} mL/s")
            if info.get("reflux"):
                L.label(text="注入速度が血流を上回り逆流しています", icon="ERROR")


class CS_PT_display(_Base, bpy.types.Panel):
    bl_label = "表示"
    bl_parent_id = "CS_PT_main"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        s = context.scene.contrast_sim
        L = self.layout
        if s.display == "MONO":
            row = L.row(align=True)
            if s.modality == "MRI":
                row.prop(s, "mri_level")
                row.prop(s, "mri_width")
            else:
                row.prop(s, "ct_level")
                row.prop(s, "ct_width")
        elif s.display == "XRAY":
            L.prop(s, "dsa_subtract")
            L.prop(s, "xray_invert")
            L.prop(s, "xray_mu")
        else:
            L.prop(s, "contrast_color")
            L.prop(s, "wall_opacity", slider=True)
            L.prop(s, "pulm_by_vessel_type")
        L.separator()
        row = L.row(align=True)
        row.prop(s, "show_bones", toggle=True)
        row.prop(s, "show_organs", toggle=True)
        L.prop(s, "bone_opacity", slider=True)
        L.prop(s, "show_particles")
        if s.show_particles:
            L.prop(s, "particle_size")
        L.prop(s, "laminar")
        L.prop(s, "mottle", slider=True)


class CS_PT_carm(_Base, bpy.types.Panel):
    bl_label = "Cアーム / 視点"
    bl_parent_id = "CS_PT_main"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        s = context.scene.contrast_sim
        L = self.layout
        c = L.column(align=True)
        c.prop(s, "carm_lao")
        c.prop(s, "carm_cra")
        c.prop(s, "carm_distance")
        c.prop(s, "carm_fov")
        grid = L.grid_flow(columns=3, align=True)
        for label, lao, cra in (("AP", 0, 0), ("LAO30", 30, 0), ("RAO30", -30, 0), ("LAO45 CRA20", 45, 20),
                                ("RAO30 CAU20", -30, -20), ("LAT", 90, 0)):
            op = grid.operator("contrast_sim.carm_preset", text=label)
            op.lao, op.cra = lao, cra
        row = L.row(align=True)
        row.operator("contrast_sim.iso_to_tip", icon="PIVOT_CURSOR")
        row.operator("contrast_sim.view_carm", icon="CAMERA_DATA")


class CS_PT_model(_Base, bpy.types.Panel):
    bl_label = "モデル（骨・血管の編集）"
    bl_parent_id = "CS_PT_main"
    bl_options = {"DEFAULT_CLOSED"}

    def draw(self, context):
        from . import vessel_data as vd
        L = self.layout
        if vd.MODEL == "PRECISE":
            L.label(text="精密版: Z-Anatomy 血管 + BodyParts3D 骨・臓器", icon="CHECKMARK")
        L.operator("contrast_sim.import_bones", text="別の骨モデルを読み込む", icon="IMPORT")
        if vd.LANDMARKS:
            row = L.row(align=True)
            row.operator("contrast_sim.add_landmarks", icon="EMPTY_ARROWS")
            row.operator("contrast_sim.align_landmarks", icon="SNAP_ON")
        L.operator("contrast_sim.sync_edits", icon="FILE_REFRESH")


class CS_PT_measure(_Base, bpy.types.Panel):
    bl_label = "計測（ピーク値・現在値）"
    bl_parent_id = "CS_PT_main"

    def draw(self, context):
        s = context.scene.contrast_sim
        L = self.layout
        summ = sim.STATE.get("summary", {})
        unit = {"CT": "HU", "MRI": "×", "ANGIO": "mg/mL"}[s.modality]
        t = sim.current_time(context.scene)
        col = L.column(align=True)
        for label, v in summ.items():
            if label.startswith("_"):
                continue
            peak, tp, key = v
            now = sim.value_at(key, t)
            col.label(text=f"{label}: 現在 {now:.0f} / ピーク {peak:.0f} {unit} @ {tp:.1f}s"
                      if s.modality != "MRI" else
                      f"{label}: 現在 {now:.2f} / ピーク {peak:.2f} @ {tp:.0f}s")
        L.operator("contrast_sim.export_tdc", icon="EXPORT")
        L.label(text="※教育・可視化用の近似モデルです", icon="ERROR")


CLASSES = (CS_PT_main, CS_PT_patient, CS_PT_injection, CS_PT_catheter, CS_PT_display, CS_PT_carm,
           CS_PT_model, CS_PT_measure)
