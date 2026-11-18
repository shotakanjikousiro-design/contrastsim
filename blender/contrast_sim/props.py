"""props.py  ―  シーンに持たせる設定（UI スライダー）と、変更時の連動処理"""
import bpy
from bpy.props import (BoolProperty, EnumProperty, FloatProperty, FloatVectorProperty, IntProperty,
                       StringProperty, PointerProperty)

from . import sim, shading, gn_vessel
from . import pk_model as pk
from . import vessel_data as vd

_LOCK = {"busy": False}
_TARGET_ITEMS = []


def _recompute(self, context):
    if not _LOCK["busy"]:
        sim.recompute(context.scene)


def _display(self, context):
    shading.apply_display(context.scene, self)
    gn_vessel.set_values(particles=self.show_particles, Laminar=1.0 if self.laminar else 0.0,
                         PSize=self.particle_size * 1e-3)


def _modality(self, context):
    """検査を切り替えたら典型的な既定値に寄せる"""
    _LOCK["busy"] = True
    try:
        if self.modality == "CT":
            self.time_scale, self.rate, self.volume = 4.0, 3.5, 100.0
        elif self.modality == "MRI":
            ag = pk.MRI_AGENTS[self.mri_agent]
            self.time_scale = 20.0 if ag[4] else 4.0
            self.rate = 1.0 if ag[4] else 1.5
            self.volume = round(ag[3] * self.weight / ag[2], 1)
            if self.display == "XRAY":
                self.display = "MONO"
        else:
            self.time_scale = 0.5
        self.duration = self.volume / max(self.rate, 1e-6)
    finally:
        _LOCK["busy"] = False
    from . import scene_build
    scene_build.set_frame_range(context.scene)
    sim.recompute(context.scene)


def _inj_link(which):
    """注入速度 R・注入量 V・注入時間 T を V = R × T で連動。lock した量は保持する"""
    def upd(self, context):
        if _LOCK["busy"]:
            return
        _LOCK["busy"] = True
        try:
            if which == "rate":
                if self.inj_lock == "DURATION":
                    self.volume = self.rate * self.duration
                else:
                    self.duration = self.volume / max(self.rate, 1e-6)
            elif which == "volume":
                if self.inj_lock == "RATE" or self.inj_lock == "VOLUME":
                    self.duration = self.volume / max(self.rate, 1e-6)
                else:
                    self.rate = self.volume / max(self.duration, 1e-6)
            elif which == "duration":
                if self.inj_lock == "RATE":
                    self.volume = self.rate * self.duration
                else:
                    self.rate = self.volume / max(self.duration, 1e-6)
        finally:
            _LOCK["busy"] = False
        sim.recompute(context.scene)
    return upd


def _time_scale(self, context):
    from . import scene_build
    scene_build.set_frame_range(context.scene)
    gn_vessel.set_values(TimeScale=self.time_scale)


def _get_time(self):
    return sim.current_time(self.id_data)


def _set_time(self, value):
    scene = self.id_data
    fps = scene.render.fps / scene.render.fps_base
    scene.frame_current = int(round(value / max(self.time_scale, 1e-6) * fps))


def _targets(self, context):
    """カテーテル先端の選択肢（太さ 1.1 mm 以上の動脈。細い枝は 3D ビューで先端を動かして選ぶ）"""
    if not _TARGET_ITEMS:
        net = sim.get_network()
        for n in net.catheter_menu():
            sg = net.segs[n]
            k = n.rsplit("#", 1)[1] if "#" in n else ""
            label = sg.jp + (f" #{k}" if k and "#" not in sg.jp else "")
            _TARGET_ITEMS.append((n, label, n))
    return _TARGET_ITEMS


def _cath(self, context):
    if _LOCK["busy"]:
        return
    sim.recompute(context.scene)


def _visibility(context):
    s = context.scene.contrast_sim
    for cname, flag in (("CS_Bones", s.show_bones), ("CS_Organs", s.show_organs)):
        col = bpy.data.collections.get(cname)
        if col:
            col.hide_viewport = not flag
            col.hide_render = not flag


def _carm(self, context):
    from . import scene_build
    scene_build.apply_carm(context.scene)


class ContrastSimSettings(bpy.types.PropertyGroup):
    modality: EnumProperty(name="検査", items=[("CT", "造影CT", "ヨード造影剤の静注"),
                                               ("MRI", "造影MRI", "Gd 造影剤の静注"),
                                               ("ANGIO", "血管造影", "カテーテルからの選択的動注")],
                           default="CT", update=_modality)
    display: EnumProperty(name="表示", items=[("COLOR", "カラー", "動脈=赤 / 静脈=水色"),
                                              ("MONO", "白黒(CT/MRI)", "WW/WL による濃淡（VR 風）"),
                                              ("XRAY", "白黒(X線/DSA)", "投影像。造影剤が黒く写る")],
                          default="COLOR", update=_display)
    # 患者
    weight: FloatProperty(name="体重 kg", default=65.0, min=20, max=200, update=_recompute)
    height: FloatProperty(name="身長 cm", default=165.0, min=100, max=220, update=_recompute)
    sex: EnumProperty(name="性別", items=[("M", "男性", ""), ("F", "女性", "")], update=_recompute)
    cardiac_index: FloatProperty(name="心係数 L/min/m²", default=3.0, min=0.8, max=6.0, update=_recompute,
                                 description="心拍出量 = 心係数 × 体表面積。造影タイミングに最も効く因子")
    egfr: FloatProperty(name="eGFR", default=90.0, min=5, max=150, update=_recompute)
    hematocrit: FloatProperty(name="Hct", default=0.42, min=0.2, max=0.6, update=_recompute)
    # 静注（CT/MRI）
    concentration: FloatProperty(name="ヨード濃度 mgI/mL", default=350.0, min=140, max=400, update=_recompute)
    rate: FloatProperty(name="注入速度 mL/s", default=3.5, min=0.1, max=10.0, precision=2, update=_inj_link("rate"))
    volume: FloatProperty(name="注入量 mL", default=100.0, min=1.0, max=200.0, update=_inj_link("volume"))
    duration: FloatProperty(name="注入時間 s", default=100.0 / 3.5, min=0.5, max=120.0, update=_inj_link("duration"))
    inj_lock: EnumProperty(name="固定", items=[("VOLUME", "注入量", "速度を変えると時間が変わる"),
                                               ("RATE", "注入速度", "注入量を変えると時間が変わる"),
                                               ("DURATION", "注入時間", "速度を変えると量が変わる（注入時間固定法）")],
                           default="VOLUME")
    use_flush: BoolProperty(name="生食後押し", default=True, update=_recompute)
    flush_volume: FloatProperty(name="後押し量 mL", default=30.0, min=0, max=100, update=_recompute)
    inj_side: EnumProperty(name="穿刺側", items=[("R", "右肘", ""), ("L", "左肘", "")], update=_recompute)
    kvp: EnumProperty(name="管電圧", items=[("80", "80 kV", ""), ("100", "100 kV", ""), ("120", "120 kV", ""),
                                            ("140", "140 kV", "")], default="120", update=_recompute)
    # MRI
    mri_agent: EnumProperty(name="造影剤", items=[("gadobutrol", "ガドブトロール 1.0 M", ""),
                                                  ("gadoterate", "ガドテル酸 0.5 M", ""),
                                                  ("gadoxetate", "ガドキセト酸(EOB) 0.25 M", "肝細胞相あり")],
                            update=_modality)
    mri_field: EnumProperty(name="磁場", items=[("1.5", "1.5 T", ""), ("3.0", "3.0 T", "")], update=_recompute)
    mri_tr: FloatProperty(name="TR ms", default=4.0, min=2, max=20, update=_recompute)
    mri_flip: FloatProperty(name="FA °", default=15.0, min=2, max=60, update=_recompute)
    # アンギオ
    cath_target: EnumProperty(name="先端の血管", items=_targets, update=_cath)
    cath_pos: FloatProperty(name="血管内の位置", default=0.3, min=0.0, max=1.0, update=_cath)
    access: EnumProperty(name="穿刺部位", items=[("FEMORAL_R", "右大腿", ""), ("FEMORAL_L", "左大腿", ""),
                                                ("RADIAL_R", "右橈骨", ""), ("RADIAL_L", "左橈骨", "")],
                         update=_cath)
    cath_fr: IntProperty(name="カテーテル径 Fr", default=4, min=3, max=8, update=_cath)
    angio_conc: FloatProperty(name="ヨード濃度 mgI/mL", default=300.0, min=100, max=370, update=_recompute)
    angio_rate: FloatProperty(name="注入速度 mL/s", default=5.0, min=0.5, max=30.0, update=_recompute)
    angio_volume: FloatProperty(name="注入量 mL", default=10.0, min=1.0, max=60.0, update=_recompute)
    angio_tmax: FloatProperty(name="撮影時間 s", default=20.0, min=5.0, max=60.0, update=_modality)
    # 時間
    sim_time: FloatProperty(name="時刻 s", get=_get_time, set=_set_time, min=0.0, max=3000.0)
    time_scale: FloatProperty(name="再生倍率", default=4.0, min=0.05, max=100.0, update=_time_scale,
                              description="実時間 1 秒あたりのシミュレーション秒数")
    # 表示
    ct_level: FloatProperty(name="WL", default=150.0, update=_display)
    ct_width: FloatProperty(name="WW", default=600.0, min=1.0, update=_display)
    mri_level: FloatProperty(name="WL", default=5.0, update=_display)
    mri_width: FloatProperty(name="WW", default=10.0, min=0.01, update=_display)
    xray_invert: BoolProperty(name="白黒反転", default=False, update=_display)
    dsa_subtract: BoolProperty(name="DSA（骨をサブトラクション）", default=True, update=_display)
    xray_mu: FloatProperty(name="ヨード質量減弱係数 cm²/g", default=15.0, min=1, max=40, update=_display,
                           description="実効エネルギー ~45 keV 相当")
    contrast_color: FloatVectorProperty(name="造影剤の色", subtype="COLOR", size=3, min=0, max=1,
                                        default=(1.0, 0.85, 0.25), update=_display)
    wall_opacity: FloatProperty(name="血管壁の不透明度", default=0.55, min=0.0, max=1.0, update=_display)
    pulm_by_vessel_type: BoolProperty(name="肺動脈=赤・肺静脈=水色（種類どおり）", default=False, update=_display,
                                      description="OFF: 酸素化で色分け（肺動脈=水色, 肺静脈=赤）")
    laminar: BoolProperty(name="層流プロファイル", default=True, update=_display)
    mottle: FloatProperty(name="前縁の乱れ", default=0.6, min=0.0, max=1.5, update=_display)
    show_particles: BoolProperty(name="流れの粒子", default=True, update=_display)
    particle_size: FloatProperty(name="粒子サイズ mm", default=1.1, min=0.2, max=5.0, update=_display)
    # Cアーム
    carm_lao: FloatProperty(name="LAO(+)/RAO(−) °", default=0.0, min=-120, max=120, update=_carm)
    carm_cra: FloatProperty(name="CRA(+)/CAU(−) °", default=0.0, min=-60, max=60, update=_carm)
    carm_distance: FloatProperty(name="焦点-回転中心 m", default=0.9, min=0.3, max=3.0, update=_carm)
    carm_fov: FloatProperty(name="視野 m", default=0.35, min=0.05, max=1.5, update=_carm)
    bone_opacity: FloatProperty(name="骨の不透明度", default=0.35, min=0.0, max=1.0, update=_display)
    show_bones: BoolProperty(name="骨", default=True, update=lambda s, c: _visibility(c))
    show_organs: BoolProperty(name="臓器", default=True, update=lambda s, c: _visibility(c))
    bone_scale: FloatProperty(name="読み込み倍率", default=0.001, min=1e-5, max=100.0,
                              description="mm 単位のモデルなら 0.001")
    bone_path: StringProperty(name="骨モデル", subtype="FILE_PATH")


def register():
    bpy.utils.register_class(ContrastSimSettings)
    bpy.types.Scene.contrast_sim = PointerProperty(type=ContrastSimSettings)


def unregister():
    del bpy.types.Scene.contrast_sim
    bpy.utils.unregister_class(ContrastSimSettings)
