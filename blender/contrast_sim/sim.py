"""
sim.py  ―  パラメータ → シミュレーション → LUT/シェーダー更新 のオーケストレーション
=====================================================================================
UI のプロパティが変わるたびに recompute() が呼ばれる（造影CTで 30〜50 ms 程度）。
フレーム（時刻）の変化では何も再計算しない: シェーダー/GN が LUT を時刻で引くだけ。
"""
import json
import math
import time

import bpy
import numpy as np

from . import pk_model as pk
from . import network as nw
from . import vessel_data as vd
from . import shading
from . import gn_vessel

VESSEL_OBJ = "CS_Vessels"
STATE = {"net": None, "rows": None, "res": None, "info": {}, "busy": False, "ms": 0.0, "summary": {}}


# --------------------------------------------------------------------------------------
# ネットワーク（中心線グラフ）の取得と、Blender 上の編集の反映
# --------------------------------------------------------------------------------------

def get_network(fresh=False):
    if STATE["net"] is None or fresh:
        STATE["net"] = nw.Network()
        shading.set_rows(len(STATE["net"].row_names))
        obj = bpy.data.objects.get(VESSEL_OBJ)
        if obj is not None and not fresh:
            sync_from_object(STATE["net"], obj)
    return STATE["net"]


def read_curves(obj):
    cv = obj.data
    n_pts = len(cv.points)
    pos = np.zeros(n_pts * 3, np.float32)
    cv.position_data.foreach_get("vector", pos)
    pos = pos.reshape(-1, 3).astype(float)
    off = np.zeros(len(cv.curves) + 1, np.int32)
    cv.curve_offset_data.foreach_get("value", off)
    rad = np.zeros(n_pts, np.float32)
    if "radius" in cv.attributes:
        cv.attributes["radius"].data.foreach_get("value", rad)
    return pos, rad.astype(float), off


def sync_from_object(net, obj):
    """CS_Vessels の制御点（ユーザーが編集したもの）をネットワークに反映"""
    names = json.loads(obj.get("cs_seg_names", "[]"))
    if len(names) != len(obj.data.curves):
        return False
    pos, rad, off = read_curves(obj)
    positions = {}
    for i, n in enumerate(names):
        if n in net.segs:
            positions[n] = pos[off[i]:off[i + 1]]
    net.set_positions(positions)
    for i, n in enumerate(names):
        if n in net.segs and off[i + 1] - off[i] == len(net.segs[n].xyz):
            net.segs[n].r = rad[off[i]:off[i + 1]].copy()
    return True


def write_curves(cv, net):
    """ネットワーク → Curves データブロック（POLY カーブ + 属性）"""
    segs = list(net.segs.values())
    if len(cv.curves):
        cv.remove_curves()
    cv.add_curves([len(s.xyz) for s in segs])
    cv.set_types(type="POLY")
    pos = np.vstack([s.xyz for s in segs]).astype(np.float32)
    cv.position_data.foreach_set("vector", pos.ravel())

    def attr(name, dtype, domain, values):
        a = cv.attributes.get(name)
        if a is None:
            a = cv.attributes.new(name, dtype, domain)
        a.data.foreach_set("value", np.asarray(values, np.float32))

    attr("radius", "FLOAT", "POINT", np.concatenate([s.r for s in segs]))
    attr("cs_row", "FLOAT", "CURVE", [shading.row_v(s.row) for s in segs])
    attr("cs_vel", "FLOAT", "CURVE", [s.vel for s in segs])
    attr("cs_kind", "FLOAT", "CURVE", [s.code for s in segs])
    attr("cs_hidden", "FLOAT", "CURVE", [1.0 if s.hidden else 0.0 for s in segs])
    cv.update_tag()


def update_velocities(obj, net):
    cv = obj.data
    names = json.loads(obj.get("cs_seg_names", "[]"))
    a = cv.attributes.get("cs_vel")
    if a is None or len(names) != len(cv.curves):
        return
    a.data.foreach_set("value", np.asarray([net.segs[n].vel for n in names], np.float32))
    cv.update_tag()


# --------------------------------------------------------------------------------------
# UI のプロパティ → モデル入力
# --------------------------------------------------------------------------------------

def patient_from(s):
    return pk.Patient(weight_kg=s.weight, height_cm=s.height, sex=s.sex, cardiac_index=s.cardiac_index,
                      egfr=s.egfr, hematocrit=s.hematocrit)


def injection_from(s):
    if s.modality == "MRI":
        conc = pk.MRI_AGENTS[s.mri_agent][2]
        return pk.Injection(concentration=conc, rate=s.rate, volume=s.volume,
                            flush_volume=s.flush_volume if s.use_flush else 0.0)
    if s.modality == "ANGIO":
        return pk.Injection(concentration=s.angio_conc, rate=s.angio_rate, volume=s.angio_volume,
                            flush_volume=0.0, start=0.5)
    return pk.Injection(concentration=s.concentration, rate=s.rate, volume=s.volume,
                        flush_volume=s.flush_volume if s.use_flush else 0.0)


def sim_window(s):
    """(t_max, dt)"""
    if s.modality == "ANGIO":
        return s.angio_tmax, max(0.05, s.angio_tmax / 1000.0)
    if s.modality == "MRI" and pk.MRI_AGENTS[s.mri_agent][4]:
        return 1500.0, 1.5          # 肝細胞相（20 分）まで
    return 300.0, 0.5


def cath_tip(s, net):
    name = s.cath_target if s.cath_target in net.segs else vd.DEFAULT_TARGET
    return name, float(s.cath_pos) * net.segs[name].L


# --------------------------------------------------------------------------------------
# 再計算
# --------------------------------------------------------------------------------------

def recompute(scene, *_):
    obj = bpy.data.objects.get(VESSEL_OBJ)
    if obj is None or STATE["busy"]:
        return
    STATE["busy"] = True
    t0 = time.perf_counter()
    try:
        s = scene.contrast_sim
        net = get_network()
        pt = patient_from(s)
        co = pt.cardiac_output()
        hep = s.modality == "MRI" and pk.MRI_AGENTS[s.mri_agent][4]
        pkm = pk.PKModel(pt, hepatocyte_uptake=hep)
        inj = injection_from(s)
        t_max, dt = sim_window(s)
        if s.modality in ("CT", "MRI"):
            site = vd.INJECTION_SITES[s.inj_side]
            net.compute_flows(co, inj_site=site, inj_rate=inj.rate)
            res = pkm.simulate(inj, t_max=t_max, dt=dt, arm_transit=net.time_to_root(site))
            out = net.rows_iv(res, inj, site)
            mri = None
            if s.modality == "MRI":
                ag = pk.MRI_AGENTS[s.mri_agent]
                b0 = float(s.mri_field)
                mri = dict(field=b0, r1=ag[0] if b0 < 2 else ag[1], tr=s.mri_tr / 1000.0, flip=s.mri_flip)
            rows = net.to_rows(res.t, out, s.modality, kvp=int(s.kvp), mri=mri)
            STATE["res"] = res
            STATE["info"] = {}
        else:
            net.compute_flows(co)
            tip, tip_s = cath_tip(s, net)
            out = net.rows_angio(pkm, tip, tip_s, inj, t_max=t_max, dt=dt)
            rows = net.to_rows(out["t"], out, "ANGIO")
            STATE["res"] = None
            STATE["info"] = out["info"]
            from . import catheter
            catheter.update_catheter(scene, net)
        STATE["rows"] = rows
        update_velocities(obj, net)
        lut_scale, lut_off = shading.write_lut(rows)
        shading.set_param("LutScale", lut_scale)
        shading.set_param("LutOffset", lut_off)
        shading.set_param("XrayFactor", rows.xray_factor)
        shading.apply_display(scene, s)
        ref = 120.0 if s.modality == "ANGIO" else (8.0 if s.modality == "MRI" else 350.0)
        gn_vessel.set_values(TimeScale=s.time_scale, LutScale=lut_scale, LutOffset=lut_off, Ref=ref,
                             Laminar=1.0 if s.laminar else 0.0, PSize=s.particle_size * 1e-3,
                             particles=s.show_particles)
        STATE["summary"] = make_summary(s, rows, pt, inj)
    finally:
        STATE["busy"] = False
        STATE["ms"] = (time.perf_counter() - t0) * 1000
    for win in bpy.context.window_manager.windows if bpy.context.window_manager else []:
        for area in win.screen.areas:
            area.tag_redraw()


def make_summary(s, rows, pt, inj):
    iv = {n: i for i, n in enumerate(rows.names)}
    out = {}
    K = vd.KEY_SEGMENTS
    keys = [(K["aorta_abd"], "腹部大動脈"), (K["v_portal"], "門脈"), ("tissue:liver", "肝実質"),
            ("tissue:kidney_R", "腎"), (K["pa_trunk"], "肺動脈"), (K["v_svc"], "上大静脈")]
    if s.modality == "ANGIO":
        keys = [(s.cath_target, "先端の血管"), (K["v_portal"], "門脈"), ("tissue:liver", "肝実質"),
                ("tissue:kidney_R", "右腎"), ("tissue:spleen", "脾"), (K["ivc_infra"], "下大静脈")]
    for key, label in keys:
        if key not in iv:
            continue
        d = rows.disp[iv[key]]
        k = int(np.argmax(d))
        out[label] = (float(d[k]), float(rows.t[k]), key)
    out["_patient"] = dict(co=pt.cardiac_output() * 0.06, bv=pt.blood_volume() / 1000, bsa=pt.bsa())
    if s.modality == "CT":
        out["_inj"] = dict(iodine_g=inj.concentration * inj.volume / 1000,
                           mgi_kg=inj.concentration * inj.volume / pt.weight_kg,
                           idr=inj.concentration * inj.rate / 1000, dur=inj.duration)
    elif s.modality == "MRI":
        out["_inj"] = dict(mmol=inj.concentration * inj.volume, mmol_kg=inj.concentration * inj.volume / pt.weight_kg,
                           dur=inj.duration)
    return out


def value_at(name, t):
    """UI 表示用: 行 name の時刻 t における表示値"""
    rows = STATE.get("rows")
    if rows is None or name not in rows.names:
        return None
    i = rows.names.index(name)
    return float(np.interp(t, rows.t, rows.disp[i]))


def current_time(scene):
    fps = scene.render.fps / scene.render.fps_base
    return scene.frame_current / fps * scene.contrast_sim.time_scale
