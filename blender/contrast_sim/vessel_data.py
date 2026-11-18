"""
vessel_data.py  ―  血管ネットワークのデータを読み込む（精密版を優先）
======================================================================
精密版: data/vessels_precise.json
  Z-Anatomy（CC BY-SA 4.0）の血管中心線 1,800 本超を、BodyParts3D 由来の骨格（skeleton.glb）に
  骨ごとの位置合わせで重ね、接続・流れの向き・灌流領域を自動で付けたもの（tools/build_precise_network.py）。
  座標は m, +X 患者左, +Y 背側, +Z 頭側（BodyParts3D と同じ）。
簡易版: vessel_data_simple.py（v0.1 の手作りデータ）。精密版が無いときに使う。

どちらも同じ名前（SEGMENTS, TERRITORIES, ...）で公開するので、他のモジュールは区別しなくてよい。
"""
import json
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(_HERE, "data")
PRECISE_JSON = os.path.join(DATA_DIR, "vessels_precise.json")
MESHES_NPZ = os.path.join(DATA_DIR, "meshes.npz")
SKELETON_GLB = os.path.join(DATA_DIR, "skeleton.glb")


def _load_precise():
    d = json.load(open(PRECISE_JSON, encoding="utf-8"))
    m = d["meta"]
    g = globals()
    g["MODEL"] = "PRECISE"
    g["RESAMPLE"] = False
    g["SEGMENTS"] = d["segments"]
    g["TERRITORIES"] = {k: tuple(v) for k, v in m["territories"].items()}
    g["AORTIC_LEAK"] = m.get("aortic_leak", {})
    g["VENOUS_EXTRA"] = {k: tuple(v) for k, v in m.get("venous_extra", {}).items()}
    g["TISSUE_PROXIES"] = {k: dict(jp=v[0], organ=v[1], terrs=v[2], color=tuple(v[3]), mesh=k)
                           for k, v in m["tissues"].items()}
    g["CHAMBERS"] = m.get("chambers", {})
    g["INJECTION_SITES"] = m["injection_sites"]
    g["ACCESS_SITES"] = {k: tuple(v) for k, v in m["access_sites"].items()}
    g["KEY_SEGMENTS"] = m["key_segments"]
    g["PORTAL_ROOT"] = m["portal_root"]
    g["ANGIO_PRESETS"] = {k: tuple(v) for k, v in m["angio_presets"].items()}
    g["LANDMARKS"] = {k: (v[0], tuple(v[1])) for k, v in m.get("landmarks", {}).items()}
    g["DEFAULT_TARGET"] = m["key_segments"].get("celiac") or "Coeliac trunk"
    g["ISO_CENTER"] = (0.0, -0.11, 1.12)
    g["SOURCE"] = m.get("source", "")


if os.path.exists(PRECISE_JSON):
    _load_precise()
else:  # pragma: no cover
    from .vessel_data_simple import *  # noqa: F401,F403


def drain_fallback():
    """還流静脈を持たない灌流領域の受け皿（門脈系なら門脈本幹、上半身は上大静脈、他は下大静脈）"""
    have = set()
    for d in SEGMENTS:
        dr = d.get("drain")
        if isinstance(dr, str):
            have.add(dr)
        elif dr:
            have.update(dr)
    names = {d["name"] for d in SEGMENTS}
    svc = KEY_SEGMENTS.get("v_svc")
    ivc = KEY_SEGMENTS.get("ivc_infra")
    out = {}
    for terr, (org, _f) in TERRITORIES.items():
        if terr in have or org == "lung":
            continue
        if org == "splanchnic" and PORTAL_ROOT in names:
            out[terr] = PORTAL_ROOT
        elif org in ("brain", "upper_ext") or terr.startswith(("face", "arm")):
            out[terr] = svc
        else:
            out[terr] = ivc
    return {k: v for k, v in out.items() if v in names}


def base_name(name):
    """'Splenic artery#3' → 'Splenic artery',  'Femoral artery.r' → 'Femoral artery'"""
    import re
    n = re.sub(r"#\d+$", "", name)
    return n, re.sub(r"\.[lr]$", "", n)
