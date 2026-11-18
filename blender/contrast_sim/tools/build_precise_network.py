"""
build_precise_network.py  ―  Z-Anatomy の血管カーブ → シミュレーション用の血管ネットワーク（開発用ツール）
=====================================================================================================
入力
  data/za_vessels.json   Z-Anatomy（CC BY-SA 4.0）から抽出した中心線・半径・心腔メッシュ
  data/za_to_bs.npz      Z-Anatomy → BoneSim 骨格（BodyParts3D, m, LPS）への全体変換
  data/bone_xf.npy       骨ごとの剛体補正（血管点を近傍の骨の変換でブレンド）
  BodyParts3D STL        臓器（肝・脾・腎・膵・胃・脳）
出力（アドオンの data/ へ）
  vessels_precise.json   セグメント（中心線・半径・種別・親・灌流領域/還流先）と各種メタデータ
  meshes.npz             臓器・心腔メッシュ

処理
  1) 座標変換（全体の相似変換 + 骨ごとの剛体補正の滑らかなブレンド）
  2) 端点の近接から接続を検出し、心臓（門脈は肝門）を根に Dijkstra で木を作る（流れの向きも決まる）
  3) 名前の規則と親からの継承で灌流領域・還流先を決める
"""
import heapq
import json
import math
import os
import re
import sys
from collections import defaultdict

import numpy as np
import trimesh
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from jp_names import to_jp  # noqa: E402

DATA = "/home/claude/data"
BP3D_STL = "/home/claude/ext/BodyParts3D/assets/BodyParts3D_data/stl"
OUT = os.path.join(HERE, "..", "data")
SIGMA = 0.03

# 見た目用に細く作られている主要血管の半径補正（mm, 主幹スプラインがこの値になるよう等倍）
RADIUS_FIX = {
    "Splenic artery": 2.6, "Splenic vein": 4.0, "Hepatic portal vein": 6.0, "Superior mesenteric vein": 4.5,
    "Superior mesenteric artery": 3.2, "Proper hepatic artery": 2.0, "Common hepatic artery": 2.8,
    "Vertebral artery": 1.8, "Internal carotid artery": 2.4, "Basilar artery": 1.6, "Inferior mesenteric vein": 2.2,
    "Inferior mesenteric artery": 1.8, "Right coronary artery": 1.8, "Left coronary artery": 2.2,
    "Hepatic veins": 5.0, "Coeliac trunk": 3.5, "Left gastric artery": 1.4,
}


# ---------------------------------------------------------------------------------------
# 座標変換
# ---------------------------------------------------------------------------------------
class Deform:
    def __init__(self):
        g = np.load(os.path.join(DATA, "za_to_bs.npz"))
        self.c0, self.R0, self.t0 = float(g["c"]), g["R"], g["t"]
        self.bones = np.load(os.path.join(DATA, "bone_xf.npy"), allow_pickle=True).item()
        self.trees = {k: cKDTree(v["pts"]) for k, v in self.bones.items()}

    def __call__(self, P):
        P = np.asarray(P, float)
        Q = self.c0 * (self.R0 @ P.T).T + self.t0
        num = np.zeros_like(Q)
        den = np.full(len(Q), math.exp(-0.5 * (0.08 / SIGMA) ** 2))
        num += Q * den[:, None]
        for k, b in self.bones.items():
            d, _ = self.trees[k].query(Q)
            w = np.exp(-0.5 * (d / SIGMA) ** 2)
            num += w[:, None] * ((b["R"] @ Q.T).T + b["t"])
            den += w
        return num / den[:, None]


def resample(P, r, base=0.002):
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(seg)])
    L = s[-1]
    if L < 1e-6:
        return P[[0, -1]], r[[0, -1]]
    sp = float(np.clip(1.5 * np.median(r), base, 0.005))
    n = max(2, int(math.ceil(L / sp)) + 1)
    u = np.linspace(0, L, n)
    Q = np.stack([np.interp(u, s, P[:, i]) for i in range(3)], 1)
    return Q, np.interp(u, s, r)


def side_of(name, pts):
    m = re.search(r"\.(l|r)(#\d+)?$", name)
    if m:
        return "L" if m.group(1) == "l" else "R"
    if re.match(r"(?i)left ", name):
        return "L"
    if re.match(r"(?i)right ", name):
        return "R"
    return "L" if pts[:, 0].mean() > 0.004 else "R"


# ---------------------------------------------------------------------------------------
# 灌流領域の規則（上から順に最初に一致したもの。{S} は左右）
# ---------------------------------------------------------------------------------------
ART_RULES = [
    (r"coronary|interventricular artery|circumflex artery of heart|inferolateral branch of right coronary|of heart", "coronary"),
    (r"^internal carotid", "brain_{S}"),
    (r"ophthalmic|ciliary|retinal|lacrimal|ethmoidal|supra-?orbital|supratrochlear|dorsal nasal", "face_{S}"),
    (r"^vertebral artery|basilar|posterior cerebral|cerebellar|pontine|labyrinthine", "brain_post"),
    (r"cerebral|callosomarginal|pericallosal|communicating|striate|insular|frontobasal|sulcus|angular gyrus|choroidal|lateral occipital|medial occipital|temporal branch|parietal|precuneal|orbitofrontal|prefrontal", "brain_{S}"),
    (r"internal thoracic|intercostal|musculophrenic|epigastric|thoracic artery|thoraco|subscapular|circumflex scapular|transverse cervical|suprascapular|costocervical|deep cervical|thyrocervical|phrenic|lumbar|suprarenal|spinal|subcostal|bronchial|oesophag|dorsal scapular|circumflex iliac", "trunk_{S}"),
    (r"^external carotid|facial|temporal|maxillary|lingual|occipital|auricular|pharyngeal|alveolar|labial|palatine|buccal|infra-orbital|meningeal|masseteric|pterygoid|mental|mylohyoid|angular artery|sphenopalatine|thyroid", "face_{S}"),
    (r"^axillary|brachial|radial|ulnar|interosseous|palmar|digital arteries of hand|metacarpal|carpal|collateral|circumflex humeral|recurrent", "arm_{S}"),
    (r"hepatic|cystic", "liver"),
    (r"splenic|short gastric", "spleen"),
    (r"coeliac|gastric|gastro-omental|gastroduodenal|pancrea|duodenal", "stomach"),
    (r"superior mesenteric|jejunal|ileal|ileocolic|appendicular|right colic|middle colic|colic branch", "gut_sma"),
    (r"inferior mesenteric|left colic|sigmoid|superior rectal|marginal artery|descending branch of left colic|ascending branch of left colic", "gut_ima"),
    (r"renal|kidney", "kidney_{S}"),
    (r"testicular|ovarian|internal iliac|gluteal|pudendal|obturator|vesical|rectal|sacral|iliolumbar|penis|uterine|vaginal|umbilical|division of internal iliac|iliacus branch", "pelvis_{S}"),
    (r"external iliac|femoral|popliteal|tibial|fibular|genicular|plantar|dorsalis pedis|tarsal|metatarsal|digital arteries of foot|arcuate|calcaneal|sural|perforating", "leg_{S}"),
    (r"subclavian", "arm_{S}"),
]
VEIN_RULES = [
    (r"cardiac vein|coronary sinus|of left ventricle|anterior cardiac|of heart", "coronary"),
    (r"sinus|cerebral vein|cerebellar|basal vein|thalamostriate|choroid|septal vein|emissary|diploic|basilar venous plexus|confluence", "brain_{S}"),
    (r"facial|lingual|retromandibular|external jugular|anterior jugular|maxillary|pterygoid|temporal|labial|ophthalmic|angular|orbital|occipital vein|auricular|thyroid|pharyngeal|alveolar|mental|nasal", "face_{S}"),
    (r"azygos|intercostal|internal thoracic|lumbar|subcostal|epigastric|thoracic vein|thoraco|musculophrenic|phrenic|suprarenal|vertebral vein|scapular|bronchial|oesophag|spinal|circumflex iliac", "trunk_{S}"),
    (r"subclavian|axillary|brachial|cephalic|basilic|cubital|antebrachial|radial veins|ulnar veins|palmar|digital veins of hand|metacarpal|dorsal venous network of hand|circumflex humeral", "arm_{S}"),
    (r"hepatic vein", "liver"),
    (r"renal", "kidney_{S}"),
    (r"splenic|short gastric|left gastro-omental", "spleen"),
    (r"gastric|gastro-omental|pancrea|cystic|paraumbilical|prepyloric", "stomach"),
    (r"superior mesenteric|jejunal|ileal|ileocolic|middle colic|right colic|appendicular", "gut_sma"),
    (r"inferior mesenteric|left colic|sigmoid|superior rectal", "gut_ima"),
    (r"testicular|ovarian|internal iliac|gluteal|pudendal|obturator|vesical|rectal|sacral|iliolumbar|penis|uterine|vaginal", "pelvis_{S}"),
    (r"external iliac|femoral|saphenous|popliteal|tibial|fibular|genicular|plantar|venous arch of foot|metatarsal|digital veins of foot|intercapitular|external pudendal|perforating", "leg_{S}"),
]
TERRITORIES = {
    "coronary": ("myocardium", 0.04), "brain_R": ("brain", 0.045), "brain_L": ("brain", 0.045),
    "brain_post": ("brain", 0.03), "face_R": ("rest", 0.01), "face_L": ("rest", 0.01),
    "arm_R": ("upper_ext", 0.03), "arm_L": ("upper_ext", 0.03), "liver": ("liver", 0.06),
    "stomach": ("splanchnic", 0.02), "spleen": ("splanchnic", 0.04), "gut_sma": ("splanchnic", 0.12),
    "gut_ima": ("splanchnic", 0.03), "kidney_R": ("kidney", 0.10), "kidney_L": ("kidney", 0.10),
    "pelvis_R": ("rest", 0.025), "pelvis_L": ("rest", 0.025), "leg_R": ("lower_ext", 0.07),
    "leg_L": ("lower_ext", 0.07), "trunk_R": ("rest", 0.05), "trunk_L": ("rest", 0.05), "lung": ("lung", 1.0),
}


def rule(rules, name, side):
    base = re.sub(r"(\.[lr])?(#\d+)?$", "", name).lower()
    for pat, terr in rules:
        if re.search(r"\b(?:" + pat + ")", base):     # 語頭一致（gastro-omental が mental に当たらないように）
            return terr.replace("{S}", side)
    return None


def landmarks():
    """BoneSim の rig.json（+X 左, +Y 上, +Z 前）→ LPS m"""
    rig = json.load(open("/home/claude/ext/bonesim/assets/rig.json"))["landmarks"]
    jp = {"pubicSymphysisSuperior": "恥骨結合上縁", "hipCenter_R": "右股関節中心", "hipCenter_L": "左股関節中心",
          "sacralPromontory": "岬角", "C7spinous": "C7 棘突起", "ASIS_R": "右上前腸骨棘", "ASIS_L": "左上前腸骨棘",
          "kneeCenter_R": "右膝関節中心", "kneeCenter_L": "左膝関節中心"}
    out = {}
    for k, name in jp.items():
        if k in rig:
            x, y, z = rig[k]
            out[k] = [name, [round(x, 5), round(-z, 5), round(y, 5)]]
    return out


# ---------------------------------------------------------------------------------------
def main():
    za = json.load(open(os.path.join(DATA, "za_vessels.json")))
    D = Deform()

    # ---- 心腔・肺動脈幹メッシュ ----
    meshes = {}
    for key, zn in (("heart_ra", "Right atrium"), ("heart_rv", "Right ventricle"), ("heart_la", "Left atrium"),
                    ("heart_lv", "Left ventricle"), ("pulm_trunk_mesh", "Pulmonary trunk")):
        m = za["meshes"][zn]
        V = D(np.asarray(m["v"]))
        F = [f for f in m["f"] if len(f) >= 3]
        tri = []
        for f in F:
            for k in range(1, len(f) - 1):
                tri.append((f[0], f[k], f[k + 1]))
        meshes[key] = (V, np.asarray(tri, np.int64))
    cent = {k: v[0].mean(0) for k, v in meshes.items()}

    # ---- セグメント ----
    segs = []
    by_obj = defaultdict(list)
    for c in za["curves"]:
        if not re.search(r"[A-Za-z]{3}", c["obj"]) or len(c["pts"]) < 2:
            continue
        top = c["parents"][-1] if c["parents"] else ""
        arterial = top.startswith("Arterial")
        pulm = bool(re.search(r"(?i)lung|pulmonary", c["obj"]))
        cls = ("PA" if arterial else "PV") if pulm else ("A" if arterial else "V")
        name = c["obj"] if c["n_splines"] == 1 else f"{c['obj']}#{c['spline'] + 1}"
        P = D(np.asarray(c["pts"]))
        r = np.maximum(np.asarray(c["r"]) * D.c0, 2.5e-4)
        sg = dict(name=name, obj=c["obj"], cls=cls, P=P, r=r)
        segs.append(sg)
        by_obj[c["obj"]].append(sg)
    # 半径補正
    for base, target in RADIUS_FIX.items():
        for obj, lst in by_obj.items():
            if re.sub(r"\.[lr]$", "", obj) != base:
                continue
            mx = max(np.median(s["r"]) for s in lst)
            f = max(1.0, target * 1e-3 / mx)
            for s in lst:
                s["r"] = s["r"] * f
    for s in segs:
        s["P"], s["r"] = resample(s["P"], s["r"])
    # 肺動脈幹（メッシュの主軸から合成）
    V = meshes["pulm_trunk_mesh"][0]
    c = V.mean(0)
    w, U = np.linalg.eigh(np.cov((V - c).T))
    ax = U[:, -1]
    proj = (V - c) @ ax
    a, b = c + ax * proj.min(), c + ax * proj.max()
    if np.linalg.norm(a - cent["heart_rv"]) > np.linalg.norm(b - cent["heart_rv"]):
        a, b = b, a
    rad = np.median(np.linalg.norm((V - c) - np.outer(proj, ax), axis=1))
    P = np.linspace(a, b, 12)
    segs.append(dict(name="Pulmonary trunk", obj="Pulmonary trunk", cls="PA", P=P, r=np.full(12, rad * 0.9)))
    print("segments", len(segs))

    # ---- 接続の検出 ----
    for i, s in enumerate(segs):
        s["i"] = i
        s["s"] = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(s["P"], axis=0), axis=1))])
    pools = defaultdict(list)
    for s in segs:
        pools["V" if s["cls"] == "V" else s["cls"]].append(s)
    att = defaultdict(list)       # att[j] = [(i, end_i, s_on_j, d)]
    for cls, pool in pools.items():
        allP = np.vstack([s["P"] for s in pool])
        owner = np.concatenate([[k] * len(s["P"]) for k, s in enumerate(pool)])
        idx = np.concatenate([np.arange(len(s["P"])) for s in pool])
        tree = cKDTree(allP)
        for k, s in enumerate(pool):
            for end in (0, 1):
                e = s["P"][0] if end == 0 else s["P"][-1]
                re_ = s["r"][0] if end == 0 else s["r"][-1]
                cand = tree.query_ball_point(e, 0.02)
                best = {}
                for q in cand:
                    j = owner[q]
                    if j == k:
                        continue
                    d = np.linalg.norm(allP[q] - e)
                    if j not in best or d < best[j][0]:
                        best[j] = (d, idx[q])
                for j, (d, pi) in best.items():
                    t = pool[j]
                    tol = t["r"][pi] + max(0.002, 0.6 * re_)
                    if d <= tol:
                        att[t["i"]].append((s["i"], end, t["s"][pi], d))

    # ---- 根 ----
    def nearest_end(s, p):
        return 0 if np.linalg.norm(s["P"][0] - p) <= np.linalg.norm(s["P"][-1] - p) else 1

    def mesh_dist(P, key):
        return cKDTree(meshes[key][0]).query(P)[0]

    roots = {}       # seg index -> (prox_end, tree_label, parent_name, src)
    byname = {s["name"]: s for s in segs}
    s = byname["Ascending aorta"]
    roots[s["i"]] = (nearest_end(s, cent["heart_lv"]), "A", "heart_lv", "arterial")
    s = byname["Pulmonary trunk"]
    roots[s["i"]] = (0, "PA", "heart_rv", "rh")
    for nm in ("Superior vena cava", "Inferior vena cava (thoracic part)", "Coronary sinus"):
        s = byname[nm]
        roots[s["i"]] = (nearest_end(s, cent["heart_ra"]), "V", "heart_ra", None)
    for s in pools["PV"]:
        d = mesh_dist(np.vstack([s["P"][0], s["P"][-1]]), "heart_la")
        if d.min() < 0.012:
            roots[s["i"]] = (int(np.argmin(d)), "PV", "heart_la", None)
    liver_V = trimesh.load(os.path.join(BP3D_STL, "FMA7197.stl")).vertices / 1000.0
    s = byname["Hepatic portal vein"]
    roots[s["i"]] = (nearest_end(s, liver_V.mean(0)), "PO", None, None)

    # ---- Dijkstra で木を作る ----
    parent, prox, label, dist, sj = {}, {}, {}, {}, {}
    heap = []
    for i, (end, lab, par, src) in roots.items():
        dist[i] = 0.0
        heapq.heappush(heap, (0.0, i, end, lab, par, 0.0))
    done = set()
    while heap:
        d0, i, end, lab, par, s_on = heapq.heappop(heap)
        if i in done:
            continue
        done.add(i)
        parent[i], prox[i], label[i], sj[i] = par, end, lab, s_on
        s = segs[i]
        L = s["s"][-1]
        for (c, cend, s_on_i, d) in att[i]:
            if c in done:
                continue
            s_or = s_on_i if prox[i] == 0 else L - s_on_i       # 親の向き（近位→遠位）での位置
            heapq.heappush(heap, (d0 + s_or + d, c, cend, lab, segs[i]["name"], s_or))
    # 取りこぼしの救済（緩い許容 15 mm）
    for it in range(6):
        added = 0
        reached = [segs[i] for i in done]
        for cls in pools:
            rp = [s for s in reached if (("V" if s["cls"] == "V" else s["cls"]) == cls)]
            if not rp:
                continue
            allP = np.vstack([s["P"] for s in rp])
            own = np.concatenate([[k] * len(s["P"]) for k, s in enumerate(rp)])
            idx = np.concatenate([np.arange(len(s["P"])) for s in rp])
            tree = cKDTree(allP)
            for s in pools[cls]:
                if s["i"] in done:
                    continue
                dd, qq = tree.query(np.vstack([s["P"][0], s["P"][-1]]))
                end = int(np.argmin(dd))
                if dd[end] > 0.015:
                    continue
                p = rp[own[qq[end]]]
                pi = idx[qq[end]]
                L = p["s"][-1]
                s_or = p["s"][pi] if prox[p["i"]] == 0 else L - p["s"][pi]
                done.add(s["i"])
                parent[s["i"]], prox[s["i"]], label[s["i"]], sj[s["i"]] = p["name"], end, label[p["i"]], s_or
                added += 1
        if not added:
            break
    lost = [s["name"] for s in segs if s["i"] not in done]
    print("unreached:", len(lost), lost[:30])

    # ---- 出力用に整形（近位→遠位の点列） ----
    out_segs = []
    kids = defaultdict(list)
    for i in done:
        if parent[i] and parent[i] in byname:
            kids[byname[parent[i]]["i"]].append(i)
    kind_map = {"A": "A", "PA": "PA", "PV": "PV", "V": "V", "PO": "PO"}
    # 灌流領域（継承）
    terr = {}
    order = sorted(done, key=lambda i: dist.get(i, 0.0))

    def depth_first(i, inherited):
        s = segs[i]
        P = s["P"] if prox[i] == 0 else s["P"][::-1]
        side = side_of(s["name"], P)
        rules = ART_RULES if label[i] in ("A",) else VEIN_RULES
        t = None
        if label[i] in ("PA", "PV"):
            t = "lung"
        else:
            t = rule(rules, s["name"], side) or inherited
        terr[i] = t
        for c in kids[i]:
            depth_first(c, t)
    for i in roots:
        if i in done:
            depth_first(i, None)
    n_feed = defaultdict(int)
    n_drain = defaultdict(int)
    for i in done:
        s = segs[i]
        P = s["P"] if prox[i] == 0 else s["P"][::-1]
        r = s["r"] if prox[i] == 0 else s["r"][::-1]
        lab = label[i]
        leaf = len(kids[i]) == 0
        side = side_of(s["name"], P)
        t = terr.get(i)
        if lab in ("A", "PA") and leaf and t is None:
            t = f"trunk_{side}"
        if lab in ("V", "PO", "PV") and leaf and t is None:
            t = f"trunk_{side}" if lab == "V" else ("stomach" if lab == "PO" else "lung")
        d = dict(name=s["name"], jp=to_jp(s["name"]), kind=kind_map[lab], parent=parent[i],
                 pts=[[round(float(x), 5), round(float(y), 5), round(float(z), 5), round(float(rr) * 1000, 3)]
                      for (x, y, z), rr in zip(P, r)], side=side)
        if i in roots and roots[i][3]:
            d["src"] = roots[i][3]
        if leaf and lab in ("A", "PA"):
            d["terr"] = t
            n_feed[t] += 1
        if leaf and lab in ("V", "PO", "PV"):
            d["drain"] = t
            n_drain[t] += 1
        out_segs.append((dist.get(i, 0.0), d))
    out_segs.sort(key=lambda x: x[0])
    out_segs = [d for _, d in out_segs]
    print("feeding leaves per territory:", dict(n_feed))
    print("draining leaves per territory:", dict(n_drain))

    # ---- 心腔セグメント（描画は隠し、実メッシュに行を割り当てる） ----
    heart = []
    for key, src, jp in (("heart_ra", "rh", "右心房"), ("heart_rv", "rh", "右心室"),
                         ("heart_la", "lung_out", "左心房"), ("heart_lv", "arterial", "左心室")):
        V = meshes[key][0]
        c = V.mean(0)
        w, U = np.linalg.eigh(np.cov((V - c).T))
        ax = U[:, -1]
        pr = (V - c) @ ax
        P = np.linspace(c + ax * pr.min() * 0.6, c + ax * pr.max() * 0.6, 5)
        rad = float(np.sqrt(w[0] + w[1]))
        heart.append(dict(name=key, jp=jp, kind="H", parent=None, src=src, hidden=True,
                          pts=[[*map(lambda v: round(float(v), 5), p), round(rad * 1000, 2)] for p in P]))
    out_segs = heart + out_segs

    # ---- 臓器メッシュ（BodyParts3D, mm → m） ----
    organ_src = {"liver": ["FMA7197"], "spleen": ["FMA7196"], "kidney_R": ["FMA7204"], "kidney_L": ["FMA7205"],
                 "pancreas": ["FMA7198nsn"], "stomach": ["FMA7148"], "brain": ["FMA61822", "FMA67944"]}
    for key, fmas in organ_src.items():
        ms = [trimesh.load(os.path.join(BP3D_STL, f + ".stl")) for f in fmas]
        m = trimesh.util.concatenate(ms)
        target = 6000 if key != "brain" else 12000
        if len(m.faces) > target:
            m = m.simplify_quadric_decimation(face_count=target)
        meshes[key] = (np.asarray(m.vertices) / 1000.0, np.asarray(m.faces))
    os.makedirs(OUT, exist_ok=True)
    np.savez_compressed(os.path.join(OUT, "meshes.npz"),
                        **{f"{k}_V": v[0].astype(np.float32) for k, v in meshes.items() if k != "pulm_trunk_mesh"},
                        **{f"{k}_F": v[1].astype(np.int32) for k, v in meshes.items() if k != "pulm_trunk_mesh"})

    names = {d["name"] for d in out_segs}

    def pick(base):
        cands = [d for d in out_segs if re.sub(r"#\d+$", "", d["name"]) == base]
        return cands[0]["name"] if cands else None

    meta = dict(
        source="Z-Anatomy (CC BY-SA 4.0) / BodyParts3D (DBCLS, CC BY-SA 2.1 JP) を改変",
        frame="m, +X 左, +Y 背側, +Z 頭側（BodyParts3D / skeleton.glb と同じ）",
        territories=TERRITORIES, aortic_leak={}, venous_extra={},
        tissues={
            "liver": ["肝臓", "liver", ["liver"], [0.55, 0.22, 0.18]],
            "spleen": ["脾臓", "splanchnic", ["spleen"], [0.5, 0.15, 0.25]],
            "pancreas": ["膵臓", "splanchnic", ["stomach", "spleen"], [0.85, 0.7, 0.45]],
            "stomach": ["胃", "splanchnic", ["stomach"], [0.8, 0.5, 0.45]],
            "kidney_R": ["右腎", "kidney", ["kidney_R"], [0.6, 0.25, 0.2]],
            "kidney_L": ["左腎", "kidney", ["kidney_L"], [0.6, 0.25, 0.2]],
            "brain": ["脳", "brain", ["brain_R", "brain_L", "brain_post"], [0.85, 0.7, 0.65]],
        },
        chambers={"heart_ra": "heart_ra", "heart_rv": "heart_rv", "heart_la": "heart_la", "heart_lv": "heart_lv"},
        injection_sites={"R": pick("Median cubital vein.r"), "L": pick("Median cubital vein.l")},
        access_sites={"FEMORAL_R": [pick("Femoral artery.r"), 0.08], "FEMORAL_L": [pick("Femoral artery.l"), 0.08],
                      "RADIAL_R": [pick("Radial artery.r"), 0.92], "RADIAL_L": [pick("Radial artery.l"), 0.92]},
        key_segments={"aorta_abd": pick("Abdominal aorta"), "v_portal": pick("Hepatic portal vein"),
                      "pa_trunk": "Pulmonary trunk", "v_svc": pick("Superior vena cava"),
                      "ivc_infra": pick("Inferior vena cava (abdominal part)"), "celiac": pick("Coeliac trunk")},
        portal_root=pick("Hepatic portal vein"),
        landmarks=landmarks(),
        angio_presets={
            "Ascending aorta": [20, 40], "Aortic arch": [20, 40], "Thoracic aorta": [18, 36], "Abdominal aorta": [15, 30],
            "Left coronary artery": [3, 8], "Right coronary artery": [2, 6], "Brachiocephalic trunk": [8, 12],
            "Right common carotid artery": [6, 10], "Left common carotid artery": [6, 10],
            "Internal carotid artery": [5, 8], "Vertebral artery": [4, 6], "Right subclavian artery": [5, 10],
            "Left subclavian artery": [5, 10], "Coeliac trunk": [5, 30], "Common hepatic artery": [4, 16],
            "Proper hepatic artery": [3, 12], "Splenic artery": [5, 25], "Superior mesenteric artery": [5, 30],
            "Inferior mesenteric artery": [2, 8], "Left renal artery": [4, 8], "Right renal artery": [4, 8],
            "Common iliac artery": [6, 15], "External iliac artery": [5, 12], "Femoral artery": [4, 12],
        },
    )
    json.dump(dict(meta=meta, segments=out_segs), open(os.path.join(OUT, "vessels_precise.json"), "w"),
              ensure_ascii=False, separators=(",", ":"))
    print("written", len(out_segs), "segments;", os.path.getsize(os.path.join(OUT, "vessels_precise.json")) // 1024, "KB")
    print({k: v for k, v in meta["injection_sites"].items()}, meta["access_sites"])


if __name__ == "__main__":
    main()
