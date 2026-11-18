"""Blender 版の data/ → Web 版の data/（three.js の座標系: +X 患者左, +Y 上, +Z 前 = BoneSim / glTF と同じ）"""
import json, sys, os
import numpy as np
import trimesh
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
DST = sys.argv[1]

def conv(p):  # LPS (x 左, y 背側, z 上) → (x, z, -y)
    x, y, z = p[0], p[1], p[2]
    return [round(x, 4), round(z, 4), round(-y, 4)]

d = json.load(open(os.path.join(SRC, "vessels_precise.json"), encoding="utf-8"))
for s in d["segments"]:
    s["pts"] = [conv(p) + [round(p[3], 2)] for p in s["pts"]]
d["meta"]["frame"] = "m, +X 患者左, +Y 頭側, +Z 腹側（three.js / glTF / BoneSim と同じ）"
lm = d["meta"].get("landmarks", {})
for k, v in lm.items():
    v[1] = conv(v[1])
json.dump(d, open(os.path.join(DST, "vessels.json"), "w", encoding="utf-8"), ensure_ascii=False, separators=(",", ":"))
npz = np.load(os.path.join(SRC, "meshes.npz"))
scene = trimesh.Scene()
keys = sorted({k[:-2] for k in npz.files})
for k in keys:
    V = npz[k + "_V"].astype(np.float64)
    V = np.c_[V[:, 0], V[:, 2], -V[:, 1]]
    m = trimesh.Trimesh(V, npz[k + "_F"], process=False)
    m.fix_normals()
    scene.add_geometry(m, node_name=k, geom_name=k)
scene.export(os.path.join(DST, "organs.glb"))
print("ok", keys, os.path.getsize(os.path.join(DST, "vessels.json")) // 1024, "KB", os.path.getsize(os.path.join(DST, "organs.glb")) // 1024, "KB")
