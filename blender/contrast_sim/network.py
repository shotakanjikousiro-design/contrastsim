"""
network.py  ―  血管ネットワーク上の造影剤輸送（1D ネットワークモデル）
=====================================================================
pk_model の全身循環（どの区画にいつ、どれだけ）と、血管ジオメトリ（どこを何秒で流れるか）
をつなぐ層。bpy 非依存。

  * 分配系（動脈・肺動脈・門脈肝内枝）: 根元の濃度曲線を、経路長/流速 の時間だけ遅らせて配る
  * 収集系（静脈・肺静脈・門脈本幹）  : 支流と灌流領域からの流入を「流量で重み付け混合」して下流へ
  * 造影CT/MRI（静注）: 全身 PK の臓器出口濃度を各灌流領域の静脈に流し込む
  * アンギオ（選択的動注）: カテーテル先端から下流サブツリーに配り、臓器を通過させ静脈へ
      - 注入速度 > 血管の流量 なら逆流（親血管・兄弟枝へ）も表現

出力は「LUT の行」= セグメントごとの 濃度/表示値 の時系列。シェーダーは
  値(t, 頂点) = LUT[row, t − t_local(頂点)]
で読むので、フレームが変わってもジオメトリ側の更新は不要（GPU だけで動く）。
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
import numpy as np

try:  # パッケージ内 / 単体テスト の両対応
    from . import pk_model as pk
    from . import vessel_data as vd
except ImportError:  # pragma: no cover
    import pk_model as pk
    import vessel_data as vd

DIST = {"A", "PA", "POB"}       # 分配系
COLL = {"V", "PV", "PO"}        # 収集系
KIND_CODE = {"A": 0, "V": 1, "PA": 2, "PV": 3, "PO": 4, "POB": 4, "H_R": 5, "H_L": 6}
BLOOD_HU0 = 40.0


# --------------------------------------------------------------------------------------
# ジオメトリ補助
# --------------------------------------------------------------------------------------

def resample_catmull_rom(pts: np.ndarray, spacing: float) -> np.ndarray:
    """(N,4)[xyz,r] を一様 Catmull-Rom で約 spacing 間隔に再サンプル（半径は線形）"""
    n = len(pts)
    if n < 2:
        return pts.copy()
    p = np.vstack([pts[0], pts, pts[-1]])
    out = []
    for i in range(1, n):
        p0, p1, p2, p3 = p[i - 1], p[i], p[i + 1], p[i + 2]
        d = np.linalg.norm(p2[:3] - p1[:3])
        m = max(1, int(math.ceil(d / spacing)))
        for k in range(m):
            u = k / m
            u2, u3 = u * u, u * u * u
            xyz = 0.5 * ((2 * p1[:3]) + (-p0[:3] + p2[:3]) * u + (2 * p0[:3] - 5 * p1[:3] + 4 * p2[:3] - p3[:3]) * u2
                         + (-p0[:3] + 3 * p1[:3] - 3 * p2[:3] + p3[:3]) * u3)
            r = p1[3] + (p2[3] - p1[3]) * u
            out.append([*xyz, r])
    out.append(list(pts[-1]))
    return np.asarray(out, dtype=float)


def arclen(xyz: np.ndarray) -> np.ndarray:
    d = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
    return np.concatenate([[0.0], np.cumsum(d)])


def nearest_on_polyline(xyz: np.ndarray, s: np.ndarray, q: np.ndarray):
    """点 q に最も近い折れ線上の位置 (arc長, 点, 距離)"""
    a, b = xyz[:-1], xyz[1:]
    ab = b - a
    l2 = np.maximum((ab * ab).sum(1), 1e-12)
    t = np.clip(((q - a) * ab).sum(1) / l2, 0, 1)
    proj = a + ab * t[:, None]
    dist = np.linalg.norm(proj - q, axis=1)
    k = int(np.argmin(dist))
    return s[k] + t[k] * math.sqrt(l2[k]), proj[k], float(dist[k])


def point_at(xyz: np.ndarray, s: np.ndarray, s_q: float) -> np.ndarray:
    return np.array([np.interp(s_q, s, xyz[:, i]) for i in range(3)])


def slice_polyline(xyz: np.ndarray, s: np.ndarray, s0: float, s1: float) -> np.ndarray:
    """arc 長 s0 → s1 の区間（逆向き可）"""
    lo, hi = min(s0, s1), max(s0, s1)
    inner = xyz[(s > lo) & (s < hi)]
    seg = np.vstack([point_at(xyz, s, lo), inner, point_at(xyz, s, hi)])
    return seg if s0 <= s1 else seg[::-1]


# --------------------------------------------------------------------------------------
# データ構造
# --------------------------------------------------------------------------------------

@dataclass
class Seg:
    name: str
    jp: str
    kind: str
    parent: str | None
    xyz: np.ndarray                 # 流れの向きに並んだ密な点列 (M,3)
    r: np.ndarray                   # 半径 m (M,)
    attach: np.ndarray              # 親への接続点（記述上の先頭点）
    side: str = ""
    terr: str | None = None
    drains: tuple = ()
    src: str | None = None
    children: list = field(default_factory=list)
    s: np.ndarray = None
    L: float = 0.0
    s_j: float = 0.0                # 親セグメント上の接続位置（流れ向き arc 長）
    flow: float = 0.0               # mL/s
    vel: float = 0.1                # m/s
    T: float = 0.0                  # 通過時間 s
    row: int = 0
    code: int = 0
    hidden: bool = False

    @property
    def is_dist(self):
        return self.kind in DIST

    @property
    def is_coll(self):
        return self.kind in COLL


@dataclass
class Rows:
    """LUT 用の出力。conc は物理濃度、disp は表示値（ΔHU / MRI相対信号 / mg/mL）"""
    t: np.ndarray
    names: list
    conc: np.ndarray                # (n_rows, n_t)
    disp: np.ndarray
    front: np.ndarray
    mask: np.ndarray                # (n_rows,) t_local の閾値（アンギオの先端より上流を隠す）
    base: np.ndarray                # (n_rows,) 造影前の値（HU / 信号）
    xray_factor: float = 0.0        # disp → mg/mL 換算係数
    info: dict = field(default_factory=dict)


class Network:
    def __init__(self, segdefs=None, spacing: float = 0.004):
        segdefs = segdefs or vd.SEGMENTS
        self.spacing = spacing
        self.segs: dict[str, Seg] = {}
        for d in segdefs:
            raw = np.asarray(d["pts"], dtype=float)
            raw[:, 3] *= 1e-3                       # mm → m
            dense = resample_catmull_rom(raw, spacing) if getattr(vd, "RESAMPLE", True) else raw.copy()
            if d["kind"] in COLL:
                dense = dense[::-1]
            drains = d.get("drain") or ()
            if isinstance(drains, str):
                drains = (drains,)
            kind = d["kind"]
            if kind == "H":
                code = KIND_CODE["H_R"] if d.get("src") == "rh" else KIND_CODE["H_L"]
            else:
                code = KIND_CODE[kind]
            self.segs[d["name"]] = Seg(
                name=d["name"], jp=d["jp"], kind=kind, parent=d["parent"], xyz=dense[:, :3].copy(),
                r=dense[:, 3].copy(), attach=raw[0, :3].copy(), side=d.get("side", ""),
                terr=d.get("terr"), drains=tuple(drains), src=d.get("src"), code=code,
                hidden=bool(d.get("hidden", False)))
        for i, sg in enumerate(self.segs.values()):
            sg.row = i
            if sg.parent:
                self.segs[sg.parent].children.append(sg.name)
        self.tissue_names = list(vd.TISSUE_PROXIES.keys())
        self.row_names = list(self.segs.keys()) + [f"tissue:{k}" for k in self.tissue_names]
        self.portal_root = vd.PORTAL_ROOT if vd.PORTAL_ROOT in self.segs else None
        self.drain_fb = vd.drain_fallback()
        self._geometry_changed()

    def dist_roots(self):
        """分配系の根（大動脈・肺動脈幹）: (名前, 源の曲線名)"""
        return [(n, s.src) for n, s in self.segs.items()
                if s.is_dist and s.kind != "POB" and (not s.parent or self.segs[s.parent].kind == "H")]

    def pob(self):
        if not self.portal_root:
            return []
        return [c for c in self.segs[self.portal_root].children if self.segs[c].kind == "POB"]

    # ---- ジオメトリ（Blender 側で編集されたら set_positions で更新） ----
    def _geometry_changed(self):
        for sg in self.segs.values():
            sg.s = arclen(sg.xyz)
            sg.L = float(sg.s[-1])
        for sg in self.segs.values():
            if not sg.parent:
                continue
            par = self.segs[sg.parent]
            if par.kind == "H":
                sg.s_j = 0.0
                continue
            sj, p, _ = nearest_on_polyline(par.xyz, par.s, sg.attach)
            sg.s_j = sj
            # 子の接続端を親の中心線上にスナップ（継ぎ目をきれいに）
            if sg.is_coll:
                sg.xyz[-1] = p
            else:
                sg.xyz[0] = p
            sg.s = arclen(sg.xyz)
            sg.L = float(sg.s[-1])

    def set_positions(self, positions: dict):
        """{name: (M,3)} 流れ向きの点列で置き換える（Blender 上の編集結果の反映）"""
        self._akd = None
        for name, xyz in positions.items():
            sg = self.segs[name]
            xyz = np.asarray(xyz, dtype=float)
            if len(xyz) != len(sg.r):
                sg.r = np.interp(np.linspace(0, 1, len(xyz)), np.linspace(0, 1, len(sg.r)), sg.r)
            sg.xyz = xyz
            sg.attach = xyz[-1].copy() if sg.is_coll else xyz[0].copy()
        self._geometry_changed()

    def post_order(self, roots):
        out = []

        def rec(n):
            for c in self.segs[n].children:
                rec(c)
            out.append(n)
        for r in roots:
            rec(r)
        return out

    # ---- 流量と流速 ----
    def compute_flows(self, co: float, liver_portal_flow: float | None = None,
                      inj_site: str | None = None, inj_rate: float = 0.0):
        segs = self.segs
        terr_q = {k: v[1] * co for k, v in vd.TERRITORIES.items()}
        self.terr_q = terr_q
        # 灌流領域 → 供給セグメント（終末半径^3 で配分）
        feed = {}
        for sg in segs.values():
            if sg.terr and sg.kind in ("A", "PA"):
                feed.setdefault(sg.terr, []).append(sg)
        self.feed_q = {}
        for terr, lst in feed.items():
            w = np.array([s.r[-1] ** 3 for s in lst])
            for s, wi in zip(lst, w / w.sum()):
                self.feed_q[s.name] = (terr, terr_q[terr] * wi)
        # 灌流領域 → 還流セグメント（末梢端半径^3 で配分）
        drain = {}
        for sg in segs.values():
            for tr in sg.drains:
                drain.setdefault(tr, []).append(sg)
        for tr, segname in self.drain_fb.items():   # 還流静脈の無い領域は受け皿へ
            drain.setdefault(tr, []).append(segs[segname])
        # 肝静脈は肝動脈分に加えて門脈分（内臓領域の合計）も運ぶ
        out_q = dict(terr_q)
        if "liver" in out_q:
            out_q["liver"] += sum(terr_q[k] for k, v in vd.TERRITORIES.items() if v[0] == "splanchnic")
        self.drain_q = {}
        for terr, lst in drain.items():
            w = np.array([s.r[0] ** 3 for s in lst])
            for s, wi in zip(lst, w / w.sum()):
                self.drain_q.setdefault(s.name, []).append((terr, out_q[terr] * wi))
        # 分配系: 子の合計 + 自分の領域 + 体幹への漏れ
        for name in self.post_order([n for n, s in segs.items() if s.is_dist and
                                     (not s.parent or segs[s.parent].kind == "H")]):
            sg = segs[name]
            q = vd.AORTIC_LEAK.get(name, 0.0) * co
            if name in self.feed_q:
                q += self.feed_q[name][1]
            q += sum(segs[c].flow for c in sg.children if segs[c].is_dist)
            sg.flow = q
        # 収集系
        roots_coll = [n for n, s in segs.items() if s.is_coll and (not s.parent or segs[s.parent].kind == "H")]
        self.coll_roots = roots_coll
        for name in self.post_order(roots_coll):
            sg = segs[name]
            q = sum(qq for _, qq in self.drain_q.get(name, []))
            if name in vd.VENOUS_EXTRA:
                q += vd.VENOUS_EXTRA[name][1] * co
            q += sum(segs[c].flow for c in sg.children if segs[c].is_coll)
            sg.flow = q
        # 注入経路は注入分だけ流量が増える（流速の計算用）
        if inj_site and inj_rate > 0:
            n = inj_site
            while n and segs[n].is_coll:
                segs[n].flow += inj_rate
                n = segs[n].parent
        # 門脈肝内枝: 門脈本幹の流量を半径^3 で分配
        pob = [segs[c] for c in self.pob()]
        if pob:
            portal_q = segs[self.portal_root].flow if liver_portal_flow is None else liver_portal_flow
            w = np.array([s.r[0] ** 3 for s in pob])
            for s, wi in zip(pob, w / w.sum()):
                s.flow = portal_q * wi
        # 心腔
        for sg in segs.values():
            if sg.kind == "H":
                sg.flow = co
        # 流速・通過時間
        for sg in segs.values():
            rm = float(np.mean(sg.r))
            v = sg.flow * 1e-6 / (math.pi * rm * rm) if sg.flow > 0 else 0.05
            sg.vel = float(np.clip(v, 0.02, 0.8)) if sg.kind != "H" else 0.5
            sg.T = sg.L / sg.vel

    def flow_at(self, name: str, s_q: float) -> float:
        """分配系セグメント内の位置 s での流量（上流側で分岐した分を差し引く）"""
        sg = self.segs[name]
        q = sg.flow - vd.AORTIC_LEAK.get(name, 0.0) * self.terr_q["lung"] * (s_q / max(sg.L, 1e-6))
        for c in sg.children:
            cs = self.segs[c]
            if cs.is_dist and cs.s_j < s_q - 1e-6:
                q -= cs.flow
        return max(q, 1e-3)

    def time_to_root(self, name: str) -> float:
        """収集系: セグメント末梢端から系の出口（心臓/門脈出口）までの時間"""
        sg = self.segs[name]
        tt = sg.T
        while sg.parent and self.segs[sg.parent].is_coll:
            par = self.segs[sg.parent]
            tt += (par.L - sg.s_j) / par.vel
            sg = par
        return tt

    # ------------------------------------------------------------------
    # 静注（造影 CT / MRI）
    # ------------------------------------------------------------------
    def rows_iv(self, res: pk.PKResult, inj: pk.Injection, inj_site: str = "v_mcv_R") -> dict:
        t = res.t
        C = res.curves
        segs = self.segs
        rows = {n: np.zeros_like(t) for n in segs}
        rc, rtot = inj.profiles(t)
        organ_of = {k: v[0] for k, v in vd.TERRITORIES.items()}

        def terr_curve(terr):
            # 末梢静脈の入口には「毛細血管槽」の濃度を入れ、静脈内の移動は形状（長さ/流速）で表す
            # 形状として長い静脈を持つ四肢・腎は毛細血管槽(_c)、それ以外は静脈槽(_v)を使う
            org = organ_of[terr]
            if org == "lung":
                return C["lung_out"]
            return C[f"{org}_c"] if org in ("upper_ext", "lower_ext", "kidney") else C[f"{org}_v"]

        # 心腔
        for n, sg in segs.items():
            if sg.kind == "H":
                rows[n] = C[sg.src].copy()
        # 収集系（静脈・肺静脈・門脈本幹）
        roots = [n for n, s in segs.items() if s.is_coll and (not s.parent or segs[s.parent].kind == "H")]
        end_c, end_q = {}, {}
        for n in self.post_order(roots):
            sg = segs[n]
            num = np.zeros_like(t)
            den = np.zeros_like(t)
            for c in sg.children:
                if segs[c].is_coll:
                    num += end_q[c] * end_c[c]
                    den += end_q[c]
            for terr, q in self.drain_q.get(n, []):
                c_in = terr_curve(terr)
                if organ_of[terr] == "lung":    # 肺静脈は PK の肺出口に揃える（短いので先回り）
                    c_in = pk.shift(c_in, t, -self.time_to_root(n))
                num += q * c_in
                den += q
            if n in vd.VENOUS_EXTRA:            # 形状のない奇静脈・腰静脈系
                org, frac = vd.VENOUS_EXTRA[n]
                q = frac * self.terr_q["lung"]
                num += q * C[f"{org}_v"]
                den += q
            if n == inj_site:
                num += inj.concentration * rc
                den += rtot
            c_start = np.divide(num, den, out=np.zeros_like(t), where=den > 1e-9)
            rows[n] = c_start
            end_c[n] = pk.shift(c_start, t, sg.T)
            end_q[n] = pk.shift(den, t, sg.T)
        # 分配系（動脈・肺動脈）: 根元から遅延を伝播
        def spread(n, d, src):
            rows[n] = pk.shift(src, t, d)
            sg = segs[n]
            for c in sg.children:
                if segs[c].is_dist:
                    spread(c, d + segs[c].s_j / sg.vel, src)
        for root, src in self.dist_roots():
            spread(root, 0.0, C[src or "arterial"])
        # 門脈肝内枝
        if self.portal_root:
            vp = segs[self.portal_root]
            for c in self.pob():
                rows[c] = pk.shift(rows[self.portal_root], t, segs[c].s_j / vp.vel)
        # 組織
        tissue = {}
        for key, tp in vd.TISSUE_PROXIES.items():
            tissue[key] = res.tissue[tp["organ"]].copy()
        return dict(rows=rows, tissue=tissue, mask={})

    # ------------------------------------------------------------------
    # 選択的動注（アンギオ）
    # ------------------------------------------------------------------
    def rows_angio(self, pkm: pk.PKModel, tip: str, tip_s: float, inj: pk.Injection,
                   t_max: float = 30.0, dt: float = 0.05) -> dict:
        t = np.arange(0.0, t_max + 1e-9, dt)
        segs = self.segs
        rows = {n: np.zeros_like(t) for n in segs}
        mask = {}
        rc, _ = inj.profiles(t)
        st = segs[tip]
        tip_s = float(np.clip(tip_s, 0.0, st.L))
        q_tip = self.flow_at(tip, tip_s)
        c_tip = inj.concentration * rc / (rc + q_tip)

        def spread(n, s0, src, d0):
            sg = segs[n]
            rows[n] = rows[n] + pk.shift(src, t, d0 - s0 / sg.vel)
            for c in sg.children:
                cs = segs[c]
                if cs.is_dist and cs.s_j >= s0 - 1e-6:
                    spread(c, 0.0, src, d0 + (cs.s_j - s0) / sg.vel)

        spread(tip, tip_s, c_tip, 0.0)
        mask[tip] = tip_s / st.vel
        info = {"q_tip": q_tip, "reflux": False}
        # 逆流: 注入速度が局所流量を上回ると、超過分が親血管へ押し戻される
        excess = np.maximum(rc - q_tip, 0.0)
        if excess.max() > 0 and st.parent and segs[st.parent].is_dist:
            par = segs[st.parent]
            q_down = max(self.flow_at(par.name, st.s_j) - st.flow, 1e-3)
            c_ref = inj.concentration * excess / (excess + q_down)
            spread(par.name, st.s_j, c_ref, tip_s / st.vel)
            mask[tip] = -1e3
            info.update(reflux=True, reflux_ratio=float(excess.max() / max(rc.max(), 1e-6)))

        # 灌流領域への流入 → 臓器通過（2槽 + 間質）
        hct = pkm.p.hematocrit
        terr_in = {}
        for name, (terr, q) in self.feed_q.items():
            sg = segs[name]
            if not rows[name].any():
                continue
            c_end = pk.shift(rows[name], t, sg.T)
            terr_in.setdefault(terr, np.zeros_like(t))
            terr_in[terr] += c_end * q / self.terr_q[terr]
        out, tissue_c = {}, {}

        def organ(terr, cin, q_total=None):
            org = vd.TERRITORIES[terr][0]
            if org == "lung":
                return
            frac = self.terr_q[terr] / pkm.flows[org] if org != "liver" else 1.0
            q = q_total if q_total else self.terr_q[terr]
            vc = pkm.V[pkm.idx[f"{org}_c"]] * frac
            vv = pkm.V[pkm.idx[f"{org}_v"]] * frac
            fb, fe = pk.ORGANS[org][4], pk.ORGANS[org][5]
            E = pk.ORGANS[org][2]
            ps = -q * math.log(1 - min(E, 0.98)) if E > 0 else 0.0
            ve = pkm.V[pkm.idx[f"{org}_e"]] * frac if f"{org}_e" in pkm.idx else 1.0
            cc = cv = ce = 0.0
            o = np.zeros_like(t)
            tm = np.zeros_like(t)
            sub = max(1, int(math.ceil(dt * q / min(vc, vv) / 0.3)))
            h = dt / sub
            for k in range(len(t)):
                for _ in range(sub):
                    j = ps * (cc / (1 - hct) - ce)
                    cc += h * (q * (cin[k] - cc) - j) / vc
                    ce += h * j / ve
                    cv += h * q * (cc - cv) / vv
                o[k] = cv
                tm[k] = fb * (0.4 * cc + 0.6 * cv) + fe * ce
            out[terr] = o
            tissue_c[terr] = tm

        for terr, cin in terr_in.items():
            if terr != "liver":
                organ(terr, cin)
        # 収集系: 門脈 → 肝内門脈枝 → 肝 → 体静脈 の順に
        end_c = {}

        def collect(roots):
            for n in self.post_order(roots):
                sg = segs[n]
                num = np.zeros_like(t)
                den = 0.0
                for c in sg.children:
                    if segs[c].is_coll:
                        num += segs[c].flow * end_c.get(c, 0.0)
                        den += segs[c].flow
                for terr, q in self.drain_q.get(n, []):
                    if terr in out:
                        num += q * out[terr]
                    den += q
                if n in vd.VENOUS_EXTRA:
                    den += vd.VENOUS_EXTRA[n][1] * self.terr_q["lung"]
                rows[n] = num / den if den > 0 else num
                end_c[n] = pk.shift(rows[n], t, sg.T)

        portal_in = np.zeros_like(t)
        q_portal = 0.0
        if self.portal_root:
            collect([self.portal_root])
            vp = segs[self.portal_root]
            for c in self.pob():
                rows[c] = pk.shift(rows[self.portal_root], t, segs[c].s_j / vp.vel)
                portal_in += segs[c].flow * pk.shift(rows[c], t, segs[c].T)
                q_portal += segs[c].flow
            if not self.pob():                      # 肝内枝が無いデータでは本幹の出口から肝へ
                portal_in = vp.flow * end_c[self.portal_root]
                q_portal = vp.flow
        q_ha = self.terr_q["liver"]
        cin_liver = (terr_in.get("liver", 0.0) * q_ha + portal_in) / (q_ha + q_portal)
        if np.any(cin_liver):
            organ("liver", cin_liver, q_total=q_ha + q_portal)
        sys_roots = [n for n, s in segs.items() if s.kind in ("V", "PV") and s.parent and segs[s.parent].kind == "H"]
        collect(sys_roots)
        # 右心への還流（再循環は小用量なので省略）
        ra = sum(segs[n].flow * end_c[n] for n in sys_roots if segs[n].kind == "V") / self.terr_q["lung"]
        rows["heart_ra"] = ra
        rows["heart_rv"] = pk.shift(ra, t, 1.0)

        def spread_pa(n, d, src):
            rows[n] = pk.shift(src, t, d)
            for c in segs[n].children:
                if segs[c].is_dist:
                    spread_pa(c, d + segs[c].s_j / segs[n].vel, src)
        for root, src in self.dist_roots():
            if segs[root].kind == "PA":
                spread_pa(root, 0.0, rows["heart_rv"])
        tissue = {}
        for key, tp in vd.TISSUE_PROXIES.items():
            terrs = tp["terrs"]
            acc = np.zeros_like(t)
            for tr in terrs:
                if tr in tissue_c:
                    acc += tissue_c[tr] * self.terr_q[tr]
            tissue[key] = acc / sum(self.terr_q[tr] for tr in terrs)
        info["t"] = t
        return dict(rows=rows, tissue=tissue, mask=mask, t=t, info=info)

    # ------------------------------------------------------------------
    # 表示値への変換と LUT 行列化
    # ------------------------------------------------------------------
    def to_rows(self, t, out: dict, modality: str, kvp: int = 120, mri: dict | None = None) -> Rows:
        names = self.row_names
        n_t = len(t)
        conc = np.zeros((len(names), n_t))
        base = np.zeros(len(names))
        mask = np.full(len(names), -1e3)
        is_tissue = np.zeros(len(names), bool)
        for i, n in enumerate(names):
            if n.startswith("tissue:"):
                key = n.split(":", 1)[1]
                conc[i] = out["tissue"][key]
                is_tissue[i] = True
            else:
                conc[i] = out["rows"][n]
                if n in out["mask"]:
                    mask[i] = out["mask"][n]
        if modality == "CT":
            k = pk.HU_PER_MGI.get(int(kvp), 25.0)
            disp = conc * k
            for i, n in enumerate(names):
                base[i] = pk.ORGANS[vd.TISSUE_PROXIES[n[7:]]["organ"]][6] if is_tissue[i] else BLOOD_HU0
            xf = 1.0 / k
        elif modality == "MRI":
            mri = mri or {}
            b0 = mri.get("field", 1.5)
            r1 = mri.get("r1", 5.2)
            tr, fa = mri.get("tr", 0.004), mri.get("flip", 15.0)
            t1b = pk.BLOOD_T1[b0]
            _, s_ref = pk.mri_relative_signal(np.zeros(1), t1b, r1, tr, fa)
            disp = np.zeros_like(conc)
            for i, n in enumerate(names):
                t1 = (pk.ORGANS[vd.TISSUE_PROXIES[n[7:]]["organ"]][7] * pk.TISSUE_T1_SCALE[b0]) if is_tissue[i] else t1b
                s, s0 = pk.mri_relative_signal(conc[i] * 1000.0, t1, r1, tr, fa)   # mmol/mL → mmol/L
                disp[i] = (s - s0) / s_ref
                base[i] = s0 / s_ref
            xf = 0.0
        else:  # ANGIO: 表示値 = ヨード濃度 mg/mL
            disp = conc.copy()
            xf = 1.0
        dt = t[1] - t[0]
        dc = np.gradient(disp, dt, axis=1)
        ref = max(np.percentile(np.abs(dc).max(axis=1), 90), 1e-9)
        front = np.clip(dc / ref, 0.0, 1.0)
        return Rows(t=t, names=names, conc=conc, disp=disp, front=front, mask=mask, base=base,
                    xray_factor=xf)

    # ------------------------------------------------------------------
    # カテーテル
    # ------------------------------------------------------------------
    def catheter_targets(self):
        return [n for n, s in self.segs.items() if s.kind == "A"]

    def catheter_menu(self, min_r=0.0011):
        """UI の選択肢（太さ 1.1 mm 以上の動脈）"""
        return [n for n, s in self.segs.items() if s.kind == "A" and float(np.mean(s.r)) >= min_r]

    def snap_to_artery(self, q):
        """任意の点 → 最寄りの動脈中心線上の (セグメント, arc長, 点)。KD 木で候補を絞る"""
        q = np.asarray(q, float)
        if getattr(self, "_akd", None) is None:
            names = self.catheter_targets()
            P = np.vstack([self.segs[n].xyz for n in names])
            own = np.concatenate([[k] * len(self.segs[n].xyz) for k, n in enumerate(names)])
            self._akd = (names, P, own)
        names, P, own = self._akd
        d2 = ((P - q) ** 2).sum(1)
        cand = {int(own[k]) for k in np.argsort(d2)[:24]}
        best = (None, 0.0, None, 1e9)
        for k in cand:
            sg = self.segs[names[k]]
            s_q, p, d = nearest_on_polyline(sg.xyz, sg.s, q)
            if d < best[3]:
                best = (names[k], s_q, p, d)
        return best[:3]

    def _ancestors(self, n):
        out = [n]
        while self.segs[out[-1]].parent and self.segs[self.segs[out[-1]].parent].is_dist:
            out.append(self.segs[out[-1]].parent)
        return out

    def catheter_path(self, access: str, access_s: float, tip: str, tip_s: float) -> np.ndarray:
        """穿刺部位 → 先端 までの中心線（逆行して共通の祖先まで上り、順行で下る）"""
        segs = self.segs
        anc_a, anc_t = self._ancestors(access), self._ancestors(tip)
        lca = next(a for a in anc_a if a in anc_t)
        parts = []
        cur, s = access, access_s
        while cur != lca:
            sg = segs[cur]
            parts.append(slice_polyline(sg.xyz, sg.s, s, 0.0))
            s = sg.s_j
            cur = sg.parent
        down = anc_t[:anc_t.index(lca)][::-1]
        target = segs[down[0]].s_j if down else tip_s
        sg = segs[lca]
        parts.append(slice_polyline(sg.xyz, sg.s, s, target))
        for i, n in enumerate(down):
            sg = segs[n]
            end = segs[down[i + 1]].s_j if i + 1 < len(down) else tip_s
            parts.append(slice_polyline(sg.xyz, sg.s, 0.0, end))
        pts = np.vstack(parts)
        keep = np.concatenate([[True], np.linalg.norm(np.diff(pts, axis=0), axis=1) > 1e-5])
        return pts[keep]
