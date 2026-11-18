"""
pk_model.py  ―  造影剤の全身薬物動態（PBPK）モデル
====================================================
Bae らの生理学的コンパートメントモデル（Radiology 1998/2010）を簡略化したもの。
bpy に依存しない純 numpy 実装なので、Blender 外でも単体テスト・検証ができる。

  注入部位(肘静脈) → 上大静脈 → 右心 → 肺(3槽) → 左心 → 大動脈 → 各臓器(2槽+間質) → 静脈 → 右心 …(再循環)

* 各コンパートメントは完全混合槽。臓器は「毛細血管槽(間質と交換)」+「静脈槽」の2槽直列。
* 造影剤は細胞外液性: 血漿 ↔ 間質(EES) を透過係数 PS で交換。腎で GFR 分が排泄。
* 線形時不変系として行列指数で厳密離散化 → 300 s を 0.25 s 刻みで数 ms〜十数 ms。
  （スライダー操作に追従できる速度）

単位: 体積 mL, 流量 mL/s, 濃度 mg/mL（CT: ヨード mgI/mL, MRI: mmol/L = µmol/mL）, 時間 s

※ 教育・可視化用の近似モデルであり、臨床判断に用いてはならない。
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
import numpy as np

# --------------------------------------------------------------------------------------
# 入力パラメータ
# --------------------------------------------------------------------------------------


@dataclass
class Patient:
    weight_kg: float = 65.0
    height_cm: float = 165.0
    sex: str = "M"                 # "M" / "F"
    cardiac_index: float = 3.0     # L/min/m^2（心係数）。心拍出量 = CI × BSA
    egfr: float = 90.0             # mL/min/1.73m^2
    hematocrit: float = 0.42

    def bsa(self) -> float:
        """体表面積 (DuBois)"""
        return 0.007184 * self.weight_kg ** 0.425 * self.height_cm ** 0.725

    def cardiac_output(self) -> float:
        """心拍出量 mL/s"""
        return self.cardiac_index * self.bsa() * 1000.0 / 60.0

    def blood_volume(self) -> float:
        """循環血液量 mL (Nadler)"""
        h = self.height_cm / 100.0
        if self.sex.upper().startswith("F"):
            bv = 0.3561 * h ** 3 + 0.03308 * self.weight_kg + 0.1833
        else:
            bv = 0.3669 * h ** 3 + 0.03219 * self.weight_kg + 0.6041
        return bv * 1000.0

    def gfr(self) -> float:
        """GFR mL/s（体表面積補正を外したもの）"""
        return self.egfr * self.bsa() / 1.73 / 60.0


@dataclass
class Injection:
    """インジェクター設定。注入速度・注入量・注入時間は V = R × T で連動する。"""
    concentration: float = 350.0   # mgI/mL（CT）/ mmol/mL（MRI: 例 0.5, 1.0, 0.25）
    rate: float = 3.5              # mL/s
    volume: float = 100.0          # mL
    flush_volume: float = 30.0     # 生食後押し mL（0 で無し）
    flush_rate: float | None = None  # None なら造影剤と同速度
    start: float = 0.0             # 注入開始時刻 s

    @property
    def duration(self) -> float:
        return self.volume / max(self.rate, 1e-6)

    @property
    def flush_duration(self) -> float:
        fr = self.flush_rate or self.rate
        return self.flush_volume / max(fr, 1e-6)

    def profiles(self, t: np.ndarray):
        """時刻配列 t に対する (造影剤注入速度, 総注入速度[造影剤+生食]) mL/s"""
        t0 = self.start
        t1 = t0 + self.duration
        t2 = t1 + self.flush_duration
        rc = np.where((t >= t0) & (t < t1), self.rate, 0.0)
        rs = np.where((t >= t1) & (t < t2), self.flush_rate or self.rate, 0.0)
        return rc, rc + rs

    # ---- 臨床でよく見る指標 ----
    def total_dose(self) -> float:
        """総ヨード量 g（CT）／総 Gd 量 mmol（MRI）"""
        return self.concentration * self.volume / (1000.0 if self.concentration > 5 else 1.0)

    def delivery_rate(self) -> float:
        """ヨード送達速度 IDR gI/s（CT）"""
        return self.concentration * self.rate / 1000.0


# --------------------------------------------------------------------------------------
# 生理パラメータ（成人 70 kg 相当の既定値。体格で自動スケール）
# --------------------------------------------------------------------------------------
# flow: 心拍出量に対する割合 / vol: 循環血液量に対する割合 / E: 初回通過抽出率
# ees: 間質容積 L（70 kg 基準）/ fb, fe: 組織ボクセル中の血液・間質の体積分率
# hu0: 造影前 CT 値 / t1: 造影前 T1 (s, 1.5T) / ret: 静脈還流先
ORGANS = {
    #              flow   vol    E     ees   fb    fe    hu0  t1    ret
    "brain":      (0.12, 0.022, 0.00, 0.00, 0.04, 0.00, 35, 1.10, "svc"),
    "myocardium": (0.04, 0.008, 0.40, 0.05, 0.10, 0.20, 40, 1.03, "rh"),
    "upper_ext":  (0.06, 0.060, 0.30, 1.20, 0.03, 0.12, 50, 0.87, "svc"),
    "splanchnic": (0.21, 0.070, 0.40, 1.00, 0.30, 0.20, 45, 1.06, "portal"),
    "kidney":     (0.20, 0.022, 0.25, 0.15, 0.30, 0.15, 30, 0.97, "ivc_supra"),
    "lower_ext":  (0.14, 0.180, 0.30, 3.50, 0.03, 0.12, 50, 0.87, "ivc_infra"),
    "rest":       (0.17, 0.180, 0.30, 4.50, 0.03, 0.15, 40, 0.90, "split"),
    "liver":      (0.06, 0.060, 0.90, 0.50, 0.25, 0.20, 55, 0.58, "ivc_supra"),  # flow は肝動脈分
}
# 中心循環系（血液量割合）
CENTRAL = {"inj": 0.0, "svc": 0.012, "ivc_infra": 0.03, "ivc_supra": 0.02,
           "rh": 0.03, "lung": 0.10, "lh": 0.03, "portal": 0.01}
REST_TO_SVC = 0.35        # rest(顔面・体幹)の還流のうち上大静脈系(奇静脈等)へ行く割合
ARM_VEIN_FLOW = 1.5       # 注入側上肢の静脈流量 mL/s
ARM_VEIN_VOLUME = 18.0    # 肘静脈〜上大静脈の死腔 mL

# CT: ヨード 1 mg/mL あたりの CT 値上昇 [HU]（管電圧依存。おおよその値）
HU_PER_MGI = {70: 46.0, 80: 40.0, 100: 31.0, 120: 25.0, 140: 22.0}

# MRI: 緩和能 r1 [L/mmol/s]（血漿中のおおよその値）と造影前 T1 の磁場補正
MRI_AGENTS = {
    # name:       (r1@1.5T, r1@3T, 標準濃度 mmol/mL, 標準用量 mmol/kg, 肝細胞取り込み)
    "gadobutrol": (5.2, 5.0, 1.0, 0.1, False),
    "gadoterate": (3.6, 3.5, 0.5, 0.1, False),
    "gadoxetate": (6.9, 6.2, 0.25, 0.025, True),   # EOB 系（肝細胞相）
}
BLOOD_T1 = {1.5: 1.48, 3.0: 1.65}
TISSUE_T1_SCALE = {1.5: 1.0, 3.0: 1.35}


# --------------------------------------------------------------------------------------
# 数値ユーティリティ
# --------------------------------------------------------------------------------------

def expm(a: np.ndarray) -> np.ndarray:
    """行列指数（スケーリング&スクエアリング + Taylor 18 次）。scipy 非依存。"""
    norm = np.linalg.norm(a, ord=np.inf)
    s = max(0, int(math.ceil(math.log2(norm))) + 1) if norm > 0.5 else 0
    a_s = a / (2 ** s)
    n = a.shape[0]
    result = np.eye(n)
    term = np.eye(n)
    for k in range(1, 18):
        term = term @ a_s / k
        result = result + term
    for _ in range(s):
        result = result @ result
    return result


def shift(curve: np.ndarray, t: np.ndarray, delay: float) -> np.ndarray:
    """曲線を delay 秒だけ遅らせる（負なら早める）。範囲外は端値で延長。"""
    if abs(delay) < 1e-9:
        return curve.copy()
    return np.interp(t - delay, t, curve, left=curve[0], right=curve[-1])


# --------------------------------------------------------------------------------------
# 本体
# --------------------------------------------------------------------------------------

@dataclass
class PKResult:
    t: np.ndarray
    curves: dict            # 名前 → 血中濃度 (mg/mL) 時系列
    tissue: dict            # 臓器名 → 組織濃度（ボクセル平均, mg/mL）
    info: dict = field(default_factory=dict)


class PKModel:
    """全身循環モデル。simulate() は数 ms〜十数 ms で終わる。"""

    def __init__(self, patient: Patient, hepatocyte_uptake: bool = False):
        self.p = patient
        self.hep = hepatocyte_uptake
        self._build()

    # ---- 状態ベクトルと係数行列を組み立てる ----
    def _build(self):
        p = self.p
        co = p.cardiac_output()
        bv = p.blood_volume()
        hct = p.hematocrit
        wscale = p.weight_kg / 70.0
        names: list[str] = []
        vols: list[float] = []

        def add(name, v):
            names.append(name)
            vols.append(v)
            return len(names) - 1

        # 体積割合の正規化（合計 1）
        vsum = sum(CENTRAL.values()) + sum(o[1] for o in ORGANS.values())
        vf = 1.0 / vsum

        idx = {}
        idx["svc"] = add("svc", CENTRAL["svc"] * vf * bv)
        idx["ivc_infra"] = add("ivc_infra", CENTRAL["ivc_infra"] * vf * bv)
        idx["ivc_supra"] = add("ivc_supra", CENTRAL["ivc_supra"] * vf * bv)
        idx["rh"] = add("rh", CENTRAL["rh"] * vf * bv)
        for k in range(3):
            idx[f"lung{k}"] = add(f"lung{k}", CENTRAL["lung"] * vf * bv / 3)
        idx["lh"] = add("lh", CENTRAL["lh"] * vf * bv)
        idx["portal"] = add("portal", CENTRAL["portal"] * vf * bv)
        for org, (ff, vfrac, E, ees, *_rest) in ORGANS.items():
            v = vfrac * vf * bv
            idx[f"{org}_c"] = add(f"{org}_c", 0.4 * v)       # 毛細血管槽
            idx[f"{org}_v"] = add(f"{org}_v", 0.6 * v)       # 静脈槽
        n_blood = len(names)
        for org, (ff, vfrac, E, ees, *_rest) in ORGANS.items():
            if ees > 0:
                idx[f"{org}_e"] = add(f"{org}_e", ees * 1000.0 * wscale)
        if self.hep:
            idx["hepatocyte"] = add("hepatocyte", 1000.0 * wscale)
        idx["urine"] = add("urine", 1.0)
        n = len(names)
        V = np.array(vols)

        # 流量
        Q = {org: o[0] * co for org, o in ORGANS.items()}
        q_liver = Q["liver"] + Q["splanchnic"]          # 肝の総流入（肝動脈 + 門脈）
        q_rest_svc = Q["rest"] * REST_TO_SVC
        q_rest_ivc = Q["rest"] - q_rest_svc
        q_svc = Q["brain"] + Q["upper_ext"] + q_rest_svc
        q_ivc_infra = Q["lower_ext"] + q_rest_ivc
        q_ivc_supra = q_ivc_infra + Q["kidney"] + q_liver
        self.flows = dict(Q, co=co, svc=q_svc, ivc_infra=q_ivc_infra,
                          ivc_supra=q_ivc_supra, portal=Q["splanchnic"], liver_total=q_liver)

        # 物質収支: V_i dC_i/dt = Σ Q_ji C_j − Q_i C_i − 交換 − 排泄
        # A は「濃度」に対する係数行列（dC/dt = A C + b J）
        A = np.zeros((n, n))

        def flow(src, dst, q):
            i, j = idx[src], idx[dst]
            A[j, i] += q / V[j]
            A[i, i] -= q / V[i]

        flow("svc", "rh", q_svc)
        flow("ivc_infra", "ivc_supra", q_ivc_infra)
        flow("ivc_supra", "rh", q_ivc_supra)
        flow("rh", "lung0", co)
        flow("lung0", "lung1", co)
        flow("lung1", "lung2", co)
        flow("lung2", "lh", co)
        # 左心 → 各臓器
        for org in ORGANS:
            flow("lh", f"{org}_c", Q[org])
        # 門脈 → 肝
        flow("splanchnic_v", "portal", Q["splanchnic"])
        flow("portal", "liver_c", Q["splanchnic"])
        # 臓器内（毛細血管槽 → 静脈槽）
        for org in ORGANS:
            q = q_liver if org == "liver" else Q[org]
            flow(f"{org}_c", f"{org}_v", q)
        # 静脈還流
        flow("brain_v", "svc", Q["brain"])
        flow("upper_ext_v", "svc", Q["upper_ext"])
        flow("myocardium_v", "rh", Q["myocardium"])
        flow("kidney_v", "ivc_supra", Q["kidney"])
        flow("liver_v", "ivc_supra", q_liver)
        flow("lower_ext_v", "ivc_infra", Q["lower_ext"])
        # rest は SVC 系と IVC 系に分配
        i_rv = idx["rest_v"]
        A[idx["svc"], i_rv] += q_rest_svc / V[idx["svc"]]
        A[idx["ivc_infra"], i_rv] += q_rest_ivc / V[idx["ivc_infra"]]
        A[i_rv, i_rv] -= Q["rest"] / V[i_rv]

        # 血漿 ↔ 間質 交換（PS = −Q ln(1−E)）。血中濃度→血漿濃度は /(1−Hct)
        for org, (ff, vfrac, E, ees, *_r) in ORGANS.items():
            if ees <= 0 or E <= 0:
                continue
            q = q_liver if org == "liver" else Q[org]
            ps = -q * math.log(1.0 - min(E, 0.98))
            c, e = idx[f"{org}_c"], idx[f"{org}_e"]
            A[c, c] -= ps / (1.0 - hct) / V[c]
            A[c, e] += ps / V[c]
            A[e, c] += ps / (1.0 - hct) / V[e]
            A[e, e] -= ps / V[e]
        # 腎排泄（GFR × 血漿濃度）→ 尿
        kc = idx["kidney_c"]
        gfr = p.gfr()
        A[kc, kc] -= gfr / (1.0 - hct) / V[kc]
        A[idx["urine"], kc] += gfr / (1.0 - hct) / V[idx["urine"]]
        # 肝細胞取り込み（EOB 系 MRI 造影剤）
        if self.hep:
            le, h = idx["liver_e"], idx["hepatocyte"]
            k_up = 2.0 * wscale        # mL/s（OATP 取り込みクリアランス・概算。HBP で肝 >> 血管 となるよう調整）
            k_bile = 1.0 / 3600.0      # 1/s（胆汁排泄）
            A[le, le] -= k_up / V[le]
            A[h, le] += k_up / V[h]
            A[h, h] -= k_bile

        self.A = A
        self.V = V
        self.idx = idx
        self.names = names
        self.n_blood = n_blood

    # ---- シミュレーション ----
    def simulate(self, inj: Injection, t_max: float = 300.0, dt: float = 0.25,
                 arm_transit: float | None = None) -> PKResult:
        t = np.arange(0.0, t_max + 1e-9, dt)
        nt = len(t)
        rc, rtot = inj.profiles(t)

        # (1) 注入経路（肘静脈→SVC）: 流量が注入速度で変わる時変 2 槽。陽解法で積分。
        v_arm = ARM_VEIN_VOLUME if arm_transit is None else max(
            2.0, arm_transit * (ARM_VEIN_FLOW + inj.rate))
        c1 = c2 = 0.0
        sub = 4
        h = dt / sub
        inj_out = np.zeros(nt)       # 経路出口の濃度
        flux = np.zeros(nt)          # SVC へ流入するヨード量 mg/s
        for k in range(nt):
            q = ARM_VEIN_FLOW + rtot[k]
            m_in = inj.concentration * rc[k]
            for _ in range(sub):
                d1 = (m_in - q * c1) / (v_arm / 2)
                d2 = q * (c1 - c2) / (v_arm / 2)
                c1 += h * d1
                c2 += h * d2
            inj_out[k] = c2
            flux[k] = q * c2

        # (2) 全身系: x_{k+1} = Φ x_k + Γ J_k（拡大行列の指数で厳密離散化）
        n = self.A.shape[0]
        b = np.zeros(n)
        b[self.idx["svc"]] = 1.0 / self.V[self.idx["svc"]]
        M = np.zeros((n + 1, n + 1))
        M[:n, :n] = self.A * dt
        M[:n, n] = b * dt
        E = expm(M)
        Phi, Gam = E[:n, :n], E[:n, n]
        X = np.zeros((nt, n))
        x = np.zeros(n)
        for k in range(nt - 1):
            x = Phi @ x + Gam * flux[k]
            X[k + 1] = x

        ix = self.idx
        curves = {
            "inj_path": inj_out,
            "svc": X[:, ix["svc"]],
            "ivc_infra": X[:, ix["ivc_infra"]],
            "ivc_supra": X[:, ix["ivc_supra"]],
            "rh": X[:, ix["rh"]],
            "lung_out": X[:, ix["lung2"]],
            "arterial": X[:, ix["lh"]],
            "portal": X[:, ix["portal"]],
        }
        for org in ORGANS:
            curves[f"{org}_v"] = X[:, ix[f"{org}_v"]]
            curves[f"{org}_c"] = X[:, ix[f"{org}_c"]]

        # 組織（ボクセル平均）濃度 = fb × 血中 + fe × 間質 (+ 肝細胞)
        tissue = {}
        for org, (ff, vfrac, E, ees, fb, fe, *_r) in ORGANS.items():
            cb = 0.4 * X[:, ix[f"{org}_c"]] + 0.6 * X[:, ix[f"{org}_v"]]
            ce = X[:, ix[f"{org}_e"]] if f"{org}_e" in ix else 0.0
            tissue[org] = fb * cb + fe * ce
        if self.hep:
            tissue["liver"] = tissue["liver"] + 0.7 * X[:, ix["hepatocyte"]]

        info = {
            "cardiac_output_L_min": self.p.cardiac_output() * 0.06,
            "blood_volume_L": self.p.blood_volume() / 1000.0,
            "urine_mg": float(X[-1, ix["urine"]] * self.V[ix["urine"]]),
            "flux": flux,
            "inj_rate": rtot,
        }
        return PKResult(t=t, curves=curves, tissue=tissue, info=info)


# --------------------------------------------------------------------------------------
# モダリティ変換
# --------------------------------------------------------------------------------------

def ct_delta_hu(conc_mg_ml: np.ndarray, kvp: int = 120) -> np.ndarray:
    """ヨード濃度 → CT 値上昇 ΔHU"""
    k = HU_PER_MGI.get(int(kvp), 26.0)
    return conc_mg_ml * k


def spgr_signal(t1: np.ndarray, tr: float, flip_deg: float) -> np.ndarray:
    """スポイルド GRE の定常信号（M0=1, T2* 無視）"""
    a = math.radians(flip_deg)
    e1 = np.exp(-tr / np.maximum(t1, 1e-4))
    return math.sin(a) * (1 - e1) / (1 - math.cos(a) * e1)


def mri_relative_signal(conc_mmol_l: np.ndarray, t1_0: float, r1: float,
                        tr: float = 0.004, flip_deg: float = 15.0) -> tuple[np.ndarray, float]:
    """Gd 濃度 → (信号, 造影前信号)。T1 短縮: 1/T1 = 1/T1_0 + r1·C"""
    r1_total = 1.0 / t1_0 + r1 * conc_mmol_l
    s = spgr_signal(1.0 / r1_total, tr, flip_deg)
    s0 = float(spgr_signal(np.array([t1_0]), tr, flip_deg)[0])
    return s, s0


def summarize(res: PKResult, kvp: int = 120) -> dict:
    """代表点のピーク値・到達時間（UI 表示用）"""
    out = {}
    t = res.t
    for key, label in (("arterial", "大動脈"), ("portal", "門脈")):
        hu = ct_delta_hu(res.curves[key], kvp)
        k = int(np.argmax(hu))
        thr = np.nonzero(hu > 100.0)[0]
        out[label] = dict(peak=float(hu[k]), t_peak=float(t[k]),
                          t_100=float(t[thr[0]]) if len(thr) else None)
    for org, label in (("liver", "肝実質"), ("kidney", "腎"), ("splanchnic", "脾・腸管")):
        hu = ct_delta_hu(res.tissue[org], kvp)
        k = int(np.argmax(hu))
        out[label] = dict(peak=float(hu[k]), t_peak=float(t[k]), t_100=None)
    return out


if __name__ == "__main__":
    import time
    pt = Patient()
    m = PKModel(pt)
    inj = Injection(concentration=350, rate=3.5, volume=100)
    t0 = time.perf_counter()
    r = m.simulate(inj)
    print(f"simulate: {1000 * (time.perf_counter() - t0):.1f} ms, CO={pt.cardiac_output() * 0.06:.2f} L/min")
    for k, v in summarize(r).items():
        print(k, v)
