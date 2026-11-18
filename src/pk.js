// pk.js ― 造影剤の全身薬物動態（PBPK）モデル。Blender 版 pk_model.py の移植（数値は同一になるよう照合済み）
// 肘静脈 → 上大静脈 → 右心 → 肺(3槽) → 左心 → 各臓器(2槽+間質) → 静脈 → 右心 …(再循環)
// 単位: mL, mL/s, mg/mL（CT: mgI/mL, MRI: mmol/mL）, s
// ※ 教育・可視化用の近似モデルであり、臨床判断に用いてはならない。

export class Patient {
  constructor(o = {}) {
    this.weight_kg = o.weight_kg ?? 65; this.height_cm = o.height_cm ?? 165; this.sex = o.sex ?? 'M';
    this.cardiac_index = o.cardiac_index ?? 3.0; this.egfr = o.egfr ?? 90; this.hematocrit = o.hematocrit ?? 0.42;
  }
  bsa() { return 0.007184 * this.weight_kg ** 0.425 * this.height_cm ** 0.725; }
  cardiacOutput() { return this.cardiac_index * this.bsa() * 1000 / 60; }
  bloodVolume() {
    const h = this.height_cm / 100;
    const bv = this.sex === 'F' ? 0.3561 * h ** 3 + 0.03308 * this.weight_kg + 0.1833
                                : 0.3669 * h ** 3 + 0.03219 * this.weight_kg + 0.6041;
    return bv * 1000;
  }
  gfr() { return this.egfr * this.bsa() / 1.73 / 60; }
}

export class Injection {
  constructor(concentration = 350, rate = 3.5, volume = 100, flush_volume = 30, start = 0, flush_rate = null) {
    Object.assign(this, { concentration, rate, volume, flush_volume, start, flush_rate });
  }
  get duration() { return this.volume / Math.max(this.rate, 1e-6); }
  get flushDuration() { return this.flush_volume / Math.max(this.flush_rate || this.rate, 1e-6); }
  profiles(t) {
    const t0 = this.start, t1 = t0 + this.duration, t2 = t1 + this.flushDuration;
    const rc = new Float64Array(t.length), rt = new Float64Array(t.length);
    const fr = this.flush_rate || this.rate;
    for (let k = 0; k < t.length; k++) {
      const c = (t[k] >= t0 && t[k] < t1) ? this.rate : 0;
      const s = (t[k] >= t1 && t[k] < t2) ? fr : 0;
      rc[k] = c; rt[k] = c + s;
    }
    return [rc, rt];
  }
}

// flow, vol, E, ees, fb, fe, hu0, t1(1.5T), ret
export const ORGANS = {
  brain:      [0.12, 0.022, 0.00, 0.00, 0.04, 0.00, 35, 1.10],
  myocardium: [0.04, 0.008, 0.40, 0.05, 0.10, 0.20, 40, 1.03],
  upper_ext:  [0.06, 0.060, 0.30, 1.20, 0.03, 0.12, 50, 0.87],
  splanchnic: [0.21, 0.070, 0.40, 1.00, 0.30, 0.20, 45, 1.06],
  kidney:     [0.20, 0.022, 0.25, 0.15, 0.30, 0.15, 30, 0.97],
  lower_ext:  [0.14, 0.180, 0.30, 3.50, 0.03, 0.12, 50, 0.87],
  rest:       [0.17, 0.180, 0.30, 4.50, 0.03, 0.15, 40, 0.90],
  liver:      [0.06, 0.060, 0.90, 0.50, 0.25, 0.20, 55, 0.58],
};
const ORGAN_KEYS = Object.keys(ORGANS);
const CENTRAL = { inj: 0, svc: 0.012, ivc_infra: 0.03, ivc_supra: 0.02, ra: 0.015, rv: 0.015, lung: 0.10, la: 0.015, lv: 0.015, portal: 0.01 };
const REST_TO_SVC = 0.35, ARM_VEIN_FLOW = 1.5, ARM_VEIN_VOLUME = 18.0;
export const HU_PER_MGI = { 70: 46, 80: 40, 100: 31, 120: 25, 140: 22 };
export const MRI_AGENTS = {
  gadobutrol: { r15: 5.2, r3: 5.0, conc: 1.0, dose: 0.1, hep: false, jp: 'ガドブトロール 1.0 M' },
  gadoterate: { r15: 3.6, r3: 3.5, conc: 0.5, dose: 0.1, hep: false, jp: 'ガドテル酸 0.5 M' },
  gadoxetate: { r15: 6.9, r3: 6.2, conc: 0.25, dose: 0.025, hep: true, jp: 'ガドキセト酸（EOB）0.25 M' },
};
export const BLOOD_T1 = { 1.5: 1.48, 3: 1.65 };
export const TISSUE_T1_SCALE = { 1.5: 1.0, 3: 1.35 };

// ---------------- 行列ユーティリティ（行優先 Float64Array） ----------------
function matmul(A, B, n) {
  const C = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) {
    const a = A[i * n + k]; if (a === 0) continue;
    const bo = k * n, co = i * n;
    for (let j = 0; j < n; j++) C[co + j] += a * B[bo + j];
  }
  return C;
}
export function expm(A, n) {
  let norm = 0;
  for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) s += Math.abs(A[i * n + j]); norm = Math.max(norm, s); }
  const s = norm > 0.5 ? Math.max(0, Math.ceil(Math.log2(norm)) + 1) : 0;
  const As = A.map(v => v / 2 ** s);
  let result = new Float64Array(n * n), term = new Float64Array(n * n);
  for (let i = 0; i < n; i++) { result[i * n + i] = 1; term[i * n + i] = 1; }
  for (let k = 1; k < 18; k++) {
    term = matmul(term, As, n);
    for (let i = 0; i < n * n; i++) { term[i] /= k; result[i] += term[i]; }
  }
  for (let i = 0; i < s; i++) result = matmul(result, result, n);
  return result;
}

// 曲線を delay 秒遅らせる（負なら早める）。範囲外は端値（np.interp と同じ）
export function shift(curve, t, delay) {
  const n = t.length, out = new Float64Array(n);
  if (Math.abs(delay) < 1e-9) { out.set(curve); return out; }
  const off = -delay / (t[1] - t[0]), m = Math.floor(off), f = off - m, g = 1 - f;
  const c0 = curve[0], cN = curve[n - 1];
  for (let k = 0; k < n; k++) {
    const i = k + m;
    if (i < 0) out[k] = (i === -1 && f > 0) ? c0 : c0;
    else if (i >= n - 1) out[k] = cN;
    else out[k] = curve[i] * g + curve[i + 1] * f;
  }
  return out;
}
export function arange(t_max, dt) {
  const n = Math.floor(t_max / dt + 1e-9) + 1, t = new Float64Array(n);
  for (let k = 0; k < n; k++) t[k] = k * dt;
  return t;
}

export class PKModel {
  constructor(patient, hepatocyte = false) { this.p = patient; this.hep = hepatocyte; this._build(); }
  _build() {
    const p = this.p, co = p.cardiacOutput(), bv = p.bloodVolume(), hct = p.hematocrit, ws = p.weight_kg / 70;
    const names = [], V = [], idx = {};
    const add = (nm, v) => { idx[nm] = names.length; names.push(nm); V.push(v); };
    let vsum = 0; for (const k in CENTRAL) vsum += CENTRAL[k]; for (const k of ORGAN_KEYS) vsum += ORGANS[k][1];
    const vf = 1 / vsum;
    add('svc', CENTRAL.svc * vf * bv); add('ivc_infra', CENTRAL.ivc_infra * vf * bv); add('ivc_supra', CENTRAL.ivc_supra * vf * bv);
    add('ra', CENTRAL.ra * vf * bv); add('rv', CENTRAL.rv * vf * bv);
    for (let k = 0; k < 3; k++) add('lung' + k, CENTRAL.lung * vf * bv / 3);
    add('la', CENTRAL.la * vf * bv); add('lv', CENTRAL.lv * vf * bv); add('portal', CENTRAL.portal * vf * bv);
    for (const o of ORGAN_KEYS) { const v = ORGANS[o][1] * vf * bv; add(o + '_c', 0.4 * v); add(o + '_v', 0.6 * v); }
    for (const o of ORGAN_KEYS) if (ORGANS[o][3] > 0) add(o + '_e', ORGANS[o][3] * 1000 * ws);
    if (this.hep) add('hepatocyte', 1000 * ws);
    add('urine', 1.0);
    const n = names.length, A = new Float64Array(n * n);
    const Q = {}; for (const o of ORGAN_KEYS) Q[o] = ORGANS[o][0] * co;
    const qLiver = Q.liver + Q.splanchnic, qRestSvc = Q.rest * REST_TO_SVC, qRestIvc = Q.rest - qRestSvc;
    const qSvc = Q.brain + Q.upper_ext + qRestSvc, qIvcInfra = Q.lower_ext + qRestIvc;
    const qIvcSupra = qIvcInfra + Q.kidney + qLiver;
    this.flows = Object.assign({}, Q, { co, svc: qSvc, ivc_infra: qIvcInfra, ivc_supra: qIvcSupra, portal: Q.splanchnic, liver_total: qLiver });
    const flow = (s, d, q) => { const i = idx[s], j = idx[d]; A[j * n + i] += q / V[j]; A[i * n + i] -= q / V[i]; };
    flow('svc', 'ra', qSvc); flow('ivc_infra', 'ivc_supra', qIvcInfra); flow('ivc_supra', 'ra', qIvcSupra);
    flow('ra', 'rv', co); flow('rv', 'lung0', co); flow('lung0', 'lung1', co); flow('lung1', 'lung2', co); flow('lung2', 'la', co);
    flow('la', 'lv', co);
    for (const o of ORGAN_KEYS) flow('lv', o + '_c', Q[o]);
    flow('splanchnic_v', 'portal', Q.splanchnic); flow('portal', 'liver_c', Q.splanchnic);
    for (const o of ORGAN_KEYS) flow(o + '_c', o + '_v', o === 'liver' ? qLiver : Q[o]);
    flow('brain_v', 'svc', Q.brain); flow('upper_ext_v', 'svc', Q.upper_ext); flow('myocardium_v', 'ra', Q.myocardium);
    flow('kidney_v', 'ivc_supra', Q.kidney); flow('liver_v', 'ivc_supra', qLiver); flow('lower_ext_v', 'ivc_infra', Q.lower_ext);
    const irv = idx.rest_v;
    A[idx.svc * n + irv] += qRestSvc / V[idx.svc]; A[idx.ivc_infra * n + irv] += qRestIvc / V[idx.ivc_infra]; A[irv * n + irv] -= Q.rest / V[irv];
    for (const o of ORGAN_KEYS) {
      const [, , E, ees] = ORGANS[o]; if (ees <= 0 || E <= 0) continue;
      const q = o === 'liver' ? qLiver : Q[o], ps = -q * Math.log(1 - Math.min(E, 0.98));
      const c = idx[o + '_c'], e = idx[o + '_e'];
      A[c * n + c] -= ps / (1 - hct) / V[c]; A[c * n + e] += ps / V[c];
      A[e * n + c] += ps / (1 - hct) / V[e]; A[e * n + e] -= ps / V[e];
    }
    const kc = idx.kidney_c, gfr = p.gfr();
    A[kc * n + kc] -= gfr / (1 - hct) / V[kc]; A[idx.urine * n + kc] += gfr / (1 - hct) / V[idx.urine];
    if (this.hep) {
      const le = idx.liver_e, h = idx.hepatocyte, kup = 2.0 * ws, kb = 1 / 3600;
      A[le * n + le] -= kup / V[le]; A[h * n + le] += kup / V[h]; A[h * n + h] -= kb;
    }
    Object.assign(this, { A, V, idx, names, n });
  }

  simulate(inj, t_max = 300, dt = 0.5, arm_transit = null) {
    const t = arange(t_max, dt), nt = t.length;
    const [rc, rtot] = inj.profiles(t);
    const vArm = arm_transit == null ? ARM_VEIN_VOLUME : Math.max(2, arm_transit * (ARM_VEIN_FLOW + inj.rate));
    let c1 = 0, c2 = 0; const sub = 4, h = dt / sub;
    const injOut = new Float64Array(nt), flux = new Float64Array(nt);
    for (let k = 0; k < nt; k++) {
      const q = ARM_VEIN_FLOW + rtot[k], mIn = inj.concentration * rc[k];
      for (let s = 0; s < sub; s++) {
        const d1 = (mIn - q * c1) / (vArm / 2), d2 = q * (c1 - c2) / (vArm / 2);
        c1 += h * d1; c2 += h * d2;
      }
      injOut[k] = c2; flux[k] = q * c2;
    }
    const n = this.n, m = n + 1, M = new Float64Array(m * m);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) M[i * m + j] = this.A[i * n + j] * dt;
    M[this.idx.svc * m + n] = dt / this.V[this.idx.svc];
    const E = expm(M, m);
    const X = []; let x = new Float64Array(n); X.push(x);
    for (let k = 0; k < nt - 1; k++) {
      const y = new Float64Array(n);
      for (let i = 0; i < n; i++) { let s = E[i * m + n] * flux[k]; const ro = i * m; for (let j = 0; j < n; j++) s += E[ro + j] * x[j]; y[i] = s; }
      x = y; X.push(x);
    }
    const col = nm => { const i = this.idx[nm], a = new Float64Array(nt); for (let k = 0; k < nt; k++) a[k] = X[k][i]; return a; };
    const curves = { inj_path: injOut, svc: col('svc'), ivc_infra: col('ivc_infra'), ivc_supra: col('ivc_supra'),
                     ra: col('ra'), rv: col('rv'), la: col('la'), lv: col('lv'),
                     lung_out: col('lung2'), arterial: col('lv'), portal: col('portal') };
    curves.rh = curves.rv; curves.lh = curves.lv;      // 肺動脈は右室から、大動脈は左室から
    for (const o of ORGAN_KEYS) { curves[o + '_v'] = col(o + '_v'); curves[o + '_c'] = col(o + '_c'); }
    const tissue = {};
    for (const o of ORGAN_KEYS) {
      const [, , , , fb, fe] = ORGANS[o], cc = curves[o + '_c'], cv = curves[o + '_v'];
      const ce = (o + '_e') in this.idx ? col(o + '_e') : null, a = new Float64Array(nt);
      for (let k = 0; k < nt; k++) a[k] = fb * (0.4 * cc[k] + 0.6 * cv[k]) + (ce ? fe * ce[k] : 0);
      tissue[o] = a;
    }
    if (this.hep) { const hc = col('hepatocyte'); for (let k = 0; k < nt; k++) tissue.liver[k] += 0.7 * hc[k]; }
    return { t, curves, tissue, info: { flux, inj_rate: rtot } };
  }
}

export function ctDeltaHU(c, kvp = 120) { return c * (HU_PER_MGI[kvp] ?? 25); }
function spgr(t1, tr, fa) { const a = fa * Math.PI / 180, e1 = Math.exp(-tr / Math.max(t1, 1e-4)); return Math.sin(a) * (1 - e1) / (1 - Math.cos(a) * e1); }
export function mriSignal(c_mmolL, t1_0, r1, tr = 0.004, fa = 15) {
  return [spgr(1 / (1 / t1_0 + r1 * c_mmolL), tr, fa), spgr(t1_0, tr, fa)];
}
