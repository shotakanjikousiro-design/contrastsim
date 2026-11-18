// network.js ― 血管ネットワーク上の造影剤輸送。Blender 版 network.py の移植
//  分配系（動脈・肺動脈）: 根元の濃度曲線を 経路長÷流速 だけ遅らせて配る
//  収集系（静脈・肺静脈・門脈）: 支流と灌流領域からの流入を流量で重み付け混合
//  選択的動注: 先端濃度 = C0·R/(R+Q)。R>Q なら親血管へ逆流
import { shift, arange, ORGANS, HU_PER_MGI, BLOOD_T1, TISSUE_T1_SCALE, mriSignal } from './pk.js';

const DIST = new Set(['A', 'PA', 'POB']);
const COLL = new Set(['V', 'PV', 'PO']);
export const KIND_CODE = { A: 0, V: 1, PA: 2, PV: 3, PO: 4, POB: 4, H_R: 5, H_L: 6 };
const BLOOD_HU0 = 40;

function arclen(xyz) {
  const n = xyz.length / 3, s = new Float64Array(n);
  for (let i = 1; i < n; i++) {
    const dx = xyz[3 * i] - xyz[3 * i - 3], dy = xyz[3 * i + 1] - xyz[3 * i - 2], dz = xyz[3 * i + 2] - xyz[3 * i - 1];
    s[i] = s[i - 1] + Math.hypot(dx, dy, dz);
  }
  return s;
}
export function nearestOnPolyline(xyz, s, q) {
  const n = xyz.length / 3; let best = [0, [xyz[0], xyz[1], xyz[2]], Infinity];
  for (let i = 0; i < n - 1; i++) {
    const ax = xyz[3 * i], ay = xyz[3 * i + 1], az = xyz[3 * i + 2];
    const bx = xyz[3 * i + 3] - ax, by = xyz[3 * i + 4] - ay, bz = xyz[3 * i + 5] - az;
    const l2 = Math.max(bx * bx + by * by + bz * bz, 1e-12);
    let t = ((q[0] - ax) * bx + (q[1] - ay) * by + (q[2] - az) * bz) / l2; t = Math.min(1, Math.max(0, t));
    const px = ax + bx * t, py = ay + by * t, pz = az + bz * t;
    const d = Math.hypot(px - q[0], py - q[1], pz - q[2]);
    if (d < best[2]) best = [s[i] + t * Math.sqrt(l2), [px, py, pz], d];
  }
  return best;
}
function pointAt(xyz, s, sq) {
  const n = s.length;
  if (sq <= 0) return [xyz[0], xyz[1], xyz[2]];
  if (sq >= s[n - 1]) return [xyz[3 * n - 3], xyz[3 * n - 2], xyz[3 * n - 1]];
  let i = 0; while (i < n - 2 && s[i + 1] < sq) i++;
  const f = (sq - s[i]) / Math.max(s[i + 1] - s[i], 1e-12);
  return [0, 1, 2].map(k => xyz[3 * i + k] * (1 - f) + xyz[3 * i + 3 + k] * f);
}
function slicePolyline(xyz, s, s0, s1) {
  const lo = Math.min(s0, s1), hi = Math.max(s0, s1), pts = [pointAt(xyz, s, lo)];
  for (let i = 0; i < s.length; i++) if (s[i] > lo && s[i] < hi) pts.push([xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]]);
  pts.push(pointAt(xyz, s, hi));
  return s0 <= s1 ? pts : pts.reverse();
}
const zeros = n => new Float64Array(n);
const mean = a => { let s = 0; for (const v of a) s += v; return s / a.length; };

export class Network {
  constructor(data) {
    this.meta = data.meta;
    const M = data.meta;
    this.TERR = M.territories; this.TISSUES = M.tissues;
    this.segs = new Map();
    for (const d of data.segments) {
      const n = d.pts.length; let xyz = new Float64Array(3 * n), r = new Float64Array(n);
      d.pts.forEach((p, i) => { xyz[3 * i] = p[0]; xyz[3 * i + 1] = p[1]; xyz[3 * i + 2] = p[2]; r[i] = p[3] * 1e-3; });
      const attach = [xyz[0], xyz[1], xyz[2]];
      if (COLL.has(d.kind)) { xyz = reversePts(xyz); r = r.slice().reverse(); }
      const drains = d.drain ? (Array.isArray(d.drain) ? d.drain : [d.drain]) : [];
      const code = d.kind === 'H' ? (d.src === 'rh' ? KIND_CODE.H_R : KIND_CODE.H_L) : KIND_CODE[d.kind];
      this.segs.set(d.name, { name: d.name, jp: d.jp, kind: d.kind, parent: d.parent, xyz, r, attach, side: d.side || '',
        terr: d.terr || null, drains, src: d.src || null, children: [], s: null, L: 0, s_j: 0, flow: 0, vel: 0.1, T: 0,
        row: 0, code, hidden: !!d.hidden, isDist: DIST.has(d.kind), isColl: COLL.has(d.kind) });
    }
    let i = 0;
    for (const sg of this.segs.values()) {
      sg.row = i++;
      if (sg.parent) this.segs.get(sg.parent).children.push(sg.name);
    }
    this.tissueNames = Object.keys(this.TISSUES);
    this.rowNames = [...this.segs.keys(), ...this.tissueNames.map(k => 'tissue:' + k)];
    this.portalRoot = this.segs.has(M.portal_root) ? M.portal_root : null;
    this.drainFb = this._drainFallback();
    this._geometryChanged();
  }
  _drainFallback() {
    const have = new Set();
    for (const sg of this.segs.values()) sg.drains.forEach(d => have.add(d));
    const K = this.meta.key_segments, out = {};
    for (const [terr, [org]] of Object.entries(this.TERR)) {
      if (have.has(terr) || org === 'lung') continue;
      if (org === 'splanchnic' && this.portalRoot) out[terr] = this.portalRoot;
      else if (org === 'brain' || org === 'upper_ext' || terr.startsWith('face') || terr.startsWith('arm')) out[terr] = K.v_svc;
      else out[terr] = K.ivc_infra;
    }
    for (const k of Object.keys(out)) if (!this.segs.has(out[k])) delete out[k];
    return out;
  }
  _geometryChanged() {
    for (const sg of this.segs.values()) { sg.s = arclen(sg.xyz); sg.L = sg.s[sg.s.length - 1]; }
    for (const sg of this.segs.values()) {
      if (!sg.parent) continue;
      const par = this.segs.get(sg.parent);
      if (par.kind === 'H') { sg.s_j = 0; continue; }
      const [sj, p] = nearestOnPolyline(par.xyz, par.s, sg.attach);
      sg.s_j = sj;
      const k = sg.isColl ? sg.xyz.length - 3 : 0;
      sg.xyz[k] = p[0]; sg.xyz[k + 1] = p[1]; sg.xyz[k + 2] = p[2];
      sg.s = arclen(sg.xyz); sg.L = sg.s[sg.s.length - 1];
    }
  }
  distRoots() {
    const out = [];
    for (const [n, s] of this.segs) if (s.isDist && s.kind !== 'POB' && (!s.parent || this.segs.get(s.parent).kind === 'H')) out.push([n, s.src]);
    return out;
  }
  pob() { return this.portalRoot ? this.segs.get(this.portalRoot).children.filter(c => this.segs.get(c).kind === 'POB') : []; }
  postOrder(roots) {
    const out = [], segs = this.segs;
    const stack = roots.map(r => [r, false]).reverse();
    while (stack.length) {           // 反復版の後順走査（深い木でもスタックを溢れさせない）
      const [n, done] = stack.pop();
      if (done) { out.push(n); continue; }
      stack.push([n, true]);
      const ch = segs.get(n).children;
      for (let i = ch.length - 1; i >= 0; i--) stack.push([ch[i], false]);
    }
    return out;
  }

  computeFlows(co, injSite = null, injRate = 0) {
    const segs = this.segs, terrQ = {};
    for (const [k, v] of Object.entries(this.TERR)) terrQ[k] = v[1] * co;
    this.terrQ = terrQ;
    const feed = {};
    for (const sg of segs.values()) if (sg.terr && (sg.kind === 'A' || sg.kind === 'PA')) (feed[sg.terr] ||= []).push(sg);
    this.feedQ = new Map();
    for (const [terr, lst] of Object.entries(feed)) {
      const w = lst.map(s => s.r[s.r.length - 1] ** 3), ws = w.reduce((a, b) => a + b, 0);
      lst.forEach((s, i) => this.feedQ.set(s.name, [terr, terrQ[terr] * w[i] / ws]));
    }
    const drain = {};
    for (const sg of segs.values()) for (const tr of sg.drains) (drain[tr] ||= []).push(sg);
    for (const [tr, sn] of Object.entries(this.drainFb)) (drain[tr] ||= []).push(segs.get(sn));
    const outQ = Object.assign({}, terrQ);
    if ('liver' in outQ) for (const [k, v] of Object.entries(this.TERR)) if (v[0] === 'splanchnic') outQ.liver += terrQ[k];
    this.drainQ = new Map();
    for (const [terr, lst] of Object.entries(drain)) {
      const w = lst.map(s => s.r[0] ** 3), ws = w.reduce((a, b) => a + b, 0);
      lst.forEach((s, i) => { if (!this.drainQ.has(s.name)) this.drainQ.set(s.name, []); this.drainQ.get(s.name).push([terr, outQ[terr] * w[i] / ws]); });
    }
    const leak = this.meta.aortic_leak || {}, vex = this.meta.venous_extra || {};
    const distRoots = [...segs.values()].filter(s => s.isDist && (!s.parent || segs.get(s.parent).kind === 'H')).map(s => s.name);
    for (const n of this.postOrder(distRoots)) {
      const sg = segs.get(n); let q = (leak[n] || 0) * co;
      if (this.feedQ.has(n)) q += this.feedQ.get(n)[1];
      for (const c of sg.children) if (segs.get(c).isDist) q += segs.get(c).flow;
      sg.flow = q;
    }
    this.collRoots = [...segs.values()].filter(s => s.isColl && (!s.parent || segs.get(s.parent).kind === 'H')).map(s => s.name);
    for (const n of this.postOrder(this.collRoots)) {
      const sg = segs.get(n); let q = 0;
      for (const [, qq] of this.drainQ.get(n) || []) q += qq;
      if (vex[n]) q += vex[n][1] * co;
      for (const c of sg.children) if (segs.get(c).isColl) q += segs.get(c).flow;
      sg.flow = q;
    }
    if (injSite && injRate > 0) { let n = injSite; while (n && segs.get(n).isColl) { segs.get(n).flow += injRate; n = segs.get(n).parent; } }
    const pob = this.pob().map(c => segs.get(c));
    if (pob.length) {
      const pq = segs.get(this.portalRoot).flow, w = pob.map(s => s.r[0] ** 3), ws = w.reduce((a, b) => a + b, 0);
      pob.forEach((s, i) => { s.flow = pq * w[i] / ws; });
    }
    for (const sg of segs.values()) if (sg.kind === 'H') sg.flow = co;
    for (const sg of segs.values()) {
      const rm = mean(sg.r);
      const v = sg.flow > 0 ? sg.flow * 1e-6 / (Math.PI * rm * rm) : 0.05;
      sg.vel = sg.kind === 'H' ? 0.5 : Math.min(0.8, Math.max(0.02, v));
      sg.T = sg.L / sg.vel;
    }
  }
  flowAt(name, sq) {
    const sg = this.segs.get(name), leak = (this.meta.aortic_leak || {})[name] || 0;
    let q = sg.flow - leak * this.terrQ.lung * (sq / Math.max(sg.L, 1e-6));
    for (const c of sg.children) { const cs = this.segs.get(c); if (cs.isDist && cs.s_j < sq - 1e-6) q -= cs.flow; }
    return Math.max(q, 1e-3);
  }
  timeToRoot(name) {
    let sg = this.segs.get(name), tt = sg.T;
    while (sg.parent && this.segs.get(sg.parent).isColl) { const par = this.segs.get(sg.parent); tt += (par.L - sg.s_j) / par.vel; sg = par; }
    return tt;
  }

  // ---------------- 静注（造影 CT / MRI） ----------------
  rowsIV(res, inj, injSite) {
    const t = res.t, C = res.curves, segs = this.segs, nt = t.length, rows = new Map();
    for (const n of segs.keys()) rows.set(n, zeros(nt));
    const [rc, rtot] = inj.profiles(t);
    const organOf = Object.fromEntries(Object.entries(this.TERR).map(([k, v]) => [k, v[0]]));
    const terrCurve = terr => {
      const org = organOf[terr];
      if (org === 'lung') return C.lung_out;
      return (org === 'upper_ext' || org === 'lower_ext' || org === 'kidney') ? C[org + '_c'] : C[org + '_v'];
    };
    for (const [n, sg] of segs) if (sg.kind === 'H') rows.set(n, Float64Array.from(C[sg.src]));
    const endC = new Map(), endQ = new Map(), vex = this.meta.venous_extra || {};
    for (const n of this.postOrder(this.collRoots)) {
      const sg = segs.get(n), num = zeros(nt), den = zeros(nt);
      for (const c of sg.children) if (segs.get(c).isColl) {
        const ec = endC.get(c), eq = endQ.get(c);
        for (let k = 0; k < nt; k++) { num[k] += eq[k] * ec[k]; den[k] += eq[k]; }
      }
      for (const [terr, q] of this.drainQ.get(n) || []) {
        let cin = terrCurve(terr);
        if (organOf[terr] === 'lung') cin = shift(cin, t, -this.timeToRoot(n));
        for (let k = 0; k < nt; k++) { num[k] += q * cin[k]; den[k] += q; }
      }
      if (vex[n]) { const [org, frac] = vex[n], q = frac * this.terrQ.lung, cv = C[org + '_v']; for (let k = 0; k < nt; k++) { num[k] += q * cv[k]; den[k] += q; } }
      if (n === injSite) for (let k = 0; k < nt; k++) { num[k] += inj.concentration * rc[k]; den[k] += rtot[k]; }
      const cs = zeros(nt);
      for (let k = 0; k < nt; k++) cs[k] = den[k] > 1e-9 ? num[k] / den[k] : 0;
      rows.set(n, cs); endC.set(n, shift(cs, t, sg.T)); endQ.set(n, shift(den, t, sg.T));
    }
    const spread = (root, src) => {
      const stack = [[root, 0]];
      while (stack.length) {
        const [n, d] = stack.pop(), sg = segs.get(n);
        rows.set(n, shift(src, t, d));
        for (const c of sg.children) if (segs.get(c).isDist) stack.push([c, d + segs.get(c).s_j / sg.vel]);
      }
    };
    for (const [root, src] of this.distRoots()) spread(root, C[src || 'arterial']);
    if (this.portalRoot) { const vp = segs.get(this.portalRoot); for (const c of this.pob()) rows.set(c, shift(rows.get(this.portalRoot), t, segs.get(c).s_j / vp.vel)); }
    const tissue = {};
    for (const [key, tp] of Object.entries(this.TISSUES)) tissue[key] = Float64Array.from(res.tissue[tp[1]]);
    return { rows, tissue, mask: new Map(), t };
  }

  // ---------------- 選択的動注（アンギオ） ----------------
  rowsAngio(pkm, tip, tipS, inj, tMax = 20, dt = 0.05) {
    const t = arange(tMax, dt), nt = t.length, segs = this.segs, rows = new Map(), mask = new Map();
    for (const n of segs.keys()) rows.set(n, zeros(nt));
    const [rc] = inj.profiles(t), st = segs.get(tip);
    tipS = Math.min(st.L, Math.max(0, tipS));
    const qTip = this.flowAt(tip, tipS), cTip = zeros(nt);
    for (let k = 0; k < nt; k++) cTip[k] = inj.concentration * rc[k] / (rc[k] + qTip);
    const addTo = (n, arr) => { const r = rows.get(n); for (let k = 0; k < nt; k++) r[k] += arr[k]; };
    const spread = (n0, s00, src, d00) => {
      const stack = [[n0, s00, d00]];
      while (stack.length) {
        const [n, s0, d0] = stack.pop(), sg = segs.get(n);
        addTo(n, shift(src, t, d0 - s0 / sg.vel));
        for (const c of sg.children) { const cs = segs.get(c); if (cs.isDist && cs.s_j >= s0 - 1e-6) stack.push([c, 0, d0 + (cs.s_j - s0) / sg.vel]); }
      }
    };
    spread(tip, tipS, cTip, 0); mask.set(tip, tipS / st.vel);
    const info = { q_tip: qTip, reflux: false };
    const excess = rc.map(v => Math.max(v - qTip, 0)), exMax = Math.max(...excess);
    if (exMax > 0 && st.parent && segs.get(st.parent).isDist) {
      const par = segs.get(st.parent), qDown = Math.max(this.flowAt(par.name, st.s_j) - st.flow, 1e-3);
      const cRef = excess.map(e => inj.concentration * e / (e + qDown));
      spread(par.name, st.s_j, cRef, tipS / st.vel); mask.set(tip, -1e3);
      info.reflux = true; info.reflux_ratio = exMax / Math.max(...rc, 1e-6);
    }
    const hct = pkm.p.hematocrit, terrIn = {};
    for (const [name, [terr, q]] of this.feedQ) {
      const r = rows.get(name); if (!r.some(v => v !== 0)) continue;
      const ce = shift(r, t, segs.get(name).T), acc = (terrIn[terr] ||= zeros(nt));
      for (let k = 0; k < nt; k++) acc[k] += ce[k] * q / this.terrQ[terr];
    }
    const out = {}, tissueC = {};
    const organ = (terr, cin, qTotal = null) => {
      const org = this.TERR[terr][0]; if (org === 'lung') return;
      const frac = org !== 'liver' ? this.terrQ[terr] / pkm.flows[org] : 1.0, q = qTotal || this.terrQ[terr];
      const vc = pkm.V[pkm.idx[org + '_c']] * frac, vv = pkm.V[pkm.idx[org + '_v']] * frac;
      const [, , E, , fb, fe] = ORGANS[org], ps = E > 0 ? -q * Math.log(1 - Math.min(E, 0.98)) : 0;
      const ve = (org + '_e') in pkm.idx ? pkm.V[pkm.idx[org + '_e']] * frac : 1.0;
      let cc = 0, cv = 0, cE = 0; const o = zeros(nt), tm = zeros(nt);
      const sub = Math.max(1, Math.ceil(dt * q / Math.min(vc, vv) / 0.3)), h = dt / sub;
      for (let k = 0; k < nt; k++) {
        for (let s = 0; s < sub; s++) {
          const j = ps * (cc / (1 - hct) - cE);
          cc += h * (q * (cin[k] - cc) - j) / vc; cE += h * j / ve; cv += h * q * (cc - cv) / vv;
        }
        o[k] = cv; tm[k] = fb * (0.4 * cc + 0.6 * cv) + fe * cE;
      }
      out[terr] = o; tissueC[terr] = tm;
    };
    for (const [terr, cin] of Object.entries(terrIn)) if (terr !== 'liver') organ(terr, cin);
    const endC = new Map(), vex = this.meta.venous_extra || {};
    const collect = roots => {
      for (const n of this.postOrder(roots)) {
        const sg = segs.get(n), num = zeros(nt); let den = 0;
        for (const c of sg.children) if (segs.get(c).isColl) { const ec = endC.get(c), f = segs.get(c).flow; if (ec) for (let k = 0; k < nt; k++) num[k] += f * ec[k]; den += f; }
        for (const [terr, q] of this.drainQ.get(n) || []) { if (out[terr]) for (let k = 0; k < nt; k++) num[k] += q * out[terr][k]; den += q; }
        if (vex[n]) den += vex[n][1] * this.terrQ.lung;
        const r = den > 0 ? num.map(v => v / den) : num;
        rows.set(n, r); endC.set(n, shift(r, t, sg.T));
      }
    };
    let portalIn = zeros(nt), qPortal = 0;
    if (this.portalRoot) {
      collect([this.portalRoot]);
      const vp = segs.get(this.portalRoot);
      for (const c of this.pob()) {
        rows.set(c, shift(rows.get(this.portalRoot), t, segs.get(c).s_j / vp.vel));
        const e = shift(rows.get(c), t, segs.get(c).T), f = segs.get(c).flow;
        for (let k = 0; k < nt; k++) portalIn[k] += f * e[k];
        qPortal += f;
      }
      if (!this.pob().length) { const e = endC.get(this.portalRoot); portalIn = e.map(v => v * vp.flow); qPortal = vp.flow; }
    }
    const qHa = this.terrQ.liver, cinL = zeros(nt), hin = terrIn.liver;
    for (let k = 0; k < nt; k++) cinL[k] = ((hin ? hin[k] : 0) * qHa + portalIn[k]) / (qHa + qPortal);
    if (cinL.some(v => v !== 0)) organ('liver', cinL, qHa + qPortal);
    const sysRoots = [...segs.values()].filter(s => (s.kind === 'V' || s.kind === 'PV') && s.parent && segs.get(s.parent).kind === 'H').map(s => s.name);
    collect(sysRoots);
    const ra = zeros(nt);
    for (const n of sysRoots) if (segs.get(n).kind === 'V') { const e = endC.get(n), f = segs.get(n).flow; for (let k = 0; k < nt; k++) ra[k] += f * e[k] / this.terrQ.lung; }
    rows.set('heart_ra', ra); rows.set('heart_rv', shift(ra, t, 1.0));
    for (const [root] of this.distRoots()) {
      if (segs.get(root).kind !== 'PA') continue;
      const stack = [[root, 0]], src = rows.get('heart_rv');
      while (stack.length) {
        const [n, d] = stack.pop();
        rows.set(n, shift(src, t, d));
        for (const c of segs.get(n).children) if (segs.get(c).isDist) stack.push([c, d + segs.get(c).s_j / segs.get(n).vel]);
      }
    }
    const tissue = {};
    for (const [key, tp] of Object.entries(this.TISSUES)) {
      const terrs = tp[2], acc = zeros(nt); let qs = 0;
      for (const tr of terrs) { qs += this.terrQ[tr]; if (tissueC[tr]) for (let k = 0; k < nt; k++) acc[k] += tissueC[tr][k] * this.terrQ[tr]; }
      tissue[key] = acc.map(v => v / qs);
    }
    return { rows, tissue, mask, t, info };
  }

  // ---------------- 表示値（ΔHU / MRI 相対信号 / mg/mL）と LUT 用の配列 ----------------
  toRows(t, out, modality, kvp = 120, mri = null) {
    // LUT（幅 = 時刻数, 高さ = 行数, RGBA float）へ直接書く: R=表示値 G=ボーラス前縁 B=先端マスク A=造影前の値
    const names = this.rowNames, nr = names.length, nt = t.length, dt = t[1] - t[0];
    const lut = new Float32Array(nr * nt * 4), base = new Float64Array(nr), mask = new Float64Array(nr).fill(-1e3);
    const gmax = new Float64Array(nr), d = new Float64Array(nt);
    let k_hu = 1, xf = 1, b0, r1, tr, fa, t1b, sRef;
    if (modality === 'CT') { k_hu = HU_PER_MGI[kvp] ?? 25; xf = 1 / k_hu; }
    else if (modality === 'MRI') { ({ field: b0, r1, tr, flip: fa } = mri); t1b = BLOOD_T1[b0]; sRef = mriSignal(0, t1b, r1, tr, fa)[1]; xf = 0; }
    for (let i = 0; i < nr; i++) {
      const n = names[i], isT = n.startsWith('tissue:');
      const c = isT ? out.tissue[n.slice(7)] : out.rows.get(n);
      if (!isT && out.mask.has(n)) mask[i] = out.mask.get(n);
      if (modality === 'CT') {
        for (let k = 0; k < nt; k++) d[k] = c[k] * k_hu;
        base[i] = isT ? ORGANS[this.TISSUES[n.slice(7)][1]][6] : BLOOD_HU0;
      } else if (modality === 'MRI') {
        const t1 = isT ? ORGANS[this.TISSUES[n.slice(7)][1]][7] * TISSUE_T1_SCALE[b0] : t1b;
        const s0 = mriSignal(0, t1, r1, tr, fa)[1];
        for (let k = 0; k < nt; k++) d[k] = (mriSignal(c[k] * 1000, t1, r1, tr, fa)[0] - s0) / sRef;
        base[i] = s0 / sRef;
      } else { for (let k = 0; k < nt; k++) d[k] = c[k]; }
      const o = i * nt * 4; let m = 0;
      for (let k = 0; k < nt; k++) {
        const g = k === 0 ? (d[1] - d[0]) / dt : k === nt - 1 ? (d[k] - d[k - 1]) / dt : (d[k + 1] - d[k - 1]) / (2 * dt);
        lut[o + 4 * k] = d[k]; lut[o + 4 * k + 1] = g; lut[o + 4 * k + 2] = mask[i]; lut[o + 4 * k + 3] = base[i];
        const a = g < 0 ? -g : g; if (a > m) m = a;
      }
      gmax[i] = m;
    }
    const sorted = Array.from(gmax).sort((a, b) => a - b), pos = 0.9 * (nr - 1), lo = Math.floor(pos);
    const ref = Math.max(sorted[lo] + (sorted[Math.min(lo + 1, nr - 1)] - sorted[lo]) * (pos - lo), 1e-9);
    for (let j = 1; j < lut.length; j += 4) { const v = lut[j] / ref; lut[j] = v < 0 ? 0 : v > 1 ? 1 : v; }
    const value = (i, k) => lut[(i * nt + k) * 4];
    const row = i => { const a = new Float64Array(nt); for (let k = 0; k < nt; k++) a[k] = lut[(i * nt + k) * 4]; return a; };
    const front = i => { const a = new Float64Array(nt); for (let k = 0; k < nt; k++) a[k] = lut[(i * nt + k) * 4 + 1]; return a; };
    return { t, names, nt, nr, lut, mask, base, xrayFactor: xf, value, row, front };
  }

  // ---------------- カテーテル ----------------
  catheterTargets() { return [...this.segs.values()].filter(s => s.kind === 'A').map(s => s.name); }
  catheterMenu(minR = 0.0011) { return [...this.segs.values()].filter(s => s.kind === 'A' && mean(s.r) >= minR).map(s => s.name); }
  nearestArteryToRay(o, d, maxDist = 0.02) {
    // 視線（原点 o, 方向 d 単位ベクトル）に最も近い動脈中心線上の点
    let best = null, bd = maxDist;
    for (const sg of this.segs.values()) {
      if (sg.kind !== 'A') continue;
      const x = sg.xyz;
      for (let i = 0; i < sg.s.length; i++) {
        const px = x[3 * i] - o[0], py = x[3 * i + 1] - o[1], pz = x[3 * i + 2] - o[2];
        const tt = px * d[0] + py * d[1] + pz * d[2]; if (tt < 0) continue;
        const dist = Math.hypot(px - tt * d[0], py - tt * d[1], pz - tt * d[2]) - sg.r[i] * 0.5;
        if (dist < bd || (best && Math.abs(dist - bd) < 1e-4 && tt < best.t)) { bd = dist; best = { name: sg.name, s: sg.s[i], t: tt }; }
      }
    }
    return best;
  }
  nearestVesselToRay(o, d, maxDist = 0.02) {
    let best = null, bd = maxDist;
    for (const sg of this.segs.values()) {
      if (sg.hidden) continue;
      const x = sg.xyz;
      for (let i = 0; i < sg.s.length; i++) {
        const px = x[3 * i] - o[0], py = x[3 * i + 1] - o[1], pz = x[3 * i + 2] - o[2];
        const tt = px * d[0] + py * d[1] + pz * d[2]; if (tt < 0) continue;
        const dist = Math.hypot(px - tt * d[0], py - tt * d[1], pz - tt * d[2]) - sg.r[i];
        if (dist < bd) { bd = dist; best = { name: sg.name, s: sg.s[i] }; }
      }
    }
    return best;
  }
  _ancestors(n) {
    const out = [n];
    while (this.segs.get(out[out.length - 1]).parent && this.segs.get(this.segs.get(out[out.length - 1]).parent).isDist) out.push(this.segs.get(out[out.length - 1]).parent);
    return out;
  }
  catheterPath(access, accessS, tip, tipS) {
    const segs = this.segs, ancA = this._ancestors(access), ancT = this._ancestors(tip);
    const lca = ancA.find(a => ancT.includes(a));
    if (!lca) return null;
    let parts = [], cur = access, s = accessS;
    while (cur !== lca) { const sg = segs.get(cur); parts = parts.concat(slicePolyline(sg.xyz, sg.s, s, 0)); s = sg.s_j; cur = sg.parent; }
    const down = ancT.slice(0, ancT.indexOf(lca)).reverse();
    const target = down.length ? segs.get(down[0]).s_j : tipS;
    let sg = segs.get(lca); parts = parts.concat(slicePolyline(sg.xyz, sg.s, s, target));
    down.forEach((n, i) => { sg = segs.get(n); const end = i + 1 < down.length ? segs.get(down[i + 1]).s_j : tipS; parts = parts.concat(slicePolyline(sg.xyz, sg.s, 0, end)); });
    const outp = [parts[0]];
    for (const p of parts.slice(1)) { const q = outp[outp.length - 1]; if (Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) > 1e-5) outp.push(p); }
    return outp;
  }
}

function reversePts(xyz) {
  const n = xyz.length / 3, out = new Float64Array(xyz.length);
  for (let i = 0; i < n; i++) { const j = n - 1 - i; out[3 * i] = xyz[3 * j]; out[3 * i + 1] = xyz[3 * j + 1]; out[3 * i + 2] = xyz[3 * j + 2]; }
  return out;
}
