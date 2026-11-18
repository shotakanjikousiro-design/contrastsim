// network.js ― 血管ネットワーク上の造影剤輸送（Blender 版 network.py をもとに Web 版で改良）
//  分配系（動脈・肺動脈）: 根元の濃度曲線を 経路長÷流速 だけ遅らせて配る
//  収集系（静脈・肺静脈・門脈）: 支流が合流する地点ごとに区間を分け、区間の入口で流量重み付け混合する
//    （合流点より上流は、その支流の造影剤で染まらない。流量も区間ごとに増えるので流速も変わる）
//  選択的動注: 先端濃度 = C0·R/(R+Q)。R>Q なら親血管へ逆流
import { shift, arange, ORGANS, HU_PER_MGI, BLOOD_T1, TISSUE_T1_SCALE, mriSignal } from './pk.js';

const DIST = new Set(['A', 'PA', 'POB']);
const COLL = new Set(['V', 'PV', 'PO']);
export const KIND_CODE = { A: 0, V: 1, PA: 2, PV: 3, PO: 4, POB: 4, H_R: 5, H_L: 6 };
const BLOOD_HU0 = 40;
// 毛細血管〜細静脈を通る分の遅れ（秒）。臓器の区画モデルは入ってすぐ出始めるため、静脈の染まり始めを現実に近づける
export const TISSUE_TRANSIT = { brain: 3, kidney: 2, upper_ext: 6, lower_ext: 10, splanchnic: 3, rest: 6, myocardium: 2, liver: 3 };
// 血管ごとの半径の上限（mm, 解剖学的な目安）。元データの太すぎる血管で段差が出るのを防ぐ
const NAMED_MAX_R = {
  'Right renal artery': 3.0, 'Left renal artery': 3.0, 'Splenic artery': 3.0, 'Common hepatic artery': 3.0, 'Proper hepatic artery': 2.2,
  'Superior mesenteric artery': 3.5, 'Common iliac artery': 5.5, 'External iliac artery': 4.2, 'Internal iliac artery': 3.4, 'Internal carotid artery': 2.8, 'External carotid artery': 2.3, 'Superior medial genicular artery': 1.0,
  'Right renal vein': 5.0, 'Left renal vein': 5.0, 'Superior mesenteric vein': 4.5, 'Splenic vein': 4.0,
};
const CHAMBER_CURVE = { heart_ra: 'ra', heart_rv: 'rv', heart_la: 'la', heart_lv: 'lv' };
// 主な動脈の安静時血流（心拍出量に対する割合）。灌流領域の半径³ 分配だけだと左右差や太さの誤差で偏るので補正する
export const ARTERY_FLOW_FRACTION = {
  'Left coronary artery': 0.028, 'Right coronary artery#1': 0.012,
  'Internal carotid artery.r': 0.05, 'Internal carotid artery.l': 0.05, 'External carotid artery.r': 0.022, 'External carotid artery.l': 0.022,
  'Vertebral artery.r': 0.017, 'Vertebral artery.l': 0.03,          // 左は脳底動脈（後方循環）を含む
  'Splenic artery#1': 0.06, 'Common hepatic artery': 0.06, 'Left gastric artery#1': 0.008, 'Inferior mesenteric artery': 0.025,
};
// 注入中に末梢が受け入れられる流量の増え方（注入速度の何割を余分に受け入れるか）。これを超えた分が逆流する
export const DISTAL_COMPLIANCE = 0.5;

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
export function pointAt(xyz, s, sq) {
  const n = s.length;
  if (sq <= 0) return [xyz[0], xyz[1], xyz[2]];
  if (sq >= s[n - 1]) return [xyz[3 * n - 3], xyz[3 * n - 2], xyz[3 * n - 1]];
  let i = 0; while (i < n - 2 && s[i + 1] < sq) i++;
  const f = (sq - s[i]) / Math.max(s[i + 1] - s[i], 1e-12);
  return [0, 1, 2].map(k => xyz[3 * i + k] * (1 - f) + xyz[3 * i + 3 + k] * f);
}
export function radiusAt(sg, sq) {
  const n = sg.s.length; if (sq <= 0) return sg.r[0]; if (sq >= sg.L) return sg.r[n - 1];
  let i = 0; while (i < n - 2 && sg.s[i + 1] < sq) i++;
  const f = (sq - sg.s[i]) / Math.max(sg.s[i + 1] - sg.s[i], 1e-12);
  return sg.r[i] * (1 - f) + sg.r[i + 1] * f;
}
function slicePolyline(xyz, s, s0, s1) {
  const lo = Math.min(s0, s1), hi = Math.max(s0, s1), pts = [pointAt(xyz, s, lo)];
  for (let i = 0; i < s.length; i++) if (s[i] > lo && s[i] < hi) pts.push([xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]]);
  pts.push(pointAt(xyz, s, hi));
  return s0 <= s1 ? pts : pts.reverse();
}
const zeros = n => new Float64Array(n);
const mean = a => { let s = 0; for (const v of a) s += v; return s / a.length; };
const baseName = n => n.split('#')[0].replace(/\.(r|l)$/, '');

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
        row: 0, code, hidden: !!d.hidden, isDist: DIST.has(d.kind), isColl: COLL.has(d.kind), pieces: null });
    }
    let i = 0;
    for (const sg of this.segs.values()) {
      sg.row = i++;
      if (sg.parent) this.segs.get(sg.parent).children.push(sg.name);
    }
    this.tissueNames = Object.keys(this.TISSUES);
    this.portalRoot = this.segs.has(M.portal_root) ? M.portal_root : null;
    this.drainFb = this._drainFallback();
    this._geometryChanged();
    this._cleanRadii();
    this._taperForks();
    this._buildPieces();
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
  // 半径の整理: 子血管は合流点で親より太くならない（主な続き 1.0 倍、側枝 0.8 倍まで）、
  // 動脈は下流ほど、静脈は上流ほど太くならない、名前ごとの上限、軽い平滑化
  _cleanRadii() {
    const segs = this.segs, order = [];
    const roots = [...segs.values()].filter(s => !s.parent).map(s => s.name), q = [...roots];
    while (q.length) { const n = q.shift(); order.push(n); q.push(...segs.get(n).children); }
    for (const n of order) {
      const sg = segs.get(n); if (sg.kind === 'H') continue;
      const nr = sg.r.length, r = sg.r;
      // 3 点の移動平均で細かなギザギザを消す
      if (nr >= 3) { const o = r.slice(); for (let i = 1; i < nr - 1; i++) r[i] = (o[i - 1] + 2 * o[i] + o[i + 1]) / 4; }
      const named = (NAMED_MAX_R[baseName(n)] || 1e9) * 1e-3;
      let cap = named;
      const par = sg.parent ? segs.get(sg.parent) : null;
      if (par && par.kind !== 'H') {
        const sibs = par.children.map(c => segs.get(c)).filter(c => c.isColl === sg.isColl);
        const endR = c => c.isColl ? c.r[c.r.length - 1] : c.r[0];
        const myR = endR(sg), rp = radiusAt(par, sg.s_j);
        const isMain = sibs.every(c => endR(c) <= myR + 1e-9);
        // 親の端で 2 本以上に分かれる（分岐部）ときは、どちらも親より細く（マレーの法則で約 0.8 倍）
        const atEnd = c => sg.isColl ? c.s_j < 0.005 : c.s_j > par.L - 0.005;
        const fork = atEnd(sg) && sibs.filter(c => atEnd(c) && endR(c) >= 0.5 * rp).length >= 2;
        cap = Math.min(cap, rp * (fork ? 0.82 : isMain ? 1.0 : 0.8));
      }
      // 動脈は下流へ、静脈は上流へ向かって太くならない（合流点の半径の 1.05 倍まで）
      if (sg.isColl) {
        r[nr - 1] = Math.min(r[nr - 1], cap);
        const lim = r[nr - 1] * 1.05;
        for (let k = 0; k < nr - 1; k++) r[k] = Math.min(r[k], lim, named);
      } else {
        r[0] = Math.min(r[0], cap);
        const lim = r[0] * 1.05;
        for (let k = 1; k < nr; k++) r[k] = Math.min(r[k], lim, named);
      }
    }
  }
  // 分岐部の段差を減らす: 親の終わり（静脈は始まり）を、そこから出る太い子血管 × 1.26 まで 1.5 cm かけて細くする
  _taperForks() {
    const segs = this.segs;
    for (const par of segs.values()) {
      if (par.kind === 'H' || par.r.length < 3) continue;
      const kids = par.children.map(c => segs.get(c)).filter(c => c.isColl === par.isColl && c.kind !== 'H' &&
        (par.isColl ? c.s_j < 0.005 : c.s_j > par.L - 0.005));
      if (kids.length < 2) continue;
      const rk = Math.max(...kids.map(c => c.isColl ? c.r[c.r.length - 1] : c.r[0])), target = rk * 1.26;
      const n = par.r.length, rEnd = par.isColl ? par.r[0] : par.r[n - 1];
      if (rEnd <= target) continue;
      const span = Math.min(0.015, par.L * 0.4);
      for (let i = 0; i < n; i++) {
        const d = par.isColl ? par.s[i] : par.L - par.s[i];     // 分岐点からの距離
        if (d > span) continue;
        const w = 1 - d / span;                                  // 分岐点で 1
        par.r[i] = Math.min(par.r[i], par.r[i] * (1 - w) + target * w);
      }
    }
  }
  // 収集系の血管を、太い支流の合流点で区間に分ける
  _buildPieces() {
    const segs = this.segs, extra = [], drainSegs = new Set(Object.values(this.drainFb));
    this.injectionSites = new Set(Object.values(this.meta.injection_sites || {}));
    for (const sg of segs.values()) {
      const kids = sg.children.map(c => segs.get(c)).filter(c => c.isColl === sg.isColl && sg.isColl);
      let bounds = [];
      if (sg.isColl) {
        const sig = kids.filter(c => c.s_j > 0.004 && c.s_j < sg.L - 0.004 && c.r[c.r.length - 1] >= 0.35 * radiusAt(sg, c.s_j))
          .map(c => c.s_j).sort((a, b) => a - b);
        for (const s of sig) if (!bounds.length || s - bounds[bounds.length - 1] > 0.006) bounds.push(s);
        bounds = bounds.filter((b, i) => (b - (i ? bounds[i - 1] : 0)) > 0.003 && sg.L - b > 0.003);
      }
      const edges = [0, ...bounds, sg.L];
      sg.pieces = [];
      for (let k = 0; k < edges.length - 1; k++) {
        const key = k === 0 ? sg.name : `${sg.name}@${k}`;
        sg.pieces.push({ k, a: edges[k], b: edges[k + 1], key, row: -1, vel: 0.1, T: 0, flow: 0, kids: [] });
        if (k > 0) extra.push(sg.pieces[k]);
      }
      // 区切りに使った太い支流はその地点で、細い支流は「その支流を含む区間」の入口で混ぜる（流量が小さいので上流側への影響は小さい）
      sg.kidsEnd = [];
      for (const c of kids) {
        if (c.s_j >= sg.L - 0.004 && sg.L > 0.008) { sg.kidsEnd.push(c.name); continue; }
        let k = 0; for (let j = 0; j < bounds.length; j++) if (bounds[j] <= c.s_j + 0.006) k = j + 1;
        sg.pieces[k].kids.push(c.name);
      }
      // 区間 0 の入口に何も流れ込まない（元データで上流側がつながっていない）ときは、次の合流を入口に寄せる
      const startFed = sg.drains.length || drainSegs.has(sg.name) || (this.meta.venous_extra || {})[sg.name] || this.injectionSites.has(sg.name);
      while (sg.isColl && !startFed && !sg.pieces[0].kids.length) {
        if (sg.pieces.length > 1) { const p1 = sg.pieces.splice(1, 1)[0]; sg.pieces[0].kids.push(...p1.kids); sg.pieces[0].b = p1.b; extra.splice(extra.indexOf(p1), 1); }
        else if (sg.kidsEnd.length) { sg.pieces[0].kids.push(...sg.kidsEnd); sg.kidsEnd = []; }
        else break;
      }
      sg.pieces.forEach((p, k) => { p.k = k; p.key = k === 0 ? sg.name : `${sg.name}@${k}`; });
      sg.pieces[0].row = sg.row;
    }
    const nseg = segs.size, ntis = this.tissueNames.length;
    extra.forEach((p, i) => { p.row = nseg + ntis + i; });
    this.rowNames = [...segs.keys(), ...this.tissueNames.map(k => 'tissue:' + k), ...extra.map(p => p.key)];
    this.nPieceRows = extra.length;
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
  _pieceVel(sg, p, q) {
    let rm = 0, n = 0;
    for (let i = 0; i < sg.s.length; i++) if (sg.s[i] >= p.a - 1e-9 && sg.s[i] <= p.b + 1e-9) { rm += sg.r[i]; n++; }
    rm = n ? rm / n : radiusAt(sg, (p.a + p.b) / 2);
    const v = q > 0 ? q * 1e-6 / (Math.PI * rm * rm) : 0.05;
    return Math.min(0.8, Math.max(0.02, v));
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
    // 主な動脈の流量を生理的な値に合わせる（その血管より末梢の流入端の流量をまとめて拡大縮小）
    const leak0 = this.meta.aortic_leak || {};
    const distRoots0 = [...segs.values()].filter(s => s.isDist && (!s.parent || segs.get(s.parent).kind === 'H')).map(s => s.name);
    const sumFlows = () => { for (const n of this.postOrder(distRoots0)) { const sg = segs.get(n); let q = (leak0[n] || 0) * co;
      if (this.feedQ.has(n)) q += this.feedQ.get(n)[1]; for (const c of sg.children) if (segs.get(c).isDist) q += segs.get(c).flow; sg.flow = q; } };
    sumFlows();
    for (const [n, frac] of Object.entries(ARTERY_FLOW_FRACTION)) {
      const sg = segs.get(n); if (!sg || sg.flow <= 0) continue;
      const f = frac * co / sg.flow;
      for (const m of this.postOrder([n])) if (this.feedQ.has(m)) this.feedQ.get(m)[1] *= f;
    }
    for (const k of Object.keys(terrQ)) if (k !== 'lung') terrQ[k] = 0;
    for (const [, [terr, q]] of this.feedQ) if (terr !== 'lung') terrQ[terr] += q;
    for (const k of Object.keys(terrQ)) if (k !== 'lung' && !(terrQ[k] > 0)) terrQ[k] = this.TERR[k][1] * co;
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
      if (n === injSite) q += injRate;
      for (const p of sg.pieces) {
        for (const c of p.kids) q += segs.get(c).flow;
        p.flow = q;
      }
      for (const c of sg.kidsEnd) q += segs.get(c).flow;
      sg.flow = q;
    }
    const pob = this.pob().map(c => segs.get(c));
    if (pob.length) {
      const pq = segs.get(this.portalRoot).flow, w = pob.map(s => s.r[0] ** 3), ws = w.reduce((a, b) => a + b, 0);
      pob.forEach((s, i) => { s.flow = pq * w[i] / ws; });
    }
    for (const sg of segs.values()) if (sg.kind === 'H') sg.flow = co;
    for (const sg of segs.values()) {
      if (sg.kind === 'H') { sg.vel = 0.5; sg.T = sg.L / sg.vel; for (const p of sg.pieces) { p.vel = 0.5; p.T = (p.b - p.a) / 0.5; } continue; }
      sg.T = 0;
      for (const p of sg.pieces) {
        p.vel = this._pieceVel(sg, p, sg.isColl ? p.flow : sg.flow);
        p.T = (p.b - p.a) / p.vel; sg.T += p.T;
      }
      sg.vel = sg.L / Math.max(sg.T, 1e-9);
    }
  }
  // 行ごとの流速（GPU 用）
  rowVel() {
    const v = new Float32Array(this.rowNames.length);
    for (const sg of this.segs.values()) for (const p of sg.pieces) v[p.row] = p.vel;
    return v;
  }
  flowAt(name, sq) {
    const sg = this.segs.get(name), leak = (this.meta.aortic_leak || {})[name] || 0;
    let q = sg.flow - leak * this.terrQ.lung * (sq / Math.max(sg.L, 1e-6));
    for (const c of sg.children) { const cs = this.segs.get(c); if (cs.isDist && cs.s_j < sq - 1e-6) q -= cs.flow; }
    return Math.max(q, 1e-3);
  }
  // 位置 s から血管の終わりまでの所要時間
  timeFrom(sg, s) {
    let tt = 0;
    for (const p of sg.pieces) { const lo = Math.max(p.a, s); if (p.b > lo) tt += (p.b - lo) / p.vel; }
    return tt;
  }
  timeToRoot(name) {
    let sg = this.segs.get(name), tt = sg.T;
    while (sg.parent && this.segs.get(sg.parent).isColl) { const par = this.segs.get(sg.parent); tt += this.timeFrom(par, sg.s_j); sg = par; }
    return tt;
  }
  // 収集系（静脈）を末梢から心臓へ向けて区間ごとに混合する。startIn(n, num, den) で区間 0 の入口の流入を足す
  _collect(roots, t, rows, startIn) {
    const nt = t.length, segs = this.segs, endC = new Map(), endQ = new Map();
    const addKids = (kids, num, den) => {
      for (const c of kids) { const ec = endC.get(c), eq = endQ.get(c); if (!ec) continue; for (let k = 0; k < nt; k++) { num[k] += eq[k] * ec[k]; den[k] += eq[k]; } }
    };
    for (const n of this.postOrder(roots)) {
      const sg = segs.get(n), P = sg.pieces;
      let num = zeros(nt), den = zeros(nt), cs = null;
      addKids(P[0].kids, num, den); startIn(n, num, den);
      for (let p = 0; p < P.length; p++) {
        if (p > 0) {
          const pc = shift(cs, t, P[p - 1].T), pq = shift(den, t, P[p - 1].T);
          num = zeros(nt); den = pq;
          for (let k = 0; k < nt; k++) num[k] = pq[k] * pc[k];
          addKids(P[p].kids, num, den);
        }
        cs = zeros(nt);
        for (let k = 0; k < nt; k++) cs[k] = den[k] > 1e-9 ? num[k] / den[k] : 0;
        rows.set(P[p].key, cs);
      }
      const last = P[P.length - 1];
      let ec = shift(cs, t, last.T), eq = shift(den, t, last.T);
      if (sg.kidsEnd.length) {
        const nm = zeros(nt); for (let k = 0; k < nt; k++) nm[k] = eq[k] * ec[k];
        addKids(sg.kidsEnd, nm, eq);
        ec = nm.map((v, k) => eq[k] > 1e-9 ? v / eq[k] : 0);
      }
      endC.set(n, ec); endQ.set(n, eq);
    }
    return endC;
  }
  _organOf() { return Object.fromEntries(Object.entries(this.TERR).map(([k, v]) => [k, v[0]])); }

  // ---------------- 静注（造影 CT / MRI） ----------------
  rowsIV(res, inj, injSite) {
    const t = res.t, C = res.curves, segs = this.segs, nt = t.length, rows = new Map();
    for (const n of segs.keys()) rows.set(n, zeros(nt));
    const [rc, rtot] = inj.profiles(t);
    const organOf = this._organOf(), cache = {};
    const terrCurve = terr => {
      const org = organOf[terr];
      if (org === 'lung') return C.lung_out;
      const key = org === 'kidney' ? 'kidney_c' : org + '_v';
      return cache[key] ||= shift(C[key], t, TISSUE_TRANSIT[org] || 0);
    };
    for (const [n, sg] of segs) if (sg.kind === 'H') rows.set(n, Float64Array.from(C[CHAMBER_CURVE[n]] || C[sg.src]));
    const vex = this.meta.venous_extra || {};
    this._collect(this.collRoots, t, rows, (n, num, den) => {
      for (const [terr, q] of this.drainQ.get(n) || []) {
        let cin = terrCurve(terr);
        if (organOf[terr] === 'lung') cin = shift(cin, t, -this.timeToRoot(n));   // 肺静脈: 左房の時刻に合わせる
        for (let k = 0; k < nt; k++) { num[k] += q * cin[k]; den[k] += q; }
      }
      if (vex[n]) { const [org, frac] = vex[n], q = frac * this.terrQ.lung, cv = C[org + '_v']; for (let k = 0; k < nt; k++) { num[k] += q * cv[k]; den[k] += q; } }
      if (n === injSite) for (let k = 0; k < nt; k++) { num[k] += inj.concentration * rc[k]; den[k] += rtot[k]; }
    });
    const spread = (root, src) => {
      const stack = [[root, 0]];
      while (stack.length) {
        const [n, d] = stack.pop(), sg = segs.get(n);
        rows.set(n, shift(src, t, d));
        for (const c of sg.children) if (segs.get(c).isDist) stack.push([c, d + segs.get(c).s_j / sg.vel]);
      }
    };
    for (const [root, src] of this.distRoots()) spread(root, C[src || 'arterial']);
    if (this.portalRoot) { const vp = segs.get(this.portalRoot); for (const c of this.pob()) rows.set(c, shift(rows.get(this.portalRoot), t, this.timeFrom(vp, 0) - this.timeFrom(vp, segs.get(c).s_j))); }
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
    // 注入中は末梢が「血流 Q + 注入速度 R × β」まで受け入れる。R がそれを超えると超えた分が逆流する
    const qTip = this.flowAt(tip, tipS), cTip = zeros(nt), B = DISTAL_COMPLIANCE;
    for (let k = 0; k < nt; k++) cTip[k] = rc[k] > 0 ? inj.concentration * Math.min(1, rc[k] / (qTip + B * rc[k])) : 0;
    const addTo = (n, arr) => { const r = rows.get(n); for (let k = 0; k < nt; k++) r[k] += arr[k]; };
    const spread = (n0, s00, src, d00, skip = null) => {
      const stack = [[n0, s00, d00]];
      while (stack.length) {
        const [n, s0, d0] = stack.pop(), sg = segs.get(n);
        addTo(n, shift(src, t, d0 - s0 / sg.vel));
        for (const c of sg.children) { const cs = segs.get(c); if (cs.isDist && c !== skip && cs.s_j >= s0 - 1e-6) stack.push([c, 0, d0 + (cs.s_j - s0) / sg.vel]); }
      }
    };
    spread(tip, tipS, cTip, 0); mask.set(tip, tipS / st.vel);
    const info = { q_tip: qTip, reflux: false };
    const excess = rc.map(v => Math.max(v * (1 - B) - qTip, 0)), exMax = Math.max(...excess);
    info.q_accept = qTip / (1 - B);                     // これを超える注入速度で逆流
    if (exMax > 0 && st.parent && segs.get(st.parent).isDist) {
      // 逆流した造影剤は親血管の順行性の血流に押し戻され、分岐部の少し手前から下流（兄弟の枝・親の続き）へ流れる
      const par = segs.get(st.parent), s0 = Math.max(0, st.s_j - 0.005);
      const qDown = Math.max(this.flowAt(par.name, s0) - st.flow, 0.3);
      const cRef = excess.map(e => inj.concentration * e / (e + qDown));
      spread(par.name, s0, cRef, tipS / st.vel, tip); mask.set(tip, -1e3);   // 逆流分は先端の血管自身には足さない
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
      out[terr] = shift(o, t, TISSUE_TRANSIT[org] || 0); tissueC[terr] = tm;
    };
    for (const [terr, cin] of Object.entries(terrIn)) if (terr !== 'liver') organ(terr, cin);
    const vex = this.meta.venous_extra || {};
    const startIn = (n, num, den) => {
      for (const [terr, q] of this.drainQ.get(n) || []) { if (out[terr]) for (let k = 0; k < nt; k++) num[k] += q * out[terr][k]; for (let k = 0; k < nt; k++) den[k] += q; }
      if (vex[n]) { const q = vex[n][1] * this.terrQ.lung; for (let k = 0; k < nt; k++) den[k] += q; }
    };
    let portalIn = zeros(nt), qPortal = 0;
    if (this.portalRoot) {
      const endP = this._collect([this.portalRoot], t, rows, startIn);
      const vp = segs.get(this.portalRoot);
      for (const c of this.pob()) {
        rows.set(c, shift(rows.get(this.portalRoot), t, this.timeFrom(vp, 0) - this.timeFrom(vp, segs.get(c).s_j)));
        const e = shift(rows.get(c), t, segs.get(c).T), f = segs.get(c).flow;
        for (let k = 0; k < nt; k++) portalIn[k] += f * e[k];
        qPortal += f;
      }
      if (!this.pob().length) { const e = endP.get(this.portalRoot); portalIn = e.map(v => v * vp.flow); qPortal = vp.flow; }
    }
    const qHa = this.terrQ.liver, cinL = zeros(nt), hin = terrIn.liver;
    for (let k = 0; k < nt; k++) cinL[k] = ((hin ? hin[k] : 0) * qHa + portalIn[k]) / (qHa + qPortal);
    if (cinL.some(v => v !== 0)) organ('liver', cinL, qHa + qPortal);
    const sysRoots = [...segs.values()].filter(s => (s.kind === 'V' || s.kind === 'PV') && s.parent && segs.get(s.parent).kind === 'H').map(s => s.name);
    const endS = this._collect(sysRoots, t, rows, startIn);
    const ra = zeros(nt);
    for (const n of sysRoots) if (segs.get(n).kind === 'V') { const e = endS.get(n), f = segs.get(n).flow; for (let k = 0; k < nt; k++) ra[k] += f * e[k] / this.terrQ.lung; }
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

  // ---------------- 表示値と LUT ----------------
  toRows(t, out, modality, kvp = 120, mri = null) {
    // LUT（幅 = 時刻数, 高さ = 行数, RGBA float）: R=表示値 G=ボーラス前縁 B=先端マスク A=造影前の値
    const names = this.rowNames, nr = names.length, nt = t.length, dt = t[1] - t[0];
    const lut = new Float32Array(nr * nt * 4), base = new Float64Array(nr), mask = new Float64Array(nr).fill(-1e3);
    const gmax = new Float64Array(nr), d = new Float64Array(nt), empty = zeros(nt);
    let k_hu = 1, xf = 1, b0, r1, tr, fa, t1b, sRef;
    if (modality === 'CT') { k_hu = HU_PER_MGI[kvp] ?? 25; xf = 1 / k_hu; }
    else if (modality === 'MRI') { ({ field: b0, r1, tr, flip: fa } = mri); t1b = BLOOD_T1[b0]; sRef = mriSignal(0, t1b, r1, tr, fa)[1]; xf = 0; }
    for (let i = 0; i < nr; i++) {
      const n = names[i], isT = n.startsWith('tissue:');
      const c = (isT ? out.tissue[n.slice(7)] : out.rows.get(n)) || empty;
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
    const row = i => { const a = new Float64Array(nt); for (let k = 0; k < nt; k++) a[k] = lut[(i * nt + k) * 4]; return a; };
    const front = i => { const a = new Float64Array(nt); for (let k = 0; k < nt; k++) a[k] = lut[(i * nt + k) * 4 + 1]; return a; };
    return { t, names, nt, nr, lut, mask, base, xrayFactor: xf, row, front };
  }

  // ---------------- カテーテル ----------------
  catheterTargets() { return [...this.segs.values()].filter(s => s.kind === 'A').map(s => s.name); }
  catheterMenu(minR = 0.0011) { return [...this.segs.values()].filter(s => s.kind === 'A' && mean(s.r) >= minR).map(s => s.name); }
  pickableArtery(sg) { return sg.kind === 'A' && mean(sg.r) >= 0.0006; }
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
