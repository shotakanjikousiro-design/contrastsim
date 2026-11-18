// worker.js ― 造影剤動態の計算を UI と別スレッドで行う（スライダー操作を止めないため）
import { Patient, Injection, PKModel, MRI_AGENTS } from './pk.js';
import { Network } from './network.js';

let net = null;

self.onmessage = async (ev) => {
  const m = ev.data;
  if (m.type === 'init') {
    const data = m.text ? JSON.parse(m.text) : await (await fetch(m.url)).json();
    net = new Network(data);
    self.postMessage({ type: 'ready' });
    return;
  }
  if (m.type === 'compute' && net) {
    const t0 = performance.now();
    try {
      const r = compute(m.params);
      r.ms = performance.now() - t0;
      self.postMessage(Object.assign({ type: 'result', id: m.id, modality: m.params.modality }, r), [r.lut.buffer, r.vel.buffer]);
    } catch (e) {
      self.postMessage({ type: 'error', id: m.id, message: String(e && e.stack || e) });
    }
  }
};

function compute(P) {
  const pt = new Patient(P.patient), co = pt.cardiacOutput();
  const isEOB = P.modality === 'MRI' && MRI_AGENTS[P.mri.agent].hep;
  const pkm = new PKModel(pt, isEOB);
  let rows, info = {}, tMax, dt;
  if (P.modality === 'ANGIO') {
    tMax = P.angio.tmax; dt = Math.max(0.05, tMax / 1000);
    net.computeFlows(co);
    const tip = net.segs.has(P.angio.tip) ? P.angio.tip : net.meta.key_segments.celiac;
    const inj = new Injection(P.angio.conc, P.angio.rate, P.angio.volume, 0, 0.5);
    const out = net.rowsAngio(pkm, tip, P.angio.pos * net.segs.get(tip).L, inj, tMax, dt);
    rows = net.toRows(out.t, out, 'ANGIO');
    info = out.info;
  } else {
    tMax = isEOB ? 1500 : 300; dt = isEOB ? 1.5 : 0.5;
    const conc = P.modality === 'MRI' ? MRI_AGENTS[P.mri.agent].conc : P.conc;
    const inj = new Injection(conc, P.rate, P.volume, P.flush ? P.flushVol : 0, 0);
    const site = net.meta.injection_sites[P.side];
    net.computeFlows(co, site, inj.rate);
    const res = pkm.simulate(inj, tMax, dt, net.timeToRoot(site));
    const out = net.rowsIV(res, inj, site);
    const ag = MRI_AGENTS[P.mri.agent];
    const mri = { field: P.mri.field, r1: P.mri.field < 2 ? ag.r15 : ag.r3, tr: P.mri.tr / 1000, flip: P.mri.flip };
    rows = net.toRows(res.t, out, P.modality, P.kvp, mri);
    info = { iodine_g: P.conc * P.volume / 1000, mgi_kg: P.conc * P.volume / pt.weight_kg, idr: P.conc * P.rate / 1000,
             gd_mmol: conc * P.volume, gd_mmol_kg: conc * P.volume / pt.weight_kg, dur: inj.duration };
  }
  const vel = new Float32Array(net.segs.size);
  let i = 0; for (const sg of net.segs.values()) vel[i++] = sg.vel;
  return { lut: rows.lut, nt: rows.nt, nr: rows.nr, dt, tMax, xrayFactor: rows.xrayFactor, vel, info,
           patient: { co: co * 0.06, bv: pt.bloodVolume() / 1000, bsa: pt.bsa() } };
}
