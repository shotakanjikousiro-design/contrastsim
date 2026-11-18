// app.js ― 画面の操作・計算スレッドとのやり取り・再生
import * as THREE from 'three';
import { Network } from './network.js';
import { MRI_AGENTS } from './pk.js';
import { Viewer, ISO } from './viewer.js';
import { TdcChart, SERIES_COLORS, fmt } from './chart.js';

const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];

// ------------------------------------------------------------------ 入力欄の定義
// key: [ラベル, 最小, 最大, 刻み, 単位, 種類]  種類: sim=再計算 / disp=表示のみ / cath=カテーテル / view=視点 / none
const FIELDS = {
  winLevel: ['WL（中心）', -200, 600, 1, '', 'disp'], winWidth: ['WW（幅）', 1, 2000, 1, '', 'disp'],
  mu: ['ヨード減弱係数', 1, 40, 0.5, 'cm²/g', 'disp'], dsaGain: ['DSA の強調', 1, 8, 0.5, '倍', 'disp'],
  wallOpacity: ['血管壁の濃さ', 0, 1, 0.01, '', 'disp'], organOpacity: ['臓器の濃さ', 0, 1, 0.01, '', 'disp'],
  boneOpacity: ['骨の濃さ', 0, 1, 0.01, '', 'disp'], mottle: ['前縁の乱れ', 0, 1.5, 0.05, '', 'disp'],
  rate: ['注入速度', 0.1, 10, 0.1, 'mL/s', 'sim'], volume: ['注入量', 1, 200, 0.5, 'mL', 'sim'],
  duration: ['注入時間', 0.5, 150, 0.1, 's', 'sim'],
  doseMgI: ['ヨード用量', 200, 800, 10, 'mgI/kg', 'none'], doseMmol: ['Gd 用量', 0.01, 0.3, 0.005, 'mmol/kg', 'none'],
  doseDur: ['注入時間', 2, 60, 1, 's', 'none'],
  flushVol: ['後押し量', 0, 100, 1, 'mL', 'sim'],
  tr: ['TR', 2, 20, 0.1, 'ms', 'sim'], flip: ['フリップ角', 2, 60, 1, '°', 'sim'],
  cathPos: ['血管内の位置', 0, 1, 0.01, '', 'cath'], fr: ['カテーテル径', 3, 8, 1, 'Fr', 'cathView'],
  aConc: ['ヨード濃度', 100, 370, 10, 'mgI/mL', 'sim'], aRate: ['注入速度', 0.5, 30, 0.5, 'mL/s', 'sim'],
  aVolume: ['注入量', 1, 60, 1, 'mL', 'sim'], aTmax: ['撮影時間', 5, 60, 1, 's', 'sim'],
  weight: ['体重', 20, 150, 1, 'kg', 'sim'], height: ['身長', 100, 210, 1, 'cm', 'sim'],
  ci: ['心係数', 0.8, 6, 0.1, 'L/min/m²', 'sim'], egfr: ['eGFR', 5, 150, 1, '', 'sim'], hct: ['ヘマトクリット', 0.2, 0.6, 0.01, '', 'sim'],
  lao: ['LAO(+)/RAO(−)', -180, 180, 1, '°', 'view'], cra: ['CRA(+)/CAU(−)', -60, 60, 1, '°', 'view'],
};
const WIN_PRESETS = {
  CT: [['CTA（血管）', 150, 600], ['腹部', 40, 400], ['肝臓', 70, 170], ['広め', 300, 1500]],
  MRI: [['標準', 5, 10], ['狭め', 3, 6], ['広め', 8, 16]],
};
const REF = { CT: 350, MRI: 8, ANGIO: 120 }, TISSUE_GAIN = { CT: 2.5, MRI: 2.5, ANGIO: 12 };
const UNIT = { CT: 'CT 値 HU', MRI: '相対信号（造影前の血液 = 1）', ANGIO: 'ヨード濃度 mgI/mL' };

const S = {
  modality: 'CT', display: 'COLOR', conc: 350, agent: 'gadobutrol', field: 3, side: 'R', kvp: 120,
  flush: true, flushVol: 30, tr: 4, flip: 15, lock: 'duration',
  inj: { CT: { rate: 3.5, volume: 100, duration: 100 / 3.5 }, MRI: { rate: 2, volume: 6.5, duration: 3.25 } },
  win: { CT: [150, 600], MRI: [5, 10] }, doseDurM: { CT: 30, MRI: 4 },
  mu: 15, dsaGain: 3, subtract: true, invert: false, showParticles: true, pulmByType: false, wallOpacity: 0.6, organOpacity: 0.22,
  boneOpacity: 0.35, mottle: 0.6, laminar: true, showBones: true, showOrgans: true, showSkin: false, contrast: [1, 0.85, 0.25],
  tip: null, cathPos: 0.3, access: 'FEMORAL_R', fr: 4, aConc: 300, aRate: 5, aVolume: 25, aTmax: 20, autoPreset: true,
  weight: 65, height: 165, sex: 'M', ci: 3.0, egfr: 90, hct: 0.42, doseMgI: 600, doseMmol: 0.1, lao: 0, cra: 0,
  selected: null, selS: 0, clickMode: 'tip',
};
const get = k => k === 'rate' || k === 'volume' || k === 'duration' ? S.inj[S.modality === 'ANGIO' ? 'CT' : S.modality][k]
  : k === 'winLevel' ? S.win[S.modality === 'MRI' ? 'MRI' : 'CT'][0] : k === 'winWidth' ? S.win[S.modality === 'MRI' ? 'MRI' : 'CT'][1]
  : k === 'doseDur' ? S.doseDurM[S.modality === 'MRI' ? 'MRI' : 'CT'] : S[k];
const put = (k, v) => {
  const m = S.modality === 'MRI' ? 'MRI' : 'CT';
  if (k === 'rate' || k === 'volume' || k === 'duration') S.inj[m][k] = v;
  else if (k === 'winLevel') S.win[m][0] = v; else if (k === 'winWidth') S.win[m][1] = v;
  else if (k === 'doseDur') S.doseDurM[m] = v; else S[k] = v;
};

let net, viewer, chart, worker, R = null, simT = 0, playing = true, speed = 4, loopOn = true;
let busy = false, pending = false, reqId = 0, rowOf = {}, K = {};
const fieldEls = {};

// ------------------------------------------------------------------ 起動
async function boot() {
  const fill = $('#ld-fill'), txt = $('#ld-text');
  const gl = document.createElement('canvas').getContext('webgl2');
  if (!gl) { txt.textContent = 'このブラウザでは WebGL2 が使えません。Chrome / Edge / Safari / Firefox の最新版でお試しください。'; return; }
  let loaded = [0, 0], total = [1.9e6, 6.1e6];
  const prog = () => { fill.style.width = (100 * (loaded[0] + loaded[1]) / (total[0] + total[1])).toFixed(0) + '%'; };
  try {
    const text = await fetchText('data/vessels.json', (a, b) => { loaded[0] = a; if (b) total[0] = b; prog(); });
    const data = JSON.parse(text);
    net = new Network(data); K = data.meta.key_segments;
    rowOf = Object.fromEntries(net.rowNames.map((n, i) => [n, i]));
    S.tip = K.celiac;
    worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
    worker.onmessage = onWorker;
    worker.postMessage({ type: 'init', text });
    viewer = new Viewer($('#view'), net);
    chart = new TdcChart($('#chart'), $('#chart-legend'), $('#chart-tip'));
    chart.onSeek = t => { simT = t; showTime(); };
    viewer.onCamera = syncCarmFromCamera;
    buildUI();
    applyDisplay();
    window.__cs = { viewer, net, S, get R() { return R; } };   // デバッグ用
    viewer.setCarm(0, 0, ISO, 1.55);
    await viewer.loadModels((a, b) => { loaded[1] = a; total[1] = b; prog(); });
    applyDisplay();
    txt.textContent = '計算中…';
    requestAnimationFrame(loop);
  } catch (e) {
    console.error(e); txt.textContent = '読み込みに失敗しました: ' + e.message;
  }
}
async function fetchText(url, onProg) {
  const res = await fetch(url); if (!res.ok) throw new Error(url + ' ' + res.status);
  const total = +res.headers.get('content-length') || 0, rd = res.body.getReader(), chunks = []; let n = 0;
  for (;;) { const { done, value } = await rd.read(); if (done) break; chunks.push(value); n += value.length; onProg(n, total > n ? total : 0); }
  return new TextDecoder().decode(await new Blob(chunks).arrayBuffer());
}

// ------------------------------------------------------------------ 計算スレッド
function params() {
  const inj = S.inj[S.modality === 'MRI' ? 'MRI' : 'CT'];
  return {
    modality: S.modality, side: S.side, kvp: S.kvp, conc: S.conc, rate: inj.rate, volume: inj.volume,
    flush: S.flush, flushVol: S.flushVol,
    patient: { weight_kg: S.weight, height_cm: S.height, sex: S.sex, cardiac_index: S.ci, egfr: S.egfr, hematocrit: S.hct },
    mri: { agent: S.agent, field: S.field, tr: S.tr, flip: S.flip },
    angio: { tip: S.tip, pos: S.cathPos, conc: S.aConc, rate: S.aRate, volume: S.aVolume, tmax: S.aTmax },
  };
}
function compute() {
  if (!worker) return;
  if (busy) { pending = true; return; }
  busy = true; worker.postMessage({ type: 'compute', id: ++reqId, params: params() });
}
function onWorker(ev) {
  const m = ev.data;
  if (m.type === 'ready') { compute(); return; }
  if (m.type === 'error') { console.error(m.message); busy = false; return; }
  if (m.type !== 'result') return;
  busy = false;
  if (pending) { pending = false; compute(); }
  if (m.modality !== S.modality) return;            // 途中でモダリティが変わった古い結果は捨てる
  R = m;
  viewer.setResult(m);
  $('#time').max = m.tMax;
  if (simT > m.tMax) simT = 0;
  $('#loading').classList.add('done');
  updateSeries(); updateInfo(); showTime();
}

// ------------------------------------------------------------------ 値の取り出し（LUT: 行×時刻×RGBA）
function valueAt(row, t) {
  if (!R) return 0;
  const px = Math.min(Math.max(t / R.dt, 0), R.nt - 1), i0 = Math.floor(px), i1 = Math.min(i0 + 1, R.nt - 1), f = px - i0;
  const o = row * R.nt * 4, L = R.lut, base = R.modality === 'ANGIO' ? 0 : L[o + 3];
  return base + L[o + i0 * 4] * (1 - f) + L[o + i1 * 4] * f;
}
function rowSeries(row, delay = 0) {
  const a = new Float32Array(R.nt);
  for (let k = 0; k < R.nt; k++) a[k] = valueAt(row, k * R.dt - delay);
  return a;
}
let SERIES = [];
function seriesDefs() {
  const jp = n => (net.segs.get(n) || {}).jp || n;
  let defs;
  if (S.modality === 'ANGIO') {
    const tip = net.segs.get(S.tip), d = S.cathPos * tip.L / Math.max(viewer.vel ? viewer.vel[tip.row] : 0.1, 1e-3);
    defs = [['カテ先: ' + jp(S.tip), S.tip, d], ['門脈', K.v_portal], ['肝実質', 'tissue:liver'], ['脾臓', 'tissue:spleen'],
      ['右腎', 'tissue:kidney_R'], ['下大静脈', K.ivc_infra]];
  } else {
    defs = [['肺動脈幹', K.pa_trunk], ['腹部大動脈', K.aorta_abd], ['門脈', K.v_portal], ['肝実質', 'tissue:liver'],
      ['右腎', 'tissue:kidney_R'], ['脾臓', 'tissue:spleen']];
  }
  if (S.selected && S.selected !== S.tip) defs.push(['選択: ' + jp(S.selected), S.selected, S.selS / Math.max(viewer.vel[net.segs.get(S.selected).row], 1e-3), true]);
  return defs.filter(d => rowOf[d[1]] !== undefined);
}
function updateSeries() {
  if (!R) return;
  SERIES = seriesDefs().map((d, i) => ({ label: d[0], row: rowOf[d[1]], delay: d[2] || 0, color: SERIES_COLORS[i], dash: !!d[3] }));
  for (const s of SERIES) s.values = rowSeries(s.row, s.delay);
  chart.setData(SERIES, R.dt, R.nt, UNIT[R.modality], R.tMax);
  $('#chart-title').textContent = '時間-濃度曲線（' + UNIT[R.modality] + '）';
  const tb = $('#peaks tbody'); tb.innerHTML = '';
  for (const s of SERIES) {
    let k = 0; for (let i = 1; i < s.values.length; i++) if (s.values[i] > s.values[k]) k = i;
    s.peak = [s.values[k], k * R.dt];
    const tr = document.createElement('tr');
    tr.innerHTML = `<td><i style="background:${s.color}"></i>${s.label}</td><td class="cur"></td><td>${fmt(s.peak[0])}</td><td>${s.peak[1].toFixed(1)} s</td>`;
    tb.append(tr); s.cell = tr.querySelector('.cur');
  }
  updateCurrent(true);
}
let lastCur = 0;
function updateCurrent(force = false) {
  if (!R) return;
  const now = performance.now(); if (!force && now - lastCur < 120) return; lastCur = now;
  for (const s of SERIES) s.cell.textContent = fmt(valueAt(s.row, simT - s.delay));
  updatePickHud();
}

// ------------------------------------------------------------------ 情報表示
function updateInfo() {
  if (!R) return;
  const p = R.patient, i = R.info;
  $('#pt-info').innerHTML = `体表面積 ${p.bsa.toFixed(2)} m² ／ 心拍出量 ${p.co.toFixed(1)} L/min<br>循環血液量 ${p.bv.toFixed(1)} L`;
  if (S.modality === 'CT') {
    $('#inj-info').innerHTML = `総ヨード量 ${i.iodine_g.toFixed(1)} g（${i.mgi_kg.toFixed(0)} mgI/kg）<br>ヨード注入速度 ${i.idr.toFixed(2)} gI/s ／ 注入時間 ${i.dur.toFixed(1)} s`;
  } else if (S.modality === 'MRI') {
    const ag = MRI_AGENTS[S.agent];
    $('#inj-info').innerHTML = `Gd 量 ${i.gd_mmol.toFixed(2)} mmol（${i.gd_mmol_kg.toFixed(3)} mmol/kg、標準 ${ag.dose} mmol/kg）<br>注入時間 ${i.dur.toFixed(1)} s`
      + (ag.hep ? '<br>肝細胞相（約 20 分）まで計算しています' : '');
  } else {
    const ratio = S.aRate / i.q_tip;
    let h = `先端の血流 ${i.q_tip.toFixed(1)} mL/s ／ 注入速度 ${S.aRate} mL/s（血流の ${ratio.toFixed(1)} 倍）`;
    if (i.reflux) h += `<br><span class="warn">注入速度が先端の血流を上回り、造影剤が手前の血管へ逆流しています（注入の約 ${(100 * i.reflux_ratio).toFixed(0)}%）</span>`;
    if (viewer.cathLen) h += `<br>カテーテル挿入長 約 ${(viewer.cathLen * 100).toFixed(0)} cm`;
    $('#cath-info').innerHTML = h;
  }
  const ex = $('#extra-info');
  if (S.modality === 'CT') {
    const ao = SERIES.find(s => s.row === rowOf[K.aorta_abd]);
    let k = ao ? ao.values.findIndex(v => v - ao.values[0] >= 100) : -1;
    ex.innerHTML = k >= 0 ? `腹部大動脈が造影前 +100 HU に達する時刻: ${(k * R.dt).toFixed(1)} s（ボーラストラッキングの目安）` : '';
  } else ex.innerHTML = '';
  ex.innerHTML += `<br><span style="color:var(--text-muted)">計算 ${R.ms.toFixed(0)} ms</span>`;
}
function phaseText(t) {
  let start = 0, rate, vol, flush = 0;
  if (S.modality === 'ANGIO') { start = 0.5; rate = S.aRate; vol = S.aVolume; }
  else { const j = S.inj[S.modality]; rate = j.rate; vol = j.volume; flush = S.flush ? S.flushVol : 0; }
  const t1 = start + vol / rate, t2 = t1 + flush / rate;
  if (t < start) return '注入前';
  if (t < t1) return `<span class="inj">● 造影剤 注入中</span> ${rate} mL/s（${((t - start) * rate).toFixed(1)} / ${vol} mL）`;
  if (t < t2) return `<span class="inj">○ 生理食塩水 後押し中</span>`;
  return `注入終了から ${(t - t2).toFixed(1)} s`;
}
function updatePickHud() {
  const el = $('#hud-pick'); let h = '';
  if (S.modality === 'ANGIO' && S.tip) {
    const sg = net.segs.get(S.tip);
    h += `カテ先 <b>${sg.jp || sg.name}</b>`;
  }
  if (S.selected) {
    const sg = net.segs.get(S.selected), s = SERIES.find(x => x.dash);
    h += (h ? '<br>' : '') + `<b>${sg.jp || sg.name}</b>` + (s ? `　${fmt(valueAt(s.row, simT - s.delay))} ${R.modality === 'CT' ? 'HU' : R.modality === 'ANGIO' ? 'mgI/mL' : ''}` : '');
  }
  el.innerHTML = h;
}
function showTime() {
  $('#hud-time').textContent = `t = ${simT.toFixed(1)} s`;
  $('#hud-phase').innerHTML = phaseText(simT);
  $('#time').value = simT;
  chart.setTime(simT);
  updateCurrent();
}

// ------------------------------------------------------------------ 表示パラメータ
function applyDisplay() {
  const m = S.modality, [wl, ww] = S.win[m === 'MRI' ? 'MRI' : 'CT'];
  viewer.setDisplay({
    winLow: wl - ww / 2, winWidth: ww, ref: REF[m], tissueGain: TISSUE_GAIN[m], mu: S.mu * (S.subtract ? S.dsaGain : 1), laminar: S.laminar, mottle: S.mottle,
    subtract: S.subtract, invert: S.invert, contrast: S.contrast, wallOpacity: S.wallOpacity, pulmByType: S.pulmByType,
    boneOpacity: S.boneOpacity, organOpacity: S.organOpacity, showBones: S.showBones, showOrgans: S.showOrgans,
    showSkin: S.showSkin || (S.display === 'XRAY' && !S.subtract), showParticles: S.showParticles,
  });
  viewer.setMode(S.display);
  $('#fov-mask').hidden = S.display !== 'XRAY';
  updateCarmHud();
}
function updateCarmHud() {
  const el = $('#hud-carm');
  if (S.display !== 'XRAY' && S.modality !== 'ANGIO') { el.textContent = ''; return; }
  const a = Math.round(S.lao), c = Math.round(S.cra);
  el.textContent = `${a >= 0 ? 'LAO' : 'RAO'} ${Math.abs(a)}°　${c >= 0 ? 'CRA' : 'CAU'} ${Math.abs(c)}°`;
}

// ------------------------------------------------------------------ カテーテル
function base(n) { return n.split('#')[0]; }
function presetFor(n) {
  const P = net.meta.angio_presets, b = base(n);
  return P[n] || P[b] || P[b.replace(/\.(r|l)$/, '')];
}
function updateCatheter() {
  if (S.modality !== 'ANGIO') { viewer.setCatheter(null); viewer.cathLen = 0; return; }
  const [aseg, af] = net.meta.access_sites[S.access], as = net.segs.get(aseg), tip = net.segs.get(S.tip);
  let path = null;
  try { path = net.catheterPath(aseg, af * as.L, S.tip, S.cathPos * tip.L); } catch (e) { console.warn(e); }
  viewer.setCatheter(path, S.fr / 3);
  let L = 0; if (path) for (let i = 1; i < path.length; i++) L += Math.hypot(path[i][0] - path[i - 1][0], path[i][1] - path[i - 1][1], path[i][2] - path[i - 1][2]);
  viewer.cathLen = L;
}
function setTip(name, pos = null, fromClick = false) {
  const prevBase = S.tip ? base(S.tip) : null;
  S.tip = name; if (pos !== null) S.cathPos = Math.min(1, Math.max(0, pos));
  const sel = $('#target');
  if (![...sel.options].some(o => o.value === name)) {
    const sg = net.segs.get(name), o = new Option(sg.jp || name, name); sel.querySelector('optgroup:last-child').prepend(o);
  }
  sel.value = name;
  if (S.autoPreset && base(name) !== prevBase) {
    const p = presetFor(name);
    if (p) { S.aRate = p[0]; S.aVolume = p[1]; refresh('aRate'); refresh('aVolume'); }
  }
  refresh('cathPos');
  updateCatheter();
  if (fromClick) S.selected = null;
  compute();
}

// ------------------------------------------------------------------ 視点
function syncCarmFromCamera() {
  const [a, c] = viewer.carmAngles(); S.lao = a; S.cra = c; refresh('lao'); refresh('cra'); updateCarmHud();
}
function tipPoint() {
  const sg = net.segs.get(S.tip), sq = S.cathPos * sg.L; let i = 0;
  while (i < sg.s.length - 2 && sg.s[i + 1] < sq) i++;
  return new THREE.Vector3(sg.xyz[3 * i], sg.xyz[3 * i + 1], sg.xyz[3 * i + 2]);
}

// ------------------------------------------------------------------ モダリティ・表示モードの切替
function setModality(m) {
  S.modality = m;
  $$('#modality button').forEach(b => b.classList.toggle('on', b.dataset.mod === m));
  $$('.mod-only').forEach(el => { el.hidden = !el.dataset.modOnly.split(',').includes(m); });
  S.display = m === 'ANGIO' ? 'XRAY' : 'COLOR';
  setSpeed(m === 'ANGIO' ? 1 : (m === 'MRI' && MRI_AGENTS[S.agent].hep) ? 16 : 4);
  $('#clickmode').hidden = m !== 'ANGIO';
  S.selected = null;
  ['rate', 'volume', 'duration', 'winLevel', 'winWidth', 'doseDur'].forEach(refresh);
  buildWinPresets();
  setDisplay(S.display);
  updateCatheter();
  if (m === 'ANGIO') viewer.setCarm(0, 0, tipPoint(), 0.75);
  else viewer.setCarm(0, 0, ISO, 1.55);
  simT = 0; R = null; compute();
}
function setDisplay(d) {
  S.display = d;
  $$('#display button').forEach(b => {
    b.classList.toggle('on', b.dataset.disp === d);
    b.disabled = (S.modality === 'MRI' && b.dataset.disp === 'XRAY') || (S.modality === 'ANGIO' && b.dataset.disp === 'MONO');
  });
  $$('.when').forEach(el => { el.hidden = el.dataset.dispOnly !== d; });
  applyDisplay();
}
function setSpeed(v) { speed = v; $('#speed').value = String(v); }
function buildWinPresets() {
  const box = $('#win-presets'); box.innerHTML = '';
  for (const [lb, l, w] of WIN_PRESETS[S.modality === 'MRI' ? 'MRI' : 'CT']) {
    const b = document.createElement('button'); b.textContent = lb;
    b.onclick = () => { put('winLevel', l); put('winWidth', w); refresh('winLevel'); refresh('winWidth'); applyDisplay(); };
    box.append(b);
  }
  const [lo, hi] = S.modality === 'MRI' ? [0, 30, 0.1] : [-200, 600];
  for (const el of fieldEls.winLevel || []) { el.range.min = lo; el.range.max = hi; el.range.step = S.modality === 'MRI' ? 0.1 : 1; }
  for (const el of fieldEls.winWidth || []) { el.range.min = S.modality === 'MRI' ? 0.5 : 1; el.range.max = S.modality === 'MRI' ? 40 : 2000; el.range.step = S.modality === 'MRI' ? 0.1 : 1; }
}

// ------------------------------------------------------------------ UI 構築
function refresh(k) {
  for (const el of fieldEls[k] || []) {
    const v = get(k), st = FIELDS[k][3];
    el.range.value = v;
    el.num.value = +v.toFixed(st < 0.01 ? 3 : st < 0.1 ? 2 : st < 1 ? 1 : 0);
  }
}
function onField(k, v) {
  const [, lo, hi] = FIELDS[k];
  if (!isFinite(v)) return;
  if (k !== 'winLevel' && k !== 'winWidth') v = Math.min(hi, Math.max(lo, v));
  put(k, v);
  // 注入速度 × 注入時間 = 注入量 を保つ
  if (k === 'rate' || k === 'volume' || k === 'duration') {
    const j = S.inj[S.modality === 'MRI' ? 'MRI' : 'CT'];
    if (S.lock === 'duration') { if (k === 'duration') j.rate = j.volume / j.duration; else j.duration = j.volume / j.rate; }
    else { if (k === 'volume') j.rate = j.volume / j.duration; else j.volume = j.rate * j.duration; }
    j.volume = Math.min(200, j.volume); j.rate = Math.min(10, Math.max(0.1, j.rate));
    ['rate', 'volume', 'duration'].forEach(x => { if (x !== k) refresh(x); });
  }
  const kind = FIELDS[k][5];
  if (kind === 'sim') compute();
  else if (kind === 'disp') applyDisplay();
  else if (kind === 'cath') { updateCatheter(); compute(); }
  else if (kind === 'cathView') updateCatheter();
  else if (kind === 'view') { viewer.setCarm(S.lao, S.cra); updateCarmHud(); }
}
function buildUI() {
  for (const box of $$('[data-fields]')) for (const k of box.dataset.fields.split(',')) {
    const [label, lo, hi, st, unit] = FIELDS[k];
    const row = document.createElement('label'); row.className = 'row';
    row.innerHTML = `<span>${label}</span><input type="range" min="${lo}" max="${hi}" step="${st}"><input type="number" min="${lo}" max="${hi}" step="${st}"><em>${unit}</em>`;
    const range = row.querySelector('[type=range]'), num = row.querySelector('[type=number]');
    range.addEventListener('input', () => { onField(k, +range.value); num.value = range.value; });
    num.addEventListener('change', () => { onField(k, +num.value); refresh(k); });
    box.append(row);
    (fieldEls[k] ||= []).push({ range, num });
  }
  Object.keys(fieldEls).forEach(refresh);
  for (const cb of $$('[data-bool]')) {
    const k = cb.dataset.bool; cb.checked = !!S[k];
    cb.addEventListener('change', () => {
      S[k] = cb.checked;
      if (k === 'flush') compute(); else if (k === 'autoPreset') { if (S.autoPreset) { const p = presetFor(S.tip); if (p) { S.aRate = p[0]; S.aVolume = p[1]; refresh('aRate'); refresh('aVolume'); compute(); } } }
      else applyDisplay();
    });
  }
  const sel = (id, k, conv = v => v, after = compute) => { const el = $(id); el.value = String(S[k]); el.addEventListener('change', () => { S[k] = conv(el.value); after(); }); };
  sel('#conc', 'conc', Number); sel('#kvp', 'kvp', Number); sel('#side', 'side'); sel('#sex', 'sex'); sel('#field', 'field', Number);
  sel('#access', 'access', v => v, () => { updateCatheter(); updateInfo(); });
  const ag = $('#agent');
  for (const [k, a] of Object.entries(MRI_AGENTS)) ag.append(new Option(a.jp, k));
  ag.value = S.agent;
  ag.addEventListener('change', () => {
    S.agent = ag.value; const a = MRI_AGENTS[S.agent];
    S.doseMmol = a.dose; refresh('doseMmol');
    const j = S.inj.MRI; j.volume = +(a.dose * S.weight / a.conc).toFixed(1); j.rate = a.hep ? 1 : 2; j.duration = j.volume / j.rate;
    ['rate', 'volume', 'duration'].forEach(refresh);
    setSpeed(a.hep ? 16 : 4); simT = 0; compute();
  });
  $$('input[name=lock]').forEach(r => r.addEventListener('change', () => { S.lock = r.value; }));
  $('#apply-dose').addEventListener('click', () => {
    const m = S.modality === 'MRI' ? 'MRI' : 'CT', j = S.inj[m], T = S.doseDurM[m];
    j.volume = m === 'CT' ? S.doseMgI * S.weight / S.conc : S.doseMmol * S.weight / MRI_AGENTS[S.agent].conc;
    j.volume = Math.min(200, +j.volume.toFixed(1)); j.duration = T; j.rate = Math.min(10, j.volume / T);
    j.duration = j.volume / j.rate;
    ['rate', 'volume', 'duration'].forEach(refresh); compute();
  });
  $('#contrastColor').addEventListener('input', e => {
    const c = new THREE.Color(e.target.value); S.contrast = [c.r, c.g, c.b]; applyDisplay();
  });
  // カテーテル先端の候補
  const tg = $('#target'), og1 = document.createElement('optgroup'), og2 = document.createElement('optgroup');
  og1.label = 'よく使う血管'; og2.label = 'すべての動脈（太さ順ではなく名前順）';
  const seen = new Set();
  for (const key of Object.keys(net.meta.angio_presets)) for (const [n, sg] of net.segs) {
    if (sg.kind !== 'A') continue;
    const b = base(n);
    if ((n === key || b === key || b.replace(/\.(r|l)$/, '') === key) && !seen.has(b)) { seen.add(b); og1.append(new Option(sg.jp || n, n)); }
  }
  const all = net.catheterMenu().map(n => net.segs.get(n)).sort((a, b) => (a.jp || a.name).localeCompare(b.jp || b.name, 'ja'));
  for (const sg of all) og2.append(new Option(sg.jp || sg.name, sg.name));
  tg.append(og1, og2); tg.value = S.tip;
  tg.addEventListener('change', () => { setTip(tg.value); viewer.focus(tipPoint()); });
  // ボタン類
  $$('#modality button').forEach(b => b.addEventListener('click', () => { if (b.dataset.mod !== S.modality) setModality(b.dataset.mod); }));
  $$('#display button').forEach(b => b.addEventListener('click', () => setDisplay(b.dataset.disp)));
  $$('[data-view]').forEach(b => b.addEventListener('click', () => { const [a, c] = b.dataset.view.split(',').map(Number); viewer.setCarm(a, c); }));
  $('#v-tip').onclick = () => viewer.focus(tipPoint(), 0.45);
  $('#v-torso').onclick = () => viewer.setCarm(0, 0, ISO, 1.55);
  $('#v-body').onclick = () => viewer.setCarm(0, 0, new THREE.Vector3(0, 0.84, 0.1), 3.6);
  $('#v-head').onclick = () => viewer.setCarm(0, 0, new THREE.Vector3(0, 1.48, 0.08), 0.75);
  $$('#clickmode button').forEach(b => b.addEventListener('click', () => {
    S.clickMode = b.dataset.click; $$('#clickmode button').forEach(x => x.classList.toggle('on', x === b));
  }));
  // 再生
  $('#play').onclick = () => setPlaying(!playing);
  $('#time').addEventListener('input', e => { simT = +e.target.value; showTime(); });
  $('#speed').addEventListener('change', e => { speed = +e.target.value; });
  $('#loop').addEventListener('change', e => { loopOn = e.target.checked; });
  window.addEventListener('keydown', e => {
    if (e.code === 'Space' && !/INPUT|SELECT|TEXTAREA|BUTTON/.test(document.activeElement.tagName)) { e.preventDefault(); setPlaying(!playing); }
  });
  // クリック（ドラッグと区別）で血管を選ぶ／カテ先を移動
  const cv = $('#view'); let down = null;
  cv.addEventListener('pointerdown', e => { down = [e.clientX, e.clientY, performance.now(), e.button]; });
  cv.addEventListener('pointerup', e => {
    if (!down || down[3] !== 0) return;
    const moved = Math.hypot(e.clientX - down[0], e.clientY - down[1]), dt = performance.now() - down[2]; down = null;
    if (moved > 6 || dt > 600) return;
    if (S.modality === 'ANGIO' && S.clickMode === 'tip') {
      const p = viewer.pick(e.clientX, e.clientY, s => s.kind === 'A' && s.r.reduce((a, b) => a + b, 0) / s.r.length >= 0.0006);
      if (p) setTip(p.name, p.s / p.seg.L, true);
    } else {
      const p = viewer.pick(e.clientX, e.clientY);
      if (p) { S.selected = p.name; S.selS = p.s; } else S.selected = null;
      updateSeries();
    }
  });
  buildWinPresets();
  setModalityUIOnly();
  const p0 = presetFor(S.tip); if (p0 && S.autoPreset) { S.aRate = p0[0]; S.aVolume = p0[1]; refresh('aRate'); refresh('aVolume'); }
}
function setModalityUIOnly() {
  $$('.mod-only').forEach(el => { el.hidden = !el.dataset.modOnly.split(',').includes(S.modality); });
  setDisplay(S.display);
}
function setPlaying(p) { playing = p; $('#play').textContent = p ? '❚❚' : '▶'; $('#play').setAttribute('aria-label', p ? '一時停止' : '再生'); }

// ------------------------------------------------------------------ 描画ループ
let last = performance.now();
function loop(now) {
  const dt = Math.min(0.1, (now - last) / 1000); last = now;
  if (playing && R) {
    simT += dt * speed;
    if (simT > R.tMax) { if (loopOn) simT = 0; else { simT = R.tMax; setPlaying(false); } }
    showTime();
  }
  viewer.setTime(simT);
  viewer.frame(simT);
  requestAnimationFrame(loop);
}

boot();
