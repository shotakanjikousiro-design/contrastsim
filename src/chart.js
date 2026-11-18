// chart.js ― 時間-濃度曲線（TDC）。Canvas 2D、ホバーで十字線とツールチップ、クリックでその時刻へ移動
export const SERIES_COLORS = ['#3987e5', '#d95926', '#199e70', '#c98500', '#d55181', '#0ca30c', '#9085e9', '#e66767'];

export class TdcChart {
  constructor(canvas, legendEl, tipEl) {
    this.cv = canvas; this.legend = legendEl; this.tip = tipEl;
    this.series = []; this.dt = 1; this.nt = 0; this.time = 0; this.unit = ''; this.hoverK = null;
    this.onSeek = null;
    canvas.addEventListener('pointermove', e => this._hover(e));
    canvas.addEventListener('pointerleave', () => { this.hoverK = null; this.tip.hidden = true; this.draw(); });
    canvas.addEventListener('pointerdown', e => { const k = this._kAt(e); if (k !== null && this.onSeek) this.onSeek(k * this.dt); });
    new ResizeObserver(() => this.draw()).observe(canvas);
  }
  setData(series, dt, nt, unit, tMax = null) {
    this.series = series; this.dt = dt; this.nt = nt; this.unit = unit; this.tMax = tMax || (nt - 1) * dt;
    this.legend.innerHTML = '';
    for (const s of series) {
      const it = document.createElement('span'); it.className = 'lg';
      it.innerHTML = `<i style="background:${s.color}${s.dash ? ';background:repeating-linear-gradient(90deg,' + s.color + ' 0 4px,transparent 4px 7px)' : ''}"></i>`;
      it.append(document.createTextNode(s.label));
      this.legend.append(it);
    }
    this.draw();
  }
  setTime(t) { this.time = t; this.draw(); }
  _geom() {
    const r = this.cv.getBoundingClientRect();
    return { w: r.width, h: r.height, l: 46, rt: 10, tp: 8, b: 22 };
  }
  _kAt(e) {
    if (!this.nt) return null;
    const g = this._geom(), r = this.cv.getBoundingClientRect(), x = e.clientX - r.left;
    const f = (x - g.l) / (g.w - g.l - g.rt);
    if (f < -0.02 || f > 1.02) return null;
    return Math.round(Math.min(1, Math.max(0, f)) * this.tMax / this.dt);
  }
  _hover(e) {
    this.hoverK = this._kAt(e); this.draw();
    if (this.hoverK === null) { this.tip.hidden = true; return; }
    const k = this.hoverK;
    let html = `<b>${(k * this.dt).toFixed(1)} s</b>`;
    for (const s of this.series) html += `<div><i style="background:${s.color}"></i>${s.label}<span>${fmt(s.values[Math.min(k, s.values.length - 1)])}</span></div>`;
    this.tip.innerHTML = html + `<small>${this.unit}</small>`;
    this.tip.hidden = false;
    const r = this.cv.getBoundingClientRect(), pr = this.cv.parentElement.getBoundingClientRect();
    const x = e.clientX - pr.left, w = this.tip.offsetWidth;
    this.tip.style.left = (x + 14 + w > pr.width ? x - 14 - w : x + 14) + 'px';
    this.tip.style.top = Math.max(4, r.top - pr.top + 6) + 'px';
  }
  draw() {
    const cv = this.cv, g = this._geom(), dpr = Math.min(window.devicePixelRatio || 1, 2);
    if (!g.w || !g.h) return;
    if (cv.width !== Math.round(g.w * dpr) || cv.height !== Math.round(g.h * dpr)) { cv.width = Math.round(g.w * dpr); cv.height = Math.round(g.h * dpr); }
    const c = cv.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0); c.clearRect(0, 0, g.w, g.h);
    if (!this.nt || !this.series.length) return;
    let lo = Infinity, hi = -Infinity;
    const kMax = Math.min(this.nt - 1, Math.round(this.tMax / this.dt));
    for (const s of this.series) for (let k = 0; k <= kMax; k++) { const v = s.values[k]; if (v < lo) lo = v; if (v > hi) hi = v; }
    if (lo > 0 && lo < hi * 0.5) lo = 0;
    const [y0, y1, step] = niceRange(lo, hi);
    const pw = g.w - g.l - g.rt, ph = g.h - g.tp - g.b;
    const X = t => g.l + t / this.tMax * pw, Y = v => g.tp + (1 - (v - y0) / (y1 - y0)) * ph;
    const css = getComputedStyle(cv);
    const muted = css.getPropertyValue('--text-muted') || '#8a8d93', grid = css.getPropertyValue('--grid') || '#2a2d33';
    c.font = '11px system-ui, sans-serif'; c.fillStyle = muted; c.strokeStyle = grid; c.lineWidth = 1;
    c.textAlign = 'right'; c.textBaseline = 'middle';
    for (let v = y0; v <= y1 + step * 1e-6; v += step) {
      const y = Math.round(Y(v)) + 0.5; c.beginPath(); c.moveTo(g.l, y); c.lineTo(g.l + pw, y); c.stroke();
      c.fillText(fmt(v), g.l - 6, y);
    }
    const [, , ts] = niceRange(0, this.tMax, 6);
    c.textAlign = 'center'; c.textBaseline = 'top';
    for (let t = 0; t <= this.tMax + 1e-6; t += ts) {
      const last = t + ts > this.tMax + 1e-6;
      if (last) c.textAlign = 'right';
      c.fillText(t.toFixed(ts < 1 ? 1 : 0) + (last ? ' s' : ''), last ? Math.min(X(t) + 10, g.w - 2) : X(t), g.tp + ph + 5);
    }
    c.save(); c.beginPath(); c.rect(g.l, g.tp - 2, pw, ph + 4); c.clip();
    c.lineWidth = 2; c.lineJoin = 'round';
    for (const s of this.series) {
      c.strokeStyle = s.color; c.setLineDash(s.dash ? [5, 3] : []); c.beginPath();
      const stride = Math.max(1, Math.floor(kMax / (pw * 1.5)));
      for (let k = 0; k <= kMax; k += stride) { const x = X(k * this.dt), y = Y(s.values[k]); k ? c.lineTo(x, y) : c.moveTo(x, y); }
      c.stroke();
    }
    c.setLineDash([]); c.restore();
    // 現在時刻
    const xt = X(Math.min(this.time, this.tMax));
    c.strokeStyle = css.getPropertyValue('--accent') || '#e8eaed'; c.lineWidth = 1.5;
    c.beginPath(); c.moveTo(xt, g.tp); c.lineTo(xt, g.tp + ph); c.stroke();
    if (this.hoverK !== null) {
      const xh = X(this.hoverK * this.dt);
      c.strokeStyle = muted; c.lineWidth = 1; c.setLineDash([3, 3]);
      c.beginPath(); c.moveTo(xh, g.tp); c.lineTo(xh, g.tp + ph); c.stroke(); c.setLineDash([]);
      for (const s of this.series) {
        const v = s.values[Math.min(this.hoverK, s.values.length - 1)];
        c.fillStyle = s.color; c.strokeStyle = css.getPropertyValue('--surface') || '#16181d'; c.lineWidth = 2;
        c.beginPath(); c.arc(xh, Y(v), 4, 0, 2 * Math.PI); c.fill(); c.stroke();
      }
    }
  }
}

export function fmt(v) {
  const a = Math.abs(v);
  if (a < 1e-9) return '0';
  return a >= 100 ? v.toFixed(0) : a >= 10 ? v.toFixed(1) : a >= 1 ? v.toFixed(2) : v.toFixed(3);
}
function niceRange(lo, hi, n = 4) {
  if (!(hi > lo)) { hi = lo + 1; }
  const raw = (hi - lo) / n, p = 10 ** Math.floor(Math.log10(raw)), m = raw / p;
  const step = (m <= 1 ? 1 : m <= 2 ? 2 : m <= 2.5 ? 2.5 : m <= 5 ? 5 : 10) * p;
  return [Math.floor(lo / step) * step, Math.ceil(hi / step) * step, step];
}
