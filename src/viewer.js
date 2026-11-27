// viewer.js ― three.js による 3D 表示（血管チューブ・臓器・骨・カテーテル・流れの粒子）
// 造影の濃さは GPU 側で LUT（行 = 血管の区間/臓器, 列 = 時刻）を引いて決める
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { GLTFLoader } from 'three/addons/loaders/GLTFLoader.js';
import { mergeGeometries } from 'three/addons/utils/BufferGeometryUtils.js';
import { radiusAt } from './network.js';

export const ISO = new THREE.Vector3(0, 1.12, 0.11);      // C アーム回転中心（体幹中央）
const VEL_W = 64;

// ---------------------------------------------------------------- GLSL 共通部
const COMMON = /* glsl */`
uniform highp sampler2D uLut;
uniform highp sampler2D uVel;
uniform int uNt;
uniform float uInvDt, uTime;
uniform int uMode;                       // 0 カラー / 1 白黒(CT・MRI) / 2 X線
uniform int uOD;                         // X 線: 1 = 光学濃度を浮動小数点バッファに足し込む
uniform float uWinLow, uWinWidth, uRef, uXf, uMu, uLaminar, uMottle, uShade, uSub;
uniform vec3 uContrast;
uniform vec3 uKind[7];
uniform float uKindVis[7];
vec4 lutAt(int row, float tau) {
  float px = clamp(tau * uInvDt, 0.0, float(uNt - 1));
  int i0 = int(px);
  int i1 = min(i0 + 1, uNt - 1);
  return mix(texelFetch(uLut, ivec2(i0, row), 0), texelFetch(uLut, ivec2(i1, row), 0), px - float(i0));
}
float velOf(int row) { return texelFetch(uVel, ivec2(row & ${VEL_W - 1}, row >> 6), 0).r; }
`;
const NOISE = /* glsl */`
float hash13(vec3 p) { p = fract(p * 0.1031); p += dot(p, p.zyx + 31.32); return fract((p.x + p.y) * p.z); }
float vnoise(vec3 p) {
  vec3 i = floor(p), f = fract(p); f = f * f * (3.0 - 2.0 * f);
  return mix(mix(mix(hash13(i), hash13(i + vec3(1,0,0)), f.x), mix(hash13(i + vec3(0,1,0)), hash13(i + vec3(1,1,0)), f.x), f.y),
             mix(mix(hash13(i + vec3(0,0,1)), hash13(i + vec3(1,0,1)), f.x), mix(hash13(i + vec3(0,1,1)), hash13(i + vec3(1,1,1)), f.x), f.y), f.z);
}
`;
// 造影値 enh → 色。カラー: 血管色→造影剤色＋発光 / 白黒: WW/WL / X線: Beer–Lambert（円柱の弦長 = 2r·|N·V| を表裏 2 面で）
const SHADE = /* glsl */`
vec4 shadeCol(float enh, float base, float facing, vec3 N, vec3 baseCol, float rad, float gain, float op, float monoOp) {
  if (uMode == 0) {
    float kn = clamp(enh * gain / uRef, 0.0, 1.0);
    float kc = smoothstep(0.05, 0.6, kn);              // 染まり始めたら素早く造影剤の色へ（中間色が長く残らない）
    vec3 c = mix(baseCol, uContrast, kc);
    float diff = 0.28 + 0.55 * facing + 0.17 * max(N.y, 0.0);
    vec3 col = c * diff + vec3(pow(facing, 24.0) * 0.22) + uContrast * kc * 0.85;
    return vec4(col, mix(op, 1.0, kc));
  } else if (uMode == 1) {
    float g = clamp((base + enh - uWinLow) / uWinWidth, 0.0, 1.0);
    return vec4(vec3(g * (1.0 - (1.0 - facing) * uShade) * monoOp), 1.0);
  }
  float A = enh * uXf * uMu * rad * facing;
  return uOD == 1 ? vec4(A, 0.0, 0.0, 0.0) : vec4(vec3(exp(-A)), 1.0);
}
`;

const VESSEL_VS = /* glsl */`
${COMMON}
in float aRow; in float aArc; in float aRad; in float aKind; in float aSeg;
out vec3 vN; out vec3 vV; out vec3 vW; out float vArc; out float vRad;
flat out int vRow; flat out int vKind; flat out float vVel; flat out int vSeg;
void main() {
  vec4 mv = modelViewMatrix * vec4(position, 1.0);
  vN = normalMatrix * normal; vV = -mv.xyz; vW = position;
  vArc = aArc; vRad = aRad; vRow = int(aRow + 0.5); vKind = int(aKind + 0.5); vVel = velOf(vRow); vSeg = int(aSeg + 0.5);
  gl_Position = projectionMatrix * mv;
}`;
const VESSEL_FS = /* glsl */`
${COMMON}${NOISE}${SHADE}
uniform float uWallOp, uRoadmap;
uniform int uHoverSeg, uSelSeg;
in vec3 vN; in vec3 vV; in vec3 vW; in float vArc; in float vRad;
flat in int vRow; flat in int vKind; flat in float vVel; flat in int vSeg;
void main() {
  if (uKindVis[vKind] < 0.5) discard;
  vec3 N = normalize(vN); if (!gl_FrontFacing) N = -N;
  float facing = abs(dot(N, normalize(vV)));
  // 層流: 管の中心（視線に正対する所）ほど早く到達 → 弾丸状の先端
  float te = vArc / max(vVel, 1e-3) * (1.0 - 0.45 * uLaminar * facing);
  float tau = uTime - te;
  vec4 L = lutAt(vRow, tau);
  float vis = (te + 1e-4 > L.b) ? 1.0 : 0.0;          // カテーテル先端より上流は先端からの造影剤が届かない
  float wob = uMottle * L.g * (2.0 * vnoise(vW * 70.0 + vec3(tau * 1.3)) - 1.0);  // ボーラス前縁の乱れ
  vec4 c = shadeCol(L.r * vis * (1.0 + wob), L.a, facing, N, uKind[vKind], vRad, 1.0, uWallOp, 1.0);
  bool hov = vSeg == uHoverSeg, sel = vSeg == uSelSeg;
  float rim = pow(1.0 - facing, 2.0);
  if (uMode == 2) {
    if (uOD == 1) {             // G = ロードマップ用の動脈の厚み、B = ホバー、A = 選択（表示は合成のときに決める）
      c.g = (uRoadmap > 0.0 && vKind == 0) ? 30.0 * vRad * facing : 0.0;
      c.b = hov ? 1.0 : 0.0; c.a = sel ? 1.0 : 0.0;
    } else {
      if (vKind == 0) c.rgb *= 1.0 - 0.3 * uRoadmap * facing;
      if (hov) c.rgb *= vec3(1.0, 0.55, 0.12);
      else if (sel) c.rgb *= vec3(0.35, 0.75, 1.0);
    }
  } else if (uMode == 1) {
    if (hov || sel) c.rgb = max(c.rgb, vec3(0.55 + 0.45 * rim));
  } else {
    if (hov) { c.rgb = mix(c.rgb, vec3(1.0), 0.45) + rim * 0.6; c.a = 1.0; }
    else if (sel) { c.rgb += vec3(0.15, 0.35, 0.6) * (0.4 + rim); c.a = 1.0; }
  }
  gl_FragColor = c;
}`;

const TISSUE_VS = /* glsl */`
out vec3 vN; out vec3 vV;
void main() {
  vec4 mv = modelViewMatrix * vec4(position, 1.0);
  vN = normalMatrix * normal; vV = -mv.xyz;
  gl_Position = projectionMatrix * mv;
}`;
const TISSUE_FS = /* glsl */`
${COMMON}${SHADE}
uniform int uRow; uniform vec3 uColor; uniform float uThick, uGain, uOp, uMonoOp, uRim, uXScale;
in vec3 vN; in vec3 vV;
void main() {
  vec3 N = normalize(vN); if (!gl_FrontFacing) N = -N;
  float facing = abs(dot(N, normalize(vV)));
  vec4 L = lutAt(uRow, uTime);
  // X 線では「臓器の濃さ」で実質の濃染の強さも調整（臓器メッシュは壁が重なる所があるため控えめに）
  float xs = uMode == 2 ? uXScale : 1.0;
  vec4 c = shadeCol(L.r * xs, L.a, facing, N, uColor, uThick, uGain, uOp, uMonoOp);
  if (uMode == 0) { float rim = pow(1.0 - facing, 2.5); c.rgb += uRim * rim * 0.5; c.a = min(1.0, c.a + uRim * rim * 0.5); }
  gl_FragColor = c;
}`;

const SOLID_FS = /* glsl */`
${COMMON}
uniform vec3 uColor; uniform float uOp, uHU, uXAtt, uSubtractable, uMonoOp;
in vec3 vN; in vec3 vV;
void main() {
  vec3 N = normalize(vN); if (!gl_FrontFacing) N = -N;
  float facing = abs(dot(N, normalize(vV)));
  if (uMode == 0) {
    vec3 col = uColor * (0.32 + 0.5 * facing + 0.18 * max(N.y, 0.0)) + vec3(pow(facing, 16.0) * 0.1);
    gl_FragColor = vec4(col, uOp);
  } else if (uMode == 1) {
    float g = clamp((uHU - uWinLow) / uWinWidth, 0.0, 1.0);
    gl_FragColor = vec4(vec3(g * (1.0 - (1.0 - facing) * uShade) * min(uOp * 1.6, 1.0) * uMonoOp), 1.0);
  } else {
    float A = (uSub * uSubtractable > 0.5) ? 0.0 : uXAtt * facing;
    gl_FragColor = uOD == 1 ? vec4(A, 0.0, 0.0, 0.0) : vec4(vec3(exp(-A)), 1.0);
  }
}`;

const PART_VS = /* glsl */`
${COMMON}
in float aRow; in float aTau; in float aKind;
uniform float uPSize, uPxScale;
out vec3 vCol; out float vA;
void main() {
  int kind = int(aKind + 0.5);
  vec4 mv = modelViewMatrix * vec4(position, 1.0);
  int row = int(aRow + 0.5);
  vec4 L = lutAt(row, uTime - aTau);
  float kn = clamp(L.r / uRef, 0.0, 1.0) * ((aTau + 1e-4 > L.b) ? 1.0 : 0.0);
  gl_PointSize = uKindVis[kind] < 0.5 ? 0.0 : clamp(uPSize * (0.5 + 0.9 * kn) * uPxScale / max(-mv.z, 1e-3), 1.5, 40.0);
  vCol = mix(uKind[kind] * 0.8 + 0.2, uContrast, pow(kn, 0.7));
  vA = 0.22 + 0.78 * kn;
  gl_Position = projectionMatrix * mv;
}`;
const PART_FS = /* glsl */`
in vec3 vCol; in float vA;
void main() {
  vec2 c = gl_PointCoord * 2.0 - 1.0; float d = dot(c, c);
  if (d > 1.0) discard;
  gl_FragColor = vec4(vCol * vA * (1.0 - d), 1.0);
}`;

// X 線の合成: 光学濃度 → 灰色。淡い造影（静脈・実質）を見やすくするためガンマで持ち上げる
const COMP_VS = /* glsl */`out vec2 vUv; void main() { vUv = uv; gl_Position = vec4(position.xy, 0.0, 1.0); }`;
const COMP_FS = /* glsl */`
uniform sampler2D tOD; uniform float uGain, uGamma, uRM, uInvert, uBg;
in vec2 vUv;
void main() {
  vec4 o = texture2D(tOD, vUv);
  float g = uBg * exp(-pow(max(o.r * uGain, 0.0), uGamma));
  g *= 1.0 - uRM * (1.0 - exp(-4.0 * o.g));                 // ロードマップ（造影の濃さとは別に、決まった薄さで）
  if (uInvert > 0.5) g = 1.0 - g;
  vec3 col = vec3(g);
  float h = clamp(o.b, 0.0, 1.0), sl = clamp(o.a, 0.0, 1.0);
  col = mix(col, vec3(1.0, 0.55, 0.1), 0.7 * h);
  col = mix(col, vec3(0.3, 0.7, 1.0), 0.5 * sl * (1.0 - h));
  gl_FragColor = vec4(col, 1.0);
}`;

// ---------------------------------------------------------------- 表示用の色
const RED = [0.86, 0.10, 0.10], CYAN = [0.40, 0.80, 1.00], PORTAL = [0.30, 0.66, 0.95];
// X 線の弦長の半分（表裏 2 面で 1 回ずつ減弱させるため）
const ORGAN_THICK = { liver: 0.06, spleen: 0.025, pancreas: 0.015, stomach: 0.025, kidney_R: 0.025, kidney_L: 0.025, brain: 0.065 };
const CHAMBER_COL = { heart_ra: [0.40, 0.72, 0.95], heart_rv: [0.30, 0.55, 0.95], heart_la: [0.90, 0.30, 0.30], heart_lv: [0.80, 0.12, 0.15] };
export const CHAMBER_JP = { heart_ra: '右心房', heart_rv: '右心室', heart_la: '左心房', heart_lv: '左心室' };

export class Viewer {
  constructor(canvas, net) {
    this.canvas = canvas; this.net = net;
    this.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, powerPreference: 'high-performance' });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(28, 1, 0.01, 30);
    this.camera.position.set(0, 1.18, 1.75);
    this.controls = new OrbitControls(this.camera, canvas);
    this.controls.target.copy(ISO);
    this.controls.enableDamping = true; this.controls.dampingFactor = 0.12;
    this.controls.minDistance = 0.08; this.controls.maxDistance = 6;
    this.controls.zoomToCursor = true;
    this.controls.rotateSpeed = 0.7; this.controls.panSpeed = 1.0; this.controls.zoomSpeed = 1.1;
    this.controls.screenSpacePanning = true;
    this.controls.addEventListener('change', () => { this.dirty = true; this.onCamera && this.onCamera(); });
    this.controls.addEventListener('start', () => { this.anim = null; this._pivot(true); });
    this.controls.addEventListener('end', () => this._pivot(false));
    this.mode = 0; this.dirty = true; this.showParticles = true; this.labels = []; this.showLabels = true;
    const nr = net.rowNames.length;
    this.U = {
      uLut: { value: this._lutTexture(new Float32Array(4 * nr), 1, nr) }, uVel: { value: null },
      uNt: { value: 1 }, uInvDt: { value: 1 }, uTime: { value: 0 }, uMode: { value: 0 },
      uWinLow: { value: -150 }, uWinWidth: { value: 600 }, uRef: { value: 350 }, uXf: { value: 1 / 25 },
      uMu: { value: 1.5 }, uLaminar: { value: 1 }, uMottle: { value: 0.6 }, uShade: { value: 0.45 }, uSub: { value: 1 },
      uContrast: { value: new THREE.Color(1.0, 0.85, 0.25) },
      uKind: { value: [RED, CYAN, CYAN, RED, PORTAL, [0.45, 0.70, 0.90], [0.75, 0.15, 0.15]].map(c => new THREE.Vector3(...c)) },
      uKindVis: { value: [1, 1, 1, 1, 1, 1, 1] }, uOD: { value: 0 },
    };
    this.tissueGain = 2.5;
    this._buildVessels();
    this._velTexture(new Float32Array(nr).fill(0.1));
    this._buildParticles();
    this.catheter = new THREE.Group(); this.scene.add(this.catheter);
    // X 線用の浮動小数点バッファ（使えない環境では従来の乗算ブレンドで描く）
    const ext = this.renderer.extensions;
    this.odOK = ext.has('EXT_color_buffer_float') || ext.has('EXT_color_buffer_half_float');
    this.xr = { gain: 3, gamma: 0.65, rm: 0.3, boost: false, invert: false, mu: 15 };
    if (this.odOK) {
      this.odRT = new THREE.WebGLRenderTarget(4, 4, { type: THREE.HalfFloatType, format: THREE.RGBAFormat, depthBuffer: false,
        minFilter: THREE.NearestFilter, magFilter: THREE.NearestFilter });
      this.compMat = new THREE.ShaderMaterial({ uniforms: { tOD: { value: this.odRT.texture }, uGain: { value: 3 }, uGamma: { value: 0.65 },
        uRM: { value: 0.1 }, uInvert: { value: 0 }, uBg: { value: 0.9 } }, vertexShader: COMP_VS, fragmentShader: COMP_FS, depthTest: false, depthWrite: false });
      this.compScene = new THREE.Scene(); this.compScene.add(new THREE.Mesh(new THREE.PlaneGeometry(2, 2), this.compMat));
      this.compCam = new THREE.OrthographicCamera(-1, 1, 1, -1, 0, 1);
    }
    this.resize();
    window.addEventListener('resize', () => this.resize());
  }

  // ------------------------------------------------------------ テクスチャ
  _lutTexture(data, w, h) {
    const tx = new THREE.DataTexture(data, w, h, THREE.RGBAFormat, THREE.FloatType);
    tx.minFilter = tx.magFilter = THREE.NearestFilter; tx.generateMipmaps = false; tx.needsUpdate = true;
    return tx;
  }
  _velTexture(vel) {
    const h = Math.ceil(vel.length / VEL_W), d = new Float32Array(VEL_W * h); d.set(vel);
    if (this.U.uVel.value && this.U.uVel.value.image.height === h) { this.U.uVel.value.image.data.set(d); this.U.uVel.value.needsUpdate = true; }
    else {
      const tx = new THREE.DataTexture(d, VEL_W, h, THREE.RedFormat, THREE.FloatType);
      tx.minFilter = tx.magFilter = THREE.NearestFilter; tx.generateMipmaps = false; tx.needsUpdate = true;
      this.U.uVel.value = tx;
    }
    this.vel = vel;
    this._pieceTimes();
  }
  setResult(r) {
    const old = this.U.uLut.value;
    if (old.image.width === r.nt && old.image.height === r.nr) { old.image.data = r.lut; old.needsUpdate = true; }
    else { this.U.uLut.value = this._lutTexture(r.lut, r.nt, r.nr); old.dispose(); }
    this.U.uNt.value = r.nt; this.U.uInvDt.value = 1 / r.dt; this.U.uXf.value = r.xrayFactor;
    this._velTexture(r.vel);
    this.dirty = true;
  }

  // ------------------------------------------------------------ 血管チューブ（区間ごと）
  _buildVessels() {
    const net = this.net, segs = [...net.segs.values()].filter(s => !s.hidden && s.kind !== 'H');
    const sides = r => r < 0.0006 ? 6 : r < 0.0015 ? 8 : r < 0.004 ? 12 : 16;
    // 中心線をまとめた配列（ピッキング・粒子用）と、各点の平行移動フレーム
    let np = 0; for (const s of segs) np += s.s.length;
    const C = { P: new Float32Array(3 * np), Nn: new Float32Array(3 * np), Bn: new Float32Array(3 * np), R: new Float32Array(np), S: new Float32Array(np),
      seg: [], off: new Int32Array(segs.length), cnt: new Int32Array(segs.length) };
    const T = new THREE.Vector3(), Nv = new THREE.Vector3(), Bv = new THREE.Vector3(), tmp = new THREE.Vector3();
    let c = 0;
    segs.forEach((s, si) => {
      const n = s.s.length, x = s.xyz;
      C.seg.push(s); C.off[si] = c; C.cnt[si] = n;
      for (let i = 0; i < n; i++) {
        const a = Math.max(i - 1, 0), b = Math.min(i + 1, n - 1);
        T.set(x[3 * b] - x[3 * a], x[3 * b + 1] - x[3 * a + 1], x[3 * b + 2] - x[3 * a + 2]).normalize();
        if (i === 0) { tmp.set(Math.abs(T.y) < 0.9 ? 0 : 1, Math.abs(T.y) < 0.9 ? 1 : 0, 0); Nv.crossVectors(T, tmp).normalize(); }
        else { Nv.addScaledVector(T, -Nv.dot(T)).normalize(); }        // 平行移動フレーム（ねじれない）
        Bv.crossVectors(T, Nv);
        C.P.set([x[3 * i], x[3 * i + 1], x[3 * i + 2]], 3 * c); C.Nn.set([Nv.x, Nv.y, Nv.z], 3 * c); C.Bn.set([Bv.x, Bv.y, Bv.z], 3 * c);
        C.R[c] = Math.max(s.r[i], 0.0003); C.S[c] = s.s[i]; c++;
      }
    });
    // 区間ごとにリング列を作る（区間の境目では同じ位置・同じ向きのリングを両側に置くので継ぎ目は出ない）
    const rings = [];
    segs.forEach((s, si) => {
      const off = C.off[si], n = C.cnt[si];
      const at = sq => { let i = 0; while (i < n - 2 && C.S[off + i + 1] < sq) i++; const d = C.S[off + i + 1] - C.S[off + i]; return { i, f: d > 1e-12 ? Math.min(1, Math.max(0, (sq - C.S[off + i]) / d)) : 0, s: sq }; };
      for (const p of s.pieces) {
        const list = [at(p.a)];
        for (let i = 0; i < n; i++) { const sv = C.S[off + i]; if (sv > p.a + 1e-6 && sv < p.b - 1e-6) list.push(i < n - 1 ? { i, f: 0, s: sv } : { i: n - 2, f: 1, s: sv }); }
        list.push(at(p.b));
        rings.push([si, p, list]);
      }
    });
    let nv = 0, ni = 0;
    for (const [si, , list] of rings) { const m = sides(Math.max(...C.seg[si].r)); nv += list.length * m; ni += (list.length - 1) * m * 6; }
    const pos = new Float32Array(3 * nv), nor = new Float32Array(3 * nv), aRow = new Float32Array(nv), aArc = new Float32Array(nv),
      aRad = new Float32Array(nv), aKind = new Float32Array(nv), aSeg = new Float32Array(nv), idx = new Uint32Array(ni);
    let v = 0, k = 0;
    const P = new THREE.Vector3(), N2 = new THREE.Vector3(), B2 = new THREE.Vector3(), T2 = new THREE.Vector3();
    for (const [si, p, list] of rings) {
      const s = C.seg[si], off = C.off[si], m = sides(Math.max(...s.r)), v0 = v;
      for (const q of list) {
        const a = off + q.i, b = off + Math.min(q.i + 1, C.cnt[si] - 1), f = q.f;
        P.set(C.P[3 * a] * (1 - f) + C.P[3 * b] * f, C.P[3 * a + 1] * (1 - f) + C.P[3 * b + 1] * f, C.P[3 * a + 2] * (1 - f) + C.P[3 * b + 2] * f);
        T2.set(C.P[3 * b] - C.P[3 * a], C.P[3 * b + 1] - C.P[3 * a + 1], C.P[3 * b + 2] - C.P[3 * a + 2]);
        N2.set(C.Nn[3 * a], C.Nn[3 * a + 1], C.Nn[3 * a + 2]);
        if (T2.lengthSq() > 1e-14) { T2.normalize(); N2.addScaledVector(T2, -N2.dot(T2)).normalize(); B2.crossVectors(T2, N2); }
        else B2.set(C.Bn[3 * a], C.Bn[3 * a + 1], C.Bn[3 * a + 2]);
        const r = C.R[a] * (1 - f) + C.R[b] * f;
        for (let j = 0; j < m; j++) {
          const th = 2 * Math.PI * j / m, cs = Math.cos(th), sn = Math.sin(th);
          const nx = cs * N2.x + sn * B2.x, ny = cs * N2.y + sn * B2.y, nz = cs * N2.z + sn * B2.z;
          pos[3 * v] = P.x + r * nx; pos[3 * v + 1] = P.y + r * ny; pos[3 * v + 2] = P.z + r * nz;
          nor[3 * v] = nx; nor[3 * v + 1] = ny; nor[3 * v + 2] = nz;
          aRow[v] = p.row; aArc[v] = q.s - p.a; aRad[v] = r; aKind[v] = s.code; aSeg[v] = s.row; v++;
        }
      }
      for (let i = 0; i < list.length - 1; i++) for (let j = 0; j < m; j++) {
        const a = v0 + i * m + j, b = v0 + i * m + (j + 1) % m, cc = a + m, d = b + m;
        idx[k++] = a; idx[k++] = b; idx[k++] = cc; idx[k++] = b; idx[k++] = d; idx[k++] = cc;     // 外側が表
      }
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('normal', new THREE.BufferAttribute(nor, 3));
    g.setAttribute('aRow', new THREE.BufferAttribute(aRow, 1)); g.setAttribute('aArc', new THREE.BufferAttribute(aArc, 1));
    g.setAttribute('aRad', new THREE.BufferAttribute(aRad, 1)); g.setAttribute('aKind', new THREE.BufferAttribute(aKind, 1));
    g.setAttribute('aSeg', new THREE.BufferAttribute(aSeg, 1));
    g.setIndex(new THREE.BufferAttribute(idx, 1));
    g.computeBoundingSphere();
    this.vesselMat = new THREE.ShaderMaterial({ uniforms: Object.assign({ uWallOp: { value: 0.6 }, uRoadmap: { value: 0 },
      uHoverSeg: { value: -1 }, uSelSeg: { value: -1 } }, this.U), vertexShader: VESSEL_VS, fragmentShader: VESSEL_FS, transparent: true });
    this.vessels = new THREE.Mesh(g, this.vesselMat); this.vessels.renderOrder = 1; this.vessels.frustumCulled = false;
    this.scene.add(this.vessels);
    this.C = C; this.visibleSegs = segs;
    this._buildCaps(sides);
  }

  // 血管の端を半球で丸める（分岐部や曲がり目で管の切り口・すき間が見えないように）。X 線では厚みが二重になるので出さない
  _buildCaps(sides) {
    const C = this.C, rings = [0, 1, 2, 3].map(k => k * Math.PI / 8);
    const items = [];
    C.seg.forEach((s, si) => {
      if (Math.max(...s.r) < 0.0006) return;
      const n = C.cnt[si], off = C.off[si], P0 = s.pieces[0], P1 = s.pieces[s.pieces.length - 1];
      // 動脈は始まり、静脈は終わり（流れの向き）が親との接続点
      if (s.isColl) items.push([si, off, off + Math.min(1, n - 1), -1, P0.row, 0]);
      else items.push([si, off + n - 1, off + Math.max(n - 2, 0), 1, P1.row, P1.b - P1.a]);
    });
    let nv = 0, ni = 0;
    for (const it of items) { const m = sides(Math.max(...C.seg[it[0]].r)); nv += rings.length * m + 1; ni += (rings.length - 1) * m * 6 + m * 3; }
    const pos = new Float32Array(3 * nv), nor = new Float32Array(3 * nv), aRow = new Float32Array(nv), aArc = new Float32Array(nv),
      aRad = new Float32Array(nv), aKind = new Float32Array(nv), aSeg = new Float32Array(nv), idx = new Uint32Array(ni);
    let v = 0, k = 0;
    for (const [si, a, b, sgn, row, arc] of items) {
      const s = C.seg[si], m = sides(Math.max(...s.r)), r = C.R[a], v0 = v;
      let tx = C.P[3 * a] - C.P[3 * b], ty = C.P[3 * a + 1] - C.P[3 * b + 1], tz = C.P[3 * a + 2] - C.P[3 * b + 2];
      const tl = Math.hypot(tx, ty, tz) || 1; tx /= tl; ty /= tl; tz /= tl;             // 外向き
      const N = [C.Nn[3 * a], C.Nn[3 * a + 1], C.Nn[3 * a + 2]], B = [C.Bn[3 * a], C.Bn[3 * a + 1], C.Bn[3 * a + 2]];
      const put = (px, py, pz, nx, ny, nz) => {
        pos[3 * v] = px; pos[3 * v + 1] = py; pos[3 * v + 2] = pz; nor[3 * v] = nx; nor[3 * v + 1] = ny; nor[3 * v + 2] = nz;
        aRow[v] = row; aArc[v] = arc; aRad[v] = r; aKind[v] = s.code; aSeg[v] = s.row; v++;
      };
      for (const ph of rings) {
        const cr = Math.cos(ph), sr = Math.sin(ph);
        for (let j = 0; j < m; j++) {
          const th = 2 * Math.PI * j / m, cs = Math.cos(th), sn = Math.sin(th);
          const rx = cs * N[0] + sn * B[0], ry = cs * N[1] + sn * B[1], rz = cs * N[2] + sn * B[2];
          const nx = cr * rx + sr * tx, ny = cr * ry + sr * ty, nz = cr * rz + sr * tz;
          put(C.P[3 * a] + r * nx, C.P[3 * a + 1] + r * ny, C.P[3 * a + 2] + r * nz, nx, ny, nz);
        }
      }
      put(C.P[3 * a] + r * tx, C.P[3 * a + 1] + r * ty, C.P[3 * a + 2] + r * tz, tx, ty, tz);
      const tip = v - 1;
      for (let q = 0; q < rings.length - 1; q++) for (let j = 0; j < m; j++) {
        const i0 = v0 + q * m + j, i1 = v0 + q * m + (j + 1) % m, i2 = i0 + m, i3 = i1 + m;
        if (sgn > 0) { idx[k++] = i0; idx[k++] = i1; idx[k++] = i2; idx[k++] = i1; idx[k++] = i3; idx[k++] = i2; }
        else { idx[k++] = i0; idx[k++] = i2; idx[k++] = i1; idx[k++] = i1; idx[k++] = i2; idx[k++] = i3; }
      }
      const last = v0 + (rings.length - 1) * m;
      for (let j = 0; j < m; j++) {
        const i0 = last + j, i1 = last + (j + 1) % m;
        if (sgn > 0) { idx[k++] = i0; idx[k++] = i1; idx[k++] = tip; } else { idx[k++] = i0; idx[k++] = tip; idx[k++] = i1; }
      }
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('normal', new THREE.BufferAttribute(nor, 3));
    g.setAttribute('aRow', new THREE.BufferAttribute(aRow, 1)); g.setAttribute('aArc', new THREE.BufferAttribute(aArc, 1));
    g.setAttribute('aRad', new THREE.BufferAttribute(aRad, 1)); g.setAttribute('aKind', new THREE.BufferAttribute(aKind, 1));
    g.setAttribute('aSeg', new THREE.BufferAttribute(aSeg, 1));
    g.setIndex(new THREE.BufferAttribute(idx, 1));
    this.caps = new THREE.Mesh(g, this.vesselMat); this.caps.renderOrder = 1; this.caps.frustumCulled = false;
    this.scene.add(this.caps);
  }

  // ------------------------------------------------------------ 流れの粒子（放物線の層流プロファイル）
  _buildParticles(spacing = 0.005) {
    const C = this.C, list = [];
    C.seg.forEach((s, si) => {
      const rm = s.r.reduce((a, b) => a + b, 0) / s.r.length;
      if (rm < 0.0008) return;
      const n = Math.max(1, Math.round(s.L / spacing * Math.min(2, rm / 0.002 + 0.5)));
      for (let i = 0; i < n; i++) list.push([si, Math.random(), Math.sqrt(Math.random()) * 0.85, Math.random() * 2 * Math.PI]);
    });
    const n = list.length;
    this.P = { n, si: new Int32Array(n), ph: new Float32Array(n), rho: new Float32Array(n), th: new Float32Array(n) };
    list.forEach((p, i) => { this.P.si[i] = p[0]; this.P.ph[i] = p[1]; this.P.rho[i] = p[2]; this.P.th[i] = p[3]; });
    const g = new THREE.BufferGeometry(), aKind = new Float32Array(n);
    for (let i = 0; i < n; i++) aKind[i] = C.seg[this.P.si[i]].code;
    g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(3 * n), 3));
    g.setAttribute('aTau', new THREE.BufferAttribute(new Float32Array(n), 1));
    g.setAttribute('aRow', new THREE.BufferAttribute(new Float32Array(n), 1)); g.setAttribute('aKind', new THREE.BufferAttribute(aKind, 1));
    this.partMat = new THREE.ShaderMaterial({ uniforms: Object.assign({ uPSize: { value: 0.0011 }, uPxScale: { value: 1000 } }, this.U),
      vertexShader: PART_VS, fragmentShader: PART_FS, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending });
    this.particles = new THREE.Points(g, this.partMat); this.particles.frustumCulled = false; this.particles.renderOrder = 0;
    this.scene.add(this.particles);
  }
  // 区間ごとの通過時間（流速が変わったら作り直す）
  _pieceTimes() {
    if (!this.C) return;
    this.segTime = this.C.seg.map(s => {
      let cum = 0; const tc = [];
      for (const p of s.pieces) { const v = Math.max(this.vel[p.row] || 0.1, 1e-3); tc.push([cum, p.a, v, p.row]); cum += (p.b - p.a) / v; }
      return { T: Math.max(cum, 1e-6), tc };
    });
  }
  _updateParticles(t) {
    const P = this.P, C = this.C, g = this.particles.geometry, pos = g.attributes.position.array, tau = g.attributes.aTau.array, rows = g.attributes.aRow.array;
    const lam = this.U.uLaminar.value > 0.5;
    for (let i = 0; i < P.n; i++) {
      const si = P.si[i], off = C.off[si], cnt = C.cnt[si], st = this.segTime[si];
      const f = lam ? 2 * (1 - P.rho[i] * P.rho[i]) : 1;         // 層流: 中心ほど速い
      const u = ((P.ph[i] * st.T + t * f) % st.T + st.T) % st.T;   // 平均流速で測った血管内の時刻
      let k = st.tc.length - 1; while (k > 0 && st.tc[k][0] > u) k--;
      const [c0, a0, v0, row] = st.tc[k], L = a0 + (u - c0) * v0;
      let lo = 0, hi = cnt - 1;                     // 弧長で二分探索
      while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (C.S[off + mid] <= L) lo = mid; else hi = mid; }
      const a = off + lo, b = off + hi, fr = Math.min(1, Math.max(0, (L - C.S[a]) / Math.max(C.S[b] - C.S[a], 1e-9)));
      const rr = (C.R[a] * (1 - fr) + C.R[b] * fr) * P.rho[i], cs = Math.cos(P.th[i]) * rr, sn = Math.sin(P.th[i]) * rr;
      for (let q = 0; q < 3; q++) pos[3 * i + q] = C.P[3 * a + q] * (1 - fr) + C.P[3 * b + q] * fr + cs * C.Nn[3 * a + q] + sn * C.Bn[3 * a + q];
      tau[i] = (u - c0) / f; rows[i] = row;
    }
    g.attributes.position.needsUpdate = true; g.attributes.aTau.needsUpdate = true; g.attributes.aRow.needsUpdate = true;
  }

  // ------------------------------------------------------------ 骨・臓器（glTF）
  async loadModels(onProgress) {
    const loader = new GLTFLoader(), net = this.net, sizes = { organs: 1.27e6, skeleton: 4.8e6 }, got = {};
    const prog = (k) => (e) => { got[k] = e.loaded; onProgress && onProgress((got.organs || 0) + (got.skeleton || 0), sizes.organs + sizes.skeleton); };
    const [org, skel] = await Promise.all([
      loader.loadAsync('data/organs.glb', prog('organs')), loader.loadAsync('data/skeleton.glb', prog('skeleton'))]);
    this.organs = new THREE.Group(); this.tissueMats = []; this.chamberCenters = {};
    const rowOf = Object.fromEntries(net.rowNames.map((n, i) => [n, i]));
    org.scene.traverse(o => {
      if (!o.isMesh) return;
      const name = o.name, isCh = name.startsWith('heart_');
      const row = isCh ? rowOf[name] : rowOf['tissue:' + name];
      if (row === undefined) return;
      const col = isCh ? CHAMBER_COL[name] : (net.TISSUES[name] ? net.TISSUES[name][3] : [0.7, 0.4, 0.4]);
      const m = new THREE.ShaderMaterial({ uniforms: Object.assign({
        uRow: { value: row }, uColor: { value: new THREE.Color(...col) }, uThick: { value: isCh ? 0.02 : (ORGAN_THICK[name] || 0.025) },
        uGain: { value: 1 }, uOp: { value: isCh ? 0.5 : 0.22 }, uMonoOp: { value: isCh ? 1 : 0.8 }, uRim: { value: isCh ? 1 : 0.3 },
        uXScale: { value: isCh ? 1 : 0.3 } }, this.U),
        vertexShader: TISSUE_VS, fragmentShader: TISSUE_FS, transparent: true, depthWrite: false });
      m.userData = { chamber: isCh, name };
      const g = o.geometry.clone(); o.updateWorldMatrix(true, false); g.applyMatrix4(o.matrixWorld);
      if (!g.attributes.normal) g.computeVertexNormals();          // organs.glb は法線なし
      const mesh = new THREE.Mesh(g, m); mesh.name = name; mesh.renderOrder = isCh ? 1.5 : 2;
      if (isCh) { g.computeBoundingBox(); this.chamberCenters[name] = g.boundingBox.getCenter(new THREE.Vector3()); }
      this.organs.add(mesh); this.tissueMats.push(m);
    });
    this.scene.add(this.organs);
    const cs = Object.values(this.chamberCenters);
    this.heartCenter = cs.length ? cs.reduce((a, b) => a.clone().add(b)).multiplyScalar(1 / cs.length) : ISO.clone();
    const bones = [], skin = [];
    skel.scene.updateMatrixWorld(true);
    skel.scene.traverse(o => {
      if (!o.isMesh) return;
      const g = o.geometry.clone(); g.applyMatrix4(o.matrixWorld);
      for (const k of Object.keys(g.attributes)) if (k !== 'position' && k !== 'normal') g.deleteAttribute(k);
      if (!g.attributes.normal) g.computeVertexNormals();
      (o.name === 'skin' ? skin : bones).push(g);
    });
    const merge = (arr) => { try { return mergeGeometries(arr, false); } catch (e) { return null; } };
    const mk = (geoms, U) => {
      const m = new THREE.ShaderMaterial({ uniforms: Object.assign(U, this.U), vertexShader: TISSUE_VS, fragmentShader: SOLID_FS, transparent: true, depthWrite: false });
      const grp = new THREE.Group(), mg = merge(geoms);
      (mg ? [mg] : geoms).forEach(g => { const mesh = new THREE.Mesh(g, m); mesh.renderOrder = 3; grp.add(mesh); });
      return [grp, m];
    };
    [this.bones, this.boneMat] = mk(bones, { uColor: { value: new THREE.Color(0.93, 0.91, 0.86) }, uOp: { value: 0.35 }, uHU: { value: 900 },
      uXAtt: { value: 0.5 }, uSubtractable: { value: 1 }, uMonoOp: { value: 1 } });
    [this.skin, this.skinMat] = mk(skin, { uColor: { value: new THREE.Color(0.85, 0.7, 0.62) }, uOp: { value: 0.07 }, uHU: { value: 40 },
      uXAtt: { value: 0.45 }, uSubtractable: { value: 1 }, uMonoOp: { value: 0.25 } });
    this.skin.renderOrder = 4; this.skin.visible = false;
    this.scene.add(this.bones, this.skin);
    this.setMode(this.modeName || 'COLOR');
    this.dirty = true;
  }
  // 心腔の名前ラベル（HTML）
  attachLabels(container) {
    for (const [k, p] of Object.entries(this.chamberCenters || {})) {
      const el = document.createElement('div'); el.className = 'chlabel'; el.textContent = CHAMBER_JP[k];
      container.append(el); this.labels.push({ el, p, key: k });
    }
  }
  _updateLabels() {
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    const hc = this.heartCenter || ISO;     // 心臓を見ているとき（注視点が心臓の近く）だけ
    const near = this.controls.target.distanceTo(hc) < 0.12 && this.camera.position.distanceTo(hc) < 0.8;
    for (const L of this.labels) {
      const on = this.showLabels && near && this.mode !== 2 && this.organs && this.organs.visible;
      const v = L.p.clone().project(this.camera);
      const vis = on && v.z < 1 && Math.abs(v.x) < 1.05 && Math.abs(v.y) < 1.05;
      L.el.style.display = vis ? '' : 'none';
      if (vis) L.el.style.transform = `translate(${((v.x + 1) / 2 * w).toFixed(1)}px, ${((1 - v.y) / 2 * h).toFixed(1)}px) translate(-50%, -50%)`;
    }
  }

  // ------------------------------------------------------------ 表示モード
  setMode(name) {
    this.modeName = name;
    const m = name === 'COLOR' ? 0 : name === 'MONO' ? 1 : 2;
    this.mode = m; this.U.uMode.value = m;
    const mats = [this.vesselMat, ...(this.tissueMats || []), this.boneMat, this.skinMat, this.cathMat, this.tipMat].filter(Boolean);
    for (const mt of mats) {
      mt.side = m === 2 ? THREE.DoubleSide : THREE.FrontSide;
      if (m === 0) {
        mt.blending = THREE.NormalBlending; mt.depthTest = true;
        mt.depthWrite = mt === this.vesselMat || mt === this.cathMat || mt === this.tipMat;
      } else {
        const od = m === 2 && this.odOK;       // 光学濃度の足し込み（加算）か、従来の乗算か
        mt.blending = THREE.CustomBlending; mt.depthTest = false; mt.depthWrite = false;
        mt.blendEquation = m === 1 ? THREE.MaxEquation : THREE.AddEquation;
        mt.blendSrc = m === 1 || od ? THREE.OneFactor : THREE.ZeroFactor;
        mt.blendDst = m === 1 || od ? THREE.OneFactor : THREE.SrcColorFactor;
        mt.blendEquationAlpha = THREE.AddEquation; mt.blendSrcAlpha = od ? THREE.OneFactor : THREE.ZeroFactor; mt.blendDstAlpha = THREE.OneFactor;
      }
      mt.needsUpdate = true;
    }
    if (this.tipMat) this.tipMat.side = THREE.FrontSide;
    this.U.uOD.value = m === 2 && this.odOK ? 1 : 0;
    if (this.caps) this.caps.visible = m !== 2;
    this.particles.visible = m === 0 && this.showParticles;
    this._xray();
    this._bg();
    this.dirty = true;
  }
  _bg() {
    const m = this.mode;
    this.renderer.setClearColor(m === 0 ? 0x0b0d12 : m === 1 ? 0x000000 : new THREE.Color(0.82, 0.82, 0.82));
    this.canvas.style.filter = (m === 2 && this.invert && !this.odOK) ? 'invert(1)' : '';
  }
  // X 線の表示パラメータ（DSA の強調・淡い造影の強調・ロードマップ）
  _xray() {
    const x = this.xr, rm = x.boost ? Math.max(x.rm, 0.9) : x.rm;
    if (this.odOK) {
      this.U.uMu.value = x.mu * 0.1;
      Object.assign(this.compMat.uniforms, {});
      const cu = this.compMat.uniforms;
      cu.uGain.value = x.gain; cu.uGamma.value = x.gamma; cu.uRM.value = rm * 0.35; cu.uInvert.value = x.invert ? 1 : 0;
    } else this.U.uMu.value = x.mu * 0.1 * x.gain;
    this.vesselMat.uniforms.uRoadmap.value = x.roadmapOn ? (this.odOK ? 1 : rm) : 0;
    this.dirty = true;
  }
  setRoadmapBoost(on) { if (this.xr.boost !== on) { this.xr.boost = on; this._xray(); } }
  setDisplay(p) {
    const U = this.U;
    if (p.winLow !== undefined) U.uWinLow.value = p.winLow;
    if (p.winWidth !== undefined) U.uWinWidth.value = Math.max(p.winWidth, 1e-3);
    if (p.ref !== undefined) U.uRef.value = p.ref;
    if (p.mu !== undefined) this.xr.mu = p.mu;                      // cm²/g（× 0.1 で g/mg・cm/m の換算）
    if (p.xrayGain !== undefined) this.xr.gain = p.xrayGain;
    if (p.xrayGamma !== undefined) this.xr.gamma = p.xrayGamma;
    if (p.roadmapLevel !== undefined) this.xr.rm = p.roadmapLevel;
    if (p.laminar !== undefined) U.uLaminar.value = p.laminar ? 1 : 0;
    if (p.mottle !== undefined) U.uMottle.value = p.mottle;
    if (p.subtract !== undefined) U.uSub.value = p.subtract ? 1 : 0;
    if (p.contrast) U.uContrast.value.setRGB(...p.contrast);
    if (p.wallOpacity !== undefined) this.vesselMat.uniforms.uWallOp.value = p.wallOpacity;
    if (p.roadmap !== undefined) this.xr.roadmapOn = p.roadmap;
    if (p.kindVis) { const kv = p.kindVis; U.uKindVis.value = [kv.A, kv.V, kv.PA, kv.PV, kv.PO, 1, 1].map(b => b ? 1 : 0); }
    if (p.pulmByType !== undefined) {
      const [pa, pv] = p.pulmByType ? [RED, CYAN] : [CYAN, RED];
      U.uKind.value[2].set(...pa); U.uKind.value[3].set(...pv);
    }
    if (p.tissueGain !== undefined) this.tissueGain = p.tissueGain;
    for (const m of this.tissueMats || []) if (!m.userData.chamber) m.uniforms.uGain.value = this.tissueGain;
    if (p.boneOpacity !== undefined && this.boneMat) { this.boneMat.uniforms.uOp.value = p.boneOpacity; this.boneMat.uniforms.uXAtt.value = 1.4 * p.boneOpacity; }
    if (p.organOpacity !== undefined) for (const m of this.tissueMats || []) if (!m.userData.chamber) { m.uniforms.uOp.value = p.organOpacity; m.uniforms.uXScale.value = p.organOpacity / 0.22 * 0.3; }
    if (p.heartOpacity !== undefined) for (const m of this.tissueMats || []) if (m.userData.chamber) m.uniforms.uOp.value = p.heartOpacity;
    if (p.showBones !== undefined && this.bones) this.bones.visible = p.showBones;
    if (p.showOrgans !== undefined && this.organs) this.organs.visible = p.showOrgans;
    if (p.showSkin !== undefined && this.skin) this.skin.visible = p.showSkin;
    if (p.showParticles !== undefined) { this.showParticles = p.showParticles; this.particles.visible = this.mode === 0 && p.showParticles; }
    if (p.showLabels !== undefined) this.showLabels = p.showLabels;
    if (p.particleSize !== undefined) this.partMat.uniforms.uPSize.value = p.particleSize * 1e-3;
    if (p.invert !== undefined) { this.invert = p.invert; this.xr.invert = p.invert; this._bg(); }
    this._xray();
    this.dirty = true;
  }
  setTime(t) { if (this.U.uTime.value !== t) { this.U.uTime.value = t; this.dirty = true; } }
  setHover(segRow) { if (this.vesselMat.uniforms.uHoverSeg.value !== segRow) { this.vesselMat.uniforms.uHoverSeg.value = segRow; this.dirty = true; } }
  setSelected(segRow) { if (this.vesselMat.uniforms.uSelSeg.value !== segRow) { this.vesselMat.uniforms.uSelSeg.value = segRow; this.dirty = true; } }

  // ------------------------------------------------------------ カテーテル
  setCatheter(path, frMm) {
    for (const o of [...this.catheter.children]) { o.geometry.dispose(); this.catheter.remove(o); }
    this.tipPoint = null;
    if (!path || path.length < 2) { this.dirty = true; return; }
    if (!this.cathMat) {
      const mk = (col, hu, att) => new THREE.ShaderMaterial({ uniforms: Object.assign({ uColor: { value: new THREE.Color(...col) },
        uOp: { value: 1 }, uHU: { value: hu }, uXAtt: { value: att }, uSubtractable: { value: 0 }, uMonoOp: { value: 1 } }, this.U),
        vertexShader: TISSUE_VS, fragmentShader: SOLID_FS, transparent: true });
      this.cathMat = mk([0.82, 0.86, 0.9], 300, 0.25); this.tipMat = mk([0.96, 0.97, 1.0], 1500, 0.45);
      this.setMode(this.modeName || 'COLOR');
    }
    const curve = new THREE.CatmullRomCurve3(path.map(p => new THREE.Vector3(...p)), false, 'centripetal');
    const r = Math.max(frMm / 6 * 1e-3, 0.0005);
    const tube = new THREE.Mesh(new THREE.TubeGeometry(curve, Math.min(800, path.length * 3), r, 8, false), this.cathMat);
    tube.renderOrder = 1;
    const tip = new THREE.Mesh(new THREE.SphereGeometry(r * 1.8, 16, 12), this.tipMat);
    tip.position.copy(curve.getPoint(1)); tip.renderOrder = 1;
    this.catheter.add(tube, tip);
    this.tipPoint = tip.position.clone();
    this.dirty = true;
  }
  screenOf(p) {
    const rect = this.canvas.getBoundingClientRect(), v = p.clone().project(this.camera);
    return { x: rect.left + (v.x + 1) / 2 * rect.width, y: rect.top + (1 - v.y) / 2 * rect.height, behind: v.z > 1 };
  }

  // ------------------------------------------------------------ カメラの移動（なめらかに動かす）
  // 注視点 target とカメラ位置へ ms ミリ秒かけて移る。向きは球面座標で補間するので裏側へ回るときも中心を通らない
  flyTo(target, position, ms = 450) {
    const from = new THREE.Spherical().setFromVector3(this.camera.position.clone().sub(this.controls.target));
    const to = new THREE.Spherical().setFromVector3(position.clone().sub(target));
    let dth = to.theta - from.theta; dth = Math.atan2(Math.sin(dth), Math.cos(dth));
    if (ms <= 0) { this.anim = null; this.controls.target.copy(target); this.camera.position.copy(position); this.camera.lookAt(target); this.controls.update(); this.dirty = true; return; }
    this.anim = { t0: performance.now(), ms, fromT: this.controls.target.clone(), toT: target.clone(), from, to, dth };
    this._pivot(true); this.dirty = true;
  }
  _stepAnim() {
    const a = this.anim; if (!a) return false;
    let f = Math.min(1, (performance.now() - a.t0) / a.ms); const e = f < 0.5 ? 2 * f * f : 1 - (-2 * f + 2) ** 2 / 2;   // ease-in-out
    const sp = new THREE.Spherical(a.from.radius + (a.to.radius - a.from.radius) * e, a.from.phi + (a.to.phi - a.from.phi) * e, a.from.theta + a.dth * e);
    sp.makeSafe();
    this.controls.target.lerpVectors(a.fromT, a.toT, e);
    this.camera.position.copy(this.controls.target).add(new THREE.Vector3().setFromSpherical(sp));
    this.camera.lookAt(this.controls.target);
    if (f >= 1) { this.anim = null; this._pivot(false); }
    this.dirty = true; this.onCamera && this.onCamera();
    return true;
  }
  // C アーム（LAO/RAO・CRA/CAU）。体の座標: +x = 患者の左, +y = 頭側, +z = 前。LAO = 検出器が患者の左前へ
  carmPosition(lao, cra, target, dist) {
    const a = THREE.MathUtils.degToRad(lao), b = THREE.MathUtils.degToRad(Math.max(-88, Math.min(88, cra)));
    return target.clone().addScaledVector(new THREE.Vector3(Math.sin(a) * Math.cos(b), Math.sin(b), Math.cos(a) * Math.cos(b)), dist);
  }
  setCarm(lao, cra, target = null, dist = null, ms = 450) {
    const tg = (target || this.controls.target).clone(), d = dist || this.camera.position.distanceTo(this.controls.target);
    this.camera.up.set(0, 1, 0);
    this.flyTo(tg, this.carmPosition(lao, cra, tg, d), ms);
  }
  carmAngles() {
    const v = this.camera.position.clone().sub(this.controls.target).normalize();
    return [THREE.MathUtils.radToDeg(Math.atan2(v.x, v.z)), THREE.MathUtils.radToDeg(Math.asin(Math.max(-1, Math.min(1, v.y))))];
  }
  focus(p, dist = null, ms = 450) {
    const tg = p.clone ? p.clone() : new THREE.Vector3(...p);
    const off = this.camera.position.clone().sub(this.controls.target);
    if (dist) off.setLength(dist);
    this.flyTo(tg, tg.clone().add(off), ms);
  }
  // 画面のボタン・キーボード用: 回す（度）、拡大縮小（倍率）、平行移動（画面の高さに対する割合）
  rotateBy(dLao, dCra) {
    const [a, c] = this.carmAngles();
    this.setCarm(a + dLao, Math.max(-85, Math.min(85, c + dCra)), null, null, 300);
  }
  zoomBy(f) {
    const off = this.camera.position.clone().sub(this.controls.target);
    off.setLength(Math.max(this.controls.minDistance, Math.min(this.controls.maxDistance, off.length() * f)));
    this.flyTo(this.controls.target.clone(), this.controls.target.clone().add(off), 250);
  }
  panBy(fx, fy) {
    const d = this.camera.position.distanceTo(this.controls.target), h = 2 * d * Math.tan(THREE.MathUtils.degToRad(this.camera.fov) / 2);
    const right = new THREE.Vector3().setFromMatrixColumn(this.camera.matrixWorld, 0), up = new THREE.Vector3().setFromMatrixColumn(this.camera.matrixWorld, 1);
    const mv = right.multiplyScalar(fx * h).add(up.multiplyScalar(fy * h));
    this.flyTo(this.controls.target.clone().add(mv), this.camera.position.clone().add(mv), 200);
  }
  // 左ドラッグ（1 本指）を「回す」か「動かす」か
  setNavMode(mode) {
    this.navMode = mode;
    this.controls.mouseButtons.LEFT = mode === 'pan' ? THREE.MOUSE.PAN : THREE.MOUSE.ROTATE;
    this.controls.touches.ONE = mode === 'pan' ? THREE.TOUCH.PAN : THREE.TOUCH.ROTATE;
  }
  // 画面上の点の 3D 位置（血管の中心線 → 骨・臓器の表面の順に探す）
  pickPoint(clientX, clientY) {
    const v = this.pick(clientX, clientY, null, 12);
    const rect = this.canvas.getBoundingClientRect();
    const ndc = new THREE.Vector2(((clientX - rect.left) / rect.width) * 2 - 1, -((clientY - rect.top) / rect.height) * 2 + 1);
    const rc = new THREE.Raycaster(); rc.setFromCamera(ndc, this.camera);
    const objs = [this.organs, this.bones, this.skin].filter(o => o && o.visible);
    const hit = objs.length ? rc.intersectObjects(objs, true)[0] : null;
    if (v) { const p = new THREE.Vector3(...v.point); if (!hit || p.distanceTo(this.camera.position) <= hit.distance + 0.01) return p; }
    return hit ? hit.point.clone() : null;
  }
  // 回転中心の印とビューキューブ（HTML）
  attachNav(cubeEl, pivotEl) { this.cubeEl = cubeEl; this.pivotEl = pivotEl; }
  _pivot(on) {
    if (!this.pivotEl) return;
    clearTimeout(this._pivT);
    if (on) this.pivotEl.classList.add('on'); else this._pivT = setTimeout(() => this.pivotEl.classList.remove('on'), 500);
  }
  _updateNav() {
    if (this.cubeEl) {
      const e = new THREE.Matrix4().makeRotationFromQuaternion(this.camera.quaternion.clone().invert()).elements;
      // 体の座標（y が上）→ CSS（y が下）に合わせて y の行と列の符号を反転
      this.cubeEl.style.transform = `translateZ(-40px) matrix3d(${e[0]},${-e[1]},${e[2]},0,${-e[4]},${e[5]},${-e[6]},0,${e[8]},${-e[9]},${e[10]},0,0,0,0,1)`;
    }
    if (this.pivotEl) {
      const q = this.screenOf(this.controls.target), r = this.canvas.getBoundingClientRect();
      this.pivotEl.style.transform = `translate(${(q.x - r.left).toFixed(1)}px, ${(q.y - r.top).toFixed(1)}px) translate(-50%, -50%)`;
    }
  }

  // ------------------------------------------------------------ ピッキング（視線に最も近い血管中心線）
  pick(clientX, clientY, filter = null, pxTol = 16) {
    const rect = this.canvas.getBoundingClientRect();
    const ndc = new THREE.Vector2(((clientX - rect.left) / rect.width) * 2 - 1, -((clientY - rect.top) / rect.height) * 2 + 1);
    const rc = new THREE.Raycaster(); rc.setFromCamera(ndc, this.camera);
    const o = rc.ray.origin, d = rc.ray.direction, C = this.C, vis = this.U.uKindVis.value;
    const focal = (rect.height / 2) / Math.tan(THREE.MathUtils.degToRad(this.camera.fov) / 2);
    let best = null, bs = pxTol / focal;
    C.seg.forEach((s, si) => {
      if (!vis[s.code] || (filter && !filter(s))) return;
      const off = C.off[si];
      for (let i = 0; i < C.cnt[si]; i++) {
        const j = off + i, px = C.P[3 * j] - o.x, py = C.P[3 * j + 1] - o.y, pz = C.P[3 * j + 2] - o.z;
        const tt = px * d.x + py * d.y + pz * d.z; if (tt <= 0.01) continue;
        const perp = Math.hypot(px - tt * d.x, py - tt * d.y, pz - tt * d.z);
        const sc = Math.max(perp - C.R[j], 0) / tt + tt * 0.002;        // 角度の近さ＋手前優先
        if (sc < bs) { bs = sc; best = { name: s.name, s: C.S[j], seg: s, point: [C.P[3 * j], C.P[3 * j + 1], C.P[3 * j + 2]] }; }
      }
    });
    if (best) best.r = radiusAt(best.seg, best.s);
    return best;
  }

  resize() {
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    if (!w || !h) return;
    this.renderer.setSize(w, h, false);
    if (this.odRT) { const v = this.renderer.getDrawingBufferSize(new THREE.Vector2()); this.odRT.setSize(v.x, v.y); }
    this.camera.aspect = w / h; this.camera.updateProjectionMatrix();
    this.partMat.uniforms.uPxScale.value = h * this.renderer.getPixelRatio() / (2 * Math.tan(THREE.MathUtils.degToRad(this.camera.fov) / 2));
    this.dirty = true;
  }
  frame(simTime, force = false) {
    if (!this._stepAnim()) this.controls.update();
    if (this.dirty || force) {
      if (this.particles.visible) this._updateParticles(simTime);
      if (this.mode === 2 && this.odOK) {
        const r = this.renderer;
        r.setRenderTarget(this.odRT); r.setClearColor(0x000000, 0); r.clear();
        r.render(this.scene, this.camera);
        r.setRenderTarget(null); r.render(this.compScene, this.compCam);
        this._bg();
      } else this.renderer.render(this.scene, this.camera);
      this.dirty = false;
      this._updateLabels();
      this._updateNav();
      return true;
    }
    return false;
  }
}
