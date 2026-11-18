"""
shading.py  ―  マテリアル（カラー / CT・MRI 白黒 / X線・DSA）と表示モード切り替え
====================================================================================
・すべての表示モードを 1 つのノードツリーに持たせ、CS_Params グループ内の値だけで切り替える
  （マテリアルの差し替えやシェーダー再コンパイルが起きないので、切り替えが一瞬）
・造影効果は LUT 画像（行 = 血管セグメント, 列 = 時刻）から  LUT[row, t − t_local]  を読む
・t_local は Geometry Nodes がカーブ長 / 流速 から頂点ごとに計算（カーブを編集しても自動追従）
"""
import bpy

from .nodes_util import NB, ensure_group, add_socket, auto_layout, sock_out

LUT_NAME = "CS_LUT"
LUT_W, LUT_H = 1024, 256          # 高さ（行数）は血管の本数に合わせて set_rows() で決める

# 色（sRGB で指定 → シーンリニアへ）
def srgb(c):
    def f(x):
        return x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4
    return (f(c[0]), f(c[1]), f(c[2]), 1.0)


ARTERY_RED = (0.86, 0.10, 0.10)
VEIN_CYAN = (0.40, 0.80, 1.00)      # 水色
PORTAL_CYAN = (0.30, 0.66, 0.95)

PARAMS = [  # 名前, 既定値
    ("Time", 0.0), ("LutScale", 2.0), ("LutOffset", 1.0 / LUT_W),
    ("Mono", 0.0), ("Xray", 0.0), ("Invert", 0.0),
    ("WinLow", -150.0), ("WinWidth", 600.0), ("Ref", 350.0),
    ("XrayMu", 1.5), ("XrayFactor", 0.04), ("Laminar", 1.0), ("Mottle", 0.6),
    ("Shade", 0.45), ("Emis", 3.0), ("Subtract", 1.0), ("SolidMono", 1.0), ("MonoGain", 4.0),
    ("NoiseScale", 70.0),
]


# --------------------------------------------------------------------------------------
# LUT 画像
# --------------------------------------------------------------------------------------

def set_rows(n_rows):
    """LUT の高さ = 行数以上の 2 のべき（最小 256）"""
    global LUT_H
    h = 256
    while h < n_rows:
        h *= 2
    LUT_H = h


def ensure_lut():
    img = bpy.data.images.get(LUT_NAME)
    if img is not None and tuple(img.size) != (LUT_W, LUT_H):
        img.scale(LUT_W, LUT_H)                 # 参照を保ったままサイズ変更
    if img is None:
        img = bpy.data.images.new(LUT_NAME, LUT_W, LUT_H, alpha=True, float_buffer=True)
        img.colorspace_settings.name = "Non-Color"
        img.alpha_mode = "CHANNEL_PACKED"       # A は独立データ（RGB に掛け合わせない）
        img.use_fake_user = True
    return img


def write_lut(rows):
    """network.Rows → LUT 画像（R=表示値, G=ボーラス前縁, B=マスク, A=造影前の値）"""
    import numpy as np
    img = ensure_lut()
    n, nt = rows.disp.shape
    nt_use = min(nt, LUT_W)
    buf = np.zeros((LUT_H, LUT_W, 4), np.float32)
    buf[:n, :nt_use, 0] = rows.disp[:, :nt_use]
    buf[:n, nt_use:, 0] = rows.disp[:, nt_use - 1:nt_use]
    buf[:n, :nt_use, 1] = rows.front[:, :nt_use]
    buf[:n, :, 2] = rows.mask[:, None]
    buf[:n, :, 3] = rows.base[:, None]
    img.pixels.foreach_set(buf.ravel())
    img.update()
    dt = float(rows.t[1] - rows.t[0])
    return 1.0 / dt, 1.0 / LUT_W          # (列/秒, 1/幅)


def row_v(row_index):
    return (row_index + 0.5) / LUT_H


# --------------------------------------------------------------------------------------
# 共有パラメータ（Python から値を書き換えるだけでモードが切り替わる）
# --------------------------------------------------------------------------------------

def build_params_group(scene):
    ng = ensure_group("CS_Params")
    nb = NB(ng, clear=False)
    out = nb.node("NodeGroupOutput")
    for name, v in PARAMS:
        add_socket(ng, name, "OUTPUT", "NodeSocketFloat")
        val = nb.value(v, name=f"P_{name}")
        nb.link(val.outputs[0], out.inputs[name])
    add_socket(ng, "ContrastColor", "OUTPUT", "NodeSocketColor")
    rgb = nb.node("ShaderNodeRGB", name="P_ContrastColor")
    rgb.outputs[0].default_value = (1.0, 0.85, 0.25, 1.0)
    nb.link(rgb.outputs[0], out.inputs["ContrastColor"])
    add_time_driver(ng, scene)
    auto_layout(ng)
    return ng


def add_time_driver(ng, scene):
    """時刻[s] = frame / fps × time_scale  （単純式なので Python 自動実行が無効でも動く）"""
    path = 'nodes["P_Time"].outputs[0].default_value'
    try:
        ng.driver_remove(path)
    except TypeError:
        pass
    fc = ng.driver_add(path)
    drv = fc.driver
    drv.type = "SCRIPTED"
    for vname, dpath in (("fps", "render.fps"), ("fpsb", "render.fps_base"), ("ts", "contrast_sim.time_scale")):
        v = drv.variables.new()
        v.name = vname
        v.type = "SINGLE_PROP"
        v.targets[0].id_type = "SCENE"
        v.targets[0].id = scene
        v.targets[0].data_path = dpath
    drv.expression = "frame * fpsb / fps * ts"


def set_param(name, value):
    ng = bpy.data.node_groups.get("CS_Params")
    if not ng:
        return
    if name == "ContrastColor":
        ng.nodes["P_ContrastColor"].outputs[0].default_value = value
    else:
        ng.nodes[f"P_{name}"].outputs[0].default_value = value


# --------------------------------------------------------------------------------------
# 血管・組織用シェーダー
# --------------------------------------------------------------------------------------

def build_shade_group(lut):
    ng = ensure_group("CS_Shade")
    nb = NB(ng, clear=False)
    for nm, st, d in (("Row", "NodeSocketFloat", 0.0), ("TLocal", "NodeSocketFloat", 0.0),
                      ("BaseColor", "NodeSocketColor", (0.8, 0.1, 0.1, 1)), ("Radius", "NodeSocketFloat", 0.003),
                      ("Opacity", "NodeSocketFloat", 1.0), ("MonoOpacity", "NodeSocketFloat", 1.0)):
        add_socket(ng, nm, "INPUT", st, d)
    add_socket(ng, "Shader", "OUTPUT", "NodeSocketShader")
    gi = nb.node("NodeGroupInput")
    go = nb.node("NodeGroupOutput")
    P = nb.node("ShaderNodeGroup", node_tree=bpy.data.node_groups["CS_Params"], label="CS_Params")
    p = lambda n: sock_out(P, n)  # noqa: E731

    geo = nb.node("ShaderNodeNewGeometry")
    facing = nb.math("ABSOLUTE", nb.vmath("DOT_PRODUCT", sock_out(geo, "Normal"), sock_out(geo, "Incoming"),
                                          out="Value"))
    # 層流プロファイル: 管の中心（視線に正対する所）ほど早く到達 → 弾丸状の先端
    lam = nb.math("MULTIPLY_ADD", nb.math("MULTIPLY", p("Laminar"), facing), -0.45, 1.0)
    t_eff = nb.math("MULTIPLY", sock_out(gi, "TLocal"), lam)
    tau = nb.math("SUBTRACT", p("Time"), t_eff)
    # LUT は Closest で 2 回引いて時間方向だけ自前で線形補間する。
    # （GPU の Linear はミップマップで遠くの細い血管が他の行と混ざるため）
    px = nb.math("MULTIPLY", tau, p("LutScale"))            # 列（ピクセル）位置
    i0 = nb.math("FLOOR", px)
    fr = nb.math("SUBTRACT", px, i0)
    u0 = nb.math("MULTIPLY", nb.math("ADD", i0, 0.5), p("LutOffset"))
    u1 = nb.math("ADD", u0, p("LutOffset"))
    texs = []
    for uu, nm in ((u0, "LUT"), (u1, "LUT1")):
        vec = nb.node("ShaderNodeCombineXYZ", {"X": uu, "Y": sock_out(gi, "Row")})
        texs.append(nb.node("ShaderNodeTexImage", {"Vector": vec.outputs[0]}, image=lut, interpolation="Closest",
                            extension="EXTEND", name=nm))
    lerp = nb.node("ShaderNodeMix", {"Factor": fr, "A": sock_out(texs[0], "Color"), "B": sock_out(texs[1], "Color")},
                   data_type="RGBA")
    tex = texs[0]
    sep = nb.node("ShaderNodeSeparateColor", {"Color": sock_out(lerp, "Result")})
    vis = nb.math("GREATER_THAN", nb.math("ADD", t_eff, 1e-4), sock_out(sep, "Blue"))
    # 前縁の乱流っぽい揺らぎ（流れと一緒に移動する 4D ノイズ）
    noise = nb.node("ShaderNodeTexNoise", noise_dimensions="4D")
    nb.set(noise, "Vector", sock_out(geo, "Position"))
    nb.set(noise, "W", nb.math("MULTIPLY", tau, 1.3))
    nb.set(noise, "Scale", p("NoiseScale"))
    nb.set(noise, "Detail", 2.0)
    wob = nb.math("MULTIPLY", nb.math("MULTIPLY", p("Mottle"), sock_out(sep, "Green")),
                  nb.math("MULTIPLY_ADD", sock_out(noise, "Factor"), 2.0, -1.0))
    enh = nb.math("MULTIPLY", nb.math("MULTIPLY", sock_out(sep, "Red"), vis), nb.math("ADD", wob, 1.0))
    kn = nb.math("DIVIDE", enh, p("Ref"), clamp=True)

    # --- カラー表示 ---
    # 造影剤が濃いほど 血管の色(赤/水色) → 造影剤の色 へ寄せ、発光させる
    kc = nb.math("POWER", kn, 1.5)
    mixc = nb.node("ShaderNodeMix", {"Factor": kc, "A": sock_out(gi, "BaseColor"), "B": p("ContrastColor")},
                   data_type="RGBA")
    bsdf = nb.node("ShaderNodeBsdfPrincipled", {"Base Color": sock_out(mixc, "Result"), "Roughness": 0.35})
    em = nb.node("ShaderNodeEmission", {"Color": p("ContrastColor"),
                                        "Strength": nb.math("MULTIPLY", kc, p("Emis"))})
    add = nb.node("ShaderNodeAddShader", {0: bsdf.outputs[0], 1: em.outputs[0]})
    alpha = nb.math("MULTIPLY_ADD", kn, nb.math("SUBTRACT", 1.0, sock_out(gi, "Opacity")), sock_out(gi, "Opacity"),
                    clamp=True)
    clear = nb.node("ShaderNodeBsdfTransparent")
    colored = nb.node("ShaderNodeMixShader", {0: alpha, 1: clear.outputs[0], 2: add.outputs[0]})

    # --- 白黒（CT の WW/WL、MRI の信号） ---
    val = nb.math("ADD", sock_out(tex, "Alpha"), enh)
    g = nb.math("DIVIDE", nb.math("SUBTRACT", val, p("WinLow")), p("WinWidth"), clamp=True)
    gs = nb.math("MULTIPLY", g, nb.math("MULTIPLY_ADD", nb.math("SUBTRACT", facing, 1.0), p("Shade"), 1.0))
    mono_em = nb.node("ShaderNodeEmission", {"Color": gs, "Strength": 1.0})
    mono_a = nb.math("MULTIPLY", nb.math("MULTIPLY", g, p("MonoGain"), clamp=True),
                     sock_out(gi, "MonoOpacity"))                  # 不透明度伝達関数（VR 風）
    clear2 = nb.node("ShaderNodeBsdfTransparent")
    mono = nb.node("ShaderNodeMixShader", {0: mono_a, 1: clear2.outputs[0], 2: mono_em.outputs[0]})

    # --- X線投影（DSA）: Beer–Lambert。円柱の弦長 = 2r·|N·I| を表裏 2 面で再現 ---
    iod = nb.math("MULTIPLY", enh, p("XrayFactor"))
    mu = nb.math("MULTIPLY", nb.math("MULTIPLY", iod, p("XrayMu")),
                 nb.math("MULTIPLY", sock_out(gi, "Radius"), facing))
    att = nb.math("EXPONENT", nb.math("MULTIPLY", mu, -1.0))
    xr_t = nb.node("ShaderNodeBsdfTransparent", {"Color": att})
    inv_em = nb.node("ShaderNodeEmission", {"Color": nb.math("SUBTRACT", 1.0, att), "Strength": 1.0})
    xr_inv = nb.node("ShaderNodeAddShader", {0: nb.node("ShaderNodeBsdfTransparent").outputs[0],
                                            1: inv_em.outputs[0]})
    xr = nb.node("ShaderNodeMixShader", {0: p("Invert"), 1: xr_t.outputs[0], 2: xr_inv.outputs[0]})

    m1 = nb.node("ShaderNodeMixShader", {0: p("Mono"), 1: colored.outputs[0], 2: mono.outputs[0]})
    m2 = nb.node("ShaderNodeMixShader", {0: p("Xray"), 1: m1.outputs[0], 2: xr.outputs[0]})
    nb.link(m2.outputs[0], go.inputs["Shader"])
    auto_layout(ng)
    return ng


def build_solid_group():
    """骨・カテーテル用（造影されない構造）"""
    ng = ensure_group("CS_Solid")
    nb = NB(ng, clear=False)
    for nm, st, d in (("Color", "NodeSocketColor", (0.9, 0.87, 0.78, 1)), ("HU", "NodeSocketFloat", 900.0),
                      ("XrayAtt", "NodeSocketFloat", 0.6), ("Subtractable", "NodeSocketFloat", 1.0),
                      ("Opacity", "NodeSocketFloat", 1.0)):
        add_socket(ng, nm, "INPUT", st, d)
    add_socket(ng, "Shader", "OUTPUT", "NodeSocketShader")
    gi = nb.node("NodeGroupInput")
    go = nb.node("NodeGroupOutput")
    P = nb.node("ShaderNodeGroup", node_tree=bpy.data.node_groups["CS_Params"])
    p = lambda n: sock_out(P, n)  # noqa: E731
    geo = nb.node("ShaderNodeNewGeometry")
    facing = nb.math("ABSOLUTE", nb.vmath("DOT_PRODUCT", sock_out(geo, "Normal"), sock_out(geo, "Incoming"),
                                          out="Value"))
    bsdf = nb.node("ShaderNodeBsdfPrincipled", {"Base Color": sock_out(gi, "Color"), "Roughness": 0.55})
    colored = nb.node("ShaderNodeMixShader", {0: sock_out(gi, "Opacity"),
                                             1: nb.node("ShaderNodeBsdfTransparent").outputs[0], 2: bsdf.outputs[0]})
    g = nb.math("DIVIDE", nb.math("SUBTRACT", sock_out(gi, "HU"), p("WinLow")), p("WinWidth"), clamp=True)
    g = nb.math("MULTIPLY", g, p("SolidMono"))
    gs = nb.math("MULTIPLY", g, nb.math("MULTIPLY_ADD", nb.math("SUBTRACT", facing, 1.0), p("Shade"), 1.0))
    mono_op = nb.math("MINIMUM", nb.math("MULTIPLY", sock_out(gi, "Opacity"), 1.6), 1.0)   # 骨の不透明度を白黒でも反映
    mono = nb.node("ShaderNodeMixShader", {0: nb.math("MULTIPLY", nb.math("MULTIPLY", g, p("MonoGain"), clamp=True), mono_op),
                                          1: nb.node("ShaderNodeBsdfTransparent").outputs[0],
                                          2: nb.node("ShaderNodeEmission", {"Color": gs}).outputs[0]})
    sub = nb.math("MULTIPLY", p("Subtract"), sock_out(gi, "Subtractable"))
    att = nb.math("EXPONENT", nb.math("MULTIPLY", nb.math("MULTIPLY", sock_out(gi, "XrayAtt"), facing), -1.0))
    att = nb.math("MULTIPLY_ADD", nb.math("SUBTRACT", 1.0, att), nb.math("SUBTRACT", sub, 1.0), 1.0)  # sub=1 → 1
    xr_t = nb.node("ShaderNodeBsdfTransparent", {"Color": att})
    xr_inv = nb.node("ShaderNodeAddShader", {
        0: nb.node("ShaderNodeBsdfTransparent").outputs[0],
        1: nb.node("ShaderNodeEmission", {"Color": nb.math("SUBTRACT", 1.0, att)}).outputs[0]})
    xr = nb.node("ShaderNodeMixShader", {0: p("Invert"), 1: xr_t.outputs[0], 2: xr_inv.outputs[0]})
    m1 = nb.node("ShaderNodeMixShader", {0: p("Mono"), 1: colored.outputs[0], 2: mono.outputs[0]})
    m2 = nb.node("ShaderNodeMixShader", {0: p("Xray"), 1: m1.outputs[0], 2: xr.outputs[0]})
    nb.link(m2.outputs[0], go.inputs["Shader"])
    auto_layout(ng)
    return ng


def _new_material(name):
    mat = bpy.data.materials.get(name) or bpy.data.materials.new(name)
    if not mat.node_tree:
        try:
            mat.use_nodes = True
        except Exception:
            pass
    mat.node_tree.nodes.clear()
    mat.surface_render_method = "DITHERED"
    return mat


def build_materials(lut):
    build_shade_group(lut)
    build_solid_group()
    mats = {}

    # 血管: 種別コード（動脈/静脈/肺動脈/...）→ 色
    m = _new_material("CS_Vessel")
    nb = NB(m.node_tree, clear=False)
    a_row = nb.node("ShaderNodeAttribute", attribute_name="cs_row")
    a_t = nb.node("ShaderNodeAttribute", attribute_name="t_local")
    a_k = nb.node("ShaderNodeAttribute", attribute_name="cs_kind")
    a_r = nb.node("ShaderNodeAttribute", attribute_name="cs_r")
    ramp = nb.node("ShaderNodeValToRGB", {"Fac": nb.math("DIVIDE", nb.math("ADD", sock_out(a_k, "Factor"), 0.5), 8.0)},
                   name="KindColors")
    cr = ramp.color_ramp
    cr.interpolation = "CONSTANT"
    while len(cr.elements) < 7:
        cr.elements.new(0.5)
    for i, el in enumerate(cr.elements):
        el.position = i / 8.0
    sh = nb.node("ShaderNodeGroup", node_tree=bpy.data.node_groups["CS_Shade"], name="Shade")
    nb.set(sh, "Row", sock_out(a_row, "Factor"))
    nb.set(sh, "TLocal", sock_out(a_t, "Factor"))
    nb.set(sh, "BaseColor", sock_out(ramp, "Color"))
    nb.set(sh, "Radius", sock_out(a_r, "Factor"))
    nb.set(sh, "Opacity", 1.0)
    out = nb.node("ShaderNodeOutputMaterial")
    nb.link(sh.outputs[0], out.inputs["Surface"])
    auto_layout(m.node_tree)
    mats["vessel"] = m
    set_kind_colors(False)

    # 臓器プロキシ: オブジェクトのカスタムプロパティ cs_row / cs_thick を読む
    m = _new_material("CS_Tissue")
    nb = NB(m.node_tree, clear=False)
    a_row = nb.node("ShaderNodeAttribute", attribute_name="cs_row", attribute_type="OBJECT")
    a_th = nb.node("ShaderNodeAttribute", attribute_name="cs_thick", attribute_type="OBJECT")
    info = nb.node("ShaderNodeObjectInfo")
    sh = nb.node("ShaderNodeGroup", node_tree=bpy.data.node_groups["CS_Shade"], name="Shade")
    nb.set(sh, "Row", sock_out(a_row, "Factor"))
    nb.set(sh, "BaseColor", sock_out(info, "Color"))
    nb.set(sh, "Radius", sock_out(a_th, "Factor"))
    nb.set(sh, "Opacity", 0.22)
    nb.set(sh, "MonoOpacity", 0.35)
    out = nb.node("ShaderNodeOutputMaterial")
    nb.link(sh.outputs[0], out.inputs["Surface"])
    auto_layout(m.node_tree)
    mats["tissue"] = m

    for key, color, hu, att, subtr in (("bone", (0.92, 0.89, 0.80, 1), 900.0, 0.9, 1.0),
                                        ("catheter", (0.92, 0.92, 0.95, 1), 600.0, 0.6, 0.0)):
        m = _new_material(f"CS_{key.capitalize()}")
        nb = NB(m.node_tree, clear=False)
        sh = nb.node("ShaderNodeGroup", node_tree=bpy.data.node_groups["CS_Solid"], name="Solid")
        nb.set(sh, "Color", color)
        nb.set(sh, "HU", hu)
        nb.set(sh, "XrayAtt", att)
        nb.set(sh, "Subtractable", subtr)
        out = nb.node("ShaderNodeOutputMaterial")
        nb.link(sh.outputs[0], out.inputs["Surface"])
        auto_layout(m.node_tree)
        mats[key] = m

    # 流れの粒子（GN のインスタンスが持つ cs_val を読む）
    m = _new_material("CS_Particle")
    nb = NB(m.node_tree, clear=False)
    P = nb.node("ShaderNodeGroup", node_tree=bpy.data.node_groups["CS_Params"])
    a_v = nb.node("ShaderNodeAttribute", attribute_name="cs_val", attribute_type="INSTANCER")
    v = sock_out(a_v, "Factor")
    em_c = nb.node("ShaderNodeEmission", {"Color": sock_out(P, "ContrastColor"),
                                          "Strength": nb.math("MULTIPLY_ADD", v, 6.0, 1.5)})
    em_m = nb.node("ShaderNodeEmission", {"Color": v, "Strength": 1.0})
    m1 = nb.node("ShaderNodeMixShader", {0: sock_out(P, "Mono"), 1: em_c.outputs[0], 2: em_m.outputs[0]})
    m2 = nb.node("ShaderNodeMixShader", {0: sock_out(P, "Xray"), 1: m1.outputs[0],
                                        2: nb.node("ShaderNodeBsdfTransparent").outputs[0]})
    out = nb.node("ShaderNodeOutputMaterial")
    nb.link(m2.outputs[0], out.inputs["Surface"])
    auto_layout(m.node_tree)
    mats["particle"] = m
    return mats


def set_kind_colors(pulm_by_vessel_type: bool):
    """種別コード 0..6 = 動脈, 静脈, 肺動脈, 肺静脈, 門脈, 右心, 左心
    既定は酸素化で色分け（肺動脈=水色, 肺静脈=赤）。pulm_by_vessel_type=True なら
    「動脈は赤・静脈は水色」を血管の種類どおり厳密に適用（肺動脈=赤, 肺静脈=水色）。"""
    m = bpy.data.materials.get("CS_Vessel")
    if not m:
        return
    red, cyan, portal = srgb(ARTERY_RED), srgb(VEIN_CYAN), srgb(PORTAL_CYAN)
    pa, pv = (red, cyan) if pulm_by_vessel_type else (cyan, red)
    cols = [red, cyan, pa, pv, portal, srgb((0.45, 0.70, 0.90)), srgb((0.75, 0.15, 0.15))]
    els = m.node_tree.nodes["KindColors"].color_ramp.elements
    for el, c in zip(els, cols):
        el.color = c


# --------------------------------------------------------------------------------------
# 表示モードの適用
# --------------------------------------------------------------------------------------

def ensure_world():
    w = bpy.data.worlds.get("CS_World") or bpy.data.worlds.new("CS_World")
    if not w.node_tree:
        try:
            w.use_nodes = True
        except Exception:
            pass
    bg = next((n for n in w.node_tree.nodes if n.type == "BACKGROUND"), None)
    if bg is None:
        w.node_tree.nodes.clear()
        bg = w.node_tree.nodes.new("ShaderNodeBackground")
        out = w.node_tree.nodes.new("ShaderNodeOutputWorld")
        w.node_tree.links.new(bg.outputs[0], out.inputs[0])
    return w, bg


def apply_display(scene, s, rows_info=None):
    """s: scene.contrast_sim。モード・WW/WL・X線係数などを CS_Params に流し込む。"""
    disp = s.display
    if s.modality == "MRI" and disp == "XRAY":
        disp = "MONO"
    mono = 1.0 if disp == "MONO" else 0.0
    xray = 1.0 if disp == "XRAY" else 0.0
    set_param("Mono", mono)
    set_param("Xray", xray)
    set_param("Invert", 1.0 if s.xray_invert else 0.0)
    set_param("Subtract", 1.0 if s.dsa_subtract else 0.0)
    if s.modality == "MRI":
        lo, wd, ref, solid = s.mri_level - s.mri_width / 2, s.mri_width, 8.0, 0.08
    else:
        lo, wd, ref, solid = s.ct_level - s.ct_width / 2, s.ct_width, 350.0, 1.0
    if s.modality == "ANGIO":
        ref = 120.0
    set_param("WinLow", lo)
    set_param("WinWidth", max(wd, 1e-3))
    set_param("Ref", ref)
    set_param("SolidMono", solid)
    set_param("XrayMu", s.xray_mu * 0.1)        # cm²/g × (g/mg=1e-3) × (cm/m=100)
    set_param("Laminar", 1.0 if s.laminar else 0.0)
    set_param("Mottle", s.mottle)
    set_param("ContrastColor", (*s.contrast_color[:3], 1.0))
    mt = bpy.data.materials.get("CS_Vessel")
    if mt:
        mt.node_tree.nodes["Shade"].inputs["Opacity"].default_value = s.wall_opacity
    mb = bpy.data.materials.get("CS_Bone")
    if mb:
        mb.node_tree.nodes["Solid"].inputs["Opacity"].default_value = s.bone_opacity
    set_kind_colors(s.pulm_by_vessel_type)

    # X線モードは乗算の透過のみ → 順序に依存しない Blended でノイズなく描く
    method = "BLENDED" if disp == "XRAY" else "DITHERED"
    for mname in ("CS_Vessel", "CS_Tissue", "CS_Bone", "CS_Catheter", "CS_Particle"):
        mm = bpy.data.materials.get(mname)
        if mm and mm.surface_render_method != method:
            mm.surface_render_method = method
            if hasattr(mm, "use_transparency_overlap"):
                mm.use_transparency_overlap = True
            mm.use_backface_culling = False

    w, bg = ensure_world()
    scene.world = w
    if disp == "COLOR":
        bg.inputs[0].default_value = (0.02, 0.022, 0.03, 1)
        bg.inputs[1].default_value = 1.0
        _view_transform(scene, "AgX")
    elif disp == "MONO":
        bg.inputs[0].default_value = (0, 0, 0, 1)
        _view_transform(scene, "Standard")
    else:
        v = 0.0 if s.xray_invert else 0.82
        bg.inputs[0].default_value = (v, v, v, 1)
        bg.inputs[1].default_value = 1.0
        _view_transform(scene, "Standard")
    for o in scene.objects:
        if o.get("cs_role") == "light":
            o.hide_viewport = o.hide_render = disp != "COLOR"


def _view_transform(scene, name):
    try:
        scene.view_settings.view_transform = name
        scene.view_settings.look = "None"
    except TypeError:
        pass
