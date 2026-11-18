"""
gn_vessel.py  ―  Geometry Nodes: 中心線カーブ → 血管チューブ ＋ 流れの粒子
===========================================================================
入力: CS_Vessels（Curves オブジェクト）。各カーブ = 1 血管セグメント（流れの向きに並ぶ）
  point 属性: radius
  curve 属性: cs_row（LUT の行 v 座標）, cs_vel（平均流速 m/s）, cs_kind（種別コード）
出力:
  (1) チューブメッシュ（t_local = 始点からの距離 / 流速 を頂点属性に格納 → シェーダーが LUT を引く）
  (2) 粒子: 層流（放物線速度分布）で中心ほど速く流れ、LUT の濃度があるところにだけ現れる。
      状態を持たない決定論的な式で位置を計算するので、タイムラインをスクラブしても破綻しない。
"""
import math
import bpy

from .nodes_util import NB, ensure_group, add_socket, auto_layout, sock_out

TREE = "CS_VesselGN"


def build(mat_vessel, mat_particle, lut):
    ng = ensure_group(TREE, "GeometryNodeTree")
    add_socket(ng, "Geometry", "INPUT", "NodeSocketGeometry")
    add_socket(ng, "Geometry", "OUTPUT", "NodeSocketGeometry")
    nb = NB(ng, clear=False)
    gi = nb.node("NodeGroupInput")
    go = nb.node("NodeGroupOutput")
    # 描画しないカーブ（心腔の代表線など。心腔は実メッシュで表示）を除く
    hid = nb.node("GeometryNodeInputNamedAttribute", {"Name": "cs_hidden"}, data_type="FLOAT")
    vis = nb.node("GeometryNodeDeleteGeometry", {"Geometry": gi.outputs[0],
                                                  "Selection": nb.math("GREATER_THAN", sock_out(hid, "Attribute"), 0.5)},
                  domain="CURVE")
    curves = vis.outputs[0]

    def named(name, dtype="FLOAT"):
        return sock_out(nb.node("GeometryNodeInputNamedAttribute", {"Name": name}, data_type=dtype), "Attribute")

    def store(geo, name, value, dtype="FLOAT", domain="POINT"):
        n = nb.node("GeometryNodeStoreNamedAttribute", {"Geometry": geo, "Name": name, "Value": value},
                    data_type=dtype, domain=domain)
        return n.outputs[0]

    # Python 側から書き換えるパラメータ
    ts = nb.value(1.0, name="V_TimeScale")
    lut_scale = nb.value(2.0, name="V_LutScale")
    lut_off = nb.value(1.0 / 1024, name="V_LutOffset")
    ref = nb.value(350.0, name="V_Ref")
    spacing = nb.value(0.004, name="V_Spacing")
    psize = nb.value(0.0011, name="V_PSize")
    laminar = nb.value(1.0, name="V_Laminar")
    time = nb.math("MULTIPLY", sock_out(nb.node("GeometryNodeInputSceneTime"), "Seconds"), ts.outputs[0])

    # ---------------- (1) チューブ ----------------
    spl = nb.node("GeometryNodeSplineParameter")
    t_local = nb.math("DIVIDE", sock_out(spl, "Length"), named("cs_vel"))
    g = store(curves, "t_local", t_local)
    radius = sock_out(nb.node("GeometryNodeInputRadius"), "Radius")
    g = store(g, "cs_r", radius)
    prof = nb.node("GeometryNodeCurvePrimitiveCircle", {"Resolution": 12, "Radius": 1.0})
    c2m = nb.node("GeometryNodeCurveToMesh", {"Curve": g, "Profile Curve": prof.outputs[0],
                                               "Scale": radius, "Fill Caps": True})
    smooth = nb.node("GeometryNodeSetShadeSmooth", {"Mesh": c2m.outputs[0]})
    tubes = nb.node("GeometryNodeSetMaterial", {"Geometry": smooth.outputs[0], "Material": mat_vessel}).outputs[0]

    # ---------------- (2) 粒子 ----------------
    c = store(curves, "cs_L0", sock_out(nb.node("GeometryNodeSplineParameter"), "Length"))
    c = store(c, "cs_cidx", sock_out(nb.node("GeometryNodeInputIndex"), "Index"), dtype="INT", domain="CURVE")
    c = store(c, "cs_len", sock_out(nb.node("GeometryNodeSplineLength"), "Length"), domain="CURVE")
    pts = nb.node("GeometryNodeCurveToPoints", {"Curve": c, "Length": spacing.outputs[0]}, mode="LENGTH")
    # 太い血管ほど断面に多くの粒子（≈ 断面積に比例、上限 12）
    amt = nb.math("MINIMUM", nb.math("FLOOR", nb.math("POWER", nb.math("DIVIDE", named("radius"), 0.0022), 2.0)), 12.0)
    amt = nb.math("MAXIMUM", amt, 1.0)
    dup = nb.node("GeometryNodeDuplicateElements", {"Geometry": sock_out(pts, "Points"), "Amount": amt},
                  domain="POINT")
    idx = sock_out(nb.node("GeometryNodeInputIndex"), "Index")

    def rnd(seed):
        return sock_out(nb.node("FunctionNodeRandomValue", {"ID": idx, "Seed": seed}, data_type="FLOAT"), "Value")

    rho = nb.math("SQRT", rnd(11))                       # 断面内で一様
    theta = nb.math("MULTIPLY", rnd(23), 2 * math.pi)
    phase = nb.math("MULTIPLY", rnd(37), nb.math("MULTIPLY", spacing.outputs[0], 3.0))
    # 層流: 速度 = 2·v̄·(1 − ρ²)。壁際で止まりきらないよう下限を設ける
    para = nb.math("MULTIPLY", nb.math("SUBTRACT", 1.0, nb.math("MULTIPLY", rho, rho)), 2.0)
    sf = nb.math("MAXIMUM", nb.math("MULTIPLY_ADD", laminar.outputs[0], nb.math("SUBTRACT", para, 1.0), 1.0), 0.15)
    vel = named("cs_vel")
    L = nb.math("FLOORED_MODULO",
                nb.math("ADD", nb.math("ADD", named("cs_L0"), phase), nb.math("MULTIPLY", nb.math("MULTIPLY", vel, sf), time)),
                named("cs_len"))
    samp = nb.node("GeometryNodeSampleCurve", {"Curves": c, "Value": radius, "Length": L,
                                                "Curve Index": named("cs_cidx", "INT")},
                   mode="LENGTH", use_all_curves=False, data_type="FLOAT")
    T, N = sock_out(samp, "Tangent"), sock_out(samp, "Normal")
    B = nb.vmath("CROSS_PRODUCT", T, N)
    dirv = nb.vmath("ADD", nb.vmath("SCALE", N, nb.math("COSINE", theta)), nb.vmath("SCALE", B, nb.math("SINE", theta)))
    off = nb.vmath("SCALE", dirv, nb.math("MULTIPLY", nb.math("MULTIPLY", rho, sock_out(samp, "Value")), 0.8))
    pos = nb.vmath("ADD", sock_out(samp, "Position"), off)
    # この粒子が感じる濃度 = LUT[row, t − τ],  τ = L / (v·sf)
    tau = nb.math("DIVIDE", L, nb.math("MULTIPLY", vel, sf))
    u = nb.math("MULTIPLY", nb.math("MULTIPLY_ADD", nb.math("SUBTRACT", time, tau), lut_scale.outputs[0], 0.5),
                lut_off.outputs[0])
    vec = nb.node("ShaderNodeCombineXYZ", {"X": u, "Y": named("cs_row")})
    img = nb.node("GeometryNodeImageTexture", {"Image": lut, "Vector": vec.outputs[0]},
                  interpolation="Linear", extension="EXTEND", name="LUT")
    sep = nb.node("FunctionNodeSeparateColor", {"Color": sock_out(img, "Color")})
    vis = nb.math("GREATER_THAN", tau, sock_out(sep, "Blue"))
    val = nb.math("MULTIPLY", nb.math("DIVIDE", sock_out(sep, "Red"), ref.outputs[0], clamp=True), vis)
    keep = nb.node("GeometryNodeDeleteGeometry", {"Geometry": dup.outputs[0],
                                                   "Selection": nb.math("LESS_THAN", val, 0.03)}, domain="POINT")
    moved = nb.node("GeometryNodeSetPosition", {"Geometry": keep.outputs[0], "Position": pos})
    pts2 = store(moved.outputs[0], "cs_val", val)
    sphere = nb.node("GeometryNodeMeshIcoSphere", {"Radius": 1.0, "Subdivisions": 1})
    sphere_m = nb.node("GeometryNodeSetMaterial", {"Geometry": sphere.outputs[0], "Material": mat_particle})
    scale = nb.math("MULTIPLY", nb.math("MULTIPLY", psize.outputs[0], nb.math("MULTIPLY_ADD", nb.math("SQRT", val), 0.6, 0.4)),
                    nb.math("MINIMUM", nb.math("MAXIMUM", nb.math("DIVIDE", radius, 0.003), 0.6), 2.5))
    inst = nb.node("GeometryNodeInstanceOnPoints", {"Points": pts2, "Instance": sphere_m.outputs[0], "Scale": scale})
    sw = nb.node("GeometryNodeSwitch", {"True": inst.outputs[0]}, input_type="GEOMETRY", name="V_Particles")
    sw.inputs[0].default_value = False
    join = nb.node("GeometryNodeJoinGeometry")
    nb.link(tubes, join.inputs[0])
    nb.link(sw.outputs[0], join.inputs[0])
    nb.link(join.outputs[0], go.inputs[0])
    auto_layout(ng)
    return ng


def set_values(**kw):
    ng = bpy.data.node_groups.get(TREE)
    if not ng:
        return
    for k, v in kw.items():
        if k == "particles":
            ng.nodes["V_Particles"].inputs[0].default_value = bool(v)
        elif k == "lut":
            ng.nodes["LUT"].inputs["Image"].default_value = v
        else:
            ng.nodes[f"V_{k}"].outputs[0].default_value = v
