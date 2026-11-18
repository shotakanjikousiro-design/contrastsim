"""ノードツリーを Python から組み立てるための小さなヘルパ（Shader / Geometry 共通）"""
import bpy


def sock_in(node, key):
    if isinstance(key, int):
        return node.inputs[key]
    for s in node.inputs:
        if s.enabled and (s.name == key or s.identifier == key):
            return s
    return node.inputs[key]


def sock_out(node, key):
    if isinstance(key, int):
        return node.outputs[key]
    for s in node.outputs:
        if s.enabled and (s.name == key or s.identifier == key):
            return s
    return node.outputs[key]


class NB:
    """NB(tree).node('ShaderNodeMath', {0: a, 1: 2.0}, operation='ADD')"""

    def __init__(self, tree, clear=True):
        self.tree = tree
        if clear:
            tree.nodes.clear()

    def node(self, idname, inputs=None, label=None, name=None, **attrs):
        n = self.tree.nodes.new(idname)
        for k, v in attrs.items():
            setattr(n, k, v)
        if label:
            n.label = label
        if name:
            n.name = name
        for k, v in (inputs or {}).items():
            self.set(n, k, v)
        return n

    def set(self, node, key, val):
        s = sock_in(node, key)
        if isinstance(val, bpy.types.NodeSocket):
            self.tree.links.new(val, s)
        elif isinstance(val, bpy.types.Node):
            self.tree.links.new(val.outputs[0], s)
        else:
            s.default_value = val

    def link(self, a, b):
        self.tree.links.new(a, b)

    # ---- よく使うもの ----
    def math(self, op, a, b=0.0, c=None, clamp=False):
        ins = {0: a, 1: b}
        if c is not None:
            ins[2] = c
        return self.node("ShaderNodeMath", ins, operation=op, use_clamp=clamp).outputs[0]

    def vmath(self, op, a, b=None, out="Vector"):
        ins = {0: a}
        if b is not None:
            ins[1 if op != "SCALE" else 3] = b
        n = self.node("ShaderNodeVectorMath", ins, operation=op)
        return sock_out(n, out)

    def value(self, v, name=None, label=None):
        n = self.node("ShaderNodeValue", name=name, label=label or name)
        n.outputs[0].default_value = v
        return n


def ensure_group(name, kind="ShaderNodeTree"):
    ng = bpy.data.node_groups.get(name)
    if ng is None:
        ng = bpy.data.node_groups.new(name, kind)
    else:
        ng.nodes.clear()
        ng.interface.clear()
    return ng


def add_socket(tree, name, in_out, stype, default=None):
    s = tree.interface.new_socket(name=name, in_out=in_out, socket_type=stype)
    if default is not None and hasattr(s, "default_value"):
        s.default_value = default
    return s


def auto_layout(tree, dx=230, dy=170):
    """リンクの深さで列を決める簡易レイアウト（ノードエディタで読みやすくするため）"""
    nodes = list(tree.nodes)
    incoming = {n: [] for n in nodes}
    for l in tree.links:
        incoming[l.to_node].append(l.from_node)
    depth = {}

    def d(n, guard=0):
        if n in depth:
            return depth[n]
        if guard > 200:
            return 0
        depth[n] = 0
        depth[n] = 1 + max((d(m, guard + 1) for m in incoming[n]), default=-1)
        return depth[n]

    cols = {}
    for n in nodes:
        cols.setdefault(d(n), []).append(n)
    for c, lst in cols.items():
        for i, n in enumerate(lst):
            n.location = (c * dx, -i * dy)
