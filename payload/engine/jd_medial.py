# -*- coding: utf-8 -*-
"""精雕同源抽中线内核：线段 Voronoi 中轴 (medial axis)。

路线与 ChristianHartmann/centerline、eadf/centerline.rs 一致，也对应
精雕 FacetFacetInt 的距离面求交：把轮廓每条边作为 Voronoi site，取落在
区域内部的 primary Voronoi 边作为中轴，再按分支显著性剪掉顶点尖刺，
最后把碎段连成笔画链。

不依赖栅格化、不依赖骨架化、不依赖文泰/精雕运行时。
核心依赖 pyvoronoi (Boost.Polygon) 与 shapely，二者为通用开源库。

参考：
  https://github.com/ChristianHartmann/centerline  (MIT, medial.py/prune.py)
  https://github.com/eadf/centerline.rs            (AGPL, 角度剪刺思路)
  https://github.com/japzi/jspoly                  (Boost.Polygon JS 版)
"""
from __future__ import annotations

import json
import math
from collections import defaultdict

try:
    import pyvoronoi
    _CURVE_ERRORS = (getattr(pyvoronoi, "FocusOnDirectixException", Exception),
                     getattr(pyvoronoi, "UnsolvableParabolaEquation", Exception))
except Exception:  # pragma: no cover
    pyvoronoi = None
    _CURVE_ERRORS = (Exception,)

try:
    from shapely.geometry import LineString, Point, Polygon
except Exception:  # pragma: no cover
    LineString = Point = Polygon = None

# ---- 可调参数（对照开源实现与精雕 CLinePoint 容差） ------------------------
GRID = 1000.0          # Voronoi 整数坐标放大倍数（Boost 用整数）
SAMPLE_STEP = 0.02     # 曲线/直线离散步长（原几何单位）
TAU_BETA = 1.03        # 分支显著性 beta=arc/chord 阈值 (Hartmann 实测)
MIN_CHAIN_LEN = 0.0    # 连链后最短长度过滤


# ---------------------------------------------------------------------------
# 轮廓分组：外框 + 内孔
# ---------------------------------------------------------------------------
def _clean_ring(points, closed):
    pts = []
    for p in points:
        q = (float(p[0]), float(p[1]))
        if not pts or (abs(q[0] - pts[-1][0]) > 1e-12 or
                       abs(q[1] - pts[-1][1]) > 1e-12):
            pts.append(q)
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts.pop()
        closed = True
    return pts, closed


def group_glyphs(polys):
    """把 [(points, closed), ...] 分成多个字形，每个字形 = 外框 + 内孔列表。

    用 shapely 的包含关系：被某闭合环包含且面积最小的环是其直接子孔；
    没有父环的是字形外框。若无 shapely，退化为按 x 区间分组、最大环为外框。
    """
    rings = []
    for idx, (points, closed) in enumerate(polys):
        pts, cl = _clean_ring(points, closed)
        if len(pts) < 3:
            continue
        rings.append({"idx": idx, "pts": pts, "closed": cl})

    if not rings:
        return []

    if Polygon is not None and all(r["closed"] for r in rings):
        pgons = [Polygon(r["pts"]) for r in rings]
        parent = [None] * len(rings)
        for i in range(len(rings)):
            best, area = None, float("inf")
            for j in range(len(rings)):
                if i == j:
                    continue
                if pgons[j].contains(pgons[i]) and pgons[j].area < area:
                    best, area = j, pgons[j].area
            parent[i] = best
        glyphs = []
        for i in range(len(rings)):
            if parent[i] is None:
                holes = [j for j in range(len(rings)) if parent[j] == i]
                glyphs.append({
                    "outer": rings[i]["pts"],
                    "holes": [rings[j]["pts"] for j in holes],
                    "idx": rings[i]["idx"],
                })
        if glyphs:
            return glyphs

    # 退化：按 x 重叠分组
    items = sorted(rings, key=lambda r: min(p[0] for p in r["pts"]))
    groups = []
    for r in items:
        x0 = min(p[0] for p in r["pts"]); x1 = max(p[0] for p in r["pts"])
        placed = False
        for g in groups:
            gx0 = min(min(p[0] for p in z["pts"]) for z in g)
            gx1 = max(max(p[0] for p in z["pts"]) for z in g)
            if x0 <= gx1 + 1e-6 and x1 >= gx0 - 1e-6:
                g.append(r); placed = True; break
        if not placed:
            groups.append([r])
    out = []
    for g in groups:
        by_area = sorted(g, key=lambda r: abs(Polygon(r["pts"]).area) if Polygon else 1,
                         reverse=True)
        out.append({"outer": by_area[0]["pts"],
                    "holes": [z["pts"] for z in by_area[1:]],
                    "idx": by_area[0]["idx"]})
    return out


# ---------------------------------------------------------------------------
# 线段 Voronoi 中轴
# ---------------------------------------------------------------------------
def _segments_of_glyph(glyph):
    segs = []
    for ring in [glyph["outer"]] + glyph["holes"]:
        n = len(ring)
        for i in range(n):
            a = ring[i]; b = ring[(i + 1) % n]
            if math.hypot(b[0] - a[0], b[1] - a[1]) <= 1e-12:
                continue
            segs.append((a, b))
    return segs


def _region_shape(glyph):
    if Polygon is None:
        return None
    return Polygon(glyph["outer"], glyph["holes"])


def _dist_point_seg(p, a, b):
    vx = b[0] - a[0]; vy = b[1] - a[1]
    ln2 = vx * vx + vy * vy
    if ln2 <= 1e-18:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    t = ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / ln2
    t = max(0.0, min(1.0, t))
    return math.hypot(p[0] - (a[0] + t * vx), p[1] - (a[1] + t * vy))


def medial_segments(glyph, debug=None):
    """对单个字形求中轴碎段。返回 [{a,b,r0,r1}, ...]（原几何单位）。"""
    if pyvoronoi is None or Point is None:
        return []
    segs = _segments_of_glyph(glyph)
    if len(segs) < 2:
        return []
    region = _region_shape(glyph)
    if region is None:
        return []

    pv = pyvoronoi.Pyvoronoi(1.0)
    for a, b in segs:
        pv.AddSegment([[a[0] * GRID, a[1] * GRID],
                       [b[0] * GRID, b[1] * GRID]])
    pv.Construct()

    edges = pv.GetEdges()
    cells = pv.GetCells()
    vertices = pv.GetVertices()
    vid_coord = {i: (v.X / GRID, v.Y / GRID)
                 for i, v in enumerate(vertices)}

    out = []
    step_grid = SAMPLE_STEP * GRID
    for eidx, e in enumerate(edges):
        if not getattr(e, "is_primary", False):
            continue
        a_i, b_i = e.start, e.end
        if a_i < 0 or b_i < 0:
            continue  # 无穷边
        p0 = vid_coord.get(a_i); p1 = vid_coord.get(b_i)
        if p0 is None or p1 is None:
            continue
        # 曲线边精确离散，直线边细分
        if getattr(e, "is_linear", True):
            n = max(1, int(math.dist(p0, p1) / SAMPLE_STEP) + 1)
            samples = [(p0[0] + (p1[0] - p0[0]) * k / n,
                        p0[1] + (p1[1] - p0[1]) * k / n) for k in range(n + 1)]
        else:
            try:
                samples = [(q[0] / GRID, q[1] / GRID)
                           for q in pv.DiscretizeCurvedEdge(eidx, step_grid, 1.0)]
            except _CURVE_ERRORS:
                samples = [p0, p1]
        if len(samples) < 2:
            continue
        # 内部测试：取中点
        mid = samples[len(samples) // 2]
        if not region.covers(Point(mid[0], mid[1])):
            continue
        # 半径：到两端 cell 的 site 距离（取两 cell 最小距离）
        cell0 = cells[e.cell] if 0 <= e.cell < len(cells) else None
        twin_edge = edges[e.twin] if 0 <= e.twin < len(edges) else None
        cell1 = cells[twin_edge.cell] if twin_edge is not None and 0 <= twin_edge.cell < len(cells) else None
        radii = []
        for p in samples:
            pg = (p[0] * GRID, p[1] * GRID)
            ds = []
            for c in (cell0, cell1):
                if c is None:
                    continue
                site = c.site
                if 0 <= site < len(segs):
                    a, b = segs[site]
                    ds.append(_dist_point_seg(p, a, b))
            radii.append(min(ds) / GRID if ds else 0.0)
        # 生成 site 的边方向（eadf 角剪刺用）：cell0/cell1 若含 segment，记其方向
        site_dirs = []
        for c in (cell0, cell1):
            d = None
            if c is not None:
                site = c.site
                if 0 <= site < len(segs):
                    a, b = segs[site]
                    L = math.hypot(b[0] - a[0], b[1] - a[1])
                    if L > 1e-12:
                        d = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
            site_dirs.append(d)
        for k in range(len(samples) - 1):
            s0, s1 = samples[k], samples[k + 1]
            L = math.hypot(s1[0] - s0[0], s1[1] - s0[1])
            if L < 1e-9:
                continue
            mdir = ((s1[0] - s0[0]) / L, (s1[1] - s0[1]) / L)
            # 中轴边与生成它的任一条轮廓边几乎垂直 => 顶点尖刺 (eadf)
            spike = False
            for d in site_dirs:
                if d is None:
                    continue
                dot = abs(mdir[0] * d[0] + mdir[1] * d[1])
                if dot < 0.38:  # cos(67.7°)：近垂直
                    spike = True
                    break
            out.append({"a": s0, "b": s1, "r0": radii[k], "r1": radii[k + 1],
                        "spike": spike})
    if debug is not None:
        debug.setdefault("medial_segments", []).append(len(out))
    return out


# ---------------------------------------------------------------------------
# 建图 / 剪枝 / 连链
# ---------------------------------------------------------------------------
def _dedup_graph(segs, Q=1e5):
    pts, idx, rad = [], {}, {}
    def gid(p, r):
        k = (round(p[0] * Q), round(p[1] * Q))
        if k not in idx:
            idx[k] = len(pts); pts.append((p[0], p[1])); rad[idx[k]] = r
        elif r > rad[idx[k]]:
            rad[idx[k]] = r
        return idx[k]
    seen, edges = set(), []
    for s in segs:
        a = gid(s["a"], s["r0"]); b = gid(s["b"], s["r1"])
        if a == b:
            continue
        e = (min(a, b), max(a, b))
        if e in seen:
            continue
        seen.add(e); edges.append(e)
    return pts, rad, edges


def _arc_len(rings, p, q):
    if Point is None:
        return math.inf
    best = None
    for ring in rings:
        if len(ring) < 2:
            continue
        ln = LineString(ring + [ring[0]])
        gap = abs(ln.project(Point(p[0], p[1])) - ln.project(Point(q[0], q[1])))
        a = min(gap, ln.length - gap)
        if best is None or a < best:
            best = a
    return best if best is not None else math.inf


def _branch(edges, adj, leaf):
    chain, node, prev = [], leaf, -1
    while True:
        nb = [ei for ei in adj[node] if ei != prev]
        if len(nb) != 1:
            return chain, node
        ei = nb[0]; chain.append(ei)
        a, b = edges[ei]
        nxt = b if a == node else a
        node, prev = nxt, ei
        if len(adj[node]) != 2:
            return chain, node


def prune_spikes(segs, glyph, tau=TAU_BETA, debug=None):
    pts, rad, edges = _dedup_graph(segs)
    if not edges:
        return segs
    rings = [glyph["outer"]] + glyph["holes"]
    alive = set(range(len(edges)))
    for _ in range(200):
        adj = defaultdict(list)
        for ei in alive:
            a, b = edges[ei]; adj[a].append(ei); adj[b].append(ei)
        leaves = [n for n in adj if len(adj[n]) == 1]
        comp_size = {}
        seen = set()
        for ei in alive:
            if ei in seen:
                continue
            stack = [ei]; comp = []
            while stack:
                x = stack.pop()
                if x in seen or x not in alive:
                    continue
                seen.add(x); comp.append(x)
                a, b = edges[x]
                for y in adj[a] + adj[b]:
                    if y not in seen:
                        stack.append(y)
            for x in comp:
                comp_size[x] = len(comp)
        cand = []
        for leaf in leaves:
            chain, base = _branch(edges, adj, leaf)
            if not chain:
                continue
            chord = 2.0 * rad[base]
            if chord <= 1e-9:
                continue
            arc = _arc_len(rings, pts[leaf], pts[base])
            if not math.isfinite(arc):
                continue
            beta = arc / chord
            if beta < tau and any(comp_size.get(e, 0) > 1 for e in chain):
                cand.append((beta, chain))
        if not cand:
            break
        cand.sort()
        for _, chain in cand[:1]:
            for ei in chain:
                alive.discard(ei)
    out = []
    for ei in sorted(alive):
        a, b = edges[ei]
        out.append({"a": pts[a], "b": pts[b], "r0": rad[a], "r1": rad[b]})
    if debug is not None:
        debug.setdefault("pruned_edges", []).append((len(edges), len(out)))
    return out


def chain_segments(segs, Q=1e5):
    pts, rad, edges = _dedup_graph(segs)
    if not edges:
        return []
    adj = defaultdict(list)
    for i, (a, b) in enumerate(edges):
        adj[a].append(i); adj[b].append(i)
    used = set()
    chains = []
    def walk(start, ei):
        ch = [start]; used.add(ei)
        a, b = edges[ei]; cur = b if a == start else a
        ch.append(cur)
        while len(adj[cur]) == 2:
            nxt = [x for x in adj[cur] if x != ei and x not in used]
            if not nxt:
                break
            ei2 = nxt[0]; used.add(ei2)
            a2, b2 = edges[ei2]; nn = b2 if a2 == cur else a2
            ch.append(nn); cur = nn; ei = ei2
        return ch
    # 从分叉/端点出发
    for s in [n for n in adj if len(adj[n]) != 2]:
        for ei in adj[s]:
            if ei not in used:
                chains.append(walk(s, ei))
    for ei in range(len(edges)):
        if ei not in used:
            a, b = edges[ei]; used.add(ei)
            chains.append(walk(a, ei))
    out = []
    for ch in chains:
        poly = [pts[n] for n in ch]
        if len(poly) >= 2 and math.dist(poly[0], poly[-1]) > MIN_CHAIN_LEN:
            out.append(poly)
    return out


# ---------------------------------------------------------------------------
# 对外入口
# ---------------------------------------------------------------------------
import os
import subprocess
import sys

_ASSETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets")


def _find_node():
    """定位 Node 运行时：优先 PATH，其次 WorkBuddy 内置，最后常见安装位置。"""
    import shutil
    exe = shutil.which("node")
    if exe:
        return exe
    home = os.path.expanduser("~")
    candidates = [
        os.path.join(home, ".workbuddy", "binaries", "node", "versions"),
        os.path.join(os.environ.get("LOCALAPPDATA", ""), "Programs"),
    ]
    for base in candidates:
        if not os.path.isdir(base):
            continue
        for root, dirs, files in os.walk(base):
            if "node.exe" in files:
                return os.path.join(root, "node.exe")
            if "node" in files and os.name != "nt":
                return os.path.join(root, "node")
    return None


def extract_centerlines_via_jspoly(polys, debug=None, filter_angle=1.5708, tau=1.03):
    """主引擎：jspoly 线段 Voronoi 中轴（Boost.Polygon 的 JS 移植）。

    效果已在 26 字符轮廓上验证：干净、居中、曲线笔画完整。
    通过内置 Node 调用本地 runner，运行期不依赖文泰/精雕。
    """
    if debug is None:
        debug = {}
    glyphs = group_glyphs(polys)
    payload = {
        "scale": 1000,
        "filter_angle": filter_angle,
        "tau": tau,
        "glyphs": [
            {"outer": [list(p) for p in g["outer"]],
             "holes": [[list(p) for p in h] for h in g["holes"]]}
            for g in glyphs
        ],
    }
    node = _find_node()
    runner = os.path.join(_ASSETS, "medial_runner.js")
    if node is None or not os.path.isfile(runner):
        return None
    try:
        proc = subprocess.run(
            [node, runner],
            input=json.dumps(payload),
            capture_output=True, text=True, timeout=120,
        )
    except Exception as exc:
        if debug is not None:
            debug["jspoly_error"] = str(exc)
        return None
    if proc.returncode != 0:
        if debug is not None:
            debug["jspoly_error"] = proc.stderr[-500:]
        return None
    try:
        data = json.loads(proc.stdout)
    except Exception as exc:
        if debug is not None:
            debug["jspoly_error"] = "bad json: " + str(exc)
        return None
    out = [(ch, False) for ch in data.get("chains", []) if len(ch) >= 2]
    debug["glyphs"] = len(glyphs)
    debug["engine"] = "jspoly"
    debug["medial_paths"] = len(out)
    return out


def extract_centerlines(polys, debug=None):
    """输入 [(points, closed), ...]，输出 [(centerline_points, closed), ...]。

    默认用 jspoly 线段 Voronoi 中轴；若 Node 不可用则回退到 pyvoronoi 路径。
    两条路径都是解析中轴，不做栅格化/骨架化。
    """
    if debug is None:
        debug = {}
    out = extract_centerlines_via_jspoly(polys, debug)
    if out is not None:
        return out
    # fallback: pyvoronoi
    glyphs = group_glyphs(polys)
    out = []
    for g in glyphs:
        med = medial_segments(g, debug)
        if not med:
            continue
        pruned = prune_spikes(med, g, debug=debug)
        for ch in chain_segments(pruned):
            out.append((ch, False))
    debug["glyphs"] = len(glyphs)
    debug["engine"] = "pyvoronoi"
    debug["medial_paths"] = len(out)
    return out
