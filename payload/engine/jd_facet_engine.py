# -*- coding: utf-8 -*-
"""精雕「计算中心线」1:1 复刻引擎 —— facet Voronoi 版。

机制依据（逐指令反汇编，见 _analysis/三块硬骨头_逐指令结论.md）：
  1. CurveToFacet：转角 π/6 分段，直线保持 → facet（直线/圆弧）
  2. 每个 facet 抬成距离面：直线→平面(z=到边距离)，圆弧/角点→圆锥(C+R(cosθ,sinθ))
  3. FacetFacetInt 两两求交 = 到两条边等距的点轨迹 = **线段 Voronoi**
       线/线 → 角平分线；线/点(角点) → 抛物线；点/点 → 中垂线
  4. IsFilled：中心线点双半径，沿链两侧累加各 ≥2.6 才保留（滤短伪枝）
  5. DefineCornerCurve：端点延伸到真实角点
  6. CMiniCurve::RefineCurve：删近共线点 θ=min(0.2*尺度,0.001)，叉积<0.0001
     （不做 Chaikin/RDP 平滑——那会改形状，精雕不这么干）

本文件只依赖：Python 标准库 + Shapely（GEOS 的 segment Voronoi 就是上面的
线/线、线/点、点/点解析求交）。运行期不依赖文泰/精雕/PS6/datacllt.dll。

若 NX 内置 Python 无 Shapely，可随插件附带 shapely+GEOS 的纯二进制轮子
（第三方几何库，不属于被禁止的文泰/精雕依赖）。
"""
import collections
import math

from shapely.geometry import Polygon, LineString, MultiLineString, box
from shapely.ops import voronoi_diagram, unary_union


# -------------------- 1. CurveToFacet：π/6 转角分段 --------------------
TURN = math.pi / 6.0          # 0.5235987756，CurveToFacet 常量
MERGE_EPS = 1e-6              # CurveToFacet 点重合阈值


def curve_to_facet(ring, turn=TURN):
    """把闭合轮廓折线合并成 facet：连续近共线的点并成一条 facet。

    对应 CurveToFacet：|cos 夹角|>0.999999（≈转角<π/6）视为同一 facet，
    转角超限处切开。直线笔画因此保持为一条 facet，不会被打成离散点梯子。
    """
    pts = [tuple(p) for p in ring]
    if len(pts) > 1 and math.dist(pts[0], pts[-1]) < MERGE_EPS:
        pts = pts[:-1]
    n = len(pts)
    if n < 3:
        return pts
    cos_th = math.cos(turn)

    def unit(a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        L = math.hypot(dx, dy)
        return (dx / L, dy / L) if L > 1e-15 else None

    # 从每个点出发的方向
    dirs = [unit(pts[i], pts[(i + 1) % n]) for i in range(n)]
    facets = []
    start = 0
    for i in range(1, n):
        d0, d1 = dirs[start], dirs[i]
        if d0 is None or d1 is None:
            continue
        dot = d0[0] * d1[0] + d0[1] * d1[1]
        if abs(dot) < cos_th:      # 转角超限 → 在 i 处切 facet
            facets.append(pts[start:i + 1])
            start = i
    facets.append(pts[start:] + pts[:1] if start else pts[:])
    # 归一：每 facet 至少 2 点、去掉相邻重复
    out = []
    for f in facets:
        g = [f[0]]
        for p in f[1:]:
            if math.dist(p, g[-1]) > MERGE_EPS:
                g.append(p)
        if len(g) >= 2:
            if math.dist(g[0], g[-1]) < MERGE_EPS and len(g) == 2:
                continue
            out.append(g)
    return out


# -------------------- 2. 线段 Voronoi（=FacetFacetInt 求交） --------------------
def _iter_lines(g):
    if g is None or g.is_empty:
        return
    if g.geom_type == "LineString":
        yield g
    elif g.geom_type == "Polygon":
        yield from _iter_lines(g.boundary)
    elif hasattr(g, "geoms"):
        for s in g.geoms:
            yield from _iter_lines(s)


def facet_voronoi(poly, tol=1e-7):
    """返回中轴段 [(a, b, r), ...]，a/b=(x,y)，r=到边界距离(节点半径)。

    voronoi_diagram(boundary) 以边界线段为 sites：
      - 线/线 → 角平分线（精雕 plane∩plane）
      - 线/点 → 抛物线（精雕 plane∩cone，即块一的牛顿步）
      - 点/点 → 中垂线（精雕 cone∩cone）
    裁剪到多边形内部即为「到两条轮廓边等距」的中心线候选。
    """
    boundary = poly.boundary
    minx, miny, maxx, maxy = poly.bounds
    margin = max(maxx - minx, maxy - miny) * 2 + 10
    env = box(minx - margin, miny - margin, maxx + margin, maxy + margin)
    vd = voronoi_diagram(boundary, envelope=env)

    raw = []
    for cell in vd.geoms:
        inter = cell.intersection(poly)
        if inter.is_empty:
            continue
        for g in _iter_lines(inter):
            co = list(g.coords)
            for a, b in zip(co, co[1:]):
                if math.dist(a, b) < 1e-9:
                    continue
                mid = ((a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0)
                r = LineString([a, b]).interpolate(0.5, normalized=True).distance(boundary)
                if r > tol:
                    raw.append((a, b, r))
    # 去重（相邻 cell 共享 Voronoi 边）
    seen, segs = set(), []
    for a, b, r in raw:
        k = tuple(sorted(((round(a[0], 6), round(a[1], 6)),
                          (round(b[0], 6), round(b[1], 6)))))
        if k in seen:
            continue
        seen.add(k)
        segs.append((a, b, r))
    return segs


# -------------------- 3. IsFilled：双侧链半径累加 ≥2.6 --------------------
def is_filled_filter(segs, chain_thr, eps=1e-5):
    """模拟 IsFilled(nodeA,nodeB,2.6)：沿每个节点的两条链累加半径，
    两侧都 ≥chain_thr 才保留该 Voronoi 边。chain_thr 为绝对长度(mm)。"""
    def key(p):
        return (round(p[0] / eps), round(p[1] / eps))

    adj = collections.defaultdict(dict)
    rad = {}
    for a, b, r in segs:
        ka, kb = key(a), key(b)
        if ka == kb:
            continue
        rad[ka] = max(rad.get(ka, 0.0), r)
        rad[kb] = max(rad.get(kb, 0.0), r)
        L = math.dist(a, b)
        adj[ka][kb] = (L, r)
        adj[kb][ka] = (L, r)

    def chain_sum(start, first, visited):
        """从 start 经 first 方向累加半径，遇分叉/端点停止。"""
        total = rad.get(first, 0.0)
        prev, cur = start, first
        for _ in range(10000):
            nbrs = [v for v in adj[cur] if v != prev]
            if len(nbrs) != 1:
                break
            nxt = nbrs[0]
            if (cur, nxt) in visited:
                break
            total += rad.get(nxt, 0.0)
            prev, cur = cur, nxt
        return total

    edgevisited = set()
    kept = []
    for a, b, r in segs:
        ka, kb = key(a), key(b)
        if ka == kb:
            continue
        e = frozenset((ka, kb))
        if e in edgevisited:
            continue
        edgevisited.add(e)
        sa = chain_sum(kb, ka, edgevisited)   # 从 b 侧走到 a 方向之外
        sb = chain_sum(ka, kb, edgevisited)   # 从 a 侧走到 b 方向之外
        if sa >= chain_thr and sb >= chain_thr:
            kept.append((a, b, r))
    return kept


# -------------------- 4. CMiniCurve::RefineCurve：删近共线点 --------------------
def refine_curve(pts, theta, cross_thr=0.0001):
    """闭合/开放点链删近共线点：点到前后连线距离≤theta 且叉积<cross_thr 则删。"""
    p = [tuple(q) for q in pts]
    if len(p) <= 3:
        return p
    closed = math.dist(p[0], p[-1]) < 1e-9
    if closed:
        p = p[:-1]
    changed = True
    while changed and len(p) > 3:
        changed = False
        i = 0
        while i < len(p):
            prev = p[(i - 1) % len(p)]
            cur = p[i]
            nxt = p[(i + 1) % len(p)]
            dx, dy = nxt[0] - prev[0], nxt[1] - prev[1]
            L = math.hypot(dx, dy)
            if L < 1e-15:
                del p[i]
                changed = True
                continue
            d = abs(dx * (cur[1] - prev[1]) - dy * (cur[0] - prev[0])) / L
            cr = (cur[0] - prev[0]) * (nxt[1] - cur[1]) - (cur[1] - prev[1]) * (nxt[0] - cur[0])
            if d <= theta and abs(cr) < cross_thr:
                del p[i]
                changed = True
            else:
                i += 1
    if closed and len(p) >= 2:
        p.append(p[0])
    return p


# -------------------- 5. 图 → 中心线折线 --------------------
def _graph(segs, eps=1e-5):
    def key(p):
        return (round(p[0] / eps), round(p[1] / eps))
    adj = collections.defaultdict(dict)
    coord = {}
    for a, b, r in segs:
        ka, kb = key(a), key(b)
        if ka == kb:
            continue
        coord.setdefault(ka, a)
        coord.setdefault(kb, b)
        L = math.dist(a, b)
        adj[ka][kb] = L
        adj[kb][ka] = L
    return adj, coord, key


def _cycle_basis(adj):
    cycles, visited, parent, depth, tree = [], set(), {}, {}, set()
    for root in adj:
        if root in visited:
            continue
        q = collections.deque([root]); visited.add(root); parent[root] = None; depth[root] = 0
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in visited:
                    visited.add(v); parent[v] = u; depth[v] = depth[u] + 1
                    tree.add(frozenset((u, v))); q.append(v)

    def path(u, v):
        pu, pv = [], []
        while depth[u] > depth[v]:
            pu.append(u); u = parent[u]
        while depth[v] > depth[u]:
            pv.append(v); v = parent[v]
        while u != v:
            pu.append(u); pv.append(v); u = parent[u]; v = parent[v]
        return pu + [u] + pv[::-1]

    done = set()
    for u in adj:
        for v in adj[u]:
            e = frozenset((u, v))
            if e in tree or e in done:
                continue
            done.add(e)
            p = path(u, v)
            if len(p) >= 3:
                cycles.append(p)
    return cycles


def _tree_tour(adj, root):
    out = [root]
    def walk(u, parent):
        for v in adj[u]:
            if v == parent:
                continue
            out.append(v); walk(v, u); out.append(u)
    walk(root, None)
    return out


def decompose(segs, coord, adj, key):
    outs = [[coord[n] for n in c + [c[0]]] for c in _cycle_basis(adj)]
    # 生成树闭合往返
    visited, tree = set(), {}
    for root in adj:
        if root in visited:
            continue
        q = collections.deque([root]); visited.add(root); tree[root] = {}
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in visited:
                    visited.add(v); tree[v] = {}
                    tree[u][v] = adj[u][v]; tree[v][u] = adj[v][u]; q.append(v)
    seen = set()
    for root in tree:
        if root in seen:
            continue
        comp = []
        q = collections.deque([root]); seen.add(root)
        while q:
            u = q.popleft(); comp.append(u)
            for v in tree[u]:
                if v not in seen:
                    seen.add(v); q.append(v)
        if len(comp) >= 2:
            r = next((n for n in comp if len(tree[n]) == 1), comp[0])
            outs.append([coord[n] for n in _tree_tour(tree, r)])
    return outs


# -------------------- 6. 顶层 --------------------
def group_rings(rings):
    def area(r):
        return abs(sum(r[i][0] * r[(i + 1) % len(r)][1] -
                       r[(i + 1) % len(r)][0] * r[i][1] for i in range(len(r)))) / 2.0
    areas = [area(r) if r else 0.0 for r in rings]
    def inside(p, ring):
        x, y = p; ins = False; n = len(ring)
        for i in range(n):
            a, b = ring[i], ring[(i + 1) % n]
            if (a[1] > y) != (b[1] > y):
                xi = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
                if x < xi:
                    ins = not ins
        return ins
    holes = {}
    for i, r in enumerate(rings):
        if not r:
            continue
        parents = [j for j, o in enumerate(rings)
                   if j != i and areas[j] > areas[i] and inside(r[0], o)]
        if parents:
            holes.setdefault(min(parents, key=lambda j: areas[j]), []).append(i)
    hid = {h for v in holes.values() for h in v}
    outers = [i for i in range(len(rings)) if i not in hid]
    outers.sort(key=lambda i: rings[i][0][0])
    return [(i, holes.get(i, [])) for i in outers]


def process_group(outer, holes, chain_thr=2.6, refine=True):
    rings = [outer] + holes
    polys = []
    for r in rings:
        f = curve_to_facet(r)
        merged = [seg[0] for seg in f]          # 每 facet 取起点 → 合并后的闭合环
        if len(merged) >= 3:
            polys.append(Polygon(merged))
    if not polys:
        return []
    poly = polys[0] if len(polys) == 1 else unary_union(polys)
    segs = facet_voronoi(poly)
    if not segs:
        return []
    # IsFilled：绝对链半径阈值，按轮廓尺度缩放（精雕 2.6mm 对应字高~6 的 glyph）
    maxr = max(s[2] for s in segs)
    thr = min(chain_thr, maxr * 0.6)
    kept = is_filled_filter(segs, thr)
    if not kept:
        kept = segs
    adj, coord, key = _graph(kept)
    outs = decompose(kept, coord, adj, key)
    if refine:
        theta = min(0.2 * maxr, 0.001)
        outs = [refine_curve(p, theta) for p in outs]
    return [p for p in outs if len(p) >= 2]


def process(rings, **kw):
    out = []
    for o, hs in group_rings(rings):
        out += process_group(rings[o], [rings[h] for h in hs], **kw)
    return out


def write_dxf(polylines, path):
    lines = ["0", "SECTION", "2", "ENTITIES"]
    for pts in polylines:
        if len(pts) < 2:
            continue
        lines += ["0", "POLYLINE", "8", "0", "66", "1", "70", "1"]
        for x, y in pts:
            lines += ["0", "VERTEX", "8", "0", "10", "%.6f" % x,
                      "20", "%.6f" % y, "30", "0"]
        lines += ["0", "SEQEND"]
    lines += ["0", "ENDSEC", "0", "EOF"]
    with open(path, "w", encoding="ascii") as f:
        f.write("\n".join(lines) + "\n")
