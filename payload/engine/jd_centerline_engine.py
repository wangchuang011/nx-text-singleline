# -*- coding: utf-8 -*-
"""自包含中心线引擎（精雕方向原型）。

不依赖文泰、精雕、shapely、scipy、numpy。
输入为闭合轮廓环：rings = [outer, hole1, ...]，每个环为 [(x,y), ...]。
输出为闭合折线列表，每条折线首尾同点。

算法链路：
轮廓离散 -> 同侧短边过滤的点 Voronoi（复刻 facet Voronoi 的可观察行为） ->
多边形内中轴 -> 半径/短枝修剪 -> 环单独输出 + 主树闭合往返 ->
RDP/Chaikin 曲率整理。

“同侧短边过滤”是行为复刻的关键：精雕中轴不会在同一条轮廓边上
生成密集横档；按轮廓弧长剔除同侧相邻 Voronoi 边即可复现这一行为。
运行期不依赖精雕或文泰。
"""
import collections
import math


# ------------------------- 基础几何 -------------------------

def _orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _in_circle(a, b, c, d, eps=1e-12):
    ax, ay = a[0] - d[0], a[1] - d[1]
    bx, by = b[0] - d[0], b[1] - d[1]
    cx, cy = c[0] - d[0], c[1] - d[1]
    det = ((ax * ax + ay * ay) * (bx * cy - by * cx)
           - (bx * bx + by * by) * (ax * cy - ay * cx)
           + (cx * cx + cy * cy) * (ax * by - ay * bx))
    return det > eps


def _circumcenter(a, b, c):
    d = 2.0 * _orient(a, b, c)
    if abs(d) < 1e-14:
        return None
    aa = a[0] * a[0] + a[1] * a[1]
    bb = b[0] * b[0] + b[1] * b[1]
    cc = c[0] * c[0] + c[1] * c[1]
    x = (aa * (b[1] - c[1]) + bb * (c[1] - a[1]) + cc * (a[1] - b[1])) / d
    y = (aa * (c[0] - b[0]) + bb * (a[0] - c[0]) + cc * (b[0] - a[0])) / d
    return (x, y)


def _segment_intersection(a, b, c, d):
    r = (b[0] - a[0], b[1] - a[1])
    s = (d[0] - c[0], d[1] - c[1])
    den = r[0] * s[1] - r[1] * s[0]
    if abs(den) < 1e-14:
        return None
    t = ((c[0] - a[0]) * s[1] - (c[1] - a[1]) * s[0]) / den
    u = ((c[0] - a[0]) * r[1] - (c[1] - a[1]) * r[0]) / den
    if -1e-9 <= t <= 1 + 1e-9 and -1e-9 <= u <= 1 + 1e-9:
        return (a[0] + t * r[0], a[1] + t * r[1])
    return None


def point_in_rings(p, rings):
    x, y = p
    inside = False
    for ring in rings:
        n = len(ring)
        for i in range(n):
            a, b = ring[i], ring[(i + 1) % n]
            if (a[1] > y) != (b[1] > y):
                xi = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
                if x < xi:
                    inside = not inside
    return inside


def _clip_segment_to_rings(a, b, rings):
    cuts = [0.0, 1.0]
    for ring in rings:
        n = len(ring)
        for i in range(n):
            p = _segment_intersection(a, b, ring[i], ring[(i + 1) % n])
            if p is None:
                continue
            dx, dy = b[0] - a[0], b[1] - a[1]
            l2 = dx * dx + dy * dy
            if l2 < 1e-18:
                continue
            t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2
            if 1e-9 < t < 1 - 1e-9:
                cuts.append(t)
    cuts.sort()
    out = []
    for t0, t1 in zip(cuts, cuts[1:]):
        if t1 - t0 < 1e-9:
            continue
        mid = (t0 + t1) / 2.0
        q = (a[0] + mid * (b[0] - a[0]), a[1] + mid * (b[1] - a[1]))
        if point_in_rings(q, rings):
            out.append(((a[0] + t0 * (b[0] - a[0]), a[1] + t0 * (b[1] - a[1])),
                        (a[0] + t1 * (b[0] - a[0]), a[1] + t1 * (b[1] - a[1]))))
    return out


# ------------------------- Delaunay / Voronoi -------------------------

def delaunay(points):
    pts = [tuple(p) for p in points]
    n = len(pts)
    if n < 3:
        return []
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    mx, my = (min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0
    span = max(max(xs) - min(xs), max(ys) - min(ys)) * 20 + 10
    pts.append((mx - span, my - span))
    pts.append((mx + span, my - span))
    pts.append((mx, my + span))
    s0, s1, s2 = n, n + 1, n + 2

    def mk(i, j, k):
        if _orient(pts[i], pts[j], pts[k]) < 0:
            j, k = k, j
        return (i, j, k)

    tris = [mk(s0, s1, s2)]
    for pi in range(n):
        bad = [t for t in tris
               if _in_circle(pts[t[0]], pts[t[1]], pts[t[2]], pts[pi])]
        if not bad:
            continue
        edges = collections.Counter()
        for t in bad:
            for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                edges[tuple(sorted(e))] += 1
        boundary = [e for e, c in edges.items() if c == 1]
        badset = set(bad)
        tris = [t for t in tris if t not in badset]
        for a, b in boundary:
            tris.append(mk(a, b, pi))
    return [t for t in tris if s0 not in t and s1 not in t and s2 not in t]


def medial_segments(points, rings):
    """点集 Voronoi 图裁剪到 rings 内，返回带半径的中轴段。"""
    tris = delaunay(points)
    centers = {}
    for t in tris:
        c = _circumcenter(points[t[0]], points[t[1]], points[t[2]])
        if c is not None:
            centers[t] = c
    edge_tris = collections.defaultdict(list)
    for t, c in centers.items():
        for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            edge_tris[tuple(sorted(e))].append(c)
    raw = []
    for cs in edge_tris.values():
        if len(cs) != 2:
            continue
        raw += _clip_segment_to_rings(cs[0], cs[1], rings)

    def radius(p):
        return min(math.dist(p, q) for q in points)

    seen = set()
    out = []
    for a, b in raw:
        key = tuple(sorted(((round(a[0], 6), round(a[1], 6)),
                            (round(b[0], 6), round(b[1], 6)))))
        if key in seen:
            continue
        seen.add(key)
        mid = ((a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0)
        r = radius(mid)
        if r > 1e-7:
            out.append((a, b, r))
    return out


def medial_segments_tagged(points, owner, arc, perim, rings, arc_skip=0.5):
    """带轮廓弧长标签的点 Voronoi 中轴。

    剔除同一条轮廓边上弧长相邻的 Voronoi 边。这类边对应精雕 facet Voronoi
    中根本不存在的“横档”；去掉后直笔画不再出现梯子状高频锯齿。
    """
    tris = delaunay(points)
    if not tris:
        return []
    centers = {}
    for t in tris:
        c = _circumcenter(points[t[0]], points[t[1]], points[t[2]])
        if c is not None:
            centers[t] = c
    edge_tris = collections.defaultdict(list)
    for t, c in centers.items():
        for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            edge_tris[tuple(sorted(e))].append(c)

    def radius(p):
        return min(math.dist(p, q) for q in points)

    raw = []
    for (i, j), cs in edge_tris.items():
        if len(cs) != 2:
            continue
        if arc_skip > 0 and owner[i][0] == owner[j][0]:
            rid = owner[i][0]
            d = abs(arc[i] - arc[j])
            d = min(d, perim[rid] - d)
            if d < arc_skip:
                continue
        raw += _clip_segment_to_rings(cs[0], cs[1], rings)

    seen = set()
    out = []
    for a, b in raw:
        key = tuple(sorted(((round(a[0], 6), round(a[1], 6)),
                            (round(b[0], 6), round(b[1], 6)))))
        if key in seen:
            continue
        seen.add(key)
        mid = ((a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0)
        r = radius(mid)
        if r > 1e-7:
            out.append((a, b, r))
    return out


# ------------------------- 图处理 -------------------------

def graph_from_segments(segs, eps=1e-5):
    def key(p):
        return (round(p[0] / eps), round(p[1] / eps))

    adj = collections.defaultdict(dict)
    coord = {}
    radius = {}
    for a, b, r in segs:
        ka, kb = key(a), key(b)
        if ka == kb:
            continue
        coord.setdefault(ka, a)
        coord.setdefault(kb, b)
        radius[ka] = max(radius.get(ka, 0.0), r)
        radius[kb] = max(radius.get(kb, 0.0), r)
        L = math.dist(a, b)
        adj[ka][kb] = (L, False)
        adj[kb][ka] = (L, False)
    return adj, coord, radius


def connected_components(adj):
    seen = set()
    comps = []
    for n in adj:
        if n in seen:
            continue
        stack = [n]
        seen.add(n)
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        comps.append(comp)
    return comps


def cycle_basis(adj):
    cycles = []
    visited = set()
    parent = {}
    depth = {}
    tree_edge = set()
    for root in adj:
        if root in visited:
            continue
        q = collections.deque([root])
        visited.add(root)
        parent[root] = None
        depth[root] = 0
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in visited:
                    visited.add(v)
                    parent[v] = u
                    depth[v] = depth[u] + 1
                    tree_edge.add(frozenset((u, v)))
                    q.append(v)

    def tree_path(u, v):
        pu, pv = [], []
        du, dv = depth[u], depth[v]
        cu, cv = u, v
        while du > dv:
            pu.append(cu); cu = parent[cu]; du -= 1
        while dv > du:
            pv.append(cv); cv = parent[cv]; dv -= 1
        while cu != cv:
            pu.append(cu); pv.append(cv)
            cu = parent[cu]; cv = parent[cv]
        pu.append(cu)
        return pu + pv[::-1]

    handled = set()
    for u in adj:
        for v in adj[u]:
            e = frozenset((u, v))
            if e in tree_edge or e in handled:
                continue
            handled.add(e)
            p = tree_path(u, v)
            if p and len(p) >= 3:
                cycles.append(p)
    return cycles


def prune_spurs(adj, max_len):
    """按分支总长修剪端点短枝；完整主路径不会被逐段吃掉。"""
    adj = {k: dict(v) for k, v in adj.items()}
    changed = True
    while changed:
        changed = False
        for n in list(adj):
            if len(adj.get(n, ())) != 1:
                continue
            chain = [n]
            prev = None
            cur = n
            total = 0.0
            while True:
                nbrs = [v for v in adj[cur] if v != prev]
                if not nbrs:
                    break
                nxt = nbrs[0]
                total += adj[cur][nxt][0]
                chain.append(nxt)
                if len(adj[nxt]) == 2:
                    prev, cur = cur, nxt
                    continue
                break
            stop = chain[-1]
            # 只有当短枝终止于分叉点时才删除；两 Leaf 之间的是主路径
            if len(chain) >= 2 and len(adj.get(stop, ())) >= 3 and total <= max_len:
                joiner = chain[-2]
                if joiner in adj.get(stop, {}):
                    del adj[stop][joiner]
                for x in chain[:-1]:
                    adj.pop(x, None)
                changed = True
    return adj


def _tree_tour(adj, root):
    out = [root]

    def walk(u, parent):
        for v in list(adj[u]):
            if v == parent:
                continue
            out.append(v)
            walk(v, u)
            out.append(u)

    walk(root, None)
    return out


def decompose(adj, coord):
    outputs = []
    for cyc in cycle_basis(adj):
        outputs.append([coord[n] for n in cyc + [cyc[0]]])

    visited = set()
    tree = {}
    for root in adj:
        if root in visited:
            continue
        q = collections.deque([root])
        visited.add(root)
        tree[root] = {}
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in visited:
                    visited.add(v)
                    tree[v] = {}
                    tree[u][v] = adj[u][v]
                    tree[v][u] = adj[v][u]
                    q.append(v)
    for comp in connected_components(tree):
        if len(comp) < 2:
            continue
        root = next((n for n in comp if len(tree[n]) == 1), comp[0])
        outputs.append([coord[n] for n in _tree_tour(tree, root)])
    return outputs


# ------------------------- 曲线整理 -------------------------

def densify_ring(ring, step):
    out = []
    n = len(ring)
    for i in range(n):
        a, b = ring[i], ring[(i + 1) % n]
        k = max(1, int(math.dist(a, b) / step))
        for j in range(k):
            t = j / k
            out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
    return out


def densify_ring_tagged(ring, step):
    """同 densify_ring，但保留点的轮廓段编号和沿环弧长。"""
    pts, owner, arc = [], [], []
    s = 0.0
    n = len(ring)
    for i in range(n):
        a, b = ring[i], ring[(i + 1) % n]
        L = math.dist(a, b)
        k = max(1, int(L / step))
        for j in range(k):
            t = j / k
            pts.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
            owner.append(i)
            arc.append(s + t * L)
        s += L
    return pts, owner, arc, s


def rdp(pts, eps):
    if len(pts) < 3:
        return pts
    a, b = pts[0], pts[-1]
    dx, dy = b[0] - a[0], b[1] - a[1]
    n = math.hypot(dx, dy)
    imax, dmax = 0, 0.0
    for i, p in enumerate(pts[1:-1], 1):
        if n < 1e-12:
            d = math.dist(p, a)
        else:
            d = abs(dy * p[0] - dx * p[1] + b[0] * a[1] - b[1] * a[0]) / n
        if d > dmax:
            imax, dmax = i, d
    if dmax <= eps:
        return [a, b]
    return rdp(pts[:imax + 1], eps)[:-1] + rdp(pts[imax:], eps)


def chaikin(pts, iterations=1):
    p = list(pts)
    if len(p) > 1 and math.dist(p[0], p[-1]) < 1e-12:
        p = p[:-1]
    for _ in range(iterations):
        n = len(p)
        q = []
        for i in range(n):
            a, b = p[i], p[(i + 1) % n]
            q.append((0.75 * a[0] + 0.25 * b[0], 0.75 * a[1] + 0.25 * b[1]))
            q.append((0.25 * a[0] + 0.75 * b[0], 0.25 * a[1] + 0.75 * b[1]))
        p = q
    return p + [p[0]]


def resample(pts, spacing):
    p = list(pts)
    if len(p) > 1 and math.dist(p[0], p[-1]) < 1e-12:
        p = p[:-1]
    if len(p) < 2:
        return p
    closed = p + [p[0]]
    lens = [math.dist(a, b) for a, b in zip(closed, closed[1:])]
    total = sum(lens)
    if total <= 0:
        return p
    n = max(3, int(round(total / spacing)))
    step = total / n
    out = []
    si, acc = 0, 0.0
    for k in range(n):
        target = k * step
        while si < len(lens) and acc + lens[si] < target:
            acc += lens[si]
            si += 1
        si = min(si, len(lens) - 1)
        t = (target - acc) / max(lens[si], 1e-12)
        a, b = closed[si], closed[si + 1]
        out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
    out.append(out[0])
    return out


# ------------------------- 顶层接口 -------------------------

def _polygon_area(ring):
    s = 0.0
    n = len(ring)
    for i in range(n):
        a, b = ring[i], ring[(i + 1) % n]
        s += a[0] * b[1] - b[0] * a[1]
    return abs(s) / 2.0


def group_rings(rings):
    """把外环和孔环分组：[(outer_index, [hole_index, ...]), ...]。"""
    areas = [_polygon_area(r) for r in rings]
    holes = {}
    for i, ring in enumerate(rings):
        if not ring:
            continue
        p = ring[0]
        parents = [j for j, other in enumerate(rings)
                   if j != i and areas[j] > areas[i]
                   and point_in_rings(p, [other])]
        if parents:
            parents.sort(key=lambda j: areas[j])
            holes.setdefault(parents[0], []).append(i)
    hole_ids = {h for v in holes.values() for h in v}
    outers = [i for i in range(len(rings)) if i not in hole_ids]
    outers.sort(key=lambda i: rings[i][0][0])
    return [(i, holes.get(i, [])) for i in outers]


def process_group(outer, holes, step=0.05, th_factor=0.08,
                  spur_factor=0.8, eps=0.02, smooth_it=1,
                  final_eps=0.05, arc_skip=0.5):
    rings = [outer] + holes
    tagged = [densify_ring_tagged(r, step) for r in rings]
    dense = [t[0] for t in tagged]
    points = [p for r in dense for p in r]
    owner, arc, perim = [], [], []
    for rid, (_, o, a, per) in enumerate(tagged):
        owner += [(rid, s) for s in o]
        arc += a
        perim.append(per)
    segs = medial_segments_tagged(points, owner, arc, perim, dense,
                                  arc_skip=arc_skip)
    if not segs:
        return []
    maxr = max(s[2] for s in segs)
    kept = [s for s in segs if s[2] >= th_factor * maxr]
    adj, coord, radius = graph_from_segments(kept)
    adj = prune_spurs(adj, spur_factor * maxr)
    outs = decompose(adj, coord)
    # 精雕 RefineCurve 的工程逼近：先 RDP 提特征点，Chaikin 平滑曲率，
    # 再二次 RDP 压点数（替代破坏性的等距重采样：精雕是弦高自适应离散，
    # 直线段只保留端点、曲线段才密，等距重采样会同时破坏两者）。
    outs = [rdp(p, eps) for p in outs if len(p) >= 2]
    if smooth_it:
        outs = [chaikin(p, smooth_it) for p in outs]
    outs = [rdp(p, final_eps) for p in outs if len(p) >= 2]
    return [p for p in outs if len(p) >= 2]


def process(rings, **kwargs):
    """输入所有闭合轮廓环，输出闭合折线列表。"""
    out = []
    for outer, holes in group_rings(rings):
        out += process_group(rings[outer], [rings[h] for h in holes], **kwargs)
    return out


def write_dxf(polylines, path):
    out = ["0", "SECTION", "2", "ENTITIES"]
    for pts in polylines:
        if len(pts) < 2:
            continue
        out += ["0", "POLYLINE", "8", "0", "66", "1", "70", "1"]
        for x, y in pts:
            out += ["0", "VERTEX", "8", "0",
                    "10", "%.6f" % x, "20", "%.6f" % y, "30", "0"]
        out += ["0", "SEQEND", "8", "0"]
    out += ["0", "ENDSEC", "0", "EOF"]
    with open(path, "w", encoding="ascii") as f:
        f.write("\n".join(out) + "\n")
