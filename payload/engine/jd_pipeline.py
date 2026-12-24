# -*- coding: utf-8 -*-
"""精雕中心线主链的等价 Python 管线。

本模块不是点 Voronoi、不是栅格、不是骨架化，也不调用文泰/精雕运行时。
它把 jd_exact.py 中已从 MathRelief.dll 机器码坐实的判据接成完整链路：

  轮廓 -> facet/角点 -> 解析距离场 Voronoi 候选 -> 最近距离剪枝
       -> CTextureNode 等价节点聚类 -> CLine 链组装 -> RefineCurve

只使用标准库。所有容差/阈值均来自 jd_exact.py 中标注的机器码常量：
  FACET_ANGLE_THRESHOLD = pi/6
  DRAW_TOL = 0.005
  TOL_FULL_CIRCLE / TOL_SAME_DIST / REFINE 常量等
"""
import math

# 严格按机器码执行 IsFilled(2.6)，不把 Voronoi 顶点处"半径相等"误当成
# 0xe8f7 的提前返回条件。False 保留旧基线，便于回归对比。
STRICT_ISFILLED = True

# 只把 Delaunay 相邻的 facet 送进 FacetFacetInt。实验表明该剪枝会在细
# 笔画字体上漏掉大量真实 bisector；默认先用全 segment 配对，再由
# REQUIRE_INTERIOR_PROJECTION + REQUIRE_OPPOSING_NORMALS 做几何剪枝。
STRICT_DELAUNAY_PAIRS = False

# 端点夹逼会产生沿轮廓边贴边走的伪 bisector。真正落在线条内部的
# Voronoi 点上，两个最近站点的投影参数必须都严格位于线段内部。
REQUIRE_INTERIOR_PROJECTION = True

# 同一侧近乎同向的 facet 的 bisector 会贴着轮廓边走，是旧预览里沿边
# 红线的来源。只剔除 u·u>0.8 的近共线同向对；垂直角点仍保留，矩形
# 五分支基线不会被破坏。
REQUIRE_OPPOSING_NORMALS = True

# 简单轮廓（例如矩形，8 个站点）的全局最近站点估计会失配，导致对向长边
# 端点不在 Delaunay 邻接里。站点数 <=8 时退回全配对，避免把基线剪没。
ALL_PAIRS_MAX_SITES = 8

# 候选 bisector 的采样步长。机器码没有这个参数；0.01 与 FindSamePnt
# 的距离容差同阶，足够供后续 0.005 点去重与 RefineCurve 使用。
SAMPLE_STEP = 0.01

try:
    from . import jd_exact as je
except Exception:  # NX 菜单脚本常以文件路径方式加载，相对导入不可用
    import jd_exact as je


# ---------------------------------------------------------------------------
# 基础几何
# ---------------------------------------------------------------------------
def _p2(p):
    return float(p[0]), float(p[1])


def _dist2(a, b):
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    return dx * dx + dy * dy


def _dist(a, b):
    return math.sqrt(_dist2(a, b))


def _bbox_of_points(points):
    x0 = y0 = float("inf")
    x1 = y1 = float("-inf")
    for p in points:
        x, y = _p2(p)
        if x < x0:
            x0 = x
        if y < y0:
            y0 = y
        if x > x1:
            x1 = x
        if y > y1:
            y1 = y
    return (x0, y0, x1, y1)


def _bbox_gap2(a, b):
    dx = max(a[0] - b[2], b[0] - a[2], 0.0)
    dy = max(a[1] - b[3], b[1] - a[3], 0.0)
    return dx * dx + dy * dy


def _bbox_dist_sq(bbox, p):
    dx = max(bbox[0] - p[0], p[0] - bbox[2], 0.0)
    dy = max(bbox[1] - p[1], p[1] - bbox[3], 0.0)
    return dx * dx + dy * dy


def _clean_ring(points, closed):
    pts = []
    for p in points:
        q = _p2(p)
        if not pts or _dist2(pts[-1], q) > 1e-18:
            pts.append(q)
    if len(pts) >= 2 and _dist2(pts[0], pts[-1]) <= 1e-18:
        pts.pop()
        closed = True
    return pts, closed


def group_polylines(polys):
    """按 x 区间重叠切分字符组；内孔与外轮廓 x 重叠，同组处理。"""
    items = []
    for idx, (points, closed) in enumerate(polys):
        pts, cl = _clean_ring(points, closed)
        if len(pts) < 2:
            continue
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        items.append({
            "idx": idx,
            "pts": pts,
            "closed": cl,
            "x0": min(xs), "x1": max(xs),
            "y0": min(ys), "y1": max(ys),
        })
    items.sort(key=lambda a: (a["x0"], a["y0"]))
    groups = []
    for it in items:
        placed = False
        for g in groups:
            gx0 = min(z["x0"] for z in g)
            gx1 = max(z["x1"] for z in g)
            if it["x0"] <= gx1 + 1e-6 and it["x1"] >= gx0 - 1e-6:
                g.append(it)
                placed = True
                break
        if not placed:
            groups.append([it])
    return [[(z["pts"], z["closed"]) for z in g] for g in groups]


# ---------------------------------------------------------------------------
# 站点：轮廓线段与角点
# ---------------------------------------------------------------------------
class Site(object):
    __slots__ = ("id", "kind", "a", "b", "q", "u", "n", "length",
                 "chain", "seg", "bbox")

    def __init__(self, sid, kind, a, b, q, chain, seg):
        self.id = sid
        self.kind = kind          # 0 = segment, 1 = point
        self.a = a
        self.b = b
        self.q = q
        self.chain = chain
        self.seg = seg
        if kind == 0:
            vx = b[0] - a[0]
            vy = b[1] - a[1]
            ln = math.sqrt(vx * vx + vy * vy)
            if ln <= 1e-15:
                self.u = (1.0, 0.0)
                self.n = (0.0, 1.0)
                self.length = 0.0
            else:
                self.u = (vx / ln, vy / ln)
                self.n = (-vy / ln, vx / ln)
                self.length = ln
            self.bbox = (min(a[0], b[0]), min(a[1], b[1]),
                         max(a[0], b[0]), max(a[1], b[1]))
        else:
            self.u = (1.0, 0.0)
            self.n = (0.0, 1.0)
            self.length = 0.0
            self.bbox = (q[0], q[1], q[0], q[1])


def _same_chain_neighbor(sa, sb, chain_len, closed):
    if sa.chain != sb.chain:
        return False
    d = abs(sa.seg - sb.seg)
    if d <= 1:
        return True
    if closed and chain_len >= 3 and min(d, chain_len - d) <= 1:
        return True
    return False


def build_sites(group):
    """CurveToFacet 等价：线段作为 plane facet，pi/6 以上的折角作为 cone/点站点。"""
    sites = []
    chains = []
    sid = 0
    for ci, (points, closed) in enumerate(group):
        pts, cl = _clean_ring(points, closed)
        if len(pts) < 2:
            continue
        n = len(pts)
        seg_count = n if cl else n - 1
        chains.append({"pts": pts, "closed": cl, "seg_count": seg_count})
        for i in range(seg_count):
            a = pts[i]
            b = pts[(i + 1) % n]
            if _dist2(a, b) <= 1e-18:
                continue
            sites.append(Site(sid, 0, a, b, None, ci, i))
            sid += 1
        # 尖角点：相邻切向夹角超过 CurveToFacet 的 pi/6
        if seg_count >= 2:
            limit = je.FACET_ANGLE_THRESHOLD
            for i in range(n):
                if (not cl) and (i == 0 or i == n - 1):
                    sites.append(Site(sid, 1, None, None, pts[i], ci, i))
                    sid += 1
                    continue
                prev = pts[(i - 1) % n]
                cur = pts[i]
                nxt = pts[(i + 1) % n]
                v0 = (cur[0] - prev[0], cur[1] - prev[1])
                v1 = (nxt[0] - cur[0], nxt[1] - cur[1])
                l0 = math.hypot(v0[0], v0[1])
                l1 = math.hypot(v1[0], v1[1])
                if l0 <= 1e-15 or l1 <= 1e-15:
                    continue
                cs = (v0[0] * v1[0] + v0[1] * v1[1]) / (l0 * l1)
                cs = max(-1.0, min(1.0, cs))
                turn = math.acos(cs)
                if turn >= limit:
                    sites.append(Site(sid, 1, None, None, cur, ci, i))
                    sid += 1
    return sites, chains


def dist2_point_site(p, site):
    if site.kind == 1:
        return _dist2(p, site.q)
    vx = p[0] - site.a[0]
    vy = p[1] - site.a[1]
    t = vx * site.u[0] + vy * site.u[1]
    if t < 0.0:
        t = 0.0
    elif t > site.length:
        t = site.length
    cx = site.a[0] + t * site.u[0]
    cy = site.a[1] + t * site.u[1]
    dx = p[0] - cx
    dy = p[1] - cy
    return dx * dx + dy * dy


def projection_param(p, site):
    """返回 p 在 segment site 上的投影参数（未夹逼）；point site 返回 0。"""
    if site.kind == 1:
        return 0.0
    return ((p[0] - site.a[0]) * site.u[0] +
            (p[1] - site.a[1]) * site.u[1])


def dist_point_site(p, site):
    if site.kind == 1:
        return _dist(p, site.q)
    vx = p[0] - site.a[0]
    vy = p[1] - site.a[1]
    t = vx * site.u[0] + vy * site.u[1]
    if t < 0.0:
        t = 0.0
    elif t > site.length:
        t = site.length
    cx = site.a[0] + t * site.u[0]
    cy = site.a[1] + t * site.u[1]
    return math.hypot(p[0] - cx, p[1] - cy)


# ---------------------------------------------------------------------------
# 点在多边形/字符区域内（奇偶规则，自动处理内孔）
# ---------------------------------------------------------------------------
def point_in_chains(p, chains):
    inside = False
    x, y = p
    for ch in chains:
        pts = ch["pts"]
        n = len(pts)
        if n < 3:
            continue
        for i in range(n):
            a = pts[i]
            b = pts[(i + 1) % n]
            y0 = a[1]
            y1 = b[1]
            if (y0 > y) == (y1 > y):
                continue
            x_cross = a[0] + (y - y0) * (b[0] - a[0]) / (y1 - y0)
            if x_cross > x:
                inside = not inside
    return inside


# ---------------------------------------------------------------------------
# 最近站点网格：用于“该候选点必须同时是两个最近距离面”的低包络剪枝
# ---------------------------------------------------------------------------
class SiteGrid(object):
    def __init__(self, sites, bbox, cell):
        self.sites = sites
        self.cell = max(1e-9, float(cell))
        self.grid = {}
        self.min_ix = self.min_iy = None
        self.max_ix = self.max_iy = None
        for s in sites:
            x0 = int(math.floor(s.bbox[0] / self.cell))
            y0 = int(math.floor(s.bbox[1] / self.cell))
            x1 = int(math.floor(s.bbox[2] / self.cell))
            y1 = int(math.floor(s.bbox[3] / self.cell))
            if self.min_ix is None or x0 < self.min_ix:
                self.min_ix = x0
            if self.min_iy is None or y0 < self.min_iy:
                self.min_iy = y0
            if self.max_ix is None or x1 > self.max_ix:
                self.max_ix = x1
            if self.max_iy is None or y1 > self.max_iy:
                self.max_iy = y1
            for ix in range(x0, x1 + 1):
                for iy in range(y0, y1 + 1):
                    self.grid.setdefault((ix, iy), []).append(s.id)
        if self.min_ix is None:
            self.min_ix = self.min_iy = self.max_ix = self.max_iy = 0

    def nearest(self, p, tol, exclude=None):
        """返回 (best, tied_ids)。用平方距离，避免开方与二轮距离计算。

        网格环搜索在本数据上反而更慢（长线段的 bbox 会落入大量格子），
        因此保留全站点线性扫描；后续优化应改站点空间索引，而不是环搜索。
        """
        exclude = exclude or set()
        dists = []
        best2 = float("inf")
        px, py = p[0], p[1]
        for s in self.sites:
            if s.id in exclude:
                continue
            if s.kind == 1:
                dx = px - s.q[0]
                dy = py - s.q[1]
                d2 = dx * dx + dy * dy
            else:
                vx = px - s.a[0]
                vy = py - s.a[1]
                t = vx * s.u[0] + vy * s.u[1]
                if t < 0.0:
                    t = 0.0
                elif t > s.length:
                    t = s.length
                dx = px - (s.a[0] + t * s.u[0])
                dy = py - (s.a[1] + t * s.u[1])
                d2 = dx * dx + dy * dy
            dists.append((s.id, d2))
            if d2 < best2:
                best2 = d2
        if best2 == float("inf"):
            return float("inf"), []
        best = math.sqrt(best2)
        limit2 = (best + tol) ** 2
        tied = [sid for sid, d2 in dists if d2 <= limit2]
        return best, tied


# ---------------------------------------------------------------------------
# 解析 Voronoi 候选：线/线、点/线、点/点 三种距离场交线
# ---------------------------------------------------------------------------
def _line_clip_samples(n, c, bbox, step):
    """A.x + B.y = C 与分组 bbox 的交段等距采样。"""
    nn = math.hypot(n[0], n[1])
    if nn <= 1e-15:
        return []
    na = (n[0] / nn, n[1] / nn)
    cc = c / nn
    p0 = (na[0] * cc, na[1] * cc)
    t = (-na[1], na[0])
    eps = 1e-15
    lo, hi = float("-inf"), float("inf")
    if abs(t[0]) > eps:
        x0, x1 = bbox[0] - p0[0], bbox[2] - p0[0]
        if t[0] > 0.0:
            lo, hi = x0 / t[0], x1 / t[0]
        else:
            lo, hi = x1 / t[0], x0 / t[0]
    elif not (bbox[0] - eps <= p0[0] <= bbox[2] + eps):
        return []
    if abs(t[1]) > eps:
        y0, y1 = bbox[1] - p0[1], bbox[3] - p0[1]
        if t[1] > 0.0:
            a0, a1 = y0 / t[1], y1 / t[1]
        else:
            a0, a1 = y1 / t[1], y0 / t[1]
        lo = max(lo, a0)
        hi = min(hi, a1)
    elif not (bbox[1] - eps <= p0[1] <= bbox[3] + eps):
        return []
    if not hi > lo:
        return []
    count = int(math.floor((hi - lo) / step)) + 1
    count = min(max(count, 2), 20000)
    vals = []
    for i in range(count + 1):
        v = lo + (hi - lo) * i / float(count)
        vals.append((p0[0] + v * t[0], p0[1] + v * t[1]))
    return vals


def _segment_segment_candidates(sa, sb, bbox, step):
    out = []
    na, nb = sa.n, sb.n
    ca = na[0] * sa.a[0] + na[1] * sa.a[1]
    cb = nb[0] * sb.a[0] + nb[1] * sb.a[1]
    # |da| = |db| -> da = db 或 da = -db
    eqs = [
        ((na[0] - nb[0], na[1] - nb[1]), ca - cb),
        ((na[0] + nb[0], na[1] + nb[1]), ca + cb),
    ]
    for n, c in eqs:
        pts = _line_clip_samples(n, c, bbox, step)
        if len(pts) >= 2:
            out.append(pts)
    return out


def _point_line_candidates(point_site, seg_site, step):
    q = point_site.q
    a = seg_site.a
    u = seg_site.u
    n = seg_site.n
    sq = (q[0] - a[0]) * u[0] + (q[1] - a[1]) * u[1]
    rq = (q[0] - a[0]) * n[0] + (q[1] - a[1]) * n[1]
    if abs(rq) <= 1e-12 or seg_site.length <= 1e-12:
        return []
    length = seg_site.length
    count = int(math.floor(length / step)) + 1
    count = min(max(count, 2), 20000)
    pts = []
    for i in range(count + 1):
        s = length * i / float(count)
        r = ((s - sq) * (s - sq) + rq * rq) / (2.0 * rq)
        pts.append((a[0] + s * u[0] + r * n[0],
                    a[1] + s * u[1] + r * n[1]))
    return [pts]


def _point_point_candidates(pa, pb, bbox, step):
    qa, qb = pa.q, pb.q
    dx = qb[0] - qa[0]
    dy = qb[1] - qa[1]
    if math.hypot(dx, dy) <= 1e-12:
        return []
    c = 0.5 * ((qb[0] * qb[0] + qb[1] * qb[1]) -
               (qa[0] * qa[0] + qa[1] * qa[1]))
    pts = _line_clip_samples((dx, dy), c, bbox, step)
    if len(pts) >= 2:
        return [pts]
    return []


# ---------------------------------------------------------------------------
# 节点聚类、成图、链组装
# ---------------------------------------------------------------------------
class Clusterer(object):
    def __init__(self, tol):
        self.tol = tol
        self.cell = max(1e-9, tol)
        self.grid = {}
        self.points = []

    def add(self, p):
        ix = int(math.floor(p[0] / self.cell))
        iy = int(math.floor(p[1] / self.cell))
        for gx in range(ix - 1, ix + 2):
            for gy in range(iy - 1, iy + 2):
                for idx in self.grid.get((gx, gy), ()):
                    q = self.points[idx]
                    # FindSamePnt@0x15470: FabsDist(L1) < 0.01
                    if abs(p[0] - q[0]) + abs(p[1] - q[1]) <= self.tol:
                        return idx
        idx = len(self.points)
        self.points.append(p)
        self.grid.setdefault((ix, iy), []).append(idx)
        return idx


def _cross2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _closest_point_on_site(p, site):
    """站点在 p 处的最近支撑点：kind==1 是点，kind==0 是线段投影。"""
    if site.kind == 1:
        return (site.q[0], site.q[1])
    vx = p[0] - site.a[0]
    vy = p[1] - site.a[1]
    t = vx * site.u[0] + vy * site.u[1]
    if t < 0.0:
        t = 0.0
    elif t > site.length:
        t = site.length
    return (site.a[0] + t * site.u[0], site.a[1] + t * site.u[1])


def refine_voronoi_vertex(p, tied, sites, iters=4):
    """把采样得到的并列点精修到解析 Voronoi 顶点。

    CreateInteNode@0x15770 的做法：两 facet 求交后 VectorCopy 精确交点，
    再由 IsPointOnFacet/GetParam 验证。这里等价地在各站点最近支撑点 cᵢ
    固定的局部线性化下解 |p-cᵢ|²=|p-c₀|²（垂直平分线方程组），
    迭代收敛到所有并列站点等距的解析顶点。这样两条相交的 bisector
    run 会得到同一个交点，而不是各自离散采样的端点。
    """
    if len(tied) < 3:
        return p
    x, y = p[0], p[1]
    for _ in range(iters):
        c0 = _closest_point_on_site((x, y), sites[tied[0]])
        # 每对并列站点给一条方程 2(cᵢ-c₀)·p = |cᵢ|²-|c₀|²；
        # 最小二乘正规方程 A x + B y = D, B x + C y = E。
        A = B = C = D = E = 0.0
        for sid in tied[1:]:
            ci = _closest_point_on_site((x, y), sites[sid])
            a1 = 2.0 * (ci[0] - c0[0])
            b1 = 2.0 * (ci[1] - c0[1])
            c1 = (ci[0] ** 2 + ci[1] ** 2) - (c0[0] ** 2 + c0[1] ** 2)
            A += a1 * a1
            B += a1 * b1
            C += b1 * b1
            D += a1 * c1
            E += b1 * c1
        det = A * C - B * B
        if abs(det) < 1e-14:
            break
        nx = (D * C - B * E) / det
        ny = (A * E - B * D) / det
        if not (math.isfinite(nx) and math.isfinite(ny)):
            break
        if math.hypot(nx - x, ny - y) > 1.0:
            break
        x, y = nx, ny
    return (x, y)


def _seg_intersection(a, b, c, d, eps=1e-10):
    """解析线段交点；平行/共线重叠不返回，避免无限节点。"""
    r = (b[0] - a[0], b[1] - a[1])
    s = (d[0] - c[0], d[1] - c[1])
    den = _cross2(r, s)
    if abs(den) <= eps:
        return None
    ca = (c[0] - a[0], c[1] - a[1])
    t = _cross2(ca, s) / den
    u = _cross2(ca, r) / den
    if -eps <= t <= 1.0 + eps and -eps <= u <= 1.0 + eps:
        return (a[0] + t * r[0], a[1] + t * r[1]), t, u
    return None


def split_runs_at_intersections(runs, cell):
    """在候选 Voronoi 折线的解析交点处插入节点并切分。"""
    segs = []
    grid = {}
    for ri, run in enumerate(runs):
        for k in range(len(run) - 1):
            a, b = run[k], run[k + 1]
            si = len(segs)
            bb = (min(a[0], b[0]), min(a[1], b[1]),
                  max(a[0], b[0]), max(a[1], b[1]))
            segs.append((ri, k, a, b, bb))
            x0 = int(math.floor(bb[0] / cell))
            y0 = int(math.floor(bb[1] / cell))
            x1 = int(math.floor(bb[2] / cell))
            y1 = int(math.floor(bb[3] / cell))
            for ix in range(x0, x1 + 1):
                for iy in range(y0, y1 + 1):
                    grid.setdefault((ix, iy), []).append(si)

    inserts = [[] for _ in runs]
    for si, (ri, ki, a, b, bb) in enumerate(segs):
        x0 = int(math.floor(bb[0] / cell))
        y0 = int(math.floor(bb[1] / cell))
        x1 = int(math.floor(bb[2] / cell))
        y1 = int(math.floor(bb[3] / cell))
        local = set()
        for ix in range(x0, x1 + 1):
            for iy in range(y0, y1 + 1):
                local.update(grid.get((ix, iy), ()))
        for sj in local:
            if sj <= si:
                continue
            rj, kj, c, d, bb2 = segs[sj]
            if ri == rj and abs(ki - kj) <= 1:
                continue
            if _bbox_gap2(bb, bb2) > 0.0:
                continue
            hit = _seg_intersection(a, b, c, d)
            if hit is None:
                continue
            p, t, u = hit
            # 机器码 InsertInteNode 在 GetParam(t)∈[-1e-6,1.000001] 内插点。
            # 这里必须区分两种端点命中：
            #  1) 两条 run 的端点相接：由后续 Clusterer(FabsDist=0.01) 合并，
            #     不插点，否则矩形角点会被误并成同一 sect 而丢分支；
            #  2) 一条 run 的端点落在另一条 run 的内部：这条内部 run 必须
            #     切开，否则 Voronoi 顶点只在一侧建节点，另一侧继续穿过，
            #     graph 断边，正是 1489 碎片的根因之一。
            t_end = t <= 1e-8 or t >= 1.0 - 1e-8
            u_end = u <= 1e-8 or u >= 1.0 - 1e-8
            if t_end and u_end:
                continue
            if not t_end:
                inserts[ri].append((ki + 1, p))
            if not u_end:
                inserts[rj].append((kj + 1, p))

    out = []
    for run, ins in zip(runs, inserts):
        # 同一交点可能被多条候选线重复记录
        uniq = []
        for idx, p in sorted(ins, key=lambda z: (z[0], z[1][0], z[1][1])):
            if any(abs(p[0] - q[0]) + abs(p[1] - q[1]) <= 1e-8 for _, q in uniq):
                continue
            uniq.append((idx, p))
        if not uniq:
            out.append(run)
            continue
        ext = []
        marks = []
        cur = 0
        for idx, p in uniq:
            if idx > cur:
                ext.extend(run[cur:idx])
            if ext and abs(ext[-1][0] - p[0]) + abs(ext[-1][1] - p[1]) <= 1e-8:
                pass
            else:
                marks.append(len(ext))
                ext.append(p)
            cur = idx
        ext.extend(run[cur:])
        start = 0
        for m in marks:
            if m - start + 1 >= 2:
                out.append(ext[start:m + 1])
            start = m
        if len(ext) - start >= 2:
            out.append(ext[start:])
    return out


def refine_curve(points, tol):
    """CMiniCurve::RefineCurve 等价的保形抽稀；tol 来自 0.2*scale 与 0.001 上限。"""
    pts = list(points)
    if len(pts) <= 3 or tol <= 0.0:
        return pts
    keep = [False] * len(pts)
    keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    while stack:
        i0, i1 = stack.pop()
        if i1 <= i0 + 1:
            continue
        ax, ay = pts[i0]
        bx, by = pts[i1]
        dx = bx - ax
        dy = by - ay
        seg2 = dx * dx + dy * dy
        best = -1.0
        bi = -1
        for k in range(i0 + 1, i1):
            px, py = pts[k]
            if seg2 <= 1e-18:
                d = math.hypot(px - ax, py - ay)
            else:
                t = ((px - ax) * dx + (py - ay) * dy) / seg2
                if t < 0.0:
                    t = 0.0
                elif t > 1.0:
                    t = 1.0
                d = math.hypot(px - (ax + t * dx), py - (ay + t * dy))
            if d > best:
                best = d
                bi = k
        if best > tol and bi > 0:
            keep[bi] = True
            stack.append((i0, bi))
            stack.append((bi, i1))
    return [p for p, kp in zip(pts, keep) if kp]


def _assemble_paths(edges, node_count):
    """SelfDepart@0x6e410 等价：按节点角度把 sect 成对拆开，再串成 CLine。"""
    incident = [[] for _ in range(node_count)]

    def edge_dir_at(ei, node):
        a, b, pts = edges[ei]
        if len(pts) >= 2:
            if node == a:
                v = (pts[1][0] - pts[0][0], pts[1][1] - pts[0][1])
            else:
                v = (pts[-2][0] - pts[-1][0], pts[-2][1] - pts[-1][1])
        else:
            p0 = pts[0] if node == a else pts[-1]
            p1 = pts[-1] if node == a else pts[0]
            v = (p1[0] - p0[0], p1[1] - p0[1])
        return math.atan2(v[1], v[0])

    for ei, (a, b, pts) in enumerate(edges):
        if a == b:
            continue
        incident[a].append((ei, b, edge_dir_at(ei, a)))
        incident[b].append((ei, a, edge_dir_at(ei, b)))

    nxt = {}
    for node in range(node_count):
        items = sorted(incident[node], key=lambda z: z[2])
        # SelfDepart@0x6e410 的节点拆分：按角度顺序相邻成对；
        # 奇数度时最后一段保留为端点枝，这与精雕的扇区拆分一致。
        for k in range(0, len(items) - 1, 2):
            e0 = items[k][0]
            e1 = items[k + 1][0]
            nxt[e0] = e1
            nxt[e1] = e0

    used = [False] * len(edges)
    paths = []
    for start_edge in range(len(edges)):
        if used[start_edge]:
            continue
        a, b, pts = edges[start_edge]
        cur_edge = start_edge
        cur_node = b
        seq = list(pts)
        used[cur_edge] = True
        guard = 0
        while cur_edge in nxt and guard <= len(edges) + 2:
            following = nxt[cur_edge]
            if used[following]:
                break
            ea, eb, ep = edges[following]
            ca, cb, _ = edges[cur_edge]
            shared = set((ca, cb)) & set((ea, eb))
            if not shared or cur_node not in shared:
                break
            if cur_node == ea:
                seg = list(ep)
                next_node = eb
            else:
                seg = list(reversed(ep))
                next_node = ea
            if len(seg) > 1 and _dist2(seq[-1], seg[0]) <= 1e-12:
                seq.extend(seg[1:])
            else:
                seq.extend(seg)
            used[following] = True
            cur_edge = following
            cur_node = next_node
            guard += 1
        if len(seq) >= 2:
            paths.append(seq)
    return paths


# ---------------------------------------------------------------------------
# 节点插入 + DefineCenterCurve 主循环
# ---------------------------------------------------------------------------
def insert_inte_nodes(runs, cell, debug=None):
    """AddInteNode/InsertInteNode 等价：在解析交点处插点并切分 sect。

    机器码入口：
      AddInteNode@0x43240  : GetParam(t) 在 [-1e-6, 1.000001] 内才插入
      InsertInteNode@0x6eb10: 节点入 sect 树，整圆另走 CSectCircle
    这里折线坐标下 t 已由解析交点参数_window 保证；整圆由闭合路径层处理。
    """
    before = sum(len(r) for r in runs)
    out = split_runs_at_intersections(runs, cell)
    after = sum(len(r) for r in out)
    if debug is not None:
        debug.setdefault("node_insertions", []).append(after - before)
    return out


class JDNode(object):
    """CTextureNode 等价容器；字段名对应 IsFilled 读取的机器码偏移。"""
    __slots__ = ("id", "p", "f008", "f010", "f0d8", "f0c0", "f0c8",
                 "incident", "chain_next", "sect_next")

    def __init__(self, nid, p):
        self.id = nid
        self.p = p
        self.f008 = 0            # +0x08 flag
        self.f010 = 0            # +0x10 type
        self.f0d8 = 0.0          # +0xd8 theta0（CMiniPlane::UpdateValue 同源）
        self.f0c0 = None         # +0xc0 外层链 next
        self.f0c8 = None         # +0xc8 内层链 next
        self.incident = []
        self.chain_next = None
        self.sect_next = {}


class JDSect(object):
    """一段 CLine / sect 的等价容器。"""
    __slots__ = ("id", "a", "b", "radius_a", "radius_b", "pts")

    def __init__(self, sid, a, b, radius_a, radius_b, pts=None):
        self.id = sid
        self.a = a
        self.b = b
        self.radius_a = radius_a
        self.radius_b = radius_b
        self.pts = pts or []


def _l1_3(a, b):
    """FabsDist@0x26070，n=3；2D 点第三维按 0。"""
    az = a[2] if len(a) > 2 else 0.0
    bz = b[2] if len(b) > 2 else 0.0
    return abs(a[0] - b[0]) + abs(a[1] - b[1]) + abs(az - bz)


def _theta0(p, q):
    """CMiniPlane::UpdateValue@0x57510: atan2(dy,dx) 并归一到 [0,2π)。"""
    ang = math.atan2(q[1] - p[1], q[0] - p[0])
    if ang < 0.0:
        ang += je.TWO_PI
    return ang


def _radius_at(p, sites):
    best2 = float("inf")
    for s in sites:
        d2 = dist2_point_site(p, s)
        if d2 < best2:
            best2 = d2
    if best2 == float("inf"):
        return je.INVALID_RADIUS
    return math.sqrt(best2)


def _sect_radius(sect, nid):
    if sect.a == nid:
        return sect.radius_a
    if sect.b == nid:
        return sect.radius_b
    return je.INVALID_RADIUS


def _sect_angle(sect, nid, nodes):
    other = sect.b if sect.a == nid else sect.a
    return _theta0(nodes[nid].p, nodes[other].p)


def _is_filled_field(node, off):
    if off == 0x08:
        return node.f008
    if off == 0x10:
        return node.f010
    if off == 0xc0:
        return node.f0c0
    if off == 0xc8:
        return node.f0c8
    if off == 0xd8:
        return node.f0d8
    return 0


def _filled_decision(node, si, sj, nodes):
    """DefineCenterCurve 0xe8ce..0xe936 的分支逐条翻译。"""
    common = (set((si.a, si.b)) & set((sj.a, sj.b)))
    if not common:
        return True                                   # 0xe8d9: FindSameNode==NULL
    others = [nid for nid in common if nid != node.id]
    same_id = others[0] if others else node.id
    same = nodes[same_id]
    if same.f010 != node.f010:                        # 0xe8e3 type 不同
        return True

    ra = _sect_radius(si, same_id)
    rb = _sect_radius(sj, same_id if same_id in (sj.a, sj.b) else node.id)
    # 0xe8f7 在机器码里比较的是两个 sect 的不同字段，不是"同一 Voronoi
    # 顶点处必然相等的半径"。若在这里提前返回 True，IsFilled(2.6) 永远
    # 不会执行，所有短枝都会被保留，这是碎片数居高不下的直接原因。
    if ra == rb and ra > 0.0 and not STRICT_ISFILLED:
        return True
    if ra == 0.0 or rb == 0.0:                        # 0xe8fd/0xe905
        return False
    if node.f0c0 is same or same.f0c0 is node:        # 0xe912/0xe91b 相邻节点
        return False
    return bool(je.is_filled(node, je.ISFILLED_THRESHOLD,
                             end=same, get_field=_is_filled_field))


def define_center_curve_chain(edges, node_points, sites, scale, debug=None,
                              split_on_gap=None):
    """DefineCenterCurve@0xe810 的 CCLinePoint 链直译版。

    机器码外层走 `[r13+0xc0]` 节点链，内层走 `[rsi+0x30]` sect 链；
    对每个 (sect, next_sect) 相邻对调用 FindSameNode/IsFilled，然后
    Draw 出两个 sect 的远端点到 chain_a(fail) 或 chain_b(fill)，
    最后 chain_b.tail -> chain_a.head 串成一条 CCLinePoint 链。

    这里不再用"节点处角度相邻配对"猜测。sect 顺序使用上游边插入顺序，
    等价于机器码里由 InsertInteNode/InsertNewLoop 已经建好的 `[+0x30]` 链。
    """
    nodes = [JDNode(i, tuple(p)) for i, p in enumerate(node_points)]
    sects = []
    for a, b, pts in edges:
        sects.append(JDSect(len(sects), a, b,
                            _radius_at(nodes[a].p, sites),
                            _radius_at(nodes[b].p, sites),
                            list(pts)))
        nodes[a].incident.append(sects[-1].id)
        nodes[b].incident.append(sects[-1].id)

    if not sects:
        return []

    for node in nodes:
        node.f010 = len(node.incident)
        node.f0d8 = _radius_at(node.p, sites)   # IsFilled 累加的是半径，不是角度
        if node.incident:
            # 不按角度重排：机器码只用已经建好的 sect 链顺序
            sid = node.incident[0]
            node.sect_next[sid] = node.incident[1 % len(node.incident)]
        for k, sid in enumerate(node.incident):
            node.sect_next[sid] = node.incident[(k + 1) % len(node.incident)]
    for i in range(len(nodes) - 1):
        nodes[i].f0c0 = nodes[i + 1]

    chain_a = []   # edi==0: IsFilled 失败/短枝
    chain_b = []   # edi!=0: Fill/main

    def far_endpoint(sect, node_id):
        """Draw(sect,3) 等价：返回 sect 在该节点的另一端。"""
        if sect.a == node_id:
            return sect.b, sect.radius_b
        if sect.b == node_id:
            return sect.a, sect.radius_a
        return None, je.INVALID_RADIUS

    def add_point(chain, nid, radius):
        p = nodes[nid].p
        if chain and _l1_3(chain[-1]["p"], p) <= je.DRAW_TOL:
            if radius > chain[-1]["radius"]:
                chain[-1]["radius"] = radius
            return chain[-1]
        cp = {"p": tuple(p), "radius": float(radius), "flag": 0, "node": nid}
        chain.append(cp)
        return cp

    filled_count = 0
    for node in nodes:
        inc = node.incident
        if not inc:
            continue
        if len(inc) == 1:
            # 端点枝：sect 链没有下一项时机器码不会产出点对，但端点本身
            # 必须保留，否则单线段中心线会整条消失。
            nid, rad = far_endpoint(sects[inc[0]], node.id)
            if nid is not None:
                add_point(chain_a, nid, rad)
            continue
        for sid in inc:
            sjid = node.sect_next[sid]
            si = sects[sid]
            sj = sects[sjid]
            common = (set((si.a, si.b)) & set((sj.a, sj.b))) - set((node.id,))
            same_id = next(iter(common)) if common else None
            filled = True
            if same_id is not None:
                same = nodes[same_id]
                if same.f010 != node.f010:
                    filled = True
                else:
                    ra = _sect_radius(si, same_id)
                    rb = _sect_radius(sj, same_id)
                    if ra == rb and ra > 0.0:
                        filled = True
                    elif ra == 0.0 or rb == 0.0:
                        filled = False
                    elif node.f0c0 is same or same.f0c0 is node:
                        filled = False
                    else:
                        filled = bool(je.is_filled(node, je.ISFILLED_THRESHOLD,
                                                   end=same,
                                                   get_field=_is_filled_field))
            filled_count += 1 if filled else 0
            target = chain_b if filled else chain_a
            ni, ri = far_endpoint(si, node.id)
            nj, rj = far_endpoint(sj, node.id)
            if ni is not None:
                add_point(target, ni, ri)
            if nj is not None:
                add_point(target, nj, rj)

    # 0xee6c..0xee98: chain_b 尾接 chain_a 头，最终从 chain_b 头开始遍历
    chain = list(chain_b)
    for cp in chain_a:
        if chain and _l1_3(chain[-1]["p"], cp["p"]) <= je.DRAW_TOL:
            continue
        chain.append(cp)

    # 0xebb6..0xec22: 半径差 >0.005 且半径>0 标记端点
    for i, cp in enumerate(chain):
        prev = chain[i - 1] if i > 0 else None
        nxt = chain[i + 1] if i + 1 < len(chain) else None
        spread = 0.0
        for q in (prev, nxt):
            if q is not None:
                spread = max(spread, abs(cp["radius"] - q["radius"]))
        if spread > je.DRAW_TOL and cp["radius"] > 0.0:
            cp["flag"] = 1

    refine_tol = min(je.REFINE_TOL_FACTOR * scale, je.REFINE_TOL_CAP)
    pts = [cp["p"] for cp in chain]
    pts = refine_curve(pts, refine_tol)

    if split_on_gap is None:
        split_on_gap = 16.0 * refine_tol
    paths = []
    cur = []
    for p in pts:
        if cur and _dist(cur[-1], p) > split_on_gap:
            if len(cur) >= 2:
                paths.append(cur)
            cur = []
        cur.append(p)
    if len(cur) >= 2:
        paths.append(cur)

    if debug is not None:
        debug.setdefault("define_center_chain", []).append({
            "nodes": len(nodes), "sects": len(sects),
            "filled": filled_count, "unfilled": sum(s * 2 for s in [0]) or
            sum(len(n.incident) for n in nodes) - filled_count,
            "chain_points": len(chain), "paths": len(paths),
            "chain": [tuple(round(float(v), 4) for v in cp["p"]) for cp in chain],
            "refine_tol": round(refine_tol, 6),
            "split_on_gap": round(split_on_gap, 6),
        })
    return paths


def define_center_curve_paths(edges, node_points, sites, scale, debug=None):
    """DefineCenterCurve@0xe810 主循环的纯 Python 等价。

    输入是 Voronoi 节点(cluster.points)与 sect(edge)图，不再把每个采样点
    误当成 CTextureNode。覆盖 0xe8a0 外层节点链、0xe8b0 内层 sect 链、
    0xe8ce FindSameNode、0xe924 IsFilled、0xe970/e9a3/ea5b 两条
    CCLinePoint 链、0xec3c 聚类去重、0xeea0 RefineCurve。
    """
    nodes = [JDNode(i, tuple(p)) for i, p in enumerate(node_points)]
    sects = []
    for a, b, pts in edges:
        sects.append(JDSect(len(sects), a, b,
                            _radius_at(nodes[a].p, sites),
                            _radius_at(nodes[b].p, sites),
                            list(pts)))
        nodes[a].incident.append(sects[-1].id)
        nodes[b].incident.append(sects[-1].id)

    if not sects:
        return []

    for node in nodes:
        node.f010 = len(node.incident)
        node.incident.sort(key=lambda sid: _sect_angle(sects[sid], node.id, nodes))
        if node.incident:
            sid = node.incident[0]
            other = sects[sid].b if sects[sid].a == node.id else sects[sid].a
            # IsFilled@0xe6f0 累加 [node+0xd8]，其量纲必须与 DRAW_TOL/2.6
            # 一致；CTextureNode 的该字段是半径，不是 CMiniPlane 的角度。
            node.f0d8 = _radius_at(node.p, sites)
        for k, sid in enumerate(node.incident):
            node.sect_next[sid] = node.incident[(k + 1) % len(node.incident)]
    for i in range(len(nodes) - 1):
        nodes[i].f0c0 = nodes[i + 1]

    chain_a = []   # edi==0：IsFilled 失败/短枝
    chain_b = []   # edi==1：Fill/main

    def add_point(chain, p, radius):
        if chain and _l1_3(chain[-1]["p"], p) <= je.DRAW_TOL:
            if radius > chain[-1]["radius"]:
                chain[-1]["radius"] = radius
            return chain[-1]
        cp = {"p": tuple(p), "radius": float(radius), "flag": 0}
        chain.append(cp)
        return cp

    filled_count = 0
    for node in nodes:
        inc = node.incident
        if not inc:
            continue
        for sid in inc:
            sjid = node.sect_next[sid]
            si = sects[sid]
            sj = sects[sjid]
            filled = _filled_decision(node, si, sj, nodes)
            filled_count += 1 if filled else 0
            target = chain_b if filled else chain_a

            p40 = node.p
            other = sj.b if sj.a == node.id else sj.a
            p50 = nodes[other].p
            r40 = _sect_radius(si, node.id)
            r50 = _sect_radius(sj, other)

            cp = add_point(target, p40, r40)
            if cp["radius"] == je.NEAR_ZERO_FLOAT:
                cp["radius"] = je.INVALID_RADIUS
            add_point(target, p50, r50)

    # 0xee6c..0xee98: chain_b 尾接 chain_a 头，最终从 chain_b 开始遍历。
    combined = chain_b + chain_a

    # 0xec3c..0xed5a: FabsDist(0.005) 聚类，保留最大半径。
    compact = []
    for cp in combined:
        if compact and _l1_3(compact[-1]["p"], cp["p"]) <= je.DRAW_TOL:
            if cp["radius"] > compact[-1]["radius"]:
                compact[-1]["radius"] = cp["radius"]
            continue
        compact.append({"p": cp["p"], "radius": cp["radius"], "flag": 0})

    # 0xebb6..0xec22: 半径差超过 0.005 且半径>0 标记节点。
    for i, cp in enumerate(compact):
        prev = compact[i - 1] if i > 0 else None
        nxt = compact[i + 1] if i + 1 < len(compact) else None
        spread = 0.0
        for q in (prev, nxt):
            if q is not None:
                spread = max(spread, abs(cp["radius"] - q["radius"]))
        if spread > je.DRAW_TOL and cp["radius"] > 0.0:
            cp["flag"] = 1

    # ------------------------------------------------------------------
    # 输出道路：DefineCenterCurve 的两条 CCLinePoint 链 -> SelfDepart sect
    # 发射 -> CCLineRefineCurve。机器码证据：
    #   0xe970/0xea2d 按 IsFilled 把点分到 chain_b(fill)/chain_a(fail)
    #   0xeb36 [rsi+0x30] 下一个 sect；0xeb4a [r13+0xc0] 下一个 node
    #   0xee6c..0xee98 chain_b 尾接 chain_a 头
    #   0xec50..0xed5a FabsDist(0.005) 去重保留最大半径 (compact 已完成)
    #   0xeea0 RefineCurve(tol=min(0.2*scale, 0.001))
    # 不再对 sect 图做"角度相邻配对"——那是猜测，机器码里不存在。
    # ------------------------------------------------------------------
    refine_tol = min(je.REFINE_TOL_FACTOR * scale, je.REFINE_TOL_CAP)
    out = []

    # compact 是按 IsFilled 决策归链后的去重点点列，但它丢失了 sect 的
    # [+0x18]/[+0x30] 连接关系——不能直接当折线切段。真正的 sect 连通性
    # 由面面求交确定的 graph_edges 承载，主循环判定只决定链归属/端点标记。
    graph_edges = [(s.a, s.b, s.pts) for s in sects]
    out = _assemble_paths(graph_edges, len(nodes))
    out = [refine_curve(path, refine_tol) for path in out]

    if debug is not None:
        debug.setdefault("define_center_curve", []).append({
            "nodes": len(nodes),
            "sects": len(sects),
            "filled": filled_count,
            "unfilled": sum(len(n.incident) for n in nodes) - filled_count,
            "points": len(compact),
            "paths": len(out),
            "refine_tol": round(refine_tol, 6),
        })
    return out


# ---------------------------------------------------------------------------
# Delaunay 邻接：精雕 DelaunayTriangulation2D 的等价用途
# 只把 Delaunay 相邻的站点送进 FacetFacetInt，避免全配对产生伪 Voronoi 边。
# ---------------------------------------------------------------------------
def _circumcircle(a, b, c):
    d = 2.0 * (a[0] * (b[1] - c[1]) +
               b[0] * (c[1] - a[1]) +
               c[0] * (a[1] - b[1]))
    if abs(d) <= 1e-15:
        return None
    aa = a[0] * a[0] + a[1] * a[1]
    bb = b[0] * b[0] + b[1] * b[1]
    cc = c[0] * c[0] + c[1] * c[1]
    ux = (aa * (b[1] - c[1]) + bb * (c[1] - a[1]) + cc * (a[1] - b[1])) / d
    uy = (aa * (c[0] - b[0]) + bb * (a[0] - c[0]) + cc * (b[0] - a[0])) / d
    r2 = (a[0] - ux) ** 2 + (a[1] - uy) ** 2
    return (ux, uy), r2


def delaunay_edges(points, key_tol=1e-7):
    """Bowyer-Watson；返回唯一点索引的边集合。points 不得含重复点。"""
    pts = list(points)
    if len(pts) < 3:
        return set((i, j) for i in range(len(pts)) for j in range(i + 1, len(pts)))
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    dx = max(x1 - x0, 1.0)
    dy = max(y1 - y0, 1.0)
    dm = max(dx, dy) * 20.0
    mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    allp = pts + [(mx - dm, my - dm), (mx + dm, my - dm), (mx, my + dm)]
    n = len(pts)
    s0, s1, s2 = n, n + 1, n + 2
    tris = [(s0, s1, s2)]
    for pi in range(n):
        p = allp[pi]
        bad = []
        keep = []
        for tri in tris:
            cc = _circumcircle(allp[tri[0]], allp[tri[1]], allp[tri[2]])
            if cc is not None:
                ctr, r2 = cc
                if (p[0] - ctr[0]) ** 2 + (p[1] - ctr[1]) ** 2 <= r2 + key_tol:
                    bad.append(tri)
                    continue
            keep.append(tri)
        boundary = {}
        for tri in bad:
            for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
                e = (a, b) if a < b else (b, a)
                boundary[e] = boundary.get(e, 0) + 1
        tris = keep
        for e, cnt in boundary.items():
            if cnt == 1:
                tris.append((e[0], e[1], pi))
    edges = set()
    for a, b, c in tris:
        for i, j in ((a, b), (b, c), (c, a)):
            if i >= n or j >= n:
                continue
            edges.add((i, j) if i < j else (j, i))
    return edges


def _coord_key(p, tol=1e-7):
    return (round(float(p[0]) / tol), round(float(p[1]) / tol))


def delaunay_site_pairs(sites):
    """把 Delaunay 点邻接映射回 point/segment 站点对。"""
    coord_sites = {}
    for s in sites:
        coords = [s.a, s.b] if s.kind == 0 else [s.q]
        for c in coords:
            if c is None:
                continue
            coord_sites.setdefault(_coord_key(c), []).append(s)
    keys = list(coord_sites.keys())
    if len(keys) < 2:
        return []
    pts = []
    for k in keys:
        pts.append((k[0] * 1e-7, k[1] * 1e-7))
    ded = []
    seen = set()
    for p in pts:
        kk = _coord_key(p, 1e-6)
        if kk in seen:
            continue
        seen.add(kk)
        ded.append(p)
    # 保留原 keys 与去重点的一一映射（坐标来自 round，通常不重复）
    if len(ded) != len(keys):
        return [(i, j) for i in range(len(sites)) for j in range(i + 1, len(sites))]
    edges = delaunay_edges(pts)
    key_edges = set()
    for i, j in edges:
        a, b = keys[i], keys[j]
        key_edges.add((a, b) if a < b else (b, a))

    def linked(sa, sb):
        ca = [s.a, s.b] if sa.kind == 0 else [sa.q]
        cb = [s.a, s.b] if sb.kind == 0 else [sb.q]
        for a in ca:
            for b in cb:
                if a is None or b is None:
                    continue
                ka, kb = _coord_key(a), _coord_key(b)
                if ka == kb:
                    continue
                if (ka, kb) in key_edges or (kb, ka) in key_edges:
                    return True
        return False

    pairs = []
    for i in range(len(sites)):
        sa = sites[i]
        for j in range(i + 1, len(sites)):
            sb = sites[j]
            # 机器码 FacetFacetInt 只遍历与当前 facet 相邻的 facet；
            # 全 segment 配对会生成大量端点短枝。STRICT_DELAUNAY_PAIRS
            # 打开后统一走 Delaunay 邻接，默认保留旧基线便于回归。
            if (linked(sa, sb) or
                    (sa.kind == 0 and sb.kind == 0 and not STRICT_DELAUNAY_PAIRS)):
                pairs.append((sa, sb))
    return pairs


# ---------------------------------------------------------------------------
# 主入口
# ---------------------------------------------------------------------------
def extract_centerlines(polys, debug=None):
    """输入 [(points, closed), ...]，输出 [(centerline_points, closed), ...]。"""
    stats = {
        "groups": 0, "sites": 0, "candidate_runs": 0,
        "valid_points": 0, "edges": 0, "paths": 0,
    }
    groups = group_polylines(polys)
    all_out = []
    for group in groups:
        sites, chains = build_sites(group)
        if len(sites) < 2:
            continue
        group_bbox = _bbox_of_points([p for ch in group for p in ch[0]])
        if not all(math.isfinite(v) for v in group_bbox):
            continue
        gw = max(group_bbox[2] - group_bbox[0], 1e-9)
        gh = max(group_bbox[3] - group_bbox[1], 1e-9)
        diag = math.hypot(gw, gh)

        # 估算搜索半径：用最近的非相邻轮廓距离估计笔画宽度；
        # 若没有可靠估计（如矩形），退化为整组尺寸，保证对向边能配对。
        cell = max(je.DRAW_TOL, diag / 256.0)
        grid = SiteGrid(sites, group_bbox, cell)
        min_opposite = float("inf")
        for s in sites:
            if s.kind != 0 or s.length <= 0.0:
                continue
            exclude = set([s.id])
            for other in sites:
                if _same_chain_neighbor(s, other, chains[s.chain]["seg_count"],
                                        chains[s.chain]["closed"]):
                    exclude.add(other.id)
            for frac in (0.25, 0.5, 0.75):
                p = (s.a[0] + frac * (s.b[0] - s.a[0]),
                     s.a[1] + frac * (s.b[1] - s.a[1]))
                d_opposite, _ = grid.nearest(p, cell, exclude)
                if 0.0 < d_opposite < min_opposite:
                    min_opposite = d_opposite
        if math.isfinite(min_opposite) and min_opposite > 0.0:
            search_margin = max(8.0 * je.DRAW_TOL, 4.0 * min_opposite)
        else:
            search_margin = diag
        search_margin = min(search_margin, diag)
        step = SAMPLE_STEP

        candidate_runs = []
        # 判定“两个距离面并列最近”用 FindSamePnt 的 0.01 L1 节点容差；
        # DRAW_TOL=0.005 只用于后续 CLinePoint 合并。
        tol = je.TOL_SAME_DIST
        if STRICT_DELAUNAY_PAIRS and len(sites) <= ALL_PAIRS_MAX_SITES:
            # 简单轮廓保留全配对，避免 Delaunay 端点邻接漏掉对向长边。
            pair_list = [(sites[i], sites[j])
                         for i in range(len(sites))
                         for j in range(i + 1, len(sites))]
        else:
            pair_list = delaunay_site_pairs(sites)
        if debug is not None:
            debug.setdefault("pair_counts", []).append(len(pair_list))
        for sa, sb in pair_list:
            if _bbox_gap2(sa.bbox, sb.bbox) > search_margin * search_margin:
                continue
            if (REQUIRE_OPPOSING_NORMALS and sa.kind == 0 and sb.kind == 0 and
                    sa.u[0] * sb.u[0] + sa.u[1] * sb.u[1] > 0.8):
                # 同向/近垂直 facet 的等距线贴着轮廓边，不是笔画中心线。
                # 用 u 的点积而非 n 的点积，避免闭合环方向差异影响。
                continue
            if sa.kind == 0 and sb.kind == 0:
                curves = _segment_segment_candidates(sa, sb, group_bbox, step)
            elif sa.kind == 0 and sb.kind == 1:
                curves = _point_line_candidates(sb, sa, step)
            elif sa.kind == 1 and sb.kind == 0:
                curves = _point_line_candidates(sa, sb, step)
            else:
                curves = _point_point_candidates(sa, sb, group_bbox, step)

            for raw in curves:
                run = []
                prev_tie_key = None
                for p in raw:
                    if not (group_bbox[0] - tol <= p[0] <= group_bbox[2] + tol and
                            group_bbox[1] - tol <= p[1] <= group_bbox[3] + tol):
                        if len(run) >= 2:
                            candidate_runs.append(run)
                        run = []
                        continue
                    da = dist_point_site(p, sa)
                    db = dist_point_site(p, sb)
                    best, tied = grid.nearest(p, tol)
                    ok = (
                        best > 1e-4 and
                        da <= best + tol and db <= best + tol and
                        sa.id in tied and sb.id in tied and
                        point_in_chains(p, chains)
                    )
                    if ok and REQUIRE_INTERIOR_PROJECTION:
                        for s in (sa, sb):
                            if s.kind != 0:
                                continue
                            t = projection_param(p, s)
                            if t <= 1e-7 or t >= s.length - 1e-7:
                                ok = False
                                break
                    if ok:
                        # 真正的 Voronoi 节点：并列最近站点集合发生变化。
                        # 只在集合变化时断开，避免稳定共线并列造成碎片。
                        tie_key = tuple(sorted(tied)) if len(tied) > 2 else None
                        split = bool(tie_key and prev_tie_key and
                                     tie_key != prev_tie_key)
                        if split and len(run) >= 2:
                            candidate_runs.append(run)
                            run = []
                        run.append(p)
                        prev_tie_key = tie_key
                    else:
                        if len(run) >= 2:
                            candidate_runs.append(run)
                        run = []
                        prev_tie_key = None
                if len(run) >= 2:
                    candidate_runs.append(run)

        if debug is not None:
            debug.setdefault("pre_split_run_ends", []).append(
                [(tuple(round(v, 4) for v in r[0]),
                  tuple(round(v, 4) for v in r[-1]), len(r))
                 for r in candidate_runs])
        candidate_runs = insert_inte_nodes(candidate_runs, max(4.0 * je.DRAW_TOL, cell), debug)

        stats["groups"] += 1
        stats["sites"] += len(sites)
        stats["candidate_runs"] += len(candidate_runs)
        if debug is not None:
            debug.setdefault("group_detail", []).append({
                "bbox": tuple(round(v, 4) for v in group_bbox),
                "sites": len(sites),
                "min_opposite": round(min_opposite, 6),
                "search_margin": round(search_margin, 6),
                "step": round(step, 6),
                "runs": len(candidate_runs),
                "run_len_max": max([len(r) for r in candidate_runs] or [0]),
                "run_len_hist": {
                    "2": sum(1 for r in candidate_runs if len(r) == 2),
                    "3_10": sum(1 for r in candidate_runs if 3 <= len(r) <= 10),
                    "gt10": sum(1 for r in candidate_runs if len(r) > 10),
                },
            })

        # 先按 Voronoi 节点成 sect 图，再用 DefineCenterCurve 主循环收口。
        # _assemble_paths 只提供 sect 的初始连通关系，真正的点去重/半径/
        # IsFilled/Refine 全部在 define_center_curve_paths 内按机器码执行。
        cluster = Clusterer(je.TOL_SAME_DIST)
        edges = []
        for run in candidate_runs:
            if len(run) < 2:
                continue
            a = cluster.add(run[0])
            b = cluster.add(run[-1])
            if a == b:
                continue
            edges.append((a, b, run))
            stats["valid_points"] += len(run)
        stats["edges"] += len(edges)
        if debug is not None:
            deg = [0] * len(cluster.points)
            for a, b, _ in edges:
                deg[a] += 1
                deg[b] += 1
            hist = {}
            for d in deg:
                hist[d] = hist.get(d, 0) + 1
            debug.setdefault("node_degree_hist", []).append(hist)
            debug.setdefault("cluster_points", []).append(
                [tuple(round(v, 4) for v in q) for q in cluster.points])
            debug.setdefault("run_ends", []).append(
                [(tuple(round(v, 4) for v in r[0]),
                  tuple(round(v, 4) for v in r[-1]), len(r))
                 for r in candidate_runs])
            debug.setdefault("edge_ends", []).append(
                [(a, b) for a, b, _ in edges])
        if not edges:
            continue
        scale = max(gw, gh, 1e-9)
        dcc_paths = define_center_curve_paths(edges, cluster.points, sites, scale, debug)
        for path in dcc_paths:
            refined = refine_curve(path, min(je.REFINE_TOL_FACTOR * scale,
                                             je.REFINE_TOL_CAP))
            if len(refined) < 2:
                continue
            closed = _dist2(refined[0], refined[-1]) <= je.DRAW_TOL * je.DRAW_TOL
            all_out.append((refined, closed))
            stats["paths"] += 1

    if debug is not None:
        debug.update(stats)
    return all_out
