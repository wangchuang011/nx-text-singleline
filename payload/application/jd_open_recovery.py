# -*- coding: utf-8 -*-
"""开放曲线笔画恢复 (v3.23b)。

背景：wt_singleline.py 采样曲线后把所有开放曲线(closed=False)直接跳过，
因为担心"上次的单线/辅助线"参与中轴会横跨多个字母。副作用是：当字的某些
笔画本身就是开放曲线(NX 字体/导入矢量常见)时，这些笔画永远抽不到线——
表现为"字中心抽不全"(用户 2026-12-18 截图)。

本模块提供 recover_open_strokes()：把"确实是缺失笔画"的开放曲线补成单线，
只增不删，完全不改动内核对闭合轮廓的处理。

判据(全部按字高 gh 归一，字体/字号无关)：
  1. 跨度 > 2.2*字高  -> 视为横贯全文的辅助线/上次整行结果，跳过
  2. 跨度 < 0.04*字高 -> 视为噪点，跳过
  3. 补出的中线 >=60% 落在已有单线上 -> 视为上次的单线，跳过
  4. 其余 -> 视为被漏掉的笔画，取中线补进输出
"""
import math


def _poly_len(pts):
    return sum(math.hypot(pts[i+1][0]-pts[i][0], pts[i+1][1]-pts[i][1])
               for i in range(len(pts)-1))


def _rdp(points, eps):
    if len(points) < 3:
        return list(points)
    a, b = points[0], points[-1]
    dx, dy = b[0]-a[0], b[1]-a[1]
    L2 = dx*dx + dy*dy
    worst, idx = -1.0, -1
    for i in range(1, len(points)-1):
        p = points[i]
        if L2 < 1e-12:
            d = math.hypot(p[0]-a[0], p[1]-a[1])
        else:
            t = ((p[0]-a[0])*dx + (p[1]-a[1])*dy)/L2
            t = max(0.0, min(1.0, t))
            d = math.hypot(p[0]-(a[0]+t*dx), p[1]-(a[1]+t*dy))
        if d > worst:
            worst, idx = d, i
    if worst <= eps:
        return [a, b]
    return _rdp(points[:idx+1], eps)[:-1] + _rdp(points[idx:], eps)


def _center_of_open(pts):
    """开放曲线取中线：带状(双边缘/弯曲带)投影到PCA主轴，单根线则轻度抽稀。"""
    n = len(pts)
    if n < 2:
        return [], False
    xs = [float(p[0]) for p in pts]
    ys = [float(p[1]) for p in pts]
    cx, cy = sum(xs)/n, sum(ys)/n
    sxx = sum((x-cx)**2 for x in xs)
    syy = sum((y-cy)**2 for y in ys)
    sxy = sum((xs[i]-cx)*(ys[i]-cy) for i in range(n))
    tr = sxx+syy
    det = sxx*syy - sxy*sxy
    disc = max(0.0, tr*tr/4-det)
    l1 = tr/2+math.sqrt(disc)
    l2 = tr/2-math.sqrt(disc)
    elongated = (l2 <= 1e-9) or (l1/max(l2,1e-9) >= 6.0)
    L = _poly_len(pts)
    chord = math.hypot(pts[-1][0]-pts[0][0], pts[-1][1]-pts[0][1])
    straightness = chord/L if L > 1e-12 else 0.0
    if straightness > 0.7:
        out = _rdp(pts, 0.002*max(chord, 1.0))
        return [(round(p[0], 5), round(p[1], 5)) for p in out], True
    if elongated:
        ang = 0.5*math.atan2(2*sxy, sxx-syy)
        dx, dy = math.cos(ang), math.sin(ang)
        proj = [(p[0]-cx)*dx+(p[1]-cy)*dy for p in pts]
        lo, hi = min(proj), max(proj)
        k = 8
        mid = [(round(cx+(lo+(hi-lo)*i/k)*dx, 5),
                round(cy+(lo+(hi-lo)*i/k)*dy, 5)) for i in range(k+1)]
        return mid, True
    # 一般曲线：轻度抽稀后原样作为中线
    out = _rdp(pts, 0.002*max(L, 1.0))
    return [(round(p[0], 5), round(p[1], 5)) for p in out], True


def _pt_polyline_dist(p, poly):
    best = 1e18
    for a, b in zip(poly, poly[1:]):
        dx, dy = b[0]-a[0], b[1]-a[1]
        L2 = dx*dx+dy*dy
        if L2 < 1e-12:
            d = math.hypot(p[0]-a[0], p[1]-a[1])
        else:
            t = ((p[0]-a[0])*dx+(p[1]-a[1])*dy)/L2
            t = max(0.0, min(1.0, t))
            d = math.hypot(p[0]-(a[0]+t*dx), p[1]-(a[1]+t*dy))
        if d < best:
            best = d
    return best


def _near_existing(center, out_polys, tol):
    if not out_polys:
        return 0.0
    near = 0
    for p in center:
        if min(_pt_polyline_dist(p, op) for op, _c in out_polys) < tol:
            near += 1
    return near/max(1, len(center))


def recover_open_strokes(open_polys, closed_out_polys, log=None):
    """open_polys: [(pts,False),...] 被跳过的开放曲线。
       closed_out_polys: 内核已抽出的单线 [(pts,closed),...]。
       返回需补进输出的单线 [(pts,False),...]。"""
    def _log(msg):
        if log: log(msg)
    if not open_polys:
        return []
    # 字高基准：只用内核已抽出的单线(来自闭合轮廓)定标，绝不能把待判定的
    # 开放曲线算进来——否则一条横贯全文的辅助线会把自己的尺度撑大、蒙混过关。
    # 用 bbox 的 x/y 跨度较大者：单行字 y 跨度即字高；万一全是水平笔画
    # (y 跨度≈0)，用 x 跨度兜底，避免 gh 被误判成极小值。
    ref = []
    for pts, _c in closed_out_polys:
        ref.extend(pts)
    if not ref:
        return []
    gx = max(p[0] for p in ref) - min(p[0] for p in ref)
    gy = max(p[1] for p in ref) - min(p[1] for p in ref)
    gh = max(gx, gy)
    if gh < 1e-9:
        gh = 1.0
    added = []
    for pts, _c in open_polys:
        if len(pts) < 2:
            continue
        xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
        span = max(max(xs)-min(xs), max(ys)-min(ys))
        if span > 2.2*gh:
            _log("OPEN skip 过长辅助线 span=%.2f gh=%.2f" % (span, gh)); continue
        if span < 0.04*gh:
            _log("OPEN skip 过短 span=%.2f gh=%.2f" % (span, gh)); continue
        center, ok = _center_of_open(pts)
        if not ok or len(center) < 2:
            continue
        near = _near_existing(center, closed_out_polys, 0.02*gh)
        if near >= 0.6:
            _log("OPEN skip 与已有单线重合 near=%.2f" % near); continue
        added.append((center, False))
        _log("OPEN recover 笔画 span=%.2f 点%d near=%.2f" % (span, len(center), near))
    return added
