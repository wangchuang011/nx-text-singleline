# -*- coding: utf-8 -*-
"""NX 2512 插件：用精雕机器码等价内核把双线轮廓抽成中心线。"""
import os
import sys
import tempfile
import subprocess
import traceback

import NXOpen
import NXOpen.UF

PLUGIN_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
ENGINE_DIR = os.path.join(PLUGIN_DIR, "engine")
BRIDGE = os.path.join(PLUGIN_DIR, "bridge", "wtbridge.exe")
LOG = os.path.join(PLUGIN_DIR, "wt_singleline.log")

# 默认走精雕 MathRelief 机器码等价内核；文泰桥接只作为历史回退代码保留。
# runtime 不再依赖 datacllt.dll / EleSet.dll / PS6 / 精雕 DLL / wtbridge.exe。
ENGINE_MODE = "JD_EXACT"
# 内核版本标识：写进日志，用于确认 2512 实际跑到的代码版本。
# 若日志里看不到这一行，说明 NX 加载的是旧文件，需重启 NX 或重新载入模块。
ENGINE_VERSION = "FLO-MAT-v3.23c 2026-12-18 (v3.23b + OPEN-STROKE RECOVERY: strokes that are OPEN curves (very common in NX fonts / imported vectors) were silently skipped at sampling, so those strokes never got a centerline -> '字中心抽不全'. Now collected and recovered as single lines via jd_open_recovery using glyph-height-normalized scale tests (skip auxiliary/last-run lines), add-only, core MAT/isolation untouched. 62-char gold unchanged=142 chains. Also keeps v3.23b decim-tol normalization + v3.23 selection API) based on node C"

# 模块一加载就写日志(不依赖 main 是否被调用)
try:
    import datetime as _dt
    with open(LOG, "a", encoding="utf-8") as _f:
        _f.write("===== 模块加载 %s name=%s file=%s =====\n" % (
            _dt.datetime.now().strftime("%H:%M:%S"), __name__, __file__))
except Exception:
    pass


def log(msg):
    try:
        with open(LOG, "a", encoding="utf-8") as f:
            f.write(str(msg) + "\n")
    except Exception:
        pass


def status(msg):
    log(msg)
    try:
        NXOpen.Session.GetSession().UI.StatusLine.SetPrompt(str(msg))
    except Exception:
        pass


def as_xyz(p):
    """把 NX/UF 返回的点对象统一成 (x,y,z)。支持 Point3d(大写X/Y/Z) / CurveLocation / 元组。"""
    try:
        if isinstance(p, (tuple, list)):
            if len(p) >= 3 and all(isinstance(v, (int, float)) for v in p[:3]):
                return float(p[0]), float(p[1]), float(p[2])
            if len(p) == 2 and all(isinstance(v, (int, float)) for v in p):
                return float(p[0]), float(p[1]), 0.0
        # NXOpen.Point3d 用大写 X/Y/Z
        if hasattr(p, "X") and hasattr(p, "Y"):
            return float(p.X), float(p.Y), float(getattr(p, "Z", 0.0))
        # CurveLocation: 常见属性 Point / Coordinates / Location
        for attr in ("Point", "Coordinates", "Location"):
            if hasattr(p, attr):
                q = as_xyz(getattr(p, attr))
                if q:
                    return q
        # 小写 x/y/z 兜底
        if hasattr(p, "x") and hasattr(p, "y"):
            return float(p.x), float(p.y), float(getattr(p, "z", 0.0))
    except Exception:
        pass
    return None


def _deep_probe(curve, uf):
    """一次性把取点方法返回的元素结构打到日志,用于锁定正确API。"""
    for meth in ("Get3DPoles", "GetDefiningPoints", "GetLocations", "GetPoles"):
        try:
            raw = getattr(curve, meth)()
            log("DEEP %s len=%d" % (meth, len(raw) if raw is not None else -1))
            if raw:
                e = raw[0]
                log("DEEP %s elem type=%s repr=%s" % (meth, type(e).__name__, str(e)[:120]))
                try:
                    log("DEEP %s elem attrs=%s" % (meth, [a for a in dir(e) if not a.startswith("_")][:40]))
                except Exception:
                    pass
                for attr in ("X", "Y", "Z", "x", "y", "z", "Point", "Coordinates", "Location"):
                    if hasattr(e, attr):
                        try:
                            log("DEEP %s .%s = %s" % (meth, attr, str(getattr(e, attr))[:60]))
                        except Exception:
                            pass
        except Exception as ex:
            log("DEEP %s failed: %s" % (meth, ex))


def _norm_pts(raw):
    """把任意形式的点集合归一化成 (x,y,z) 列表。"""
    if raw is None:
        return []
    if isinstance(raw, tuple) and len(raw) >= 1 and isinstance(raw[0], (list, tuple)):
        raw = raw[0]
    if isinstance(raw, tuple) and len(raw) == 2 and all(isinstance(v, (int, float)) for v in raw):
        q = as_xyz(raw)
        return [q] if q else []
    out = []
    for p in raw:
        q = as_xyz(p)
        if q:
            out.append(q)
    return out


def _as_xyzw(p):
    """把 NXOpen.Point4d 转成 (x,y,z,w)。"""
    try:
        return float(p.X), float(p.Y), float(p.Z), float(getattr(p, "W", 1.0))
    except Exception:
        return None


def _deboor_point(poles, knots, order, u):
    """用 De Boor 算法精确计算 B/NURBS 样条上参数 u 处的点。

    poles  : [(x,y,z,w), ...]  齐次控制点（来自 Spline.GetPoles）
    knots  : [float, ...]      节点向量（Spline.GetKnots）
    order  : int               阶数 = degree + 1（Spline.Order）
    """
    p = int(order) - 1
    n = len(poles) - 1
    if p < 1 or n < p or len(knots) < n + p + 2:
        raise ValueError("bad spline data: poles=%d knots=%d order=%d" % (len(poles), len(knots), order))
    lo, hi = knots[p], knots[n + 1]
    if u <= lo:
        u = lo
    elif u >= hi:
        u = hi
    # 找到 span k，使 U[k] <= u < U[k+1]（端点 u==hi 时取最后一个 span）
    k = p
    while k < n and u >= knots[k + 1]:
        k += 1
    while k > p and u < knots[k]:
        k -= 1
    # Cox-de Boor 计算该 span 上的非零基函数
    left = [0.0] * (p + 1)
    right = [0.0] * (p + 1)
    N = [0.0] * (p + 1)
    N[0] = 1.0
    for j in range(1, p + 1):
        left[j] = u - knots[k + 1 - j]
        right[j] = knots[k + j] - u
        saved = 0.0
        for r in range(j):
            den = right[r + 1] + left[j - r]
            temp = N[r] / den if abs(den) > 1e-15 else 0.0
            N[r] = saved + right[r + 1] * temp
            saved = left[j - r] * temp
        N[j] = saved
    x = y = z = w = 0.0
    for r in range(p + 1):
        px, py, pz, pw = poles[k - p + r]
        nr = N[r]
        x += nr * px; y += nr * py; z += nr * pz; w += nr * pw
    if abs(w) < 1e-15:
        return x, y, z
    return x / w, y / w, z / w


def _sample_spline_exact(curve):
    """从样条自身数据精确取曲线上的点；失败返回 []。"""
    try:
        poles_raw = curve.GetPoles()
        knots = list(curve.GetKnots())
        order = int(curve.Order)
    except Exception:
        return []
    poles = [_as_xyzw(p) for p in poles_raw]
    if not poles or any(p is None for p in poles):
        return []
    n = len(poles) - 1
    p = order - 1
    if n < p or len(knots) < n + p + 2:
        return []
    t0, t1 = knots[p], knots[n + 1]
    if not (t1 > t0):
        return []
    # 采样密度：按控制点数自适应，保证字形细节；上限防止超大文件
    count = max(96, min(n * 10, 1500))
    pts = []
    for i in range(count + 1):
        u = t0 + (t1 - t0) * i / float(count)
        try:
            pts.append(_deboor_point(poles, knots, order, u))
        except Exception:
            continue
    if len(pts) >= 2:
        log("exact spline sampled: poles=%d order=%d knots=%d u=[%.6f,%.6f] pts=%d"
            % (len(poles), order, len(knots), t0, t1, len(pts)))
    return pts


def sample_curve(uf, curve, count=64):
    """返回点列表 [(x,y,z), ...] 和是否闭合。

    关键：NX 文本生成的曲线是样条，Get3DPoles() 是控制极点、不在曲线上，
    直接送给文泰会得到变形的错误轮廓。这里优先用极点+节点精确求值曲线点。
    """
    tag = curve.Tag
    pts = []
    closed = False
    ctype = curve.GetType() if hasattr(curve, "GetType") else "?"
    log("sample_curve type=%s class=%s" % (ctype, type(curve)))

    # —— 一次性诊断：把曲线对象的可用方法记录下来 ——
    if not getattr(sample_curve, "_diag", False):
        sample_curve._diag = True
        try:
            allm = dir(curve)
            hit = [m for m in allm if any(k in m.lower() for k in
                   ("point", "pole", "locat", "sample", "eval", "param", "geom", "knot", "closed"))]
            log("DIAG curve methods: " + ", ".join(hit))
        except Exception as e:
            log("DIAG curve dir failed: %s" % e)
        try:
            um = [m for m in dir(uf.Curve) if any(k in m.lower() for k in
                  ("ask", "eval", "param", "point"))]
            log("DIAG uf.Curve methods: " + ", ".join(um))
        except Exception as e:
            log("DIAG uf.Curve dir failed: %s" % e)
        try:
            mm = [m for m in dir(uf.Modl) if "curve" in m.lower() and ("param" in m.lower() or "ask" in m.lower())]
            log("DIAG uf.Modl methods: " + ", ".join(mm))
        except Exception as e:
            log("DIAG uf.Modl dir failed: %s" % e)

    # 1) 样条精确求解：极点/节点 -> 曲线上的真实点（不是控制极点）
    try:
        if hasattr(curve, "GetPoles") and hasattr(curve, "GetKnots"):
            pts = _sample_spline_exact(curve)
            if pts:
                log("sampled via exact spline evaluation: %d" % len(pts))
    except Exception as e:
        log("exact spline sampling failed: %s" % e)

    # 2) 非样条类型/兜底：遍历零参取点方法
    probe_meths = [m for m in dir(curve) if any(k in m.lower() for k in
                   ("definingpoint", "get3dpole", "getpole", "getpoints", "getlocations", "getgeometry"))]
    for meth in probe_meths:
        if pts:
            break
        try:
            raw = getattr(curve, meth)()
            cand = _norm_pts(raw)
            log("PROBE %s -> rawtype=%s pts=%d" % (meth, type(raw).__name__, len(cand)))
            if len(cand) >= 2:
                pts = cand
                log("sampled via %s (fallback): %d" % (meth, len(pts)))
        except Exception as e:
            log("PROBE %s failed: %s" % (meth, e))

    # 3) Polyline.GetPoints()（无参）
    if not pts:
        try:
            cand = _norm_pts(curve.GetPoints())
            if len(cand) >= 2:
                pts = cand
                log("sampled via Polyline.GetPoints(): %d" % len(pts))
        except Exception as e:
            log("GetPoints() failed: %s" % e)

    # 4) UF 参数域采样：先取参数范围，再 evaluate
    if not pts:
        try:
            lo = hi = None
            # 参数范围可能在 uf.Curve 或 uf.Modl 上
            for obj, pm in [(uf.Curve, "ask_curve_parms"), (uf.Modl, "ask_curve_parms"),
                            (uf.Curve, "AskCurveParms"), (uf.Modl, "ask_parms")]:
                if lo is not None:
                    break
                if hasattr(obj, pm):
                    try:
                        r = getattr(obj, pm)(tag)
                        nums = [float(v) for v in (_flatten(r)) if isinstance(v, (int, float))]
                        log("parms %s.%s -> %s" % (type(obj).__name__, pm, nums[:6]))
                        if len(nums) >= 2:
                            lo, hi = nums[0], nums[-1]
                    except Exception as e:
                        log("%s.%s failed: %s" % (type(obj).__name__, pm, e))
            if lo is None:
                lo, hi = 0.0, 1.0
            log("param range = %s .. %s" % (lo, hi))
            for em in ("evaluate_curve", "EvaluateCurve"):
                if hasattr(uf.Curve, em):
                    got = []
                    for i in range(count):
                        param = lo + (hi - lo) * i / float(count - 1)
                        try:
                            r = getattr(uf.Curve, em)(tag, param, 0)
                            coords = _flatten(r)
                            nums = [float(v) for v in coords if isinstance(v, (int, float))]
                            if len(nums) >= 3:
                                got.append((nums[0], nums[1], nums[2]))
                            elif i == 0:
                                log("eval sample raw: %s" % (str(r)[:200],))
                        except Exception as e:
                            if i == 0:
                                log("eval %s failed: %s" % (em, e))
                    if len(got) >= 2:
                        pts = got
                        log("sampled via UF.%s: %d" % (em, len(pts)))
                        break
        except Exception as e:
            log("UF evaluate sampling failed: %s" % e)

    # 4) 直线端点兜底
    if not pts:
        try:
            a = as_xyz(curve.StartPoint); b = as_xyz(curve.EndPoint)
            if a and b:
                pts = [a, b]
                log("sampled line endpoints")
        except Exception:
            pass

    # 闭合判断：优先 NXOpen 属性，其次 UF，最后首尾点重合
    try:
        if hasattr(curve, "Closed"):
            closed = bool(curve.Closed)
        elif hasattr(uf.Curve, "ask_curve_closed"):
            closed = bool(uf.Curve.ask_curve_closed(tag))
    except Exception:
        closed = False
    if not closed and len(pts) > 2:
        a, b = pts[0], pts[-1]
        closed = abs(a[0]-b[0]) < 1e-6 and abs(a[1]-b[1]) < 1e-6
    if closed and len(pts) > 2:
        a, b = pts[0], pts[-1]
        if abs(a[0]-b[0]) > 1e-9 or abs(a[1]-b[1]) > 1e-9:
            pts.append(a)
    return pts, closed


def _flatten(x):
    """把嵌套的 tuple/list 摊平成一维列表。"""
    out = []
    if isinstance(x, (tuple, list)):
        for v in x:
            out.extend(_flatten(v))
    else:
        out.append(x)
    return out


def write_dxf_r12(path, polylines):
    lines = []
    def add(code, value):
        lines.append(str(code)); lines.append(str(value))
    add(0, "SECTION"); add(2, "HEADER")
    add(9, "$ACADVER"); add(1, "AC1009")
    add(0, "ENDSEC")
    add(0, "SECTION"); add(2, "ENTITIES")
    for pts, closed in polylines:
        if len(pts) < 2:
            continue
        add(0, "POLYLINE"); add(8, "0"); add(66, 1); add(70, 1 if closed else 0)
        for p in pts:
            # 内核(flo-mat/jspoly)输出二维点[x,y]，旧桥接输出三维点[x,y,z]。
            # 缺 z 时按 0 处理，与建线路径保持一致，避免解包报错导致结果无法落盘。
            x = float(p[0]); y = float(p[1])
            z = float(p[2]) if len(p) > 2 else 0.0
            add(0, "VERTEX"); add(8, "0")
            add(10, "%.9f" % x); add(20, "%.9f" % y); add(30, "%.9f" % z)
        add(0, "SEQEND"); add(8, "0")
    add(0, "ENDSEC"); add(0, "EOF")
    with open(path, "w", encoding="ascii", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    log("wrote DXF %s (%d polylines)" % (path, len(polylines)))


def read_dxf_polylines(path):
    tokens = []
    with open(path, "r", encoding="latin-1", errors="replace") as f:
        raw = [ln.strip() for ln in f]
    for i in range(0, len(raw)-1, 2):
        try:
            tokens.append((int(raw[i]), raw[i+1]))
        except Exception:
            pass
    result = []
    cur = None
    i = 0
    while i < len(tokens):
        code, val = tokens[i]
        if code == 0 and val == "POLYLINE":
            cur = []
            closed = False
            j = i + 1
            while j < len(tokens) and not (tokens[j][0] == 0 and tokens[j][1] in ("SEQEND", "POLYLINE", "ENDSEC", "EOF")):
                if tokens[j][0] == 70:
                    try: closed = int(float(tokens[j][1])) & 1 != 0
                    except Exception: pass
                j += 1
            # 逐 VERTEX 取 10/20
            k = i + 1
            while k < len(tokens) and not (tokens[k][0] == 0 and tokens[k][1] in ("SEQEND", "POLYLINE", "ENDSEC", "EOF")):
                if tokens[k][0] == 0 and tokens[k][1] == "VERTEX":
                    x = y = z = 0.0
                    m = k + 1
                    while m < len(tokens) and not (tokens[m][0] == 0):
                        if tokens[m][0] == 10:
                            try: x = float(tokens[m][1])
                            except Exception: pass
                        elif tokens[m][0] == 20:
                            try: y = float(tokens[m][1])
                            except Exception: pass
                        elif tokens[m][0] == 30:
                            try: z = float(tokens[m][1])
                            except Exception: pass
                        m += 1
                    cur.append((x, y, z))
                    k = m
                else:
                    k += 1
            if len(cur) >= 2:
                result.append((cur, closed))
            i = j
        i += 1
    return result


def _dist2(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2


def clean_endpoint_slash(out_polys, src_polys):
    """去掉文泰单线结果里部分字符首尾的“贴边斜线”。

    现象（与笔画直/斜、有无内孔无关）：单线主段位于笔画正中（距轮廓约
    等于笔画半宽），但个别线段的首端或末端会突然斜连到轮廓边界上，
    距轮廓骤降到接近 0。这类点不是有效刻字笔画，需删除。
    判据只看几何：端点距轮廓远小于本线中位半宽、且该段跳跃明显大于
    正常步长。用相对阈值，避免误伤不同粗细/不同走向的笔画。
    """
    # 把所有原始轮廓点摊平，用于求“到最近轮廓点距离”
    src_pts = [p for pts, closed in src_polys for p in pts]
    if not src_pts:
        return out_polys, 0

    def min_dist_sq(p):
        best = 1e18
        for q in src_pts:
            ds = _dist2(p, q)
            if ds < best:
                best = ds
        return best

    cleaned = []
    n_removed = 0
    for pts, closed in out_polys:
        q = list(pts)
        # 1) 去连续重复点
        ded = [q[0]]
        for p in q[1:]:
            if _dist2(p, ded[-1]) > 1e-12:
                ded.append(p)
        q = ded
        if len(q) >= 4 and not closed:
            dists = [min_dist_sq(p) ** 0.5 for p in q]
            sd = sorted(dists)
            med_d = sd[len(sd) // 2]          # 笔画半宽中位数
            gaps = [_dist2(q[j], q[j + 1]) ** 0.5 for j in range(len(q) - 1)]
            sg = sorted(gaps)
            med_g = sg[len(sg) // 2]          # 正常步长中位数
            # 末端：贴边(<0.55*半宽) 且 跳跃(>1.5*步长) -> 斜线
            while len(q) >= 4 and dists[-1] < 0.55 * med_d and gaps[-1] > 1.5 * med_g:
                q = q[:-1]; dists = dists[:-1]; gaps = gaps[:-1]; n_removed += 1
            # 首端
            while len(q) >= 4 and dists[0] < 0.55 * med_d and gaps[0] > 1.5 * med_g:
                q = q[1:]; dists = dists[1:]; gaps = gaps[1:]; n_removed += 1
        if len(q) >= 2:
            cleaned.append((q, closed))
    return cleaned, n_removed


def simplify_points(pts, tol=0.01):
    """保形抽稀(Ramer-Douglas-Peucker)：在 tol 误差内删掉共线/近似共线点。

    字形完全不变(0.01mm 远小于刻字精度)，但能把点数降到约 1/4,
    大幅减少 NX 需要创建/重绘的智能点对象,避免大批对象触发图形系统硬崩溃。
    """
    if len(pts) <= 3:
        return list(pts)

    def _perp(p, a, b):
        dx = b[0] - a[0]; dy = b[1] - a[1]
        dz = (b[2] - a[2]) if len(a) > 2 and len(b) > 2 else 0.0
        seg2 = dx * dx + dy * dy + dz * dz
        if seg2 < 1e-12:
            return ((p[0]-a[0])**2 + (p[1]-a[1])**2) ** 0.5
        t = ((p[0]-a[0])*dx + (p[1]-a[1])*dy + ((p[2]-a[2])*dz if len(p) > 2 else 0.0)) / seg2
        if t < 0: t = 0.0
        elif t > 1: t = 1.0
        cx, cy = a[0] + t*dx, a[1] + t*dy
        cz = a[2] + t*dz if len(a) > 2 else 0.0
        return ((p[0]-cx)**2 + (p[1]-cy)**2 + ((p[2]-cz)**2 if len(p) > 2 else 0.0)) ** 0.5

    keep = [False] * len(pts)
    keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    while stack:
        i0, i1 = stack.pop()
        if i1 <= i0 + 1:
            continue
        dmax, idx = -1.0, -1
        for k in range(i0 + 1, i1):
            d = _perp(pts[k], pts[i0], pts[i1])
            if d > dmax:
                dmax, idx = d, k
        if dmax > tol and idx > 0:
            keep[idx] = True
            stack.append((i0, idx))
            stack.append((idx, i1))
    return [p for p, kp in zip(pts, keep) if kp]


def run_jd_exact(polys):
    """调用精雕同源内核：线段 Voronoi 中轴 (jspoly/pyvoronoi)。

    与 FacetFacetInt 的距离面求交同源，不做栅格化/骨架化，
    运行期不依赖文泰/精雕 (仅通用 Node 运行时 + 开源几何库)。
    """
    if ENGINE_DIR not in sys.path:
        sys.path.insert(0, ENGINE_DIR)
    # NX 是常驻进程：改过内核源码后若不强制 reload，sys.modules 里的旧模块
    # 会一直生效（这正是"截图乱线=上午旧 GSP4 引擎"的根因之一）。每次运行
    # 都清掉内核模块缓存并从磁盘重新加载，确保 2512 跑到的永远是最新代码。
    import importlib
    for _m in ("jd_mat", "jd_medial", "jd_pipeline", "jd_exact",
               "jd_facet_engine", "jd_centerline_engine"):
        sys.modules.pop(_m, None)
    stats = {}
    # 主引擎：flo-mat 曲线中轴 (MAT/SAT)。节点 A 上 A-Z 完整、居中、圆顺，
    # 与文泰金样高度一致；jspoly 折线中轴会误剪真实笔画(截图乱线)，故降级为回退。
    try:
        import jd_mat
        jd_mat = importlib.reload(jd_mat)
        out = jd_mat.extract_centerlines(polys, stats)
        if not out:
            raise RuntimeError("jd_mat returned empty: %s" % stats.get("mat_error"))
        log("JD_MAT engine=%s stats: %s" % (stats.get("engine"), stats))
    except Exception as e:
        log("JD_MAT failed (%s), fallback jd_medial(jspoly)" % e)
        try:
            import jd_medial
            jd_medial = importlib.reload(jd_medial)
            out = jd_medial.extract_centerlines(polys, stats)
            log("JD_MEDIAL engine=%s stats: %s" % (stats.get("engine"), stats))
        except Exception as e2:
            log("JD_MEDIAL failed, fallback jd_pipeline: %s" % e2)
            import jd_pipeline
            jd_pipeline = importlib.reload(jd_pipeline)
            out = jd_pipeline.extract_centerlines(polys, stats)
    # 保留最后一次结果，便于和输入/标准答案离线比对
    try:
        write_dxf_r12(os.path.join(PLUGIN_DIR, "last_output.dxf"), out)
    except Exception as e:
        log("save JD_EXACT debug dxf failed: %s" % e)
    return out


def get_curves(session, workPart):
    """优先取当前选择，否则取工作部件全部曲线。"""
    curves = []
    try:
        # NX 2512: ui.SelectionManager returns NXOpen.Selection; the correct
        # API is GetNumSelectedObjects()/GetSelectedTaggedObject(i).
        # GetSelectedObjects() does NOT exist in 2512 (used to silently fail,
        # so the "current selection" branch never worked and always fell back
        # to all curves in the part).
        ui = NXOpen.UI.GetUI()
        mgr = ui.SelectionManager
        nsel = 0
        try:
            nsel = mgr.GetNumSelectedObjects()
        except Exception:
            # older NX fallback
            sel_list = mgr.GetSelectedObjects()
            for o in sel_list:
                try:
                    c = NXOpen.Curve(o.Tag)
                    curves.append(c)
                except Exception:
                    pass
            log("selected objects (legacy): %d -> curves %d" % (len(sel_list), len(curves)))
        if nsel:
            for i in range(nsel):
                try:
                    o = mgr.GetSelectedTaggedObject(i)
                    c = NXOpen.Curve(o.Tag)
                    curves.append(c)
                except Exception:
                    pass
            log("selected objects: %d -> curves %d" % (nsel, len(curves)))
    except Exception as e:
        log("GetSelectedTaggedObject failed: %s" % e)
    if not curves:
        try:
            for c in workPart.Curves:
                curves.append(c)
        except Exception as e:
            log("workPart.Curves failed: %s" % e)
    # 去重
    seen = set(); uniq = []
    for c in curves:
        if c.Tag not in seen:
            seen.add(c.Tag); uniq.append(c)
    return uniq


def group_polys(polys):
    """按 x 范围把轮廓分成字符组。

    文泰的 GetSinglePath 只能处理同一个字符的内外轮廓；如果把一个字符串里
    多个字符的轮廓一起送进去，它会跨字符错误配对，生成飞线。这里按 x 区间
    是否重叠来切分（NX 文本一行排列，字符间 x 不重叠，内孔与外轮廓 x 重叠）。
    """
    items = []
    for idx, (pts, closed) in enumerate(polys):
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        if not xs:
            continue
        items.append({"idx": idx, "pts": pts, "closed": closed,
                      "x0": min(xs), "x1": max(xs), "y0": min(ys), "y1": max(ys)})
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


def main():
    import datetime
    log("===== 脚本被触发 %s =====" % datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    log("ENGINE_VERSION=%s ENGINE_MODE=%s" % (ENGINE_VERSION, ENGINE_MODE))
    try:
        if ENGINE_MODE == "JD_EXACT":
            if not os.path.isfile(os.path.join(ENGINE_DIR, "jd_mat.py")):
                status("错误：找不到 flo-mat 中轴内核 " + os.path.join(ENGINE_DIR, "jd_mat.py"))
                return
        elif not os.path.isfile(BRIDGE):
            status("错误：找不到桥接程序 " + BRIDGE)
            return
        session = NXOpen.Session.GetSession()
        # 设一个撤销标记：若结果不满意，用户一次 Ctrl+Z 即可撤掉本次生成的全部线
        try:
            session.SetUndoMark(NXOpen.Session.MarkVisibility.Invisible, "精雕中心线生成")
        except Exception:
            pass
        workPart = session.Parts.Work
        if workPart is None:
            status("错误：没有工作部件")
            return
        # 清场：删除上一次本插件生成的 Polyline 及其定义 Point。
        # 只删 Polyline 会留下孤儿 Point；多次运行后累积到几千个就会触发
        # NX "Unknown Hard Error"。tags 文件里的顺序即删除顺序：先线后点。
        _tag_file = os.path.join(PLUGIN_DIR, "last_generated_tags.txt")
        _cleared = 0
        try:
            if os.path.isfile(_tag_file):
                for _ln in open(_tag_file, encoding="ascii").read().split():
                    try:
                        _obj = workPart.FindObject(int(_ln))
                        if _obj is not None:
                            NXOpen.ObjectManager.GetManager().DeleteObject(_obj)
                            _cleared += 1
                    except Exception:
                        pass
            open(_tag_file, "w", encoding="ascii").write("")
        except Exception as e:
            log("clear previous objects failed: %s" % e)
        if _cleared:
            log("cleared %d previous generated objects (polylines+points)" % _cleared)
        # 诊断：工作部件 vs 当前显示部件。若两者不同，新建对象会建在工作部件里，
        # 而用户屏幕上看到的是显示部件 -> 表现为"啥也没有"。
        try:
            _wn = workPart.Name
        except Exception:
            _wn = "?"
        try:
            _disp = session.Parts.Display
            _dn = _disp.Name if _disp is not None else "None"
        except Exception as _e:
            _disp, _dn = None, "err:%s" % _e
        log("PARTS work=%s display=%s same=%s" % (_wn, _dn, workPart is _disp))
        uf = NXOpen.UF.UFSession.GetUFSession()
        curves = get_curves(session, workPart)
        if not curves:
            status("请先选择文字轮廓曲线（或直接运行以处理全部曲线）")
            return
        # 记录原始轮廓所在图层（该图层一定可见，因为用户正看着这些轮廓）。
        # 新建对象默认可能被放到隐藏的工作层 -> 表现为"啥也没有"，需移到同一层。
        src_layer = 1
        try:
            src_layer = int(curves[0].Layer)
        except Exception:
            pass
        try:
            log("SRC layer=%d blanked=%s vis=%s" % (
                src_layer,
                getattr(curves[0], "IsBlanked", "?"),
                getattr(curves[0], "Visibility", "?")))
        except Exception:
            log("SRC layer=%d" % src_layer)
        status("已获取 %d 条曲线，正在导出..." % len(curves))
        polys = []
        open_strokes = []
        open_skipped = 0
        for c in curves:
            pts, closed = sample_curve(uf, c)
            if not pts or len(pts) < 2:
                continue
            # 只有闭合轮廓参与中轴分组。开放线段不进内核（避免上次单线/辅助线
            # 横跨多个字母），但先收集起来——汉字笔画可能是开放曲线，v3.23b
            # 由 jd_open_recovery 按尺度判据把它们补成单线（只增不删）。
            if not closed:
                open_strokes.append((pts, False))
                open_skipped += 1
                continue
            polys.append((pts, True))
        log("SAMPLE closed=%d open_skipped=%d" % (len(polys), open_skipped))
        if not polys:
            status("错误：没有采样到闭合轮廓（开放线段不能作为字轮廓）")
            return
        tmp = tempfile.mkdtemp(prefix="wtsingle_")
        din = os.path.join(tmp, "in.dxf")
        dout = os.path.join(tmp, "out.dxf")
        write_dxf_r12(din, polys)
        import shutil
        try:
            shutil.copyfile(din, os.path.join(PLUGIN_DIR, "last_input.dxf"))
            # 每次运行保留带时间戳的输入快照，便于精确复现任一历史结果
            import datetime as _dt
            _snap_dir = os.path.join(PLUGIN_DIR, "input_snapshots")
            if not os.path.isdir(_snap_dir):
                os.makedirs(_snap_dir)
            _ts = _dt.datetime.now().strftime("%Y%m%d_%H%M%S")
            shutil.copyfile(din, os.path.join(_snap_dir, "input_%s.dxf" % _ts))
        except Exception:
            pass

        if ENGINE_MODE == "JD_EXACT":
            status("已获取 %d 条曲线，正在用精雕内核抽中心线..." % len(curves))
            out_polys = run_jd_exact(polys)
            if not out_polys:
                status("错误：精雕内核未产生中心线结果（检查输入是否为封闭双线轮廓）")
                return
        else:
            # 旧路径保留但不作为默认运行时依赖：文泰 GSP4 全轮廓入口。
            MIN_WIDTH = 0.01
            cmd = [BRIDGE, din, dout, str(MIN_WIDTH)]
            log("run (GSP4 全轮廓): %s" % " ".join(cmd))
            try:
                cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=180)
            except Exception as e:
                status("错误：桥接调用失败 %s" % e)
                return
            log("bridge stdout: %s" % cp.stdout.decode("mbcs", "replace"))
            log("bridge stderr: %s" % cp.stderr.decode("mbcs", "replace"))
            if cp.returncode != 0 or not os.path.isfile(dout):
                status("错误：桥接失败，详见 %s" % LOG)
                return
            try:
                shutil.copyfile(dout, os.path.join(PLUGIN_DIR, "last_output.dxf"))
            except Exception:
                pass
            out_polys = read_dxf_polylines(dout)
            if not out_polys:
                status("错误：内核未产生单线结果（检查输入是否为封闭双线轮廓）")
                return

        # v3.23b: 补回"本身是开放曲线"的笔画。
        # 上面采样时把所有开放曲线收集到 open_strokes 但没进中轴内核。
        # 汉字字体/导入矢量常把部分笔画做成开放曲线，导致这些笔画"抽不到线"。
        # jd_open_recovery 按字高归一尺度判据，只补"确实是缺失笔画"的开放
        # 曲线（排除辅助线/上次的单线/噪点），只增不删，不动内核任何结果。
        if open_strokes and out_polys:
            try:
                import jd_open_recovery
                import importlib as _il
                jd_open_recovery = _il.reload(jd_open_recovery)
                recovered = jd_open_recovery.recover_open_strokes(
                    open_strokes, out_polys, log)
                if recovered:
                    out_polys = list(out_polys) + recovered
                    log("OPEN_RECOVERY: 补回 %d 条开放笔画单线" % len(recovered))
            except Exception as _ore:
                log("OPEN_RECOVERY 失败(不影响原结果): %s" % _ore)

        # 内核输出即最终输出：不做自创清理、不做端点斜线删除、不做额外拟合。
        after = sum(len(p) for p, c in out_polys)
        simp_polys = out_polys
        log("ENGINE=%s: %d polylines / %d points, no custom cleanup" % (
            ENGINE_MODE, len(out_polys), after))
        # 建对象方式（方案A，2026-12-14 实测通过）：
        #   一条链 = 一个 Polyline 对象，建成后 SetVisibility(Visible)，
        #   明确「不」调用 RedisplayObject —— 后者遍历所有视图刷新，是 v3.14 崩溃元凶。
        #   实测：大C 353点建成1个对象、可见、整条可拾取、NX 不崩。
        #   效果：C 选1次、B 选3次（和 2512 原生单线一致），解决"拾取碎"。
        #   BUILD_MODE="line" 可一行切回逐段直线（应急回退）。
        BUILD_MODE = "polyline"
        nline = 0          # 生成的对象数（polyline 模式 = 链数）
        nseg = 0           # 底层线段总数（仅统计）
        # made 记录本次创建的所有对象 tag。
        # polyline 模式下必须把"定义 Point"也记录进去：它们和 Polyline 一样是
        # 独立的 NX 智能对象，只删 Polyline 会让 Point 孤立累积；多次运行后
        # 这些孤儿 Point 会拖垮 NX 显示/撤销栈，表现为 "Unknown Hard Error"。
        # 清理顺序由写入顺序保证：先 Polyline，再它的定义 Point。
        made = []
        bbox = [1e18, 1e18, -1e18, -1e18]
        if BUILD_MODE == "polyline":
            log("BUILD=polyline: 一条链建一个 Polyline 对象（SetVisibility，无 RedisplayObject）")
            # 抽稀定义点：Polyline 的每个定义点都是一个独立 Point 智能对象。
            # 全文 ~16000 点会拖垮 NX 收尾（小样本 900 点不崩）。
            # v3.23改良(借鉴开源"阈值按局部尺度归一"思想)：抽稀容差从绝对
            # 0.05mm 改为按字高归一 = 0.005×字高。原 0.05mm 是按 10mm 字高
            # (恰好 0.5%)标定的绝对值；换字高后会失真——1mm 小字按 5% 过度
            # 简化(笔画变形)，100mm 大字按 0.05% 抽不干净(点数膨胀拖慢 NX)。
            # 归一后：10mm 字高 tol 仍=0.05mm(与已验证行为完全一致，零回归)，
            # 1mm→0.005mm 保住小字笔画，100mm→0.5mm 保持点数恒定。
            # 字高从内核输出的所有链点 y 跨度取得，与引擎内部按字高归一的判据一致。
            _ys = [float(pt[1]) for poly, _cl in simp_polys for pt in poly]
            _gh = (max(_ys) - min(_ys)) if _ys else 10.0
            if _gh <= 1e-9:
                _gh = 10.0
            DECIM_TOL = max(0.002, 0.005 * _gh)
            log("DECIM_TOL=%.4f mm (字高=%.3f mm, 按 0.5%% 归一)" % (DECIM_TOL, _gh))
            npts_before = sum(len(p) for p, c in simp_polys)
            for ci, (pts, closed) in enumerate(simp_polys):
                if len(pts) < 2:
                    continue
                seq = simplify_points(list(pts), DECIM_TOL)
                if closed and len(seq) > 2:
                    a, b = seq[0], seq[-1]
                    if (abs(a[0]-b[0]) + abs(a[1]-b[1])) > 1e-9:
                        seq.append(a)
                for p in seq:
                    bbox[0] = min(bbox[0], float(p[0])); bbox[1] = min(bbox[1], float(p[1]))
                    bbox[2] = max(bbox[2], float(p[0])); bbox[3] = max(bbox[3], float(p[1]))
                nseg += len(seq) - 1
                # 建定义点（Polyline 依赖它们；删掉会让 Polyline 失效）
                nps = []
                ok = True
                for p in seq:
                    try:
                        px = float(p[0])
                        py = float(p[1])
                        pz = float(p[2]) if len(p) > 2 else 0.0
                        nps.append(workPart.Points.CreatePoint(NXOpen.Point3d(px, py, pz)))
                    except Exception as e:
                        log("create point failed chain %d: %s" % (ci, e))
                        ok = False
                        break
                pl = None
                if ok and len(nps) >= 2:
                    try:
                        pl = workPart.Polylines.CreateThroughPoints(
                            NXOpen.SmartObject.UpdateOption.WithinModeling,
                            nps, bool(closed))
                        # 只设可见，坚决不调用 RedisplayObject（崩溃元凶）
                        try:
                            pl.SetVisibility(NXOpen.SmartObject.VisibilityOption.Visible)
                        except Exception:
                            try:
                                pl.Visibility = True
                            except Exception:
                                pass
                        nline += 1
                    except Exception as e:
                        log("CreateThroughPoints failed chain %d (%d pts): %s" % (ci, len(seq), e))
                # 关键修复：Polyline 和它创建的每一个 Point 都要登记到清理清单。
                # 写入顺序 = 删除顺序：先删线，再删点，避免出现孤儿 Point。
                # 即使 CreateThroughPoints 失败，已经建出来的 Point 也必须登记。
                if pl is not None:
                    made.append(pl)
                if nps:
                    made.extend(nps)
            npts_after = sum(len(simplify_points(list(p), DECIM_TOL)) for p, c in simp_polys)
            log("DECIM points %d->%d (tol=%.2f)" % (npts_before, npts_after, DECIM_TOL))
            log("NEWOBJ polylines=%d (segments=%d) bbox=(%.3f,%.3f)-(%.3f,%.3f)" % (
                nline, nseg, bbox[0], bbox[1], bbox[2], bbox[3]))
        else:
            log("BUILD=line: 逐段直线（应急回退模式）")
            for pts, closed in simp_polys:
                if len(pts) < 2:
                    continue
                seq = list(pts)
                if closed and len(seq) > 2:
                    a, b = seq[0], seq[-1]
                    if (abs(a[0]-b[0]) + abs(a[1]-b[1])) > 1e-9:
                        seq.append(a)
                for p in seq:
                    bbox[0] = min(bbox[0], float(p[0])); bbox[1] = min(bbox[1], float(p[1]))
                    bbox[2] = max(bbox[2], float(p[0])); bbox[3] = max(bbox[3], float(p[1]))
                for i in range(len(seq) - 1):
                    p0, p1 = seq[i], seq[i + 1]
                    try:
                        z0 = float(p0[2]) if len(p0) > 2 else 0.0
                        z1 = float(p1[2]) if len(p1) > 2 else 0.0
                        ln = workPart.Curves.CreateLine(
                            NXOpen.Point3d(float(p0[0]), float(p0[1]), z0),
                            NXOpen.Point3d(float(p1[0]), float(p1[1]), z1))
                        made.append(ln)
                        nline += 1
                    except Exception as e:
                        log("CreateLine failed seg %d: %s" % (i, e))
            log("NEWOBJ lines=%d bbox=(%.3f,%.3f)-(%.3f,%.3f)" % (
                nline, bbox[0], bbox[1], bbox[2], bbox[3]))
        # 记录本次生成的所有对象 tag（Polyline + 定义 Point），供下次运行前清场
        try:
            _tags = [_ln.Tag for _ln in made if _ln is not None]
            open(_tag_file, "w", encoding="ascii").write(" ".join(str(t) for t in _tags))
            log("TRACK cleanup tags=%d (objects=%d, polylines=%d, points=%d)" % (
                len(_tags), len(_tags), nline, max(0, len(_tags) - nline)))
        except Exception as e:
            log("save generated tags failed: %s" % e)
        status("完成：生成 %d 段单线" % nline)
        log("DONE segments=%d (source lines=%d)" % (nline, len(out_polys)))
    except Exception:
        log(traceback.format_exc())
        status("运行出错，详见 " + LOG)


# NX 菜单脚本执行时 __name__ 不一定等于 "__main__"，这里无条件调用
main()
