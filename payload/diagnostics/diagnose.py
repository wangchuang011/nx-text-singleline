# -*- coding: utf-8 -*-
"""
文本单线 —— 自包含诊断工具（只依赖本包内的 engine + 随包 Node）

用途：在任意电脑上验证内核是否正常、结果是否偏离金样。不需要安装
      shapely / ezdxf / Node，全部用本包自带的东西。

用法（在本文件所在目录打开命令行）：
  python diagnose.py                      # 用包内自带的输入+金样做全库体检
  python diagnose.py 我的输入.dxf         # 只看这份输入的出线统计
  python diagnose.py 我的输入.dxf 金样.dxf  # 与指定金样逐字比对

它做三件事：
  1) 调包内 engine/jd_mat.py 生成单线（走随包 node + flo-mat）；
  2) 读 DXF（纯 Python，支持 POLYLINE / LWPOLYLINE / LINE）；
  3) 按空间列把字分开，逐字报告 链数 / Hausdorff / 端点离金样 / 连通性。

依赖定位：本脚本假定它在 <插件根>/diagnostics/ 下，engine 在 ../engine。
          若你把本脚本单独拿走，请用 --engine 指定 engine 目录。
"""
from __future__ import annotations
import sys, os, math, json, subprocess, argparse

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------- DXF 读取（纯 Python） ----------------------------
def read_dxf(path):
    """返回 [(points, closed), ...]。支持 R12 POLYLINE + 常见 LWPOLYLINE/LINE。"""
    raw = [ln.strip() for ln in open(path, encoding="latin-1", errors="replace")]
    tok = []
    for i in range(0, len(raw) - 1, 2):
        try:
            tok.append((int(raw[i]), raw[i + 1]))
        except Exception:
            pass
    out, i = [], 0
    while i < len(tok):
        c, v = tok[i]
        if c == 0 and v == "POLYLINE":
            pts, closed, j = [], False, i + 1
            while j < len(tok) and not (tok[j][0] == 0 and tok[j][1] in ("SEQEND", "POLYLINE", "ENDSEC", "EOF")):
                if tok[j][0] == 70:
                    try: closed = int(float(tok[j][1])) & 1 != 0
                    except Exception: pass
                if tok[j][0] == 0 and tok[j][1] == "VERTEX":
                    x = y = 0.0; m = j + 1
                    while m < len(tok) and tok[m][0] != 0:
                        if tok[m][0] == 10:
                            try: x = float(tok[m][1])
                            except Exception: pass
                        elif tok[m][0] == 20:
                            try: y = float(tok[m][1])
                            except Exception: pass
                        m += 1
                    pts.append((x, y)); j = m
                else:
                    j += 1
            if pts: out.append((pts, closed))
            i = j
        elif c == 0 and v == "LWPOLYLINE":
            pts, closed, j = [], False, i + 1
            while j < len(tok) and not (tok[j][0] == 0 and tok[j][1] in ("SEQEND", "LWPOLYLINE", "POLYLINE", "ENDSEC", "EOF")):
                if tok[j][0] == 90:
                    try: closed = int(tok[j][1]) & 1 != 0
                    except Exception: pass
                if tok[j][0] == 10 and j + 1 < len(tok) and tok[j + 1][0] == 20:
                    try: pts.append((float(tok[j][1]), float(tok[j + 1][1])))
                    except Exception: pass
                j += 1
            if len(pts) >= 2: out.append((pts, closed))
            i = j
        elif c == 0 and v == "LINE":
            pts, j = [], i + 1
            while j < len(tok) and not (tok[j][0] == 0):
                if tok[j][0] in (10, 11):
                    try: pts.append(float(tok[j][1]))
                    except Exception: pass
                elif tok[j][0] in (20, 21):
                    try: pts.append(float(tok[j][1]))
                    except Exception: pass
                j += 1
            if len(pts) >= 4: out.append(([(pts[0], pts[2]), (pts[1], pts[3])], False))
            i = j
        else:
            i += 1
    return out


# ---------------------------- 纯几何工具 ----------------------------
def p2seg(px, py, ax, ay, bx, by):
    dx, dy = bx - ax, by - ay
    l2 = dx * dx + dy * dy
    if l2 < 1e-12:
        return math.hypot(px - ax, py - ay)
    t = ((px - ax) * dx + (py - ay) * dy) / l2
    t = max(0.0, min(1.0, t))
    return math.hypot(px - (ax + t * dx), py - (ay + t * dy))


def p2polyline(p, poly):
    best = float("inf")
    for (ax, ay), (bx, by) in zip(poly, poly[1:]):
        d = p2seg(p[0], p[1], ax, ay, bx, by)
        if d < best: best = d
    return best


def coverage(a_chains, b_chains):
    """a 的每个点到 b 最近线的最大距离（单向 Hausdorff，近似）。"""
    segs_b = [(p, q) for ch in b_chains for p, q in zip(ch, ch[1:])]
    if not segs_b:
        return float("inf")
    worst = 0.0
    for ch in a_chains:
        for p in ch:
            best = min(p2seg(p[0], p[1], a[0], a[1], b[0], b[1]) for a, b in segs_b)
            if best > worst: worst = best
    return worst


def chain_len(ch):
    return sum(math.hypot(q[0] - p[0], q[1] - p[1]) for p, q in zip(ch, ch[1:]))


def bbox(chains):
    xs = [p[0] for ch in chains for p in ch]
    ys = [p[1] for ch in chains for p in ch]
    return (min(xs), max(xs), min(ys), max(ys)) if xs else (0, 0, 0, 0)


# ---------------------------- 调内核 ----------------------------
def run_engine(input_dxf, engine_dir):
    engine_dir = os.path.abspath(engine_dir)
    if engine_dir not in sys.path:
        sys.path.insert(0, engine_dir)
    import jd_mat
    polys = [(pts, True) for pts, cl in read_dxf(input_dxf)
             if cl and pts and len(pts) >= 3]
    dbg = {}
    out = jd_mat.extract_centerlines(polys, dbg)
    node = jd_mat._find_node()
    runner = dbg.get("runner", "(旧内核/未报版本)")
    return out, node, runner, dbg


def group_columns(polys, gap=0.3):
    """按 x 区间把闭合轮廓聚成列（近似一个字/图形），返回每列的 bbox。"""
    cols = []
    for pts, cl in polys:
        if not cl or len(pts) < 3: continue
        c = dict(x0=min(p[0] for p in pts), x1=max(p[0] for p in pts),
                 y0=min(p[1] for p in pts), y1=max(p[1] for p in pts))
        cols.append(c)
    cols.sort(key=lambda c: (c["x0"], c["y0"]))
    merged = []
    for c in cols:
        if merged and c["x0"] - merged[-1]["x1"] <= gap:
            m = merged[-1]
            m["x1"] = max(m["x1"], c["x1"]); m["y0"] = min(m["y0"], c["y0"]); m["y1"] = max(m["y1"], c["y1"])
        else:
            merged.append(dict(c))
    return merged


def in_col(chains, c, pad=1.2):
    lo, hi = c["x0"] - pad, c["x1"] + pad
    return [ch for ch in chains if ch and lo <= sum(p[0] for p in ch) / len(ch) <= hi]


def main():
    ap = argparse.ArgumentParser(description="文本单线诊断工具")
    ap.add_argument("input", nargs="?", help="输入轮廓 DXF（默认用包内黑体62字样例）")
    ap.add_argument("gold", nargs="?", help="金样单线 DXF（默认用包内文泰62字金样）")
    ap.add_argument("--engine", help="engine 目录（默认 ../engine，相对本脚本）")
    args = ap.parse_args()

    engine_dir = args.engine or os.path.normpath(os.path.join(HERE, "..", "engine"))
    inp = args.input or os.path.join(HERE, "输入轮廓_黑体62字.dxf")
    gold_path = args.gold or os.path.join(HERE, "金样_文泰62字单线.dxf")

    print("=" * 62)
    print("文本单线 · 诊断报告")
    print("=" * 62)
    print("engine :", engine_dir)
    print("input  :", inp, "(存在)" if os.path.isfile(inp) else "(缺失!)")
    print("gold   :", gold_path, "(存在)" if os.path.isfile(gold_path) else "(缺失/跳过比对)")
    if not os.path.isfile(inp):
        print("[错误] 找不到输入 DXF"); return 2

    out, node, runner, dbg = run_engine(inp, engine_dir)
    if not out:
        print("[失败] 内核未产出单线。debug =", json.dumps(dbg, ensure_ascii=False))
        print("排查：随包 node.exe 是否存在、engine/assets 是否完整。")
        return 1
    chains = [list(ch) for ch, cl in out]
    print("-" * 62)
    print("随包 Node :", node)
    print("内核版本  :", runner)
    print("输出链数  :", len(chains))
    print("输出点数  :", sum(len(c) for c in chains))
    if dbg.get("mat_error"):
        print("内核错误  :", dbg["mat_error"])

    if not os.path.isfile(gold_path):
        return 0

    raw = read_dxf(inp)
    cols = group_columns([(pts, cl) for pts, cl in raw])
    gold = [pts for pts, cl in read_dxf(gold_path) if len(pts) >= 2]
    SEQ = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"

    print("-" * 62)
    print("逐字比对（缺/多 = 单向 Hausdorff，按字高归一；越小越好）")
    print("序号  字   链数  金样  缺/多     端点离金样   判定")
    regress = []
    for i, c in enumerate(cols):
        lab = SEQ[i] if i < len(SEQ) else str(i + 1)
        gh = max(1e-9, c["y1"] - c["y0"])
        gsel = in_col(gold, c)
        sel = in_col(chains, c)
        if not gsel and not sel:
            continue
        miss = coverage(gsel, sel) / gh if sel else float("inf")
        extra = coverage(sel, gsel) / gh if gsel else float("inf")
        # 端点离金样
        emin = float("inf")
        if sel and gsel:
            gpts = [p for ch in gsel for p in (ch[0], ch[-1])]
            for ch in sel:
                for p in (ch[0], ch[-1]):
                    d = min(math.hypot(p[0] - q[0], p[1] - q[1]) for q in gpts) / gh
                    emin = min(emin, d)
        bad = miss > 0.15 or extra > 0.15
        if bad: regress.append(lab)
        print("%3d  %-3s  %3d   %3d   %.3f/%.3f   %s   %s" % (
            i + 1, lab, len(sel), len(gsel), miss, extra,
            ("%.3f" % emin) if emin < 1e8 else "  n/a",
            "<<<偏离" if bad else ""))
    print("-" * 62)
    print("明显偏离的字符：", "、".join(regress) if regress else "无")
    print("说明：Hausdorff 只看距离，发现不了'少线/未相交'。")
    print("      判定少线请再看链数、端点坐标，并在 NX 里目视截图。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
