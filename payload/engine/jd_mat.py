# -*- coding: utf-8 -*-
"""曲线中轴内核：flo-mat MAT/SAT (Bezier medial/scale axis)。

为什么替换 jspoly：
  jspoly 走"折线 Voronoi + beta=arc/chord 剪枝"，在节点 A 上把真实笔画
  当成尖刺剪断（B/C/H/I/K/L/M/N/X 大量缺笔）——就是用户截图那种乱线。
  flo-mat 用拓扑保持的 Scale Axis Transform 剪枝：SAT 恒为 MAT 子集，
  只在局部尺度显著的分支上保留，不会误剪真实笔画。同样节点 A 输入，
  flo-mat 的 A-Z 完整、居中、圆顺，与文泰金样高度一致。

依赖：本地打包的 flo-mat 5.0.7（MIT，engine/assets/package/node），
      纯 JS/Node，无需文泰/精雕 DLL，无需栅格化、无需骨架化、无黑盒拟合。
      已删除 source map / demo / docs，仅保留运行必需的 15MB。

算法链（与精雕 FacetFacetInt 距离面求交同源）：
  闭合轮廓环(可含内孔) -> Bezier loops -> MAT (中轴变换)
  -> SAT (尺度轴，按局部尺度剪枝，拓扑保持) -> 二次 Bezier 中轴曲线
  -> 采样 -> 按度连链 -> 单线路径。
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

_ASSETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets")
_RUNNER = os.path.join(_ASSETS, "mat_runner.js")
_NODE_ENTRY = os.path.join(_ASSETS, "package", "node", "index.js")

SAT_SCALE = 1.3       # SAT 剪枝尺度（flo-mat 默认 1.3，Marrow 同款）
SAMPLES = 16          # 每条 Bezier 中轴曲线的采样点数


def _find_node():
    # 免安装优先：随包 engine/bin/node.exe，换电脑无需装 Node
    import shutil
    bundled = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin", "node.exe")
    if os.path.isfile(bundled):
        return bundled
    exe = shutil.which("node")
    if exe:
        return exe
    home = os.path.expanduser("~")
    for base in (os.path.join(home, ".workbuddy", "binaries", "node", "versions"),
                 os.environ.get("LOCALAPPDATA", "")):
        if not os.path.isdir(base):
            continue
        for root, dirs, files in os.walk(base):
            if "node.exe" in files:
                return os.path.join(root, "node.exe")
    return None


def extract_centerlines(polys, debug=None):
    """输入 [(points, closed), ...]，输出 [(centerline_points, closed), ...]。

    按外框/内孔分组后逐字形求 MAT/SAT 中轴。运行期只依赖本地 Node +
    flo-mat 离线包，不依赖文泰/精雕运行时。
    """
    if debug is None:
        debug = {}
    # 复用 jd_medial 的轮廓分组（ shapely 包含关系，外框 + 内孔 ）
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    try:
        import jd_medial
    except Exception as exc:
        debug["mat_error"] = "import jd_medial: %s" % exc
        return None
    # 第二道保护：即使调用方误传了开放线段，也不允许它参与字形分组。
    closed_polys = [(pts, True) for pts, cl in polys
                    if cl and pts and len(pts) >= 3]
    debug["closed_input"] = len(closed_polys)
    debug["open_skipped"] = len(polys) - len(closed_polys)
    if not closed_polys:
        debug["mat_error"] = "no closed contour"
        return None
    try:
        glyphs = jd_medial.group_glyphs(closed_polys)
    except Exception as exc:
        debug["mat_error"] = "group_glyphs: %s" % exc
        return None

    payload = {
        "sat": SAT_SCALE,
        "samples": SAMPLES,
        "glyphs": [
            {"outer": [list(p) for p in g["outer"]],
             "holes": [[list(p) for p in h] for h in g["holes"]]}
            for g in glyphs
        ],
    }
    node = _find_node()
    if node is None or not os.path.isfile(_RUNNER) or not os.path.isfile(_NODE_ENTRY):
        debug["mat_error"] = "node/runner/entry missing (node=%s runner=%s entry=%s)" % (
            node, os.path.isfile(_RUNNER), os.path.isfile(_NODE_ENTRY))
        return None
    try:
        proc = subprocess.run([node, _RUNNER], input=json.dumps(payload),
                              capture_output=True, text=True, timeout=180)
    except Exception as exc:
        debug["mat_error"] = "subprocess: %s" % exc
        return None
    if proc.returncode != 0:
        debug["mat_error"] = "rc=%d stderr=%s" % (proc.returncode, (proc.stderr or "")[-600:])
        return None
    try:
        data = json.loads(proc.stdout)
    except Exception as exc:
        debug["mat_error"] = "bad json: %s stdout=%s" % (exc, (proc.stdout or "")[:200])
        return None
    debug["runner"] = data.get("runner", "(runner 未报版本=旧内核)")  # v3.13 起 runner 自报版本,用于确认 NX 加载的是新内核
    chains = [ch for ch in data.get("chains", []) if len(ch) >= 2]
    # 诊断: node 跑成功但 chains 为空时, 记录输入规模与 payload 头部, 便于定位 NX 进程差异
    if not chains:
        debug["mat_error"] = "node ok but 0 chains: glyphs=%d closed=%d stdout_len=%d" % (
            len(glyphs), len(closed_polys), len(proc.stdout or ""))
        return None
    out = [(ch, False) for ch in chains]
    debug["glyphs"] = len(glyphs)
    debug["engine"] = "flo-mat"
    debug["medial_paths"] = len(out)
    debug["points"] = sum(len(c) for c in chains)
    return out
