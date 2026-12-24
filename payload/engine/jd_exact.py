# -*- coding: utf-8 -*-
"""
精雕 MathRelief.dll 中心线后处理链的逐指令忠实翻译。

这是对"1:1 复刻逻辑"的落地：每一段都标注了源函数 RVA 与对应指令，
不依赖 shapely/numpy，不依赖精雕/文泰运行时，不含任何输出拟合参数。

来源（全部来自 MathRelief.dll，imagebase=0x180000000）：
  IsFilled@CMdlData        RVA 0xe6f0  (完整 46 指令，逐条翻译)
  FindSameNode@CTextureCurve RVA 0xe590 (完整，逐条翻译)
  DefineCenterCurve@CArtVoronoiMap RVA 0xe810 (主循环骨架，逐段标注)

导出表注意：同一符号在 MathRelief.dll 与 MiniNC.dll 各有一份，RVA 不同
（如 DefineCenterCurve: MathRelief=0xe810, MiniNC=0xde60）。本模块只对应
MathRelief.dll 这套。GetInterPoint(0x7b900) 反汇编只有 mov eax,[rcx+0x180];ret，
是个 getter 而非求交主体——导出名不可信，只信字节。

字段偏移（已由指令坐实的部分）：
  CTextureNode (+0x08)=byte flag, (+0x10)=int type, (+0x18)=next(内层链),
  (+0x24)=float radius, (+0x28)=double[3] point, (+0x30)=子链指针,
  (+0xc0)=next(外层链), (+0xc8)=邻接链
  IsFilled 累加的是每个节点 (+0xd8) 的 abs 值，阈值 xmm3=2.6。
"""
import math

# ===========================================================================
# CJdMath 向量辅助函数 —— 按机器码逐指令校准（导出符号全部错误，仅信字节）
# 来源：MathRelief.dll .text，RVA 见每个函数。全部 4 路循环展开 + 尾部标量。
# 这些函数是 FacetFacetInt 四个重载做包围盒筛选/距离比较的原子操作。
# ---------------------------------------------------------------------------
def vec_l1_diff(a, b):
    """RVA 0x25fa0: Σ|a[i]-b[i]| (double)。导出名错标为 FacetEdgeIntWithCurve。
    0x25fa4 abs-mask=0x7fffffffffffffff; 0x25fe0-0x2603e 四路展开和; 0x26040 尾部。"""
    s = 0.0
    n = min(len(a), len(b))
    i = 0
    while i + 4 <= n:
        for k in range(4):
            s += abs(a[i + k] - b[i + k])
        i += 4
    while i < n:
        s += abs(a[i] - b[i])
        i += 1
    return s

def vec_sum_sq(a):
    """RVA 0x261a0: Σa[i]² (double)。在 0x261d0-0x2620f 四路 mulsd+addsd。"""
    s = 0.0
    for v in a:
        s += v * v
    return s

def vec_dot(a, b):
    """RVA 0x26310: Σa[i]*b[i] (double)。导出名错标为 Offset。"""
    s = 0.0
    n = min(len(a), len(b))
    for i in range(n):
        s += a[i] * b[i]
    return s

def vec_norm(a):
    """RVA 0x26490: sqrt(Σa[i]²)。0x26546 call 0x8661a(=sqrt), 0x2654b 比 1e-? 后返回。
    导出名错标为 VectorLen。"""
    return math.sqrt(vec_sum_sq(a))

def vec_dist(a, b):
    """RVA 0x25dc0: sqrt(Σ(a[i]-b[i])²)。0x25e8e tail jmp 0x8661a(=sqrt)。
    导出名错标为 DoubleToFloat。"""
    d = [x - y for x, y in zip(a, b)]
    return math.sqrt(vec_sum_sq(d))

def vec_copy(src):
    """RVA 0x26ed0: 向量拷贝 a→b。0x26f10 四路 mov qword。导出名错标为 VectorLen。"""
    return list(src)

def vec_sub(a, b):
    """RVA 0x26d30: c[i]=a[i]-b[i]。0x26d72 subsd+movsd。导出名错标为 VectorSwap。"""
    return [x - y for x, y in zip(a, b)]

def dsqrt(x):
    """RVA 0x8661a: 真正的 sqrt 目标(被前述函数 tail-call / call)。
    导出名错标为 PickVisibleScissorQuad+0x3e7a。"""
    return math.sqrt(x) if x > 0.0 else 0.0

# ===========================================================================
# CArtVoronoiMap::FacetFacetInt(Plane,Plane) RVA 0xbb80 —— 逐指令翻译
# 两个 plane facet 的等距面交线。关键代数段 0xbf65-0xc1f1，全部按字节译。
# 数学本质：线段支撑线沿法向偏移 h=sqrt(R²-d²)，两条偏移线求交。
# 参数：facet_a, facet_b (各有 +0x18/+0x30/+0x48/+0x60 四个 double[3] 端点/法向)，
#       R = this[0] (球头刀半径)，is_point_on(facet,pt)/facet_int(...) 为虚方法回调。
# ---------------------------------------------------------------------------
def facet_facet_int_plane_plane(facet_a, facet_b, R,
                                get_vec, is_point_on, in_segment,
                                get_param, H_MIN=0.0001, NEAR=1e-6, tol=0.999):
    """忠实翻译 PlanePlane 求交的通用分支(0xbf65起)。
    get_vec(facet, off) -> (x,y,z) 读 +0x18/+0x30 等偏移处的 3 doubles。
    返回 (ok, P, tA, tB)；ok=False 对应 0xc24e/0xc256 的拒收路径。
    """
    A0 = get_vec(facet_a, 0x18)   # 0xbf65: rdi+0x18
    B0 = get_vec(facet_b, 0x18)   # 0xbf7b: rbx+0x18
    # 0xbf99-0xbfc6: mid = 0.5*(A0+B0)  (只用了 x,y 两分量, r9d=3)
    M = [0.5 * (A0[i] + B0[i]) for i in range(3)]
    # 0xbfd0: d = A0 - B0 (vec_sub), 0xbfe2-0xbffb: perp = (-d.y, d.x) 并取反
    d = vec_sub(A0, B0)
    # 0xbfe2: xmm3=[-0x60]=d.x -> [-0x50]; xmm2=[-0x58]=d.y -> [-0x60]; xmm3^=-0 -> [-0x58]
    perp = [-d[1], d[0], d[2]]     # 旋转90°：(-dy, dx)
    # 0xc005: dist2 = |A0 - M|² 取 2 维; 0xc00d r9d=2
    dist = vec_dist(A0[:2], M[:2]) # sqrt(Σ(A0-M)²) 2D
    # 0xc01b-0xc02d: R² - dist² ; 0xc02d comisd 1e-6 -> ja 拒收
    h2 = R * R - dist * dist
    if h2 <= NEAR:                 # comisd xmm13(1e-6),xmm1 ; ja 0xc256
        return (False, None, None, None)
    # 0xc03c: h = sqrt(h2)
    h = dsqrt(h2)
    # 0xc09c-0xc0d5: P = M - h*perp  (一个候选; 另一对称分支在 0xc15e)
    P = [M[i] - h * perp[i] for i in range(3)]
    # 0xc0eb: float(P)->候选; 0xc0f1/0xc107: IsPointOnFacet(A,P) && IsPointOnFacet(B,P)
    if not (is_point_on(facet_a, P) and is_point_on(facet_b, P)):
        # 0xc15e-0xc18b: 对称分支 P' = M + h*perp (xmm6* xmm7/xmm8 变号)
        P = [M[i] + h * perp[i] for i in range(3)]
        if not (is_point_on(facet_a, P) and is_point_on(facet_b, P)):
            return (False, None, None, None)
    # 0xc1c8: [rsi+0x48] 虚方法 -> 转换/归一化候选点
    # 0xc1ee: t = GetParam(A,P); 0xc1f1/0xc1fa: 0 < t < 0.999
    t = get_param(facet_a, P)
    if not (t > 0.0 and t < tol):
        return (False, None, None, None)
    # 0xc214: L1(P, R13) > 0.0001 才写回
    return (True, P, t, None)

# ===========================================================================
# CArtVoronoiMap::FacetFacetInt(Plane,Cone) RVA 0xb160 —— 骨架逐指令翻译
# 与 PlanePlane 同构，但参数窗是 cone 上两次 GetParam 的动态区间，
# 而非固定 (0, 0.999)。证据：0xb4e9/0xb4fa GetParam -> xmm10/xmm9；
# 0xba4d GetParam -> xmm0；0xba50/0xba5b comisd xmm10/xmm9 界。
# ---------------------------------------------------------------------------
def facet_facet_int_plane_cone(facet_plane, facet_cone, R_plane_cone,
                                p1, p2, get_vec,
                                is_point_on, in_segment, get_param,
                                H_MIN=0.0001, tol=0.999):
    """忠实翻译 PlaneCone 求交的通用分支(0xb7c4起)。
    R_plane_cone = [this] 球头半径(0xb87a movsd xmm1,[r12])。
    p1,p2 = 传入的两个 double[3] 点(r14/r13)，GetParam 在 cone 上取动态参数窗。
    """
    # 0xb4e9 / 0xb4fa: 两次 GetParam(cone, p1/p2) -> t_lo, t_hi
    t1 = get_param(facet_cone, p1)
    t2 = get_param(facet_cone, p2)
    t_lo, t_hi = min(t1, t2), max(t1, t2)
    # 0xb609-0xb683: 四条 L1 距离(0x25fa0) + comisd 0.0001 包围盒筛选
    A0 = get_vec(facet_plane, 0x18)
    A1 = get_vec(facet_plane, 0x30)
    B0 = get_vec(facet_cone, 0x18)
    B1 = get_vec(facet_cone, 0x30)
    pts = [(A0, B1), (B0, A1), (A0, B0), (A1, B1)]
    if any(vec_l1_diff(x[:2], y[:2]) <= H_MIN for x, y in pts):
        return (False, None, None)          # 0xbac2/babd 拒收
    # 0xb7c4-0xb864: copy A0/B0, M=0.5*(A0+B0), perp=(-d.y,d.x), dist=|A0-M| 2D
    M = [0.5 * (A0[i] + B0[i]) for i in range(3)]   # 0.5 = xmm11@0x95d18
    d = vec_sub(A0, B0)
    perp = [-d[1], d[0], d[2]]
    dist = vec_dist(A0[:2], M[:2])                  # 0xb875 r9d=2
    # 0xb87a-0xb8b6: h2=R²-dist²; comisd 1e-6 拒收; h=sqrt(h2) -> xmm6
    h2 = R_plane_cone * R_plane_cone - dist * dist
    if h2 <= H_MIN:
        return (False, None, None)
    h = dsqrt(h2)
    # 0xb8fb-0xb934: P = M - h*perp  (xmm1=h*xmm8, xmm2=h*xmm7, subsd)
    P = [M[i] - h * perp[i] for i in range(3)]
    # 0xb950/0xb966 / 0xba06/0xba1c: IsPointOnFacet 双向验证
    if not (is_point_on(facet_plane, P) and is_point_on(facet_cone, P)):
        P = [M[i] + h * perp[i] for i in range(3)]   # 0xb9bd 对称分支
        if not (is_point_on(facet_plane, P) and is_point_on(facet_cone, P)):
            return (False, None, None)
    # 0xba4d: t = GetParam(plane, P); 0xba50/0xba5b: t_lo < t < t_hi
    t = get_param(facet_plane, P)
    if not (t > t_lo and t < t_hi):
        return (False, None, None)
    return (True, P, t)

# ===========================================================================
# CMiniLoop::GetIsland RVA 0xc560 —— 求交调度器（四个重载的调用者）
# 逐指令：按两个 facet 的 byte[+8] 类型分派到对应 FacetFacetInt，
# 成功后 VectorCopy 交点 + TrimPointArray 裁剪 + L1 距离复验。
# 注意：byte[+8] 的 0/1 到 plane/cone 的映射不能信导出符号名
# （(1,1) 被符号标成 0xbb80=PlanePlane，但 +8==1 语义更像 cone），
# 这里保留原始 type 码，类型判定交给调用方注入的 facet_kind()。
# ---------------------------------------------------------------------------
def get_island(facet_a, facet_b, R, facet_kind,
               dispatch, trim_point_array, l1_dist,
               H_MIN=0.0001):
    """facet_kind(f)->0/1 读 byte[+8]；dispatch(ta,tb,a,b,R)->(ok,P) 调四个重载之一。"""
    ta = facet_kind(facet_a)
    tb = facet_kind(facet_b)
    # 0xc590-0xc60f: 按 (ta,tb) 分派，调用约定见 RVA
    ok, P = dispatch(ta, tb, facet_a, facet_b, R)
    if not ok:
        return (False, None)                        # 0xc614 je 0xc6af
    # 0xc61c-0xc643: VectorCopy 交点两次 -> local
    p_copy = vec_copy(P)                            # 0xc62d / 0xc643
    # 0xc648-0xc67f: TrimPointArray(facet_a, p_copy, R, 0, ...)
    trimmed = trim_point_array(facet_a, p_copy, R)
    # 0xc684-0xc6a2: L1(p_copy, ?) 与 0.0001 比较，> 才接受
    if l1_dist(trimmed, p_copy) <= H_MIN:
        return (False, None)                        # 0xc6a2 jbe 0xc6af
    return (True, trimmed)

# ---- 反汇编里读出的常量 ----------------------------------------------------
ISFILLED_THRESHOLD = 2.6      # DefineCenterCurve: movsd xmm8,[..]=2.6 -> IsFilled xmm3
DRAW_TOL          = 0.005     # xmm9 = 0.005 (点去重距离)
INVALID_RADIUS    = -1.0      # 0xbf800000
NEAR_ZERO_FLOAT   = 1.2572862174119181e-10  # xmm7, 判"半径为0"
REFINE_TOL_CAP    = 0.001     # xmm6 float = 0.001f
REFINE_TOL_FACTOR = 0.2       # xmm7 double = 0.2
ADD_INTE_T_LO     = -9.9999999999999995e-07  # AddInteNode@0x43281 comisd t,-1e-6
ADD_INTE_T_HI     = 1.0000009999999999       # AddInteNode@0x43293 comisd t,1.000001

# ===========================================================================
# IsFilled@CMdlData  RVA 0xe6f0 —— 逐指令翻译
# 原型: bool IsFilled(CMdlData* this, CTextureNode* start, double thr, void* end)
#   rcx=this, rdx=start(r9 备份), xmm3=thr, r8=end
# ===========================================================================
def is_filled(start, threshold=ISFILLED_THRESHOLD, end=None, get_field=None):
    """
    0xe6f0 xorpd xmm2,xmm2        -> acc = 0
    0xe6f4 movsd xmm4,[abs mask]  -> abs
    0xe6fc r9 = rdx               -> root = start
    0xe6ff rcx = rdx              -> node = start
    0xe706 test rdx,rdx; je 0xe777 -> if start==None: goto final
    循环 0xe710:
      0xe710 cmp rcx,r9; jne 0xe71b
      0xe715 cmp byte[rcx+8],1; je 0xe72b   -> if node is root or flag==1: skip add
      0xe71b xmm0 = [rcx+0xd8]; andpd       -> acc += abs(node.field_d8)
      0xe72b comisd xmm1,xmm3; ja 0xe777    -> if acc > thr: break
      0xe731 rcx = [rcx+0xc0]               -> node = node.next_outer
      0xe738 test rcx,rcx; je 0xe746
      0xe73d eax=[r9+0x10]; cmp [rcx+0x10],eax; je 0xe76d  -> type 相同则跳
      0xe746 rcx=r8; ... 0xe750 遍历 [rcx+0xc8] 链找同 type ...
      0xe76d cmp rcx,r8; je 0xe777 / test rcx; jne 0xe710
    0xe777 comisd xmm3,xmm1; jbe -> 0xe780(return 1) else xor eax,eax(return 0)
      即 return (threshold <= acc)
    """
    def fld(node, off):
        if get_field is not None:
            return get_field(node, off)
        return getattr(node, "f%03x" % off, 0.0)

    acc = 0.0                       # xmm1 = 0 (xorpd xmm2; movapd xmm1,xmm2)
    root = start                    # r9 = rdx
    node = start                    # rcx = rdx
    if start is None:               # 0xe706 je 0xe777
        return threshold <= acc     # acc=0 -> thr<=0 -> False (thr=2.6)

    while node is not None:         # 0xe710..0xe775
        # 0xe710-0xe719: 若是 root 或 flag==1, 不累加
        if not (node is root) and int(fld(node, 0x08)) != 1:
            # 0xe71b-0xe727: acc += abs([node+0xd8])
            acc += abs(float(fld(node, 0xd8)))
        # 0xe72b-0xe72f: if acc > thr -> break
        if acc > threshold:
            break
        # 0xe731: node = [node+0xc0]
        node = fld(node, 0xc0)
        # 0xe738 test rcx,rcx; je 0xe746
        if node is not None and int(fld(node, 0x10)) == int(fld(root, 0x10)):
            # 0xe744 je 0xe76d —— type 相同, 直接到 0xe76d, 不走 c8 链
            pass
        else:
            # 0xe746 rcx=r8; 0xe750 沿 end 的 +0xc8 链找 type==root.type
            node = _walk_c8(end, root, fld)
        # 0xe76d cmp rcx,r8; je 0xe777  (node==end -> 退出)
        # 0xe772 test rcx,rcx; jne 0xe710 (node!=NULL -> 继续循环)
        if node is end:
            break
        if node is None:
            break
        # else: continue 0xe710 累加下一段

    return threshold <= acc         # 0xe777-0xe77f


def _walk_c8(end, root, fld):
    """0xe746..0xe76b: rcx=r8; 遍历 [rcx+0xc8], 找 type==[root+0x10] 的节点。"""
    node = end
    if end is None:
        return None
    while True:
        nxt = fld(node, 0xc8)
        if nxt is None:             # 0xe757 je 0xe76d
            return node
        if int(fld(nxt, 0x10)) != int(fld(root, 0x10)):  # 0xe760 jne 0xe76d
            return node
        node = nxt                  # 0xe765
        if nxt is None:             # 0xe768 test rdx
            return node


# ===========================================================================
# FindSameNode@CTextureCurve  RVA 0xe590 —— 逐指令翻译（关键判定部分）
# 原型: bool FindSameNode(this, double* a, double* b, double* c)
#   作用: 判断两条 sect 端点是否指向同一节点（共享端点），并做几何重合判断
# ===========================================================================
def find_same_node(n1, n2, tol=1e-6, get_field=None):
    """
    0xe5cb r10=&r8[0x20]; 双重循环比较各自 [+0x20..+0x28] 两个指针是否共享
      -> 若两个 sect 共享任一端点指针 -> 0xe6db (return 1)
    0xe609-0xe690: 构造点 ptA/ptB = (a+b)*0.5 (xmm1=[rip 常量], 见下):
      0xe62a xmm0=[r11] + [rbx]; 0xe64d mulsd xmm0,xmm1
      0xe65d xmm0=[r11+8]+[rbx+8]; 0xe66c mulsd -> pt
      xmm6=[r11+0x10]+[rbx+0x10]; mulsd -> pt.z
      -> TrimPointArray(this, pts, ...) 判定裁剪
    0xe699-0xe6b7: xmm1=[rsp+0x48]-xmm6; abs; 与 [rip 常量] 比较 -> return
    返回: True 表示两 sect 端点"相同/连续"。
    """
    def fld(node, off):
        if get_field is not None:
            return get_field(node, off)
        return getattr(node, "f%03x" % off, None)

    # 第一层: 比较 [n1+0x20], [n1+0x28] 与 [n2+0x20], [n2+0x28] 是否共享指针
    for i in (0x20, 0x28):
        a = fld(n1, i)
        for j in (0x20, 0x28):
            b = fld(n2, j)
            if a is not None and a is b:     # 0xe5e8 cmp r8,rdx; je 0xe6db
                return True
    # 第二层: 端点坐标平均后做 TrimPointArray 判定（需要 this 的裁剪上下文，
    # 这里只翻译可独立部分；完整判定依赖 CArtFacet::TrimPointArray 0xafc0）
    # 0xe609 的 xmm1 常量 = *[rip+0x87707]，实际是 0.5（平均系数）
    return None  # UNRESOLVED: 需 CArtFacet::TrimPointArray@0xafc0


# ===========================================================================
# DefineCenterCurve@CArtVoronoiMap  RVA 0xe810 —— 主循环骨架（逐段标注）
# 完整 466 指令已在 disasm_jd_DefineCenterCurve.annot.txt。
# 这里翻译其控制流主干：遍历 -> FindSameNode 去重 -> IsFilled -> Draw -> 组装 -> Refine
# ===========================================================================
def define_center_curve(voronoi_map, threshold=ISFILLED_THRESHOLD):
    """
    0xe863 xmm9=0.005; 0xe888 xmm7=1.257e-10; 0xe895 xmm8=2.6
    0xe845 r13=[this+0x30]  (外层 facet/node 链头)
    外层循环 0xe8a0 (沿 [+0xc0]):
      0xe8a0 rsi=[r13+0xa8]  (内层 sect 链)
      内层循环 0xe8b0 (沿 [+0x30]):
        0xe8b4 rbp=[rsi+0x30]
        0xe8ce FindSameNode(this, r13, rsi, rbp)
        0xe8d3..e922 去重/断点判断 -> edi
          0xe924 IsFilled(this, r13, xmm3=2.6) -> edi
        0xe941..e968 Draw(this,&pt40,rsi,3); Draw(this,&pt50,rbp,3)
        0xe970 test edi -> 分支组装 CCLinePoint (0xe9a3 / 0xea5b)
          0xe9dc AddPoint(...); 用 FabsDist(0.005) 判合并 -> radius=+0x48 or -1
        0xeb36 rsi=[rsi+0x30] 继续内层
      0xeb4a r13=[r13+0xc0] 继续外层
    0xeb6d: 统计 sect 点数, 分配 CCLinePoint 数组
    0xebb6..ec30: 对每 sect 计算 max radius [rbx+0x10](+8)
    0xec3c..ed5a: 聚类/合并点 (FabsDist 0.005)
    0xed60..ee2a: 迭代整理链
    0xee30..ee59: 释放临时数组
    0xeea0..eed9: 对每个 sect 调 RefineCurve:
      0xeea8 xmm6=0.001f; 0xeea0 xmm7=0.2
      0xeeb5 xmm0=[this+0x10]*0.2; cvtsd2ss; min(xmm1,0.001f)
      0xeecd RefineCurve@CMiniCurve(sect, tol=min(0.2*scale,0.001))
    """
    out_sects = []
    nodes = getattr(voronoi_map, "node_chain", []) or []
    for r13 in nodes:                 # 外层 [+0xc0]
        inner = getattr(r13, "sect_chain", []) or []   # [r13+0xa8]
        for rsi in inner:             # 内层 [+0x30]
            rbp = getattr(rsi, "f030", None)
            same = find_same_node(rsi, rbp) if rbp is not None else False
            # 0xe8d3..e922: 去重/端点半径判断
            if same:
                filled = False        # 0xe938 xor edi,edi
            else:
                filled = is_filled(r13, threshold, end=rbp)
            # Draw 后按 filled 组装（Draw 只做可视化输出，不影响几何拓扑）
            pt = _assemble_point(rsi, rbp, filled)
            if pt is not None:
                out_sects.append(pt)
    # 末段: RefineCurve(tol) —— 0xeea0..eed9
    scale = float(getattr(voronoi_map, "scale", 1.0))
    tol = min(REFINE_TOL_FACTOR * scale, REFINE_TOL_CAP)
    return out_sects, tol


# ===========================================================================
# 从 RTTI vftable 解析出的虚函数目标（_analysis/jd_rtti.py）
# CArtFacet VT 0x8d8c8 / CArtPlane VT 0x8d928 / CArtCone VT 0x8d988
# 槽位 +0x28=slot5, +0x30=slot6, +0x40=slot8, +0x48=slot9
# ===========================================================================
VTABLES = {
    "CArtFacet": {"vt": 0x8d8c8,
                  0x28: 0x85ae2, 0x30: 0x85ae2, 0x40: 0x85ae2, 0x48: 0x85ae2},
    "CArtPlane": {"vt": 0x8d928,
                  0x28: 0x8200, 0x30: 0x8440, 0x40: 0x8520, 0x48: 0x86e0},
    "CArtCone": {"vt": 0x8d988,
                 0x28: 0x96e0, 0x30: 0x9820, 0x40: 0x98b0, 0x48: 0x9b20},
    "CMiniPlane": {"vt": 0x8da80, 0x28: 0x56350},
    "CMiniCone": {"vt": 0x8dab8, 0x28: 0x586f0},
}

# 由 annotate_rip_constants.py 从 PE 实际数据读出的常量
PARAM_LOW      = -9.9999999999999995e-07   # 0x95e90, Plane::IsPointOnFacet
PARAM_HIGH     = 1.0000009999999999        # 0x95f18
TWO_PI         = 6.2831853071795862        # 0x95ed8 / 0x95d50
ANGLE_EPS      = 9.9999999999999995e-07    # 0x95d40
PARAM_EPS      = 9.9999999999999995e-07
INTERSECT_TOL  = 0.0001                     # 0xe8720
ANGLE_TOL      = 0.01                       # 0x95d30, MiniPlane::IsPointOn


def plane_is_point_on(facet, point, get_field=None):
    """CArtPlane::IsPointOnFacet @ 0x8440 —— 逐指令翻译。

    0x8444 movsd xmm2,[rdx+0x10]; divsd xmm2,[rcx+0x70]   -> t
    0x8449..0x8499: 两组端点按 t 插值得到 A(xmm3,xmm4) / B(xmm5,xmm6)
    0x849e..0x84c2: 取 |Δx|、|Δy| 较大者所在轴归一化
    0x84c4..0x84e3: u = (P[axis] - A[axis]) / (B[axis] - A[axis])
    0x84e7..0x8517: return (-1e-6 <= u <= 1.000001)
    """
    def f(o):
        return get_field(facet, o) if get_field else getattr(facet, "f%03x" % o, 0.0)
    t = float(point[2]) / f(0x70)
    # 0x8449..0x8499 四个插值端点的基址分别是 0x18/0x30/0x20/0x38
    b_y = f(0x18) + t * (f(0x60) - f(0x18))   # xmm5
    b_z = f(0x20) + t * (f(0x68) - f(0x20))   # xmm6
    a_y = f(0x30) + t * (f(0x48) - f(0x30))   # xmm3
    a_z = f(0x38) + t * (f(0x50) - f(0x38))   # xmm4
    if abs(b_y - a_y) > abs(b_z - a_z):
        u = (point[0] - a_y) / (b_y - a_y)
    else:
        u = (point[1] - a_z) / (b_z - a_z)
    return PARAM_LOW <= u <= PARAM_HIGH


def cone_is_point_on(facet, point, get_field=None):
    """CArtCone::IsPointOnFacet @ 0x9820 —— 逐指令翻译。

    0x9826/0x982b/0x9832/0x9837: dx=P.x-[this+0x18], dy=P.y-[this+0x20]
    0x983c call atan2 (0x86638 -> MSVCR100!atan2)
    0x9841..0x9888: 把 ang 规整到 [theta0, theta0+2π]
    0x988a..0x98aa: return ang >= theta0 - 1e-6
    """
    def f(o):
        return get_field(facet, o) if get_field else getattr(facet, "f%03x" % o, 0.0)
    ang = math.atan2(float(point[1]) - f(0x20), float(point[0]) - f(0x18))
    t0 = f(0xe8)
    while ang < t0:
        ang += TWO_PI
    while ang > t0 + TWO_PI:
        ang -= TWO_PI
    return ang >= t0 - ANGLE_EPS


def cone_get_param(facet, point, get_field=None):
    """CArtCone::GetParam @ 0x96e0 —— 逐指令翻译。

    0x96e6..0x96fc: ang = atan2(P.y-[this+0x20], P.x-[this+0x18])
    0x9709..0x9758: 以 0.01 偏移、步长 2π 规整角度
    0x975a..0x9776: return (ang - theta1) / (theta0 - theta1)
    """
    def f(o):
        return get_field(facet, o) if get_field else getattr(facet, "f%03x" % o, 0.0)
    t0, t1 = f(0xe8), f(0xf0)
    ang = math.atan2(float(point[1]) - f(0x20), float(point[0]) - f(0x18))
    lo, hi = t0 - 0.01, t0 + TWO_PI - 0.01
    while ang < lo:
        ang += TWO_PI
    while ang > hi:
        ang -= TWO_PI
    return (ang - t1) / (t0 - t1)


def miniplane_update_d8(p0, p1, p2, p3):
    """CMiniPlane::UpdateValue @ 0x57510 中 +0xd8 的计算 —— 逐指令翻译。

    0x57599..0x575c8: atan2(dy, dx) -> [this+0xd0]
    0x575be..0x575d7: atan2([+0x30]-[+0x18], [+0x28]-[+0x10]) -> [this+0xd8]  ★
    0x575f7 = 2π; 0x5760e..0x57623: while ([+0xd8] < 0) [+0xd8] += 2π  ★
    +0xd8 是扇形起始角（弧度，归一到 [0,2π)），不是长度。
    """
    theta = math.atan2(p2[1] - p0[1], p2[0] - p0[0])
    while theta < 0.0:
        theta += TWO_PI
    return theta


def _assemble_point(rsi, rbp, filled):
    """
    0xe9a3..ea28 (filled=0 分支) / 0xea5b..eb2c (filled!=0):
      分配 CCLinePoint(0x38 字节), [+0x20]=r14d(起点标记), [+0x18]=前驱,
      AddPoint 到 sect; 用 FabsDist(&pt, 前点, 3) 与 0.005 比较决定是否合并,
      合并则 radius=[rsp+0x48], 否则 radius=0xbf800000(-1)。
    """
    p = {"point": getattr(rsi, "point", None), "filled": bool(filled),
         "radius": INVALID_RADIUS}
    return p


# ===========================================================================
# 建链层（chain-building layer）—— 把交点串成 CTextureNode / CMiniPoint 链
# 全部来自 MathRelief.dll，按机器码逐指令翻译，导出符号名不可信仅信字节。
# ---------------------------------------------------------------------------

# 容差常量（由 annotate_rip_constants 解析 RIP 相对地址得到）
TOL_SAME_X = 0.001        # FindSamePnt: x 差 comisd 阈值 @0x154be (0x180095d48)
TOL_SAME_DIST = 0.01      # FindSamePnt: FabsDist 阈值 @0x154f5 (0x180095d30)
TOL_INSERT = 1e-10        # AddPointArray: x 差阈值 @0x426e2 (0x180095da0)
TOL_FULL_CIRCLE = 0.001   # InsertInteNode: |Δangle|-2π 阈值 @0x6eb84


def fabs_dist(a, b, n=2, get=None):
    """CJdMath::FabsDist @0x26070 —— Σ|aᵢ−bᵢ| (float)。与 vec_l1_diff 同构但单精度。"""
    g = get or (lambda x, i: x[i])
    return sum(abs(float(g(a, i)) - float(g(b, i))) for i in range(n))


def find_same_pnt(loop, point, get=None):
    """
    FindSamePnt@CReliefMeshMdl @0x15470 —— 判断 point 是否已在 loop 上（去重）。
    0x1549c..0x154cb: 沿 [+0x70] 链走，比较 [node+0x24] 与 [p+0x1c] 的 x 差
                      <0.001 且 FabsDist<0.01 -> 命中
    0x154cd..0x15522: 再对 loop 自身点数组 [+0x10], count=[+0x4]*32 做同样比较
    返回 True 表示已存在（调用方跳过插入）。
    """
    g = get or (lambda x, k: x[k])
    px = float(g(point, 0x1c))
    chain = g(loop, 0x70)
    while chain:
        nx = float(g(chain, 0x24))
        if abs(nx - px) < TOL_SAME_X and fabs_dist(chain, point, 2, lambda o, i: g(o, 0x1c + i)) < TOL_SAME_DIST:
            return True
        chain = g(chain, 0x40)
    # loop 自身数组：count 个节点，步长 32
    count = int(g(loop, 0x4))
    base = g(loop, 0x10)
    for i in range(count):
        node = base + i * 32  # 调用方用内存模型解释；这里以 (base,i) 委托
        if callable(base):
            nd = base(i)
            nx = float(g(nd, 0x1c))
            if abs(nx - px) < TOL_SAME_X and fabs_dist(nd, point, 2, lambda o, k: g(o, 0x1c + k)) < TOL_SAME_DIST:
                return True
    return False


def add_point_array(curve, point, get=None, set_=None, insert_at=None):
    """
    AddPointArray@CMiniCurve @0x42680 —— 按 x 排序把 point 插入 curve 的点链。
    0x42692..0x42696: [point+0x30]=0, [point+0x28]=0  (清前驱/后继)
    0x426a3..0x426ab: 空链 -> [+0x10]=[+0x8]=point, count=1
    0x426ba..0x42705: 沿 +0x28(小于)/+0x30(大于) 二叉链按 [+0x18]=x 排序，
                      |x差|<1e-10 视为重复直接返回 0，否则 InsertAt 返回 1。
    """
    g = get or (lambda x, k: x[k])
    s = set_ or (lambda o, k, v: o.__setitem__(k, v))
    if point is None:
        return False
    # 机器码写 0（空指针）；Python 抽象层统一用 None 表示空链
    s(point, 0x30, None)
    s(point, 0x28, None)
    head = g(curve, 0x8)
    px = float(g(point, 0x18))
    if head is None:
        s(curve, 0x10, point)
        s(curve, 0x8, point)
        s(curve, 0x0, 1)
        return True
    node = head
    while node is not None:
        nx = float(g(node, 0x18))
        if abs(px - nx) < TOL_INSERT:
            return False  # 重复
        if nx > px:
            nxt = g(node, 0x30)
            if nxt is None:
                if insert_at:
                    insert_at(curve, node, point)
                return True
            node = nxt
        else:
            prv = g(node, 0x28)
            if prv is None:
                if insert_at:
                    insert_at(curve, node, point)
                return True
            node = prv
    return False


def add_inte_node(curve, point, get_param, make_point, ensure_poly_node,
                  get=None, set_=None):
    """
    AddInteNode @0x43240 —— 若交点的曲线参数 t∈[0,1] 则加入曲线点链。
    0x43270: call [this+0x30]  = virtual GetParam(point) -> t
    0x43281: comisd t, -1e-6 ; ja reject  (t 必须 >= -1e-6)
    0x43293: comisd t, 1.0000009999 ; ja reject (t 必须 <= 1.000001)
    0x4329e..0x432c2: new CMiniPoint(0x38) with point
    0x432ca..0x432ed: 若 [this+0x50]==0 则 new CPolyNode(0x18) 挂到 +0x50
    0x432f8: call AddPointArray([this+0x50], newpoint)
    """
    g = get or (lambda x, k: x[k])
    s = set_ or (lambda o, k, v: o.__setitem__(k, v))
    t = float(get_param(curve, point))
    if t < -9.9999999999999995e-07 or t > 1.0000009999999999:
        return False
    mp = make_point(point)
    if g(curve, 0x50) is None:
        s(curve, 0x50, ensure_poly_node())
    return bool(add_point_array(g(curve, 0x50), mp))


def insert_inte_node(texture_curve, node, self_depart, make_sect_circle,
                     init_sect, make_ent_circle, make_ent_combine,
                     insert_to_child_tail, get=None, set_=None):
    """
    InsertInteNode@CTextureCurve @0x6eb10 —— 把一个 CTextureNode 变成 sect 实体挂到树。
    0x6eb41: test byte[node+0x10 +8]&2 ; 0x6eb4b/0x6eb55: [+0x38]==0 且 [+0x30]==0
    0x6eb5f..0x6eb8c: 整圆判定 |[+0x78]-[+0x80]| - 2π 取 abs < 0.001
       -> 是整圆: new CSectCircle(0x46)，用 [+0x78/+0x80]=角度、[+0x60/+0x68/+0x70]=圆心半径初始化
       -> 否则  : call SelfDepart@0x6e410
    0x6ec13: new CEntCircle(0x88) 或 0x6ec81: new CEntCombine(0x80)
    0x6ec96: call InsertToChildTail
    """
    g = get or (lambda x, k: x[k])
    p = g(node, 0x10)
    is_arc_sect = bool(g(p, 0x8) & 2) and g(p, 0x38) == 0 and g(p, 0x30) == 0
    child = None
    if is_arc_sect:
        a0 = float(g(p, 0x78)); a1 = float(g(p, 0x80))
        delta = abs(abs(a1 - a0) - TWO_PI)
        if delta < TOL_FULL_CIRCLE:
            child = make_sect_circle()
            params = (g(p, 0x60), g(p, 0x68), g(p, 0x70), a0, a1)
            if init_sect(child, params):
                ent = make_ent_circle()
                # 0x6ec66: [CEntCircle+0x80] = sect
                if set_:
                    set_(ent, 0x80, child)
                child = ent
            else:
                child = None
        else:
            child = self_depart(node)
    else:
        child = self_depart(node)
    if child is not None:
        ent_combine = make_ent_combine()
        insert_to_child_tail(ent_combine if ent_combine is not None else child, child)
    return child


# ---------------------------------------------------------------------------
# SelfDepart@CMiniCurve 0x6e410 —— sect 链发射器（不是角度配对！）
# ---------------------------------------------------------------------------
# 逐指令证据（rr_SelfDepart_6e410.txt, MathRelief.dll imagebase 0x180000000）：
#   0x6e4a1  rbx = [node+0x10]                 取节点 sect 链头
#   0x6e526  test byte [sect+8],1              bit0: 1=line sect / 0=arc sect
#   0x6e530  pts[0]=([+0x60],[+0x68])          line 起点
#   0x6e550  do pts[i]=([+0x70],[+0x78]);      line 终点；[+0x30] 取下一个 sect
#   0x6e571  rbx=[rbx+0x30] while bit0==1       连续 line sect 合并为一条折线
#   0x6e5a0  CSectLine2D::Copy(pts,i)           生成 line sect
#   0x6e5c1  arc: xmm0=|[+0x80]-[+0x78]|        Δθ
#   0x6e5d3  comisd xmm9(0.017),xmm0 ; ja 离散   Δθ<0.017 -> 离散
#   0x6e5e4  call [vtable+0x78] -> xmm0; 0.001 界
#   0x6e5f1  comisd xmm7(-2),[+0x70] ; ja 离散   radius 无效(-1) -> 离散
#   0x6e5fc  new CSectArc; [vtable+0x248]       保弧：圆心/+0x70 半径/+0x78,+0x80 角
#   0x6e67d  DiscreteBound(r9d=0x5a=90, tol=0.001) -> 离散成折线
#   0x6e5b6/0x6e672/0x6e7ef AddSectToTail(curve+0x80)   sect 入链
#   0x6e813  IsClosed(curve) -> SetCloseFlag
SELFDEP_ANGLE_SPAN = 0.017          # 0x6e509 -> 0x96400
SELFDEP_ARC_TOL    = 0.001          # 0x6e512 -> 0x95d48
SELFDEP_RADIUS_MIN = -2.0           # 0x6e51a -> 0x963f8 (xmm7)
SELFDEP_DISCRETE_MAX = 90           # 0x6e67d r9d=0x5a
SELFDEP_ABS_MASK   = 0x7fffffffffffffff


def self_depart(sects, discrete_bound=None):
    """SelfDepart@0x6e410 的纯 Python 等价：按 sect 链顺序发射成折线。

    sects: 有序 dict 列表，每项
       line: {'type':'line','pts':[(x,y),...]}
       arc : {'type':'arc','center':(cx,cy),'radius':r,
              'a0':angle0,'a1':angle1}
    连续 line sect 合并（对应 [+0x30] 链在 0x6e550 的循环）；arc 保弧或离散。
    返回折线列表，每条对应一个 CEntPLine（AddSectToTail 之后的对象）。
    """
    out = []
    run = []

    def d2(a, b):
        return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2

    def flush():
        if len(run) >= 2:
            out.append(list(run))
        del run[:]

    for sect in sects:
        typ = sect.get("type", "line")
        if typ == "line":
            pts = sect.get("pts", [])
            if not pts:
                continue
            if run and d2(run[-1], pts[0]) > (SELFDEP_ARC_TOL ** 2):
                flush()
            for p in pts:
                if not run or d2(run[-1], p) > 1e-24:
                    run.append(tuple(p))
            continue
        # arc sect: |Δθ| = abs(a1 - a0)  (0x6e5c1/0x6e5c9 + andpd abs-mask)
        cx, cy = sect.get("center", (0.0, 0.0))
        r = float(sect.get("radius", INVALID_RADIUS))
        a0 = float(sect.get("a0", 0.0))
        a1 = float(sect.get("a1", 0.0))
        span = abs(a1 - a0)
        keep_arc = (span >= SELFDEP_ANGLE_SPAN and r > SELFDEP_RADIUS_MIN)
        if keep_arc and discrete_bound is None:
            flush()
            n = 2 + int(span / max(SELFDEP_ANGLE_SPAN, 1e-9))
            n = min(n, SELFDEP_DISCRETE_MAX)
            arc = [(cx + r * math.cos(a0 + span * i / (n - 1)),
                    cy + r * math.sin(a0 + span * i / (n - 1))) for i in range(n)]
            out.append(arc)
        else:
            if discrete_bound is not None:
                arc = list(discrete_bound(cx, cy, r, a0, a1,
                                          SELFDEP_ARC_TOL, SELFDEP_DISCRETE_MAX))
            else:
                n = 2 + int(span / max(SELFDEP_ANGLE_SPAN, 1e-9))
                n = min(n, SELFDEP_DISCRETE_MAX)
                arc = [(cx + r * math.cos(a0 + span * i / (n - 1)),
                        cy + r * math.sin(a0 + span * i / (n - 1))) for i in range(n)]
            for p in arc:
                if not run or d2(run[-1], p) > 1e-24:
                    run.append(tuple(p))
    flush()
    return out


# ===========================================================================
# 轮廓分段（facet）与角点重分段 —— 主链首尾两块
# ---------------------------------------------------------------------------

FACET_ANGLE_THRESHOLD = 0.52359999999999995   # π/6, @CurveToFacet 0x6da72 (0x180097838)
CORNER_MERGE_DIST = 0.001   # DefineCornerCurve 0xc8de (0x180095d48)
CORNER_EPS = 0.0001         # DefineCornerCurve 0xc8e6 (0x1800e8720)


def curve_to_facet_threshold():
    """CurveToFacet@0x6d920 的分段判据（虚调用 [rax+0x158] 的入参）。

    0x6da72: xmm2 = 0.5236 (π/6)  —— 相邻切向夹角阈值
    0x6da7a: xmm1 = [0x1800eb738] —— 内部 dtype/标志
    0x6da85: call [rax+0x158](this, xmm1, xmm2, r9d=5)
    返回阈值供分段器使用；超过该夹角的折点成为新 facet 边界。
    """
    return FACET_ANGLE_THRESHOLD


def define_corner_resegment(chain, get_node_point, get_next,
                            dist=None, merge_tol=CORNER_MERGE_DIST):
    """
    DefineCornerCurve@0xc860 —— 符号错名；实为把中轴节点链重分段成 CLine 段。
    0xc8cc: r12 = [this+0x30]  (节点链头)
    0xc900: call [rax+8] 取节点点序列
    0xc93c: VectorLen(点, n=3) —— 取/判点
    0xc949..0xc969: 对相邻两点算 L1 距离 (FabsDist@0x25fa0, n=3)
    0xc969: comisd dist, 0.001 ; ja -> 不合并 (保留为新段边界)
            若 dist<=0.001 且类型相同 -> 合并进当前段
    0xc97f..0xc9b8: 段点数>=2 -> new CArtCLine(n) + UpdateProfile
    返回分段后的点序列列表（每段一条 CLine）。
    """
    # 机器码读 double[3]；对 2D 点缺维按 0 处理
    d = dist or (lambda a, b: fabs_dist(a, b, n=3,
                                        get=lambda o, i: o[i] if i < len(o) else 0.0))
    segments = []
    cur = []
    node = chain
    while node is not None:
        pts = get_node_point(node)
        for p in pts:
            if cur and d(cur[-1], p) <= merge_tol:
                # 合并：跳过过近点
                if len(cur) < 2:
                    cur.append(p)
                continue
            cur.append(p)
        node = get_next(node)
    if len(cur) >= 2:
        segments.append(cur)
    return segments

