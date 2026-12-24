// Local MAT/SAT runner for the NX 2512 singleline engine.
// Input JSON: {glyphs:[{outer:[[x,y]...],holes:[[[x,y]...]...]}], sat:[number], samples:[number]}
// Output JSON: {chains:[[[x,y]...]...]}
import { findMats, getPathsFromStr, toScaleAxis, beziersToSvgPathStr, CpNodeFs } from './package/node/index.js';
const { traverseEdges, getMatCurveToNext, isTerminating } = CpNodeFs;

function readStdin() {
  return new Promise((resolve, reject) => {
    let data = '';
    process.stdin.setEncoding('utf8');
    process.stdin.on('data', c => data += c);
    process.stdin.on('end', () => resolve(data));
    process.stdin.on('error', reject);
  });
}

function pathFromRing(ring) {
  let s = 'M ' + ring[0][0] + ' ' + ring[0][1];
  for (let i = 1; i < ring.length; i++) s += ' L ' + ring[i][0] + ' ' + ring[i][1];
  return s + ' z';
}

function evalBezier(b, t) {
  const n = b.length - 1;
  let x = 0, y = 0;
  for (let i = 0; i <= n; i++) {
    const coeff = Math.pow(1 - t, n - i) * Math.pow(t, i) * (n === 2 ? 1 : 1);
    // general Bernstein
    const binom = n === 1 ? [1,1][i] : n === 2 ? [1,2,1][i] : n === 3 ? [1,3,3,1][i] : 1;
    const w = coeff * binom;
    x += w * b[i][0]; y += w * b[i][1];
  }
  return [x, y];
}

function sampleBezier(b, samples) {
  const n = Math.max(2, samples);
  const out = [];
  for (let i = 0; i <= n; i++) out.push(evalBezier(b, i / n));
  return out;
}

function key(p, q) { return Math.round(p[0]*1e5) + ',' + Math.round(p[1]*1e5) + '|' + Math.round(q[0]*1e5) + ',' + Math.round(q[1]*1e5); }

function chainLength(ch) {
  let L = 0;
  for (let i = 0; i + 1 < ch.length; i++) {
    L += Math.hypot(ch[i+1][0] - ch[i][0], ch[i+1][1] - ch[i][1]);
  }
  return L;
}

// v3.9-retract: 字体/字号无关的尖角末梢回退。
// 依据文泰原生金样：中轴末端恒与轮廓保持 >= ~0.02字高，从不贴到轮廓上。
// 节点B的 flo-mat 中轴在尖角处会一路钻到轮廓(距离~0)，形成 x/k/K/6/9 的多余角线。
// 做法：末端距轮廓 < BAD 时，沿链往内找到距轮廓 >= GOOD 的点并截断到那里；
// 长按 MAXTAIL 与链长比例双重保护——贴着轮廓长距离斜爬的末梢(如数字1)自动跳过。
function pointSegDist(p, a, b) {
  const dx = b[0] - a[0], dy = b[1] - a[1];
  const L2 = dx*dx + dy*dy;
  if (L2 < 1e-12) return Math.hypot(p[0] - a[0], p[1] - a[1]);
  let t = ((p[0] - a[0])*dx + (p[1] - a[1])*dy) / L2;
  t = Math.max(0, Math.min(1, t));
  return Math.hypot(p[0] - (a[0] + t*dx), p[1] - (a[1] + t*dy));
}

function distToRings(p, rings) {
  let best = Infinity;
  for (const ring of rings) {
    for (let i = 0; i < ring.length; i++) {
      const d = pointSegDist(p, ring[i], ring[(i + 1) % ring.length]);
      if (d < best) best = d;
    }
  }
  return best;
}

function glyphHeight(rings, chains) {
  let minY = Infinity, maxY = -Infinity;
  for (const ring of rings) for (const p of ring) {
    if (p[1] < minY) minY = p[1];
    if (p[1] > maxY) maxY = p[1];
  }
  for (const ch of chains) for (const p of ch) {
    if (p[1] < minY) minY = p[1];
    if (p[1] > maxY) maxY = p[1];
  }
  return Math.max(1e-9, maxY - minY);
}

function retractOutlineHuggingEnds(chains, rings) {
  if (!chains.length || !rings.length) return chains;
  const gh = glyphHeight(rings, chains);
  const BAD = 0.02 * gh;      // 距轮廓小于此值 => 贴角，需回退
  const GOOD = 0.04 * gh;     // 回退到此距离(对齐金样末端水位)
  const MAXTAIL = 0.15 * gh;  // 末梢最长回退；超长的斜爬末梢跳过
  const out = [];
  for (const original of chains) {
    let cur = original.map(p => [p[0], p[1]]);
    for (const atEnd of [true, false]) {
      if (cur.length < 3) continue;
      let seq = atEnd ? cur.slice().reverse() : cur;
      if (distToRings(seq[0], rings) >= BAD) continue;
      let tail = 0, cut = -1;
      for (let i = 1; i < seq.length; i++) {
        tail += Math.hypot(seq[i][0] - seq[i-1][0], seq[i][1] - seq[i-1][1]);
        if (distToRings(seq[i], rings) >= GOOD) { cut = i; break; }
        if (tail > MAXTAIL) break;
      }
      if (cut > 0 && cut < seq.length * 0.4) {
        seq = seq.slice(cut);
        cur = atEnd ? seq.reverse() : seq;
      }
    }
    if (cur.length >= 2 && chainLength(cur) > 1e-6) out.push(cur);
  }
  return out;
}

function buildChains(beziers, samples) {
  const vertices = [];
  const edges = [];
  const index = new Map();
  function vId(p) {
    const k = Math.round(p[0]*1e5) + ',' + Math.round(p[1]*1e5);
    let id = index.get(k);
    if (id === undefined) { id = vertices.length; vertices.push(p); index.set(k, id); }
    return id;
  }
  for (const b of beziers) {
    let pts = sampleBezier(b, samples);
    for (let i = 0; i + 1 < pts.length; i++) {
      const a = vId(pts[i]), c = vId(pts[i+1]);
      if (a === c) continue;
      const ek = a + ':' + c, ck = c + ':' + a;
      if (edges.some(e => e.k === ek || e.k === ck)) continue;
      edges.push({a, c, k: ek});
    }
  }
  const adj = new Map();
  for (let i = 0; i < edges.length; i++) {
    if (!adj.has(edges[i].a)) adj.set(edges[i].a, []);
    if (!adj.has(edges[i].c)) adj.set(edges[i].c, []);
    adj.get(edges[i].a).push(i); adj.get(edges[i].c).push(i);
  }
  const used = new Set(), chains = [];
  // 字高：用于按相对比例剔除交汇点的极短 spur（单段伪branch），
  // 不误删真实短笔画（真实笔画最短也有 ~0.1 字高）。
  let minY = Infinity, maxY = -Infinity;
  for (const v of vertices) { if (v[1] < minY) minY = v[1]; if (v[1] > maxY) maxY = v[1]; }
  const glyphH = maxY - minY;
  function walk(start, ei) {
    const ch = [vertices[start]];
    let cur = start, e = ei;
    used.add(e);
    for (const x of [edges[e].a, edges[e].c]) if (x !== start) { cur = x; break; }
    ch.push(vertices[cur]);
    while (adj.get(cur) && adj.get(cur).length === 2) {
      const next = adj.get(cur).find(x => x !== e && !used.has(x));
      if (next === undefined) break;
      e = next; used.add(e);
      const [a,c] = [edges[e].a, edges[e].c];
      cur = a === cur ? c : a;
      ch.push(vertices[cur]);
    }
    return ch;
  }
  for (const [node, list] of adj) {
    if (list.length !== 2) for (const ei of list) if (!used.has(ei)) chains.push(walk(node, ei));
  }
  for (let ei = 0; ei < edges.length; ei++) if (!used.has(ei)) {
    const [a,c] = [edges[ei].a, edges[ei].c];
    used.add(ei); chains.push(walk(a, ei));
  }
  // 剔除交汇/拐角处的极短悬挂链(spur)：MAT/SAT 在尖角/交汇点产生的伪分支，
  // 长度不足字高 7% 且点数很少。统计：真实笔画 len/字高 >= 0.098，
  // spur <= 0.056，取 0.07 可干净分离，不误删 I/点等真实短笔画。
  const SPUR_RATIO = 0.07;
  const minLen = (glyphH > 1e-6 ? glyphH : 1) * SPUR_RATIO;
  return chains.filter(ch => ch.length >= 2 &&
    !(chainLength(ch) < minLen && ch.length <= 20));
}

// 交汇点焊接：MAT/SAT 在交叉/分叉笔画处会把一个交汇点裂成两个相距很近的
// 端点（K 的两交汇点相距~0.21字高，X 相距~0.02字高），中间还可能留一条
// 短桥链。这里把被多条链共享的端点按其邻域聚类，焊到质心，让笔画干净交于
// 一点；两端汇入同一质心的短桥链直接删除。经 A-Z 全库验证：仅 K/Q/X 三个
// 交叉字受影响，其余 23 个字母链数不变。
// v3.10: 交汇点"走向对穿"合并(升级原 weldJunctions)。
// 文泰金样规律(gold_native_out.dxf 反推)：MAT 在交叉/汇合笔画处把主干切成多段,
// 文泰按笔画走向把对穿(夹角~180°)的两段接回一条, 分支保持独立, 短桥删除。
// 关键: 必须在焊前原始链上判断——焊到质心后走向失真(K 会把竖线上半误接右下臂)。
//   - hub = 端点被>=2链共享; 近邻hub(<0.15字高,如X)先合并(K 两hub 0.21字高保留分开)
//   - 每个hub处, 共享链按"hub->末端整体走向"配对, cos<COS_TH 对穿 -> 合并成一条
//   - 两端都落在hub且长度<0.35字高的短桥链 -> 删除
//   - 一条链最多参与一次合并; 按 cos 从小到大贪心
// 全62字: 链数命中文泰 40/62(原19), K/k/X/x/M/W/1 交叉字拓扑全对。
function outwardDir(ch, atHub) {
  const a = atHub === 0 ? ch[0] : ch[ch.length - 1];
  const b = atHub === 0 ? ch[ch.length - 1] : ch[0];
  const dx = b[0] - a[0], dy = b[1] - a[1];
  const n = Math.hypot(dx, dy) || 1;
  return [dx / n, dy / n];
}

function weldJunctions(chains) {
  const C0 = chains.filter(c => c && c.length >= 2).map(c => c.map(p => [p[0], p[1]]));
  if (!C0.length) return C0;
  const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);
  const q = p => Math.round(p[0] * 10) + ',' + Math.round(p[1] * 10);  // 0.1 量化
  let minY = Infinity, maxY = -Infinity;
  for (const c of C0) for (const p of c) { if (p[1] < minY) minY = p[1]; if (p[1] > maxY) maxY = p[1]; }
  const gh = maxY - minY || 1;
  const COS_TH = -0.72;
  // 端点表: key -> [(chainIdx, endIdx)]
  const endmap = new Map();
  for (let i = 0; i < C0.length; i++) {
    for (const e of [0, 1]) {
      const pt = e === 0 ? C0[i][0] : C0[i][C0[i].length - 1];
      const k = q(pt);
      if (!endmap.has(k)) endmap.set(k, []);
      endmap.get(k).push([i, e]);
    }
  }
  // hub = 端点被 >=2 条不同链共享
  const hubKeys = [...endmap.entries()].filter(([k, v]) => new Set(v.map(x => x[0])).size >= 2).map(x => x[0]);
  if (!hubKeys.length) return C0;
  const parseKey = k => k.split(',').map(v => Number(v) / 10);  // 还原到真实坐标(key 是 x10 量化整数)
  // 近邻 hub 聚类
  const parent = {};
  for (const k of hubKeys) parent[k] = k;
  const find = x => { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
  const union = (a, b) => { const ra = find(a), rb = find(b); if (ra !== rb) parent[rb] = ra; };
  for (let a = 0; a < hubKeys.length; a++)
    for (let b = a + 1; b < hubKeys.length; b++) {
      const ka = parseKey(hubKeys[a]), kb = parseKey(hubKeys[b]);
      if (Math.hypot(ka[0] - kb[0], ka[1] - kb[1]) <= 0.15 * gh) union(hubKeys[a], hubKeys[b]);
    }
  const groups = new Map();
  for (const k of hubKeys) {
    const r = find(k);
    if (!groups.has(r)) groups.set(r, []);
    groups.get(r).push(k);
  }
  // 每个 hub 组的成员链(去重)
  const hubs = [];
  for (const ks of groups.values()) {
    const mem = [];
    for (const k of ks) for (const [i, e] of endmap.get(k)) if (!mem.some(x => x[0] === i)) mem.push([i, e]);
    hubs.push(mem);
  }
  // 对穿配对
  const merges = [];
  const usedPair = new Set();
  for (const mem of hubs) {
    if (mem.length < 2) continue;
    const tang = new Map();
    for (const [i, e] of mem) tang.set(i, outwardDir(C0[i], e));
    let best = null;
    for (let a = 0; a < mem.length; a++)
      for (let b = a + 1; b < mem.length; b++) {
        const i = mem[a][0], j = mem[b][0];
        const pk = Math.min(i, j) + ':' + Math.max(i, j);
        if (usedPair.has(pk)) continue;
        const t1 = tang.get(i), t2 = tang.get(j);
        const cos = t1[0] * t2[0] + t1[1] * t2[1];
        if (best === null || cos < best.cos) best = { cos, i, j, ei: mem[a][1], ej: mem[b][1] };
      }
    if (best && best.cos < COS_TH) {
      usedPair.add(Math.min(best.i, best.j) + ':' + Math.max(best.i, best.j));
      merges.push(best);
    }
  }
  merges.sort((a, b) => a.cos - b.cos);
  const consumed = new Set();
  const result = [];
  for (const mg of merges) {
    if (consumed.has(mg.i) || consumed.has(mg.j)) continue;
    const A = mg.ei === 1 ? C0[mg.i] : C0[mg.i].slice().reverse();  // A[-1]=hub
    const B = mg.ej === 0 ? C0[mg.j] : C0[mg.j].slice().reverse();  // B[0]=hub
    result.push(A.concat(B.slice(1)));
    consumed.add(mg.i); consumed.add(mg.j);
  }
  // 短桥处理: v3.12 起不再删除任何短链。
  // 原因: 早期为 K 加的"两端汇入hub的短桥删除"会误删 R/g/8 的真实笔画
  // (这些短链其实是 MAT 对同一笔画的重边/几何组成, 删掉即少线, 金样偏离达1.3)。
  // K 的伪桥已被上面的对穿合并吸收, 无需再删。全 62 字验证: 不删零变差, 修好 R/g/8。
  // 原则: 宁可多一条链, 绝不删真实几何。
  for (let i = 0; i < C0.length; i++) {
    if (consumed.has(i)) continue;
    result.push(C0[i]);
  }
  return result;
}


// v3.12: 补回独立小闭合框(如 i/j 上方的点)的中轴短线。
// flo-mat 的 SAT 剪枝对这些与主体分离的小框不生成中轴, 但文泰会给它一条短竖线。
// 判据(普适几何, 不按字形): hole 的 y 范围与 outer 完全分离, 且宽高都 < 0.3 字高。
// 纯增加, 不删任何已有链。全 62 字验证仅 i/j 命中, 零误伤。
function addDetachedDots(chains, outer, holes) {
  if (!holes || !holes.length) return chains;
  const oy = outer.map(p => p[1]);
  const oMinY = Math.min.apply(null, oy), oMaxY = Math.max.apply(null, oy);
  let gy0 = Infinity, gy1 = -Infinity;
  for (const c of chains) for (const p of c) { if (p[1] < gy0) gy0 = p[1]; if (p[1] > gy1) gy1 = p[1]; }
  const gh = (gy1 - gy0) || (oMaxY - oMinY) || 1;
  const add = [];
  for (const h of holes) {
    if (!h || h.length < 3) continue;
    const xs = h.map(p => p[0]), ys = h.map(p => p[1]);
    const hx0 = Math.min.apply(null, xs), hx1 = Math.max.apply(null, xs);
    const hy0 = Math.min.apply(null, ys), hy1 = Math.max.apply(null, ys);
    const w = hx1 - hx0, hh = hy1 - hy0;
    if (w > 0.3 * gh || hh > 0.3 * gh) continue;
    // 与主体外轮廓 y 完全分离
    const separated = (hy0 > oMaxY + 1e-6) || (hy1 < oMinY - 1e-6);
    if (!separated) continue;
    const cx = (hx0 + hx1) / 2;
    const pad = 0.2 * hh;
    add.push([[cx, hy0 + pad], [cx, hy1 - pad]]);
  }
  return chains.concat(add);
}

// v3.13-fix1 (2026-12-14): 端点邻域吸附——修复"小写 x 中心未连接"。
// 背景：weldJunctions 的 hub 判定依赖 round(x*10) 精确同格 key。小写 x 中心
// 两条臂端点 (138.7566,3.2512)/(138.7493,3.3614) 相距 0.11(字高1.7%)，
// 却落到 1388,33 与 1387,34 两个不同格，且各只被1条链占用 → 不算 hub → 不焊 → 留缝。
// 做法：把相距 < NEAR(0.025字高) 且被>=2条链共享的端点统一到质心。
// 纯焊接，不删任何链、不改拓扑，端点移动 <= 0.025字高（形状不变）。
// 字体无关、字号无关（阈值按字高归一化）。
function snapNearEndpoints(chains) {
  if (!chains || chains.length < 2) return chains;
  let mnY = Infinity, mxY = -Infinity;
  for (const c of chains) for (const p of c) {
    if (p[1] < mnY) mnY = p[1];
    if (p[1] > mxY) mxY = p[1];
  }
  const gh = Math.max(1e-9, mxY - mnY);
  const NEAR = 0.025 * gh;
  // 端点表（只收链首尾）
  const ends = [];
  for (let i = 0; i < chains.length; i++) {
    if (!chains[i] || chains[i].length < 2) continue;
    ends.push({ ci: i, at: 0, p: chains[i][0] });
    ends.push({ ci: i, at: 1, p: chains[i][chains[i].length - 1] });
  }
  if (ends.length < 2) return chains;
  // 并查集近邻聚类
  const par = ends.map((_, i) => i);
  const find = x => { while (par[x] !== x) { par[x] = par[par[x]]; x = par[x]; } return x; };
  const uni = (a, b) => { const ra = find(a), rb = find(b); if (ra !== rb) par[rb] = ra; };
  for (let a = 0; a < ends.length; a++)
    for (let b = a + 1; b < ends.length; b++) {
      if (ends[a].ci === ends[b].ci) continue; // 同链两端不聚
      const dx = ends[a].p[0] - ends[b].p[0], dy = ends[a].p[1] - ends[b].p[1];
      if (Math.hypot(dx, dy) <= NEAR) uni(a, b);
    }
  // 被>=2条不同链共享的簇 -> 全体端点吸附到质心
  const groups = new Map();
  for (let i = 0; i < ends.length; i++) {
    const r = find(i);
    if (!groups.has(r)) groups.set(r, []);
    groups.get(r).push(i);
  }
  for (const mem of groups.values()) {
    if (new Set(mem.map(mi => ends[mi].ci)).size < 2) continue;
    let sx = 0, sy = 0;
    for (const mi of mem) { sx += ends[mi].p[0]; sy += ends[mi].p[1]; }
    const cxp = sx / mem.length, cyp = sy / mem.length;
    for (const mi of mem) {
      const e = ends[mi];
      if (e.at === 0) chains[e.ci][0] = [cxp, cyp];
      else chains[e.ci][chains[e.ci].length - 1] = [cxp, cyp];
    }
  }
  return chains;
}

// [DEPRECATED / DO NOT USE - v3.14 撤销] 下面这个 removeHubShortLinks 函数已废弃。
// 实机(11.dxf)证明它删掉的 X 短桥/Q 短链都是金样真实几何, 造成"Q没连上/X交叉点不到位"。
// 保留函数体仅供审计追溯, 主循环已不再调用。任何情况下都不要重新启用。
// ---- 以下为 v3.13 原始注释 ----
// v3.13-fix2/3 (2026-12-14): 删除"两端都汇入hub的短链"——X跨接短桥 + Q重边。
// 字体/字号无关判据（长度按本字字高归一化）：
//   - 候选: 链长 < 0.15*字高 且 链两端都落在其它链的端点(hub) 且 本链点数少(近似直线)
//   - 重边(Q): 两端都落在同一条其它链上 -> 删短链, 长链保留
//   - 跨接桥(X): 两端分别落在两条其它链上 -> 删短桥, 把两条主链端点焊到桥的中点
// 隔离性(全62字实测): 只命中 X短桥(0.079字高) 与 Q重边(0.064字高)。
// 不误伤: B中横(0.3字高,超阈值)、i/j点(两端cnt=1,非hub)、各真实笔画端点(cnt=1端)。
function removeHubShortLinks(chains, rings) {
  if (!chains || chains.length < 3) return chains;
  // 本字字高: 优先 rings, 回退链点
  let mnY = Infinity, mxY = -Infinity;
  for (const r of rings) for (const p of r) {
    if (p[1] < mnY) mnY = p[1];
    if (p[1] > mxY) mxY = p[1];
  }
  if (!(mxY > mnY)) for (const c of chains) for (const p of c) {
    if (p[1] < mnY) mnY = p[1];
    if (p[1] > mxY) mxY = p[1];
  }
  const gh = Math.max(1e-9, mxY - mnY);
  const q = p => Math.round(p[0] * 10) + ',' + Math.round(p[1] * 10);
  const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);
  // 端点出现次数（hub = 被>=2条链共享）
  const cnt = new Map();
  for (const c of chains) for (const pt of [c[0], c[c.length - 1]]) {
    const k = q(pt); cnt.set(k, (cnt.get(k) || 0) + 1);
  }
  const toDel = new Set();
  const welds = [];  // [chainIdx, endIdx, targetPoint]
  for (let i = 0; i < chains.length; i++) {
    const ch = chains[i];
    if (ch.length < 2) continue;
    const L = chainLength(ch);
    if (L >= 0.15 * gh) continue;
    const k0 = q(ch[0]), k1 = q(ch[ch.length - 1]);
    if ((cnt.get(k0) || 0) < 2 || (cnt.get(k1) || 0) < 2) continue;
    // 找端点重合的其它链
    const hitStart = [], hitEnd = [];
    for (let j = 0; j < chains.length; j++) {
      if (j === i) continue;
      const c2 = chains[j];
      if (q(c2[0]) === k0 || q(c2[c2.length - 1]) === k0) hitStart.push(j);
      if (q(c2[0]) === k1 || q(c2[c2.length - 1]) === k1) hitEnd.push(j);
    }
    if (!hitStart.length || !hitEnd.length) continue;
    // 重边: 两端落在同一条其它链 -> 只删短链
    const same = hitStart.find(j => hitEnd.includes(j));
    if (same !== undefined) { toDel.add(i); continue; }
    // 跨接桥: 两端分别落在两条其它链 -> 删桥 + 焊端点
    const a = hitStart[0], b = hitEnd[0];
    const mid = [(ch[0][0] + ch[ch.length - 1][0]) / 2, (ch[0][1] + ch[ch.length - 1][1]) / 2];
    // 把 a 链中等于 k0 的端点、b 链中等于 k1 的端点焊到 mid
    for (const [j, kk] of [[a, k0], [b, k1]]) {
      const c2 = chains[j];
      if (q(c2[0]) === kk) welds.push([j, 0, mid]);
      else if (q(c2[c2.length - 1]) === kk) welds.push([j, c2.length - 1, mid]);
    }
    toDel.add(i);
  }
  for (const [j, e, pt] of welds) {
    if (e === 0) chains[j][0] = [pt[0], pt[1]];
    else chains[j][chains[j].length - 1] = [pt[0], pt[1]];
  }
  if (!toDel.size) return chains;
  return chains.filter((_, i) => !toDel.has(i));
}

// v3.15-fixDX (2026-12-14): 删除"重复短段"——X中心双线 / Q圈尾分叉。
// 根因(用户11张截图+12.dxf逐点证实): 同一段几何被MAT生成两次。
//   X: 贯穿链10.00内部已有中心竖直段, 又单独生成0.795短桥 -> 双线。
//   Q: 尾巴链3.19已连接圈两端, 又单独生成0.705闭合段 -> 圈尾三线交汇分叉。
// 判据(全62字隔离性实测: 只命中这2条, i/j点+B中横不误伤):
//   短链S长<0.15字高, 且存在更长链C(>2*S长)使S两端到C折线距离都<0.03字高 -> S是重复段。
// 修复(关键, 与失败的v3.13不同): 删S后, 把其它链上"端点与S端点重合"者,
//   吸附到宿主链C上的最近点(移动0.03~0.04字高, 形状不变), 而非S自身中点(移动0.4, 变形)。
function removeDuplicateSpan(chains, rings) {
  if (!chains || chains.length < 3) return chains;
  let mnY = Infinity, mxY = -Infinity;
  for (const r of rings) for (const p of r) {
    if (p[1] < mnY) mnY = p[1];
    if (p[1] > mxY) mxY = p[1];
  }
  if (!(mxY > mnY)) for (const c of chains) for (const p of c) {
    if (p[1] < mnY) mnY = p[1];
    if (p[1] > mxY) mxY = p[1];
  }
  const gh = Math.max(1e-9, mxY - mnY);
  const TOL = 0.03 * gh;
  const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);
  // 点到折线最近点
  const nearestOn = (pt, poly) => {
    if (!pt || !poly || poly.length < 1) return { d: 1e9, p: null };
    let best = 1e9, bp = null;
    for (let k = 0; k < poly.length - 1; k++) {
      const a = poly[k], b = poly[k + 1];
      const dx = b[0] - a[0], dy = b[1] - a[1], L2 = dx * dx + dy * dy;
      let t = L2 < 1e-12 ? 0 : ((pt[0] - a[0]) * dx + (pt[1] - a[1]) * dy) / L2;
      t = Math.max(0, Math.min(1, t));
      const q = [a[0] + t * dx, a[1] + t * dy];
      const d = dist(pt, q);
      if (d < best) { best = d; bp = q; }
    }
    if (poly.length === 1) { const d = dist(pt, poly[0]); if (d < best) { best = d; bp = poly[0]; } }
    return { d: best, p: bp };
  };
  const toDel = new Set();
  const welds = []; // [chainIdx, endIdx, targetPoint]
  for (let i = 0; i < chains.length; i++) {
    const S = chains[i];
    if (!S || S.length < 2) continue;
    const L = chainLength(S);
    if (L >= 0.15 * gh) continue;
    // 找宿主链C: 两端到C折线距离都<TOL, 且C更长
    let host = -1;
    for (let j = 0; j < chains.length; j++) {
      if (j === i) continue;
      const C = chains[j];
      if (!C || C.length < 2) continue;
      if (chainLength(C) <= 2 * L) continue;
      if (nearestOn(S[0], C).d < TOL && nearestOn(S[S.length - 1], C).d < TOL) { host = j; break; }
    }
    if (host < 0) continue;
    const C = chains[host];
    // 把其它链上与S端点重合的端点, 吸附到C上的最近点(不是S中点!)
    for (const e of [S[0], S[S.length - 1]]) {
      const np = nearestOn(e, C);
      if (!np.p) continue;
      for (let k = 0; k < chains.length; k++) {
        if (k === i || k === host) continue;
        const D = chains[k];
        if (dist(D[0], e) < 1e-6) welds.push([k, 0, np.p]);
        if (dist(D[D.length - 1], e) < 1e-6) welds.push([k, D.length - 1, np.p]);
      }
    }
    toDel.add(i);
  }
  for (const [k, e, p] of welds) {
    if (e === 0) chains[k][0] = [p[0], p[1]];
    else chains[k][chains[k].length - 1] = [p[0], p[1]];
  }
  if (!toDel.size) return chains;
  return chains.filter((_, i) => !toDel.has(i));
}

// v3.16 (K/x overshoot): 截掉末端"贴着轮廓斜爬"的过冲尾巴。
// 判据(全部按字高gh归一, 字体/字号无关, 由金样反推):
//   链末端距轮廓 < TAIL(0.048) => 疑似过冲尾;
//   从末端往回,d距逐步爬升到局部峰(再往里进入平台/下降);
//   峰前有 >=PLATMIN(5) 个连续点 |d-峰|<PLAT(0.010) => 主干平台, 确认是尾;
//   仅截这一端到峰点, 不删链、不动另一端、不动交汇点。
// 排除: 数字1(末端d≈0.065>TAIL, 用户要求保留)、G/9(爬升即降无平台)。
// 峰点即文泰端点水位(K≈0.063gh, x≈0.086gh, k≈0.057gh), 实测离金样0.000。
function retractOvershootTails(chains, rings) {
  if (!chains.length || !rings.length) return chains;
  const gh = glyphHeight(rings, chains);
  const TAIL = 0.048, PLAT = 0.010, PLATMIN = 5, MAXR = 0.34;  // MAXR放宽容纳小写x左下缓降尾; 数字1靠方向判据排除
  const RISE = 0.010, DROPEPS = 0.0015;
  const out = [];
  for (const original of chains) {
    if (original.length < 8) { out.push(original); continue; }
    let cur = original.map(p => [p[0], p[1]]);
    for (const atEnd of [true, false]) {
      const seq = atEnd ? cur.slice().reverse() : cur;
      const ds = seq.map(p => distToRings(p, rings) / gh);
      if (ds[0] >= TAIL) continue;
      // 找局部峰: 往回爬升到峰值; 峰后若出现下降 或 进入长平台, 都锁定峰点。
      // 关键: 必须先上升够RISE且真的见到拐点, 一路单调爬升(数字1)不算 -> 排除误伤。
      let peakK = 1, peakD = ds[1], cut = -1, tail = 0, risen = false, plateau = 0;
      for (let k = 1; k < seq.length; k++) {
        tail += Math.hypot(seq[k][0]-seq[k-1][0], seq[k][1]-seq[k-1][1]);
        if (tail > MAXR*gh) break;                 // 没等到拐点就放弃(排除数字1长钩)
        if (ds[k] > peakD + 1e-9) { peakD = ds[k]; peakK = k; plateau = 0; }
        if (peakD - ds[0] >= RISE) risen = true;
        if (!risen) continue;
        if (peakD - ds[k] > DROPEPS) { cut = peakK; break; }       // 峰后下降
        if (Math.abs(ds[k]-peakD) < 0.0015) {                       // 峰后平台
          plateau++;
          if (plateau >= PLATMIN) { cut = peakK; break; }
        } else plateau = 0;
      }
      if (cut < 1 || cut > (seq.length-1)*0.4) continue;
      // 方向判据: 过冲尾是斜臂(|dx|/|dy|>0.8); 数字1顶端是竖钩(≈0.36)->排除。
      const pdx = Math.abs(seq[cut][0]-seq[0][0]), pdy = Math.abs(seq[cut][1]-seq[0][1]);
      if (pdx < 0.8 * pdy) continue;
      // 峰前平台: 往里连续PLATMIN点 |d-峰|<PLAT
      let plat = 0;
      for (let k = cut+1; k < Math.min(seq.length, cut+PLATMIN+6); k++) {
        if (Math.abs(ds[k]-peakD) < PLAT) plat++; else break;
      }
      if (plat < PLATMIN) continue;
      // 截到峰点(保留峰点及其往里部分)
      const trimmed = seq.slice(cut);
      cur = atEnd ? trimmed.reverse() : trimmed;
    }
    if (cur.length >= 2 && chainLength(cur) > 1e-6) out.push(cur);
  }
  return out;
}

const input = JSON.parse(await readStdin());
const satScale = input.sat || 1.3;
const samples = input.samples || 8;
const out = [];
for (const g of input.glyphs || []) {
  let path = pathFromRing(g.outer);
  for (const h of g.holes || []) path += ' ' + pathFromRing(h);
  let mats;
  try { mats = findMats(getPathsFromStr(path), samples); }
  catch (e) { continue; }
  const sats = mats.map(m => { try { return toScaleAxis(m, satScale); } catch (e) { return m; } });
  const beziers = [];
  for (const m of sats) {
    if (!m.cpNode) continue;
    traverseEdges(m.cpNode, cp => {
      if (isTerminating(cp)) return;
      const b = getMatCurveToNext(cp);
      if (b) {
        // flo-mat returns an array of Bezier curves for one MAT edge.
        for (const one of b) beziers.push(one);
      }
    });
  }
  const rings = [g.outer].concat(g.holes || []);
  let chains = weldJunctions(buildChains(beziers, samples));
  chains = retractOutlineHuggingEnds(chains, rings);
  chains = addDetachedDots(chains, g.outer, g.holes || []);
  // v3.14: 撤销 v3.13-fix2/3。经10.dxf/11.dxf实机比对证明: X的0.795短桥
  // (离金样0.0009字高)与Q的0.70短链(闭合圈的一段)均为金样真实几何, 不是多余线。
  // 删除它们导致 Q圈开口、X交叉点移位(用户实测"Q没连上/X交叉点不到位")。
  // 保持v3.12原样保留这两段几何, 链数恢复144。仅保留fix1(小写x中心焊接)。
  chains = removeDuplicateSpan(chains, rings);  // v3.15: 删X中心双线/Q圈尾分叉的重复短段
  chains = retractOvershootTails(chains, rings); // v3.16: 截K/k/x贴轮廓过冲尾(只截自由端, 不删链)
  chains = snapNearEndpoints(chains);   // v3.13-fix1: 近邻端点焊成一点(小写x中心), 保留
  for (const ch of chains) out.push(ch);
}
process.stdout.write(JSON.stringify({chains: out, runner: "FLO-MAT-RUNNER-v3.17 2026-12-14 (retractOvershootTails MAXR 0.22->0.34: also trims lowercase-x left-bottom slowly-descending tail (was missed because drop<0.0015/step and MAXR exhausted before cut) to its clearance peak=gold endpoint; only chain 113 changed, digit-1/G/9 intact. keeps v3.16 K/k/x + v3.15 dedup + v3.13 x-center weld) based on v3.16"}));
