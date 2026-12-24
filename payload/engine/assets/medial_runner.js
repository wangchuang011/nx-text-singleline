// jspoly 线段 Voronoi 中轴 runner。
// 输入: stdin JSON {scale, glyphs:[{outer:[[x,y]..], holes:[[[x,y]..]..]}]}
// 输出: stdout JSON {chains:[[[x,y]..]..]}  (原始几何单位)
const fs = require('fs');
global.JSPoly = require('./jspoly.js').jspoly;
const JP = global.JSPoly;

const raw = fs.readFileSync(0, 'utf8');
const input = JSON.parse(raw);
const SCALE = input.scale || 1000;
const FA = input.filter_angle || 2.356; // 默认 135°

function conv(pts) {
  return pts.map(p => ({ x: Math.round(p[0] * SCALE), y: Math.round(p[1] * SCALE) }));
}

function dedupAndGraph(segs, Q) {
  const pts = [], idx = new Map(), rad = [], seen = new Set(), edges = [];
  function gid(p, r) {
    const k = Math.round(p.x * Q) + ',' + Math.round(p.y * Q);
    let id = idx.get(k);
    if (id === undefined) { id = pts.length; idx.set(k, id); pts.push(p); rad.push(r); }
    else if (r > rad[id]) rad[id] = r;
    return id;
  }
  for (const s of segs) {
    const a = gid(s.point0, s.point0.radius || 0);
    const b = gid(s.point1, s.point1.radius || 0);
    if (a === b) continue;
    const key = Math.min(a,b) + ',' + Math.max(a,b);
    if (seen.has(key)) continue;
    seen.add(key); edges.push([a,b]);
  }
  return {pts, rad, edges};
}

function arcLen(ring, p, q) {
  // 环上 p,q 的最短弧长（沿折线累加）
  const n = ring.length;
  let total = 0, sp = Infinity, sq = Infinity, cur = 0;
  for (let i = 0; i < n; i++) {
    const a = ring[i], b = ring[(i+1)%n];
    const segLen = Math.hypot(b.x-a.x, b.y-a.y);
    // 点到折线段的最近弧长位置
    function proj(pt) {
      const dx=b.x-a.x, dy=b.y-a.y, L2=dx*dx+dy*dy;
      let t = L2>0 ? ((pt.x-a.x)*dx+(pt.y-a.y)*dy)/L2 : 0;
      t = Math.max(0, Math.min(1, t));
      return cur + t*segLen;
    }
    const ap = proj(p), aq = proj(q);
    if (ap < sp) sp = ap;
    if (aq < sq) sq = aq;
    cur += segLen; total += segLen;
  }
  const gap = Math.abs(sp - sq);
  return Math.min(gap, total - gap);
}

function pruneSpikes(segs, rings, tau) {
  const g = dedupAndGraph(segs, 1e5);
  const {pts, rad, edges} = g;
  const alive = new Set(edges.map((_,i)=>i));
  for (let iter=0; iter<200; iter++) {
    const adj = new Map();
    for (const ei of alive) {
      const [a,b] = edges[ei];
      if (!adj.has(a)) adj.set(a, []); if (!adj.has(b)) adj.set(b, []);
      adj.get(a).push(ei); adj.get(b).push(ei);
    }
    const leaves = [...adj.keys()].filter(n=>adj.get(n).length===1);
    // 连通分量大小
    const compSize = new Map(), visit = new Set();
    for (const ei of alive) {
      if (visit.has(ei)) continue;
      const stack=[ei], comp=[];
      while (stack.length) {
        const x=stack.pop();
        if (visit.has(x)||!alive.has(x))continue;
        visit.add(x);comp.push(x);
        const [a,b]=edges[x];
        for (const y of (adj.get(a)||[]).concat(adj.get(b)||[])) if(!visit.has(y))stack.push(y);
      }
      for(const x of comp)compSize.set(x,comp.length);
    }
    let best=null;
    for (const leaf of leaves) {
      // 沿链走到 degree!=2
      const chain=[];let node=leaf, prev=-1;
      while(true){
        const nb=(adj.get(node)||[]).filter(e=>e!==prev);
        if(nb.length!==1)break;
        const ei=nb[0];chain.push(ei);
        const [a,b]=edges[ei];const nxt=(a===node)?b:a;
        node=nxt;prev=ei;
        if((adj.get(node)||[]).length!==2)break;
      }
      if(!chain.length)continue;
      const chord=2*rad[node];
      if(chord<=1e-9)continue;
      let arc=Infinity;
      for(const ring of rings){const a=arcLen(ring,pts[leaf],pts[node]);if(a<arc)arc=a;}
      if(!isFinite(arc))continue;
      const beta=arc/chord;
      if(beta<tau && chain.some(e=>(compSize.get(e)||0)>1)){
        if(best===null||beta<best.beta)best={beta,chain};
      }
    }
    if(!best)break;
    for(const ei of best.chain)alive.delete(ei);
  }
  const out=[];
  for(const ei of [...alive].sort((a,b)=>a-b)){
    const [a,b]=edges[ei];
    out.push({a:pts[a],b:pts[b]});
  }
  return out;
}

function chainSegments(segEdges, Q=1e5) {
  // segEdges: [{a:[x,y], b:[x,y]}]，均为原几何单位
  const pts=[], idx=new Map(), edges=[], seen=new Set();
  function gid(p){
    const k=Math.round(p[0]*Q)+','+Math.round(p[1]*Q);
    let id=idx.get(k);
    if(id===undefined){id=pts.length;idx.set(k,id);pts.push([p[0],p[1]]);}
    return id;
  }
  for(const s of segEdges){
    const a=gid(s.a),b=gid(s.b);
    if(a===b)continue;
    const key=Math.min(a,b)+','+Math.max(a,b);
    if(seen.has(key))continue;
    seen.add(key);edges.push([a,b]);
  }
  const adj = new Map();
  edges.forEach(([a,b],i)=>{
    if(!adj.has(a))adj.set(a,[]);if(!adj.has(b))adj.set(b,[]);
    adj.get(a).push(i);adj.get(b).push(i);
  });
  const used=new Set(), chains=[];
  function walk(start, ei){
    const ch=[start];used.add(ei);
    const [a,b]=edges[ei];let cur=(a===start)?b:a;
    ch.push(cur);
    while((adj.get(cur)||[]).length===2){
      const nxt=(adj.get(cur)||[]).filter(x=>x!==ei&&!used.has(x));
      if(!nxt.length)break;
      const e2=nxt[0];used.add(e2);
      const [a2,b2]=edges[e2];const nn=(a2===cur)?b2:a2;
      ch.push(nn);cur=nn;ei=e2;
    }
    return ch;
  }
  for(const n of adj.keys()){
    if((adj.get(n)||[]).length!==2){
      for(const ei of adj.get(n))if(!used.has(ei))chains.push(walk(n,ei));
    }
  }
  for(let ei=0;ei<edges.length;ei++)if(!used.has(ei)){
    const [a,b]=edges[ei];used.add(ei);chains.push(walk(a,ei));
  }
  return chains.map(ch=>ch.map(i=>[pts[i][0], pts[i][1]]));
}

const out = {chains: []};
for (const glyph of input.glyphs || []) {
  const boundary = conv(glyph.outer);
  const holes = (glyph.holes||[]).map(conv);
  let segs;
  try {
    segs = JP.construct_medial_axis(boundary, holes, 0.1,
      JP.parabola_discretization_method.CENTRAL_ANGLE, FA);
  } catch (e) { continue; }
  if (!segs || segs.length < 2) continue;
  const rings = [boundary].concat(holes);
  const pruned = pruneSpikes(segs, rings, input.tau || 1.03);
  const chains = chainSegments(pruned.map(s => ({
    a:[s.a.x/SCALE, s.a.y/SCALE], b:[s.b.x/SCALE, s.b.y/SCALE]
  })));
  for (const ch of chains) {
    if (ch.length >= 2) out.chains.push(ch);
  }
}
process.stdout.write(JSON.stringify(out));
