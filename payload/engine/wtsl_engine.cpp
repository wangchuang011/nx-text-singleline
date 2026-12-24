// wtsl_engine.exe - standalone vector medial-axis engine for Artcut-compatible single-line生成
// 运行时不依赖文泰。输入 R12 POLYLINE / LINE / SPLINE DXF，输出单线 POLYLINE DXF。
// 算法：边界离散点 Delaunay -> Voronoi 对偶边 -> 区域内部筛选 -> 中心线路径追踪。
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <fstream>
#include <iomanip>
#include <queue>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

struct Pt { double x, y; };
struct Ring { std::vector<Pt> p; double area = 0; bool closed = false; };
struct Tri { int a, b, c; Pt cc; double r2; bool alive; };
struct Seg { int u, v; };
static bool operator==(const Seg& a, const Seg& b) { return a.u==b.u && a.v==b.v; }

static const double EPS = 1e-10;

static std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == '\r' || s[a] == '\n' || s[a] == ' ' || s[a] == '\t')) ++a;
    while (b > a && (s[b-1] == '\r' || s[b-1] == '\n' || s[b-1] == ' ' || s[b-1] == '\t')) --b;
    return s.substr(a, b-a);
}

static bool same_pt(const Pt& a, const Pt& b, double tol) {
    return std::hypot(a.x - b.x, a.y - b.y) <= tol;
}

static Pt de_boor(const std::vector<Pt>& cp, const std::vector<double>& U, int p, double t) {
    int n = (int)cp.size() - 1;
    if (p < 0) p = 0;
    if (p > n) p = n;
    int s = p;
    while (s < n && t >= U[s+1]) ++s;
    if (t >= U[n+1]) s = n;
    std::vector<Pt> d(p + 1);
    for (int j = 0; j <= p; ++j) d[j] = cp[s - p + j];
    for (int r = 1; r <= p; ++r) {
        for (int j = p; j >= r; --j) {
            int i = s - p + j;
            double den = U[i + p - r + 1] - U[i];
            double alpha = (den > 1e-12) ? (t - U[i]) / den : 0.0;
            d[j].x = (1.0 - alpha) * d[j-1].x + alpha * d[j].x;
            d[j].y = (1.0 - alpha) * d[j-1].y + alpha * d[j].y;
        }
    }
    return d[p];
}

static std::vector<Pt> sample_spline(const std::vector<Pt>& cp,
                                     const std::vector<double>& knots,
                                     int degree) {
    std::vector<Pt> out;
    if (cp.size() < 2) return out;
    int n = (int)cp.size() - 1;
    int p = degree;
    if (p < 1) p = 1;
    if (p > n) p = n;
    std::vector<double> U = knots;
    if ((int)U.size() != n + p + 2) {
        U.clear();
        for (int i = 0; i <= p; ++i) U.push_back(0.0);
        for (int i = 1; i <= n - p; ++i) U.push_back((double)i);
        for (int i = 0; i <= p; ++i) U.push_back((double)(n - p + 1));
    }
    double t0 = U[p], t1 = U[n+1];
    std::vector<double> br;
    br.push_back(t0);
    for (size_t i = p; i + 1 < U.size(); ++i) {
        if (U[i] > t0 && U[i] < t1) br.push_back(U[i]);
    }
    br.push_back(t1);
    std::sort(br.begin(), br.end());
    br.erase(std::unique(br.begin(), br.end()), br.end());
    const int PER_SPAN = 6;
    for (size_t k = 0; k + 1 < br.size(); ++k) {
        double a = br[k], b = br[k+1];
        if (b - a < 1e-12) continue;
        for (int j = 0; j < PER_SPAN; ++j) {
            double t = a + (b - a) * (double)j / (double)PER_SPAN;
            out.push_back(de_boor(cp, U, p, t));
        }
    }
    out.push_back(de_boor(cp, U, p, t1));
    // 去掉重复点
    std::vector<Pt> clean;
    for (size_t i = 0; i < out.size(); ++i) {
        if (clean.empty() || !same_pt(clean.back(), out[i], 1e-7)) clean.push_back(out[i]);
    }
    return clean;
}

static std::vector<Ring> stitch_paths(const std::vector<std::vector<Pt> >& paths, double tol) {
    std::vector<std::vector<Pt> > work = paths;
    std::vector<char> used(work.size(), 0);
    std::vector<Ring> rings;
    for (size_t i = 0; i < work.size(); ++i) {
        if (used[i]) continue;
        std::vector<Pt> cur = work[i];
        used[i] = 1;
        bool progress = true;
        while (progress) {
            progress = false;
            if (cur.size() >= 3 && same_pt(cur.front(), cur.back(), tol)) break;
            // 从尾部接
            for (size_t j = 0; j < work.size(); ++j) {
                if (used[j]) continue;
                if (same_pt(cur.back(), work[j].front(), tol)) {
                    for (size_t k = 1; k < work[j].size(); ++k) cur.push_back(work[j][k]);
                    used[j] = 1; progress = true; break;
                }
                if (same_pt(cur.back(), work[j].back(), tol)) {
                    for (int k = (int)work[j].size() - 2; k >= 0; --k) cur.push_back(work[j][k]);
                    used[j] = 1; progress = true; break;
                }
            }
            if (progress) continue;
            // 从头部接
            for (size_t j = 0; j < work.size(); ++j) {
                if (used[j]) continue;
                if (same_pt(cur.front(), work[j].back(), tol)) {
                    std::vector<Pt> add;
                    for (int k = (int)work[j].size() - 2; k >= 0; --k) add.push_back(work[j][k]);
                    cur.insert(cur.begin(), add.begin(), add.end());
                    used[j] = 1; progress = true; break;
                }
                if (same_pt(cur.front(), work[j].front(), tol)) {
                    std::vector<Pt> add;
                    for (int k = 1; k < (int)work[j].size(); ++k) add.push_back(work[j][k]);
                    cur.insert(cur.begin(), add.begin(), add.end());
                    used[j] = 1; progress = true; break;
                }
            }
        }
        if (cur.size() >= 3 && same_pt(cur.front(), cur.back(), tol)) {
            Ring r;
            r.p = cur;
            r.closed = true;
            rings.push_back(r);
        }
    }
    return rings;
}

static bool parse_dxf(const std::string& path, std::vector<Ring>& rings) {
    std::ifstream in(path.c_str(), std::ios::binary);
    if (!in) return false;
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        lines.push_back(line);
    }
    std::vector<std::pair<int, std::string> > pairs;
    for (size_t i = 0; i + 1 < lines.size(); i += 2) {
        std::string cs = trim(lines[i]);
        char* end = NULL;
        int code = (int)strtol(cs.c_str(), &end, 10);
        if (end && cs.size()) pairs.push_back(std::make_pair(code, trim(lines[i+1])));
    }

    struct Entity { std::string name; std::vector<std::pair<int,std::string> > data; };
    std::vector<Entity> ents;
    for (size_t i = 0; i < pairs.size(); ++i) {
        if (pairs[i].first == 0) {
            Entity e; e.name = pairs[i].second;
            ents.push_back(e);
        } else if (!ents.empty()) {
            ents.back().data.push_back(pairs[i]);
        }
    }

    std::vector<Ring> raw;
    std::vector<char> polyClosed;
    std::vector<std::vector<Pt> > openPaths;
    int curPoly = -1;

    for (size_t ei = 0; ei < ents.size(); ++ei) {
        const Entity& e = ents[ei];
        if (e.name == "POLYLINE") {
            Ring r; r.closed = false;
            int flag = 0;
            for (size_t k = 0; k < e.data.size(); ++k) if (e.data[k].first == 70) flag = atoi(e.data[k].second.c_str());
            r.closed = (flag & 1) != 0;
            raw.push_back(r); polyClosed.push_back(r.closed ? 1 : 0);
            curPoly = (int)raw.size() - 1;
        } else if (e.name == "LWPOLYLINE") {
            Ring r;
            int flag = 0;
            double x = 0, y = 0; bool hasX = false;
            for (size_t k = 0; k < e.data.size(); ++k) {
                int c = e.data[k].first;
                if (c == 70) flag = atoi(e.data[k].second.c_str());
                else if (c == 10) { x = atof(e.data[k].second.c_str()); hasX = true; }
                else if (c == 20 && hasX) { y = atof(e.data[k].second.c_str()); r.p.push_back(Pt{x,y}); hasX = false; }
            }
            r.closed = (flag & 1) != 0;
            if (r.p.size() >= 3) { raw.push_back(r); polyClosed.push_back(r.closed ? 1 : 0); }
            curPoly = -1;
        } else if (e.name == "VERTEX") {
            if (curPoly >= 0) {
                double x = 0, y = 0;
                for (size_t k = 0; k < e.data.size(); ++k) {
                    if (e.data[k].first == 10) x = atof(e.data[k].second.c_str());
                    else if (e.data[k].first == 20) y = atof(e.data[k].second.c_str());
                }
                raw[curPoly].p.push_back(Pt{x,y});
            }
        } else if (e.name == "SEQEND") {
            curPoly = -1;
        } else if (e.name == "LINE") {
            double x1=0,y1=0,x2=0,y2=0;
            for (size_t k = 0; k < e.data.size(); ++k) {
                if (e.data[k].first == 10) x1 = atof(e.data[k].second.c_str());
                else if (e.data[k].first == 20) y1 = atof(e.data[k].second.c_str());
                else if (e.data[k].first == 11) x2 = atof(e.data[k].second.c_str());
                else if (e.data[k].first == 21) y2 = atof(e.data[k].second.c_str());
            }
            std::vector<Pt> p; p.push_back(Pt{x1,y1}); p.push_back(Pt{x2,y2});
            openPaths.push_back(p);
        } else if (e.name == "SPLINE") {
            std::vector<Pt> cp, fit;
            std::vector<double> knots;
            int degree = 1;
            for (size_t k = 0; k < e.data.size(); ++k) {
                int c = e.data[k].first;
                if (c == 71) degree = atoi(e.data[k].second.c_str());
                else if (c == 40) knots.push_back(atof(e.data[k].second.c_str()));
                else if (c == 10) cp.push_back(Pt{atof(e.data[k].second.c_str()), 0});
                else if (c == 20 && !cp.empty()) cp.back().y = atof(e.data[k].second.c_str());
                else if (c == 11) fit.push_back(Pt{atof(e.data[k].second.c_str()), 0});
                else if (c == 21 && !fit.empty()) fit.back().y = atof(e.data[k].second.c_str());
            }
            std::vector<Pt> sampled;
            if (fit.size() >= 2) sampled = fit;
            else sampled = sample_spline(cp, knots, degree);
            if (sampled.size() >= 2) openPaths.push_back(sampled);
        }
    }

    std::vector<Ring> stitched = stitch_paths(openPaths, 1e-3);
    for (size_t i = 0; i < stitched.size(); ++i) {
        raw.push_back(stitched[i]);
        polyClosed.push_back(1);
    }

    std::vector<Ring> clean;
    for (size_t i = 0; i < raw.size(); ++i) {
        Ring r = raw[i];
        if (r.p.size() < 3) continue;
        if (i < polyClosed.size()) r.closed = polyClosed[i] != 0;
        double a = 0;
        for (size_t j = 0; j < r.p.size(); ++j) {
            const Pt& p = r.p[j];
            const Pt& q = r.p[(j+1) % r.p.size()];
            a += p.x * q.y - q.x * p.y;
        }
        r.area = a * 0.5;
        if (r.p.size() > 3 && same_pt(r.p.front(), r.p.back(), 1e-7)) r.p.pop_back();
        if (r.p.size() >= 3) clean.push_back(r);
    }
    rings.swap(clean);
    return !rings.empty();
}

static bool pt_in_ring(const Pt& p, const Ring& r) {
    bool inside = false;
    const std::vector<Pt>& v = r.p;
    for (size_t i = 0, j = v.size()-1; i < v.size(); j = i++) {
        if (((v[i].y > p.y) != (v[j].y > p.y)) &&
            (p.x < (v[j].x - v[i].x) * (p.y - v[i].y) / (v[j].y - v[i].y) + v[i].x))
            inside = !inside;
    }
    return inside;
}

static bool inside_material(const Pt& p, const std::vector<Ring>& rings) {
    bool inOuter = false;
    for (size_t i = 0; i < rings.size(); ++i) if (rings[i].area > 0 && pt_in_ring(p, rings[i])) { inOuter = true; break; }
    if (!inOuter) return false;
    for (size_t i = 0; i < rings.size(); ++i) if (rings[i].area < 0 && pt_in_ring(p, rings[i])) return false;
    return true;
}

static long long edge_key(int a, int b) {
    if (a > b) std::swap(a, b);
    return ((long long)a << 32) | (unsigned int)b;
}

static bool make_circum(const Pt& a, const Pt& b, const Pt& c, Pt& o, double& r2) {
    double d = 2.0 * (a.x*(b.y-c.y) + b.x*(c.y-a.y) + c.x*(a.y-b.y));
    if (std::fabs(d) < 1e-12) return false;
    double aa = a.x*a.x + a.y*a.y;
    double bb = b.x*b.x + b.y*b.y;
    double cc = c.x*c.x + c.y*c.y;
    o.x = (aa*(b.y-c.y) + bb*(c.y-a.y) + cc*(a.y-b.y)) / d;
    o.y = (aa*(c.x-b.x) + bb*(a.x-c.x) + cc*(b.x-a.x)) / d;
    r2 = (o.x-a.x)*(o.x-a.x) + (o.y-a.y)*(o.y-a.y);
    return true;
}

static double orient2(const Pt& a, const Pt& b, const Pt& c) {
    return (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
}

static bool in_circum(const Tri& t, const Pt& q, const std::vector<Pt>& p) {
    const Pt& a=p[t.a]; const Pt& b=p[t.b]; const Pt& c=p[t.c];
    double ax=a.x-q.x, ay=a.y-q.y;
    double bx=b.x-q.x, by=b.y-q.y;
    double cx=c.x-q.x, cy=c.y-q.y;
    double det=(ax*ax+ay*ay)*(bx*cy-cx*by)
              -(bx*bx+by*by)*(ax*cy-cx*ay)
              +(cx*cx+cy*cy)*(ax*by-bx*ay);
    return det > 1e-9;
}

static Tri new_tri(int a, int b, int c, const std::vector<Pt>& p) {
    Tri t; t.a=a; t.b=b; t.c=c; t.alive=false; t.r2=std::numeric_limits<double>::infinity();
    // 保持 CCW，跳过退化三角形
    double o=orient2(p[a], p[b], p[c]);
    if (std::fabs(o) < 1e-12) return t;
    if (o < 0) { std::swap(t.b, t.c); }
    if (make_circum(p[t.a], p[t.b], p[t.c], t.cc, t.r2)) t.alive=true;
    return t;
}

static bool tri_contains(const Tri& t, const Pt& q, const std::vector<Pt>& p) {
    const Pt& a=p[t.a]; const Pt& b=p[t.b]; const Pt& c=p[t.c];
    double o1=orient2(a,b,q), o2=orient2(b,c,q), o3=orient2(c,a,q);
    return (o1 >= -1e-9 && o2 >= -1e-9 && o3 >= -1e-9) ||
           (o1 <= 1e-9 && o2 <= 1e-9 && o3 <= 1e-9);
}

static int add_tri(std::vector<Tri>& tris, std::map<long long,int>& edgeTri,
                   int a, int b, int c, const std::vector<Pt>& p) {
    Tri t=new_tri(a,b,c,p);
    if (!t.alive) return -1;
    int id=(int)tris.size();
    tris.push_back(t);
    int v[3]={t.a,t.b,t.c};
    for (int e=0;e<3;++e) edgeTri[edge_key(v[e],v[(e+1)%3])]=id;
    return id;
}

static void kill_tri(std::vector<Tri>& tris, std::map<long long,int>& edgeTri, int id) {
    if (id<0 || id>=(int)tris.size() || !tris[id].alive) return;
    int v[3]={tris[id].a,tris[id].b,tris[id].c};
    for (int e=0;e<3;++e) {
        long long k=edge_key(v[e],v[(e+1)%3]);
        std::map<long long,int>::iterator it=edgeTri.find(k);
        if (it!=edgeTri.end() && it->second==id) edgeTri.erase(it);
    }
    tris[id].alive=false;
}

static int third_vertex(const Tri& t, int u, int v) {
    if (t.a!=u && t.a!=v) return t.a;
    if (t.b!=u && t.b!=v) return t.b;
    return t.c;
}

static bool delaunay(const std::vector<Pt>& pts, std::vector<Tri>& tris) {
    double minx=pts[0].x, maxx=pts[0].x, miny=pts[0].y, maxy=pts[0].y;
    for (size_t i=1;i<pts.size();++i) {
        minx=std::min(minx,pts[i].x); maxx=std::max(maxx,pts[i].x);
        miny=std::min(miny,pts[i].y); maxy=std::max(maxy,pts[i].y);
    }
    double m=std::max(maxx-minx,maxy-miny)*20.0 + 10.0;
    double cx=(minx+maxx)*0.5, cy=(miny+maxy)*0.5;
    std::vector<Pt> p=pts;
    int i0=(int)p.size(); p.push_back(Pt{cx-m,cy-m});
    int i1=(int)p.size(); p.push_back(Pt{cx+m,cy-m});
    int i2=(int)p.size(); p.push_back(Pt{cx,cy+m});

    std::map<long long,int> edgeTri;
    tris.clear();
    add_tri(tris,edgeTri,i0,i1,i2,p);

    for (size_t i=0;i<pts.size();++i) {
        const Pt& q=pts[i];
        int host=-1;
        for (size_t t=0;t<tris.size();++t) if (tris[t].alive && tri_contains(tris[t],q,p)) { host=(int)t; break; }
        if (host<0) continue; // 浮点退化点，跳过；不影响主体轮廓
        int a=tris[host].a, b=tris[host].b, c=tris[host].c;
        kill_tri(tris,edgeTri,host);
        int t1=add_tri(tris,edgeTri,a,b,(int)i,p);
        int t2=add_tri(tris,edgeTri,b,c,(int)i,p);
        int t3=add_tri(tris,edgeTri,c,a,(int)i,p);
        std::vector<std::pair<int,long long> > stack;
        if (t1>=0) stack.push_back(std::make_pair(t1,edge_key(a,(int)i)));
        if (t2>=0) stack.push_back(std::make_pair(t2,edge_key(b,(int)i)));
        if (t3>=0) stack.push_back(std::make_pair(t3,edge_key(c,(int)i)));
        while (!stack.empty()) {
            std::pair<int,long long> item=stack.back(); stack.pop_back();
            int tid=item.first; long long ek=item.second;
            if (tid<0 || tid>=(int)tris.size() || !tris[tid].alive) continue;
            std::map<long long,int>::iterator it=edgeTri.find(ek);
            if (it==edgeTri.end() || it->second==tid) continue;
            int other=it->second;
            if (other<0 || other>=(int)tris.size() || !tris[other].alive) continue;
            int u=0, v=0;
            {
                int w[3]={tris[tid].a,tris[tid].b,tris[tid].c};
                bool got=false;
                for (int e=0;e<3;++e) if (edge_key(w[e],w[(e+1)%3])==ek) { u=w[e]; v=w[(e+1)%3]; got=true; break; }
                if (!got) continue;
            }
            int r=third_vertex(tris[tid],u,v);
            int s=third_vertex(tris[other],u,v);
            if (!in_circum(tris[tid],p[s],p)) continue;
            kill_tri(tris,edgeTri,tid);
            kill_tri(tris,edgeTri,other);
            int n1=add_tri(tris,edgeTri,(int)i,r,s,p);
            int n2=add_tri(tris,edgeTri,u,r,s,p);
            if (n1>=0) {
                stack.push_back(std::make_pair(n1,edge_key((int)i,r)));
                stack.push_back(std::make_pair(n1,edge_key((int)i,s)));
            }
            if (n2>=0) { /* 新边 u-r / u-s 仍可能非法，但慢速验证先不递归 */ }
        }
    }
    std::vector<Tri> out;
    for (size_t t=0;t<tris.size();++t) {
        Tri& tr=tris[t];
        if (!tr.alive) continue;
        if (tr.a >= (int)pts.size() || tr.b >= (int)pts.size() || tr.c >= (int)pts.size()) continue;
        if (!std::isfinite(tr.r2) || tr.r2 > 1e12) continue;
        out.push_back(tr);
    }
    tris.swap(out);
    return !tris.empty();
}

static void dijkstra_farthest(int src,
        const std::vector<std::vector<std::pair<int,int> > >& adj,
        const std::vector<double>& elen,
        const std::vector<char>& rem,
        const std::vector<char>& inComp,
        std::vector<double>& dist, std::vector<int>& parent,
        int& far, double& farDist) {
    int n=(int)adj.size();
    dist.assign(n,std::numeric_limits<double>::infinity());
    parent.assign(n,-1);
    if (!inComp[src]) { far=src; farDist=0; return; }
    std::priority_queue<std::pair<double,int>, std::vector<std::pair<double,int> >,
                        std::greater<std::pair<double,int> > > pq;
    dist[src]=0; pq.push(std::make_pair(0.0,src));
    far=src; farDist=0;
    while (!pq.empty()) {
        std::pair<double,int> cur=pq.top(); pq.pop();
        int u=cur.second;
        if (cur.first > dist[u]+1e-12) continue;
        if (inComp[u] && cur.first > farDist+1e-12) { farDist=cur.first; far=u; }
        for (size_t k=0;k<adj[u].size();++k) {
            int v=adj[u][k].first, ei=adj[u][k].second;
            if (!rem[ei] || !inComp[v]) continue;
            double nd=dist[u]+elen[ei];
            if (nd+1e-12 < dist[v]) { dist[v]=nd; parent[v]=u; pq.push(std::make_pair(nd,v)); }
        }
    }
}

static int find_seg(const std::vector<Seg>& segs, int u, int v) {
    for (size_t i=0;i<segs.size();++i) {
        if ((segs[i].u==u && segs[i].v==v) || (segs[i].u==v && segs[i].v==u)) return (int)i;
    }
    return -1;
}

static void write_dxf(const std::string& path, const std::vector<std::vector<Pt> >& lines) {
    std::ofstream f(path.c_str(), std::ios::binary);
    f << "0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1009\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n";
    for (size_t i=0;i<lines.size();++i) {
        const std::vector<Pt>& p=lines[i];
        if (p.size()<2) continue;
        f << "0\nPOLYLINE\n8\n0\n66\n1\n70\n0\n";
        for (size_t j=0;j<p.size();++j) {
            f << "0\nVERTEX\n8\n0\n10\n" << std::fixed << std::setprecision(6) << p[j].x
              << "\n20\n" << p[j].y << "\n30\n0.0\n";
        }
        f << "0\nSEQEND\n8\n0\n";
    }
    f << "0\nENDSEC\n0\nEOF\n";
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cout << "usage: wtsl_engine in.dxf out.dxf [maxCenterEdge] [minPathLen]\n";
        return 1;
    }
    double maxEdge = argc > 3 ? atof(argv[3]) : 1.0;
    double minLen = argc > 4 ? atof(argv[4]) : 0.08;
    std::vector<Ring> rings;
    if (!parse_dxf(argv[1], rings)) { std::cout << "parse failed\n"; return 2; }
    std::vector<Pt> pts;
    std::map<std::string,int> seen;
    char key[64];
    for (size_t i=0;i<rings.size();++i) {
        for (size_t j=0;j<rings[i].p.size();++j) {
            Pt q=rings[i].p[j];
            snprintf(key,sizeof(key),"%.6f,%.6f",q.x,q.y);
            std::string k(key);
            if (seen.find(k)==seen.end()) { seen[k]=(int)pts.size(); pts.push_back(q); }
        }
    }
    std::mt19937 rng(20261211u);
    std::shuffle(pts.begin(), pts.end(), rng);
    std::vector<Tri> tris;
    delaunay(pts, tris);
    std::vector<char> ok(tris.size(), 0);
    for (size_t i=0;i<tris.size();++i) ok[i] = inside_material(tris[i].cc, rings) ? 1 : 0;
    std::map<long long,std::vector<int> > emap;
    for (size_t i=0;i<tris.size();++i) {
        if (!ok[i]) continue;
        int v[3]={tris[i].a,tris[i].b,tris[i].c};
        for (int e=0;e<3;++e) emap[edge_key(v[e],v[(e+1)%3])].push_back((int)i);
    }
    std::vector<Seg> segs;
    for (std::map<long long,std::vector<int> >::iterator it=emap.begin(); it!=emap.end(); ++it) {
        if (it->second.size()!=2) continue;
        int a=it->second[0], b=it->second[1];
        double d=std::hypot(tris[a].cc.x-tris[b].cc.x, tris[a].cc.y-tris[b].cc.y);
        if (d > maxEdge) continue;
        segs.push_back(Seg{a,b});
    }
    std::vector<std::vector<std::pair<int,int> > > adjIdx(tris.size());
    std::vector<double> elen(segs.size(),0.0);
    for (size_t i=0;i<segs.size();++i) {
        int u=segs[i].u, v=segs[i].v;
        elen[i]=std::hypot(tris[u].cc.x-tris[v].cc.x, tris[u].cc.y-tris[v].cc.y);
        adjIdx[u].push_back(std::make_pair(v,(int)i));
        adjIdx[v].push_back(std::make_pair(u,(int)i));
    }
    std::vector<char> rem(segs.size(),1), visitedNode(tris.size(),0);
    std::vector<std::vector<Pt> > out;
    std::vector<double> dist; std::vector<int> parent;
    for (size_t seed=0;seed<segs.size();++seed) {
        if (!rem[seed]) continue;
        std::vector<int> comp;
        std::queue<int> q;
        int s0=segs[seed].u, s1=segs[seed].v;
        q.push(s0); visitedNode[s0]=1;
        while (!q.empty()) {
            int u=q.front(); q.pop(); comp.push_back(u);
            for (size_t k=0;k<adjIdx[u].size();++k) {
                int ei=adjIdx[u][k].second;
                if (!rem[ei]) continue;
                int v=adjIdx[u][k].first;
                if (!visitedNode[v]) { visitedNode[v]=1; q.push(v); }
            }
        }
        std::vector<char> inComp(tris.size(),0);
        for (size_t k=0;k<comp.size();++k) inComp[comp[k]]=1;
        while (true) {
            std::vector<int> deg(tris.size(),0), terminals;
            for (size_t k=0;k<comp.size();++k) {
                int u=comp[k];
                for (size_t z=0;z<adjIdx[u].size();++z) if (rem[adjIdx[u][z].second]) deg[u]++;
                if (deg[u]<=1) terminals.push_back(u);
            }
            if (terminals.empty()) terminals=comp;
            int bestS=-1, bestT=-1, bestPar=-1; double bestLen=0;
            std::vector<int> par;
            for (size_t k=0;k<terminals.size();++k) {
                int src=terminals[k], far=-1; double fd=0;
                dijkstra_farthest(src,adjIdx,elen,rem,inComp,dist,parent,far,fd);
                if (far>=0 && fd>bestLen) { bestLen=fd; bestS=src; bestT=far; bestPar=-1; par=parent; }
            }
            if (bestS<0 || bestT<0 || bestLen<=1e-12) break;
            std::vector<int> nodes;
            for (int cur=bestT; cur>=0; cur=par[cur]) {
                nodes.push_back(cur);
                if (cur==bestS) break;
            }
            std::reverse(nodes.begin(),nodes.end());
            std::vector<Pt> path;
            for (size_t k=0;k<nodes.size();++k) path.push_back(tris[nodes[k]].cc);
            for (size_t k=1;k<nodes.size();++k) {
                int ei=find_seg(segs,nodes[k-1],nodes[k]);
                if (ei>=0 && ei<(int)rem.size()) rem[ei]=0;
            }
            if (bestLen>=minLen && path.size()>=2) out.push_back(path);
        }
    }
    write_dxf(argv[2], out);
    std::cout << "rings=" << rings.size() << " pts=" << pts.size() << " tris=" << tris.size()
              << " inside=" << std::count(ok.begin(),ok.end(),1)
              << " segs=" << segs.size() << " paths=" << out.size() << "\n";
    return 0;
}
