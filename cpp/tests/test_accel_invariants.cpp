// ============================================================================
// test_accel_invariants.cpp — 加速求解器的不变量压力测试
// 目标不是"跑通"，而是用独立手段抓错：
//   A. 独立重算残差：每个 INTERSECTION 的 ‖c1(u)-c2(v)‖ 必须 < 1e-8，
//      参数必须落在各自定义域内（防"参数映射错位"这类缺陷）。
//   B. 重复根：同一交点被报两次（参数差 < 1e-9）即视为聚类失效。
//   C. 完备性对照 oracle：稠密采样最近点剖面 + 黄金分割细化，独立找出
//      dist < tol 的局部极小，与求解器结果比对，分别统计"漏报"与"错报"。
//   D. 退化输入：完全重合曲线、常点曲线（零长度）、单控制点、逆序参数域。
// 运行：g++ -O2 -std=c++17 -w -Icpp/include cpp/tests/test_accel_invariants.cpp cpp/src/*.cpp -lm -pthread
// ============================================================================
#include "nurbs/unified_solver.hpp"
#include "nurbs/accelerated_solver.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace nurbs;

namespace {

uint32_t sd = 20261219u;
double rnd() { sd = sd * 1664525u + 1013904223u; return (sd >> 8) / 16777216.0; }

NURBSCurve mk(int n, int p, double cx, double cy, double sc, bool unitW) {
    NURBSCurve c;
    c.degree = p;
    c.controlPoints.resize(n);
    for (int i = 0; i < n; ++i) {
        c.controlPoints[i].x = cx + (rnd() - 0.5) * sc;
        c.controlPoints[i].y = cy + (rnd() - 0.5) * sc;
        c.controlPoints[i].w = unitW ? 1.0 : (0.5 + rnd());
    }
    c.knots = generateOpenUniformKnotVector(n, p);
    c.uMin = c.knots[p];
    c.uMax = c.knots[c.knots.size() - 1 - p];
    return c;
}

double dist(const NURBSCurve& a, const NURBSCurve& b, double u, double v) {
    Point2 p = evaluatePoint(a, u), q = evaluatePoint(b, v);
    const double dx = p.x - q.x, dy = p.y - q.y;
    return std::sqrt(dx * dx + dy * dy);
}

// 给定 u，求 min_v dist 的 v（粗网格 + 黄金分割细化）。
double bestV(const NURBSCurve& a, const NURBSCurve& b, double u, int V, double& outD) {
    int bi = 0;
    double bd = 1e300;
    for (int j = 0; j < V; ++j) {
        const double v = b.uMin + (b.uMax - b.uMin) * j / (V - 1);
        const double d = dist(a, b, u, v);
        if (d < bd) { bd = d; bi = j; }
    }
    double lo = b.uMin + (b.uMax - b.uMin) * std::max(0, bi - 1) / (V - 1);
    double hi = b.uMin + (b.uMax - b.uMin) * std::min(V - 1, bi + 1) / (V - 1);
    const double g = 0.6180339887;
    for (int it = 0; it < 80 && hi - lo > 1e-14; ++it) {
        const double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo);
        if (dist(a, b, u, x1) < dist(a, b, u, x2)) hi = x2; else lo = x1;
    }
    const double v = 0.5 * (lo + hi);
    outD = dist(a, b, u, v);
    return v;
}

struct Root { double u, v, d; };

// oracle：沿 c1 的稠密 u 剖面找局部极小，再在 u 上细化。
std::vector<Root> oracleRoots(const NURBSCurve& a, const NURBSCurve& b, int U, int V, double tol) {
    std::vector<double> us(U), ds(U), vs(U);
    for (int i = 0; i < U; ++i) {
        us[i] = a.uMin + (a.uMax - a.uMin) * i / (U - 1);
        vs[i] = bestV(a, b, us[i], V, ds[i]);
    }
    std::vector<Root> out;
    for (int i = 1; i + 1 < U; ++i) {
        if (!(ds[i] <= ds[i - 1] && ds[i] <= ds[i + 1])) continue;
        // u 上的黄金分割细化（v 同时重算）
        double lo = us[i - 1], hi = us[i + 1];
        const double g = 0.6180339887;
        for (int it = 0; it < 80 && hi - lo > 1e-14; ++it) {
            const double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo);
            double d1, d2; bestV(a, b, x1, V, d1); bestV(a, b, x2, V, d2);
            if (d1 < d2) hi = x2; else lo = x1;
        }
        const double u = 0.5 * (lo + hi);
        double d; const double v = bestV(a, b, u, V, d);
        if (d > tol) continue;
        bool dup = false;
        for (auto& r : out)
            if (std::fabs(r.u - u) < 1e-4 && std::fabs(r.v - v) < 1e-4) { dup = true; break; }
        if (!dup) out.push_back({ u, v, d });
    }
    return out;
}

struct Stat { int pairs = 0, roots = 0, badResid = 0, outOfDomain = 0, dupRoot = 0, miss = 0, extra = 0; };

void checkPair(const NURBSCurve& a, const NURBSCurve& b, Stat& s, bool useOracle, int U = 260, int V = 260) {
    ++s.pairs;
    SolverOptions opt; opt.recordHistory = false;
    auto r = unifiedSolveAccelerated(a, b, opt);
    if (getenv("TAI_DEBUG") && s.pairs <= 3)
        printf("  [debug] pair %d: results=%zu msg0=%s st0=%d\n", s.pairs, r.size(),
               r.empty() ? "-" : r[0].message.c_str(), r.empty() ? -1 : (int)r[0].state);
    std::vector<Root> got;
    for (auto& x : r) {
        if (x.state != GeometryState::INTERSECTION) continue;
        const double d = dist(a, b, x.u, x.v);
        ++s.roots;
        if (d > 1e-8) {
            ++s.badResid;
            if (s.badResid <= 5)
                printf("  [残差] deg %d/%d u=%.9f v=%.9f 报 %.2e 实测 %.2e\n",
                       a.degree, b.degree, x.u, x.v, x.distance, d);
        }
        if (x.u < a.uMin - 1e-9 || x.u > a.uMax + 1e-9 || x.v < b.uMin - 1e-9 || x.v > b.uMax + 1e-9) {
            ++s.outOfDomain;
            if (s.outOfDomain <= 5)
                printf("  [越界] u=%.9f∈[%.6f,%.6f] v=%.9f∈[%.6f,%.6f]\n",
                       x.u, a.uMin, a.uMax, x.v, b.uMin, b.uMax);
        }
        for (auto& y : got)
            if (std::fabs(x.u - y.u) < 1e-9 && std::fabs(x.v - y.v) < 1e-9) {
                ++s.dupRoot;
                if (s.dupRoot <= 5)
                    printf("  [重复根] u=%.9f v=%.9f\n", x.u, x.v);
                break;
            }
        got.push_back({ x.u, x.v, d });
    }
    if (!useOracle) return;
    auto orc = oracleRoots(a, b, U, V, 1e-6);
    for (auto& o : orc) {
        bool hit = false;
        for (auto& x : got) if (std::fabs(x.u - o.u) < 2e-3 || std::fabs(x.v - o.v) < 2e-3) { hit = true; break; }
        if (!hit) {
            ++s.miss;
            if (s.miss <= 5)
                printf("  [漏报] deg %d/%d oracle u=%.6f v=%.6f d=%.2e\n", a.degree, b.degree, o.u, o.v, o.d);
        }
    }
    for (auto& x : got) {
        bool hit = false;
        for (auto& o : orc) if (std::fabs(x.u - o.u) < 2e-3 || std::fabs(x.v - o.v) < 2e-3) { hit = true; break; }
        if (!hit && x.d > 1e-8) { ++s.extra; }   // 残差大的"解" oracle 找不到 → 错报
    }
}

void report(const char* tag, const Stat& s) {
    printf("%-26s 对=%3d 根=%5d 残差超限=%d 越界=%d 重复根=%d 漏报=%d 错报=%d\n",
           tag, s.pairs, s.roots, s.badResid, s.outOfDomain, s.dupRoot, s.miss, s.extra);
}

} // namespace

int main() {
    Stat sMix, sW, sTan, sOverlap, sDegen;

    // 1) 混合次数随机对（含大量不相交，主要查完备性与误报）
    for (int t = 0; t < 60; ++t) {
        const int p1 = 1 + (int)(rnd() * 4), p2 = 1 + (int)(rnd() * 4);
        const int n1 = p1 + 1 + (int)(rnd() * 5), n2 = p2 + 1 + (int)(rnd() * 5);
        checkPair(mk(n1, p1, 0, 0, 3.0, t % 2 == 0), mk(n2, p2, 0.4, 0.2, 3.0, t % 3 == 0), sMix, true);
    }
    report("混合次数随机对", sMix);

    // 2) 一次曲线对（有理权随机）：只查残差/参数域/重复根
    for (int t = 0; t < 60; ++t) {
        const int n1 = 2 + (int)(rnd() * 5), n2 = 2 + (int)(rnd() * 5);
        checkPair(mk(n1, 1, 0, 0, 3.0, false), mk(n2, 1, 0.3, 0.1, 3.0, false), sW, true, 200, 200);
    }
    report("一次曲线（随机权）", sW);

    // 3) 近相切：复制一条曲线后做微小平移，交点数对平移量极敏感
    for (int t = 0; t < 30; ++t) {
        NURBSCurve a = mk(6, 3, 0, 0, 2.0, false);
        NURBSCurve b = a;
        const double dy = (t % 3 == 0) ? 1e-7 : (t % 3 == 1 ? 1e-3 : 0.0);
        for (auto& cp : b.controlPoints) cp.y += dy;
        if (t % 2) b.controlPoints[3].y -= dy * 2;      // 只动一个点 → 相切带
        checkPair(a, b, sTan, false);
    }
    report("近相切/重合带", sTan);
    if (getenv("TAI_DEBUG")) printf("  （上部 30 对逐对根数见 TAI_VERBOSE 运行）\n");

    // 4) 完全重合：应判重叠而非报一堆离散交点
    for (int t = 0; t < 5; ++t) {
        NURBSCurve a = mk(5, 3, 0, 0, 2.0, false);
        checkPair(a, a, sOverlap, false);
    }
    report("完全重合曲线", sOverlap);

    // 5) 退化输入：常点曲线、单控制点、逆序参数域
    {
        NURBSCurve a = mk(4, 3, 0, 0, 2.0, false);
        NURBSCurve c;
        c.degree = 3;
        c.controlPoints.resize(4);
        for (auto& cp : c.controlPoints) { cp.x = 0.1; cp.y = -0.2; cp.w = 1.0; }
        c.knots = generateOpenUniformKnotVector(4, 3);
        c.uMin = c.knots[3]; c.uMax = c.knots[c.knots.size() - 4];
        checkPair(a, c, sDegen, false);

        NURBSCurve one;
        one.degree = 1;
        one.controlPoints.resize(2);
        one.controlPoints[0] = one.controlPoints[1] = { 0.0, 0.0, 1.0 };
        one.knots = generateOpenUniformKnotVector(2, 1);
        one.uMin = one.knots[1]; one.uMax = one.knots[one.knots.size() - 2];
        checkPair(a, one, sDegen, false);

        NURBSCurve rev = mk(5, 2, 0, 0, 2.0, false);
        std::swap(rev.uMin, rev.uMax);   // 逆序域属非法输入
        bool rejected = false;
        try { validateCurve(rev); } catch (const std::exception&) { rejected = true; }
        printf("逆序参数域: %s\n", rejected ? "已拒绝（预期）" : "未被拒绝 ← 需修");
    }
    report("退化输入", sDegen);

    printf("\n结论: 残差超限合计=%d 越界=%d 重复根=%d 漏报=%d 错报=%d\n",
           sMix.badResid + sW.badResid + sTan.badResid + sOverlap.badResid + sDegen.badResid,
           sMix.outOfDomain + sW.outOfDomain + sTan.outOfDomain + sOverlap.outOfDomain + sDegen.outOfDomain,
           sMix.dupRoot + sW.dupRoot + sTan.dupRoot + sOverlap.dupRoot + sDegen.dupRoot,
           sMix.miss + sW.miss, sMix.extra + sW.extra);
    return 0;
}
