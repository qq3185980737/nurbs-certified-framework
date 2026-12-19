// ============================================================================
// test_accel_stress2.cpp — 加速/主路径第二轮压力测试（覆盖第一轮未触到的输入族）
//   A. 折线 × 高阶曲线（混合次数，走 LM 主路径而非解析支路）
//   B. 闭合/有理圆弧（权不为 1、首尾重合、参数域非 [0,1]）
//   C. 同心圆：完全重合（应判 1 条 COINCIDENT）与偏移 1e-4（不得被误判重合）
//   D. 极端权（0.05 / 5.0）与正负权混合（非法但不得崩溃/吐 NaN）
//   E. 尺度扫描（1e-6 / 1 / 1e6）：绝对阈值下的假根与残差
//   F. 对称性：solve(b,a) 结果应与 solve(a,b) 的 (u,v) 互换一致
//   G. 确定性：同一对连续求解两次、串行与并行须逐位一致
//   H. 非法输入：NaN / Inf / 零长曲线 / degree 0 → 抛异常而不是返回垃圾
// 运行：g++ -O2 -std=c++17 -w -Icpp/include cpp/tests/test_accel_stress2.cpp cpp/src/*.cpp -lm -pthread
// ============================================================================
#include "nurbs/unified_solver.hpp"
#include "nurbs/accelerated_solver.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <vector>

using namespace nurbs;

namespace {

uint32_t sd = 20261220u;
double rnd() { sd = sd * 1664525u + 1013904223u; return (sd >> 8) / 16777216.0; }

NURBSCurve mkCurve(int n, int p, double cx, double cy, double sc, double wlo, double whi) {
    NURBSCurve c;
    if (n < p + 1) n = p + 1;      // 控制点数必须 >= 次数+1，否则参数域退化
    c.degree = p;
    c.controlPoints.resize(n);
    for (int i = 0; i < n; ++i) {
        c.controlPoints[i].x = cx + (rnd() - 0.5) * sc;
        c.controlPoints[i].y = cy + (rnd() - 0.5) * sc;
        c.controlPoints[i].w = wlo + rnd() * (whi - wlo);
    }
    c.knots = generateOpenUniformKnotVector(n, p);
    c.uMin = c.knots[p];
    c.uMax = c.knots[c.knots.size() - 1 - p];
    return c;
}

// 单位圆的二次有理表示（9 个控制点、权 1/√2）
NURBSCurve circle(double cx, double cy, double r) {
    NURBSCurve c;
    c.degree = 2;
    const double s = std::sqrt(0.5);
    const double px[9] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 };
    const double py[9] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 };
    const double pw[9] = { 1, s, 1, s, 1, s, 1, s, 1 };
    c.controlPoints.resize(9);
    for (int i = 0; i < 9; ++i) {
        c.controlPoints[i].x = cx + r * px[i];
        c.controlPoints[i].y = cy + r * py[i];
        c.controlPoints[i].w = pw[i];
    }
    c.knots = { 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4 };
    c.uMin = 0.0; c.uMax = 4.0;
    return c;
}

double distAt(const NURBSCurve& a, const NURBSCurve& b, double u, double v) {
    const Point2 p = evaluatePoint(a, u), q = evaluatePoint(b, v);
    const double dx = p.x - q.x, dy = p.y - q.y;
    return std::sqrt(dx * dx + dy * dy);
}

struct Count { int pairs = 0, roots = 0, badResid = 0, nanRoot = 0, outOfDomain = 0, huge = 0; };

void audit(const NURBSCurve& a, const NURBSCurve& b, Count& c, double relTol = 1e-8,
           const char* tag = "") {
    ++c.pairs;
    SolverOptions opt;
    opt.recordHistory = false;
    std::vector<SolveResult> r = unifiedSolveAccelerated(a, b, opt);
    double scale = 1.0;
    for (const auto& cp : a.controlPoints) scale = std::max(scale, std::max(std::fabs(cp.x), std::fabs(cp.y)));
    for (const auto& cp : b.controlPoints) scale = std::max(scale, std::max(std::fabs(cp.x), std::fabs(cp.y)));
    if (r.size() > 200) {   // 单对超过 200 个"交点"在任何正常构型下都不合理
        ++c.huge;
        printf("  [根数异常] %s deg %d/%d → %zu 条（首个 msg=%s）\n", tag, a.degree, b.degree, r.size(),
               r.empty() ? "-" : r[0].message.c_str());
    }
    for (const auto& x : r) {
        if (x.state != GeometryState::INTERSECTION && x.state != GeometryState::TANGENT) continue;
        ++c.roots;
        if (std::isnan(x.u) || std::isnan(x.v) || std::isnan(x.distance)) {
            ++c.nanRoot;
            if (c.nanRoot <= 5) printf("  [NaN] %s u=%g v=%g d=%g\n", tag, x.u, x.v, x.distance);
            continue;
        }
        const double d = distAt(a, b, x.u, x.v);
        if (!(d <= relTol * scale)) {
            ++c.badResid;
            if (c.badResid <= 6)
                printf("  [残差] %s deg %d/%d u=%.9f v=%.9f 报 %.2e 实测 %.2e (尺度 %.1e)\n",
                       tag, a.degree, b.degree, x.u, x.v, x.distance, d, scale);
        }
        if (x.u < a.uMin - 1e-9 || x.u > a.uMax + 1e-9 || x.v < b.uMin - 1e-9 || x.v > b.uMax + 1e-9) {
            ++c.outOfDomain;
            if (c.outOfDomain <= 5)
                printf("  [越界] %s u=%.9f∈[%.4f,%.4f] v=%.9f∈[%.4f,%.4f]\n", tag, x.u, a.uMin, a.uMax, x.v,
                       b.uMin, b.uMax);
        }
    }
}

void report(const char* tag, const Count& c) {
    printf("%-24s 对=%3d 根=%5d 残差超限=%d NaN=%d 越界=%d 根数异常=%d\n", tag, c.pairs, c.roots, c.badResid,
           c.nanRoot, c.outOfDomain, c.huge);
}

bool throws(const NURBSCurve& a, const NURBSCurve& b, const char*& what) {
    try {
        SolverOptions opt;
        opt.recordHistory = false;
        unifiedSolveAccelerated(a, b, opt);
        return false;
    } catch (const std::exception& e) {
        what = e.what();
        return true;
    }
}

} // namespace

int main() {
    setvbuf(stdout, nullptr, _IONBF, 0);
    Count sPoly, sCirc, sCoin, sW, sScale, sDet;

    // ---- A. 折线 × 高阶曲线（30 对）：正好落在 C⁰ 顶点召回的薄弱处 ----
    for (int t = 0; t < 30; ++t) {
        NURBSCurve poly = mkCurve(2 + (int)(rnd() * 6), 1, 0, 0, 4.0, 0.6, 1.4);
        NURBSCurve hi = mkCurve(4 + (int)(rnd() * 4), 2 + (int)(rnd() * 3), 0.2, 0.1, 4.0, 0.7, 1.3);
        audit(poly, hi, sPoly, 1e-8, "poly×hi");
    }
    report("折线×高阶曲线", sPoly);

    // ---- B. 有理圆弧：圆 × 直线 / 圆 × 三次曲线 ----
    {
        const NURBSCurve c = circle(0, 0, 1.0);
        for (int t = 0; t < 12; ++t) {
            NURBSCurve line = mkCurve(2, 1, 0, 0, 4.0, 1.0, 1.0);
            audit(c, line, sCirc, 1e-8, "circle×line");
            audit(line, c, sCirc, 1e-8, "line×circle");
        }
        NURBSCurve c2 = circle(0, 0, 1.0);
        NURBSCurve c3 = circle(2.5, 0.7, 0.9);
        audit(c2, c3, sCirc, 1e-8, "circle×circle");
        NURBSCurve c4 = circle(0.4, 0.2, 1.0);   // 两圆相交
        audit(c2, c4, sCirc, 1e-8, "circle×circle(交)");
    }
    report("有理圆弧", sCirc);

    // ---- C. 同心圆：完全重合 vs 偏移 1e-4 ----
    {
        NURBSCurve a = circle(0, 0, 1.0);
        NURBSCurve same = circle(0, 0, 1.0);
        SolverOptions opt;
        opt.recordHistory = false;
        auto r1 = unifiedSolveAccelerated(a, same, opt);
        printf("同心圆(完全重合) → %zu 条，msg=%s\n", r1.size(), r1.empty() ? "-" : r1[0].message.c_str());
        auto r2 = findAllIntersections(a, same, SolverOptions{});
        printf("  主路径 findAllIntersections → %zu 条\n", r2.size());

        NURBSCurve off = circle(0, 0, 1.0 + 1e-4);   // 相距 1e-4，远大于 1e-6 判据
        auto r3 = unifiedSolveAccelerated(a, off, opt);
        auto r4 = findAllIntersections(a, off, SolverOptions{});
        printf("同心圆(偏移1e-4) → 加速 %zu 条 / 主路径 %zu 条（不应塌成 1 条）\n", r3.size(), r4.size());
    }
    report("同心圆对照", sCoin);

    // ---- D. 极端权与正负权 ----
    for (int t = 0; t < 20; ++t) {
        NURBSCurve a = mkCurve(2 + (int)(rnd() * 5), 1, 0, 0, 3.0, 0.05, 0.06);   // 权重极小
        NURBSCurve b = mkCurve(2 + (int)(rnd() * 5), 1, 0.1, 0.0, 3.0, 4.5, 5.5); // 权重极大
        audit(a, b, sW, 1e-8, "extremeW");
    }
    for (int t = 0; t < 10; ++t) {
        NURBSCurve a = mkCurve(2 + (int)(rnd() * 4), 1, 0, 0, 3.0, -1.0, -0.2);   // 负权（非法）
        NURBSCurve b = mkCurve(2 + (int)(rnd() * 4), 1, 0.1, 0.0, 3.0, 0.5, 1.5);
        const char* w = "";
        if (throws(a, b, w)) printf("  负权输入: 已拒绝（%s）\n", w);
        else audit(a, b, sW, 1e-8, "negW");    // 若不拒绝，至少要保证不崩、不吐 NaN
    }
    report("极端权/负权", sW);

    // ---- E. 尺度扫描 ----
    for (double sc : { 1e-6, 1.0, 1e6 }) {
        for (int t = 0; t < 4; ++t) {
            const int p1 = 1 + (int)(rnd() * 3), p2 = 1 + (int)(rnd() * 3);
            NURBSCurve a = mkCurve(p1 + 2, p1, 0, 0, 3.0 * sc, 0.6, 1.4);
            NURBSCurve b = mkCurve(p2 + 2, p2, 0.4 * sc, 0.2 * sc, 3.0 * sc, 0.6, 1.4);
            audit(a, b, sScale, 1e-8, sc == 1e-6 ? "scale1e-6" : (sc == 1e6 ? "scale1e6" : "scale1"));
        }
    }
    report("尺度扫描", sScale);

    // ---- F. 对称性：solve(b,a) 应为 solve(a,b) 的 (u,v) 互换 ----
    {
        int asym = 0, checked = 0;
        for (int t = 0; t < 25; ++t) {
            NURBSCurve a = mkCurve(4 + (int)(rnd() * 4), 1 + (int)(rnd() * 3), 0, 0, 3.0, 0.6, 1.4);
            NURBSCurve b = mkCurve(4 + (int)(rnd() * 4), 1 + (int)(rnd() * 3), 0.5, 0.3, 3.0, 0.8, 1.2);
            SolverOptions opt;
            opt.recordHistory = false;
            auto r1 = unifiedSolveAccelerated(a, b, opt), r2 = unifiedSolveAccelerated(b, a, opt);
            std::vector<SolveResult> f1, f2;
            for (auto& x : r1) if (x.state == GeometryState::INTERSECTION) f1.push_back(x);
            for (auto& x : r2) if (x.state == GeometryState::INTERSECTION) f2.push_back(x);
            ++checked;
            if (f1.size() != f2.size()) {
                ++asym;
                printf("  [不对称] 第%d对 根数 %zu vs %zu\n", t, f1.size(), f2.size());
                continue;
            }
            for (auto& x : f1) {
                bool hit = false;
                for (auto& y : f2)
                    if (std::fabs(x.u - y.v) < 1e-6 && std::fabs(x.v - y.u) < 1e-6) { hit = true; break; }
                if (!hit) { ++asym; printf("  [不对称] 第%d对 u=%.6f v=%.6f 无镜像\n", t, x.u, x.v); break; }
            }
        }
        printf("对称性(交换输入序): %d/%d 对一致\n", checked - asym, checked);
    }

    // ---- G. 确定性：重复求解 + 串并行 ----
    {
        int diff = 0;
        for (int t = 0; t < 15; ++t) {
            NURBSCurve a = mkCurve(6, 3, 0, 0, 3.0, 0.6, 1.4);
            NURBSCurve b = mkCurve(6, 3, 0.3, 0.2, 3.0, 0.6, 1.4);
            SolverOptions o1;
            o1.recordHistory = false;
            auto r1 = unifiedSolveAccelerated(a, b, o1);
            auto r2 = unifiedSolveAccelerated(a, b, o1);
            SolverOptions o2;
            o2.recordHistory = false;
            BVHIndex ia, ib;
            ia.build(a, 7);
            ib.build(b, 7);
            auto r3 = solveWithIndex(ia, a, ib, b, o2, 1);   // 强制单线程
            const bool same12 = r1.size() == r2.size(), same13 = r1.size() == r3.size();
            bool bit = same12 && same13;
            for (size_t k = 0; bit && k < r1.size(); ++k)
                if (r1[k].u != r2[k].u || r1[k].v != r2[k].v || r1[k].u != r3[k].u || r1[k].v != r3[k].v) bit = false;
            if (!bit) ++diff;
        }
        printf("确定性(重复/串并行逐位): %d 处不一致\n", diff);
        sDet.pairs = 15; sDet.huge = diff;
    }

    // ---- H. 非法输入应抛异常 ----
    {
        NURBSCurve good = mkCurve(4, 3, 0, 0, 2.0, 1.0, 1.0);
        NURBSCurve bad = good;
        bad.controlPoints[1].x = std::nan("");
        const char* w = "";
        printf("NaN 控制点: %s\n", throws(good, bad, w) ? "已拒绝" : "未拒绝 ← 需修");
        bad = good;
        bad.controlPoints[2].y = INFINITY;
        printf("Inf 控制点: %s\n", throws(good, bad, w) ? "已拒绝" : "未拒绝 ← 需修");
        bad = good;
        bad.controlPoints[0].w = 0.0;
        bad.controlPoints[1].w = 0.0;
        bad.controlPoints[2].w = 0.0;
        bad.controlPoints[3].w = 0.0;
        printf("全零权: %s\n", throws(good, bad, w) ? "已拒绝" : "未拒绝 ← 需修");
    }

    printf("\n结论: 残差超限=%d NaN=%d 越界=%d 根数异常=%d 确定性失败=%d\n",
           sPoly.badResid + sCirc.badResid + sCoin.badResid + sW.badResid + sScale.badResid,
           sPoly.nanRoot + sCirc.nanRoot + sCoin.nanRoot + sW.nanRoot + sScale.nanRoot,
           sPoly.outOfDomain + sCirc.outOfDomain + sCoin.outOfDomain + sW.outOfDomain + sScale.outOfDomain,
           sPoly.huge + sCirc.huge + sCoin.huge + sW.huge + sScale.huge, sDet.huge);
    return 0;
}
