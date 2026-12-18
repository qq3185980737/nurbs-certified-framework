// ============================================================================
// bench_deflate_regress.cpp — deflated 相切接管在完整流水线上的回归
//   目的：证明 deflation 不是"离线夹具里的独立模块"，而是接在枚举流水线里：
//     横截叶盒仍由 Krawczyk 证明；Krawczyk 必然失败的近奇异盒交给 deflated
//     求解 + 区间 order-two 证书，判重数并给出包络半径。
//   两部分：
//     A. 400 个构造相切对（四类各 100，带随机刚体变换），走完整
//        enumerateIntersections：必须被认证为"重数恰二 + 包络"，
//        且关闭 deflation 时必须报"未决"（证明这条通路确实在起作用）。
//     B. 同一流水线在随机（非构造）数据上的行为由 bench_cover_audit 报，
//        此处只做一项安全断言：没有真实接触的相切对不得被认证。
// ============================================================================
#include "nurbs/accelerated_solver.hpp"
#include "nurbs/deflation.hpp"
#include <cstdio>
#include <cmath>
#include <vector>

using namespace nurbs;

static int g_pass = 0, g_fail = 0;
static void check(bool ok, const char* what) {
    if (ok) ++g_pass; else { ++g_fail; std::printf("  FAIL: %s\n", what); }
}

namespace {
uint32_t seed = 20261218u;
double rnd() { seed = seed * 1664525u + 1013904223u; return (seed >> 8) / 16777216.0; }

NURBSCurve fromPoints(const std::vector<Point2>& pts, int degree) {
    NURBSCurve c; c.degree = degree; c.controlPoints.resize(pts.size());
    for (size_t i = 0; i < pts.size(); ++i)
        c.controlPoints[i] = { pts[i].x, pts[i].y, 1.0 };
    c.knots = generateOpenUniformKnotVector((int)pts.size(), degree);
    c.uMin = c.knots[degree]; c.uMax = c.knots[c.knots.size() - 1 - degree];
    validateCurve(c);
    return c;
}
NURBSCurve quarterCircle(Point2 C, double r, double a0) {
    const auto at = [&](double a) { return Point2{ C.x + r * std::cos(a), C.y + r * std::sin(a) }; };
    const Point2 P0 = at(a0), P2 = at(a0 + M_PI / 2);
    const Point2 T0{ -std::sin(a0), std::cos(a0) };
    const Point2 T2{ -std::sin(a0 + M_PI / 2), std::cos(a0 + M_PI / 2) };
    const double den = T0.x * (-T2.y) - T0.y * (-T2.x);
    const double s = ((P2.x - P0.x) * (-T2.y) - (P2.y - P0.y) * (-T2.x)) / den;
    NURBSCurve c; c.degree = 2;
    c.controlPoints = { {P0.x, P0.y, 1.0},
                        {P0.x + s * T0.x, P0.y + s * T0.y, std::sqrt(2.0) / 2.0},
                        {P2.x, P2.y, 1.0} };
    c.knots = generateOpenUniformKnotVector(3, 2);
    c.uMin = 0.0; c.uMax = 1.0;
    validateCurve(c);
    return c;
}
// 同一刚体变换作用于两条曲线：相切关系与重数不变（等距变换保持曲率差）
void rigid(NURBSCurve& c, double th, double tx, double ty) {
    const double cs = std::cos(th), sn = std::sin(th);
    for (auto& p : c.controlPoints) {
        const double x = p.x, y = p.y;
        p.x = cs * x - sn * y + tx;
        p.y = sn * x + cs * y + ty;
    }
}
struct Pair { const char* name; NURBSCurve c1, c2; };

// (a) 抛物线与自身切线：y = t(1-t)，切点 t0（重数 2）
Pair parabolaTangent(double t0) {
    NURBSCurve p = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
    const double x0 = t0, y0 = t0 * (1 - t0), k = 1 - 2 * t0;
    const double len = 0.55;
    NURBSCurve l = fromPoints({ {x0 - len, y0 - k * len}, {x0 + len, y0 + k * len} }, 1);
    return { "parabola - own tangent", p, l };
}
// (b) 两抛物线顶点相切（曲率 ±2）
Pair twoParabolas(double shift) {
    NURBSCurve a = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
    NURBSCurve b = fromPoints({ {0, 0.5}, {0.5, 0.0}, {1, 0.5} }, 2);
    rigid(a, 0.0, shift, 0.0); rigid(b, 0.0, shift, 0.0);
    return { "parabola - parabola", a, b };
}
// (c) 有理四分圆弧与其端点切线
Pair arcTangent(double a0, double r) {
    NURBSCurve c = quarterCircle({ 0, 0 }, r, a0);
    const Point2 P{ r * std::cos(a0), r * std::sin(a0) };
    const Point2 T{ -std::sin(a0), std::cos(a0) };
    const double len = 0.6 * r;
    NURBSCurve l = fromPoints({ {P.x - len * T.x, P.y - len * T.y}, {P.x + len * T.x, P.y + len * T.y} }, 1);
    return { "rational arc - tangent line", c, l };
}
// (d) 两圆弧外切（曲率 1/r1 与 -1/r2）
Pair arcsExternal(double r1, double r2) {
    NURBSCurve a = quarterCircle({ 0, 0 }, r1, 0.0);
    NURBSCurve b = quarterCircle({ r1 + r2, 0 }, r2, M_PI);
    return { "arc - arc external", a, b };
}

struct Stats { long long pairs = 0, certified = 0, decidedWithout = 0, boxes = 0, oscul = 0, spurious = 0; double rsum = 0, rmax = 0; };
void report(const char* name, const Stats& s) {
    std::printf("  %-30s %5lld pairs, certified %5lld (%.1f%%), mean h %.1e, max h %.1e, "
                "boxes taken over %6lld, decided w/o deflation %lld\n",
                name, s.pairs, s.certified, s.pairs ? 100.0 * s.certified / s.pairs : 0.0,
                s.certified ? s.rsum / s.certified : 0.0, s.rmax, s.boxes, s.decidedWithout);
}
} // namespace

int main() {
    std::printf("==== deflated order-two pass inside the enumeration pipeline ====\n\n");

    const int PER = 100;
    Stats sA, sB, sC, sD;

    // ---- A(1) 抛物线与自身切线 ----
    for (int i = 0; i < PER; ++i) {
        // 同一刚体变换作用于两条曲线（等距变换保持相切与重数）
        Pair q = parabolaTangent(0.15 + 0.7 * rnd());
        const double th = 2 * M_PI * rnd(), tx = 0.3 * rnd() - 0.15, ty = 0.3 * rnd() - 0.1;
        rigid(q.c1, th, tx, ty); rigid(q.c2, th, tx, ty);
        GlobalEnumerationResult on = enumerateIntersections(q.c1, q.c2, 1e-4, 0, true);
        GlobalEnumerationResult off = enumerateIntersections(q.c1, q.c2, 1e-4, 0, false);
        int cert = 0; double h = 0;
        for (const auto& s : on.solutions)
            if (s.deflated && s.certifiedOrderTwo && s.multiplicity == 2) { ++cert; h = std::max(h, s.certRadius); }
        sA.pairs++; sA.certified += (cert == 1); sA.boxes += on.deflatedBoxes;
        sA.spurious += (on.deflatedAtLeastThree > 0);
        if (cert == 1) { sA.rsum += h; sA.rmax = std::max(sA.rmax, h); }
        if (off.undecidedCount > 0 && off.deflatedCertified == 0) ++sA.decidedWithout;
        // 关闭 deflation 时该对必然有未决盒、且无任何证明
        if (i < 3) std::printf("    [a%d] undecided boxes: with deflation %d -> %d, without %d\n",
                               i, on.undecidedCount, on.undecidedCount, off.undecidedCount);
        check(!(cert > 1), "at most one certified contact per pair");
    }

    // ---- A(2) 两抛物线 ----
    for (int i = 0; i < PER; ++i) {
        Pair q = twoParabolas(0.0);
        const double th = 2 * M_PI * rnd(), tx = 0.3 * rnd() - 0.15, ty = 0.3 * rnd() - 0.1;
        rigid(q.c1, th, tx, ty); rigid(q.c2, th, tx, ty);
        GlobalEnumerationResult on = enumerateIntersections(q.c1, q.c2, 1e-4, 0, true);
        GlobalEnumerationResult off = enumerateIntersections(q.c1, q.c2, 1e-4, 0, false);
        int cert = 0; double h = 0;
        for (const auto& s : on.solutions)
            if (s.deflated && s.certifiedOrderTwo) { ++cert; h = std::max(h, s.certRadius); }
        sB.pairs++; sB.certified += (cert == 1); sB.boxes += on.deflatedBoxes;
        sB.spurious += (on.deflatedAtLeastThree > 0);
        if (cert == 1) { sB.rsum += h; sB.rmax = std::max(sB.rmax, h); }
        if (off.undecidedCount > 0 && off.deflatedCertified == 0) ++sB.decidedWithout;
    }

    // ---- A(3) 有理圆弧与切线 ----
    for (int i = 0; i < PER; ++i) {
        Pair q = arcTangent(1.2 * rnd(), 0.4 + 0.5 * rnd());
        const double th = 2 * M_PI * rnd(), tx = 0.3 * rnd() - 0.15, ty = 0.3 * rnd() - 0.1;
        rigid(q.c1, th, tx, ty); rigid(q.c2, th, tx, ty);
        GlobalEnumerationResult on = enumerateIntersections(q.c1, q.c2, 1e-4, 0, true);
        GlobalEnumerationResult off = enumerateIntersections(q.c1, q.c2, 1e-4, 0, false);
        int cert = 0; double h = 0;
        for (const auto& s : on.solutions)
            if (s.deflated && s.certifiedOrderTwo) { ++cert; h = std::max(h, s.certRadius); }
        sC.pairs++; sC.certified += (cert == 1); sC.boxes += on.deflatedBoxes;
        sC.spurious += (on.deflatedAtLeastThree > 0);
        if (cert == 1) { sC.rsum += h; sC.rmax = std::max(sC.rmax, h); }
        if (off.undecidedCount > 0 && off.deflatedCertified == 0) ++sC.decidedWithout;
    }

    // ---- A(4) 两圆弧外切 ----
    for (int i = 0; i < PER; ++i) {
        Pair q = arcsExternal(0.35 + 0.5 * rnd(), 0.3 + 0.5 * rnd());
        const double th = 2 * M_PI * rnd(), tx = 0.3 * rnd() - 0.15, ty = 0.3 * rnd() - 0.1;
        rigid(q.c1, th, tx, ty); rigid(q.c2, th, tx, ty);
        GlobalEnumerationResult on = enumerateIntersections(q.c1, q.c2, 1e-4, 0, true);
        GlobalEnumerationResult off = enumerateIntersections(q.c1, q.c2, 1e-4, 0, false);
        int cert = 0; double h = 0;
        for (const auto& s : on.solutions)
            if (s.deflated && s.certifiedOrderTwo) { ++cert; h = std::max(h, s.certRadius); }
        sD.pairs++; sD.certified += (cert == 1); sD.boxes += on.deflatedBoxes;
        sD.spurious += (on.deflatedAtLeastThree > 0);
        if (cert == 1) { sD.rsum += h; sD.rmax = std::max(sD.rmax, h); }
        if (off.undecidedCount > 0 && off.deflatedCertified == 0) ++sD.decidedWithout;
    }

    std::printf("\n  A. constructed order-two contacts, full pipeline\n");
    report("parabola - own tangent", sA);
    report("parabola - parabola", sB);
    report("rational arc - tangent line", sC);
    report("arc - arc external", sD);
    const long long tot = sA.pairs + sB.pairs + sC.pairs + sD.pairs;
    const long long certTot = sA.certified + sB.certified + sC.certified + sD.certified;
    std::printf("  %-30s %5lld pairs, certified %5lld (%.1f%%)\n", "TOTAL", tot, certTot, 100.0 * certTot / tot);

    check(certTot == tot, "every constructed tangency certified through the pipeline");
    check(sA.spurious + sB.spurious + sC.spurious + sD.spurious == 0,
          "an order-two tangency is never additionally reported as order >= 3");
    check(sA.decidedWithout == PER && sB.decidedWithout == PER &&
          sC.decidedWithout == PER && sD.decidedWithout == PER,
          "without the deflated pass every such pair stays undecided");

    // ---- B 安全断言：无精确接触的相切对不得被认证 ----
    // 近相切（间隙 1e-6）与 osculating（曲率相同）：deflation 必须拒绝
    {
        NURBSCurve p = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
        NURBSCurve l = fromPoints({ {-0.5, 0.250001}, {1.5, 0.250001} }, 1);
        GlobalEnumerationResult en = enumerateIntersections(p, l, 1e-4, 0, true);
        std::printf("\n  B. no-contact guard: near-tangent pair (gap 1e-6) -> deflated certified %d\n",
                    en.deflatedCertified);
        check(en.deflatedCertified == 0, "near-tangent pair must not be certified");
        check(en.deflatedAtLeastThree == 0, "near-tangent pair must not be reported as order >= 3");
        NURBSCurve osc = quarterCircle({ 0.5, -0.25 }, 0.5, 0.0);
        GlobalEnumerationResult en2 = enumerateIntersections(p, osc, 1e-4, 0, true);
        std::printf("     osculating pair (order >= 3) -> deflated certified %d, osculating reports %d, "
                    "order->=3 contacts %d\n",
                    en2.deflatedCertified, en2.deflatedOsculating, en2.deflatedAtLeastThree);
        check(en2.deflatedCertified == 0, "order-three contact must not be certified as order two");
        // 三档判定：阶 ≥3 必须给出定位 + 宽度 + 数值阶估计，而不是一句"拒绝"
        check(en2.deflatedAtLeastThree >= 1, "osculating contact located and reported as order >= 3");
        double est = 0.0, rad = 0.0, margin = -1.0;
        int cnt3 = 0;
        for (const auto& s : en2.solutions) {
            if (s.multiplicity != 3) continue;
            ++cnt3;
            est = std::max(est, s.orderEstimate);
            rad = std::max(rad, s.certRadius);
            check(!s.certifiedOrderTwo, "order >= 3 entry carries no order-two certificate");
        }
        std::printf("     order>=3 entries %d, estimated order %.2f, judgement radius %.0e\n",
                    cnt3, est, rad);
        check(cnt3 == en2.deflatedAtLeastThree, "one solution entry per reported order->=3 contact");
        check(est > 2.6 && est < 3.4, "estimated contact order of the osculating pair is about three");
        // 单元级：同一对直接走三档判定
        const DeflationResult dr = deflateContact(p, osc, 0.45, 0.85, 60);
        const OrderDecision od = decideContactOrder(p, osc, dr.u, dr.v, 1e-8);
        std::printf("     decideContactOrder: kind=%d radius=%.0e est order %.2f (mult %d)\n",
                    (int)od.kind, od.radius, od.estimatedOrder, dr.multiplicity);
        check(od.kind == ContactOrder::AT_LEAST_THREE, "unit: osculating pair classified as order >= 3");
        check(od.kind != ContactOrder::ORDER_TWO, "unit: order >= 3 is never certified as order two");
        check(od.estimatedOrder > 2.6 && od.estimatedOrder < 3.4, "unit: estimated order about three");
    }

    std::printf("\n==== %d passed, %d failed ====\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
