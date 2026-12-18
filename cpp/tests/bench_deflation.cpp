// ============================================================================
// bench_deflation.cpp — 重根（相切）交点的 deflation 基准
//   对比：(a) 旧路径——仅最小化距离，Krawczyk 恒拒绝，重数不可知；
//         (b) deflation——Φ=(F1,F2,det J) 零残差 Gauss–Newton，残差归零、
//             并由 τ=∇det J·λ 判定重数恰为 2（τ≠0）或 ≥3（τ=0，osculating）。
//   场景：抛物线顶点—直线、两抛物线、有理四分之一圆—直线、两圆弧外切、
//         osculating（曲率相同 → 必须报 ≥3）、近相切无交点（必须拒绝）。
// ============================================================================
#include "nurbs/deflation.hpp"
#include "nurbs/accelerated_solver.hpp"
#include <cstdio>
#include <cmath>
#include <vector>

using namespace nurbs;

static int g_pass = 0, g_fail = 0;
static void check(bool ok, const char* what) {
    if (ok) ++g_pass; else { ++g_fail; printf("  FAIL: %s\n", what); }
}

namespace {
NURBSCurve fromPoints(const std::vector<Point2>& pts, int degree) {
    NURBSCurve c;
    c.degree = degree;
    c.controlPoints.resize(pts.size());
    for (size_t i = 0; i < pts.size(); ++i) {
        c.controlPoints[i].x = pts[i].x; c.controlPoints[i].y = pts[i].y; c.controlPoints[i].w = 1.0;
    }
    c.knots = generateOpenUniformKnotVector((int)pts.size(), degree);
    c.uMin = c.knots[degree]; c.uMax = c.knots[c.knots.size() - 1 - degree];
    validateCurve(c);
    return c;
}
// 精确四分之一有理圆弧：从角 a0 到 a0+π/2，权重 1,√2/2,1
NURBSCurve quarterCircle(Point2 C, double r, double a0) {
    const auto at = [&](double a) { return Point2{ C.x + r * std::cos(a), C.y + r * std::sin(a) }; };
    const Point2 P0 = at(a0), P2 = at(a0 + M_PI / 2);
    const Point2 T0{ -std::sin(a0), std::cos(a0) };
    const Point2 T2{ -std::sin(a0 + M_PI / 2), std::cos(a0 + M_PI / 2) };
    const double den = T0.x * (-T2.y) - T0.y * (-T2.x);
    const double s = ((P2.x - P0.x) * (-T2.y) - (P2.y - P0.y) * (-T2.x)) / den;
    NURBSCurve c;
    c.degree = 2;
    c.controlPoints = { {P0.x, P0.y, 1.0},
                        {P0.x + s * T0.x, P0.y + s * T0.y, std::sqrt(2.0) / 2.0},
                        {P2.x, P2.y, 1.0} };
    c.knots = generateOpenUniformKnotVector(3, 2);
    c.uMin = 0.0; c.uMax = 1.0;
    validateCurve(c);
    return c;
}
} // namespace

int main() {
    printf("==== deflation at multiplicity-two contacts ====\n\n");

    struct Case { const char* name; NURBSCurve c1, c2; double u0, v0; int expectMult; };
    std::vector<Case> cases;

    // 1. 抛物线顶点 — 水平线（曲率 2 vs 0：重数 2）
    {
        NURBSCurve c1 = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
        NURBSCurve c2 = fromPoints({ {-0.5, 0.25}, {1.5, 0.25} }, 1);
        cases.push_back({ "parabola vertex - line", c1, c2, 0.5, 0.5, 2 });
    }
    // 2. 两抛物线顶点相切（曲率 +2 与 -2：重数 2）
    {
        NURBSCurve c1 = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
        NURBSCurve c2 = fromPoints({ {0, 0.5}, {0.5, 0.0}, {1, 0.5} }, 2);
        cases.push_back({ "parabola - parabola", c1, c2, 0.5, 0.5, 2 });
    }
    // 3. 有理四分之一圆 — 竖直线，切于 (1,0)
    {
        NURBSCurve c1 = quarterCircle({0, 0}, 1.0, 0.0);
        NURBSCurve c2 = fromPoints({ {1.0, -0.5}, {1.0, 0.8} }, 1);
        cases.push_back({ "rational arc - line", c1, c2, 0.05, 0.35, 2 });
    }
    // 4. 两圆弧外切于 (1,0)
    {
        NURBSCurve c1 = quarterCircle({0, 0}, 1.0, 0.0);
        NURBSCurve c2 = quarterCircle({1.5, 0}, 0.5, M_PI);
        cases.push_back({ "arc - arc external", c1, c2, 0.02, 0.02, 2 });
    }
    // 5. osculating：抛物线与顶点处密切圆（曲率相同 → 重数 ≥3）
    {
        NURBSCurve c1 = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
        NURBSCurve c2 = quarterCircle({0.5, -0.25}, 0.5, 0.0);
        cases.push_back({ "osculating circle", c1, c2, 0.45, 0.85, 3 });
    }
    // 6. 近相切但无交点（间隙 1e-6）→ 必须拒绝
    {
        NURBSCurve c1 = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
        NURBSCurve c2 = fromPoints({ {-0.5, 0.25 + 1e-6}, {1.5, 0.25 + 1e-6} }, 1);
        cases.push_back({ "near-tangent, gap 1e-6", c1, c2, 0.5, 0.5, 0 });
    }

    printf("%-26s %10s %10s %6s %10s %10s %10s %5s\n",
           "case", "LM res", "defl res", "iters", "res_F", "|det J|", "|tau|", "mult");
    for (auto& cs : cases) {
        double u = cs.u0, v = cs.v0;
        const double lm = refineTangentPoint(cs.c1, cs.c2, u, v, 60);
        DeflationResult d = deflateContact(cs.c1, cs.c2, cs.u0, cs.v0, 60);
        printf("%-26s %10.2e %10.2e %6d %10.2e %10.2e %10.2e %5d\n",
               cs.name, lm, d.residual, d.iters, d.residualF,
               std::abs(d.detJ), std::abs(d.tau), d.multiplicity);
        if (cs.expectMult == 2) {
            check(d.converged && d.multiplicity == 2, cs.name);
            check(d.residualF < 1e-13, "point coincidence at machine precision");
            check(d.iters <= 10, "quadratic convergence in few iterations");
            check(std::abs(d.tau) > 1e-6, "fold margin tau non-zero");
        } else if (cs.expectMult == 3) {
            check(d.multiplicity == 3, "osculating flagged as multiplicity >= 3");
        } else {
            check(!d.converged, "near-tangent refused (no exact contact)");
        }
    }

    // ---- 随机批量：随机抛物线 + 其某点切线，构造严格相切对 ----
    struct RNG {
        uint32_t s; explicit RNG(uint32_t x) : s(x) {}
        double nextF() { s += 0x6D2B79F5u; uint64_t t = s; t = (t ^ (t >> 15)) * (t | 1u);
                         t ^= t + ((t ^ (t >> 7)) * (t | 61u)) ^ ((t ^ (t >> 14)) << 32);
                         uint32_t r = (uint32_t)(t ^ (t >> 14)); return (double)r / 4294967296.0; }
    };
    RNG rng(20261218);
    const int N = 200;
    int okPt = 0, okMult = 0, refused = 0, Kz = 0;
    double sumIt = 0, sumRes = 0, sumTau = 0, sumLm = 0;
    for (int i = 0; i < N; ++i) {
        const double a = 0.3 + 0.4 * rng.nextF();
        NURBSCurve c1 = fromPoints({ {0, 0}, {0.5, a}, {1, 0} }, 2);
        const double t0 = 0.15 + 0.7 * rng.nextF();
        const Point2 P = evaluatePoint(c1, t0);
        const Point2 T = evaluateTangent(c1, t0);
        const double len = 0.8 + 0.6 * rng.nextF();
        NURBSCurve c2 = fromPoints({ {P.x - len * T.x, P.y - len * T.y},
                                     {P.x + len * T.x, P.y + len * T.y} }, 1);
        double ul = t0 + 0.01 * (rng.nextF() - 0.5), vl = 0.5;
        sumLm += refineTangentPoint(c1, c2, ul, vl, 60);
        DeflationResult d = deflateContact(c1, c2, t0 + 0.01 * (rng.nextF() - 0.5), 0.5, 60);
        if (d.residualF < 1e-12) ++okPt; else ++refused;
        if (d.converged && d.multiplicity == 2) ++okMult;
        sumIt += d.iters; sumRes += d.residual; sumTau += std::abs(d.tau);
        Interval U(d.u - 1e-3, d.u + 1e-3), V(d.v - 1e-3, d.v + 1e-3);
        if (proveUniqueInBox(c1, c2, U, V)) ++Kz;
    }
    printf("\nrandom tangency batch (parabola + its own tangent line)\n");
    printf("  pairs=%d  exact contact=%d  multiplicity-2=%d  refused=%d  Krawczyk-accepted=%d\n",
           N, okPt, okMult, refused, Kz);
    printf("  mean iters=%.2f  mean |Phi|=%.2e  mean |tau|=%.2e  mean LM residual=%.2e\n",
           sumIt / N, sumRes / N, sumTau / N, sumLm / N);
    check(okPt >= (int)(0.98 * N), "batch: exact contact found for >=98%");
    check(okMult >= (int)(0.98 * N), "batch: multiplicity-2 certified for >=98%");
    check(Kz == 0, "batch: transversal Krawczyk alone accepts none");

    // ---- 区间证书 ----
    printf("\ninterval order-two certificate (gap tolerance 1e-8)\n");
    {
        const double gapTol = 1e-8;
        NURBSCurve c1 = fromPoints({ {0, 0}, {0.5, 0.5}, {1, 0} }, 2);
        NURBSCurve c2 = fromPoints({ {-0.5, 0.25}, {1.5, 0.25} }, 1);
        DeflationResult d = deflateContact(c1, c2, 0.5, 0.5, 60);
        for (double h : {1e-3, 1e-5, 1e-7, 1e-9}) {
            auto cert = certifyOrderTwo(c1, c2, Interval(d.u - h, d.u + h), Interval(d.v - h, d.v + h), gapTol);
            printf("  h=%.0e  certified=%d  rankDef=%d  gapOK=%d  gap<=%.2e  |det|max=%.2e  margin=%.2e\n",
                   h, (int)cert.certified, (int)cert.rankDeficient, (int)cert.gapWithinTolerance,
                   cert.gapUpper, cert.detAbsMax, cert.orderMargin);
            if (h == 1e-9) check(cert.certified, "interval order-two certificate holds at h=1e-9");
            if (h == 1e-7) check(!cert.gapWithinTolerance, "gap bound at h=1e-7 exceeds 1e-8 tolerance");
        }
        // 近相切（无交点）：即使 det J 在盒内为 0，也必须被间隙判据拒绝
        NURBSCurve c4 = fromPoints({ {-0.5, 0.25 + 1e-6}, {1.5, 0.25 + 1e-6} }, 1);
        auto cert4 = certifyOrderTwo(c1, c4, Interval(d.u - 1e-9, d.u + 1e-9), Interval(d.v - 1e-9, d.v + 1e-9), gapTol);
        printf("  near-tangent (gap 1e-6) certified=%d (must be 0)\n", (int)cert4.certified);
        check(!cert4.certified, "near-tangent pair not certified as contact");
        NURBSCurve c3 = quarterCircle({0.5, -0.25}, 0.5, 0.0);
        // osculating：解析接触点在 (u,v)=(0.5,1)，deflation 在该点退化（τ=0）故取解析值
        DeflationResult d3; d3.u = 0.5; d3.v = 1.0;
        auto cert3 = certifyOrderTwo(c1, c3, Interval(d3.u - 1e-9, d3.u + 1e-9), Interval(d3.v - 1e-9, d3.v + 1e-9), gapTol);
        printf("  osculating pair certified=%d (must be 0)\n", (int)cert3.certified);
        check(!cert3.certified, "osculating contact not certified as order two");
    }

    // ---- 按几何类型刷：每类 50 对精确相切 ----
    printf("\nper-type tangency sweep (50 pairs each)\n");
    struct Row { const char* name; int pairs, certified, order3; double meanIt, meanTau, meanGap; };
    std::vector<Row> rows;
    {
        RNG r2(777);
        // (a) 二次 Bézier + 其切线
        {
            Row r{ "quadratic - tangent line", 0, 0, 0, 0, 0, 0 };
            for (int i = 0; i < 50; ++i) {
                const double a = 0.3 + 0.5 * r2.nextF();
                NURBSCurve c1 = fromPoints({ {0, 0}, {0.5, a}, {1, 0} }, 2);
                const double t0 = 0.1 + 0.8 * r2.nextF();
                const Point2 P = evaluatePoint(c1, t0), T = evaluateTangent(c1, t0);
                NURBSCurve c2 = fromPoints({ {P.x - T.x, P.y - T.y}, {P.x + T.x, P.y + T.y} }, 1);
                DeflationResult d = deflateContact(c1, c2, t0 + 0.02, 0.5, 60);
                r.pairs++; if (d.converged && d.multiplicity == 2) ++r.certified; else if (d.multiplicity == 3) ++r.order3;
                r.meanIt += d.iters; r.meanTau += std::abs(d.tau); r.meanGap += d.residualF;
            }
            r.meanIt /= r.pairs; r.meanTau /= r.pairs; r.meanGap /= r.pairs;
            rows.push_back(r);
        }
        // (b) 三次 Bézier + 其切线
        {
            Row r{ "cubic - tangent line", 0, 0, 0, 0, 0, 0 };
            for (int i = 0; i < 50; ++i) {
                std::vector<Point2> p(4);
                for (int k = 0; k < 4; ++k) p[k] = { 0.7 * k / 3.0, 0.5 * r2.nextF() - 0.1 };
                NURBSCurve c1 = fromPoints(p, 3);
                const double t0 = 0.15 + 0.7 * r2.nextF();
                const Point2 P = evaluatePoint(c1, t0), T = evaluateTangent(c1, t0);
                NURBSCurve c2 = fromPoints({ {P.x - T.x, P.y - T.y}, {P.x + T.x, P.y + T.y} }, 1);
                DeflationResult d = deflateContact(c1, c2, t0 + 0.02, 0.5, 60);
                for (double du : { -0.05, 0.05, -0.15, 0.15 }) {
                    DeflationResult e = deflateContact(c1, c2, t0 + du, 0.5 + 2 * du, 60);
                    if (e.residual < d.residual) d = e;
                    if (d.converged) break;
                }
                r.pairs++; if (d.converged && d.multiplicity == 2) ++r.certified; else if (d.multiplicity == 3) ++r.order3;
                else printf("  [cubic miss] t0=%.3f res=%.2e it=%d tau=%.2e\n", t0, d.residual, d.iters, d.tau);
                r.meanIt += d.iters; r.meanTau += std::abs(d.tau); r.meanGap += d.residualF;
            }
            r.meanIt /= r.pairs; r.meanTau /= r.pairs; r.meanGap /= r.pairs;
            rows.push_back(r);
        }
        // (c) 有理圆弧 + 其切线（带权，测试非多项式）
        {
            Row r{ "rational arc - tangent line", 0, 0, 0, 0, 0, 0 };
            for (int i = 0; i < 50; ++i) {
                const double th = 0.2 + 1.2 * r2.nextF();
                NURBSCurve c1 = quarterCircle({0, 0}, 0.5 + r2.nextF(), th);
                const double t0 = 0.2 + 0.6 * r2.nextF();
                const Point2 P = evaluatePoint(c1, t0), T = evaluateTangent(c1, t0);
                NURBSCurve c2 = fromPoints({ {P.x - T.x, P.y - T.y}, {P.x + T.x, P.y + T.y} }, 1);
                DeflationResult d = deflateContact(c1, c2, t0 + 0.02 * (r2.nextF() - 0.5), 0.5, 60);
                r.pairs++; if (d.converged && d.multiplicity == 2) ++r.certified; else if (d.multiplicity == 3) ++r.order3;
                r.meanIt += d.iters; r.meanTau += std::abs(d.tau); r.meanGap += d.residualF;
            }
            r.meanIt /= r.pairs; r.meanTau /= r.pairs; r.meanGap /= r.pairs;
            rows.push_back(r);
        }
        // (d) 两圆弧外切（曲率不同 → 重数 2）
        {
            Row r{ "arc - arc external tangency", 0, 0, 0, 0, 0, 0 };
            int ok = 0;
            for (int i = 0; i < 50; ++i) {
                const double th = 0.2 + 1.2 * r2.nextF();
                const double r1 = 0.4 + 0.6 * r2.nextF(), r2r = 0.3 + 0.5 * r2.nextF();
                NURBSCurve c1 = quarterCircle({0, 0}, r1, th);
                const Point2 P{ r1 * std::cos(th), r1 * std::sin(th) };
                const Point2 O2{ P.x + r2r * std::cos(th), P.y + r2r * std::sin(th) };
                NURBSCurve c2 = quarterCircle(O2, r2r, th + M_PI);
                DeflationResult d = deflateContact(c1, c2, 0.03, 0.03, 60);
                r.pairs++; if (d.converged && d.multiplicity == 2) { ++r.certified; ++ok; } else if (d.multiplicity == 3) ++r.order3;
                r.meanIt += d.iters; r.meanTau += std::abs(d.tau); r.meanGap += d.residualF;
            }
            r.meanIt /= r.pairs; r.meanTau /= r.pairs; r.meanGap /= r.pairs;
            rows.push_back(r);
        }
    }
    printf("  %-30s %6s %10s %7s %8s %10s\n", "type", "pairs", "mult-2", "mult>=3", "mean it", "mean gap");
    int totalPairs = 0, totalCert = 0;
    for (auto& r : rows) {
        printf("  %-30s %6d %10d %7d %8.2f %10.2e\n", r.name, r.pairs, r.certified, r.order3, r.meanIt, r.meanGap);
        totalPairs += r.pairs; totalCert += r.certified;
    }
    printf("  %-30s %6d %10d %7s %8s\n", "total", totalPairs, totalCert, "", "");
    check(totalCert >= (int)(0.95 * totalPairs), "per-type sweep: >=95% certified as multiplicity two");

    printf("\npassed %d, failed %d\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
