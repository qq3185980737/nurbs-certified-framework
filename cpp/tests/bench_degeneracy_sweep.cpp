// ============================================================================
// bench_degeneracy_sweep.cpp — 退化判定阈值扰动扫描（对应审稿意见第 7 条）
//
// 原稿的三个阈值（点退化 1e-12、共线 1e-9、权重 1e-6）写死在代码里，
// 论文却宣称“参数不是调出来的”。本基准把阈值暴露为可设置项
// （setDegeneracyThresholds），在真值已知的四类构造上各扫 0.1x / 1x / 10x，
// 报出误分类个数：阈值若真是被调到最优，两侧应有可解释的退化，而不是持平。
//
// 四类构造（每类 500 例，真值由构造给出）：
//   POINT      : 三个控制点落在直径 1e-13 的圆内
//   COLLINEAR  : 控制点严格共线（法向偏差 <= 1e-11）
//   RATIONAL   : 最小权重 1e-7（< WEIGHT）
//   REGULAR    : 一般曲线，不得被判为任何退化
//
// 用法： bench_degeneracy_sweep
// ============================================================================
#include "nurbs/accelerated_solver.hpp"
#include "nurbs/nurbs_core.hpp"
#include <cstdio>
#include <cmath>
#include <vector>

using namespace nurbs;

namespace {
uint32_t seed = 20261219u;
double rnd() { seed = seed * 1664525u + 1013904223u; return (seed >> 8) / 16777216.0; }

NURBSCurve makePoint() {
    const double cx = rnd(), cy = rnd() - 0.5;
    const double eps = 5e-14;   // 直径 1e-13
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(3);
    for (int i = 0; i < 3; ++i) {
        const double a = 2 * 3.141592653589793 * i / 3.0;
        c.controlPoints[i] = { cx + eps * std::cos(a), cy + eps * std::sin(a), 1.0 };
    }
    c.knots = { 0, 0, 0, 1, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve makeCollinear() {
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(3);
    const double x0 = rnd(), y0 = rnd() - 0.5;
    const double th = 6.283185307179586 * rnd();
    const double dx = std::cos(th), dy = std::sin(th);
    const double ts[3] = { 0.0, 0.45 + 0.1 * rnd(), 1.0 };
    for (int i = 0; i < 3; ++i) {
        const double off = 1e-12 * (rnd() - 0.5);   // 法向偏差 <= 5e-13
        c.controlPoints[i] = { x0 + ts[i] * dx - off * dy, y0 + ts[i] * dy + off * dx, 1.0 };
    }
    c.knots = { 0, 0, 0, 1, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve makeRational() {
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(3);
    for (int i = 0; i < 3; ++i) c.controlPoints[i] = { rnd(), rnd() - 0.5, 1.0 };
    c.controlPoints[1].w = 1e-7;   // < WEIGHT
    c.knots = { 0, 0, 0, 1, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve makeRegular() {
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(3);
    for (int i = 0; i < 3; ++i) c.controlPoints[i] = { rnd(), rnd() - 0.5, 0.5 + rnd() };
    c.knots = { 0, 0, 0, 1, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}

const char* NAME[4] = { "POINT", "COLLINEAR", "RATIONAL", "REGULAR" };
CurveDegeneracy TRUTH[4] = { CurveDegeneracy::POINT, CurveDegeneracy::COLLINEAR,
                             CurveDegeneracy::RATIONAL, CurveDegeneracy::NONE };

// 一轮扫描：三阈值同乘 factor（独立扫描见 main）
long long runRound(double fp, double fc, double fw, int n, const char* tag,
                   long long perClass[4]) {
    setDegeneracyThresholds(1e-12 * fp, 1e-9 * fc, 1e-6 * fw);
    long long wrong = 0;
    for (int k = 0; k < 4; ++k) {
        perClass[k] = 0;
        for (int i = 0; i < n; ++i) {
            NURBSCurve c;
            switch (k) {
                case 0: c = makePoint(); break;
                case 1: c = makeCollinear(); break;
                case 2: c = makeRational(); break;
                default: c = makeRegular(); break;
            }
            if (detectDegeneracy(c) != TRUTH[k]) { ++perClass[k]; ++wrong; }
        }
    }
    std::printf("%-14s %.1e/%.1e/%.1e  %6lld %6lld %6lld %6lld   total %lld\n", tag,
                1e-12 * fp, 1e-9 * fc, 1e-6 * fw,
                perClass[0], perClass[1], perClass[2], perClass[3], wrong);
    return wrong;
}
} // namespace

int main(int argc, char** argv) {
    const int n = argc > 1 ? std::atoi(argv[1]) : 500;
    std::printf("==== degeneracy threshold sweep (n = %d per class) ====\n", n);
    std::printf("%-14s %-24s %6s %6s %6s %6s\n", "setting", "eps_p/eps_c/eps_w",
                NAME[0], NAME[1], NAME[2], NAME[3]);
    long long pc[4];

    // 1) 三阈值同时 x0.1 / x1 / x10
    runRound(0.1, 0.1, 0.1, n, "all x0.1", pc);
    runRound(1.0, 1.0, 1.0, n, "default", pc);
    runRound(10.0, 10.0, 10.0, n, "all x10", pc);
    std::printf("\n");

    // 2) 单个阈值 x0.1 / x10（另外两个保持默认）
    std::printf("--- single-threshold perturbation ---\n");
    runRound(0.1, 1.0, 1.0, n, "eps_p x0.1", pc);
    runRound(10.0, 1.0, 1.0, n, "eps_p x10", pc);
    runRound(1.0, 0.1, 1.0, n, "eps_c x0.1", pc);
    runRound(1.0, 10.0, 1.0, n, "eps_c x10", pc);
    runRound(1.0, 1.0, 0.1, n, "eps_w x0.1", pc);
    runRound(1.0, 1.0, 10.0, n, "eps_w x10", pc);
    std::printf("\n--- wide perturbation (1e-3 / 1e3) ---\n");
    runRound(1e-3, 1.0, 1.0, n, "eps_p x1e-3", pc);
    runRound(1e3, 1.0, 1.0, n, "eps_p x1e3", pc);
    runRound(1.0, 1e-3, 1.0, n, "eps_c x1e-3", pc);
    runRound(1.0, 1e3, 1.0, n, "eps_c x1e3", pc);
    runRound(1.0, 1.0, 1e-3, n, "eps_w x1e-3", pc);
    runRound(1.0, 1.0, 1e3, n, "eps_w x1e3", pc);

    std::printf("\ncolumns = misclassified cases per class (truth given by construction);\n");
    std::printf("a threshold that is genuinely tuned shows a rise on the side that crosses the fixture scale.\n");
    return 0;
}

