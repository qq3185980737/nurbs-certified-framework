// ============================================================================
// bench_locus_squarefree.cpp — 正维数解集：square-free 约化 vs 原始盒带
//   fixture D（bench_ssi 场景 D）：f = (s−t)^2，真解集 = 对角线 s=t（1 维）。
//   对照：
//     ① 原始 f 的区间排除 + 细分（重因子 → 依赖膨胀）→ 盒数
//     ② square-free 部分 g=(s−t) 的区间排除 + 细分 → 盒数、连通链、首尾贯通
//   并给出 g 的约化精度（残差）与 f/g 的整除残差。
// ============================================================================
#include "nurbs/locus_squarefree.hpp"
#include <cstdio>
#include <cmath>

using namespace nurbs;

int main() {
    // f = s^2 - 2 s t + t^2
    BiPoly f{ { { 0.0, 0.0, 1.0 }, { 0.0, -2.0 }, { 1.0 } } };
    printf("==== 正维数解集：f=(s-t)^2，域 [0,1]^2 ====\n\n");

    double res = 0;
    BiPoly g;
    bool ok = squareFreePart(f, g, &res);
    printf("square-free 约化: %s，g 的次数 degS=%d degT=%d，整除残差 %.2e\n",
           ok ? "成功" : "未约化（已 square-free 或除不尽）", g.degS(), g.degT(), res);
    printf("  g 系数: ");
    for (size_t i = 0; i < g.a.size(); ++i)
        for (size_t j = 0; j < g.a[i].size(); ++j)
            if (std::fabs(g.a[i][j]) > 1e-12) printf("a[%zu][%zu]=%.3f ", i, j, g.a[i][j]);
    printf("\n  校验 g(0.5,0.5)=%.2e g(0.2,0.8)=%.2e g(0.8,0.8)=%.2e\n\n",
           g.eval(0.5, 0.5), g.eval(0.2, 0.8), g.eval(0.8, 0.8));

    for (double tol : { 1e-3 }) {
        LocusCount cf = countAdaptive(f, 0, 1, 0, 1, tol);
        LocusCount cg = countAdaptive(g, 0, 1, 0, 1, tol);
        printf("自适应二分（与 bench_ssi 同口径）tol=%.0e\n", tol);
        printf("  原始 f: 排除盒=%lld 覆盖盒=%lld\n", cf.excluded, cf.kept);
        printf("  约化 g: 排除盒=%lld 覆盖盒=%lld  → 下降 %.1f 倍\n\n",
               cg.excluded, cg.kept, cg.kept ? (double)cf.kept / (double)cg.kept : 0.0);
        LocusReport rf = traceLocus(f, 0, 1, 0, 1, tol);
        LocusReport rg = traceLocus(g, 0, 1, 0, 1, tol);
        printf("均匀网格 tol=%.0e\n", tol);
        printf("  [原始 f=(s-t)^2] 保留盒=%lld 连通链=%d 最大链=%lld 首尾贯通=%s\n",
               rf.kept, rf.chains, rf.largestChain, rf.cornerToCorner ? "yes" : "no");
        printf("  [square-free g]  保留盒=%lld 连通链=%d 最大链=%lld 首尾贯通=%s\n\n",
               rg.kept, rg.chains, rg.largestChain, rg.cornerToCorner ? "yes" : "no");
    }

    // 另一例：f=(s^2+t^2-0.25)^2（圆的重根），检验约化的通用性
    BiPoly h;
    h.a.assign(5, std::vector<double>(5, 0.0));
    h.a[0][0] = 0.0625; h.a[0][2] = -0.5; h.a[0][4] = 1.0;
    h.a[2][0] = -0.5;  h.a[2][2] = 2.0;
    h.a[4][0] = 1.0;
    double r2 = 0; BiPoly hg;
    bool ok2 = squareFreePart(h, hg, &r2);
    printf("==== 第二例：f=(s^2+t^2-0.25)^2（重根圆）====\n");
    printf("  伪余式序列: %s，整除残差 %.2e\n", ok2 ? "成功" : "失败", r2);
    if (!ok2) {
        double r3 = 0; BiPoly hls;
        bool ok3 = squareFactorLS(h, hls, &r3);
        printf("  最小二乘恢复: %s，验证网格残差 %.2e，degS=%d degT=%d\n",
               ok3 ? "成功" : "失败", r3, hls.degS(), hls.degT());
        if (ok3) {
            printf("    q 系数: ");
            for (size_t i = 0; i < hls.a.size(); ++i)
                for (size_t j = 0; j < hls.a[i].size(); ++j)
                    if (std::fabs(hls.a[i][j]) > 1e-12) printf("a[%zu][%zu]=%.4f ", i, j, hls.a[i][j]);
            printf("\n    q(0,0)=%.4f（应 -0.25 或 +0.25）  q(0.5,0.5)=%.4f（应 0.25）\n",
                   hls.eval(0.0, 0.0), hls.eval(0.5, 0.5));
            hg = hls; ok2 = true; r2 = r3;
        }
    }
    printf("  约化结果 g(0.5,0)=%.3f（应为 0，圆过该点）  g(0.5,0.5)=%.3f（应为 0.25）\n",
           hg.eval(0.5, 0.0), hg.eval(0.5, 0.5));
    LocusReport rh = traceLocus(h, 0, 1, 0, 1, 1e-3);
    LocusReport rhg = traceLocus(hg, 0, 1, 0, 1, 1e-3);
    printf("  tol=1e-3: 原始保留盒=%lld 链=%d 最大链=%lld；约化后保留盒=%lld 链=%d 最大链=%lld\n",
           rh.kept, rh.chains, rh.largestChain, rhg.kept, rhg.chains, rhg.largestChain);
    return 0;
}
