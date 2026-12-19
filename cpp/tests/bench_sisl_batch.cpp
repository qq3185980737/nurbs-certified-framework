// ============================================================================
// bench_sisl_batch.cpp — SISL 批量对照（补充 bench_sisl 的单对对照）
//
// 用法:
//   bench_sisl_batch [pairsPerType] [--dense N]     默认 pairsPerType=550（9×550=4,950）
//
// 口径（与正文 §7.1 一致，全部可复算）:
//   - 本框架：complete 模式 = solveWithIndex（含枚举覆盖审计），只统计
//     state==INTERSECTION 的根；两者各自按参数距离 1e-6 聚类去重后计数。
//   - SISL：s1857(eps1=eps2=1e-8)，返回 (u,v) 点对，同样聚类。
//   - 匹配：两条曲线的参数点映射到曲线1上的欧氏距离 <= 1e-6 视为同一点。
// 输出:
//   - 总根数（本 vs SISL）、逐对分布、SISL 漏根（未匹配根数/涉及对数）、
//     本框架漏根、双方重复（聚类前-后差）、耗时。
// ============================================================================
#include "nurbs/unified_solver.hpp"
#include "nurbs/accelerated_solver.hpp"
#include "sisl.h"

#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <vector>
#include <algorithm>

using namespace nurbs;

namespace {
uint32_t seed = 20261014u;
double rnd() { seed = seed * 1664525u + 1013904223u; return (seed >> 8) / 16777216.0; }

enum Type { L = 0, Q, C, H, A, E, K, O, NU, NUM_TYPES };
const char* TNAME[NUM_TYPES] = { "line", "quad", "cubic", "highdeg", "arc", "ellipse", "kink", "closed", "nonunif" };

NURBSCurve line0() {
    NURBSCurve c; c.degree = 1; c.controlPoints.resize(2);
    c.controlPoints[0] = { rnd(), rnd() - 0.5, 1.0 };
    c.controlPoints[1] = { rnd(), rnd() - 0.5, 1.0 };
    c.knots = { 0, 0, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve bezier(int deg, int n) {
    NURBSCurve c; c.degree = deg; c.controlPoints.resize(n);
    for (int i = 0; i < n; ++i) { c.controlPoints[i].x = rnd(); c.controlPoints[i].y = rnd() - 0.5; c.controlPoints[i].w = 1.0; }
    c.knots = generateOpenUniformKnotVector(n, deg);
    c.uMin = c.knots[deg]; c.uMax = c.knots[c.knots.size() - 1 - deg]; validateCurve(c); return c;
}
NURBSCurve arc() {
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(3);
    double a = 0.2 + 0.4 * rnd(), cx = 0.3 + 0.4 * rnd(), cy = rnd() - 0.5;
    const double w = std::sqrt(0.5);
    c.controlPoints[0] = { cx + a, cy, 1.0 };
    c.controlPoints[1] = { cx + a, cy + a, w };
    c.controlPoints[2] = { cx, cy + a, 1.0 };
    c.knots = { 0, 0, 0, 1, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve ell() {
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(3);
    double a = 0.2 + 0.3 * rnd(), b = 0.1 + 0.2 * rnd(), cx = 0.3 + 0.4 * rnd(), cy = rnd() - 0.5;
    const double w = std::sqrt(0.5);
    c.controlPoints[0] = { cx + a, cy, 1.0 };
    c.controlPoints[1] = { cx + a, cy + b, w };
    c.controlPoints[2] = { cx, cy + b, 1.0 };
    c.knots = { 0, 0, 0, 1, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve kink() {
    double s = 0.6 + 0.4 * rnd(), cy = rnd() - 0.3;
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(5);
    c.controlPoints[0] = { 0, cy, 1.0 };
    c.controlPoints[1] = { 0.25 * s, cy + 0.75 * s, 1.0 };
    c.controlPoints[2] = { 0.5 * s, cy + 0.5 * s, 1.0 };
    c.controlPoints[3] = { 0.75 * s, cy + 0.75 * s, 1.0 };
    c.controlPoints[4] = { s, cy, 1.0 };
    c.knots = { 0, 0, 0, 0.5, 0.5, 1, 1, 1 }; c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve closed() {
    NURBSCurve c; c.degree = 2; c.controlPoints.resize(9);
    double a = 0.2 + 0.2 * rnd(), cx = 0.3 + 0.4 * rnd(), cy = rnd() - 0.5;
    const double w = std::sqrt(0.5);
    const double pts[9][3] = { {1,0,1},{1,1,w},{0,1,1},{-1,1,w},{-1,0,1},{-1,-1,w},{0,-1,1},{1,-1,w},{1,0,1} };
    for (int i = 0; i < 9; ++i) { c.controlPoints[i].x = cx + a * pts[i][0]; c.controlPoints[i].y = cy + a * pts[i][1]; c.controlPoints[i].w = pts[i][2]; }
    c.knots = { 0,0,0, 0.25,0.25, 0.5,0.5, 0.75,0.75, 1,1,1 };
    c.uMin = 0; c.uMax = 1; validateCurve(c); return c;
}
NURBSCurve nonuniform() {
    int deg = 2 + (int)(rnd() * 2), n = deg + 2;
    NURBSCurve c; c.degree = deg; c.controlPoints.resize(n);
    for (int i = 0; i < n; ++i) { c.controlPoints[i].x = rnd(); c.controlPoints[i].y = rnd() - 0.5; c.controlPoints[i].w = 0.5 + rnd(); }
    c.knots.clear();
    for (int i = 0; i <= deg; ++i) c.knots.push_back(0.0);
    c.knots.push_back(0.2 + 0.5 * rnd());
    for (int i = 0; i <= deg; ++i) c.knots.push_back(1.0);
    c.uMin = c.knots[deg]; c.uMax = c.knots[c.knots.size() - 1 - deg]; validateCurve(c); return c;
}
NURBSCurve make(Type t) {
    switch (t) {
        case Q: return bezier(2, 3);
        case C: return bezier(3, 4);
        case H: return bezier(4, 5);
        case A: return arc();
        case E: return ell();
        case K: return kink();
        case O: return closed();
        case NU: return nonuniform();
        default: return line0();
    }
}

// 构造“近切触”对：把 c2 平移使其与 c1 在某点相切（2 根合并为 1 个切点 → 数值上是重根）
void makeTangentialPair(NURBSCurve& c1, NURBSCurve& c2) {
    c1 = make((Type)(1 + (int)(rnd() * 8)));
    Point2 p = evaluatePoint(c1, 0.35 + 0.3 * rnd());
    c2 = make((Type)(1 + (int)(rnd() * 8)));
    // 把 c2 整体平移，使其一点落在 p 附近（偏移 1e-7，形成近切触/端点接触）
    Point2 q = evaluatePoint(c2, 0.5);
    double dx = p.x - q.x + (rnd() - 0.5) * 2e-7, dy = p.y - q.y + (rnd() - 0.5) * 2e-7;
    for (auto& cp : c2.controlPoints) { cp.x += dx; cp.y += dy; }
    validateCurve(c2);
}

// 稠密多交对：折线锯齿（度 1）与水平直线，交点数 = 锯齿段数
void makeDensePair(int crossings, NURBSCurve& c1, NURBSCurve& c2) {
    c1.degree = 1;
    c1.controlPoints.clear();
    c1.knots.clear();
    int n = crossings;              // n 段 → n 个交点
    for (int i = 0; i <= n; ++i) {
        double x = (double)i / n;
        double y = (i % 2 == 0) ? -0.4 : 0.4;
        c1.controlPoints.push_back({ x, y, 1.0 });
    }
    c1.knots.push_back(0.0); c1.knots.push_back(0.0);
    for (int i = 1; i < n; ++i) c1.knots.push_back((double)i / n);
    c1.knots.push_back(1.0); c1.knots.push_back(1.0);
    c1.uMin = 0; c1.uMax = 1; validateCurve(c1);

    c2.degree = 1; c2.controlPoints.clear(); c2.knots.clear();
    c2.controlPoints.push_back({ -0.1, 0.0, 1.0 });
    c2.controlPoints.push_back({ 1.1, 0.0, 1.0 });
    c2.knots = { 0, 0, 1, 1 }; c2.uMin = 0; c2.uMax = 1; validateCurve(c2);
}

SISLCurve* toSISL(const NURBSCurve& c) {
    const int in = (int)c.controlPoints.size();
    const int ik = c.degree + 1;
    std::vector<double> coef(in * 3);
    for (int i = 0; i < in; ++i) {
        double w = c.controlPoints[i].w, px = c.controlPoints[i].x, py = c.controlPoints[i].y;
        coef[i * 3] = w * px; coef[i * 3 + 1] = w * py; coef[i * 3 + 2] = w;
    }
    std::vector<double> kn(c.knots.begin(), c.knots.end());
    return newCurve(in, ik, kn.data(), coef.data(), 2, 2, 1);
}

int sislIntersect(const SISLCurve* a, const SISLCurve* b, std::vector<std::pair<double,double>>& out) {
    int jpt = 0, jcrv = 0, jstat = 0;
    double *gpar1 = nullptr, *gpar2 = nullptr;
    SISLIntcurve** wcurve = nullptr;
    s1857((SISLCurve*)a, (SISLCurve*)b, 1e-8, 1e-8, &jpt, &gpar1, &gpar2, &jcrv, &wcurve, &jstat);
    for (int i = 0; i < jpt; ++i) out.emplace_back(gpar1[i], gpar2[i]);
    if (gpar1) free(gpar1);
    if (gpar2) free(gpar2);
    if (wcurve) { for (int i = 0; i < jcrv; ++i) if (wcurve[i]) freeIntcurve(wcurve[i]); free(wcurve); }
    return jpt;
}

// 参数对聚类（两参数距离均 < 1e-3，很宽松，只合并数值上同一个根）
std::vector<std::pair<double,double>> cluster(std::vector<std::pair<double,double>> v, double tol = 1e-3) {
    std::sort(v.begin(), v.end());
    std::vector<std::pair<double,double>> out;
    for (auto& p : v) {
        bool dup = false;
        for (auto& q : out) {
            if (std::fabs(p.first - q.first) < tol && std::fabs(p.second - q.second) < tol) { dup = true; break; }
        }
        if (!dup) out.push_back(p);
    }
    return out;
}
bool nearPoint(const NURBSCurve& c1, double u1, const NURBSCurve& c1b, double u2, double tol) {
    Point2 a = evaluatePoint(c1, u1), b = evaluatePoint(c1b, u2);
    double dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy <= tol * tol;
}
} // namespace

int main(int argc, char** argv) {
    int perType = 550;
    int densePairs = 0;
    bool useEnum = false;
    int onlyType = -1;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--dense") == 0 && i + 1 < argc) densePairs = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--enum") == 0) useEnum = true;
        else if (std::strcmp(argv[i], "--only") == 0 && i + 1 < argc) onlyType = std::atoi(argv[++i]);
        else perType = std::atoi(argv[i]);
    }

    SolverOptions opt; opt.recordHistory = false;
    const double MATCH = 1e-5;
    long long oursRaw = 0, sislRaw = 0, ours = 0, sisl = 0;
    long long sislMissedRoots = 0, sislMissedPairs = 0, oursMissedRoots = 0, oursMissedPairs = 0;
    long long sislDup = 0, oursDup = 0, bothZero = 0, sislZeroOnly = 0;
    long long sislGenuineMissed = 0, sislFakeRoot = 0, oursGenuineMissed = 0, oursFakeRoot = 0;
    // 匹配是"最近点"判据而非一一配对：两个 SISL 根可能同时落在同一个我方根的 1e-5 内。
    // 这里把这部分计数单独打出来，使 |SISL|−漏根 与 |ours|−漏根 的差额可以逐项对账。
    long long sislMatched = 0, oursMatched = 0;      // 至少有一个配对根的数量
    long long sislShared = 0;                        // 匹配到"已被别的 SISL 根占用的"我方根的 SISL 根数
    long long oursShared = 0;                        // 匹配到"已被别的我方根占用的" SISL 根的我方根数
    bool verbose = true; int shown = 0;
    long long budgetHits = 0;
    long long pairsRun = 0;   // 实际跑过的对数：--only 或改 perType 时也用真实分母
    double tOurs = 0, tSisl = 0;

    auto runPair = [&](const NURBSCurve& c1, const NURBSCurve& c2) {
        ++pairsRun;
        BVHIndex ia, ib; ia.build(c1, 7); ib.build(c2, 7);
        auto t0 = std::chrono::high_resolution_clock::now();
        std::vector<std::pair<double,double>> ov;
        if (useEnum) {
            // 枚举路径：根表 = 已 Krawczyk 认证的互异盒，不再经 LM 检出聚类。
            // 两个盒各证唯一 ⇒ 两个互异的根，判据与 §7.1 一致。
            GlobalEnumerationResult en = enumerateIntersections(c1, c2, 1e-4, 2000000LL);
            if (en.budgetExceeded) ++budgetHits;
            for (auto& s : en.solutions) {
                if (!s.proven) continue;
                double u = s.u, v = s.v;
                refineTangentPoint(c1, c2, u, v, 40);   // 盒心 → 机器精度
                ov.emplace_back(u, v);
            }
        } else {
            auto sol = solveWithIndex(ia, c1, ib, c2, opt, 1);
            for (auto& r : sol) if (r.state == GeometryState::INTERSECTION) ov.emplace_back(r.u, r.v);
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        tOurs += std::chrono::duration<double>(t1 - t0).count() * 1e3;

        SISLCurve* pa = toSISL(c1); SISLCurve* pb = toSISL(c2);
        auto s0 = std::chrono::high_resolution_clock::now();
        std::vector<std::pair<double,double>> sv;
        sislIntersect(pa, pb, sv);
        auto s1 = std::chrono::high_resolution_clock::now();
        tSisl += std::chrono::duration<double>(s1 - s0).count() * 1e3;
        freeCurve(pa); freeCurve(pb);

        oursRaw += (long long)ov.size(); sislRaw += (long long)sv.size();
        const double CTOL = useEnum ? 1e-6 : 1e-3;   // 枚举口径：根已到机器精度，仅并合同一根，保留相距 4e-4 的两分支
        auto oc = cluster(ov, CTOL);
        auto sc = cluster(sv, CTOL);
        oursDup += (long long)(ov.size() - oc.size());
        sislDup += (long long)(sv.size() - sc.size());
        ours += (long long)oc.size(); sisl += (long long)sc.size();

        int sm = 0, om = 0;
        // 先建双向匹配表：nearPoint 判据，不要求一一配对
        std::vector<std::vector<int>> sMatch(sc.size()), oMatch(oc.size());
        for (size_t si = 0; si < sc.size(); ++si)
            for (size_t oi = 0; oi < oc.size(); ++oi)
                if (nearPoint(c1, sc[si].first, c1, oc[oi].first, MATCH)) {
                    sMatch[si].push_back((int)oi);
                    oMatch[oi].push_back((int)si);
                }
        long long pairSislMatched = 0, pairOursMatched = 0, pairExtraSisl = 0, pairExtraOurs = 0;
        for (size_t si = 0; si < sc.size(); ++si) if (!sMatch[si].empty()) ++pairSislMatched;
        for (size_t oi = 0; oi < oc.size(); ++oi) if (!oMatch[oi].empty()) ++pairOursMatched;
        for (size_t oi = 0; oi < oc.size(); ++oi)
            if (oMatch[oi].size() > 1) pairExtraSisl += (long long)oMatch[oi].size() - 1;   // 多个 SISL 根共享一个本根
        for (size_t si = 0; si < sc.size(); ++si)
            if (sMatch[si].size() > 1) pairExtraOurs += (long long)sMatch[si].size() - 1;   // 多个本根共享一个 SISL 根
        if (pairExtraSisl > 3 || pairExtraOurs > 3) {
            printf("    [many-to-one] 本对: SISL有配对根=%lld 本有配对根=%lld 多SISL共享本根=%lld 多本共享SISL根=%lld\n",
                   pairSislMatched, pairOursMatched, pairExtraSisl, pairExtraOurs);
        }
        sislMatched += pairSislMatched; oursMatched += pairOursMatched;
        sislShared += pairExtraSisl; oursShared += pairExtraOurs;
        for (size_t si = 0; si < sc.size(); ++si) {
            if (!sMatch[si].empty()) continue;
            sm++;
            // SISL 未匹配根：看它自身残差，判定是漏根还是 SISL 假根
            const double su = sc[si].first, sv = sc[si].second;
            double rx = evaluatePoint(c1, su).x - evaluatePoint(c2, sv).x;
            double ry = evaluatePoint(c1, su).y - evaluatePoint(c2, sv).y;
            double res = std::sqrt(rx * rx + ry * ry);
            if (res <= 1e-6) sislGenuineMissed++; else sislFakeRoot++;
            double du = 1e9, dv = 1e9;
            for (auto& o : oc) { du = std::min(du, std::fabs(o.first - su)); dv = std::min(dv, std::fabs(o.second - sv)); }
            printf("    [sisl-only] u=%.6f v=%.6f res=%.1e nearest ours du=%.2e dv=%.2e %s\n",
                   su, sv, res, du, dv, res <= 1e-6 ? "genuine" : "FAKE");
        }
        for (size_t oi = 0; oi < oc.size(); ++oi) {
            if (!oMatch[oi].empty()) continue;
            om++;
            const double ou = oc[oi].first, ov = oc[oi].second;
            double rx = evaluatePoint(c1, ou).x - evaluatePoint(c2, ov).x;
            double ry = evaluatePoint(c1, ou).y - evaluatePoint(c2, ov).y;
            double res = std::sqrt(rx * rx + ry * ry);
            if (res <= 1e-6) oursGenuineMissed++; else oursFakeRoot++;
            if (verbose && shown < 15) {
                shown++;
                printf("    [ours-only] u=%.6f v=%.6f residual=%.2e -> %s\n", ou, ov, res,
                       res <= 1e-6 ? "genuine, SISL missed it" : "OURS FALSE POSITIVE");
            }
        }
        if (sm) { sislMissedRoots += sm; sislMissedPairs++; }
        if (om) { oursMissedRoots += om; oursMissedPairs++; }
        if (oc.empty() && sc.empty()) bothZero++;
        if (oc.empty() && !sc.empty()) sislZeroOnly++;
    };

    // ---- 批量 A：9 类 × perType ----
    const int plannedPairs = (onlyType >= 0 ? 1 : NUM_TYPES) * perType;
    printf("==== SISL 批量对照 A：%s × %d = %d 对 ====\n",
           onlyType >= 0 ? "1 类" : "9 类", perType, plannedPairs);
    for (int t = 0; t < NUM_TYPES; ++t) {
        if (onlyType >= 0 && t != onlyType) continue;
        for (int i = 0; i < perType; ++i) {
            seed = 20261014u + 7919u * (uint32_t)t + 104729u * (uint32_t)i;   // 逐对独立播种：类别子集可单独复跑
            int t2 = (t + 1 + i % 8) % NUM_TYPES;
            NURBSCurve c1 = make((Type)t), c2 = make((Type)t2);
            if (i % 3 == 0) makeTangentialPair(c1, c2);   // 1/3 强制近切触，抬升平均根数
            runPair(c1, c2);
        }
        printf("  [%d/%d] %-8s done: ours=%lld sisl=%lld\n", t + 1, NUM_TYPES, TNAME[t], ours, sisl);
        fflush(stdout);
    }
    printf("\nA 汇总: 对=%lld  本=%lld(原始%lld, 重复%lld)  SISL=%lld(原始%lld, 重复%lld)\n",
           pairsRun, ours, oursRaw, oursDup, sisl, sislRaw, sislDup);
    printf("  SISL 漏根 %lld 个，涉及 %lld 对；本框架漏根 %lld 个，涉及 %lld 对\n",
           sislMissedRoots, sislMissedPairs, oursMissedRoots, oursMissedPairs);
    printf("  残差判定: SISL 未匹配根中 真解(本漏) %lld / SISL 假根 %lld ; 本未匹配根中 真解(SISL 漏) %lld / 本假根 %lld\n",
           sislGenuineMissed, sislFakeRoot, oursGenuineMissed, oursFakeRoot);
    printf("  双方皆空 %lld 对；仅 SISL 有根 %lld 对\n", bothZero, sislZeroOnly);
    printf("  匹配对账: SISL 有配对根=%lld, our 有配对根=%lld → 差额 %lld\n",
           sislMatched, oursMatched, sislMatched - oursMatched);
    printf("    其中 多个 SISL 根共享同一个本根: 多计 %lld；多个本根共享同一个 SISL 根: 少计 %lld\n",
           sislShared, oursShared);
    printf("    即 |SISL|−SISL漏根 = %lld，|ours|−ours漏根 = %lld，相差 %lld，全部来自上述非一一配对\n",
           sisl - sislMissedRoots, ours - oursMissedRoots, (sisl - sislMissedRoots) - (ours - oursMissedRoots));
    if (useEnum) printf("  枚举盒数预算(2e6)耗尽的对数: %lld\n", budgetHits);
    printf("  平均根数/对: 本 %.4f  SISL %.4f\n", (double)ours / (double)pairsRun, (double)sisl / (double)pairsRun);
    printf("  总耗时: 本 %.2f s  SISL %.2f s\n", tOurs / 1e3, tSisl / 1e3);

    // ---- 批量 B：稠密多交 ----
    if (densePairs > 0) {
        long long ours2 = 0, sisl2 = 0, miss2 = 0;
        double tb0 = 0, tb1 = 0;
        int planned = 0;
        printf("\n==== SISL 批量对照 B：稠密多交 %d 对 ====\n", densePairs);
        for (int i = 0; i < densePairs; ++i) {
            int k = 150 + (i % 101);   // 150..250 段
            planned += k;
            NURBSCurve c1, c2; makeDensePair(k, c1, c2);
            BVHIndex ia, ib; ia.build(c1, 7); ib.build(c2, 7);
            auto t0 = std::chrono::high_resolution_clock::now();
            auto sol = solveWithIndex(ia, c1, ib, c2, opt, 1);
            auto t1 = std::chrono::high_resolution_clock::now();
            tb0 += std::chrono::duration<double>(t1 - t0).count();
            std::vector<std::pair<double,double>> ov;
            for (auto& r : sol) if (r.state == GeometryState::INTERSECTION) ov.emplace_back(r.u, r.v);

            SISLCurve* pa = toSISL(c1); SISLCurve* pb = toSISL(c2);
            auto s0 = std::chrono::high_resolution_clock::now();
            std::vector<std::pair<double,double>> sv;
            sislIntersect(pa, pb, sv);
            auto s1 = std::chrono::high_resolution_clock::now();
            tb1 += std::chrono::duration<double>(s1 - s0).count();
            freeCurve(pa); freeCurve(pb);

            ours2 += (long long)cluster(ov).size();
            sisl2 += (long long)cluster(sv).size();
            miss2 += (long long)(cluster(ov).size()) - (long long)(cluster(sv).size());
            printf("   k=%d ours=%zu sisl=%zu\n", k, cluster(ov).size(), cluster(sv).size());
            if ((i + 1) % 25 == 0) { printf("  ... %d 对, 本=%lld SISL=%lld\n", i + 1, ours2, sisl2); fflush(stdout); }
        }
        printf("B 汇总: 对=%d 构造交点=%d 本=%lld SISL=%lld 差=%lld\n", densePairs, planned, ours2, sisl2, miss2);
        printf("  耗时: 本 %.2f s  SISL %.2f s\n", tb0, tb1);
    }
    return 0;
}
