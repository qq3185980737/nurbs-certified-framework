// ============================================================================
// bench_cover_audit.cpp — 覆盖审计：把“枚举无遗漏”从断言变成计数
//
// 目的（对应审稿意见第 3 条 / 命题 1(c)）：
//   1) 逐对运行区间细分枚举 enumerateIntersections，报出
//      proven（Krawczyk 接受）/ undecided（已达最小盒仍未判定）盒数；
//   2) 用启发式路径 unifiedSolve 求出的每个根，去反查它是否落在
//      某个“已证盒”或“未决盒”内 —— 这是命题 1 里承诺、
//      但此前没有任何代码执行的 reverse coverage check；
//   3) 统计 complete 标志为真的比例（complete 现在由 undecided==0 推出）。
//
// 结论口径：
//   miss = 启发式根既不落在已证盒、也不落在未决盒内的个数。
//   miss > 0 ⇒ 覆盖论证失败；miss = 0 且 undecided 已报出 ⇒ 命题 1 有据。
//
// 用法： bench_cover_audit [per_type] [leafTol]
// ============================================================================
#include "nurbs/unified_solver.hpp"
#include "nurbs/accelerated_solver.hpp"
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <chrono>
#include <thread>
#include <atomic>

using namespace nurbs;

namespace {
uint32_t seed = 20261014u;
double rnd() { seed = seed * 1664525u + 1013904223u; return (seed >> 8) / 16777216.0; }

enum Type { L = 0, Q, C, H, A, E, K, O, NU, NUM_TYPES };
const char* TNAME[NUM_TYPES] = { "line", "quadratic", "cubic", "quartic",
                                 "arc", "ellipse", "kink", "closed", "nonuniform+weights" };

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
        case L: return line0();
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
} // namespace

int main(int argc, char** argv) {
    const int perType = argc > 1 ? std::atoi(argv[1]) : 20;
    const double leafTol = argc > 2 ? std::atof(argv[2]) : 1e-4;
    // argv[3] = "nodefl" 关闭 deflated 相切接管：用于量出这条支路的实际开销。
    const bool deflateOn = !(argc > 3 && std::strcmp(argv[3], "nodefl") == 0);

    std::printf("==== coverage audit: heuristic roots vs certified enumeration ====\n");
    std::printf("per type = %d, leafTol = %.1e\n\n", perType, leafTol);
    std::printf("%-22s %6s %6s %6s %8s %8s %8s %10s %6s %7s %7s %6s %6s\n",
                "type", "pairs", "roots", "tang", "proven", "undecid", "free", "evalBoxes", "compl", "miss", "time_s", "dup", "unhit");
    std::printf("%-22s %6s %6s %6s %6s %6s\n",
                "  + deflation", "att", "cert", "boxes", "oscul", "refus");

    long long gPairs = 0, gRoots = 0, gTang = 0, gProven = 0, gUndec = 0, gFree = 0, gBoxes = 0, gComplete = 0, gMiss = 0;
    long long gAtt = 0, gCert = 0, gDeflBox = 0, gOsc = 0, gRef = 0, gPairsWithDefl = 0;
    long long clsTotal = 0, clsDup = 0, clsTangential = 0, clsEnd = 0, clsOther = 0, clsBoxesHit = 0, clsUnhitProven = 0;
    double gTime = 0;

    // 与 bench_massive 完全相同的取样顺序：先按类型整池生成，再跨类型配对，
    // 保证同一 seed 下取到的曲线与论文表 1 一致。
    std::vector<std::vector<NURBSCurve>> pool(NUM_TYPES);
    for (int t = 0; t < NUM_TYPES; ++t)
        for (int i = 0; i < perType; ++i) pool[t].push_back(make((Type)t));

    for (int t = 0; t < NUM_TYPES; ++t) {
        long long roots = 0, tang = 0, proven = 0, undec = 0, freeb = 0, boxes = 0, complete = 0, miss = 0;
        long long att = 0, cert = 0, deflBox = 0, osc = 0, ref = 0, pairsWithDefl = 0;
        const auto t0 = std::chrono::steady_clock::now();
        long long typeDup = 0, typeUnhit = 0;

        // ---- 跨对并行（2026-12-19）----
        // 枚举是每对独立的工作，聚合量全部是求和，因此并行不改变任何计数。
        // 线程数取 NURBS_THREADS，缺省为 hardware_concurrency；串行等价于 1 线程。
        std::vector<GlobalEnumerationResult> ens(perType);
        {
            int nThreads = (int)std::thread::hardware_concurrency();
            if (const char* env = std::getenv("NURBS_THREADS")) {
                const int v = std::atoi(env);
                if (v > 0) nThreads = v;
            }
            if (nThreads < 1) nThreads = 1;
            std::atomic<int> next{0};
            auto worker = [&]() {
                for (;;) {
                    const int i = next.fetch_add(1);
                    if (i >= perType) break;
                    const int t2w = (t + 1 + i % 8) % NUM_TYPES;
                    ens[i] = enumerateIntersections(pool[t][i], pool[t2w][i], leafTol, 0, deflateOn);
                }
            };
            std::vector<std::thread> th;
            for (int k = 1; k < nThreads; ++k) th.emplace_back(worker);
            worker();
            for (auto& x : th) x.join();
        }

        for (int i = 0; i < perType; ++i) {
            int t2 = (t + 1 + i % 8) % NUM_TYPES;
            const NURBSCurve& c1 = pool[t][i];
            const NURBSCurve& c2 = pool[t2][i];

            // 启发式路径的根，按 classify() 的同一容差分档：
            //   INTERSECTION  d < 1e-8
            //   TANGENT       1e-8 <= d < 1e-7
            SolverOptions opt;
            opt.recordHistory = false;
            std::vector<SolveResult> hs = unifiedSolve(c1, c2, opt);
            std::vector<SolveResult> H, T;
            for (auto& r : hs) {
                if (!r.converged) continue;
                if (r.distance < 1e-8) H.push_back(r);
                else if (r.distance < 1e-7) T.push_back(r);
            }
            roots += (long long)H.size();
            tang += (long long)T.size();

            // 区间细分枚举：proven / undecided（结果已在并行阶段算好）
            const GlobalEnumerationResult& en = ens[i];
            proven += en.provenCount;
            undec += en.undecidedCount;
            freeb += en.undecidedFreeCount;
            boxes += en.evaluatedBoxes;
            if (en.complete) ++complete;
            att += en.deflationAttempts; cert += en.deflatedCertified;
            deflBox += en.deflatedBoxes; osc += en.deflatedOsculating; ref += en.deflatedRefused;
            if (en.deflatedCertified > 0) ++pairsWithDefl;

            // 反查：每个启发式根（含切触档）必须落在某个已证盒或未决盒内
            for (const auto* vec : { &H, &T }) {
                for (const auto& h : *vec) {
                    bool covered = false;
                    for (const auto& s : en.solutions) {
                        const double tolU = std::max(2 * leafTol, s.ub.width());
                        const double tolV = std::max(2 * leafTol, s.vb.width());
                        if (std::fabs(h.u - s.u) <= tolU && std::fabs(h.v - s.v) <= tolV) { covered = true; break; }
                    }
                    if (!covered) ++miss;
                }
            }

            // 检出-证明对账：每个 d<1e-8 的检出绑定到最近的已证盒。
            //   同一已证盒收到多个检出 → 相切/近重合根的重复检出（不是未认证）；
            //   没有任何已证盒接收的检出 → 真未认证，再按成因（端点/相切/其他）归档。
            {
                const long long dup0 = clsDup, unhit0 = clsUnhitProven;
                std::vector<int> boxOf(H.size(), -1);
                for (size_t a = 0; a < H.size(); ++a) {
                    int best = -1; double bd = 1e30;
                    for (size_t s = 0; s < en.solutions.size(); ++s) {
                        if (!en.solutions[s].proven) continue;
                        const auto& sol = en.solutions[s];
                        const double tolU = std::max(2 * leafTol, sol.ub.width());
                        const double tolV = std::max(2 * leafTol, sol.vb.width());
                        const double du = std::fabs(H[a].u - sol.u), dv = std::fabs(H[a].v - sol.v);
                        if (du <= tolU && dv <= tolV) {
                            const double d = std::max(du / tolU, dv / tolV);
                            if (d < bd) { bd = d; best = (int)s; }
                        }
                    }
                    boxOf[a] = best;
                    if (best >= 0) continue;
                    ++clsTotal;
                    const bool atEnd = (std::fabs(H[a].u - c1.uMin) < 1e-9 || std::fabs(H[a].u - c1.uMax) < 1e-9 ||
                                        std::fabs(H[a].v - c2.uMin) < 1e-9 || std::fabs(H[a].v - c2.uMax) < 1e-9);
                    Point2 t1 = evaluateFirstDerivative(c1, H[a].u), t2 = evaluateFirstDerivative(c2, H[a].v);
                    const double n1 = std::hypot(t1.x, t1.y), n2 = std::hypot(t2.x, t2.y);
                    const double sinTheta = (n1 > 0 && n2 > 0) ? std::fabs(t1.x * t2.y - t1.y * t2.x) / (n1 * n2) : 0.0;
                    if (atEnd) ++clsEnd;
                    else if (sinTheta < 0.05) ++clsTangential;
                    else { ++clsOther; if (clsOther <= 5) std::printf("    [other] u=%.6f v=%.6f sin=%.3f\n", H[a].u, H[a].v, sinTheta); }
                }
                std::vector<int> hits(en.solutions.size(), 0);
                for (int b : boxOf) if (b >= 0) ++hits[b];
                for (size_t s = 0; s < hits.size(); ++s) {
                    if (hits[s] > 0) { ++clsBoxesHit; clsDup += hits[s] - 1; continue; }
                    if (!en.solutions[s].proven) continue;
                    ++clsUnhitProven;
                    double nearest = 1e30;
                    for (const auto& h : H)
                        nearest = std::min(nearest, std::max(std::fabs(h.u - en.solutions[s].u), std::fabs(h.v - en.solutions[s].v)));
                    if (clsUnhitProven <= 12)
                        std::printf("    [unhit proven box] u=%.6f v=%.6f w=(%.1e,%.1e) nearest detection %.2e (types %d/%d)\n",
                                    en.solutions[s].u, en.solutions[s].v, en.solutions[s].ub.width(),
                                    en.solutions[s].vb.width(), nearest, t, t2);
                }
                typeDup += clsDup - dup0; typeUnhit += clsUnhitProven - unhit0;
            }
        }
        const auto t1 = std::chrono::steady_clock::now();
        const double sec = std::chrono::duration<double>(t1 - t0).count();

        std::printf("%-22s %6d %6lld %6lld %8lld %8lld %8lld %10lld %6lld %7lld %7.2f %6lld %6lld\n",
                    TNAME[t], perType, roots, tang, proven, undec, freeb, boxes, complete, miss, sec, typeDup, typeUnhit);
        std::printf("%-22s %6lld %6lld %6lld %6lld %6lld   (%lld pairs with a deflated certificate)\n",
                    "  + deflation", att, cert, deflBox, osc, ref, pairsWithDefl);
        gPairs += perType; gRoots += roots; gTang += tang; gProven += proven; gUndec += undec;
        gFree += freeb; gBoxes += boxes; gComplete += complete; gMiss += miss; gTime += sec;
        gAtt += att; gCert += cert; gDeflBox += deflBox; gOsc += osc; gRef += ref; gPairsWithDefl += pairsWithDefl;
    }

    std::printf("\n%-22s %6lld %6lld %6lld %8lld %8lld %8lld %10lld %6lld %7lld %7.2f\n",
                "TOTAL", gPairs, gRoots, gTang, gProven, gUndec, gFree, gBoxes, gComplete, gMiss, gTime);
    std::printf("%-22s %6lld %6lld %6lld %6lld %6lld   (%lld pairs with a deflated certificate)\n",
                "  + deflation", gAtt, gCert, gDeflBox, gOsc, gRef, gPairsWithDefl);
    std::printf("\nroots = detections with d < 1e-8 (INTERSECTION); proven = Krawczyk-accepted boxes;\n");
    std::printf("tang  = detections with 1e-8 <= d < 1e-7 (TANGENT band);\n");
    std::printf("undecid = terminal boxes neither rejected nor accepted (Prop. 1(c));\n");
    std::printf("free    = undecided boxes not adjacent (<=2*leafTol) to any proved box;\n");
    std::printf("          only free boxes can hide a genuine root.\n");
    std::printf("compl = pairs whose every terminal box was decided (strict complete).\n");
    std::printf("miss = heuristic roots outside both proved and undecided boxes (must be 0).\n");
    std::printf("\ndetections %lld -> certified boxes hit %lld, duplicate detections sharing a box %lld, unboxed %lld (endpoint %lld, tangential %lld, other %lld); proven boxes with no detection %lld\n",
                gRoots, clsBoxesHit, clsDup, clsTotal, clsEnd, clsTangential, clsOther, clsUnhitProven);
    return (gMiss == 0 && gFree == 0) ? 0 : 2;
}





