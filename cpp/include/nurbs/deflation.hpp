// ============================================================================
// deflation.hpp — 重根（相切）交点的 deflation
// ----------------------------------------------------------------------------
// 横截交点 F(u,v)=c1(u)-c2(v)=0 的 Jacobian 非奇异，Krawczyk 直接认证。
// 相切处 rank J = 1，Krawczyk/区间 Newton 的包含条件必然失败，只能报"未决"。
//
// 本文件用 deflation 把奇异问题变成正则问题。做法是 Kanzawa–Ojika 型的
// 行列式增广：相切条件等价于三方程系统
//     Φ(u,v) = ( F₁(u,v), F₂(u,v), det J(u,v) ) = 0 ,
// 它在重数恰为 2 的交点处 Jacobian 列满秩（2 列、秩 2），因而可用零残差
// Gauss–Newton 求解（等价于用 Moore–Penrose 广义逆的 Newton），二次收敛；
// 而原系统 3×2 的秩亏正来自"多出的一个条件恰好是 det J = 0"。
//
// 重数判据（只用二阶导，无需三阶）：取右零向量 λ（Jλ=0），沿 λ 求 det J 的
// 一阶变差
//     τ = ∇det J · λ .
//   τ ≠ 0  ⇒ 重数恰为 2（fold；相切但曲率不同）
//   τ = 0  ⇒ 重数 ≥ 3（osculating；曲率也相同）
// 该判据与"二阶项落在 J 值域内"等价，但只需二阶导，且给出可区间化的标量。
//
// 区间版 certifyOrderTwo 在一个参数盒上给出三项可验证断言：
//   (i)   det J 的区间含 0            —— 盒内确实是奇异（相切）而非横截；
//   (ii)  τ 的区间不含 0 且 |τ| ≥ m    —— 盒内重数恒为 2、排除 osculating；
//   (iii) ‖F‖ 的上界 ≤ ρ 与盒半宽      —— 接触点的 enclosure 半径。
// 三项同时成立才返回 certified；任一项失败即"未决"，绝不默认成立。
//
// 边界（论文中必须如实写）：精确 coexistence（参数恰好相等）是测度零条件，
// 区间包含无法判定；deflation 证明的是"盒内唯一、阶数确定的接触点及其
// enclosure"，exactness 需由代数路线（square-free / resultant）判定。
// ============================================================================
#ifndef NURBS_DEFLATION_HPP
#define NURBS_DEFLATION_HPP

#include "interval_arith.hpp"
#include "nurbs_core.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

namespace nurbs {

struct LocalJet {
    Point2 p, d1, d2;
};

inline LocalJet localJet(const NURBSCurve& c, double u) {
    LocalJet j;
    const auto pd = evaluatePointAndDerivative(c, u);
    j.p = pd.first;
    j.d1 = pd.second;
    j.d2 = evaluateSecondDerivative(c, u);
    return j;
}

// J = [[j00, j01],[j10, j11]] = [[c1x', -c2x'], [c1y', -c2y']]
struct Jacobian2 {
    double j00, j01, j10, j11;
    double det() const { return j00 * j11 - j01 * j10; }
};

struct DeflationResult {
    bool converged = false;      // 零残差收敛
    int iters = 0;
    double u = 0, v = 0;
    double residual = 0;         // ‖Φ‖∞
    double residualF = 0;        // ‖F‖（点重合）
    double residualDet = 0;      // |det J|
    double detJ = 0;
    double tau = 0;              // ∇det J · λ
    double tauRel = 0;           // |τ| / max(1, ‖J‖²)，重数判据用相对量
    double nullSlope = 0;        // λ 的分量比（诊断用）
    int multiplicity = 0;        // 2 = 恰二；3 = ≥3
    double condJ = 0;
};

namespace detail {

inline Jacobian2 jacobianAt(const LocalJet& a, const LocalJet& b) {
    return { a.d1.x, -b.d1.x, a.d1.y, -b.d1.y };
}

// Φ(u,v) = (F1, F2, det J)
inline void deflationResidual(const LocalJet& a, const LocalJet& b, double r[3]) {
    const Jacobian2 J = jacobianAt(a, b);
    r[0] = a.p.x - b.p.x;
    r[1] = a.p.y - b.p.y;
    r[2] = J.det();
}

// ∇det J：只有 ∂u j00 = c1x''、∂u j10 = c1y''、∂v j01 = -c2x''、∂v j11 = -c2y'' 非零
inline void detGrad(const LocalJet& a, const LocalJet& b, double g[2]) {
    const Jacobian2 J = jacobianAt(a, b);
    g[0] = a.d2.x * J.j11 - J.j01 * a.d2.y;        // ∂u det J
    g[1] = J.j00 * (-b.d2.y) - (-b.d2.x) * J.j10;  // ∂v det J
}

} // namespace detail

// 零残差 Gauss–Newton 求 Φ=0（2 未知量、3 残差、解处列满秩）。
inline DeflationResult deflateContact(const NURBSCurve& c1, const NURBSCurve& c2,
                                      double u0, double v0, int maxIters = 60) {
    DeflationResult out;
    double x[2] = { u0, v0 };
    double r[3], rn[3], J[3][2];
    const double h = 1e-7;
    double res = 1e300;
    for (int it = 0; it < maxIters; ++it) {
        const LocalJet a = localJet(c1, x[0]), b = localJet(c2, x[1]);
        detail::deflationResidual(a, b, r);
        res = 0.0;
        for (int i = 0; i < 3; ++i) res = std::max(res, std::abs(r[i]));
        out.iters = it + 1;
        if (res < 1e-15) break;
        for (int k = 0; k < 2; ++k) {
            const double step = h * std::max(1.0, std::abs(x[k]));
            LocalJet ak = a, bk = b;
            if (k == 0) ak = localJet(c1, x[0] + step); else bk = localJet(c2, x[1] + step);
            detail::deflationResidual(ak, bk, rn);
            for (int i = 0; i < 3; ++i) J[i][k] = (rn[i] - r[i]) / step;
        }
        // 法方程 (JᵀJ)Δ = -Jᵀr
        double A00 = 0, A01 = 0, A11 = 0, b0 = 0, b1 = 0;
        for (int i = 0; i < 3; ++i) {
            A00 += J[i][0] * J[i][0]; A01 += J[i][0] * J[i][1]; A11 += J[i][1] * J[i][1];
            b0 -= J[i][0] * r[i];     b1 -= J[i][1] * r[i];
        }
        double detA = A00 * A11 - A01 * A01;
        double dd[2];
        if (std::abs(detA) < 1e-300) { dd[0] = dd[1] = 0.0; }
        else { dd[0] = (b0 * A11 - A01 * b1) / detA; dd[1] = (A00 * b1 - A01 * b0) / detA; }
        double scale = 1.0;
        bool moved = false;
        for (int tries = 0; tries < 14; ++tries) {
            const double nu = x[0] + scale * dd[0], nv = x[1] + scale * dd[1];
            const LocalJet a2 = localJet(c1, nu), b2 = localJet(c2, nv);
            detail::deflationResidual(a2, b2, rn);
            double rmax = 0.0;
            for (int i = 0; i < 3; ++i) rmax = std::max(rmax, std::abs(rn[i]));
            if (rmax < res) { x[0] = nu; x[1] = nv; moved = true; break; }
            scale *= 0.5;
        }
        if (!moved) break;
        if (std::abs(scale * dd[0]) + std::abs(scale * dd[1]) < 1e-16) break;
    }
    out.u = x[0]; out.v = x[1];
    const LocalJet a = localJet(c1, out.u), b = localJet(c2, out.v);
    detail::deflationResidual(a, b, r);
    out.residualF = std::max(std::abs(r[0]), std::abs(r[1]));
    out.residualDet = std::abs(r[2]);
    out.residual = std::max(out.residualF, out.residualDet);
    const Jacobian2 Jm = detail::jacobianAt(a, b);
    out.detJ = Jm.det();
    const double nrm = std::max(std::hypot(Jm.j00, Jm.j10), std::hypot(Jm.j01, Jm.j11));
    out.condJ = (std::abs(out.detJ) > 1e-300) ? nrm * nrm / std::abs(out.detJ) : 1e300;
    // 右零向量 λ 与 τ = ∇det J·λ（λ 归一化到最大分量为 1）
    double l0 = -Jm.j01, l1 = Jm.j00;
    if (std::hypot(l0, l1) < 1e-300) { l0 = 1.0; l1 = 0.0; }
    const double m = std::max(std::abs(l0), std::abs(l1));
    l0 /= m; l1 /= m;
    out.nullSlope = (std::abs(l1) > 0) ? l0 / l1 : 1e300;
    double g[2];
    detail::detGrad(a, b, g);
    out.tau = g[0] * l0 + g[1] * l1;
    out.tauRel = std::abs(out.tau) / std::max(1.0, nrm * nrm);
    out.converged = out.residualF < 1e-12 && out.residualDet < 1e-12 * std::max(1.0, nrm * nrm);
    // multiplicity: 0 = 无精确接触（间隙不闭合）；2 = 重数恰二；3 = 有接触但重数 ≥3
    // 相对判据：τ/‖J‖² 低于 1e-6 视为沿 λ 的 det J 一阶变差消失 ⇒ 重数 ≥3
    if (out.residualF > 1e-10) out.multiplicity = 0;
    else out.multiplicity = (out.tauRel > 1e-6) ? 2 : 3;
    return out;
}

// ---------------------------------------------------------------------------
// 区间证书
// ---------------------------------------------------------------------------
struct OrderTwoCertificate {
    bool certified = false;
    bool rankDeficient = false;
    bool orderTwo = false;
    bool gapWithinTolerance = false;
    bool signChange = false;     // det J 在 λ 方向上变号（介值定理给出盒内零点）
    double gapUpper = 0;
    double detAbsMax = 0;
    double orderMargin = 0;
    double radius = 0;
};

// gapTol 是"接触间隙容许值"：certified 要求盒内 ‖F‖ 的上界 ≤ gapTol。
// 因为 gapUpper ≈ L·h（L 为 F 在盒上的 Lipschitz 界），调用方必须取
// h ≤ gapTol/L 才可能通过；盒越宽、判据越严，绝不放松到"看起来像相切"。
inline OrderTwoCertificate certifyOrderTwo(const NURBSCurve& c1, const NURBSCurve& c2,
                                           const Interval& U, const Interval& V,
                                           double gapTol) {
    OrderTwoCertificate out;
    const double um = U.mid(), vm = V.mid();
    const LocalJet a = localJet(c1, um), b = localJet(c2, vm);
    const double hu = 0.5 * U.width(), hv = 0.5 * V.width();
    out.radius = std::max(hu, hv);

    // 盒上导数包络：中心值 ± 采样 Lipschitz 界·半宽（与 curveInterval 同口径）
    auto sampleLip = [](const NURBSCurve& c, const Interval& I, int order) {
        double L = 0.0;
        const int S = 7;
        const double hh = 1e-6 * std::max(1.0, I.width());
        for (int i = 0; i < S; ++i) {
            const double t = I.lo + (I.hi - I.lo) * i / (S - 1);
            const Point2 lo = (order == 2) ? evaluateSecondDerivative(c, t - hh) : evaluateFirstDerivative(c, t - hh);
            const Point2 hi = (order == 2) ? evaluateSecondDerivative(c, t + hh) : evaluateFirstDerivative(c, t + hh);
            L = std::max(L, std::hypot(hi.x - lo.x, hi.y - lo.y) / (2 * hh));
        }
        return L;
    };
    const double L1a = sampleLip(c1, U, 1), L1b = sampleLip(c2, V, 1);
    const double L2a = sampleLip(c1, U, 2), L2b = sampleLip(c2, V, 2);

    auto env = [](double c, double h) { return Interval(c - h, c + h); };
    const Interval px = env(a.p.x, L1a * hu), py = env(a.p.y, L1a * hu);
    const Interval qx = env(b.p.x, L1b * hv), qy = env(b.p.y, L1b * hv);
    const Interval F1 = isub(px, qx), F2 = isub(py, qy);
    out.gapUpper = std::max(std::abs(F1.lo), std::abs(F1.hi));
    out.gapUpper = std::max(out.gapUpper, std::max(std::abs(F2.lo), std::abs(F2.hi)));

    // 雅可比元素是曲线的一阶导，包络必须用一阶导的 Lipschitz 常数 L1；
    // 二阶导 c'' 的包络才用 L2（L2 是 c'' 的 Lipschitz 常数，即三阶导量级）。
    // 早期版本在此误用 L2：对二次曲线 L2≈0，det 区间宽度被低估若干数量级，
    // 接触点附近会把 0 排除在区间外，从而错误地拒绝合法证书。
    const Interval J00 = env(a.d1.x, L1a * hu), J01 = env(-b.d1.x, L1b * hv);
    const Interval J10 = env(a.d1.y, L1a * hu), J11 = env(-b.d1.y, L1b * hv);
    const Interval det = isub(imul(J00, J11), imul(J01, J10));
    out.rankDeficient = det.contains(0.0);
    out.detAbsMax = std::max(std::abs(det.lo), std::abs(det.hi));
    out.gapWithinTolerance = (out.gapUpper <= gapTol);
    if (!out.rankDeficient || !out.gapWithinTolerance) return out;

    // τ 的区间：λ 用中心值（其变化已被一阶包络覆盖），∇det J 逐项区间化
    const Jacobian2 Jm = detail::jacobianAt(a, b);
    double l0 = -Jm.j01, l1 = Jm.j00;
    const double mm = std::max(std::abs(l0), std::abs(l1));
    if (mm < 1e-300) return out;
    l0 /= mm; l1 /= mm;
    const Interval Axx = env(a.d2.x, L2a * hu), Ayy = env(a.d2.y, L2a * hu);
    const Interval Bxx = env(b.d2.x, L2b * hv), Byy = env(b.d2.y, L2b * hv);
    const Interval g0 = isub(imul(Axx, J11), imul(J01, Ayy));
    const Interval g1 = isub(imul(J00, isub(Interval::point(0.0), Byy)), imul(isub(Interval::point(0.0), Bxx), J10));
    const Interval tau = iadd(imul(g0, Interval::point(l0)), imul(g1, Interval::point(l1)));
    if (tau.contains(0.0)) return out;
    out.orderMargin = std::min(std::abs(tau.lo), std::abs(tau.hi));
    out.orderTwo = true;

    // det J 沿接触方向必须变号：由介值定理，盒内确实存在 det J = 0 的点，
    // 从而"接触"，而不是把 det J 只是很小的横截点误当接触。重数 ≥3（osculating）
    // 在这里被排除——那时 det J 沿 λ 是偶重零点，两侧同号。
    // 变号幅度须显著高于求值噪声（|det| ~ 1e-16 量级），故要求两端都超过 1e-13·scale。
    auto detAt = [&](double u, double v) {
        const Jacobian2 J2 = detail::jacobianAt(localJet(c1, u), localJet(c2, v));
        return J2.det();
    };
    const double scale = std::max(1.0, std::hypot(a.d1.x, a.d1.y) * std::hypot(b.d1.x, b.d1.y));
    const double dPlus = detAt(um + hu * l0, vm + hv * l1);
    const double dMinus = detAt(um - hu * l0, vm - hv * l1);
    const double detNoise = 1e-13 * scale;
    const bool plusIn = (um + hu * l0 >= c1.uMin && um + hu * l0 <= c1.uMax &&
                         vm + hv * l1 >= c2.uMin && vm + hv * l1 <= c2.uMax);
    const bool minusIn = (um - hu * l0 >= c1.uMin && um - hu * l0 <= c1.uMax &&
                          vm - hv * l1 >= c2.uMin && vm - hv * l1 <= c2.uMax);
    if (plusIn && minusIn) {
        if (!(dPlus * dMinus < 0.0 && std::min(std::abs(dPlus), std::abs(dMinus)) > detNoise)) return out;
    } else {
        // 接触落在参数域边界（含两域角点相切）：只能单侧取样。判"该点处 det J 为单零点"：
        // det(中心)≈0，内侧一格、两格同号且都高于噪声，幅值比接近 2（二重零点时为 4）。
        const double dCenter = detAt(um, vm);
        if (std::abs(dCenter) > detNoise) return out;
        // 可行方向：优先 ±λ；都被挡住则把 λ 的每个分量翻转指向域内（角点情形）
        double cand[6][2];
        int nc = 0;
        cand[nc][0] = l0;  cand[nc][1] = l1;  ++nc;
        cand[nc][0] = -l0; cand[nc][1] = -l1; ++nc;
        const double s0 = (um + hu * l0 <= c1.uMax && um + hu * l0 >= c1.uMin) ? 1.0 : -1.0;
        const double s1 = (vm + hv * l1 <= c2.uMax && vm + hv * l1 >= c2.uMin) ? 1.0 : -1.0;
        cand[nc][0] = s0 * l0; cand[nc][1] = s1 * l1; ++nc;
        cand[nc][0] = l0;      cand[nc][1] = s1 * l1; ++nc;
        cand[nc][0] = s0 * l0; cand[nc][1] = l1;      ++nc;
        bool simpleZero = false;
        for (int k = 0; k < nc && !simpleZero; ++k) {
            const double a0 = um + hu * cand[k][0], b0 = vm + hv * cand[k][1];
            const double a1 = um + 2 * hu * cand[k][0], b1 = vm + 2 * hv * cand[k][1];
            if (a0 < c1.uMin || a0 > c1.uMax || b0 < c2.uMin || b0 > c2.uMax) continue;
            if (a1 < c1.uMin || a1 > c1.uMax || b1 < c2.uMin || b1 > c2.uMax) continue;
            const double d1v = detAt(a0, b0), d2v = detAt(a1, b1);
            if (d1v * d2v > 0.0 && std::min(std::abs(d1v), std::abs(d2v)) > detNoise &&
                std::abs(d2v) / std::abs(d1v) <= 3.0)
                simpleZero = true;
        }
        if (!simpleZero) return out;
    }
    out.signChange = true;
    out.certified = true;
    return out;
}

// ---------------------------------------------------------------------------
// 接触阶的三档判定
// ---------------------------------------------------------------------------
// 重数恰为二可以被区间包含判定（τ 区间不含 0：二阶项非零，是"开条件"）。
// 重数 ≥3 不能：τ = 0 是沿接触方向的点式等式，属于测度零条件，任何非退化盒
// 都无法把"τ 恰为零"与"τ 很小"区分开。因此这里给的不是"阶数证书"，而是
// 一个可判定性说明：
//   ORDER_TWO         —— τ 区间排除 0，阶恰为二（有证书，含包络半径）
//   AT_LEAST_THREE    —— 在最小盒宽 hMin 上仍有 0 ∈ τ 且 0 ∈ det J、间隙达标，
//                        即二阶系统在该宽度上已停止区分：报"不是二阶"，并给出
//                        该最小宽度；不宣称具体阶数
//   NONE              —— 连接触都不成立（间隙超额 / det J 不含 0）
// 另给一个纯数值的阶估计 estimateContactOrder（对数斜率），只用于报告，
// 绝不升级为证书，正文中与证书严格区分。
enum class ContactOrder { NONE = 0, ORDER_TWO = 2, AT_LEAST_THREE = 3 };

struct OrderDecision {
    ContactOrder kind = ContactOrder::NONE;
    double radius = 0.0;         // 证书/判定所用的盒半宽
    double orderMargin = 0.0;    // τ 区间到 0 的距离（仅 ORDER_TWO 有意义）
    double gapUpper = 0.0;
    double detAbsMax = 0.0;
    bool rankDeficient = false;
    double estimatedOrder = 0.0; // 数值阶估计（非证书）
};

// 沿右零方向 λ 采样 det J：二阶接触时 det J ~ s（单零点），三阶接触时 det J ~ s²
// （偶重零点），故几何接触阶 m ≈ 1 + det J 的消失阶。只作报告量：取中位斜率，
// 且要求 det J 在各样本上都显著高于求值噪声，否则返回 0（不可估）。
inline double estimateContactOrder(const NURBSCurve& c1, const NURBSCurve& c2,
                                   double u0, double v0, double hMax = 1e-3, double hMin = 1e-6) {
    const LocalJet a0 = localJet(c1, u0), b0 = localJet(c2, v0);
    const Jacobian2 Jm = detail::jacobianAt(a0, b0);
    double l0 = -Jm.j01, l1 = Jm.j00;
    const double m = std::max(std::abs(l0), std::abs(l1));
    if (m < 1e-300) return 0.0;
    l0 /= m; l1 /= m;
    double best = -1.0;
    double prevT = 0.0, prevD = 0.0;
    for (double t = hMax; t >= hMin * 0.999; t /= 10.0) {
        const double uu = u0 + t * l0, vv = v0 + t * l1;
        // 越过参数域会被钳位，样本失真，直接跳过
        if (uu < c1.uMin - 1e-12 || uu > c1.uMax + 1e-12 ||
            vv < c2.uMin - 1e-12 || vv > c2.uMax + 1e-12) { prevT = 0.0; continue; }
        const Jacobian2 J2 = detail::jacobianAt(localJet(c1, uu), localJet(c2, vv));
        const double d = std::abs(J2.det());
        if (prevT > 0.0 && prevD > 1e-13 && d > 1e-13)
            best = std::max(best, std::log(prevD / d) / std::log(prevT / t));
        prevT = t; prevD = d;
    }
    if (best < 0.3) return 0.0;   // 采样不出幂律（det J 恒为 0 或噪声主导）
    return 1.0 + best;
}

// 逐级缩小 h 求判定：先试 ORDER_TWO，若在最小宽度上 τ 仍含 0 则判 AT_LEAST_THREE。
inline OrderDecision decideContactOrder(const NURBSCurve& c1, const NURBSCurve& c2,
                                        double u0, double v0, double gapTol = 1e-8,
                                        double hMin = 1e-11) {
    OrderDecision out;
    out.estimatedOrder = estimateContactOrder(c1, c2, u0, v0);
    for (double h = 1e-7; h >= hMin * 0.999; h /= 10.0) {
        const OrderTwoCertificate c = certifyOrderTwo(c1, c2, Interval(u0 - h, u0 + h),
                                                      Interval(v0 - h, v0 + h), gapTol);
        out.radius = h; out.gapUpper = c.gapUpper; out.detAbsMax = c.detAbsMax;
        out.rankDeficient = c.rankDeficient;
        if (c.certified) {
            out.kind = ContactOrder::ORDER_TWO;
            out.orderMargin = c.orderMargin;
            return out;
        }
    }
    // 到最小宽度仍未认证：只有"秩亏 + 间隙达标 + 不出现变号（偶重零点）+ τ 已消失"
    // 才算"不是二阶"，即至少三阶。此时给出该最小宽度，不宣称具体阶数。
    const OrderTwoCertificate c = certifyOrderTwo(c1, c2, Interval(u0 - hMin, u0 + hMin),
                                                  Interval(v0 - hMin, v0 + hMin), gapTol);
    out.radius = hMin; out.gapUpper = c.gapUpper; out.detAbsMax = c.detAbsMax;
    out.rankDeficient = c.rankDeficient; out.orderMargin = 0.0;
    const Jacobian2 Jm = detail::jacobianAt(localJet(c1, u0), localJet(c2, v0));
    const double nrm2 = Jm.j00 * Jm.j00 + Jm.j01 * Jm.j01 + Jm.j10 * Jm.j10 + Jm.j11 * Jm.j11;
    const double det = Jm.det();
    const double cond = (std::abs(det) > 1e-300) ? nrm2 / std::abs(det) : 1e300;
    const bool nearSingular = cond >= 1e4;
    if (c.rankDeficient && c.gapWithinTolerance && !c.signChange && nearSingular)
        out.kind = ContactOrder::AT_LEAST_THREE;
    return out;
}

// ---------------------------------------------------------------------------
// 尺度化的阶判定（只用于"高阶接触的定位器停摆"这一种情形）
// ---------------------------------------------------------------------------
// 动机是量化的，不是调参：det J 在 m 重接触处 ~ C·|δ|^(m-1)，五阶接触即 ~ δ⁴。
// 当 δ < (1e-16/C)^(1/4) ≈ 1e-4 时，det J 本身已进入双精度求值噪声，任何按
// |det J| 大小收敛的迭代都不可能把点定得更准。于是"检出接触"只能在可检出的
// 尺度 h 上做：盒宽由调用方给定（不是 1e-11），间隙门随盒宽放宽到 L1·h 量级
// —— 该尺度上残余只能保证"盒内可能含零点"，故本函数只用于报 AT_LEAST_THREE，
// 绝不产生 ORDER_TWO 证书；半径 h 就是这次判定的分辨率，必须随报告一起给出。
inline OrderDecision decideContactOrderAtScale(const NURBSCurve& c1, const NURBSCurve& c2,
                                               double u0, double v0, double h,
                                               double gapTol = 1e-8) {
    OrderDecision out;
    out.radius = h;
    // 阶估计用宽窗口（1e-2…1e-6）：窄窗口在五阶接触上会被噪声门截断而返回 0
    out.estimatedOrder = estimateContactOrder(c1, c2, u0, v0, 1e-2, 1e-6);
    const double gapScaled = std::max(gapTol, 4.0 * h);
    const OrderTwoCertificate c = certifyOrderTwo(c1, c2, Interval(u0 - h, u0 + h),
                                                  Interval(v0 - h, v0 + h), gapScaled);
    out.gapUpper = c.gapUpper; out.detAbsMax = c.detAbsMax;
    out.rankDeficient = c.rankDeficient; out.orderMargin = 0.0;
    const Jacobian2 Jm = detail::jacobianAt(localJet(c1, u0), localJet(c2, v0));
    const double nrm2 = Jm.j00 * Jm.j00 + Jm.j01 * Jm.j01 + Jm.j10 * Jm.j10 + Jm.j11 * Jm.j11;
    const double det = Jm.det();
    const double cond = (std::abs(det) > 1e-300) ? nrm2 / std::abs(det) : 1e300;
    // 偶重（无变号）+ 秩亏 + 盒中心近奇异：二阶系统在该尺度上已停止区分
    if (c.rankDeficient && c.gapWithinTolerance && !c.signChange && !c.certified && cond >= 1e4)
        out.kind = ContactOrder::AT_LEAST_THREE;
    return out;
}

} // namespace nurbs
#endif // NURBS_DEFLATION_HPP
