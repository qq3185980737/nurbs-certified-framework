#include "nurbs/locus_squarefree.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace nurbs {
namespace {

// ---- 严格区间算术（向外取整）----
struct Ival {
    double lo, hi;
    Ival(double l = 0, double h = 0) : lo(l), hi(h) {}
};
inline Ival iadd(Ival a, Ival b) {
    return Ival(std::nextafter(a.lo + b.lo, -std::numeric_limits<double>::infinity()),
                std::nextafter(a.hi + b.hi, std::numeric_limits<double>::infinity()));
}
inline Ival imul(Ival a, Ival b) {
    double x1 = a.lo * b.lo, x2 = a.lo * b.hi, x3 = a.hi * b.lo, x4 = a.hi * b.hi;
    return Ival(std::nextafter(std::min({x1, x2, x3, x4}), -std::numeric_limits<double>::infinity()),
                std::nextafter(std::max({x1, x2, x3, x4}), std::numeric_limits<double>::infinity()));
}

Ival evalIval(const BiPoly& f, Ival s, Ival t) {
    Ival r(0, 0), si(1, 1);
    for (size_t i = 0; i < f.a.size(); ++i) {
        Ival ri(0, 0), tj(1, 1);
        for (size_t j = 0; j < f.a[i].size(); ++j) {
            ri = iadd(ri, imul(Ival(f.a[i][j], f.a[i][j]), tj));
            tj = imul(tj, t);
        }
        r = iadd(r, imul(ri, si));
        si = imul(si, s);
    }
    return r;
}

void normalizeBi(BiPoly& p) {
    for (auto& row : p.a) for (auto& c : row) if (std::fabs(c) < 1e-14) c = 0.0;
    while (!p.a.empty() && p.degS() < (int)p.a.size() - 1) p.a.pop_back();
    if (p.a.empty()) p.a.push_back({ 0.0 });
}

BiPoly scaleBi(const BiPoly& p, double k) {
    BiPoly r = p;
    for (auto& row : r.a) for (auto& c : row) c *= k;
    return r;
}

// 乘以 s 的幂（整体平移指数）
BiPoly shiftS(const BiPoly& p, int k) {
    if (k == 0) return p;
    BiPoly r;
    r.a.assign(p.a.size() + k, {});
    for (size_t i = 0; i < p.a.size(); ++i) {
        if (p.a[i].empty()) continue;
        r.a[i + k] = p.a[i];
    }
    return r;
}

// 提取 t 方向第 j 层系数（关于 s 的多项式）
std::vector<double> tCoeff(const BiPoly& p, int j) {
    std::vector<double> c(std::max<int>(1, (int)p.a.size()), 0.0);
    for (size_t i = 0; i < p.a.size(); ++i)
        if (j < (int)p.a[i].size()) c[i] = p.a[i][j];
    return c;
}

// 求 t 方向的次数
int tDeg(const BiPoly& p) {
    int d = -1;
    for (size_t i = 0; i < p.a.size(); ++i)
        for (size_t j = 0; j < p.a[i].size(); ++j)
            if (std::fabs(p.a[i][j]) > 1e-13) d = std::max(d, (int)j);
    return d;
}

// 乘以 t 的幂
BiPoly shiftT(const BiPoly& p, int k) {
    if (k == 0) return p;
    BiPoly r;
    r.a.resize(p.a.size());
    for (size_t i = 0; i < p.a.size(); ++i) {
        r.a[i].assign(p.a[i].size() + k, 0.0);
        for (size_t j = 0; j < p.a[i].size(); ++j) r.a[i][j + k] = p.a[i][j];
    }
    return r;
}

// 卷积：c = a * b（s 与 t 双向）
BiPoly mulBi(const BiPoly& A, const BiPoly& B) {
    BiPoly C;
    int ds = std::max(0, std::max(0, A.degS()) + std::max(0, B.degS()));
    int dt = std::max(0, std::max(0, A.degT()) + std::max(0, B.degT()));
    C.a.assign(ds + 1, std::vector<double>(dt + 1, 0.0));
    for (size_t i = 0; i < A.a.size(); ++i)
        for (size_t j = 0; j < A.a[i].size(); ++j) {
            if (A.a[i][j] == 0) continue;
            for (size_t k = 0; k < B.a.size() && i + k <= (size_t)ds; ++k)
                for (size_t l = 0; l < B.a[k].size() && j + l <= (size_t)dt; ++l)
                    if (B.a[k][l] != 0) C.a[i + k][j + l] += A.a[i][j] * B.a[k][l];
        }
    normalizeBi(C);
    return C;
}

// 关于 s 的一元多项式除法 a / b（b 首一化），返回商，余项写入 rem
std::vector<double> polyDivS(std::vector<double> a, std::vector<double> b, std::vector<double>& rem) {
    while (!a.empty() && std::fabs(a.back()) < 1e-13) a.pop_back();
    while (!b.empty() && std::fabs(b.back()) < 1e-13) b.pop_back();
    if (b.empty()) { rem = a; return { 0.0 }; }
    std::vector<double> q(std::max<int>(1, (int)a.size() - (int)b.size() + 1), 0.0);
    for (int k = (int)a.size() - (int)b.size(); k >= 0; --k) {
        if (k >= (int)a.size()) continue;
        double c = a[k + (int)b.size() - 1] / b.back();
        q[k] = c;
        for (size_t j = 0; j < b.size(); ++j) a[k + j] -= c * b[j];
    }
    while (!a.empty() && std::fabs(a.back()) < 1e-12) a.pop_back();
    rem = a;
    return q;
}

// 以 t 为主变量做伪余式：对 t 的首项系数（关于 s 的多项式）做除法
BiPoly pseudoRemT(const BiPoly& A, const BiPoly& B) {
    BiPoly R = A, Bm = B;
    int db = tDeg(Bm);
    if (db < 0) return BiPoly{ { { 0.0 } } };
    std::vector<double> lcB = tCoeff(Bm, db);
    double scaleB = 0;
    for (double v : lcB) scaleB = std::max(scaleB, std::fabs(v));
    if (scaleB > 0) for (double& v : lcB) v /= scaleB;

    int guard = 0;
    while (tDeg(R) >= db && guard++ < 200) {
        int dr = tDeg(R);
        std::vector<double> lcR = tCoeff(R, dr);
        std::vector<double> rem;
        // 用 lcB 除 lcR 不行（除以多项式），改用乘 lcB 消去：
        // R' = lcB*R − lcR*t^(dr−db)*B
        BiPoly s1 = mulBi(BiPoly{ { lcB } }, R);
        BiPoly s2 = mulBi(BiPoly{ { lcR } }, shiftT(Bm, dr - db));
        BiPoly D;
        int ds = std::max(0, std::max(0, s1.degS()) + 0), dt = std::max(0, std::max(s1.degT(), s2.degT()));
        ds = std::max(0, std::max(s1.degS(), s2.degS()));
        D.a.assign(ds + 1, std::vector<double>(dt + 1, 0.0));
        for (size_t i = 0; i < s1.a.size() && i <= (size_t)ds; ++i)
            for (size_t j = 0; j < s1.a[i].size() && j <= (size_t)dt; ++j) D.a[i][j] += s1.a[i][j];
        for (size_t i = 0; i < s2.a.size() && i <= (size_t)ds; ++i)
            for (size_t j = 0; j < s2.a[i].size() && j <= (size_t)dt; ++j) D.a[i][j] -= s2.a[i][j];
        normalizeBi(D);
        double m = D.maxAbs();
        if (m > 0) for (auto& row : D.a) for (auto& c : row) c /= m;   // 防溢出，保持不动点
        R = D;
        if (R.maxAbs() < 1e-13) break;
    }
    return R;
}

// 把 t 方向首项系数化为 1（各层系数按 s 做精确除法，除不尽则返回 false）
bool makeMonicT(BiPoly& p) {
    int d = tDeg(p);
    if (d < 0) return false;
    for (auto& row : p.a) if ((int)row.size() < d + 1) row.resize(d + 1, 0.0);
    std::vector<double> lc = tCoeff(p, d);
    bool lcZero = true;
    for (double v : lc) if (std::fabs(v) > 1e-14) lcZero = false;
    if (lcZero) return false;
    for (int j = 0; j <= d; ++j) {
        std::vector<double> layer = tCoeff(p, j);
        std::vector<double> rem;
        std::vector<double> q = polyDivS(layer, lc, rem);
        double scale = 0;
        for (double v : layer) scale = std::max(scale, std::fabs(v));
        double rmax = 0;
        for (double v : rem) rmax = std::max(rmax, std::fabs(v));
        if (rmax > 1e-10 * std::max(1.0, scale)) return false;
        for (size_t i = 0; i < q.size(); ++i)
            if (i < p.a.size()) {
                if ((int)p.a[i].size() <= j) p.a[i].resize(j + 1, 0.0);
                p.a[i][j] = q[i];
            }
    }
    normalizeBi(p);
    return true;
}

// gcd 只取到常数倍：返回末个非零伪余式
BiPoly gcdT(const BiPoly& A, const BiPoly& B) {
    BiPoly a = A, b = B;
    int guard = 0;
    while (tDeg(b) > 0 && guard++ < 50) {
        BiPoly r = pseudoRemT(a, b);
        if (r.maxAbs() < 1e-12) return b;
        a = b;
        b = r;
    }
    return b;
}

// 解 H*G = F（最小二乘，正规方程），返回残差
double deconvolve(const BiPoly& F, const BiPoly& G, BiPoly& H, int dsH, int dtH) {
    const int nu = (dsH + 1) * (dtH + 1);
    std::vector<std::vector<double>> M(nu, std::vector<double>(nu, 0.0));
    std::vector<double> rhs(nu, 0.0);
    // 逐系数累加：F[i][j] = Σ H[p][q] G[i−p][j−q]
    for (size_t i = 0; i < F.a.size(); ++i)
        for (size_t j = 0; j < F.a[i].size(); ++j) {
            for (int p = 0; p <= dsH && p <= (int)i; ++p)
                for (int q = 0; q <= dtH && q <= (int)j; ++q) {
                    int ip = (int)i - p, jq = (int)j - q;
                    double g = 0;
                    if (ip < (int)G.a.size() && jq < (int)G.a[ip].size()) g = G.a[ip][jq];
                    if (g == 0) continue;
                    int u = p * (dtH + 1) + q;
                    rhs[u] += g * F.a[i][j];
                    for (int p2 = 0; p2 <= dsH && p2 <= (int)i; ++p2)
                        for (int q2 = 0; q2 <= dtH && q2 <= (int)j; ++q2) {
                            int ip2 = (int)i - p2, jq2 = (int)j - q2;
                            double g2 = 0;
                            if (ip2 < (int)G.a.size() && jq2 < (int)G.a[ip2].size()) g2 = G.a[ip2][jq2];
                            if (g2 == 0) continue;
                            int w = p2 * (dtH + 1) + q2;
                            M[u][w] += g * g2;
                        }
                }
        }
    // 高斯消元
    for (int k = 0; k < nu; ++k) {
        int piv = k;
        for (int r = k + 1; r < nu; ++r) if (std::fabs(M[r][k]) > std::fabs(M[piv][k])) piv = r;
        if (std::fabs(M[piv][k]) < 1e-18) continue;
        std::swap(M[k], M[piv]); std::swap(rhs[k], rhs[piv]);
        for (int r = k + 1; r < nu; ++r) {
            double f = M[r][k] / M[k][k];
            for (int c = k; c < nu; ++c) M[r][c] -= f * M[k][c];
            rhs[r] -= f * rhs[k];
        }
    }
    std::vector<double> sol(nu, 0.0);
    for (int k = nu - 1; k >= 0; --k) {
        if (std::fabs(M[k][k]) < 1e-18) continue;
        double s = rhs[k];
        for (int c = k + 1; c < nu; ++c) s -= M[k][c] * sol[c];
        sol[k] = s / M[k][k];
    }
    H.a.assign(dsH + 1, std::vector<double>(dtH + 1, 0.0));
    for (int p = 0; p <= dsH; ++p) for (int q = 0; q <= dtH; ++q) H.a[p][q] = sol[p * (dtH + 1) + q];
    normalizeBi(H);
    BiPoly check = mulBi(H, G);
    double res = 0;
    for (size_t i = 0; i < check.a.size(); ++i)
        for (size_t j = 0; j < check.a[i].size(); ++j) {
            double f = (i < F.a.size() && j < F.a[i].size()) ? F.a[i][j] : 0.0;
            res = std::max(res, std::fabs(check.a[i][j] - f));
        }
    return res;
}

BiPoly derivS(const BiPoly& f) {
    BiPoly d;
    d.a.resize(f.a.size() > 0 ? f.a.size() - 1 : 1);
    for (size_t i = 1; i < f.a.size(); ++i) {
        d.a[i - 1].assign(f.a[i].size(), 0.0);
        for (size_t j = 0; j < f.a[i].size(); ++j) d.a[i - 1][j] = f.a[i][j] * (double)i;
    }
    if (d.a.empty()) d.a.push_back({ 0.0 });
    normalizeBi(d);
    return d;
}

BiPoly derivT(const BiPoly& f) {
    BiPoly d;
    d.a.resize(f.a.size());
    for (size_t i = 0; i < f.a.size(); ++i) {
        d.a[i].assign(f.a[i].size() > 0 ? f.a[i].size() - 1 : 1, 0.0);
        for (size_t j = 1; j < f.a[i].size(); ++j) d.a[i][j - 1] = f.a[i][j] * (double)j;
    }
    normalizeBi(d);
    return d;
}

// 用盒网格做 8-连通分量统计
struct GridHash {
    long long nx, ny;
    std::vector<char> used;
    char& at(long long i, long long j) { return used[i * ny + j]; }
};

} // namespace

double BiPoly::eval(double s, double t) const {
    double r = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        double ri = 0;
        for (size_t j = 0; j < a[i].size(); ++j) ri += a[i][j] * std::pow(t, (double)j);
        r += ri * std::pow(s, (double)i);
    }
    return r;
}
int BiPoly::degS() const { return a.empty() ? 0 : (int)a.size() - 1; }
int BiPoly::degT() const { return tDeg(*this); }
double BiPoly::maxAbs() const {
    double m = 0;
    for (auto& row : a) for (double c : row) m = std::max(m, std::fabs(c));
    return m;
}

// 若所有 t 层的 s^0 系数都为 0，则整体可除以 s（伪余式序列常带出的多余 s 因子）
bool stripSFactor(BiPoly& p) {
    if (p.a.size() < 2) return false;
    for (auto& row : p.a) if (!row.empty() && std::fabs(row[0]) > 1e-12) return false;
    p.a.erase(p.a.begin());
    normalizeBi(p);
    return true;
}

bool squareFreePart(const BiPoly& f, BiPoly& g, double* residual) {
    const BiPoly fs = derivS(f), ft = derivT(f);
    // gcd(f, f_s)
    BiPoly d1 = gcdT(f, fs);
    if (!makeMonicT(d1)) { g = f; if (residual) *residual = -1; return false; }
    if (tDeg(d1) <= 0) { g = f; if (residual) *residual = 0; return false; }   // 已 square-free（按 t）
    // 伪余式序列会带出只含 s 的因子：逐个剥离并取整除残差最小者
    BiPoly bestH;
    double bestRes = 1e300;
    BiPoly cand = d1;
    for (int k = 0; k < 5; ++k) {
        int dsH = f.degS() - cand.degS(), dtH = f.degT() - cand.degT();
        if (dsH >= 0 && dtH >= 0) {
            BiPoly h;
            double r = deconvolve(f, cand, h, dsH, dtH);
            if (r < bestRes) { bestRes = r; bestH = h; }
            if (r < 1e-12) break;
        }
        if (!stripSFactor(cand)) break;
    }
    double r1 = bestRes;
    BiPoly h1 = bestH;
    // 再与 f_t 的公因子约去
    BiPoly d2 = gcdT(h1, ft);
    BiPoly h2 = h1;
    double r2 = 0;
    if (makeMonicT(d2) && tDeg(d2) > 0) {
        int ds2 = h1.degS() - d2.degS(), dt2 = h1.degT() - d2.degT();
        if (ds2 >= 0 && dt2 >= 0) {
            BiPoly tmp;
            double rr = deconvolve(h1, d2, tmp, ds2, dt2);
            if (rr < 1e-9) { h2 = tmp; r2 = rr; }
        }
    }
    g = h2;
    double scale = std::max(1.0, f.maxAbs());
    if (residual) *residual = std::max(r1, r2) / scale;
    return std::max(r1, r2) / scale < 1e-9;
}

LocusCount countAdaptive(const BiPoly& g, double s0, double s1, double t0, double t1, double tol) {
    LocusCount c;
    struct Box { double s0, s1, t0, t1; };
    std::vector<Box> stack{ { s0, s1, t0, t1 } };
    while (!stack.empty()) {
        Box b = stack.back(); stack.pop_back();
        Ival F = evalIval(g, Ival(b.s0, b.s1), Ival(b.t0, b.t1));
        if (!(F.lo <= 0.0 && F.hi >= 0.0)) { ++c.excluded; continue; }
        if ((b.s1 - b.s0) <= tol && (b.t1 - b.t0) <= tol) { ++c.kept; continue; }
        if ((b.s1 - b.s0) >= (b.t1 - b.t0)) {
            double m = 0.5 * (b.s0 + b.s1);
            stack.push_back({ b.s0, m, b.t0, b.t1 });
            stack.push_back({ m, b.s1, b.t0, b.t1 });
        } else {
            double m = 0.5 * (b.t0 + b.t1);
            stack.push_back({ b.s0, b.s1, b.t0, m });
            stack.push_back({ b.s0, b.s1, m, b.t1 });
        }
    }
    return c;
}

LocusReport traceLocus(const BiPoly& g, double s0, double s1, double t0, double t1, double tol) {
    LocusReport rep;
    const long long nx = std::max<long long>(1, (long long)std::llround((s1 - s0) / tol));
    const long long ny = std::max<long long>(1, (long long)std::llround((t1 - t0) / tol));
    const double hs = (s1 - s0) / (double)nx, ht = (t1 - t0) / (double)ny;
    rep.maxBoxWidth = std::max(hs, ht);

    // 单元格 (i,j) 穿过 → 保留；用区间求值判定（严格向外取整）
    std::vector<char> keep((size_t)(nx * ny), 0);
    for (long long i = 0; i < nx; ++i) {
        for (long long j = 0; j < ny; ++j) {
            Ival F = evalIval(g, Ival(s0 + hs * i, s0 + hs * (i + 1)), Ival(t0 + ht * j, t0 + ht * (j + 1)));
            if (F.lo <= 0.0 && F.hi >= 0.0) { keep[(size_t)(i * ny + j)] = 1; ++rep.kept; }
            else ++rep.excluded;
        }
    }
    // 8-连通分量
    std::vector<char> seen((size_t)(nx * ny), 0);
    long long best = 0;
    bool bestTouchA = false, bestTouchB = false;
    for (long long i = 0; i < nx; ++i)
        for (long long j = 0; j < ny; ++j) {
            size_t id = (size_t)(i * ny + j);
            if (!keep[id] || seen[id]) continue;
            rep.chains++;
            std::vector<std::pair<long long, long long>> stack{ { i, j } };
            seen[id] = 1;
            long long cnt = 0;
            bool ta = false, tb = false;
            while (!stack.empty()) {
                auto [ci, cj] = stack.back(); stack.pop_back();
                ++cnt;
                if (ci == 0 && cj == 0) ta = true;
                if (ci == nx - 1 && cj == ny - 1) tb = true;
                for (int di = -1; di <= 1; ++di)
                    for (int dj = -1; dj <= 1; ++dj) {
                        long long ni = ci + di, nj = cj + dj;
                        if (ni < 0 || nj < 0 || ni >= nx || nj >= ny) continue;
                        size_t nid = (size_t)(ni * ny + nj);
                        if (keep[nid] && !seen[nid]) { seen[nid] = 1; stack.push_back({ ni, nj }); }
                    }
            }
            if (cnt > best) { best = cnt; bestTouchA = ta; bestTouchB = tb; }
        }
    rep.largestChain = best;
    rep.cornerToCorner = bestTouchA && bestTouchB;
    return rep;
}

} // namespace nurbs
