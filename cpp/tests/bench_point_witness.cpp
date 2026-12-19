// bench_point_witness.cpp — does the near-tangent point witness actually fire and
// certify on the target configuration (paraboloid vs plane z = h)?
//
// For each h this reports
//   likelyT : the cheap near-tangent trigger
//   w1 / wn : witnesses found with max_n = 1 and max_n = 8
//   kry     : whether the slice Krawczyk accepts the reported boxes
//   err_g   : geometric distance from the first witness centre to the exact
//             intersection circle of radius sqrt(h)  (a sanity check that the
//             witness sits on the real curve, independent of Krawczyk)
//   cont    : whether the interval residual over that box really brackets zero
//   cert    : how many boxes the cover itself certifies at tau = 1e-3
#include <cstdio>
#include <cmath>
#include <vector>
#include <array>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "nurbs/cert_ssi.hpp"

using nurbs::cert::RBezierSurface;
using nurbs::cert::Box4;
using nurbs::Interval;
using P4 = std::array<double, 4>;

static RBezierSurface make(const std::vector<std::vector<P4>>& poles) {
    int nu = (int)poles.size(), nv = (int)poles[0].size();
    std::vector<P4> flat;
    for (int i = 0; i < nu; ++i) for (int j = 0; j < nv; ++j) flat.push_back(poles[i][j]);
    return nurbs::cert::make_surface(nu, nv, flat);
}

static RBezierSurface paraboloid() {
    const double xp[3] = { -1.0, 0.0, 1.0 };
    const double zp[3] = { 1.0, -1.0, 1.0 };
    std::vector<std::vector<P4>> P(3, std::vector<P4>(3));
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
        P[i][j] = { xp[i], xp[j], zp[i] + zp[j], 1.0 };
    return make(P);
}

static RBezierSurface plane_z(double z0) {
    std::vector<std::vector<P4>> P(2, std::vector<P4>(2));
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j)
        P[i][j] = { 2.0 * i - 1.0, 2.0 * j - 1.0, z0, 1.0 };
    return make(P);
}

int main() {
    auto A = paraboloid();
    struct Case { const char* name; double h; };
    const Case cases[] = { { "z=0 (tangent point)", 0.0 },
                           { "z=1e-6 (circle r=1e-3)", 1e-6 },
                           { "z=1e-4 (circle r=1e-2)", 1e-4 },
                           { "z=1e-3 (circle r=3.2e-2)", 1e-3 },
                           { "z=0.5 (transverse)", 0.5 } };
    std::printf("%-24s %-7s %-4s %-4s %-6s %-9s %-6s %s\n",
                "case", "likelyT", "w1", "wn", "kry", "err_geom", "cont", "cert@tau=1e-3");
    for (const auto& c : cases) {
        auto B = plane_z(c.h);
        const bool lt = nurbs::cert::likely_tangent(A, B);
        std::vector<Box4> one, many;
        nurbs::cert::find_point_witnesses(A, B, one, 1);
        nurbs::cert::find_point_witnesses(A, B, many, 8);
        bool kry = true;
        for (const Box4& W : many) kry &= nurbs::cert::krawczyk_slice(A, B, W);
        if (many.empty()) kry = false;

        auto r = nurbs::cert::cover(A, B, 1e-3);
        auto st = nurbs::cert::certify_boxes(A, B, r.boxes);

        double err_g = -1.0;
        bool cont = false;
        if (!one.empty()) {
            const Box4& W = one[0];
            double x = 2.0 * W.u.mid() - 1.0, y = 2.0 * W.v.mid() - 1.0;
            double rad = std::sqrt(c.h > 0.0 ? c.h : 0.0);
            err_g = std::fabs(std::sqrt(x * x + y * y) - rad);
            Interval a[3], au[3], av[3], b[3], bu[3], bv[3];
            bool ok = nurbs::cert::eval_rational_duv(A, W.u, W.v, a, au, av) &&
                      nurbs::cert::eval_rational_duv(B, W.s, W.t, b, bu, bv);
            cont = ok;
            for (int k = 0; k < 3 && cont; ++k) {
                Interval res = nurbs::isub(a[k], b[k]);
                cont = (res.lo <= 0.0 && 0.0 <= res.hi);
            }
        }
        std::printf("%-24s %-7d %-4zu %-4zu %-6s %-9.2e %-6s %ld\n", c.name, (int)lt,
                    one.size(), many.size(), kry ? "yes" : "no", err_g,
                    cont ? "yes" : "no", st.certified);
        for (std::size_t i = 0; i < many.size(); ++i) {
            const Box4& W = many[i];
            std::printf("    w%zu u=[%.10f,%.10f] v=[%.10f,%.10f]\n", i + 1,
                        W.u.lo, W.u.hi, W.v.lo, W.v.hi);
        }
    }
    return 0;
}
