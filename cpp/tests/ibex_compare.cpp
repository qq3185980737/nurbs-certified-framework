// ============================================================================
// ibex_compare.cpp — the same polynomial systems handed to Ibex
//
//   Each NURBS/Bézier pair is rewritten, in power basis, as the system
//   f1(u,v) = x1(u) - x2(v) = 0,  f2(u,v) = y1(u) - y2(v) = 0
//   over the unit square, and solved by an ibex::Solver instance built here
//   from CtcHC4 (0.01) composed with CtcNewton, a RoundRobin bisector and a
//   CellStack — i.e. the contractor chain of DefaultSolver without its
//   linear-relaxation step, which needs an LP solver (Ibex built with
//   -DBUILD_LP=OFF crashes in DefaultSolver).  The point of the comparison is
//   not speed but what a general-purpose interval solver can and cannot
//   decide: multiplicity, and the number of boxes left unknown.
//
//   Build (after installing ibex 2.9.1, see docs/experiments/IBEX.md):
//     g++ -O2 -std=c++17 ibex_compare.cpp -I/tmp/ibex_install/include \
//         -L/tmp/ibex_install/lib -libex -lgaol -lultim -lpthread -o ibex_compare
// ============================================================================
#include "ibex.h"
#include <cstdio>
#include <cmath>
#include <string>
#include <vector>

using namespace ibex;

namespace {
// Bernstein coefficients -> power-basis coefficients (degree n).
std::vector<double> toPower(const std::vector<double>& p) {
    const int n = (int)p.size() - 1;
    std::vector<std::vector<double>> C(n + 1, std::vector<double>(n + 1, 0.0));
    for (int i = 0; i <= n; ++i) { C[i][0] = 1.0; for (int j = 1; j <= i; ++j) C[i][j] = C[i - 1][j - 1] + C[i - 1][j]; }
    std::vector<double> a(n + 1, 0.0);
    for (int k = 0; k <= n; ++k) {
        double s = 0.0;
        for (int i = 0; i <= k; ++i) {
            const double sign = ((k - i) % 2) ? -1.0 : 1.0;
            s += sign * C[k][i] * p[i];
        }
        a[k] = C[n][k] * s;
    }
    return a;
}
std::string poly(const std::vector<double>& c, const char* var) {
    std::string s; char buf[64];
    for (int k = (int)c.size() - 1; k >= 0; --k) {
        if (std::fabs(c[k]) < 1e-16) continue;
        std::snprintf(buf, sizeof buf, "%.17g", c[k]);
        const bool neg = (buf[0] == '-');
        if (!s.empty()) s += neg ? " - " : " + ";
        else if (neg) s += "-";
        s += neg ? (buf + 1) : buf;
        if (k > 0) { s += "*"; s += var; if (k > 1) { s += "^"; s += std::to_string(k); } }
    }
    return s.empty() ? std::string("0") : s;
}
struct Bez { std::vector<double> x, y; };
std::string residual(const Bez& c1, const Bez& c2, bool xcoord) {
    return "(" + poly(toPower(xcoord ? c1.x : c1.y), "u") + ") - (" +
                 poly(toPower(xcoord ? c2.x : c2.y), "v") + ")";
}
void run(const char* name, const Bez& c1, const Bez& c2, double prec, double timeout_s) {
    Variable u, v;
    const std::string e1 = residual(c1, c2, true), e2 = residual(c1, c2, false);
    Function f1("u", "v", e1.c_str());
    Function f2("u", "v", e2.c_str());
    SystemFactory fac;
    fac.add_var(u); fac.add_var(v);
    fac.add_ctr(f1(u, v) = 0);
    fac.add_ctr(f2(u, v) = 0);
    System sys(fac);

    // HC4 (forward-backward) composed with interval Newton, bisected to width
    // `prec` — the same contractor chain DefaultSolver would use, minus its
    // linear-relaxation step (which needs an LP solver).
    CtcHC4 hc4(sys, 0.01);
    CtcNewton newton(sys.f_ctrs, 1e8, 1e-07, 1e-04);
    CtcCompo compo(hc4, newton);
    RoundRobin bisector(prec);
    CellStack buff;
    Vector eps(2, prec);
    Solver solver(sys, compo, bisector, buff, eps, eps);
    solver.time_limit = timeout_s;
    solver.cell_limit = 2000000;
    double init[][2] = { {0.0, 1.0}, {0.0, 1.0} };
    const IntervalVector box(2, init);
    const Solver::Status st = solver.solve(box);
    const CovSolverData& d = solver.get_data();
    const long long total = (long long)d.size();
    const long long unk = (long long)d.nb_unknown(), pend = (long long)d.nb_pending();
    const char* status = st == Solver::SUCCESS ? "SUCCESS" :
                         st == Solver::INFEASIBLE ? "INFEASIBLE" :
                         st == Solver::NOT_ALL_VALIDATED ? "NOT_ALL_VALIDATED" :
                         st == Solver::TIME_OUT ? "TIME_OUT" :
                         st == Solver::CELL_OVERFLOW ? "CELL_OVERFLOW" : "USER_BREAK";
    std::printf("%-34s status=%-16s boxes=%lld validated=%lld unknown=%lld pending=%lld cells=%.0f  %.2f s\n",
                name, status, total, total - unk - pend, unk, pend, solver.get_nb_cells(), solver.get_time());
    if (d.nb_unknown() > 0) {
        std::printf("    first unknown boxes (unknown = multiplicity not decided):\n");
        for (size_t j = 0; j < d.nb_unknown() && j < 3; ++j) {
            const IntervalVector& b = d.unknown((int)j);
            std::printf("      u=[%.6g, %.6g]  v=[%.6g, %.6g]  (width %.2e, %.2e)\n",
                        b[0].lb(), b[0].ub(), b[1].lb(), b[1].ub(), b[0].diam(), b[1].diam());
        }
    }
}
}

int main() {
    // 0. parabola y = t(1-t) against a transversal line: one simple crossing
    {
        Bez p{ {0.0, 0.5, 1.0}, {0.0, 0.5, 0.0} };
        Bez l{ {0.2, 0.8}, {-0.1, 0.3} };
        run("parabola vs transversal line", p, l, 1e-6, 60.0);
    }
    // 1. parabola y = t(1-t) against its tangent at t0 = 0.4 (order two)
    {
        const double t0 = 0.4, y0 = t0 * (1 - t0), k = 1 - 2 * t0, L = 0.55;
        Bez p{ {0.0, 0.5, 1.0}, {0.0, 0.5, 0.0} };
        Bez l{ {t0 - L, t0 + L}, {y0 - k * L, y0 + k * L} };
        run("parabola vs tangent line (order 2)", p, l, 1e-6, 60.0);
    }
    // 2. (u, u^5) against the x-axis, contact at the corner (0,0) (order five)
    {
        Bez c{ {0.0, 0.2, 0.4, 0.6, 0.8, 1.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.0} };
        Bez l{ {0.0, 1.5}, {0.0, 0.0} };
        run("(u,u^5) vs x-axis, corner (order 5)", c, l, 1e-6, 60.0);
    }
    // 3. (u, (u-1/2)^5) against the x-axis, contact interior (order five)
    {
        const double b = 1.0 / 32.0;
        Bez c{ {0.0, 0.2, 0.4, 0.6, 0.8, 1.0}, {-b, b, -b, b, -b, b} };
        Bez l{ {-0.2, 1.2}, {0.0, 0.0} };
        run("(u,(u-1/2)^5) vs x-axis 1e-6", c, l, 1e-6, 60.0);
        run("(u,(u-1/2)^5) vs x-axis 1e-4", c, l, 1e-4, 60.0);
    }
    return 0;
}
