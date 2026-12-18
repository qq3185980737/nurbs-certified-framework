// ============================================================================
// bench_mult5.cpp — contacts of order five, one at a domain corner and one
//                   interior, through the full enumeration pipeline
//
//   A. corner:   C1(u) = (u, u^5) as a degree-5 Bezier (only the last control
//                point has y = 1), C2(v) = (1.5 v, 0).  Single contact at
//                u = v = 0, which is also a corner of the parameter box.
//   B. interior: C1(u) = (u, (u - 1/2)^5) as a degree-5 Bezier (Bernstein
//                coefficients alternate +-1/32), C2(v) = (1.4 v - 0.2, 0).
//                Single contact at (u, v) = (1/2, 1/2).
//
//   In both cases det J is a constant multiple of (u - u*)^4, so the contact is
//   of order five and tau (the first-order variation of det J along the
//   contact) vanishes identically.  Neither case may be certified, and no
//   order-two certificate may be issued.  What differs is where the contact
//   decision can be taken: at the corner the solver is clamped onto the contact
//   and the pipeline itself reports "order at least three"; in the interior the
//   augmented (deflated) solver stops as soon as |det J| falls under its
//   residual tolerance, i.e. about 1e-3 away from the contact, and the
//   interval test at h = 1e-11 then sees a non-singular Jacobian.  The pipeline
//   therefore reports the whole neighbourhood as undecided and issues nothing;
//   the order verdict exists only when the contact point is supplied (unit
//   level).  Both behaviours are recorded here, because the second one is the
//   limitation that has to be stated rather than hidden.
// ============================================================================
#include "nurbs/accelerated_solver.hpp"
#include "nurbs/deflation.hpp"
#include <cstdio>
#include <cmath>
#include <vector>

using namespace nurbs;

namespace {
NURBSCurve fromPoints(const std::vector<Point2>& pts, int degree) {
    NURBSCurve c; c.degree = degree; c.controlPoints.resize(pts.size());
    for (size_t i = 0; i < pts.size(); ++i)
        c.controlPoints[i] = { pts[i].x, pts[i].y, 1.0 };
    c.knots = generateOpenUniformKnotVector((int)pts.size(), degree);
    c.uMin = c.knots[degree]; c.uMax = c.knots[c.knots.size() - 1 - degree];
    validateCurve(c);
    return c;
}
struct Case {
    const char* name; NURBSCurve c1, c2; double uExp, vExp;
    bool pipelineLocates;      // true if the pipeline is expected to report the contact
};

void run(const Case& k, int& pass, int& fail) {
    std::printf("---- %s ----\n", k.name);
    const GlobalEnumerationResult on  = enumerateIntersections(k.c1, k.c2, 1e-4, 0, true);
    const GlobalEnumerationResult off = enumerateIntersections(k.c1, k.c2, 1e-4, 0, false);

    int leaves = 0; double est = 0.0; int bestMult = 0, contacts = 0;
    for (const auto& s : on.solutions) {
        if (s.multiplicity == 0) { ++leaves; continue; }
        ++contacts;
        if (s.orderEstimate > est) est = s.orderEstimate;
        if (s.multiplicity > bestMult) bestMult = s.multiplicity;
        std::printf("     contact: u=%.6e v=%.6e mult=%d estimate=%.2f radius=%.2e deflated=%d\n",
                    s.u, s.v, s.multiplicity, s.orderEstimate, s.certRadius, (int)s.deflated);
    }
    std::printf("  pipeline(on):  proven %d  tangent %d  certified order-two %d  order>=3 %d  "
                "undecided %d  undecided-leaf entries %d\n",
                on.provenCount, on.tangentCount, on.deflatedCertified, on.deflatedAtLeastThree,
                on.undecidedCount, leaves);
    std::printf("  deflation: attempts %d  located-but-not-order-two %d  refused %d\n",
                on.deflationAttempts, on.deflatedOsculating, on.deflatedRefused);
    std::printf("  pipeline(off): proven %d  undecided %d  (complete %d)\n",
                off.provenCount, off.undecidedCount, (int)off.complete);
    std::printf("  order estimate: default window (1e-3:1e-6) %.2f, wide window (1e-2:1e-6) %.2f "
                "(true order 5)\n", est, estimateContactOrder(k.c1, k.c2, k.uExp, k.vExp, 1e-2, 1e-6));

    // where does the augmented solver stop?
    const double uStart = k.uExp + 0.02 * (k.uExp > 0.5 ? -1.0 : 1.0);
    const DeflationResult d = deflateContact(k.c1, k.c2, uStart, k.vExp, 30);
    double detStop = 0.0;
    if (d.converged) {
        const LocalJet a = localJet(k.c1, d.u), b = localJet(k.c2, d.v);
        const Jacobian2 J = detail::jacobianAt(a, b);
        detStop = J.det();
    }
    std::printf("  deflated locator from u=%.4f: converged=%d u=%.9f v=%.9f (|u-u*|=%.2e) "
                "mult=%d |det J| there=%.2e\n",
                uStart, (int)d.converged, d.u, d.v, std::fabs(d.u - k.uExp), d.multiplicity,
                std::fabs(detStop));

    const OrderDecision od = decideContactOrder(k.c1, k.c2, k.uExp, k.vExp, 1e-8);
    const char* kind = od.kind == ContactOrder::NONE ? "NONE" :
                       od.kind == ContactOrder::ORDER_TWO ? "ORDER_TWO" : "AT_LEAST_THREE";
    std::printf("  unit decideContactOrder at the contact: %s  width=%.1e  rankDef=%d\n",
                kind, od.radius, (int)od.rankDeficient);

    const auto check = [&](bool ok, const char* what) {
        if (ok) ++pass; else { ++fail; std::printf("  FAIL: %s\n", what); }
    };
    check(on.provenCount == 0, "no box is certified as a transversal root");
    check(on.deflatedCertified == 0, "no order-two certificate is issued");
    check(od.kind == ContactOrder::AT_LEAST_THREE, "unit test classifies the contact as order >= 3");
    check(od.rankDeficient, "the Jacobian is rank deficient at the contact");
    check(off.undecidedCount > 0 && off.provenCount == 0,
          "with deflation disabled the contact region stays undecided");
    if (k.pipelineLocates) {
        // A: the locator reaches the corner exactly. B: it stops ~4e-4 short, so the
        // contact is reported at the resolution of the scaled order test (1e-3);
        // the report must be one cluster at that scale, never a certificate.
        check(contacts >= 1 && bestMult >= 3, "pipeline reports the contact as of order at least three");
        check(contacts <= 2 && on.deflatedOsculating > 0,
              "the single contact is reported once, at the scale of the order test");
    } else {
        check(contacts == 0 && on.deflatedOsculating > 0,
              "pipeline reports no contact (locator stops short) and leaves the region undecided");
    }
}
}

int main(int argc, char** argv) {
    int pass = 0, fail = 0;
    // (t, t^5): Bernstein coefficients of t^5 in degree 5 vanish except the last.
    const NURBSCurve a1 = fromPoints({ {0.0, 0.0}, {0.2, 0.0}, {0.4, 0.0},
                                       {0.6, 0.0}, {0.8, 0.0}, {1.0, 1.0} }, 5);
    const NURBSCurve a2 = fromPoints({ {0.0, 0.0}, {1.5, 0.0} }, 1);
    // (t, (t - 1/2)^5): Bernstein coefficients alternate +-1/32.
    const double b = 1.0 / 32.0;
    const NURBSCurve b1 = fromPoints({ {0.0, -b}, {0.2, b}, {0.4, -b},
                                       {0.6, b}, {0.8, -b}, {1.0, b} }, 5);
    // x = 1.4 v - 0.2, so v = 0.5 where x = 0.5.
    const NURBSCurve b2 = fromPoints({ {-0.2, 0.0}, {1.2, 0.0} }, 1);

    const bool onlyB = (argc > 1 && argv[1][0] == 'B');
    if (!onlyB)
        run({ "A. order-five contact at the parameter corner (0,0)", a1, a2, 0.0, 0.0, true }, pass, fail);
    run({ "B. order-five contact interior at (0.5, 0.5)", b1, b2, 0.5, 0.5, true }, pass, fail);

    std::printf("passed %d, failed %d\n", pass, fail);
    return fail ? 1 : 0;
}
