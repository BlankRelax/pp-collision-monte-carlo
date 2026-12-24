#pragma once
// Toy parton distribution functions (PDFs) for the proton.
//
// A PDF f_i(x) is the number density of parton species i carrying a fraction x of
// the proton's momentum. Real PDFs (CT18, NNPDF, ...) are fitted to data and evolve
// with the probing scale Q. This toy uses simple fixed-scale shapes
//
//     x f(x) = N x^a (1 - x)^b
//
// whose normalisations N are fixed by the proton's quantum numbers:
//   * valence sum rules:  integral (u - ubar) dx = 2,  integral (d - dbar) dx = 1
//   * momentum sum rule:  sum_i integral x f_i(x) dx = 1

#include "ppmc/Constants.h"

#include <ostream>

namespace ppmc {

class ToyPDF {
public:
    ToyPDF();

    // The four shapes at one x, each as a momentum density x f(x).
    struct Set {
        double uv;  // x u_v(x)
        double dv;  // x d_v(x)
        double sea; // x S(x), the same for ubar, dbar, s and sbar
        double g;   // x g(x)
        // Momentum density x f_i(x) for a PDG parton id (+-1 d, +-2 u, +-3 s, 21 g),
        // assembled from the shapes: u = u_v + S, d = d_v + S. Returns 0 for anything
        // else (no charm or bottom in this toy proton). Defined here so that it inlines:
        // the generators call it a dozen times per event, each a few compares and an add.
        double xf(int id) const {
            switch (id) {
            case pdg::u: return uv + sea;
            case pdg::d: return dv + sea;
            case -pdg::u:
            case -pdg::d:
            case pdg::s:
            case -pdg::s: return sea;
            case pdg::gluon: return g;
            default: return 0;
            }
        }
    };
    // Evaluates all four shapes at once. The generators need every species of one
    // beam per event, and the shapes share their powers of x and (1 - x), so this
    // costs about as much as a single xf() call.
    Set xfAll(double x) const;
    // The same for a caller that already knows ln x, as the Drell-Yan generator does from
    // the mass and rapidity it drew: the sea and gluon x^a is then exp(a ln x), one exp
    // instead of a pow, which costs twice as much. The two agree to rounding.
    Set xfAll(double x, double lnX) const;

    // Number density f_i(x) for a PDG parton id; see Set::xf for the ids.
    double f(int id, double x) const;
    // Momentum density x f_i(x).
    double xf(int id, double x) const;

    // Numerically integrates the PDFs and prints the sum rules as a self-check.
    void printSumRules(std::ostream& os) const;
    // Numerical integral of the valence combination f_q - f_qbar over 0 < x < 1, for
    // q = d, u or s. Only this difference has a finite number integral: the sea and
    // gluon number densities grow like x^(a-1) with a < 0 and are not integrable at
    // x -> 0, so the difference is formed under the integral, never after it.
    double integrateValence(int q) const;
    // Numerical integral of the momentum density x f_i over 0 < x < 1.
    double integrateMomentum(int id) const;

private:
    // The four shapes at x, given the sea and gluon x^a, which the two xfAll() work out.
    Set shapes(double x, double xSea) const;
    double nUv_, nDv_, nSea_, nG_;
};

} // namespace ppmc
