#include "ppmc/PDF.h"

#include "ppmc/Constants.h"

#include <cmath>
#include <cstdlib>
#include <iomanip>

namespace ppmc {

namespace {

// Shape exponents for x f(x) = N x^a (1-x)^b, chosen to roughly resemble real
// fitted PDFs at a scale Q ~ 100 GeV (where W, Z and jet production happen).
constexpr double UV_A = 0.5, UV_B = 3.0;
constexpr double DV_A = 0.5, DV_B = 4.0;
constexpr double SEA_A = -0.3, SEA_B = 8.0;
constexpr double G_A = -0.3, G_B = 5.0;

// Momentum carried by EACH of the six sea distributions (u, d, s quarks and antiquarks).
constexpr double SEA_MOMENTUM_EACH = 0.035;

// Euler beta function B(a, b) = integral_0^1 x^(a-1) (1-x)^(b-1) dx.
double betaFn(double a, double b) { return std::exp(std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b)); }

} // namespace

ToyPDF::ToyPDF() {
    // integral u_v dx = N B(a, b+1) where u_v = N x^(a-1) (1-x)^b.
    nUv_ = 2.0 / betaFn(UV_A, UV_B + 1);
    nDv_ = 1.0 / betaFn(DV_A, DV_B + 1);
    // integral x S dx = N B(a+1, b+1).
    nSea_ = SEA_MOMENTUM_EACH / betaFn(SEA_A + 1, SEA_B + 1);
    // The gluon takes whatever momentum the quarks leave over.
    const double valenceMomentum = nUv_ * betaFn(UV_A + 1, UV_B + 1) + nDv_ * betaFn(DV_A + 1, DV_B + 1);
    const double gluonMomentum = 1.0 - valenceMomentum - 6 * SEA_MOMENTUM_EACH;
    nG_ = gluonMomentum / betaFn(G_A + 1, G_B + 1);
}

// The exponents let one evaluation serve all four shapes without a std::pow per shape:
// x^0.5 is a square root, x^-0.3 is shared by the sea and the gluon, and the integer
// powers of (1 - x) are products. These checks pin the shortcuts to the constants.
static_assert(UV_A == 0.5 && DV_A == 0.5, "the valence x^a is evaluated as sqrt(x)");
static_assert(SEA_A == G_A, "the sea and gluon x^a are evaluated once");
static_assert(UV_B == 3 && DV_B == 4 && SEA_B == 8 && G_B == 5, "the (1 - x)^b are built by multiplication");

ToyPDF::Set ToyPDF::shapes(double x, double xSea) const {
    const double omx = 1 - x, omx2 = omx * omx, omx4 = omx2 * omx2;
    const double sqrtX = std::sqrt(x); // x^0.5
    return {nUv_ * sqrtX * omx2 * omx,  // (1 - x)^3
            nDv_ * sqrtX * omx4,        // (1 - x)^4
            nSea_ * xSea * omx4 * omx4, // (1 - x)^8
            nG_ * xSea * omx4 * omx};   // (1 - x)^5
}

ToyPDF::Set ToyPDF::xfAll(double x) const {
    if (x <= 0 || x >= 1) return {0, 0, 0, 0};
    return shapes(x, std::pow(x, SEA_A)); // x^-0.3
}

ToyPDF::Set ToyPDF::xfAll(double x, double lnX) const {
    if (x <= 0 || x >= 1) return {0, 0, 0, 0};
    return shapes(x, std::exp(SEA_A * lnX)); // x^-0.3 = exp(-0.3 ln x)
}

double ToyPDF::xf(int id, double x) const { return xfAll(x).xf(id); }

double ToyPDF::f(int id, double x) const { return x > 0 ? xf(id, x) / x : 0; }

namespace {

// integral_0^1 g(x) dx by Simpson's rule after the substitution x = e^t, which samples
// the small-x region densely. Then dx = x dt, so the caller supplies x g(x). Below
// x = 1e-16 the integrands here are all smaller than 1e-7 of their integral.
template <typename XG>
double integrateDx(XG xg) {
    const double tMin = std::log(1e-16);
    const int n = 200000; // even, for Simpson's rule
    const double h = -tMin / n;
    double sum = 0;
    for (int k = 0; k <= n; ++k) {
        const double x = std::exp(tMin + k * h);
        const double coeff = (k == 0 || k == n) ? 1 : (k % 2 ? 4 : 2);
        sum += coeff * xg(x);
    }
    return sum * h / 3;
}

} // namespace

double ToyPDF::integrateValence(int q) const {
    // x (f_q - f_qbar) = x f_q - x f_qbar: the sea cancels pointwise, so the integrand
    // stays finite at small x where each term on its own would not be integrable.
    return integrateDx([&](double x) { return xf(q, x) - xf(-q, x); });
}

double ToyPDF::integrateMomentum(int id) const {
    return integrateDx([&](double x) { return x * xf(id, x); });
}

void ToyPDF::printSumRules(std::ostream& os) const {
    const int ids[] = {pdg::u, pdg::d, -pdg::u, -pdg::d, pdg::s, -pdg::s, pdg::gluon};
    const char* names[] = {"u", "d", "ubar", "dbar", "s", "sbar", "g"};

    // Fixed notation at four decimals for the table; the stream is handed back with its
    // formatting as it came.
    const std::ios_base::fmtflags flags = os.flags();
    const std::streamsize precision = os.precision();
    os << std::fixed << std::setprecision(4);
    os << "Toy proton PDF sum rules (numerical integration)\n";
    os << "  integral (u - ubar) dx = " << integrateValence(pdg::u) << "   (expected 2)\n";
    os << "  integral (d - dbar) dx = " << integrateValence(pdg::d) << "   (expected 1)\n";
    os << "  integral (s - sbar) dx = " << integrateValence(pdg::s) << "   (expected 0)\n";
    os << "\n  Momentum fraction carried by each parton species:\n";
    double total = 0;
    for (int i = 0; i < 7; ++i) {
        const double m = integrateMomentum(ids[i]);
        total += m;
        os << "    " << std::setw(5) << names[i] << " : " << m << "\n";
    }
    os << "    total : " << total << "   (expected 1)\n";
    os.flags(flags);
    os.precision(precision);
}

} // namespace ppmc
