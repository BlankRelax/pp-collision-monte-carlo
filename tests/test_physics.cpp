// Physics self-tests. Each check compares the code against something we know
// independently: conservation laws, sum rules, or a textbook formula.

#include "ppmc/Constants.h"
#include "ppmc/DrellYan.h"
#include "ppmc/Histogram.h"
#include "ppmc/PDF.h"
#include "ppmc/QCDDijet.h"
#include "ppmc/Random.h"
#include "ppmc/Vec4.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

using namespace ppmc;

static int failures = 0;

static void check(bool ok, const std::string& what) {
    std::cout << (ok ? "  [pass] " : "  [FAIL] ") << what << "\n";
    if (!ok) ++failures;
}

static bool close(double a, double b, double relTol) { return std::abs(a - b) <= relTol * std::max(std::abs(a), std::abs(b)); }

static bool close(const Vec4& a, const Vec4& b, double absTol) {
    return std::abs(a.e - b.e) < absTol && std::abs(a.px - b.px) < absTol && std::abs(a.py - b.py) < absTol &&
           std::abs(a.pz - b.pz) < absTol;
}

// Composite Simpson rule for the integral of f over [a, b] with n (even) intervals.
template <typename F>
static double simpson(F f, double a, double b, int n) {
    const double h = (b - a) / n;
    double sum = f(a) + f(b);
    for (int k = 1; k < n; ++k) sum += (k % 2 ? 4 : 2) * f(a + k * h);
    return sum * h / 3;
}

static void testLorentz() {
    std::cout << "Lorentz kinematics\n";
    const Vec4 p(50, 10, -20, 30);
    const Vec4 q = p.boosted(0.3, -0.4, 0.5);
    check(close(p.m2(), q.m2(), 1e-12), "a boost leaves the invariant mass unchanged");
    check(close(q.boosted(-0.3, 0.4, -0.5), p, 1e-9), "boosting by -beta undoes a boost by beta");
    // Pure z boosts compose by adding rapidities.
    const Vec4 r = p.boosted(0, 0, std::tanh(0.7));
    check(close(r.rapidity(), p.rapidity() + 0.7, 1e-12), "a z boost shifts rapidity by a constant");
    const Vec4 back = r.boosted(0, 0, -std::tanh(0.7));
    check(close(back, p, 1e-9), "boosting forward then back returns the original vector");
}

static void testPDF() {
    std::cout << "Parton distribution sum rules\n";
    ToyPDF pdf;
    const double uVal = pdf.integrate(pdg::u, false) - pdf.integrate(-pdg::u, false);
    const double dVal = pdf.integrate(pdg::d, false) - pdf.integrate(-pdg::d, false);
    double momentum = 0;
    for (int id : {1, 2, 3, -1, -2, -3, 21}) momentum += pdf.integrate(id, true);
    check(close(uVal, 2.0, 1e-3), "proton contains 2 net up quarks");
    check(close(dVal, 1.0, 1e-3), "proton contains 1 net down quark");
    check(close(momentum, 1.0, 1e-3), "partons carry 100% of the proton momentum");
    check(pdf.f(pdg::c, 0.1) == 0 && pdf.f(pdg::gluon, 1.0) == 0, "no charm, and nothing at x = 1");
}

static void testDrellYanPeak() {
    std::cout << "Drell-Yan partonic cross section\n";
    // At sqrt(shat) = MZ the Z dominates and the cross section must equal the textbook
    // Breit-Wigner peak value  sigma = 12 pi Gamma(Z->qq, one colour) Gamma(Z->mumu) / (Nc MZ^2 GZ^2).
    const double s2 = SIN2_THETA_W, c2 = 1 - s2;
    auto width = [&](double q, double t3) {
        const double gl = t3 - q * s2, gr = -q * s2;
        return ALPHA_EM * MZ * (gl * gl + gr * gr) / (6 * s2 * c2);
    };
    const double gU = width(2.0 / 3.0, 0.5), gMu = width(-1, -0.5);
    const double expected = 12 * PI * gU * gMu / (N_COLORS * MZ * MZ * GAMMA_Z * GAMMA_Z);
    // Integrate d(sigma)/d(cos theta) over cos theta with Simpson's rule.
    const int n = 200;
    double sigma = 0;
    for (int k = 0; k <= n; ++k) {
        const double c = -1 + 2.0 * k / n;
        sigma += (k == 0 || k == n ? 1 : (k % 2 ? 4 : 2)) * DrellYan::dSigmaDCosTheta(pdg::u, MZ * MZ, c);
    }
    sigma *= (2.0 / n) / 3;
    check(close(sigma, expected, 0.01), "u ubar -> Z -> mu mu peak matches Breit-Wigner formula (1%)");
    // Far below the Z, the photon dominates: sigma -> 4 pi alpha^2 Q^2 / (3 Nc s).
    const double sh = 4.0; // 2 GeV
    double low = 0;
    for (int k = 0; k <= n; ++k) {
        const double c = -1 + 2.0 * k / n;
        low += (k == 0 || k == n ? 1 : (k % 2 ? 4 : 2)) * DrellYan::dSigmaDCosTheta(pdg::u, sh, c);
    }
    low *= (2.0 / n) / 3;
    const double qed = 4 * PI * ALPHA_EM * ALPHA_EM * (4.0 / 9.0) / (3 * N_COLORS * sh);
    check(close(low, qed, 0.01), "far below the Z it reduces to pure QED (1%)");
    // Above the Z, gamma/Z interference makes the mu- prefer the quark direction.
    const double sh2 = 120.0 * 120.0;
    check(DrellYan::dSigmaDCosTheta(pdg::u, sh2, 0.8) > DrellYan::dSigmaDCosTheta(pdg::u, sh2, -0.8),
          "positive forward-backward asymmetry above the Z peak");
}

static void testEvents() {
    std::cout << "Generated events\n";
    ToyPDF pdf;
    Random rng(7);

    DrellYan dy(pdf, DrellYanConfig{13000, 60, 120, 0.0});
    DijetConfig jc;
    QCDDijet jets(pdf, jc);

    bool dyOk = true, jetOk = true, massOk = true;
    double sumDY = 0;
    const int n = 20000;
    for (int i = 0; i < n; ++i) {
        Event ev;
        const double w = dy.generate(rng, ev);
        sumDY += w;
        if (w > 0) {
            dyOk &= close(ev.sumMomentum(-1), ev.sumMomentum(1), 1e-6 * 13000);
            const double m = (ev.particles[2].p + ev.particles[3].p).m();
            massOk &= m > 60 - 1e-6 && m < 120 + 1e-6;
        }
        Event ej;
        if (jets.generate(rng, ej) > 0) jetOk &= close(ej.sumMomentum(-1), ej.sumMomentum(1), 1e-6 * 13000);
    }
    check(dyOk, "Drell-Yan: four-momentum conserved in every event");
    check(massOk, "Drell-Yan: dimuon mass inside the requested window");
    check(jetOk, "Dijets: four-momentum conserved in every event");
    const double sigmaNb = sumDY / n / 1e3;
    std::cout << "    (toy sigma(pp -> Z -> mu mu, 60-120 GeV, 13 TeV) = " << sigmaNb << " nb; LHC measures ~1.9 nb)\n";
    check(sigmaNb > 0.5 && sigmaNb < 5, "Drell-Yan cross section has the right order of magnitude");

    // Reusing one Event (as the event loop does) must not leak anything from the
    // previous event into the next.
    Event reused;
    bool fresh = true;
    for (int i = 0; i < 200; ++i) {
        Process& process = i % 2 ? static_cast<Process&>(dy) : static_cast<Process&>(jets);
        const double w = process.generate(rng, reused);
        if (w > 0) fresh &= reused.particles.size() == 4 && reused.weight == w;
        else fresh &= reused.particles.empty() && reused.weight == 0 && reused.channel.empty();
    }
    check(fresh, "a reused Event is fully reset by generate()");
}

// Compares a Monte Carlo cross section (the mean of n weights, from their sum and sum of
// squares) with the value from direct integration, allowing 5 standard errors.
static void checkAgainstGrid(const std::string& what, double sumW, double sumW2, long n, double grid) {
    const double mean = sumW / n, err = std::sqrt((sumW2 / n - mean * mean) / n);
    std::cout << "    (" << what << ": Monte Carlo " << mean << " +- " << err << " pb, grid " << grid << " pb)\n";
    check(std::abs(mean - grid) < 5 * err && err < 0.02 * grid,
          what + ": average weight = cross section from direct integration");
}

static void testCrossSections() {
    std::cout << "Monte Carlo cross sections vs. direct integration\n";
    // The average weight of generate() must converge to the cross section. Here the same
    // formulas are integrated on a grid instead, in other variables than the generators
    // sample, which checks every Jacobian, phase-space factor and unit conversion in them.
    ToyPDF pdf;
    const double sqrtS = 13000, s = sqrtS * sqrtS;
    const long n = 20000;
    Random rng(11);
    Event ev;

    // Drell-Yan, 60 < M < 120 GeV, in ln M^2 and y (the generator uses a Breit-Wigner variable):
    //   sigma = int dM^2/s dy sum_q [f_q(x1) f_qbar(x2) + f_qbar(x1) f_q(x2)] sigmahat_q(M^2).
    const double dyGrid = GEV2_TO_PB * simpson([&](double lnM2) {
        const double m2 = std::exp(lnM2), tau = m2 / s, yMax = -0.5 * std::log(tau);
        double sigmaHat[4]; // integrated over cos(theta); Simpson is exact for this quadratic
        for (int q = 1; q <= 3; ++q)
            sigmaHat[q] = simpson([&](double c) { return DrellYan::dSigmaDCosTheta(q, m2, c); }, -1, 1, 2);
        const auto dSigmaDy = [&](double y) {
            const double x1 = std::sqrt(tau) * std::exp(y), x2 = std::sqrt(tau) * std::exp(-y);
            double sum = 0;
            for (int q = 1; q <= 3; ++q)
                sum += (pdf.f(q, x1) * pdf.f(-q, x2) + pdf.f(-q, x1) * pdf.f(q, x2)) * sigmaHat[q];
            return sum;
        };
        return m2 / s * simpson(dSigmaDy, -yMax, yMax, 60); // dM^2 = M^2 d(ln M^2)
    }, std::log(60.0 * 60.0), std::log(120.0 * 120.0), 200);
    DrellYan dy(pdf, DrellYanConfig{sqrtS, 60, 120, 2.0});
    double sumW = 0, sumW2 = 0;
    for (long i = 0; i < n; ++i) {
        const double w = dy.generate(rng, ev);
        sumW += w;
        sumW2 += w * w;
    }
    checkAgainstGrid("Drell-Yan", sumW, sumW2, n, dyGrid);

    // Dijets, gg -> gg only (each event records its subprocess), in ln pT (the generator
    // uses 1/pT^2); the PDFs vanish for x >= 1, which enforces energy conservation:
    //   sigma = int dpT^2 dy3 dy4 x1 g(x1) x2 g(x2) pi alpha_s^2 / shat^2 |M|^2 / 2,
    // where 1/2 is the symmetry factor for two identical gluons in the final state.
    const DijetConfig jc;
    const double ggGrid = GEV2_TO_PB * simpson([&](double lnPT) {
        const double pT = std::exp(lnPT), pT2 = pT * pT, as = QCDDijet::alphaS(pT);
        const auto dSigma = [&](double y3, double y4) {
            const double x1 = pT / sqrtS * (std::exp(y3) + std::exp(y4));
            const double x2 = pT / sqrtS * (std::exp(-y3) + std::exp(-y4));
            const double sh = x1 * x2 * s, th = -pT2 * (1 + std::exp(y4 - y3)), uh = -pT2 * (1 + std::exp(y3 - y4));
            return pdf.xf(pdg::gluon, x1) * pdf.xf(pdg::gluon, x2) * PI * as * as / (sh * sh) * 0.5 *
                   QCDDijet::MatrixElements::ggToGG(sh, th, uh);
        };
        const auto overY4 = [&](double y3) { return simpson([&](double y4) { return dSigma(y3, y4); }, -jc.yMax, jc.yMax, 60); };
        return 2 * pT2 * simpson(overY4, -jc.yMax, jc.yMax, 60); // dpT^2 = 2 pT^2 d(ln pT)
    }, std::log(jc.pTMin), std::log(jc.sqrtS / 2), 60);
    QCDDijet jets(pdf, jc);
    sumW = sumW2 = 0;
    for (long i = 0; i < n; ++i) {
        const double w = jets.generate(rng, ev);
        if (ev.channel != "gg -> gg") continue;
        sumW += w;
        sumW2 += w * w;
    }
    checkAgainstGrid("Dijets, gg -> gg", sumW, sumW2, n, ggGrid);
}

static void testQCD() {
    std::cout << "QCD ingredients\n";
    check(close(QCDDijet::alphaS(MZ), ALPHA_S_MZ, 1e-12), "alpha_s(MZ) = 0.118");
    check(QCDDijet::alphaS(1000) < QCDDijet::alphaS(100), "alpha_s decreases at high energy (asymptotic freedom)");
    // gg -> gg must be symmetric under swapping t and u (identical gluons).
    const double s = 1000, t = -300, u = -700;
    using ME = QCDDijet::MatrixElements;
    check(close(ME::ggToGG(s, t, u), ME::ggToGG(s, u, t), 1e-12), "gg->gg symmetric under t <-> u");
    check(close(ME::qqSame(s, t, u), ME::qqSame(s, u, t), 1e-12), "qq->qq symmetric under t <-> u");
}

static void testRandom() {
    std::cout << "Random numbers\n";
    // The std::mt19937_64 output sequence is fixed by the C++ standard (its 10000th
    // value from the default seed is specified), and uniform() must use exactly its top
    // 53 bits. Together these pin down the stream on every compiler and platform.
    std::mt19937_64 ref(5489);
    ref.discard(9999);
    check(ref() == 9981545732273789042ULL, "mt19937_64 matches the value fixed by the C++ standard");
    std::mt19937_64 raw(12345);
    Random rng(12345);
    bool bitsOk = true;
    for (int i = 0; i < 1000; ++i) bitsOk &= rng.uniform() == static_cast<double>(raw() >> 11) / 9007199254740992.0;
    check(bitsOk, "uniform() is a portable function of the engine output (same seed -> same events everywhere)");

    Random a(99), b(99);
    bool same = true;
    for (int i = 0; i < 1000; ++i) same &= a.uniform() == b.uniform() && a.gauss(1, 2) == b.gauss(1, 2);
    check(same, "two generators with the same seed give identical streams");

    Random r(2024);
    const int n = 200000;
    double lo = 1, hi = 0, sum = 0, sum2 = 0;
    for (int i = 0; i < n; ++i) {
        const double u = r.uniform();
        lo = std::min(lo, u);
        hi = std::max(hi, u);
        const double g = r.gauss(0, 1);
        sum += g;
        sum2 += g * g;
    }
    check(lo >= 0 && hi < 1, "uniform() stays in [0, 1)");
    // Standard errors of the sample mean and variance are 1/sqrt(n) and sqrt(2/n).
    check(std::abs(sum / n) < 5 / std::sqrt(n) && std::abs(sum2 / n - 1) < 5 * std::sqrt(2.0 / n),
          "gauss(0, 1) has mean 0 and variance 1");
}

static void testHistogram() {
    std::cout << "Histograms\n";
    Histogram h("test", "x", 10, 0, 1);
    h.fill(0.05, 1);
    h.fill(0.95, 2);
    h.fill(-1, 4);
    h.fill(1.0, 8); // the upper edge is excluded
    h.fill(std::numeric_limits<double>::quiet_NaN(), 16);
    check(h.integral() == 3 && h.underflow() == 4 && h.overflow() == 24,
          "in-range, underflow, overflow and NaN values land in the right place");
    bool threw = false;
    try {
        Histogram bad("bad", "x", 0, 0, 1);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "a histogram with no bins is rejected");
}

int main() {
    testRandom();
    testHistogram();
    testLorentz();
    testPDF();
    testDrellYanPeak();
    testEvents();
    testCrossSections();
    testQCD();
    std::cout << (failures ? "\nSOME TESTS FAILED\n" : "\nAll tests passed.\n");
    return failures ? 1 : 0;
}
