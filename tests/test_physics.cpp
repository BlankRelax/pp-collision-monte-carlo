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
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>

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

// Prints 2/3 to a fresh stream, runs `print` on the stream and prints 2/3 again: true if the
// second comes out as the first did, i.e. if `print` handed the stream back with the formatting
// it found (a printer that leaves its own notation or precision behind changes what the caller
// prints next).
template <typename F>
static bool printsAlikeAround(F print) {
    std::ostringstream os;
    os << 2.0 / 3;
    const std::string before = os.str();
    print(os);
    const std::string::size_type mark = os.str().size();
    os << 2.0 / 3;
    return os.str().substr(mark) == before;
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
    // The generators carry the decay products from the rest frame of the decaying system to
    // the lab with its four-momentum and mass (boostedBy) rather than its velocity, which
    // saves a square root and five divisions per event. It must be the same boost: the one
    // by the velocity p/E, which also carries the system itself, (m, 0, 0, 0) in its rest
    // frame, to p; and a system at rest must leave a vector as it is.
    const Vec4 frame(130, 30, -40, 110); // mass sqrt(2300)
    const double mass = frame.m();
    double fx, fy, fz;
    frame.betaVector(fx, fy, fz);
    check(close(p.boostedBy(frame, mass), p.boosted(fx, fy, fz), 1e-9) &&
              close(Vec4(mass, 0, 0, 0).boostedBy(frame, mass), frame, 1e-9) && close(p.boostedBy(Vec4(7, 0, 0, 0), 7), p, 1e-12),
          "boostedBy(p, m) is the boost by the velocity p/E: it carries (m, 0, 0, 0) to p, and a system at rest changes nothing");

    // The observables of the plots and of the detector cut, on a momentum worked out by hand:
    // (3, 4, 12) has pT = 5 and |p| = 13, so it leaves at tan(theta/2) = pT / (|p| + pz) = 1/5
    // from the beam, eta = ln 5. Massless (E = 13) its rapidity is eta too; with E = 15 (mass
    // sqrt(56)) it is 1/2 ln(27/3) = ln 3, while eta, a purely geometric angle, stays ln 5.
    const Vec4 massless(13, 3, 4, 12), massive(15, 3, 4, 12);
    check(close(massless.pT(), 5, 1e-12) && close(massless.eta(), std::log(5.0), 1e-12) &&
              close(massless.rapidity(), std::log(5.0), 1e-12) && massless.m() == 0,
          "pT, eta, rapidity and mass of a massless vector match a hand calculation");
    check(close(massive.pT(), 5, 1e-12) && close(massive.eta(), std::log(5.0), 1e-12) &&
              close(massive.rapidity(), std::log(3.0), 1e-12) && close(massive.m(), std::sqrt(56.0), 1e-12),
          "with a mass, eta keeps the angle while the rapidity and mass follow the energy");
    // The members the program has no call for yet, which a new process would reach for first:
    // the azimuth of (3, 4) is atan2(4, 3); the Minkowski product of the two vectors above is
    // 13 x 15 - (9 + 16 + 144) = 26, and a vector's with itself is its mass squared; and twice
    // a vector has twice the pT and the same direction, so the same eta, rapidity and azimuth.
    const Vec4 twice = massless * 2;
    check(close(massless.phi(), std::atan2(4.0, 3.0), 1e-12) && close(dot(massless, massive), 26, 1e-12) &&
              dot(massless, massless) == 0 && close(dot(massive, massive), massive.m2(), 1e-12) &&
              close(twice.pT(), 10, 1e-12) && close(twice.eta(), massless.eta(), 1e-12) &&
              close(twice.rapidity(), massless.rapidity(), 1e-12) && close(twice.phi(), massless.phi(), 1e-12),
          "the azimuth, the Minkowski product and a scalar multiple match a hand calculation");
}

static void testPDF() {
    std::cout << "Parton distribution sum rules\n";
    ToyPDF pdf;
    // The valence differences are integrated as differences, so these are genuine
    // 1e-6 checks of the normalisations, not cancellations of two cutoff artefacts.
    const double uVal = pdf.integrateValence(pdg::u);
    const double dVal = pdf.integrateValence(pdg::d);
    const double sVal = pdf.integrateValence(pdg::s);
    double momentum = 0;
    for (int id : {1, 2, 3, -1, -2, -3, 21}) momentum += pdf.integrateMomentum(id);
    check(close(uVal, 2.0, 1e-6), "proton contains 2 net up quarks (1e-6)");
    check(close(dVal, 1.0, 1e-6), "proton contains 1 net down quark (1e-6)");
    check(std::abs(sVal) < 1e-9, "proton has no net strangeness");
    check(close(momentum, 1.0, 1e-6), "partons carry 100% of the proton momentum (1e-6)");
    check(pdf.f(pdg::c, 0.1) == 0 && pdf.f(pdg::gluon, 1.0) == 0, "no charm, and nothing at x = 1");
    // The Drell-Yan generator evaluates the PDFs from x and ln x, which it knows from the
    // mass and rapidity it drew, so that the sea and gluon x^a cost an exp instead of a pow.
    // The two forms must agree to rounding at every x, and vanish together at the ends.
    bool sameForms = true;
    for (double x : {1e-7, 1e-4, 0.01, 0.1, 0.5, 0.9, 0.999}) {
        const ToyPDF::Set plain = pdf.xfAll(x), fromLog = pdf.xfAll(x, std::log(x));
        for (int id : {1, 2, 3, -1, -2, -3, 21}) sameForms &= close(plain.xf(id), fromLog.xf(id), 1e-14);
    }
    const ToyPDF::Set edge = pdf.xfAll(1.0, 0.0);
    check(sameForms && edge.uv == 0 && edge.dv == 0 && edge.sea == 0 && edge.g == 0,
          "xfAll(x, ln x) agrees with xfAll(x) to 1e-14 and vanishes at x = 1 too");
    // The sum-rule table is printed in fixed notation at four decimals; a number the caller
    // prints after it must come out as before (it came out as 0.6667 instead of 0.666667).
    check(printsAlikeAround([&](std::ostream& os) { pdf.printSumRules(os); }),
          "printSumRules() hands the stream back with the formatting it came with");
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
    // The same for a down-type quark, whose couplings (T3 = -1/2, Q = -1/3) enter nowhere else.
    const double gD = width(-1.0 / 3.0, -0.5);
    const double expectedD = 12 * PI * gD * gMu / (N_COLORS * MZ * MZ * GAMMA_Z * GAMMA_Z);
    const double sigmaD = simpson([](double c) { return DrellYan::dSigmaDCosTheta(pdg::d, MZ * MZ, c); }, -1, 1, n);
    check(close(sigmaD, expectedD, 0.01), "d dbar -> Z -> mu mu peak matches Breit-Wigner formula (1%)");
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

    // The whole angular distribution, interference included, against the same cross section
    // written with vector and axial couplings instead of helicity amplitudes: the Review of
    // Particle Physics (PDG 2026), Electroweak Model review, eqs. (10.47)-(10.49) for
    // e+e- -> f fbar, at tree level (rho = kappa = 1, no box term B). The Z coupling here is
    // normalised to e / (sin cos), for which the review replaces G_F MZ^2 / (2 sqrt(2) pi)
    // in chi by alpha / (4 sin^2 cos^2). The quark plays the electron (charge Q_q instead of
    // -1, colours averaged: 1/Nc) and the muon the fermion f. cos(delta_R) changes sign at the
    // Z mass, which is what makes A_FB swing from negative to positive, so this pins the size
    // of the asymmetry at every mass, not just its sign above the peak.
    const auto pdgForm = [&](double qq, double t3q, double shat, double c) {
        const double qmu = -1, t3mu = -0.5;
        const double gvq = t3q - 2 * qq * s2, gaq = t3q, gvmu = t3mu - 2 * qmu * s2, gamu = t3mu;
        const double deltaR = std::atan2(MZ * GAMMA_Z, MZ * MZ - shat); // runs from 0 to pi through the peak
        const double chi = 1 / (4 * s2 * c2) * shat /
                           std::sqrt((MZ * MZ - shat) * (MZ * MZ - shat) + MZ * MZ * GAMMA_Z * GAMMA_Z);
        const double f1 = qq * qq * qmu * qmu - 2 * chi * qq * qmu * gvq * gvmu * std::cos(deltaR) +
                          chi * chi * (gvq * gvq + gaq * gaq) * (gvmu * gvmu + gamu * gamu);
        const double f2 = -2 * chi * qq * qmu * gaq * gamu * std::cos(deltaR) + 4 * chi * chi * gvq * gaq * gvmu * gamu;
        return PI * ALPHA_EM * ALPHA_EM / (2 * shat) * (f1 * (1 + c * c) + 2 * f2 * c) / N_COLORS;
    };
    struct Flavour { int id; double charge, t3; const char* name; };
    for (const Flavour& fl : {Flavour{pdg::u, 2.0 / 3.0, 0.5, "u ubar"}, Flavour{pdg::d, -1.0 / 3.0, -0.5, "d dbar"}}) {
        bool ok = true;
        double worst = 0; // largest relative difference, for the printout
        for (double m : {40.0, 70.0, 88.0, MZ, 95.0, 120.0, 200.0})
            for (double c : {-1.0, -0.6, -0.2, 0.0, 0.3, 0.7, 1.0}) {
                const double code = DrellYan::dSigmaDCosTheta(fl.id, m * m, c), pdgValue = pdgForm(fl.charge, fl.t3, m * m, c);
                const double diff = std::abs(code - pdgValue) / pdgValue;
                ok &= diff < 1e-12; // also false for a NaN, which std::max would skip
                worst = std::max(worst, diff);
            }
        std::cout << "    (" << fl.name << ": largest relative difference " << worst << ")\n";
        check(ok, std::string(fl.name) +
                      " -> mu mu: d(sigma)/d(cos theta) matches the PDG gamma + Z + interference formula (1e-12)");
    }
}

static void testEvents() {
    std::cout << "Generated events\n";
    ToyPDF pdf;
    Random rng(7);

    DrellYan dy(pdf, DrellYanConfig{13000, 60, 120, 0.0});
    DijetConfig jc;
    QCDDijet jets(pdf, jc);

    bool dyOk = true, jetOk = true, massOk = true, angleOk = true, labelOk = true, recordOk = true, flavourOk = true, finalStateOk = true;
    double sumDY = 0;
    const int n = 20000;
    for (int i = 0; i < n; ++i) {
        Event ev;
        const double w = dy.generate(rng, ev);
        sumDY += w;
        if (w > 0) {
            dyOk &= close(ev.sumMomentum(-1), ev.sumMomentum(1), 1e-6 * 13000);
            const Vec4 muMinus = ev.particles[2].p, pair = muMinus + ev.particles[3].p;
            const double m = pair.m();
            massOk &= m > 60 - 1e-6 && m < 120 + 1e-6;
            // The subprocess line of the printout names the flavour of the pair in the
            // record ("d dbar -> ..." for a d or dbar from beam 1), which nothing else ties
            // to it: the dijet labels are pinned by the cross section of each, these are not.
            const int flavour = std::abs(ev.particles[0].id);
            labelOk &= flavour >= pdg::d && flavour <= pdg::s && !ev.channel.empty() && ev.channel[0] == "?dus"[flavour];
            // Back in the muon pair's rest frame (with no kT kick the beams stay on the z
            // axis there), the mu- of the record must make the angle theta* of the matrix
            // element with the incoming quark: +z if beam 1 gave the quark, -z if beam 2 did.
            // Nothing else ties the record's mu- and mu+ to the asymmetry the program reports.
            double bx, by, bz;
            pair.betaVector(bx, by, bz);
            const Vec4 rest = muMinus.boosted(-bx, -by, -bz);
            const double cosToZ = rest.pz / rest.p();
            angleOk &= ev.particles[2].id == pdg::muon && ev.particles[3].id == -pdg::muon &&
                       ev.particles[0].id == -ev.particles[1].id &&
                       std::abs((ev.particles[0].id > 0 ? cosToZ : -cosToZ) - ev.cosThetaStar) < 1e-9;
        }
        Event ej;
        if (jets.generate(rng, ej) > 0) {
            jetOk &= close(ej.sumMomentum(-1), ej.sumMomentum(1), 1e-6 * 13000);
            // The fields the printout shows beside the particles: x1 and x2 are the momentum
            // fractions of the partons from beam 1 (along +z) and beam 2, and the hard scale
            // Q is the outgoing partons' pT. (The Drell-Yan record's are checked with the kick.)
            const Vec4& in1 = ej.particles[0].p;
            const Vec4& in2 = ej.particles[1].p;
            recordOk &= in1.pz > 0 && in2.pz < 0 && close(in1.e, ej.x1 * 6500, 1e-9) && close(in2.e, ej.x2 * 6500, 1e-9) &&
                        close(ej.scale, ej.particles[2].p.pT(), 1e-9) && close(ej.scale, ej.particles[3].p.pT(), 1e-9);
            // QCD conserves each quark flavour (and with it the electric charge): the net
            // number of d, u, s, c, b and t, quarks minus antiquarks, must be the same before
            // and after. The incoming partons must be the toy proton's, d, u, s, their
            // antiquarks and the gluon; and the outgoing ones those the subprocess label
            // names, which only their cross sections pinned so far: a channel table that
            // swapped the outgoing quark and gluon of qg -> qg, or let q qbar -> q' qbar'
            // make the incoming flavour again, would have passed every test. Where the
            // matrix element is not symmetric in t and u, which parton sits at y3 matters:
            // in qg -> qg, qq' -> qq' and q qbar -> q qbar the t-channel pole is where the
            // outgoing parton 3 follows the incoming parton 1 (or, in qg -> qg with the
            // gluon from beam 1, where the quark follows the quark), so parton 3 must be the
            // quark that came in, and parton 4 the other one.
            const int id1 = ej.particles[0].id, id2 = ej.particles[1].id, id3 = ej.particles[2].id, id4 = ej.particles[3].id;
            int net[7] = {}; // quarks minus antiquarks of each flavour, incoming minus outgoing
            for (int id : {id1, id2}) if (id != pdg::gluon) net[std::abs(id)] += id > 0 ? 1 : -1;
            for (int id : {id3, id4}) if (id != pdg::gluon) net[std::abs(id)] -= id > 0 ? 1 : -1;
            for (int f = pdg::d; f <= 6; ++f) flavourOk &= net[f] == 0;
            const auto fromProton = [](int id) { return id == pdg::gluon || (std::abs(id) >= pdg::d && std::abs(id) <= pdg::s); };
            const auto producible = [&](int id) { return std::abs(id) >= pdg::d && std::abs(id) <= jc.nfFinal; };
            const bool g1 = id1 == pdg::gluon, g2 = id2 == pdg::gluon;
            const std::string_view label = ej.channel;
            bool named;
            if (label == "gg -> gg") named = g1 && g2 && id3 == pdg::gluon && id4 == pdg::gluon;
            else if (label == "gg -> q qbar") named = g1 && g2 && producible(id3) && id4 == -id3;
            else if (label == "qg -> qg") named = g1 != g2 && id3 == (g1 ? id2 : id1) && id4 == pdg::gluon;
            else if (label == "qq -> qq") named = !g1 && id2 == id1 && id3 == id1 && id4 == id1;
            else if (label == "qq' -> qq'") named = !g1 && !g2 && id2 != id1 && id2 != -id1 && id3 == id1 && id4 == id2;
            else if (label == "q qbar -> q qbar") named = !g1 && id2 == -id1 && id3 == id1 && id4 == id2;
            else if (label == "q qbar -> q' qbar'") named = !g1 && id2 == -id1 && producible(id3) && std::abs(id3) != std::abs(id1) && id4 == -id3;
            else if (label == "q qbar -> gg") named = !g1 && id2 == -id1 && id3 == pdg::gluon && id4 == pdg::gluon;
            else named = false; // a label that is none of the eight
            finalStateOk &= fromProton(id1) && fromProton(id2) && named;
        }
    }
    check(dyOk, "Drell-Yan: four-momentum conserved in every event");
    check(massOk, "Drell-Yan: dimuon mass inside the requested window");
    check(angleOk, "Drell-Yan: the record's mu- makes the generated angle theta* with the incoming quark");
    check(labelOk, "Drell-Yan: the subprocess label names the flavour of the pair in the record");
    check(jetOk, "Dijets: four-momentum conserved in every event");
    check(recordOk, "Dijets: x1, x2 and the hard scale of the record are the incoming fractions and the partons' pT");
    check(flavourOk, "Dijets: quark flavour, and so electric charge, is conserved in every event");
    check(finalStateOk, "Dijets: the partons come in from the toy proton and go out as the subprocess label names, parton 3 the one the t-channel pole follows");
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

    // The checks above turn off the toy sideways kick (kx, ky) that the default run gives the
    // muon pair: two independent Gaussians of width kT (--kt, 2 GeV). The kick must move the
    // pair without changing what was generated, so in every event the record's muons still
    // make the generated mass (the event's scale) and rapidity 1/2 ln(x1/x2), and over the
    // events the pair's px and py average 0, each with variance kT^2, and are uncorrelated.
    // The kick does not enter the weight, so plain averages over the events will do; their
    // standard errors are kT / sqrt(n), kT^2 sqrt(2/n) and kT^2 / sqrt(n).
    const double kT = 2;
    DrellYan dyKick(pdf, DrellYanConfig{13000, 60, 120, kT});
    const int nKick = 20000;
    bool kickKeepsPair = true;
    double sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
    for (int i = 0; i < nKick; ++i) {
        Event ev;
        if (!(dyKick.generate(rng, ev) > 0)) {
            kickKeepsPair = false;
            continue;
        }
        const Vec4 pair = ev.particles[2].p + ev.particles[3].p;
        kickKeepsPair &= close(pair.m(), ev.scale, 1e-9) && std::abs(pair.rapidity() - 0.5 * std::log(ev.x1 / ev.x2)) < 1e-9;
        sx += pair.px;
        sy += pair.py;
        sxx += pair.px * pair.px;
        syy += pair.py * pair.py;
        sxy += pair.px * pair.py;
    }
    const double nk = nKick, kT2 = kT * kT;
    std::cout << "    (kick: <px> = " << sx / nk << ", <py> = " << sy / nk << " GeV; <px^2> = " << sxx / nk
              << ", <py^2> = " << syy / nk << ", <px py> = " << sxy / nk << " GeV^2; kT^2 = " << kT2 << " GeV^2)\n";
    check(kickKeepsPair, "Drell-Yan with the default kT kick: the muon pair keeps the generated mass and rapidity");
    check(std::abs(sx / nk) < 5 * kT / std::sqrt(nk) && std::abs(sy / nk) < 5 * kT / std::sqrt(nk) &&
              std::abs(sxx / nk - kT2) < 5 * kT2 * std::sqrt(2 / nk) && std::abs(syy / nk - kT2) < 5 * kT2 * std::sqrt(2 / nk) &&
              std::abs(sxy / nk) < 5 * kT2 / std::sqrt(nk),
          "Drell-Yan: the kick is two independent Gaussians of width kT in px and py");
}

static void testConfigurations() {
    std::cout << "Generator configuration\n";
    ToyPDF pdf;
    // The command line refuses these with a message naming the option; the generators must
    // refuse them too, for any other caller, since each would otherwise run and mislead. A
    // Drell-Yan window that is upside down, empty or at sqrt(s) gives every event weight 0, one
    // from 0 misweights every event (its continuum sampling variable 1/M^2 is unbounded, so
    // that channel drops out of the mixture density: 42 nb for 0-120 GeV), and a
    // negative kick width turns the kick off. A dijet pT cut of 1 GeV gives 3 barn with
    // an alpha_s of 0.34, one of 0.05 GeV, below the Landau pole, 6e21 pb with a negative
    // alpha_s that the weight squares, one of half sqrt(s) every event weight 0, and a
    // rapidity cut of -1 runs as if it were +1.
    int refused = 0;
    for (const DrellYanConfig& cfg : {DrellYanConfig{13000, 100, 50, 2}, DrellYanConfig{13000, 60, 60, 2}, DrellYanConfig{13000, 0, 120, 2},
                                      DrellYanConfig{13000, 60, 13000, 2}, DrellYanConfig{0, 60, 120, 2}, DrellYanConfig{13000, 60, 120, -2}}) {
        try {
            DrellYan bad(pdf, cfg);
        } catch (const std::invalid_argument&) {
            ++refused;
        }
    }
    check(refused == 6, "a Drell-Yan generator refuses a mass window that is upside down, empty, from 0 or at sqrt(s), and a negative kick width");
    refused = 0;
    for (const DijetConfig& cfg : {DijetConfig{13000, 4.99, 4.5, 5}, DijetConfig{13000, 0.05, 4.5, 5}, DijetConfig{13000, 6500, 4.5, 5},
                                   DijetConfig{13000, 50, 0, 5}, DijetConfig{13000, 50, -1, 5}}) {
        try {
            QCDDijet bad(pdf, cfg);
        } catch (const std::invalid_argument&) {
            ++refused;
        }
    }
    check(refused == 5, "a dijet generator refuses a pT cut below 5 GeV or of half sqrt(s), and a rapidity cut of 0 or less");
    // The edges themselves are allowed: no kick, and the pT cut at the floor.
    bool edges = true;
    try {
        DrellYan noKick(pdf, DrellYanConfig{13000, 60, 120, 0});
        QCDDijet atFloor(pdf, DijetConfig{13000, QCDDijet::MIN_PT_CUT, 4.5, 5});
    } catch (const std::invalid_argument&) {
        edges = false;
    }
    check(edges, "a kick width of 0 and a pT cut of exactly 5 GeV are accepted");
}

// Compares a Monte Carlo cross section (the mean of n weights, from their sum and sum of
// squares) with the value from direct integration, allowing 5 standard errors. The
// error itself must be small (2% unless the channel is too rare for that), or the
// comparison would not notice anything.
static void checkAgainstGrid(const std::string& what, double sumW, double sumW2, long n, double grid,
                             double precision = 0.02) {
    const double mean = sumW / n, err = std::sqrt((sumW2 / n - mean * mean) / n);
    std::cout << "    (" << what << ": Monte Carlo " << mean << " +- " << err << " pb, grid " << grid << " pb)\n";
    check(std::abs(mean - grid) < 5 * err && err < precision * grid,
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

    // Drell-Yan, mMin < M < mMax, in ln M^2 (nMass intervals) and y (the generator draws M^2
    // from a Breit-Wigner and a 1/M^4 shape):
    //   sigma = int dM^2/s dy sum_q [f_q(x1) f_qbar(x2) + f_qbar(x1) f_q(x2)] sigmahat_q(M^2),
    // and the same with sigmahat_q replaced by sigmahat_F - sigmahat_B, the parts with the mu-
    // on the quark's side (cos theta > 0) and on the other: the numerator of A_FB.
    const auto dyGrid = [&](double mMin, double mMax, int nMass, auto partonic) {
        return GEV2_TO_PB * simpson([&](double lnM2) {
            const double m2 = std::exp(lnM2), tau = m2 / s, yMax = -0.5 * std::log(tau);
            double sigmaHat[4];
            for (int q = 1; q <= 3; ++q) sigmaHat[q] = partonic(q, m2);
            const auto dSigmaDy = [&](double y) {
                const double x1 = std::sqrt(tau) * std::exp(y), x2 = std::sqrt(tau) * std::exp(-y);
                double sum = 0;
                for (int q = 1; q <= 3; ++q)
                    sum += (pdf.f(q, x1) * pdf.f(-q, x2) + pdf.f(-q, x1) * pdf.f(q, x2)) * sigmaHat[q];
                return sum;
            };
            return m2 / s * simpson(dSigmaDy, -yMax, yMax, 60); // dM^2 = M^2 d(ln M^2)
        }, std::log(mMin * mMin), std::log(mMax * mMax), nMass);
    };
    // d(sigma)/d(cos theta) is quadratic in cos theta: Simpson's rule with two intervals is exact.
    const auto overCos = [](int q, double m2, double lo, double hi) {
        return simpson([&](double c) { return DrellYan::dSigmaDCosTheta(q, m2, c); }, lo, hi, 2);
    };
    const auto allAngles = [&](int q, double m2) { return overCos(q, m2, -1, 1); };
    const double dyTotal = dyGrid(60, 120, 200, allAngles);
    const double dyForwardMinusBackward =
        dyGrid(60, 120, 200, [&](int q, double m2) { return overCos(q, m2, 0, 1) - overCos(q, m2, -1, 0); });
    DrellYan dy(pdf, DrellYanConfig{sqrtS, 60, 120, 2.0});
    struct Sums { double w = 0, w2 = 0; void add(double v) { w += v; w2 += v * v; } };
    Sums dyAll, dyForward, dyBackward; // forward: the mu- on the quark's side, cos(theta*) > 0
    for (long i = 0; i < n; ++i) {
        const double w = dy.generate(rng, ev);
        dyAll.add(w);
        (ev.cosThetaStar > 0 ? dyForward : dyBackward).add(w);
    }
    checkAgainstGrid("Drell-Yan", dyAll.w, dyAll.w2, n, dyTotal);
    // The sign of cos(theta*) when the quark comes from beam 2 decides A_FB but not the
    // cross section, so only the asymmetry of the generated events can check it.
    const double afb = (dyForward.w - dyBackward.w) / (dyForward.w + dyBackward.w);
    const double afbError = asymmetryError(dyForward.w, dyForward.w2, dyBackward.w, dyBackward.w2);
    std::cout << "    (Drell-Yan A_FB: Monte Carlo " << afb << " +- " << afbError << ", grid "
              << dyForwardMinusBackward / dyTotal << ")\n";
    check(std::abs(afb - dyForwardMinusBackward / dyTotal) < 5 * afbError,
          "Drell-Yan: A_FB of the generated events = (sigma_F - sigma_B) / sigma from direct integration");
    // A window reaching far below the Z, where the photon continuum holds 40 % of the cross
    // section. A Breit-Wigner alone is flat in M^2 there, much flatter than the 1/M^4 fall,
    // and leaves those masses to rare points of huge weight (an 8 % error here, against 0.6 %
    // with the continuum shape), so the error must also be below 1 %. The mass grid is finer,
    // to resolve the peak in the wider range.
    DrellYan dyWide(pdf, DrellYanConfig{sqrtS, 20, 200, 2.0});
    Sums dyWideAll;
    for (long i = 0; i < n; ++i) dyWideAll.add(dyWide.generate(rng, ev));
    checkAgainstGrid("Drell-Yan, 20 < M < 200 GeV", dyWideAll.w, dyWideAll.w2, n, dyGrid(20, 200, 1000, allAngles), 0.01);

    // Dijets, one subprocess at a time (each event records its own), in ln pT (the
    // generator uses 1/pT^2) and over the whole |y| < yMax (the generator may draw from less);
    // the PDFs vanish for x >= 1, which enforces energy conservation:
    //   sigma = int dpT^2 dy3 dy4 sum_ij x1 f_i(x1) x2 f_j(x2) pi alpha_s^2 / shat^2 |M_ij|^2,
    // with a factor 1/2 whenever the two outgoing partons are identical.
    const DijetConfig jc;
    using ME = QCDDijet::MatrixElements;
    const auto dijetGrid = [&](const DijetConfig& cfg, auto partonSum) {
        return GEV2_TO_PB * simpson([&](double lnPT) {
            const double pT = std::exp(lnPT), pT2 = pT * pT, as = QCDDijet::alphaS(pT);
            const auto dSigma = [&](double y3, double y4) {
                const double x1 = pT / cfg.sqrtS * (std::exp(y3) + std::exp(y4));
                const double x2 = pT / cfg.sqrtS * (std::exp(-y3) + std::exp(-y4));
                const double sh = x1 * x2 * cfg.sqrtS * cfg.sqrtS;
                const double th = -pT2 * (1 + std::exp(y4 - y3)), uh = -pT2 * (1 + std::exp(y3 - y4));
                return PI * as * as / (sh * sh) * partonSum(x1, x2, sh, th, uh);
            };
            const auto overY4 = [&](double y3) { return simpson([&](double y4) { return dSigma(y3, y4); }, -cfg.yMax, cfg.yMax, 60); };
            return 2 * pT2 * simpson(overY4, -cfg.yMax, cfg.yMax, 60); // dpT^2 = 2 pT^2 d(ln pT)
        }, std::log(cfg.pTMin), std::log(cfg.sqrtS / 2), 60);
    };
    const int quarks[] = {-3, -2, -1, 1, 2, 3};
    const auto ggSum = [&](double x1, double x2, double sh, double th, double uh) {
        return pdf.xf(pdg::gluon, x1) * pdf.xf(pdg::gluon, x2) * 0.5 * ME::ggToGG(sh, th, uh);
    };
    const double ggGrid = dijetGrid(jc, ggSum);
    // The quark can come from either beam; from beam 2 the roles of t and u are swapped.
    const double qgGrid = dijetGrid(jc, [&](double x1, double x2, double sh, double th, double uh) {
        double sum = 0;
        for (int q : quarks)
            sum += pdf.xf(q, x1) * pdf.xf(pdg::gluon, x2) * ME::qgToQG(sh, th, uh) +
                   pdf.xf(pdg::gluon, x1) * pdf.xf(q, x2) * ME::qgToQG(sh, uh, th);
        return sum;
    });
    const double qqGrid = dijetGrid(jc, [&](double x1, double x2, double sh, double th, double uh) {
        double sum = 0;
        for (int q : quarks) sum += pdf.xf(q, x1) * pdf.xf(q, x2) * 0.5 * ME::qqSame(sh, th, uh);
        return sum;
    });
    // The other five subprocesses, each with its flavour sum written out here rather than taken
    // from the generator's channel list: qq' -> qq' for every pair of different flavours,
    // quarks or antiquarks; three for a quark and its own antiquark, where q qbar -> q' qbar'
    // can make any of the nf - 1 other flavours and q qbar -> gg has the 1/2 of two identical
    // gluons; and gg -> q qbar, which can make any of the nf flavours.
    const auto quarkLuminosity = [&](double x1, double x2, auto use) { // sum of x1 f_i x2 f_j over pairs used
        const ToyPDF::Set p1 = pdf.xfAll(x1), p2 = pdf.xfAll(x2);
        double sum = 0;
        for (int i : quarks)
            for (int j : quarks)
                if (use(i, j)) sum += p1.xf(i) * p2.xf(j);
        return sum;
    };
    const auto different = [](int i, int j) { return i != j && i != -j; };
    const auto conjugate = [](int i, int j) { return i == -j; };
    const int nf = jc.nfFinal;
    const double qqPrimeGrid = dijetGrid(jc, [&](double x1, double x2, double sh, double th, double uh) {
        return quarkLuminosity(x1, x2, different) * ME::qqPrime(sh, th, uh);
    });
    const double qqbarSameGrid = dijetGrid(jc, [&](double x1, double x2, double sh, double th, double uh) {
        return quarkLuminosity(x1, x2, conjugate) * ME::qqbarSame(sh, th, uh);
    });
    const double qqbarToOtherGrid = dijetGrid(jc, [&](double x1, double x2, double sh, double th, double uh) {
        return quarkLuminosity(x1, x2, conjugate) * (nf - 1) * ME::qqbarToQpQpbar(sh, th, uh);
    });
    const double qqbarToGGGrid = dijetGrid(jc, [&](double x1, double x2, double sh, double th, double uh) {
        return quarkLuminosity(x1, x2, conjugate) * 0.5 * ME::qqbarToGG(sh, th, uh);
    });
    const double ggToQQbarGrid = dijetGrid(jc, [&](double x1, double x2, double sh, double th, double uh) {
        return pdf.xf(pdg::gluon, x1) * pdf.xf(pdg::gluon, x2) * nf * ME::ggToQQbar(sh, th, uh);
    });
    QCDDijet jets(pdf, jc);
    // q qbar -> gg and q qbar -> q' qbar' are 0.1 % of the events each: 200,000 events bring
    // their errors to about 9 %, enough to see a missing factor 1/2.
    const long nJets = 200000;
    std::map<std::string, Sums> byChannel; // the weights of each subprocess, by the event's label
    Sums side[2];              // w * sign(y_quark - y_gluon), by the beam the quark came from
    double sideW[2] = {0, 0};  // weight of those events, for the printout
    for (long i = 0; i < nJets; ++i) {
        const double w = jets.generate(rng, ev);
        byChannel[std::string(ev.channel)].add(w);
        if (ev.channel == "qg -> qg") {
            // The t <-> u swap for a gluon from beam 1 (QCDDijet.cpp) decides which way the
            // outgoing quark goes: t-channel gluon exchange keeps it nearer than the gluon
            // to the direction of the beam it came from, so y_quark - y_gluon is mostly
            // positive for a quark from beam 1 and mostly negative for one from beam 2.
            // (The rapidity difference does not care about the longitudinal boost from
            // the PDFs; the sign of y_quark alone would.) The swap does not change the
            // cross section at all, so only a correlation like this can test it.
            const int q = std::abs(ev.particles[2].id) <= pdg::b ? 2 : 3, g = q == 2 ? 3 : 2;
            const double deltaY = ev.particles[q].p.rapidity() - ev.particles[g].p.rapidity();
            const int beam = ev.particles[0].id != pdg::gluon ? 0 : 1;
            side[beam].add(deltaY > 0 ? w : -w);
            sideW[beam] += w;
        }
    }
    // The required precision follows each subprocess's share of the events (gg -> gg 54 %,
    // qg -> qg 38 %, qq' -> qq' 4 %, gg -> q qbar 1.6 %, qq -> qq and q qbar -> q qbar 1 %).
    const auto checkChannel = [&](const std::string& label, double grid, double precision) {
        const Sums& c = byChannel[label];
        checkAgainstGrid("Dijets, " + label, c.w, c.w2, nJets, grid, precision);
    };
    checkChannel("gg -> gg", ggGrid, 0.02);
    checkChannel("qg -> qg", qgGrid, 0.02);
    checkChannel("qq -> qq", qqGrid, 0.1);
    checkChannel("qq' -> qq'", qqPrimeGrid, 0.05);
    checkChannel("gg -> q qbar", ggToQQbarGrid, 0.1);
    checkChannel("q qbar -> q qbar", qqbarSameGrid, 0.1);
    checkChannel("q qbar -> q' qbar'", qqbarToOtherGrid, 0.25);
    checkChannel("q qbar -> gg", qqbarToGGGrid, 0.25);
    for (int beam : {0, 1}) {
        const double mean = side[beam].w / nJets, err = std::sqrt((side[beam].w2 / nJets - mean * mean) / nJets);
        std::cout << "    (qg -> qg, quark from beam " << beam + 1 << ": <sign(y_quark - y_gluon)> = "
                  << side[beam].w / sideW[beam] << " +- " << err * nJets / sideW[beam] << ")\n";
        check((beam == 0 ? mean : -mean) > 5 * err,
              beam == 0 ? "qg -> qg: a quark from beam 1 comes out forward of the gluon (t-channel pole)"
                        : "qg -> qg: a quark from beam 2 comes out backward of the gluon (t <-> u swap)");
    }

    // At 1960 GeV (the Tevatron's energy) no parton above 50 GeV gets beyond |y| =
    // acosh(1960 / 100) = 3.67, short of the cut |y| < 4.5, so the generator draws rapidities
    // only up to there. Drawing from all of |y| < 4.5 put only 47 % of the points inside the
    // phase space, against 71 %. The grid integrates over all of |y| < 4.5, which checks the
    // Jacobian of the narrower range; a range cut short of 3.67 would lose too little cross
    // section to see (2 % for ln instead of acosh), but no parton would reach the limit.
    const DijetConfig tevatron{1960, 50, 4.5, 5};
    QCDDijet jetsTevatron(pdf, tevatron);
    const long nTevatron = 50000;
    Sums ggTevatron;
    long inside = 0;
    double yFurthest = 0; // the largest |y| of a parton in an event inside the phase space
    for (long i = 0; i < nTevatron; ++i) {
        const double w = jetsTevatron.generate(rng, ev);
        if (w > 0) {
            ++inside;
            yFurthest = std::max({yFurthest, std::abs(ev.particles[2].p.rapidity()), std::abs(ev.particles[3].p.rapidity())});
        }
        if (ev.channel == "gg -> gg") ggTevatron.add(w);
    }
    checkAgainstGrid("Dijets at 1960 GeV, gg -> gg", ggTevatron.w, ggTevatron.w2, nTevatron, dijetGrid(tevatron, ggSum));
    std::cout << "    (dijets at 1960 GeV: " << 100.0 * inside / nTevatron << " % of the points inside the phase space, partons out to |y| = "
              << yFurthest << ")\n";
    check(3 * inside > 2 * nTevatron && yFurthest > 3.6,
          "Dijets at 1960 GeV: rapidities are drawn up to the kinematic limit |y| = 3.67, not to the cut at 4.5");

    // The channels are listed for the flavours that can be produced: the proton's own d, u
    // and s at least (gg -> s sbar cannot be closed while s g -> s g is open) and at most the
    // six the massless matrix elements cover. The generator sums the flavour channels of a
    // pair as a multiple of one matrix element, which is only right within that range.
    int refused = 0;
    for (int flavours : {2, 7}) {
        try {
            QCDDijet bad(pdf, DijetConfig{13000, 50, 4.5, flavours});
        } catch (const std::invalid_argument&) {
            ++refused;
        }
    }
    QCDDijet three(pdf, DijetConfig{13000, 50, 4.5, 3}), six(pdf, DijetConfig{13000, 50, 4.5, 6});
    bool heavy = false; // with six flavours gg -> b bbar is open and some event must take it
    for (long i = 0; i < 2000; ++i) {
        three.generate(rng, ev);
        if (six.generate(rng, ev) > 0) heavy |= std::abs(ev.particles[2].id) == 6;
    }
    check(refused == 2 && heavy, "a dijet generator is built for 3 to 6 produced flavours and refused outside that range");
}

static void testQCD() {
    std::cout << "QCD ingredients\n";
    check(close(QCDDijet::alphaS(MZ), ALPHA_S_MZ, 1e-12), "alpha_s(MZ) = 0.118");
    check(QCDDijet::alphaS(1000) < QCDDijet::alphaS(100), "alpha_s decreases at high energy (asymptotic freedom)");
    // The two numbers section 4 of the README quotes for the low end of the running, which fix
    // where the pT cut may go: at the lowest cut, 5 GeV, alpha_s is 0.203 ("already 0.20"), and
    // the one-loop formula passes through infinity at the Landau pole, Lambda = MZ exp(-1 / (2 b0
    // alpha_s(MZ))) = 0.088 GeV ("about 0.09") with b0 = (33 - 2 nf) / (12 pi) for nf = 5: just
    // above it the coupling is huge, just below it negative, which a weight would square into a
    // positive number. A change of ALPHA_S_MZ, of nf or of the formula would move both numbers
    // and leave section 4 stale.
    const double b0 = (33.0 - 2 * 5) / (12 * PI);
    const double lambda = MZ * std::exp(-1 / (2 * b0 * ALPHA_S_MZ));
    std::cout << "    (alpha_s(5 GeV) = " << QCDDijet::alphaS(QCDDijet::MIN_PT_CUT) << ", Landau pole at " << lambda << " GeV)\n";
    check(std::abs(QCDDijet::alphaS(QCDDijet::MIN_PT_CUT) - 0.203) < 0.0005, "alpha_s(5 GeV), at the lowest pT cut, is 0.203 as section 4 says");
    check(lambda > 0.085 && lambda < 0.09 && QCDDijet::alphaS(1.001 * lambda) > 100 && QCDDijet::alphaS(0.999 * lambda) < -100,
          "the Landau pole sits at 0.088 GeV: alpha_s is huge just above it and negative just below");
    // gg -> gg must be symmetric under swapping t and u (identical gluons).
    const double s = 1000, t = -300, u = -700;
    using ME = QCDDijet::MatrixElements;
    check(close(ME::ggToGG(s, t, u), ME::ggToGG(s, u, t), 1e-12), "gg->gg symmetric under t <-> u");
    check(close(ME::qqSame(s, t, u), ME::qqSame(s, u, t), 1e-12), "qq->qq symmetric under t <-> u");
    // Every matrix element against the textbook formulas (Ellis, Stirling & Webber,
    // Table 7.1) worked out by hand as exact fractions, at 90 degrees (s = 1, t = u = -1/2)
    // and at s = 1, t = -1/4, u = -3/4 where t and u differ. A wrong coefficient, colour
    // factor or sign in any term fails these.
    struct Entry { const char* name; double (*me)(double, double, double); double at90, offAxis; };
    const Entry table[] = {
        {"qq' -> qq'", ME::qqPrime, 20.0 / 9, 100.0 / 9},
        {"qq -> qq", ME::qqSame, 88.0 / 27, 280.0 / 27},
        {"q qbar -> q' qbar'", ME::qqbarToQpQpbar, 2.0 / 9, 5.0 / 18},
        {"q qbar -> q qbar", ME::qqbarSame, 70.0 / 27, 217.0 / 18},
        {"q qbar -> gg", ME::qqbarToGG, 28.0 / 27, 185.0 / 81},
        {"gg -> q qbar", ME::ggToQQbar, 7.0 / 48, 185.0 / 576},
        {"qg -> qg", ME::qgToQG, 55.0 / 9, 700.0 / 27},
        {"gg -> gg", ME::ggToGG, 243.0 / 8, 2197.0 / 32},
    };
    for (const Entry& e : table)
        check(close(e.me(1, -0.5, -0.5), e.at90, 1e-12) && close(e.me(1, -0.25, -0.75), e.offAxis, 1e-12),
              std::string(e.name) + " matches the textbook formula at two (s, t, u) points");
    // qg -> qg is not t <-> u symmetric: its t-channel pole is where the outgoing quark
    // follows the incoming one, so the swapped arguments must give a different value.
    check(close(ME::qgToQG(1, -0.75, -0.25), 34.0 / 9, 1e-12), "qg -> qg with t <-> u swapped = 34/9");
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
    double lo = 1, hi = 0, sum = 0, sum2 = 0, sumPairs = 0, previous = 0;
    for (int i = 0; i < n; ++i) {
        const double u = r.uniform();
        lo = std::min(lo, u);
        hi = std::max(hi, u);
        const double g = r.gauss(0, 1);
        sum += g;
        sum2 += g * g;
        if (i % 2) sumPairs += previous * g; // the two Gaussians of one Box-Muller pair
        previous = g;
    }
    check(lo >= 0 && hi < 1, "uniform() stays in [0, 1)");
    // Standard errors of the sample mean and variance are 1/sqrt(n) and sqrt(2/n).
    check(std::abs(sum / n) < 5 / std::sqrt(n) && std::abs(sum2 / n - 1) < 5 * std::sqrt(2.0 / n),
          "gauss(0, 1) has mean 0 and variance 1");
    // The two Gaussians of a pair must be independent too (the Drell-Yan kick draws kx and ky
    // from one pair); a spare equal to the first value has the right mean and variance, but
    // <g1 g2> = 1. Its standard error is 1/sqrt(n/2).
    check(std::abs(sumPairs / (n / 2)) < 5 / std::sqrt(n / 2.0), "the two Gaussians of a pair are uncorrelated");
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
    // scale() divides a run's histograms by the number of events; the weight outside the range
    // must follow the bins, so that the two still add up to the run's total.
    h.scale(0.5);
    check(h.integral() == 1.5 && h.underflow() == 2 && h.overflow() == 12,
          "scale() scales the underflow and overflow with the bins");
    // The upper edge is excluded, but a value just below it must land in the last bin even
    // where the arithmetic rounds its position in bin widths up to the number of bins: for
    // two bins over [-1, 1), 0.9999999999999999 - (-1) is already exactly 2 in floating point
    // (the exact sum lies halfway between two doubles and rounds to the even one), so whether
    // the position is then divided by the bin width or multiplied by its inverse, it is an
    // index one past the last bin unless fill() clamps it. Such values occur for about two
    // binnings in three.
    Histogram twoBins("two bins", "x", 2, -1, 1);
    twoBins.fill(std::nextafter(1.0, 0.0), 1);
    check(twoBins.integral() == 1 && twoBins.value(1) > 0 && twoBins.overflow() == 0,
          "a value just below the upper edge lands in the last bin where the arithmetic rounds its position up to the bin count");
    // Neither an empty histogram nor one with an empty or upside-down range can be built:
    // either would divide by zero or bin everything as overflow.
    int rejected = 0;
    for (const auto& [bins, lo, hi] : {std::tuple{0, 0.0, 1.0}, std::tuple{10, 1.0, 1.0}, std::tuple{10, 2.0, 1.0}}) {
        try {
            Histogram bad("bad", "x", bins, lo, hi);
        } catch (const std::invalid_argument&) {
            ++rejected;
        }
    }
    check(rejected == 3, "a histogram with no bins, or with an empty or upside-down range, is rejected");

    // What the CSV files report: each bin's weights summed and divided by the number of events
    // N and the bin width, a differential cross section such as dsigma/dM, with the error
    // sqrt(sum of w^2) treated the same way. Weights 2 and 4 in the first bin (0.5 wide) and 3
    // in the last, out of N = 4 events: 6 / 4 / 0.5 = 3 +- sqrt(20) / 4 / 0.5 and 3 / 4 / 0.5
    // = 1.5 +- 1.5, the bins in between 0 +- 0, and the in-range cross section (6 + 3) / 4.
    Histogram density("density", "x", 4, 0, 2);
    density.fill(0.1, 2);
    density.fill(0.2, 4);
    density.fill(1.7, 3);
    density.scale(1.0 / 4);
    check(close(density.value(0), 3, 1e-12) && close(density.error(0), std::sqrt(20.0) / 2, 1e-12) &&
              density.value(1) == 0 && density.error(1) == 0 && close(density.value(3), 1.5, 1e-12) &&
              close(density.error(3), 1.5, 1e-12) && close(density.integral(), 2.25, 1e-12),
          "a bin shows sum(w) / (N width) +- sqrt(sum(w^2)) / (N width), as the CSV files promise");

    // The two values of one event, both muons of a pair or both partons of a dijet, filled
    // together: where they land in the same bin the event is one entry of twice the weight, so
    // its square (2w)^2 enters the error, not 2w^2 as for two independent entries. Weights 3 at
    // 0.1 and 0.3 (one bin: 6, squares 36) and 1 at 0.6 and 1.7 (two bins: 1 each, squares 1),
    // then out of N = 1 and bins 0.5 wide: 12 +- 12, 2 +- 2, 0, 2 +- 2. Filled one at a time, the
    // first bin would read 12 +- 6 sqrt(2). A pair below the range or above it, or one of each,
    // goes to the underflow and overflow as before.
    Histogram both("both", "x", 4, 0, 2);
    both.fillBoth(0.1, 0.3, 3);
    both.fillBoth(0.6, 1.7, 1);
    both.fillBoth(-1, 5, 2);
    both.fillBoth(-1, -2, 1);
    both.fillBoth(std::numeric_limits<double>::quiet_NaN(), 3, 1);
    check(close(both.value(0), 12, 1e-12) && close(both.error(0), 12, 1e-12) && close(both.value(1), 2, 1e-12) &&
              close(both.error(1), 2, 1e-12) && both.value(2) == 0 && close(both.value(3), 2, 1e-12) &&
              close(both.error(3), 2, 1e-12) && both.underflow() == 4 && both.overflow() == 4 && close(both.integral(), 8, 1e-12),
          "fillBoth() enters an event's two values that share a bin as one entry of twice the weight, with its square in the error");

    // The bin-by-bin asymmetry of two histograms and its error, against a hand calculation:
    // F = 3 + 1 = 4 (sum of squares 10) and B = 2 (sum of squares 4) give A = 1/3 and
    // sigma_A = 2 sqrt(B^2 sF2 + F^2 sB2) / (F + B)^2 = 2 sqrt(4 * 10 + 16 * 4) / 36.
    Histogram forward("f", "x", 2, 0, 2), backward("b", "x", 2, 0, 2);
    forward.fill(0.5, 3);
    forward.fill(0.5, 1);
    backward.fill(0.5, 2);
    backward.fill(1.5, 1); // only backward events in the second bin
    const Histogram a = Histogram::asymmetry("a", forward, backward);
    check(close(a.value(0), 1.0 / 3, 1e-12) && close(a.error(0), 2 * std::sqrt(104.0) / 36, 1e-12) && a.value(1) == -1,
          "the asymmetry of two histograms and its error match a hand calculation");
    check(close(asymmetryError(4, 10, 2, 4), 2 * std::sqrt(104.0) / 36, 1e-12), "asymmetryError() matches the same hand calculation");
    // A bin with entries on one side only: the formula gives 0 whatever that side holds, a claim
    // of certainty from events that say nothing about how far from +-1 the asymmetry is. The
    // empty side is given one entry of the other side's mean weight, sum w^2 / sum w, in its sum
    // of squares, which makes the error 2 / n, n the effective number of entries (sum w)^2 /
    // sum w^2 of the populated side: the second bin above, one backward event, reads -1 +- 2, the
    // whole range; forward weights 2 and 4 alone (n = 36 / 20) give 1 +- 10/9 and four forward
    // entries of weight 1 give 1 +- 1/2, with the sides swapped the same.
    check(close(a.error(1), 2, 1e-12) && close(asymmetryError(6, 20, 0, 0), 10.0 / 9, 1e-12) &&
              close(asymmetryError(0, 0, 6, 20), 10.0 / 9, 1e-12) && close(asymmetryError(4, 4, 0, 0), 0.5, 1e-12),
          "a bin with entries on one side only has the error of one entry of its mean weight on the other, 2/n, not 0");
    bool threw = false;
    try {
        Histogram::asymmetry("bad", forward, Histogram("other", "x", 3, 0, 2));
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "an asymmetry of histograms with different binnings is rejected");

    // The CSV files themselves, as section 5 of the README describes them and scripts/plot.py
    // reads them: three '#' lines (title, x label, y label), the column header, and one row
    // per bin with its edges and the value and error above, to eight significant digits; for
    // an asymmetry the plain numbers, not densities. Written to a file in the temporary
    // directory and read back. The file is named after the clock, so that it is this run's
    // own: two runs of the suite at once (a Release and a sanitizer build, say) would otherwise
    // write, read and remove one and the same file between them, and one of them could read it
    // back empty or gone and fail with nothing wrong.
    const std::filesystem::path csvPath =
        std::filesystem::temp_directory_path() /
        ("ppmc_test_histogram_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".csv");
    const auto writtenCSV = [&](const Histogram& hist, const std::string& yLabel) {
        hist.writeCSV(csvPath.string(), yLabel);
        std::ifstream in(csvPath);
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        in.close();
        std::filesystem::remove(csvPath);
        return text;
    };
    check(writtenCSV(density, "dsigma/dx [pb]") == "# density\n# x: x\n# y: dsigma/dx [pb]\nx_low,x_high,value,error\n"
                                                   "0,0.5,3,2.236068\n0.5,1,0,0\n1,1.5,0,0\n1.5,2,1.5,1.5\n",
          "writeCSV() writes the three '#' lines, the header and one row per bin, as the README documents");
    check(writtenCSV(a, "A_FB") == "# a\n# x: x\n# y: A_FB\nx_low,x_high,value,error\n0,1,0.33333333,0.56655772\n1,2,-1,2\n",
          "an asymmetry's CSV holds the asymmetry and its error themselves, not densities");
    bool unwritable = false;
    try {
        density.writeCSV(std::filesystem::temp_directory_path().string(), "y"); // a directory, not a file
    } catch (const std::runtime_error&) {
        unwritable = true;
    }
    check(unwritable, "a CSV file that cannot be opened is reported");

    // The bar chart drawn in the terminal after a run (printASCII): the title with the y label,
    // a rule, one row per bin with its lower edge, a bar of '#' as long as the value's share
    // of the largest value (50 characters) and the value itself, then a rule and the x label.
    // The same two histograms as above: the density's bins of 3, 0, 0 and 1.5 pb give bars of
    // 50, 0, 0 and 25 characters. A histogram with a negative bin, such as the asymmetry's
    // 1/3 and -1, moves the zero line to the middle of the bar field, 24 characters in, and
    // its bars grow to the right of the line for a positive value (8 characters for 1/3) and
    // to the left for a negative one (all 24 for -1).
    const auto printed = [](const Histogram& hist, const std::string& yLabel) {
        std::ostringstream os;
        hist.printASCII(os, yLabel);
        return os.str();
    };
    const std::string rule = "  " + std::string(80, '-') + "\n";
    check(printed(density, "dsigma/dx [pb]") ==
              "\n  density   [y = dsigma/dx [pb]]\n" + rule +
              "       0.00 | " + std::string(50, '#') + " 3.000e+00\n" +
              "       0.50 | " + std::string(50, ' ') + " 0.000e+00\n" +
              "       1.00 | " + std::string(50, ' ') + " 0.000e+00\n" +
              "       1.50 | " + std::string(25, '#') + std::string(25, ' ') + " 1.500e+00\n" + rule + "  x = x\n",
          "printASCII() draws one row per bin, a bar of '#' in proportion to the largest value and the value itself");
    check(printed(a, "A_FB") ==
              "\n  a   [y = A_FB]\n" + rule +
              "       0.00 | " + std::string(24, ' ') + "|" + std::string(8, '#') + std::string(17, ' ') + " 3.333e-01\n" +
              "       1.00 | " + std::string(24, '#') + "|" + std::string(25, ' ') + " -1.000e+00\n" + rule + "  x = x\n",
          "with a negative bin the zero line runs down the middle and the bars grow to either side of it");
    // A histogram with nothing in its range (a short run whose every event fell in the overflow
    // of a plot) is drawn as rows without bars: a bar is as long as the value's share of the
    // largest value, and with no largest value that share is 0, not 0/0.
    const Histogram empty("empty", "x", 2, 0, 1);
    check(printed(empty, "y") == "\n  empty   [y = y]\n" + rule + "       0.00 | " + std::string(50, ' ') + " 0.000e+00\n" +
                                     "       0.50 | " + std::string(50, ' ') + " 0.000e+00\n" + rule + "  x = x\n",
          "printASCII() draws an empty histogram as rows without bars");
    // The rows set fixed and scientific notation at their own precisions and left alignment for
    // the bars, so the chart must not depend on what the stream arrives with (the first row's
    // edge came out left-aligned on a left-aligned stream), and a number the caller prints after
    // it must come out as before (it came out with three significant digits).
    std::ostringstream leftAligned;
    leftAligned << std::left << std::scientific << std::setprecision(1);
    density.printASCII(leftAligned, "dsigma/dx [pb]");
    check(leftAligned.str() == printed(density, "dsigma/dx [pb]"),
          "printASCII() draws the same chart whatever notation, precision and alignment the stream arrives with");
    check(printsAlikeAround([&](std::ostream& os) { density.printASCII(os, "dsigma/dx [pb]"); }) &&
              printsAlikeAround([&](std::ostream& os) { a.printASCII(os, "A_FB"); }),
          "printASCII() hands the stream back with the formatting it came with");
}

int main() {
    testRandom();
    testHistogram();
    testLorentz();
    testPDF();
    testDrellYanPeak();
    testEvents();
    testConfigurations();
    testCrossSections();
    testQCD();
    std::cout << (failures ? "\nSOME TESTS FAILED\n" : "\nAll tests passed.\n");
    return failures ? 1 : 0;
}
