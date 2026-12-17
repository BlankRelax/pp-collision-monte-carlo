#include "ppmc/DrellYan.h"

#include "ppmc/Constants.h"

#include <cmath>
#include <complex>

namespace ppmc {

namespace {

// Share of the events whose dimuon mass is drawn from the Breit-Wigner of the Z peak; the
// others follow the 1/M^4 fall of the photon continuum (see generate). In the default
// 60-120 GeV window 0.8 adds 10 % to the statistical error of the total cross section
// and divides that of the mass plot below 80 GeV by up to four.
constexpr double PEAK_SHARE = 0.8;

struct Charges {
    double q;  // electric charge in units of e
    double t3; // third component of weak isospin of the left-handed field
};

Charges chargesOf(int id) {
    switch (std::abs(id)) {
    case pdg::u:
    case pdg::c: return {2.0 / 3.0, 0.5};
    case pdg::d:
    case pdg::s:
    case pdg::b: return {-1.0 / 3.0, -0.5};
    default: return {-1.0, -0.5}; // charged leptons
    }
}

// The angle-independent part of q qbar -> gamma*/Z -> mu- mu+ at partonic energy^2 shat:
// the squared helicity amplitudes summed over equal (same) and opposite quark and muon
// helicities, and the overall factor pi alpha^2 / (8 shat Nc). These depend on the
// flavour only through its charges, so u and c share one set and d, s and b another.
struct Amplitudes {
    double same, opposite, norm;
};

Amplitudes amplitudes(int quarkId, double shat) {
    const double s2 = SIN2_THETA_W, c2 = 1 - s2;
    const Charges q = chargesOf(quarkId), l = chargesOf(pdg::muon);

    // Chiral Z couplings g_L = T3 - Q sin^2, g_R = -Q sin^2 (in units of e / (sin cos)).
    const double gq[2] = {q.t3 - q.q * s2, -q.q * s2}; // [L, R]
    const double gl[2] = {l.t3 - l.q * s2, -l.q * s2};

    // Z propagator relative to the photon one, with a fixed-width Breit-Wigner. The PDG
    // defines MZ and GAMMA_Z through a Breit-Wigner with an s-dependent width; used in
    // this fixed-width form the pole sits GAMMA_Z^2 / (2 MZ) = 34 MeV higher, far below
    // anything the toy resolves.
    const std::complex<double> chi =
        shat / std::complex<double>(shat - MZ * MZ, MZ * GAMMA_Z) / (s2 * c2);

    // Helicity amplitudes A_ij: photon exchange + Z exchange, for quark helicity i
    // and lepton helicity j. Same-helicity pairs prefer (1+cos)^2, opposite (1-cos)^2.
    double same = 0, opposite = 0;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            const double a2 = std::norm(q.q * l.q + gq[i] * gl[j] * chi);
            (i == j ? same : opposite) += a2;
        }

    return {same, opposite, PI * ALPHA_EM * ALPHA_EM / (8 * shat * N_COLORS)};
}

// d(sigma)/d(cos theta) from the amplitudes, in GeV^-2 and colour-averaged.
double dSigmaFrom(const Amplitudes& a, double cosTheta) {
    const double c = cosTheta;
    return a.norm * (a.same * (1 + c) * (1 + c) + a.opposite * (1 - c) * (1 - c));
}

} // namespace

DrellYan::DrellYan(const ToyPDF& pdf, DrellYanConfig cfg) : pdf_(pdf), cfg_(cfg) {
    // The ends of the two mass sampling variables, rho and 1/M^2 (see generate), follow
    // from the mass window alone, so they are worked out here once rather than for every
    // event. 1/M^2 runs downwards: invM2Min_ belongs to massMin and is the larger.
    const double mg = MZ * GAMMA_Z;
    rhoMin_ = std::atan((cfg_.massMin * cfg_.massMin - MZ * MZ) / mg);
    rhoMax_ = std::atan((cfg_.massMax * cfg_.massMax - MZ * MZ) / mg);
    invM2Min_ = 1 / (cfg_.massMin * cfg_.massMin);
    invM2Max_ = 1 / (cfg_.massMax * cfg_.massMax);
}

double DrellYan::dSigmaDCosTheta(int quarkId, double shat, double cosTheta) {
    return dSigmaFrom(amplitudes(quarkId, shat), cosTheta);
}

double DrellYan::generate(Random& rng, Event& ev) {
    ev.clear();
    const double s = cfg_.sqrtS * cfg_.sqrtS;

    // 1) Dimuon mass^2, drawn from one of two shapes ("multi-channel" sampling):
    //    - the Z peak, for a share PEAK_SHARE of the events: a Breit-Wigner mapping
    //         M^2 = MZ^2 + MZ*GZ*tan(rho),  rho uniform,
    //      puts most points near MZ, where the cross section is largest;
    //    - the photon continuum, for the rest: 1/M^2 uniform, i.e. density 1/M^4. Photon
    //      exchange times the parton flux falls about like that (M^4 dsigma/dM^2 depends
    //      on M^2 only through M^2/s), whereas the Breit-Wigner is flat in M^2 far from
    //      the peak and alone would leave the low masses to rare points of huge weight.
    //    Either way the point is weighted by 1 / (density of the whole mixture at M^2), not
    //    by the density of the shape that happened to draw it.
    const double mg = MZ * GAMMA_Z;
    const double m2 = rng.uniform() < PEAK_SHARE ? MZ * MZ + mg * std::tan(rng.uniform(rhoMin_, rhoMax_))
                                                 : 1 / rng.uniform(invM2Min_, invM2Max_);
    const double d = m2 - MZ * MZ;
    const double densityPeak = mg / ((rhoMax_ - rhoMin_) * (d * d + mg * mg));
    const double densityContinuum = 1 / ((invM2Min_ - invM2Max_) * m2 * m2);
    const double jacM2 = 1 / (PEAK_SHARE * densityPeak + (1 - PEAK_SHARE) * densityContinuum);

    // 2) Rapidity of the dimuon system, uniform over the kinematically allowed range.
    //    tau = x1 x2 = M^2/s and y = 1/2 ln(x1/x2), so dx1 dx2 = dtau dy.
    const double tau = m2 / s;
    const double yMax = -0.5 * std::log(tau);
    const double y = rng.uniform(-yMax, yMax);
    const double sqrtTau = std::sqrt(tau), ey = std::exp(y);
    const double x1 = sqrtTau * ey;
    const double x2 = sqrtTau / ey;

    // 3) Decay angle of the mu- relative to the +z axis, in the dimuon rest frame.
    const double cosTheta = rng.uniform(-1, 1);
    const double phi = rng.uniform(0, 2 * PI);

    // 4) Sum over the ways to get a quark-antiquark pair: the quark can come from
    //    either proton. If it comes from proton 2 (moving along -z), the angle between
    //    quark and mu- is pi - theta. Each beam's PDFs are evaluated once, as x f(x);
    //    the common factor 1/(x1 x2) that turns them into f(x) goes into the weight.
    //    The amplitudes are evaluated once per flavour type (d and s share them).
    const ToyPDF::Set pdf1 = pdf_.xfAll(x1), pdf2 = pdf_.xfAll(x2);
    const Amplitudes upType = amplitudes(pdg::u, m2), downType = amplitudes(pdg::d, m2);
    struct Option { int id1, id2; double w; };
    Option opts[6];
    int nOpt = 0;
    double total = 0;
    for (int q = 1; q <= 3; ++q) {
        const Amplitudes& amp = q == pdg::u ? upType : downType;
        const double wA = pdf1.xf(q) * pdf2.xf(-q) * dSigmaFrom(amp, cosTheta);
        const double wB = pdf1.xf(-q) * pdf2.xf(q) * dSigmaFrom(amp, -cosTheta);
        opts[nOpt++] = {q, -q, wA};
        opts[nOpt++] = {-q, q, wB};
        total += wA + wB;
    }

    // Weight = (integrand) x (volume of each sampled variable), converted to pb.
    const double weight = total / (x1 * x2) * (jacM2 / s) * (2 * yMax) * 2.0 * GEV2_TO_PB;
    if (!(weight > 0)) return 0;

    // Pick which flavour configuration this event "is", proportional to its share.
    double r = rng.uniform() * total;
    const Option* chosen = &opts[nOpt - 1];
    for (int k = 0; k < nOpt; ++k) {
        if (r < opts[k].w) { chosen = &opts[k]; break; }
        r -= opts[k].w;
    }

    // 5) Build four-momenta. Muons back-to-back in the dimuon rest frame...
    const double m = std::sqrt(m2);
    const double sinTheta = std::sqrt(1 - cosTheta * cosTheta);
    const Vec4 muMinusRest(m / 2, m / 2 * sinTheta * std::cos(phi), m / 2 * sinTheta * std::sin(phi), m / 2 * cosTheta);
    const Vec4 muPlusRest(m / 2, -muMinusRest.px, -muMinusRest.py, -muMinusRest.pz);

    // ...then boosted to the lab, where the dimuon system has rapidity y and a small
    // transverse momentum from the toy kT kick (a stand-in for initial-state radiation).
    const double kx = cfg_.kTSigma > 0 ? rng.gauss(0, cfg_.kTSigma) : 0;
    const double ky = cfg_.kTSigma > 0 ? rng.gauss(0, cfg_.kTSigma) : 0;
    const double mT = std::sqrt(m2 + kx * kx + ky * ky);
    // E = mT cosh y and pz = mT sinh y, written out through the one exponential.
    const Vec4 dimuon(mT * 0.5 * (ey + 1 / ey), kx, ky, mT * 0.5 * (ey - 1 / ey));
    double bx, by, bz;
    dimuon.betaVector(bx, by, bz);

    const double halfSqrtS = cfg_.sqrtS / 2;
    ev.particles.push_back({chosen->id1, -1, Vec4(x1 * halfSqrtS, 0, 0, x1 * halfSqrtS)});
    ev.particles.push_back({chosen->id2, -1, Vec4(x2 * halfSqrtS, 0, 0, -x2 * halfSqrtS)});
    ev.particles.push_back({pdg::muon, 1, muMinusRest.boosted(bx, by, bz)});
    ev.particles.push_back({-pdg::muon, 1, muPlusRest.boosted(bx, by, bz)});

    ev.weight = weight;
    ev.channel = std::abs(chosen->id1) == pdg::u ? "u ubar -> gamma*/Z -> mu mu"
               : std::abs(chosen->id1) == pdg::d ? "d dbar -> gamma*/Z -> mu mu"
                                                 : "s sbar -> gamma*/Z -> mu mu";
    ev.x1 = x1;
    ev.x2 = x2;
    ev.scale = m;
    // Angle between incoming quark and mu-, the quantity the matrix element depends on.
    ev.cosThetaStar = chosen->id1 > 0 ? cosTheta : -cosTheta;
    return weight;
}

} // namespace ppmc
