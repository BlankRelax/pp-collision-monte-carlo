#include "ppmc/QCDDijet.h"

#include "ppmc/Constants.h"

#include <cmath>
#include <algorithm>
#include <cstdlib>

namespace ppmc {

using ME = QCDDijet::MatrixElements;

// Leading-order 2->2 QCD matrix elements, e.g. Ellis, Stirling & Webber,
// "QCD and Collider Physics", Table 7.1.
double ME::qqPrime(double s, double t, double u) { return 4.0 / 9.0 * (s * s + u * u) / (t * t); }
double ME::qqSame(double s, double t, double u) {
    return 4.0 / 9.0 * ((s * s + u * u) / (t * t) + (s * s + t * t) / (u * u)) - 8.0 / 27.0 * s * s / (u * t);
}
double ME::qqbarToQpQpbar(double s, double t, double u) { return 4.0 / 9.0 * (t * t + u * u) / (s * s); }
double ME::qqbarSame(double s, double t, double u) {
    return 4.0 / 9.0 * ((s * s + u * u) / (t * t) + (t * t + u * u) / (s * s)) - 8.0 / 27.0 * u * u / (s * t);
}
double ME::qqbarToGG(double s, double t, double u) {
    return 32.0 / 27.0 * (t * t + u * u) / (t * u) - 8.0 / 3.0 * (t * t + u * u) / (s * s);
}
double ME::ggToQQbar(double s, double t, double u) {
    return 1.0 / 6.0 * (t * t + u * u) / (t * u) - 3.0 / 8.0 * (t * t + u * u) / (s * s);
}
double ME::qgToQG(double s, double t, double u) {
    return -4.0 / 9.0 * (s * s + u * u) / (s * u) + (u * u + s * s) / (t * t);
}
double ME::ggToGG(double s, double t, double u) {
    return 9.0 / 2.0 * (3.0 - t * u / (s * s) - s * u / (t * t) - s * t / (u * u));
}

namespace {

// The partons of the toy proton (sbar, ubar, dbar, d, u, s, g), in the order the channels
// are listed.
constexpr int kPartons = 7;
constexpr int kPartonIds[kPartons] = {-3, -2, -1, 1, 2, 3, pdg::gluon};
constexpr int kMaxNf = 6;
// At most nf + 1 channels per (i, j) pair (gg and q qbar initial states).
constexpr int kMaxChannels = kPartons * kPartons * (kMaxNf + 1);

// The nine distinct matrix elements of an event, shared by every flavour pair.
enum MatrixElementId { GG_GG, GG_QQBAR, QG_QG, GQ_QG, QQ_SAME, QQ_PRIME, QQBAR_SAME, QQBAR_QPQPBAR, QQBAR_GG, N_ME };

} // namespace

QCDDijet::QCDDijet(const ToyPDF& pdf, DijetConfig cfg) : pdf_(pdf), cfg_(cfg) {
    // No parton comes out with more energy, pT cosh y, than one beam brings in, sqrt(s)/2
    // (x1 or x2 would exceed 1), so above pTMin none reaches |y| = acosh(sqrt(s) / (2 pTMin)).
    // Drawing rapidities beyond that, when yMax is larger, would only add points of weight 0.
    ySample_ = std::min(cfg_.yMax, std::acosh(cfg_.sqrtS / (2 * cfg_.pTMin)));

    // Every (initial pair -> final pair) channel, for every pair of partons from the two
    // beams. generate() weights each with the PDFs and its matrix element.
    const int nf = std::min(cfg_.nfFinal, kMaxNf);
    for (int k1 = 0; k1 < kPartons; ++k1) {
        const int i = kPartonIds[k1];
        for (int k2 = 0; k2 < kPartons; ++k2) {
            const int j = kPartonIds[k2];
            const auto add = [&](int out3, int out4, int me, const char* label) {
                channels_.push_back({i, j, out3, out4, k1, k2, me, label});
            };
            const bool gi = i == pdg::gluon, gj = j == pdg::gluon;

            if (gi && gj) {
                add(21, 21, GG_GG, "gg -> gg");
                for (int q = 1; q <= nf; ++q) add(q, -q, GG_QQBAR, "gg -> q qbar");
            } else if (!gi && gj) {
                add(i, 21, QG_QG, "qg -> qg");
            } else if (gi && !gj) {
                add(j, 21, GQ_QG, "qg -> qg");
            } else if (i == j) {
                add(i, j, QQ_SAME, "qq -> qq");
            } else if (i == -j) {
                add(i, j, QQBAR_SAME, "q qbar -> q qbar");
                const int sign = i > 0 ? 1 : -1;
                for (int q = 1; q <= nf; ++q)
                    if (q != std::abs(i)) add(sign * q, -sign * q, QQBAR_QPQPBAR, "q qbar -> q' qbar'");
                add(21, 21, QQBAR_GG, "q qbar -> gg");
            } else {
                add(i, j, QQ_PRIME, "qq' -> qq'");
            }
        }
    }
}

double QCDDijet::alphaS(double q) {
    const int nf = 5;
    const double b0 = (33.0 - 2.0 * nf) / (12.0 * PI);
    return ALPHA_S_MZ / (1.0 + ALPHA_S_MZ * b0 * std::log(q * q / (MZ * MZ)));
}

double QCDDijet::generate(Random& rng, Event& ev) {
    ev.clear();
    const double s = cfg_.sqrtS * cfg_.sqrtS;

    // 1) Transverse momentum. The cross section falls roughly like 1/pT^4, so sample
    //    1/pT^2 uniformly: this puts points where the cross section actually is.
    const double pTMax = cfg_.sqrtS / 2;
    const double a = 1.0 / (cfg_.pTMin * cfg_.pTMin), b = 1.0 / (pTMax * pTMax);
    const double invPT2 = a - rng.uniform() * (a - b);
    const double pT2 = 1.0 / invPT2;
    const double pT = std::sqrt(pT2);
    const double jacPT2 = pT2 * pT2 * (a - b); // d(pT^2) = pT^4 (a - b) dr

    // 2) Rapidities of the two outgoing partons, uniform in [-yMax, yMax], or in the
    //    narrower range that partons above pTMin can reach at all (see the constructor).
    const double y3 = rng.uniform(-ySample_, ySample_);
    const double y4 = rng.uniform(-ySample_, ySample_);
    const double jacY = (2 * ySample_) * (2 * ySample_);

    // 3) Momentum conservation fixes the incoming momentum fractions. One exponential
    //    per rapidity serves x1, x2, the Mandelstam variables and the four-momenta.
    const double e3 = std::exp(y3), e4 = std::exp(y4), i3 = 1 / e3, i4 = 1 / e4;
    const double x1 = pT / cfg_.sqrtS * (e3 + e4);
    const double x2 = pT / cfg_.sqrtS * (i3 + i4);
    if (x1 >= 1 || x2 >= 1) return 0; // not enough energy in the protons

    const double sh = x1 * x2 * s;
    const double th = -pT2 * (1 + e4 * i3); // 1 + exp(y4 - y3)
    const double uh = -pT2 * (1 + e3 * i4); // 1 + exp(y3 - y4)

    // d(sigma)/(dy3 dy4 dpT^2) = sum_ij x1 f_i(x1) x2 f_j(x2) * dsigma_hat/dt,
    // with dsigma_hat/dt = pi alpha_s^2 / s^2 * (|M|^2 / g^4).
    const double as = alphaS(pT);
    const double norm = PI * as * as / (sh * sh);

    // 4) The weight of every channel (listed by the constructor). Parton "3" is the one at
    //    rapidity y3. For identical outgoing partons, summing over all (y3, y4) counts each
    //    configuration twice, hence the factors 1/2. The PDFs are evaluated once per beam,
    //    all species together, not once per pair, and the matrix elements, which depend
    //    only on (sh, th, uh), once per event.
    const ToyPDF::Set pdf1 = pdf_.xfAll(x1), pdf2 = pdf_.xfAll(x2);
    double f1[kPartons], f2[kPartons];
    for (int k = 0; k < kPartons; ++k) {
        f1[k] = pdf1.xf(kPartonIds[k]);
        f2[k] = pdf2.xf(kPartonIds[k]);
    }
    double me[N_ME];
    me[GG_GG] = 0.5 * ME::ggToGG(sh, th, uh);
    me[GG_QQBAR] = ME::ggToQQbar(sh, th, uh); // per produced flavour
    me[QG_QG] = ME::qgToQG(sh, th, uh);
    me[GQ_QG] = ME::qgToQG(sh, uh, th); // g(p1) q(p2) -> q(p3) g(p4) is qg -> qg with p1 <-> p2, i.e. t <-> u
    me[QQ_SAME] = 0.5 * ME::qqSame(sh, th, uh);
    me[QQ_PRIME] = ME::qqPrime(sh, th, uh);
    me[QQBAR_SAME] = ME::qqbarSame(sh, th, uh);
    me[QQBAR_QPQPBAR] = ME::qqbarToQpQpbar(sh, th, uh); // per produced flavour
    me[QQBAR_GG] = 0.5 * ME::qqbarToGG(sh, th, uh);

    const int nChans = static_cast<int>(channels_.size());
    double cumulative[kMaxChannels]; // running total of the channel weights, for the choice below
    double total = 0;
    int lastPositive = -1; // a channel with no weight must never be chosen, even by rounding
    for (int k = 0; k < nChans; ++k) {
        const Channel& c = channels_[k];
        const double w = f1[c.pdf1] * f2[c.pdf2] * norm * me[c.me];
        total += w;
        cumulative[k] = total;
        if (w > 0) lastPositive = k;
    }
    const double weight = total * jacPT2 * jacY * GEV2_TO_PB;
    if (!(weight > 0)) return 0;

    // 5) Choose one channel for this event, proportional to its contribution: the first
    //    whose running total exceeds a uniform r in [0, total), found by binary search. (The
    //    gluon channels that take most events sit at the end of the list, so a scan from the
    //    front passed some 70 of the 84 channels in a typical event.) A channel of weight 0
    //    leaves the running total where it was, so it is never the first to exceed r; should
    //    rounding put r at total itself, the last channel with any weight takes the event.
    const double r = rng.uniform() * total;
    const double* const hit = std::upper_bound(cumulative, cumulative + nChans, r);
    const Channel& chosen = channels_[hit == cumulative + nChans ? lastPositive : static_cast<int>(hit - cumulative)];

    // 6) Four-momenta. The outgoing partons are back-to-back in the transverse plane;
    //    E = pT cosh y and pz = pT sinh y are written out through the exponentials.
    const double phi = rng.uniform(0, 2 * PI);
    const double cx = pT * std::cos(phi), cy = pT * std::sin(phi);
    const double halfSqrtS = cfg_.sqrtS / 2;
    ev.particles.push_back({chosen.in1, -1, Vec4(x1 * halfSqrtS, 0, 0, x1 * halfSqrtS)});
    ev.particles.push_back({chosen.in2, -1, Vec4(x2 * halfSqrtS, 0, 0, -x2 * halfSqrtS)});
    ev.particles.push_back({chosen.out3, 1, Vec4(pT * 0.5 * (e3 + i3), cx, cy, pT * 0.5 * (e3 - i3))});
    ev.particles.push_back({chosen.out4, 1, Vec4(pT * 0.5 * (e4 + i4), -cx, -cy, pT * 0.5 * (e4 - i4))});

    ev.weight = weight;
    ev.channel = chosen.label;
    ev.x1 = x1;
    ev.x2 = x2;
    ev.scale = pT;
    return weight;
}

} // namespace ppmc
